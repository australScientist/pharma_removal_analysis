# ==============================================================================
# 12. MICROPLASTICS, MODELS 2 AND 3: SIZE CHANGE THROUGH THE PLANT, BY SHAPE
# ==============================================================================
# Model 2 (primary): truncated Student-t on log10 size, with a replicate
# intercept, so particles from the same sample are not treated as independent
# (the Wilcoxon test in 10 did that).
#
#   z[i]        ~ Student-t(nu, m[i], sigma[g[i]])  T[z_min, ]
#   m[i]        = gamma[c,k] + theta[c,k] * E[i] + v[r[i]]
#   v[r]        ~ Normal(0, tau_v)
#   theta[c,k]  = theta_bar + eps[c,k],  eps ~ Normal(0, sigma_theta)
#   log sigma_g ~ Normal(mu_log_sigma, tau_sigma)     g = stage x season x shape
#
#   z = log10(size, um); size factor E/I = 10^theta (> 1 = larger in effluent).
#   Truncation at z_min: particles below the method's size limit are never
#   observed; ignoring it biases gamma upwards.
#   sigma varies by cell (partially pooled), so a truncation of the small-size
#   tail by the plant can show up as a change of scale instead of being forced
#   into a location shift.
#
# Model 3 (sensitivity, no distributional shape assumed): cumulative-logit
# ordinal model on size classes (<100, 100-300, 300-1000, 1000-3000, >3000 um)
# with the same structure. If Models 2 and 3 agree in direction and size, the
# conclusion does not depend on choosing the t likelihood (or on possible
# multimodality within cells).
#
#   P(y[i] <= j) = logit^-1(kappa[j,k] - eta[i])
#   eta[i]       = psi[c,k] + theta_ord[c,k] * E[i] + v[r[i]],  psi[Winter,k] = 0
#
# Both models are compared on a common, interpretable scale: the probability of
# superiority, P(a random effluent particle is larger than a random influent
# particle of the same shape and season); 0.5 = no change.
#
# Diagnostics mirror 07: convergence guard, prior predictive, posterior
# predictive (cell quantiles and dip statistic for Model 2, class proportions
# for Model 3), PSIS-LOO with Pareto k, prior sensitivity, leave-one-campaign-out.
# ==============================================================================

source("scripts/mp_stan_helpers.R")

d_size <- mp_parts %>%
  filter(!is.na(size_um)) %>%
  mutate(z = log10(size_um),
         cell = paste(if_else(eff == 1, "Effluent", "Influent"), Season, shape))

stopifnot(all(d_size$z > z_min))
message("Particles with size: ", nrow(d_size))


# 1. MODEL 2: TRUNCATED STUDENT-T ==============================================

stan_t <- r"(
// The truncation term depends on the particle only through its replicate x
// shape group (location and scale are shared within a group), so it is
// computed once per group (U <= 16) and weighted by the group size instead of
// once per particle: same likelihood, ~10x faster.
data {
  int<lower=1> N;
  int<lower=1> R;
  int<lower=1> C;
  int<lower=1> K;
  int<lower=1> G;                          // stage x season x shape cells
  int<lower=1> U;                          // replicate x shape groups
  vector[N] z;                             // log10 size
  array[N] int<lower=1, upper=U> grp;      // group of each particle
  array[U] int<lower=1, upper=R> g_rep;
  array[U] int<lower=1, upper=C> g_season;
  array[U] int<lower=1, upper=K> g_shape;
  array[U] int<lower=1, upper=G> g_cell;
  vector[U] g_eff;                         // 0 = influent, 1 = effluent
  vector[U] g_n;                           // particles per group
  real z_min;                              // truncation (method size limit)
  real<lower=0> p_theta_sd;
  real<lower=0> p_sigth_rate;
  real<lower=0> p_tau_sd;
}
parameters {
  matrix[C, K] gamma;                      // influent location (log10 um)
  real theta_bar;
  matrix[C, K] eps_z;
  real<lower=0> sigma_theta;
  vector[R] v_z;
  real<lower=0> tau_v;
  real log_sigma_bar;
  vector[G] s_z;
  real<lower=0> tau_sigma;
  real<lower=2> nu;                        // finite variance: rules out Cauchy-like
                                           // tails, which with truncation give a
                                           // spurious mode (location far below z_min)
}
transformed parameters {
  matrix[C, K] theta = theta_bar + eps_z * sigma_theta;
  vector[R] v = v_z * tau_v;
  vector<lower=0>[G] sigma = exp(log_sigma_bar + s_z * tau_sigma);
  vector[U] m_g;                           // location of each group
  vector[U] s_g;                           // scale of each group
  for (u in 1:U) {
    m_g[u] = gamma[g_season[u], g_shape[u]] + theta[g_season[u], g_shape[u]] * g_eff[u]
             + v[g_rep[u]];
    s_g[u] = sigma[g_cell[u]];
  }
}
model {
  vector[U] log_trunc;
  to_vector(gamma) ~ normal(2.7, 0.5);     // ~500 um
  theta_bar        ~ normal(0, p_theta_sd);  // centred on NO size change
  to_vector(eps_z) ~ std_normal();
  sigma_theta      ~ exponential(p_sigth_rate);
  v_z              ~ std_normal();
  tau_v            ~ normal(0, p_tau_sd);
  log_sigma_bar    ~ normal(log(0.3), 0.5);
  s_z              ~ std_normal();
  tau_sigma        ~ normal(0, 0.5);
  nu               ~ gamma(2, 0.1);
  for (u in 1:U) log_trunc[u] = student_t_lccdf(z_min | nu, m_g[u], s_g[u]);
  target += student_t_lpdf(z | nu, m_g[grp], s_g[grp]) - dot_product(g_n, log_trunc);
}
generated quantities {
  matrix[C, K] size_factor;                // 10^theta: E/I size ratio
  vector[N] log_lik;
  vector[N] z_rep;
  {
    vector[U] log_trunc;
    for (u in 1:U) log_trunc[u] = student_t_lccdf(z_min | nu, m_g[u], s_g[u]);
    for (c in 1:C) for (k in 1:K) size_factor[c, k] = pow(10, theta[c, k]);
    for (n in 1:N) {
      int u = grp[n];
      log_lik[n] = student_t_lpdf(z[n] | nu, m_g[u], s_g[u]) - log_trunc[u];
      z_rep[n] = student_t_rng(nu, m_g[u], s_g[u]);
      for (tries in 1:200) {               // truncated draw by rejection
        if (z_rep[n] > z_min) break;
        z_rep[n] = student_t_rng(nu, m_g[u], s_g[u]);
      }
    }
  }
}
)"
mod_t <- cmdstan_model(write_stan_file(stan_t))


# 2. MODEL 3: CUMULATIVE-LOGIT ORDINAL ON SIZE CLASSES =========================

class_breaks <- c(100, 300, 1000, 3000)            # um
class_labels <- c("<100", "100-300", "300-1000", "1000-3000", ">3000")
d_size <- d_size %>%
  mutate(size_class = cut(size_um, c(0, class_breaks, Inf), labels = class_labels,
                          right = FALSE),
         y_ord = as.integer(size_class))

stan_ord <- r"(
data {
  int<lower=1> N;
  int<lower=1> R;
  int<lower=1> C;
  int<lower=1> K;
  int<lower=2> J;                          // size classes
  array[N] int<lower=1, upper=J> y;
  array[N] int<lower=1, upper=R> rep;
  array[N] int<lower=1, upper=C> season;
  array[N] int<lower=1, upper=K> shape;
  vector[N] eff;
  real<lower=0> p_theta_sd;
  real<lower=0> p_sigth_rate;
  real<lower=0> p_tau_sd;
}
parameters {
  array[K] ordered[J - 1] kappa;           // cut-points per shape
  matrix[C - 1, K] psi_free;               // season offsets (Winter = 0)
  real theta_bar;
  matrix[C, K] eps_z;
  real<lower=0> sigma_theta;
  vector[R] v_z;
  real<lower=0> tau_v;
}
transformed parameters {
  matrix[C, K] psi;
  matrix[C, K] theta = theta_bar + eps_z * sigma_theta;
  vector[R] v = v_z * tau_v;
  psi[1] = rep_row_vector(0, K);
  if (C > 1) psi[2:C] = psi_free;
}
model {
  for (k in 1:K) kappa[k] ~ normal(0, 3);
  to_vector(psi_free) ~ normal(0, 1.5);
  theta_bar        ~ normal(0, p_theta_sd);
  to_vector(eps_z) ~ std_normal();
  sigma_theta      ~ exponential(p_sigth_rate);
  v_z              ~ std_normal();
  tau_v            ~ normal(0, p_tau_sd);
  for (n in 1:N)
    y[n] ~ ordered_logistic(psi[season[n], shape[n]] + theta[season[n], shape[n]] * eff[n]
                            + v[rep[n]], kappa[shape[n]]);
}
generated quantities {
  vector[N] log_lik;
  array[N] int y_rep;
  for (n in 1:N) {
    real eta = psi[season[n], shape[n]] + theta[season[n], shape[n]] * eff[n] + v[rep[n]];
    log_lik[n] = ordered_logistic_lpmf(y[n] | eta, kappa[shape[n]]);
    y_rep[n]   = ordered_logistic_rng(eta, kappa[shape[n]]);
  }
}
)"
mod_ord <- cmdstan_model(write_stan_file(stan_ord))


# 3. DATA BUILDERS AND PRIORS ==================================================

# Prior scales are on each model's own scale: theta in log10 size units for
# Model 2 (sd 0.3: 95% of the prior between x0.25 and x4), log-odds for
# Model 3 (sd 1: 95% between probability of superiority ~0.2 and ~0.8).
prior_sets <- list(
  `1. Wide`     = list(m2_theta_sd = 0.6,  m3_theta_sd = 2,   sigth_rate = 2,  tau_sd = 0.5),
  `2. Baseline` = list(m2_theta_sd = 0.3,  m3_theta_sd = 1,   sigth_rate = 5,  tau_sd = 0.2),
  `3. Narrow`   = list(m2_theta_sd = 0.15, m3_theta_sd = 0.5, sigth_rate = 10, tau_sd = 0.1)
)

index_data <- function(d) {
  d %>% mutate(rep_i = as.integer(factor(rep_idx)),
               season_i = as.integer(factor(Season, levels = intersect(season_levels, Season))),
               cell_i = as.integer(factor(cell)))
}

make_data_t <- function(d, pr = prior_sets$`2. Baseline`) {
  d <- index_data(d) %>% mutate(grp_i = as.integer(factor(paste(rep_i, shape_idx))))
  g <- d %>% group_by(grp_i) %>%
    summarise(rep = first(rep_i), season = first(season_i), shape = first(shape_idx),
              cell = first(cell_i), eff = first(eff), n = n(), .groups = "drop") %>%
    arrange(grp_i)
  list(N = nrow(d), R = max(d$rep_i), C = max(d$season_i), K = length(shape_levels),
       G = max(d$cell_i), U = nrow(g), z = d$z, grp = d$grp_i,
       g_rep = as.array(g$rep), g_season = as.array(g$season), g_shape = as.array(g$shape),
       g_cell = as.array(g$cell), g_eff = as.array(g$eff), g_n = as.array(g$n),
       z_min = z_min,
       p_theta_sd = pr$m2_theta_sd, p_sigth_rate = pr$sigth_rate, p_tau_sd = pr$tau_sd)
}
make_data_ord <- function(d, pr = prior_sets$`2. Baseline`) {
  d <- index_data(d)
  list(N = nrow(d), R = max(d$rep_i), C = max(d$season_i), K = length(shape_levels),
       J = length(class_labels), y = d$y_ord, rep = d$rep_i, season = d$season_i,
       shape = d$shape_idx, eff = d$eff,
       p_theta_sd = pr$m3_theta_sd, p_sigth_rate = pr$sigth_rate, p_tau_sd = pr$tau_sd)
}

# Initial values in a sensible region (nu 5-20, locations near 500 um, small
# hierarchical SDs). With random inits a chain can start at low nu and stay in
# a spurious heavy-tailed mode; the remaining parameters are initialised
# randomly by Stan.
init_t <- function(d) {
  dd <- make_data_t(d)
  function() list(nu = runif(1, 5, 20),
                  gamma = matrix(rnorm(dd$C * dd$K, 2.6, 0.1), dd$C, dd$K),
                  theta_bar = 0, log_sigma_bar = log(0.3),
                  tau_v = 0.05, tau_sigma = 0.1, sigma_theta = 0.1)
}

fit_t <- function(d, pr = prior_sets$`2. Baseline`, args = mcmc_args, seed = 20240115)
  do.call(mod_t$sample, c(list(data = make_data_t(d, pr), seed = seed, init = init_t(d)),
                          args))
fit_ord <- function(d, pr = prior_sets$`2. Baseline`, args = mcmc_args, seed = 20240115)
  do.call(mod_ord$sample, c(list(data = make_data_ord(d, pr), seed = seed), args))


# 4. PRIOR PREDICTIVE CHECK ====================================================

n_pr <- 8000
pp <- prior_sets$`2. Baseline`
prior_pred <- bind_rows(
  tibble(Model = "Model 2: size factor E/I",
         x = 10^(rnorm(n_pr, 0, pp$m2_theta_sd) + rnorm(n_pr, 0, rexp(n_pr, pp$sigth_rate)))),
  tibble(Model = "Model 3: odds ratio of a larger class",
         x = exp(rnorm(n_pr, 0, pp$m3_theta_sd) + rnorm(n_pr, 0, rexp(n_pr, pp$sigth_rate))))
)
p_prior <- ggplot(prior_pred, aes(x)) +
  geom_density(fill = "#2a9d8f", alpha = 0.4, colour = NA) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  scale_x_log10() + facet_wrap(~ Model, scales = "free") +
  labs(x = "Effect implied by the prior (1 = no change)", y = "Density",
       title = "Models 2 and 3: prior predictive",
       subtitle = "Centred on no size change; mass on both sides") +
  theme_mp
ggsave("plots/mp_bayes/12a_prior_predictive.jpg", p_prior, width = 9, height = 4, dpi = 300)


# 5. FITS AND CONVERGENCE ======================================================

fit2 <- fit_t(d_size)
fit3 <- fit_ord(d_size)
conv <- bind_rows(
  check_fit(fit2, "Model 2 (t sizes)", c("gamma", "theta", "sigma", "nu", "tau_v", "sigma_theta")),
  check_fit(fit3, "Model 3 (ordinal sizes)", c("kappa", "psi", "theta", "tau_v", "sigma_theta"))
)


# 6. RESULTS ON A COMMON SCALE =================================================
# Probability of superiority (PS) for a same-season, same-shape pair of
# particles, replicate effects set to their mean (0):
#   Model 2: P(z_E > z_I) with z_E, z_I Student-t with their cell scales
#   Model 3: P(L_E > L_I) for the latent logistic variables = P(D < theta),
#            D = difference of two standard logistics

ps_t <- function(theta, sE, sI, nu, n_mc = 400) {
  # Monte Carlo per draw (vectorised over draws).
  e <- matrix(rt(length(theta) * n_mc, nu), ncol = n_mc) * sE
  i <- matrix(rt(length(theta) * n_mc, nu), ncol = n_mc) * sI
  rowMeans(e + theta > i)
}
D_logis <- rlogis(2e5) - rlogis(2e5)
ps_logis <- ecdf(D_logis)

cell_index <- d_size %>% index_data() %>% distinct(cell, cell_i)
dr2 <- fit2$draws(c("theta", "sigma", "nu"), format = "draws_df") %>% as_tibble()
dr3 <- fit3$draws("theta", format = "draws_df") %>% as_tibble()

res <- expand_grid(c = seq_along(season_levels), k = seq_along(shape_levels)) %>%
  pmap_dfr(function(c, k) {
    se <- season_levels[c]; sh <- shape_levels[k]
    th2 <- dr2[[sprintf("theta[%d,%d]", c, k)]]
    sE  <- dr2[[sprintf("sigma[%d]", cell_index$cell_i[cell_index$cell == paste("Effluent", se, sh)])]]
    sI  <- dr2[[sprintf("sigma[%d]", cell_index$cell_i[cell_index$cell == paste("Influent", se, sh)])]]
    ps2 <- ps_t(th2, sE, sI, dr2$nu)
    th3 <- dr3[[sprintf("theta[%d,%d]", c, k)]]
    ps3 <- ps_logis(th3)
    n_E <- sum(d_size$Season == se & d_size$shape == sh & d_size$eff == 1)
    n_I <- sum(d_size$Season == se & d_size$shape == sh & d_size$eff == 0)
    bind_rows(
      tibble(Season = se, shape = sh, n_I = n_I, n_E = n_E, Model = "Model 2 (t)",
             size_factor_median = 10^median(th2),
             size_factor_lo95 = 10^quantile(th2, 0.025),
             size_factor_hi95 = 10^quantile(th2, 0.975),
             p_larger_in_effluent = mean(th2 > 0), qsum(ps2)),
      tibble(Season = se, shape = sh, n_I = n_I, n_E = n_E, Model = "Model 3 (ordinal)",
             size_factor_median = NA_real_, size_factor_lo95 = NA_real_,
             size_factor_hi95 = NA_real_,
             p_larger_in_effluent = mean(th3 > 0), qsum(ps3))
    )
  }) %>%
  rename(PS_median = median, PS_lo66 = lo66, PS_hi66 = hi66, PS_lo95 = lo95, PS_hi95 = hi95) %>%
  mutate(Season = factor(Season, season_levels))

write_csv(res, "tables/mp_bayes/12_size_change.csv")
print(res %>% select(Season, shape, Model, n_I, n_E, size_factor_median,
                     size_factor_lo95, size_factor_hi95, p_larger_in_effluent,
                     PS_median, PS_lo95, PS_hi95), width = Inf)

p_res <- res %>%
  mutate(cell = paste(Season, shape, sprintf("(n: I %d, E %d)", n_I, n_E)),
         cell = fct_rev(factor(cell, unique(cell)))) %>%
  ggplot(aes(y = cell, colour = Model)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(xmin = PS_lo95, xmax = PS_hi95), linewidth = 0.6,
                 position = position_dodge(width = 0.5)) +
  geom_linerange(aes(xmin = PS_lo66, xmax = PS_hi66), linewidth = 1.6,
                 position = position_dodge(width = 0.5)) +
  geom_point(aes(x = PS_median), size = 2.6, position = position_dodge(width = 0.5)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_colour_manual(values = c(`Model 2 (t)` = "#0077b6", `Model 3 (ordinal)` = "#e76f51")) +
  labs(x = "P(effluent particle larger than influent particle)", y = NULL, colour = NULL,
       title = "Size change through the WWTP, by shape",
       subtitle = paste("Probability of superiority: 0.5 = no change, > 0.5 = larger in effluent.",
                        "\nPosterior median, 66% and 95% intervals. Fragment cells rest on 2 to 5 effluent particles.")) +
  theme_mp
ggsave("plots/mp_bayes/12b_size_change.jpg", p_res, width = 9, height = 5, dpi = 300)


# 7. POSTERIOR PREDICTIVE CHECKS ===============================================

# 7a. Model 2: does the fitted t reproduce each cell's 10th, 50th and 90th
# percentiles and its (lack of) multimodality? The dip statistic is used only
# if the diptest package is installed. A unimodal model that fails here would
# signal the mixture problem discussed for this analysis.
zrep <- fit2$draws("z_rep", format = "draws_matrix")
idx  <- sample(nrow(zrep), 400)
has_dip <- requireNamespace("diptest", quietly = TRUE)

cell_stats <- function(z) {
  out <- c(q10 = quantile(z, 0.1, names = FALSE), q50 = median(z),
           q90 = quantile(z, 0.9, names = FALSE))
  if (has_dip && length(z) >= 5) out <- c(out, dip = unname(diptest::dip(z)))
  out
}
cells <- unique(d_size$cell)
ppc2 <- map_dfr(cells, function(cl) {
  w <- which(d_size$cell == cl)
  obs <- cell_stats(d_size$z[w])
  rep <- t(sapply(idx, function(s) cell_stats(zrep[s, w])))
  tibble(cell = cl, stat = names(obs), observed = obs,
         lo95 = apply(rep, 2, quantile, 0.025), hi95 = apply(rep, 2, quantile, 0.975),
         lo66 = apply(rep, 2, quantile, 0.17),  hi66 = apply(rep, 2, quantile, 0.83),
         p_value = colMeans(sweep(rep, 2, obs, ">=")), n = length(w))
})
write_csv(ppc2, "tables/mp_bayes/12_ppc_model2.csv")
message("Model 2 PPC: ", sum(ppc2$observed >= ppc2$lo95 & ppc2$observed <= ppc2$hi95),
        " of ", nrow(ppc2), " cell statistics inside their 95% predictive interval.")

p_ppc2 <- ppc2 %>%
  mutate(cell = paste0(cell, " (n=", n, ")")) %>%
  ggplot(aes(y = cell)) +
  geom_linerange(aes(xmin = lo95, xmax = hi95), colour = "grey60", linewidth = 0.6) +
  geom_linerange(aes(xmin = lo66, xmax = hi66), colour = "grey40", linewidth = 1.6) +
  geom_point(aes(x = observed), colour = "#c1440e", size = 2.4) +
  facet_wrap(~ stat, scales = "free_x", nrow = 1) +
  labs(x = "Statistic of log10 size (dip: Hartigan's unimodality statistic)", y = NULL,
       title = "Model 2: posterior predictive check by cell",
       subtitle = "Grey: predictive 66% / 95% intervals. Red: observed.") +
  theme_mp
ggsave("plots/mp_bayes/12c_ppc_model2.jpg", p_ppc2, width = 12, height = 5, dpi = 300)

# 7b. Model 3: observed vs predicted proportion of particles in each class.
yrep3 <- fit3$draws("y_rep", format = "draws_matrix")
ppc3 <- map_dfr(cells, function(cl) {
  w <- which(d_size$cell == cl)
  obs <- tabulate(d_size$y_ord[w], length(class_labels)) / length(w)
  rep <- t(sapply(idx, function(s) tabulate(yrep3[s, w], length(class_labels)) / length(w)))
  tibble(cell = cl, class = factor(class_labels, class_labels), observed = obs,
         lo95 = apply(rep, 2, quantile, 0.025), hi95 = apply(rep, 2, quantile, 0.975),
         median = apply(rep, 2, median))
})
p_ppc3 <- ggplot(ppc3, aes(x = class)) +
  geom_linerange(aes(ymin = lo95, ymax = hi95), colour = "grey55", linewidth = 1.2) +
  geom_point(aes(y = observed), colour = "#c1440e", size = 2.2) +
  facet_wrap(~ cell, ncol = 4) +
  labs(x = "Size class (um)", y = "Proportion of particles",
       title = "Model 3: posterior predictive check",
       subtitle = "Grey: predictive 95% interval. Red: observed proportion.") +
  theme_mp + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave("plots/mp_bayes/12d_ppc_model3.jpg", p_ppc3, width = 11, height = 6, dpi = 300)


# 8. PSIS-LOO ==================================================================
loo2 <- loo_fit(fit2, "Model 2")
loo3 <- loo_fit(fit3, "Model 3")
lab <- paste(d_size$sample_id, d_size$shape, round(d_size$size_um))
ggsave("plots/mp_bayes/12e_loo_pareto_k.jpg",
       plot_pareto_k(loo2, lab, "Model 2: PSIS-LOO Pareto k") /
         plot_pareto_k(loo3, lab, "Model 3: PSIS-LOO Pareto k"),
       width = 9, height = 7, dpi = 300)


# 9. PRIOR SENSITIVITY =========================================================

grab_sens <- function(f, lab, vars) {
  f$summary(vars) %>% select(variable, median, q5, q95) %>% mutate(Prior = lab)
}
rename_cells <- function(v) str_replace_all(v, c(
  "\\[1,1\\]" = ": Winter fibre", "\\[1,2\\]" = ": Winter fragment",
  "\\[2,1\\]" = ": Summer fibre", "\\[2,2\\]" = ": Summer fragment"))

sens <- bind_rows(
  imap_dfr(prior_sets, function(pr, lab) {
    f <- if (lab == "2. Baseline") fit2 else fit_t(d_size, pr)
    if (lab != "2. Baseline") check_fit(f, paste("Model 2, prior", lab), c("theta", "tau_v"))
    grab_sens(f, lab, c("theta", "tau_v")) %>% mutate(Model = "Model 2")
  }),
  imap_dfr(prior_sets, function(pr, lab) {
    f <- if (lab == "2. Baseline") fit3 else fit_ord(d_size, pr)
    if (lab != "2. Baseline") check_fit(f, paste("Model 3, prior", lab), c("theta", "tau_v"))
    grab_sens(f, lab, c("theta", "tau_v")) %>% mutate(Model = "Model 3")
  })
) %>% mutate(variable = paste(Model, rename_cells(variable)))
write_csv(sens, "tables/mp_bayes/12_prior_sensitivity.csv")
ggsave("plots/mp_bayes/12f_prior_sensitivity.jpg",
       plot_prior_sensitivity(sens, "Models 2 and 3: prior sensitivity (theta on each model's scale)"),
       width = 12, height = 8, dpi = 300)


# 10. LEAVE-ONE-CAMPAIGN-OUT (Model 2) =========================================

loco <- map_dfr(season_levels, function(se) {
  d <- filter(d_size, Season == se)
  f <- fit_t(d, args = mcmc_args_loco)
  check_fit(f, paste("Model 2, only", se), c("theta", "tau_v"))
  draws_long(f, "theta") %>%
    transmute(Season = se, shape = shape_levels[j], th = value) %>%
    group_by(Season, shape) %>% summarise(qsum(th), .groups = "drop") %>%
    mutate(Fit = "Campaign alone")
}) %>%
  bind_rows(draws_long(fit2, "theta") %>%
              transmute(Season = season_levels[i], shape = shape_levels[j], th = value) %>%
              group_by(Season, shape) %>% summarise(qsum(th), .groups = "drop") %>%
              mutate(Fit = "Both campaigns")) %>%
  mutate(across(c(median, lo66, hi66, lo95, hi95), ~ 10^.x))   # size factor scale
write_csv(loco, "tables/mp_bayes/12_leave_one_campaign_out.csv")

p_loco <- ggplot(loco, aes(y = shape, x = median, colour = Fit)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_interval(position = position_dodge(width = 0.5)) +
  facet_wrap(~ factor(Season, season_levels), ncol = 1) +
  scale_x_log10() +
  scale_colour_manual(values = c(`Both campaigns` = "black", `Campaign alone` = "#2a78d6")) +
  labs(x = "Size factor effluent / influent (log scale)", y = NULL, colour = NULL,
       title = "Model 2: leave-one-campaign-out") +
  theme_mp
ggsave("plots/mp_bayes/12g_leave_one_campaign_out.jpg", p_loco, width = 8, height = 5, dpi = 300)


# Handoff ----------------------------------------------------------------------
write_csv(conv, "tables/mp_bayes/12_convergence.csv")
saveRDS(list(res = res, ppc2 = ppc2, ppc3 = ppc3, loo2 = loo2, loo3 = loo3,
             sens = sens, loco = loco, conv = conv, d_size = d_size),
        "cache/12_mp_size_models.rds")
