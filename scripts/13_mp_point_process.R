# ==============================================================================
# 13. MICROPLASTICS, MODEL 1 BIS: SIZE-SELECTIVE REMOVAL AS A POINT PROCESS
# ==============================================================================
# Question: is the change in particle size through the plant explained by the
# plant retaining particles of some sizes more than others (selective removal
# only), or do particles also change (e.g. fibres breaking)?
#
# The particles of a replicate are modelled as an inhomogeneous Poisson (Cox)
# process on x = log10(size), observed above the method's size limit z_min.
# Counts AND sizes enter one likelihood (this model subsumes Models 1 and 2;
# it is not additional evidence on top of them).
#
#   intensity  Lambda_rk(x) = V_r * exp(u_r) * N_ck * phi(x | mu_ck + w_r, sigma_ck) * T_ck(x)^E_r
#   likelihood L_rk = prod_i Lambda_rk(x_i) * exp( - integral_{z_min}^{inf} Lambda_rk(x) dx )
#
#   N_ck phi(.)   influent size spectrum (log-normal in size), season c, shape k
#   u_r, w_r      replicate effects on abundance and on location
#   T_ck(x)       transmission curve: effluent/influent intensity at size x
#                 (the "grade efficiency curve" of the plant, 1 - removal)
#
# Two hypotheses for T:
#   H0 (removal only): T(x) = logit^-1(a_ck + b_ck (x - x_bar)) in (0, 1).
#       Thinning theorem: independent retention of each particle with a
#       size-dependent probability turns a Poisson process into another one
#       with intensity Lambda(x) T(x). T <= 1 is the signature of removal only.
#   H1 (removal + generation): T(x) = exp(b0_ck + b1_ck (x - x_bar)), unbounded.
#       T(x) > 1 somewhere means particles of that size are created
#       (breakage, shedding from plant materials, or contamination).
#
# Why the bound matters: with a log-normal spectrum, a log-linear T and a pure
# size shift give identical effluent distributions (exponential tilting), so
# "the plant retains short fibres" and "fibres change length" cannot be told
# apart from sizes alone. The physical bound T <= 1 is what identifies H0.
#
# The integral has no closed form under H0; both hypotheses use the same
# trapezoidal quadrature (Warton & Shepherd 2010, Ann. Appl. Stat.) so their
# likelihoods are directly comparable.
#
# Diagnostics mirror 07: convergence guard, prior predictive (T curves),
# posterior predictive (counts and size quantiles), PSIS-LOO (by replicate x
# shape group) and H0 vs H1 comparison, prior sensitivity, sensitivity to
# z_min, leave-one-campaign-out, and the link with Model 2.
#
# Fragments rest on 2 to 5 effluent particles: their T curves are mostly
# prior and partial pooling, and are reported as such.
# ==============================================================================

source("scripts/mp_stan_helpers.R")


# 1. DATA ======================================================================

x_bar  <- 2.7                                   # centring of the slope (~500 um)
# Quadrature: 100 nodes from z_min to 5 (100 mm): spacing ~0.036 log10 units,
# an order of magnitude finer than the spectrum scales (~0.3), so the
# trapezoidal error is negligible.
q_grid <- function(zmin, zmax = 5, n = 100) {   # quadrature grid and weights
  x <- seq(zmin, zmax, length.out = n)
  w <- rep(diff(x)[1], n); w[c(1, n)] <- w[c(1, n)] / 2
  list(x = x, w = w)
}
x_plot <- seq(log10(30), log10(10000), length.out = 60)   # grid for T curves

# Observed size range of each season x shape (both stages pooled). max_T and
# the plotted curves are restricted to it: beyond the data the curve is an
# extrapolation of a straight line on the logit/log scale, and its maximum
# there says nothing about generation.
obs_range <- mp_parts %>% filter(!is.na(size_um)) %>%
  group_by(Season, shape) %>%
  summarise(lo = min(log10(size_um)), hi = max(log10(size_um)), .groups = "drop")

make_data_pp <- function(parts = mp_parts, counts = mp_counts, zmin = z_min,
                         H = 0L, pr = prior_sets$`2. Baseline`) {
  reps <- counts %>% distinct(rep_idx, Season, eff, V) %>%
    mutate(rep_i = as.integer(factor(rep_idx)),
           season_i = as.integer(factor(Season, levels = intersect(season_levels, Season))))
  grp <- counts %>% select(rep_idx, shape_idx) %>%
    left_join(reps, by = "rep_idx") %>%
    mutate(grp_i = row_number())
  p <- parts %>% left_join(select(grp, rep_idx, shape_idx, grp_i),
                           by = c("rep_idx", "shape_idx"))
  p_obs <- filter(p, !is.na(size_um))
  n_miss <- p %>% filter(is.na(size_um)) %>% count(grp_i) %>%
    right_join(select(grp, grp_i), by = "grp_i") %>% arrange(grp_i) %>%
    mutate(n = replace_na(n, 0L)) %>% pull(n)
  q <- q_grid(zmin)
  seasons_here <- intersect(season_levels, reps$Season)
  rng <- p_obs %>% group_by(Season, shape) %>%
    summarise(lo = min(log10(size_um)), hi = max(log10(size_um)), .groups = "drop")
  rng_mat <- function(col) {
    m <- matrix(NA_real_, length(seasons_here), length(shape_levels))
    for (r in seq_len(nrow(rng)))
      m[match(rng$Season[r], seasons_here), match(rng$shape[r], shape_levels)] <- rng[[col]][r]
    m
  }
  list(N = nrow(p_obs), U = nrow(grp), R = max(reps$rep_i), C = max(reps$season_i),
       K = length(shape_levels), Q = length(q$x), P = length(x_plot),
       z = log10(p_obs$size_um), grp = p_obs$grp_i,
       g_rep = as.array(grp$rep_i), g_season = as.array(grp$season_i),
       g_shape = as.array(grp$shape_idx), g_eff = as.array(grp$eff),
       g_logV = as.array(log(grp$V)), g_nmiss = as.array(n_miss),
       xq = q$x, wq = q$w, x_plot = x_plot, x_bar = x_bar, H = H,
       x_lo = rng_mat("lo"), x_hi = rng_mat("hi"),
       p_slope_sd = pr$slope_sd, p_int_sd = pr$int_sd, p_hyper_rate = pr$hyper_rate)
}

prior_sets <- list(
  `1. Wide`     = list(slope_sd = 2,   int_sd = 3,    hyper_rate = 0.5),
  `2. Baseline` = list(slope_sd = 1,   int_sd = 1.5,  hyper_rate = 1),
  `3. Narrow`   = list(slope_sd = 0.5, int_sd = 0.75, hyper_rate = 3)
)


# 2. STAN MODEL (H0 and H1 in one program, switched by data H) =================

stan_pp <- r"(
functions {
  // log transmission at x: H = 0 bounded logistic, H = 1 unbounded exponential
  real log_T(real x, real a, real b, real x_bar, int H) {
    real eta = a + b * (x - x_bar);
    return H == 0 ? log_inv_logit(eta) : eta;
  }
}
data {
  int<lower=1> N;                          // particles with a size
  int<lower=1> U;                          // replicate x shape groups
  int<lower=1> R;
  int<lower=1> C;
  int<lower=1> K;
  int<lower=2> Q;                          // quadrature nodes
  int<lower=2> P;                          // plotting grid
  vector[N] z;                             // log10 size
  array[N] int<lower=1, upper=U> grp;
  array[U] int<lower=1, upper=R> g_rep;
  array[U] int<lower=1, upper=C> g_season;
  array[U] int<lower=1, upper=K> g_shape;
  array[U] int<lower=0, upper=1> g_eff;
  vector[U] g_logV;
  array[U] int<lower=0> g_nmiss;           // particles counted but not measured
  vector[Q] xq;
  vector[Q] wq;
  vector[P] x_plot;
  matrix[C, K] x_lo;                       // observed size range, season x shape
  matrix[C, K] x_hi;
  real x_bar;
  int<lower=0, upper=1> H;
  real<lower=0> p_slope_sd;
  real<lower=0> p_int_sd;
  real<lower=0> p_hyper_rate;
}
parameters {
  matrix[C, K] logN;                       // influent abundance (items/L)
  matrix[C, K] mu;                         // influent spectrum location
  matrix<lower=0.05>[C, K] sigma;          // influent spectrum scale
  real a_bar;                              // transmission intercept (mean)
  real b_bar;                              // transmission slope (mean)
  matrix[C, K] a_z;
  matrix[C, K] b_z;
  real<lower=0> s_a;
  real<lower=0> s_b;
  vector[R] u_z;
  vector[R] w_z;
  real<lower=0> tau_u;
  real<lower=0> tau_w;
}
transformed parameters {
  matrix[C, K] a = a_bar + a_z * s_a;
  matrix[C, K] b = b_bar + b_z * s_b;
  vector[R] u = u_z * tau_u;
  vector[R] w = w_z * tau_w;
  vector[U] log_Lambda_tot;                // log expected count per group
  for (g in 1:U) {
    int c = g_season[g];
    int k = g_shape[g];
    vector[Q] lq;
    for (q in 1:Q)
      lq[q] = normal_lpdf(xq[q] | mu[c, k] + w[g_rep[g]], sigma[c, k])
              + (g_eff[g] == 1 ? log_T(xq[q], a[c, k], b[c, k], x_bar, H) : 0);
    log_Lambda_tot[g] = g_logV[g] + u[g_rep[g]] + logN[c, k] + log_sum_exp(lq + log(wq));
  }
}
model {
  to_vector(logN)  ~ normal(log(5), 1.5);
  to_vector(mu)    ~ normal(2.7, 0.5);
  to_vector(sigma) ~ normal(0.3, 0.3);
  a_bar ~ normal(0, p_int_sd);             // H0: logit scale; H1: log ratio
  b_bar ~ normal(0, p_slope_sd);           // per log10 unit of size; 0 = not selective
  to_vector(a_z) ~ std_normal();
  to_vector(b_z) ~ std_normal();
  s_a ~ exponential(p_hyper_rate);
  s_b ~ exponential(p_hyper_rate);
  u_z ~ std_normal();
  w_z ~ std_normal();
  tau_u ~ normal(0, 0.5);
  tau_w ~ normal(0, 0.2);
  // Poisson process likelihood: sum of log intensity at the particles minus
  // the integrated intensity; unmeasured particles contribute log(integral).
  for (n in 1:N) {
    int g = grp[n];
    int c = g_season[g];
    int k = g_shape[g];
    target += g_logV[g] + u[g_rep[g]] + logN[c, k]
              + normal_lpdf(z[n] | mu[c, k] + w[g_rep[g]], sigma[c, k])
              + (g_eff[g] == 1 ? log_T(z[n], a[c, k], b[c, k], x_bar, H) : 0);
  }
  target += -sum(exp(log_Lambda_tot)) + dot_product(to_vector(g_nmiss), log_Lambda_tot);
}
generated quantities {
  array[C, K] vector[P] T_plot;            // transmission curve on plotting grid
  matrix[C, K] max_T;                      // max over the OBSERVED size range
  matrix[C, K] removal;                    // % over all sizes > z_min
  matrix[C, K] shift_mean;                 // mean log10 size: effluent - influent
  vector[U] log_lik;                       // by replicate x shape group
  array[U] int n_rep;
  vector[N] z_rep;
  for (c in 1:C) for (k in 1:K) {
    vector[Q] f_in;
    vector[Q] f_out;
    for (p in 1:P) T_plot[c, k][p] = exp(log_T(x_plot[p], a[c, k], b[c, k], x_bar, H));
    // T is monotone in x, so its maximum over the observed range is at an end
    max_T[c, k] = exp(fmax(log_T(x_lo[c, k], a[c, k], b[c, k], x_bar, H),
                           log_T(x_hi[c, k], a[c, k], b[c, k], x_bar, H)));
    for (q in 1:Q) {
      f_in[q]  = exp(normal_lpdf(xq[q] | mu[c, k], sigma[c, k])) * wq[q];
      f_out[q] = f_in[q] * exp(log_T(xq[q], a[c, k], b[c, k], x_bar, H));
    }
    removal[c, k]    = 100 * (1 - sum(f_out) / sum(f_in));
    shift_mean[c, k] = dot_product(xq, f_out) / sum(f_out) - dot_product(xq, f_in) / sum(f_in);
  }
  {
    vector[U] ll = -exp(log_Lambda_tot) + to_vector(g_nmiss) .* log_Lambda_tot;
    for (n in 1:N) {
      int g = grp[n];
      int c = g_season[g];
      int k = g_shape[g];
      ll[g] += g_logV[g] + u[g_rep[g]] + logN[c, k]
               + normal_lpdf(z[n] | mu[c, k] + w[g_rep[g]], sigma[c, k])
               + (g_eff[g] == 1 ? log_T(z[n], a[c, k], b[c, k], x_bar, H) : 0);
    }
    log_lik = ll;
  }
  for (g in 1:U) n_rep[g] = poisson_log_rng(log_Lambda_tot[g]);
  // Size replicates: one draw per observed particle from its group's
  // normalised intensity (categorical over the quadrature grid + jitter).
  {
    real dx = xq[2] - xq[1];
    for (n in 1:N) {
      int g = grp[n];
      int c = g_season[g];
      int k = g_shape[g];
      vector[Q] lq;
      for (q in 1:Q)
        lq[q] = normal_lpdf(xq[q] | mu[c, k] + w[g_rep[g]], sigma[c, k])
                + (g_eff[g] == 1 ? log_T(xq[q], a[c, k], b[c, k], x_bar, H) : 0)
                + log(wq[q]);
      z_rep[n] = xq[categorical_rng(softmax(lq))] + uniform_rng(-dx / 2, dx / 2);
    }
  }
}
)"
mod_pp <- cmdstan_model(write_stan_file(stan_pp))

init_pp <- function(dd) {
  function() list(logN = matrix(log(5), dd$C, dd$K),
                  mu = matrix(rnorm(dd$C * dd$K, 2.6, 0.1), dd$C, dd$K),
                  sigma = matrix(0.3, dd$C, dd$K),
                  a_bar = 0, b_bar = 0, s_a = 0.2, s_b = 0.2,
                  tau_u = 0.1, tau_w = 0.05)
}

fit_pp <- function(H, pr = prior_sets$`2. Baseline`, zmin = z_min,
                   counts = mp_counts, parts = mp_parts, args = mcmc_args,
                   seed = 20240115) {
  dd <- make_data_pp(parts, counts, zmin, H, pr)
  do.call(mod_pp$sample, c(list(data = dd, seed = seed, init = init_pp(dd)), args))
}

hyp_lab <- c(`0` = "H0: removal only (T <= 1)", `1` = "H1: removal + generation")
pars_check <- c("logN", "mu", "sigma", "a", "b", "tau_u", "tau_w", "s_a", "s_b")

# Robustness refits (priors, z_min, single campaign) use half the sampling
# iterations of the main fits: they are compared on medians and 90% intervals,
# for which 4000 draws are ample.
mcmc_args_rob  <- modifyList(mcmc_args, list(iter_warmup = 1000, iter_sampling = 1000))
mcmc_args_rob1 <- modifyList(mcmc_args_loco, list(iter_warmup = 1000, iter_sampling = 1000))


# 3. PRIOR PREDICTIVE: TRANSMISSION CURVES =====================================

pp_prior <- prior_sets$`2. Baseline`
prior_curves <- map_dfr(0:1, function(H) {
  map_dfr(1:200, function(s) {
    a <- rnorm(1, 0, pp_prior$int_sd) + rnorm(1, 0, rexp(1, pp_prior$hyper_rate))
    b <- rnorm(1, 0, pp_prior$slope_sd) + rnorm(1, 0, rexp(1, pp_prior$hyper_rate))
    eta <- a + b * (x_plot - x_bar)
    Tx  <- if (H == 0) plogis(eta) else exp(eta)
    tibble(H = hyp_lab[as.character(H)], draw = s, x = x_plot, T = Tx)
  })
})
p_prior <- ggplot(prior_curves, aes(10^x, T, group = draw)) +
  geom_line(alpha = 0.12, colour = "#2a9d8f") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  scale_x_log10() + scale_y_log10() +
  coord_cartesian(ylim = c(0.005, 50)) +
  facet_wrap(~ H) +
  labs(x = "Particle size (um)", y = "Transmission T(x) = effluent / influent",
       title = "Model 1 bis: prior predictive transmission curves",
       subtitle = "Flat and sloped curves both plausible a priori; H1 allows T > 1") +
  theme_mp
ggsave("plots/mp_bayes/13a_prior_predictive.jpg", p_prior, width = 9, height = 4.5, dpi = 300)


# 4. FITS AND CONVERGENCE ======================================================

fits <- map(c(`0` = 0L, `1` = 1L), ~ fit_pp(.x))
conv <- imap_dfr(fits, ~ check_fit(.x, paste("Model 1 bis,", hyp_lab[.y]), pars_check))


# 5. RESULTS ===================================================================

# 5a. Transmission curves with the observed particle sizes underneath.
T_draws <- function(f) {
  f$draws("T_plot", format = "draws_df") %>% as_tibble() %>%
    select(starts_with("T_plot")) %>%
    mutate(.draw = row_number()) %>%
    pivot_longer(-.draw, values_to = "T") %>%
    mutate(idx = str_match(name, "\\[(\\d+),(\\d+),(\\d+)\\]"),
           Season = season_levels[as.integer(idx[, 2])],
           shape = shape_levels[as.integer(idx[, 3])],
           x = x_plot[as.integer(idx[, 4])]) %>%
    select(-idx, -name)
}
curves <- imap_dfr(fits, function(f, H) {
  T_draws(f) %>%
    left_join(obs_range, by = c("Season", "shape")) %>%
    filter(x >= lo - 0.05, x <= hi + 0.05) %>%
    select(-lo, -hi) %>%
    group_by(Season, shape, x) %>%
    summarise(qsum(log10(T)), .groups = "drop") %>%
    mutate(H = hyp_lab[H])
}) %>% mutate(Season = factor(Season, season_levels))
write_csv(curves, "tables/mp_bayes/13_transmission_curves.csv")

rug <- mp_parts %>% filter(!is.na(size_um)) %>%
  mutate(Season = factor(Season, season_levels),
         Stage = if_else(eff == 1, "Effluent", "Influent"))

p_T <- ggplot(curves, aes(10^x)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = H), alpha = 0.18) +
  geom_ribbon(aes(ymin = lo66, ymax = hi66, fill = H), alpha = 0.3) +
  geom_line(aes(y = median, colour = H), linewidth = 0.8) +
  geom_rug(data = rug, aes(x = size_um, linetype = Stage), sides = "b",
           alpha = 0.5, inherit.aes = FALSE, length = unit(0.04, "npc")) +
  facet_grid(shape ~ Season) +
  scale_x_log10(limits = c(30, 10000)) +
  scale_y_continuous(breaks = log10(c(0.01, 0.1, 0.5, 1, 2, 10)),
                     labels = c("0.01", "0.1", "0.5", "1", "2", "10")) +
  coord_cartesian(ylim = c(-2.2, 1.2)) +
  scale_colour_manual(values = setNames(c("#0077b6", "#e76f51"), hyp_lab), name = NULL) +
  scale_fill_manual(values = setNames(c("#0077b6", "#e76f51"), hyp_lab), name = NULL) +
  scale_linetype_manual(values = c(Influent = "solid", Effluent = "dotted"), name = "Particles") +
  labs(x = "Particle size (um)", y = "Transmission T(x) = effluent / influent (log scale)",
       title = "Size-selective transmission through the WWTP",
       subtitle = paste("T = 1: no removal; T < 1: retained; T > 1: generated.",
                        "Median, 66% and 95% bands, drawn over the observed size range.",
                        "\nTicks: measured particles.")) +
  theme_mp + theme(legend.box = "vertical")
ggsave("plots/mp_bayes/13b_transmission_curves.jpg", p_T, width = 10, height = 7, dpi = 300)

# 5b. Summary table: removal, slope, maximum T, selection-implied size shift.
summ <- imap_dfr(fits, function(f, H) {
  map_dfr(c("removal", "b", "max_T", "shift_mean"), function(v) {
    draws_long(f, v) %>%
      group_by(i, j) %>%
      summarise(median = median(value), lo95 = quantile(value, 0.025),
                hi95 = quantile(value, 0.975),
                p_positive = mean(value > if (v == "max_T") 1 else 0), .groups = "drop") %>%
      mutate(quantity = v)
  }) %>% mutate(H = hyp_lab[H])
}) %>%
  mutate(Season = season_levels[i], shape = shape_levels[j]) %>%
  select(H, quantity, Season, shape, median, lo95, hi95, p_positive)
write_csv(summ, "tables/mp_bayes/13_summary.csv")
print(summ %>% filter(shape == "fibre"), n = Inf)
# p_positive is P(T_max > 1) for max_T (evidence of generation under H1),
# P(slope > 0) for b (small particles retained preferentially) and
# P(shift > 0) for shift_mean (effluent larger on average).


# 6. POSTERIOR PREDICTIVE CHECKS ===============================================

dd0 <- make_data_pp(H = 0L)
grp_lab <- mp_counts %>% mutate(label = paste(sample_id, shape)) %>% pull(label)
ppc <- imap_dfr(fits, function(f, H) {
  nrep <- f$draws("n_rep", format = "draws_matrix")
  obs  <- mp_counts$y
  tibble(H = hyp_lab[H], label = grp_lab, Season = mp_counts$Season, observed = obs,
         lo95 = apply(nrep, 2, quantile, 0.025), hi95 = apply(nrep, 2, quantile, 0.975),
         lo66 = apply(nrep, 2, quantile, 0.17),  hi66 = apply(nrep, 2, quantile, 0.83))
})
message("PPC counts inside 95%: ",
        paste(names(table(ppc$H)), tapply(ppc$observed >= ppc$lo95 & ppc$observed <= ppc$hi95,
                                          ppc$H, sum), collapse = "; "), " (of 16)")

p_ppc_n <- ggplot(ppc, aes(y = fct_rev(label))) +
  geom_linerange(aes(xmin = lo95, xmax = hi95), colour = "grey60", linewidth = 0.6) +
  geom_linerange(aes(xmin = lo66, xmax = hi66), colour = "grey40", linewidth = 1.6) +
  geom_point(aes(x = observed, colour = Season), size = 2.2) +
  facet_wrap(~ H) +
  scale_colour_manual(values = pal_campaign) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 2, 5, 10, 20, 50)) +
  labs(x = "Particles counted (log1p)", y = NULL, title = "Model 1 bis: predictive check, counts") +
  theme_mp

# Size quantiles by stage x season x shape cell.
p_obs <- mp_parts %>% filter(!is.na(size_um)) %>%
  mutate(cell = paste(if_else(eff == 1, "Effluent", "Influent"), Season, shape),
         z = log10(size_um))
idx <- sample(nrow(fits[[1]]$draws("z_rep", format = "draws_matrix")), 300)
ppc_z <- imap_dfr(fits, function(f, H) {
  zr <- f$draws("z_rep", format = "draws_matrix")[idx, ]
  map_dfr(unique(p_obs$cell), function(cl) {
    w <- which(p_obs$cell == cl)
    st <- function(v) c(q10 = quantile(v, 0.1, names = FALSE), q50 = median(v),
                        q90 = quantile(v, 0.9, names = FALSE))
    rep <- t(apply(zr[, w, drop = FALSE], 1, st))
    tibble(H = hyp_lab[H], cell = paste0(cl, " (n=", length(w), ")"),
           stat = c("q10", "q50", "q90"), observed = st(p_obs$z[w]),
           lo95 = apply(rep, 2, quantile, 0.025), hi95 = apply(rep, 2, quantile, 0.975))
  })
})
p_ppc_z <- ggplot(ppc_z, aes(y = cell)) +
  geom_linerange(aes(xmin = lo95, xmax = hi95), colour = "grey55", linewidth = 1) +
  geom_point(aes(x = observed), colour = "#c1440e", size = 2) +
  facet_grid(H ~ stat, scales = "free_x") +
  labs(x = "log10 size", y = NULL, title = "Model 1 bis: predictive check, size quantiles") +
  theme_mp
ggsave("plots/mp_bayes/13c_ppc.jpg", p_ppc_n / p_ppc_z + plot_layout(heights = c(1, 1.3)),
       width = 12, height = 12, dpi = 300)
write_csv(bind_rows(ppc, ppc_z), "tables/mp_bayes/13_ppc.csv")


# 7. PSIS-LOO AND H0 vs H1 =====================================================
# Leave-one-group-out (16 replicate x shape groups). With so few groups, high
# Pareto k is expected and elpd differences are indicative, not decisive: the
# comparison is read together with P(max T > 1) under H1.

loos <- imap(fits, ~ loo_fit(.x, paste("Model 1 bis,", hyp_lab[.y])))
names(loos) <- hyp_lab[names(loos)]
cmp <- loo_compare(loos)
print(cmp)
write_csv(as_tibble(cmp, rownames = "model"), "tables/mp_bayes/13_loo_H0_vs_H1.csv")
ggsave("plots/mp_bayes/13d_loo_pareto_k.jpg",
       plot_pareto_k(loos[[1]], grp_lab, paste("Pareto k,", names(loos)[1])) /
         plot_pareto_k(loos[[2]], grp_lab, paste("Pareto k,", names(loos)[2])),
       width = 9, height = 7, dpi = 300)


# 8. PRIOR SENSITIVITY AND SENSITIVITY TO z_min ================================
# z_min is provisional (see mp_stan_helpers.R): refit with a lower limit of
# 15 um to show how much the curves depend on it.

sens_specs <- list(
  `1. Wide`         = list(pr = prior_sets$`1. Wide`,   zmin = z_min),
  `3. Narrow`       = list(pr = prior_sets$`3. Narrow`, zmin = z_min),
  `z_min = 15 um`   = list(pr = prior_sets$`2. Baseline`, zmin = log10(15))
)
sens <- map_dfr(0:1, function(H) {
  base <- fits[[as.character(H)]]$summary(c("b", "removal", "max_T")) %>%
    mutate(Prior = "2. Baseline")
  alt <- imap_dfr(sens_specs, function(s, lab) {
    f <- fit_pp(H, pr = s$pr, zmin = s$zmin, args = mcmc_args_rob)
    check_fit(f, paste("Model 1 bis", hyp_lab[as.character(H)], lab), pars_check)
    f$summary(c("b", "removal", "max_T")) %>% mutate(Prior = lab)
  })
  bind_rows(base, alt) %>% mutate(H = hyp_lab[as.character(H)])
}) %>%
  select(H, variable, median, q5, q95, Prior) %>%
  mutate(variable = str_replace_all(variable, c(
    "\\[1,1\\]" = ": Winter fibre", "\\[1,2\\]" = ": Winter fragment",
    "\\[2,1\\]" = ": Summer fibre", "\\[2,2\\]" = ": Summer fragment")))
write_csv(sens, "tables/mp_bayes/13_sensitivity.csv")

p_sens <- sens %>% filter(str_detect(variable, "fibre")) %>%
  mutate(variable = paste(variable, "|", str_extract(H, "^H\\d"))) %>%
  ggplot(aes(median, fct_rev(Prior), colour = Prior)) +
  geom_linerange(aes(xmin = q5, xmax = q95), linewidth = 1) +
  geom_point(size = 2.4) +
  facet_wrap(~ variable, scales = "free_x", ncol = 3) +
  scale_colour_manual(values = c("1. Wide" = "#2a9d8f", "2. Baseline" = "black",
                                 "3. Narrow" = "#e76f51", "z_min = 15 um" = "#7b5ea7")) +
  labs(x = "Posterior median and 90% interval", y = NULL,
       title = "Model 1 bis: sensitivity to priors and to z_min (fibres)") +
  theme_mp + theme(legend.position = "none")
ggsave("plots/mp_bayes/13e_sensitivity.jpg", p_sens, width = 12, height = 9, dpi = 300)


# 9. LEAVE-ONE-CAMPAIGN-OUT ====================================================

loco <- map_dfr(0:1, function(H) {
  map_dfr(season_levels, function(se) {
    f <- fit_pp(H, counts = filter(mp_counts, Season == se),
                parts = filter(mp_parts, Season == se), args = mcmc_args_rob1)
    check_fit(f, paste("Model 1 bis", hyp_lab[as.character(H)], "only", se), pars_check)
    f$summary(c("b", "removal", "max_T")) %>%
      mutate(Season = se, Fit = "Campaign alone")
  }) %>%
    mutate(variable = str_replace(variable, "\\[1,", "[x,")) %>%
    bind_rows(fits[[as.character(H)]]$summary(c("b", "removal", "max_T")) %>%
                mutate(Season = season_levels[as.integer(str_match(variable, "\\[(\\d)")[, 2])],
                       variable = str_replace(variable, "\\[\\d,", "[x,"),
                       Fit = "Both campaigns")) %>%
    mutate(H = hyp_lab[as.character(H)])
}) %>%
  mutate(shape = shape_levels[as.integer(str_match(variable, ",(\\d)\\]")[, 2])],
         quantity = str_remove(variable, "\\[.*")) %>%
  select(H, quantity, Season, shape, Fit, median, q5, q95)
write_csv(loco, "tables/mp_bayes/13_leave_one_campaign_out.csv")

p_loco <- loco %>% filter(shape == "fibre") %>%
  ggplot(aes(median, factor(Season, rev(season_levels)), colour = Fit)) +
  geom_linerange(aes(xmin = q5, xmax = q95), linewidth = 1,
                 position = position_dodge(width = 0.5)) +
  geom_point(size = 2.4, position = position_dodge(width = 0.5)) +
  facet_grid(str_extract(H, "^H\\d") ~ quantity, scales = "free_x") +
  scale_colour_manual(values = c(`Both campaigns` = "black", `Campaign alone` = "#2a78d6")) +
  labs(x = "Posterior median and 90% interval", y = NULL, colour = NULL,
       title = "Model 1 bis: leave-one-campaign-out (fibres)") +
  theme_mp
ggsave("plots/mp_bayes/13f_leave_one_campaign_out.jpg", p_loco, width = 11, height = 5.5, dpi = 300)


# 10. LINK WITH MODEL 2 ========================================================
# Under H0, the mean size shift is produced by selective removal alone
# (shift_mean). If Model 2's observed location shift (theta) agrees with it,
# selection is sufficient to explain the size change; if not, something else
# (transformation) is needed. Both are on the log10 size scale.

if (file.exists("cache/12_mp_size_models.rds")) {
  m2 <- readRDS("cache/12_mp_size_models.rds")$res %>%
    filter(Model == "Model 2 (t)") %>%
    transmute(Season = as.character(Season), shape,
              Source = "Model 2: observed shift (location)",
              median = log10(size_factor_median),
              lo95 = log10(size_factor_lo95), hi95 = log10(size_factor_hi95))
  sel <- summ %>% filter(quantity == "shift_mean", str_detect(H, "^H0")) %>%
    transmute(Season, shape, Source = "Model 1 bis H0: shift implied by selective removal",
              median, lo95, hi95)
  link <- bind_rows(m2, sel) %>% mutate(Season = factor(Season, season_levels))
  write_csv(link, "tables/mp_bayes/13_link_with_model2.csv")
  p_link <- ggplot(link, aes(10^median, shape, colour = Source)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_linerange(aes(xmin = 10^lo95, xmax = 10^hi95), linewidth = 0.8,
                   position = position_dodge(width = 0.5)) +
    geom_point(size = 2.6, position = position_dodge(width = 0.5)) +
    facet_wrap(~ Season, ncol = 1) +
    scale_x_log10() +
    scale_colour_manual(values = c("#0077b6", "#e76f51")) +
    labs(x = "Size factor effluent / influent (95% interval)", y = NULL, colour = NULL,
         title = "Is the size change explained by selective removal alone?") +
    theme_mp + theme(legend.direction = "vertical")
  ggsave("plots/mp_bayes/13g_link_with_model2.jpg", p_link, width = 8, height = 5.5, dpi = 300)
}


# Handoff ----------------------------------------------------------------------
write_csv(conv, "tables/mp_bayes/13_convergence.csv")
saveRDS(list(curves = curves, summ = summ, loo_compare = cmp, sens = sens,
             loco = loco, conv = conv),
        "cache/13_mp_point_process.rds")
