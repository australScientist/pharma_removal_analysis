# ==============================================================================
# 11. MICROPLASTICS, MODEL 1: REMOVAL BY SHAPE FROM PARTICLE COUNTS
# ==============================================================================
# Hierarchical negative-binomial model of particle counts per replicate and
# shape, with filtered volume as exposure. Replaces the exact-Poisson interval
# of 10_removal_other_blocks.R, which ignored between-replicate variation.
#
#   y[r,k]        ~ NegBinomial2(mu[r,k], phi)
#   log mu[r,k]   = log V[r] + alpha[c,k] + beta[c,k] * E[r] + u[r]
#   u[r]          ~ Normal(0, tau_u)                 replicate (sampling event)
#   beta[c,k]     = beta_bar + delta[c,k],  delta ~ Normal(0, sigma_beta)
#
#   r = replicate (8: 2 stages x 2 seasons x A/B), c = season, k = shape
#   (fibre, fragment), E[r] = 1 for effluent.
#
# alpha[c,k] is the log influent concentration (items/L) of shape k; beta[c,k]
# the log effluent/influent ratio. Removal[c,k] = 100 * (1 - exp(beta[c,k])),
# the same metric and scale as the pharmaceuticals (07_censored_model.R).
# beta is partially pooled over the 4 season x shape cells so fragments
# (2 to 5 particles in the effluent) borrow strength from fibres.
#
# Diagnostics mirror 07: convergence guard, prior predictive, posterior
# predictive, PSIS-LOO with Pareto k, prior sensitivity, leave-one-campaign-out,
# plus a comparison with the descriptive estimate from 10.
#
# Caveats to state in the text: volumes are back-calculated (08), influent and
# effluent are grab samples (not the same parcel of water), and with 2
# replicates per cell tau_u is weakly identified (hence the prior sensitivity).
# ==============================================================================

source("scripts/mp_stan_helpers.R")


# 1. STAN MODEL ================================================================

stan_code <- r"(
data {
  int<lower=1> N;                          // replicate x shape observations
  int<lower=1> R;                          // replicates
  int<lower=1> C;                          // seasons
  int<lower=1> K;                          // shapes
  array[N] int<lower=0> y;                 // particle count
  array[N] int<lower=1, upper=R> rep;
  array[N] int<lower=1, upper=C> season;
  array[N] int<lower=1, upper=K> shape;
  vector[N] eff;                           // 0 = influent, 1 = effluent
  vector[N] logV;                          // log filtered volume (L)
  // Priors as data: one compiled model serves every sensitivity refit.
  real<lower=0> p_beta_sd;
  real<lower=0> p_sigb_rate;
  real<lower=0> p_tau_sd;
  real<lower=0> p_phi_sd;
}
parameters {
  matrix[C, K] alpha;                      // log influent conc. (items/L)
  real beta_bar;                           // mean log E/I ratio
  matrix[C, K] delta_z;
  real<lower=0> sigma_beta;
  vector[R] u_z;
  real<lower=0> tau_u;
  real<lower=0> inv_sqrt_phi;
}
transformed parameters {
  matrix[C, K] beta = beta_bar + delta_z * sigma_beta;   // non-centred
  vector[R] u = u_z * tau_u;
  real phi = inv_square(inv_sqrt_phi);
}
model {
  to_vector(alpha)   ~ normal(log(5), 1.5);
  beta_bar           ~ normal(0, p_beta_sd);  // centred on NO removal
  to_vector(delta_z) ~ std_normal();
  sigma_beta         ~ exponential(p_sigb_rate);
  u_z                ~ std_normal();
  tau_u              ~ normal(0, p_tau_sd);
  inv_sqrt_phi       ~ normal(0, p_phi_sd);
  {
    vector[N] eta;
    for (n in 1:N)
      eta[n] = logV[n] + alpha[season[n], shape[n]]
               + beta[season[n], shape[n]] * eff[n] + u[rep[n]];
    y ~ neg_binomial_2_log(eta, phi);
  }
}
generated quantities {
  matrix[C, K] removal;                    // % by season and shape
  vector[C] log_ratio_total;               // all shapes, influent-weighted
  vector[C] removal_total;
  vector[C] frag_vs_fibre;                 // log of relative transmission
  vector[N] log_lik;
  array[N] int y_rep;
  for (c in 1:C) {
    for (k in 1:K) removal[c, k] = 100 * (1 - exp(beta[c, k]));
    log_ratio_total[c] = log_sum_exp(alpha[c]' + beta[c]') - log_sum_exp(alpha[c]');
    removal_total[c] = 100 * (1 - exp(log_ratio_total[c]));
    if (K >= 2) frag_vs_fibre[c] = beta[c, 2] - beta[c, 1];
    else frag_vs_fibre[c] = 0;
  }
  for (n in 1:N) {
    real eta = logV[n] + alpha[season[n], shape[n]]
               + beta[season[n], shape[n]] * eff[n] + u[rep[n]];
    log_lik[n] = neg_binomial_2_log_lpmf(y[n] | eta, phi);
    y_rep[n]   = neg_binomial_2_log_rng(eta, phi);
  }
}
)"

mod_count <- cmdstan_model(write_stan_file(stan_code))

prior_sets <- list(
  `1. Wide`     = list(beta_sd = 3,    sigb_rate = 0.3, tau_sd = 1.5, phi_sd = 2),
  `2. Baseline` = list(beta_sd = 1.5,  sigb_rate = 1,   tau_sd = 0.5, phi_sd = 1),
  `3. Narrow`   = list(beta_sd = 0.75, sigb_rate = 3,   tau_sd = 0.2, phi_sd = 0.5)
)

# Data builder; re-indexes replicates and seasons so the same code serves the
# leave-one-campaign-out fits.
make_data <- function(d, pr = prior_sets$`2. Baseline`) {
  d <- d %>% mutate(rep_i = as.integer(factor(rep_idx)),
                    season_i = as.integer(factor(Season, levels = intersect(season_levels, Season))))
  list(N = nrow(d), R = max(d$rep_i), C = max(d$season_i), K = length(shape_levels),
       y = d$y, rep = d$rep_i, season = d$season_i, shape = d$shape_idx,
       eff = d$eff, logV = log(d$V),
       p_beta_sd = pr$beta_sd, p_sigb_rate = pr$sigb_rate,
       p_tau_sd = pr$tau_sd, p_phi_sd = pr$phi_sd)
}

fit_count <- function(d, pr = prior_sets$`2. Baseline`, seed = 20240115, args = mcmc_args) {
  do.call(mod_count$sample, c(list(data = make_data(d, pr), seed = seed), args))
}


# 2. PRIOR PREDICTIVE CHECK ====================================================
# What removals and what effluent/influent count ratios do the priors imply
# before seeing data? The removal prior must put mass on both sides of zero.

n_pr <- 8000
prior_pred <- tibble(beta_bar = rnorm(n_pr, 0, prior_sets$`2. Baseline`$beta_sd),
                     sigma_beta = rexp(n_pr, prior_sets$`2. Baseline`$sigb_rate)) %>%
  mutate(beta = beta_bar + rnorm(n_pr, 0, sigma_beta),
         lr10 = beta / log(10))
message(sprintf("Prior removal (one cell): median %.0f%%, 90%% interval %.0f%% to %.0f%%",
                median(100 * (1 - exp(prior_pred$beta))),
                quantile(100 * (1 - exp(prior_pred$beta)), 0.05),
                quantile(100 * (1 - exp(prior_pred$beta)), 0.95)))

p_prior <- ggplot(prior_pred, aes(lr10)) +
  geom_density(fill = "#2a9d8f", alpha = 0.4, colour = NA) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  scale_x_removal(limits = c(-3, 2)) +
  labs(x = "Removal implied by the prior (log ratio scale)", y = "Density",
       title = "Model 1: prior predictive",
       subtitle = "Centred on no removal; mass on both sides of zero") +
  theme_mp
ggsave("plots/mp_bayes/11a_prior_predictive.jpg", p_prior, width = 7, height = 4.5, dpi = 300)


# 3. FIT AND CONVERGENCE =======================================================

fit <- fit_count(mp_counts)
conv <- check_fit(fit, "Model 1 (counts)",
                  c("alpha", "beta_bar", "sigma_beta", "tau_u", "phi", "beta"))


# 4. RESULTS ===================================================================

beta_draws <- draws_long(fit, "beta") %>%
  transmute(.draw, Season = season_levels[i], shape = shape_levels[j], lr = value)
tot_draws <- draws_long(fit, "log_ratio_total") %>%
  transmute(.draw, Season = season_levels[i], shape = "all (total)", lr = value)

res <- bind_rows(beta_draws, tot_draws) %>%
  group_by(Season, shape) %>%
  summarise(qsum(lr / log(10)),
            ratio_median = exp(median(lr)),
            removal_median = 100 * (1 - exp(median(lr))),
            removal_lo95 = 100 * (1 - exp(quantile(lr, 0.975))),   # bounds swap
            removal_hi95 = 100 * (1 - exp(quantile(lr, 0.025))),
            p_negative = mean(lr > 0),                             # P(E > I)
            .groups = "drop") %>%
  mutate(Season = factor(Season, season_levels),
         shape = factor(shape, c("fibre", "fragment", "all (total)"))) %>%
  arrange(Season, shape)

write_csv(res, "tables/mp_bayes/11_removal_counts.csv")
print(res %>% select(Season, shape, ratio_median, removal_median,
                     removal_lo95, removal_hi95, p_negative))

# Relative transmission of fragments vs fibres: < 0 means fragments are
# retained preferentially (the mixture "weights" change through the plant).
fvf <- draws_long(fit, "frag_vs_fibre") %>%
  group_by(Season = factor(season_levels[i], season_levels)) %>%
  summarise(ratio_frag_over_fibre = exp(median(value)),
            lo95 = exp(quantile(value, 0.025)), hi95 = exp(quantile(value, 0.975)),
            p_fragments_retained_more = mean(value < 0), .groups = "drop")
write_csv(fvf, "tables/mp_bayes/11_fragment_vs_fibre_transmission.csv")
print(fvf)

p_res <- ggplot(res, aes(y = fct_rev(shape), x = median, colour = Season)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_interval(position = position_dodge(width = 0.5)) +
  scale_x_removal(limits = c(-2.6, 1.2)) +
  scale_colour_manual(values = pal_campaign) +
  labs(x = "Apparent removal (%), log concentration-ratio scale", y = NULL,
       title = "Microplastic removal in the WWTP (Model 1)",
       subtitle = "Posterior median, 66% and 95% credible intervals") +
  theme_mp
ggsave("plots/mp_bayes/11b_removal_by_shape.jpg", p_res, width = 8, height = 4.5, dpi = 300)


# 5. POSTERIOR PREDICTIVE CHECK ================================================
# Observed count per replicate x shape against its posterior predictive
# interval. Points outside the 95% band flag replicates the model cannot
# reproduce (e.g. an outlying replicate or a volume problem).

yrep <- fit$draws("y_rep", format = "draws_matrix")
ppc <- mp_counts %>%
  mutate(obs_i = row_number(),
         lo95 = apply(yrep, 2, quantile, 0.025), hi95 = apply(yrep, 2, quantile, 0.975),
         lo66 = apply(yrep, 2, quantile, 0.17),  hi66 = apply(yrep, 2, quantile, 0.83),
         median = apply(yrep, 2, median),
         label = paste(sample_id, shape),
         inside95 = y >= lo95 & y <= hi95)
message("PPC: ", sum(ppc$inside95), " of ", nrow(ppc),
        " observed counts inside their 95% predictive interval.")

p_ppc <- ggplot(ppc, aes(y = fct_rev(label))) +
  geom_linerange(aes(xmin = lo95, xmax = hi95), colour = "grey60", linewidth = 0.6) +
  geom_linerange(aes(xmin = lo66, xmax = hi66), colour = "grey40", linewidth = 1.6) +
  geom_point(aes(x = y, colour = Season), size = 2.6) +
  scale_colour_manual(values = pal_campaign) +
  scale_x_continuous(trans = "log1p", breaks = c(0, 1, 2, 5, 10, 20, 50, 100)) +
  labs(x = "Particles counted (log1p scale)", y = NULL,
       title = "Model 1: posterior predictive check",
       subtitle = "Grey: predictive 66% / 95% intervals. Points: observed counts.") +
  theme_mp
ggsave("plots/mp_bayes/11c_ppc_counts.jpg", p_ppc, width = 8, height = 6, dpi = 300)


# 6. PSIS-LOO ==================================================================
# 16 observations, each replicate effect informed by only two of them: high
# Pareto k is expected (dropping one observation changes its replicate's
# effect), not by itself a sign of misfit. Report the count, do not lean on
# elpd for inference.
loo_m1 <- loo_fit(fit, "Model 1")
ggsave("plots/mp_bayes/11d_loo_pareto_k.jpg",
       plot_pareto_k(loo_m1, ppc$label, "Model 1: PSIS-LOO Pareto k"),
       width = 8, height = 4.5, dpi = 300)


# 7. PRIOR SENSITIVITY =========================================================

fits_sens <- imap(prior_sets[c("1. Wide", "3. Narrow")], ~ fit_count(mp_counts, .x))
fits_sens$`2. Baseline` <- fit

sens <- imap_dfr(fits_sens, function(f, lab) {
  check_fit(f, paste("Model 1, prior", lab), c("beta", "tau_u"))
  f$summary(c("beta", "removal_total", "tau_u", "sigma_beta")) %>%
    select(variable, median, q5, q95) %>% mutate(Prior = lab)
}) %>%
  mutate(variable = str_replace_all(variable, c(
    "beta\\[1,1\\]" = "log E/I: Winter fibre", "beta\\[1,2\\]" = "log E/I: Winter fragment",
    "beta\\[2,1\\]" = "log E/I: Summer fibre", "beta\\[2,2\\]" = "log E/I: Summer fragment",
    "removal_total\\[1\\]" = "Total removal %: Winter",
    "removal_total\\[2\\]" = "Total removal %: Summer")))
write_csv(sens, "tables/mp_bayes/11_prior_sensitivity.csv")
ggsave("plots/mp_bayes/11e_prior_sensitivity.jpg",
       plot_prior_sensitivity(sens, "Model 1: prior sensitivity"),
       width = 11, height = 6, dpi = 300)


# 8. LEAVE-ONE-CAMPAIGN-OUT ====================================================
# Each campaign fitted alone. If a campaign's estimate moves materially when
# the other campaign is removed, the pooled estimate is borrowing from it
# (through sigma_beta, phi and tau_u) and should be read with that in mind.

loco <- map_dfr(season_levels, function(se) {
  d <- filter(mp_counts, Season == se)
  f <- fit_count(d, args = mcmc_args_loco)
  check_fit(f, paste("Model 1, only", se), c("beta", "tau_u"))
  draws_long(f, "beta") %>%
    transmute(Season = se, shape = shape_levels[j], lr = value) %>%
    group_by(Season, shape) %>% summarise(qsum(lr / log(10)), .groups = "drop") %>%
    mutate(Fit = "Campaign alone")
}) %>%
  bind_rows(res %>% filter(shape != "all (total)") %>%
              mutate(across(c(Season, shape), as.character), Fit = "Both campaigns") %>%
              select(Season, shape, median, lo66, hi66, lo95, hi95, Fit))
write_csv(loco, "tables/mp_bayes/11_leave_one_campaign_out.csv")

p_loco <- ggplot(loco, aes(y = shape, x = median, colour = Fit)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_interval(position = position_dodge(width = 0.5)) +
  facet_wrap(~ factor(Season, season_levels), ncol = 1) +
  scale_x_removal(limits = c(-2.6, 1.2)) +
  scale_colour_manual(values = c(`Both campaigns` = "black", `Campaign alone` = "#2a78d6")) +
  labs(x = "Apparent removal (%)", y = NULL, colour = NULL,
       title = "Model 1: leave-one-campaign-out") +
  theme_mp
ggsave("plots/mp_bayes/11f_leave_one_campaign_out.jpg", p_loco, width = 8, height = 5, dpi = 300)


# 9. COMPARISON WITH THE DESCRIPTIVE ESTIMATE (10) =============================
# Same quantity (total removal per season) from the exact Poisson interval in
# 10 vs this model. The model interval should be wider: it adds the
# between-replicate variation the Poisson interval ignored.

if (file.exists("cache/10_removal.rds")) {
  desc <- readRDS("cache/10_removal.rds")$removal_mp %>%
    transmute(Season = as.character(Season), Approach = "Exact Poisson (script 10)",
              median = log10(ratio), lo95 = log10(ratio_lo), hi95 = log10(ratio_hi),
              lo66 = NA_real_, hi66 = NA_real_)
  cmp <- bind_rows(desc,
                   res %>% filter(shape == "all (total)") %>%
                     transmute(Season = as.character(Season),
                               Approach = "Hierarchical NB (Model 1)",
                               median, lo66, hi66, lo95, hi95))
  write_csv(cmp, "tables/mp_bayes/11_comparison_with_descriptive.csv")
  p_cmp <- ggplot(cmp, aes(y = factor(Season, rev(season_levels)), x = median, colour = Approach)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_linerange(aes(xmin = lo95, xmax = hi95), linewidth = 0.7,
                   position = position_dodge(width = 0.5)) +
    geom_point(size = 2.6, position = position_dodge(width = 0.5)) +
    scale_x_removal(limits = c(-2, 1)) +
    scale_colour_manual(values = c(`Exact Poisson (script 10)` = "grey55",
                                   `Hierarchical NB (Model 1)` = "#0077b6")) +
    labs(x = "Total apparent removal (%), 95% interval", y = NULL, colour = NULL,
         title = "Model 1 vs descriptive estimate") +
    theme_mp
  ggsave("plots/mp_bayes/11g_comparison_descriptive.jpg", p_cmp, width = 8, height = 3.5, dpi = 300)
}


# Handoff ----------------------------------------------------------------------
write_csv(conv, "tables/mp_bayes/11_convergence.csv")
saveRDS(list(res = res, fvf = fvf, loo = loo_m1, sens = sens, loco = loco,
             conv = conv, mp_counts = mp_counts),
        "cache/11_mp_count_model.rds")
