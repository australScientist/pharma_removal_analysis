# ==============================================================================
# 07. CENSORED LOG-NORMAL MODEL (recommended primary analysis) AND DIAGNOSTICS
# ==============================================================================
source("scripts/00_setup.R")
list2env(readRDS("cache/01_data_prep.rds"), envir = environment())

# Mirrors the tracer list in 04_quantitative_model.R, used only for the
# cross-check at the end of this script.
tracers <- c("acetaminophen", "caffeine", "sulfamethoxazole", "atenolol")

# Models concentrations directly on the log scale with a censored likelihood
# rather than collapsing them into ordinal categories: "<LOD" contributes
# P(C < LOD), "<LOQ" contributes P(LOD < C < LOQ). Standard treatment for
# left-censored environmental data (Helsel 2012).
#
# Influent values are themselves censored, so effluent is never regressed on
# influent concentration (a censored predictor is an errors-in-variables
# problem a censored likelihood cannot handle). Instead every measurement is a
# response and treatment stage is a predictor:
#
#   log C ~ Normal(mu, sigma)
#   mu = a + a_cpd[j] + (b_eff + b_cpd[j]) * effluent + b_summer * summer
#
# Removal for compound j is 1 - exp(b_eff + b_cpd[j]); every observation
# contributes and nothing is a censored predictor. This also removes the LOD
# comparability problem the ordinal analysis has to work around: each
# observation carries its own campaign-specific censoring bound, so no
# harmonisation or ordinal scale is needed, and season is no longer confounded
# with analytical sensitivity.
#
# Fitted directly with cmdstanr rather than brms: brms converts CmdStan output
# to an rstan stanfit object even under backend = "cmdstanr", and an
# rstan/StanHeaders version mismatch throws "invalid names for slots of class
# stanfit". Going straight to cmdstanr avoids the rstan dependency entirely.

library(cmdstanr)
library(posterior)

# Compounds quantified at least once in the plant. One never quantified
# anywhere carries no information about its own removal ratio (it would
# shrink entirely to the population mean).
cens_keep <- data_long %>%
  filter(Site %in% c("RWI", "RWE"), !is.na(suppressWarnings(as.numeric(raw)))) %>%
  distinct(Compound) %>% pull(Compound)
message("Compounds in censored model: ", length(cens_keep))
message("Excluded (never quantified in RWI/RWE): ",
        paste(setdiff(compounds_keep, cens_keep), collapse = ", "))
# Caffeine re-enters here: dropped from the CATPCA for zero ordinal variance,
# it is the best tracer available on the concentration scale.

d_cens <- data_long %>%
  filter(Site %in% c("RWI", "RWE"), Compound %in% cens_keep) %>%
  mutate(
    conc = suppressWarnings(as.numeric(raw)),
    cen  = case_when(!is.na(conc)                ~ 0L,   # quantified
                     raw == "<LOD"               ~ 1L,   # left censored
                     raw %in% c("<LOQ", "<LLOQ") ~ 2L,   # interval censored
                     TRUE                        ~ NA_integer_),
    y  = case_when(cen == 0L ~ log(conc),   # observed value
                   TRUE      ~ log(LOD)),   # lower bound / left-censoring point
    y2 = if_else(cen == 2L, log(LOQ), log(LOD) + 1)       # upper bound (interval only)
  ) %>%
  drop_na(cen, y, y2) %>%
  # Two codings are in play and must not be mixed: `cen` (for Stan: 0 =
  # quantified, 1 = left censored, 2 = interval) vs `cat_obs` (for plotting:
  # 0 = <LOD, 1 = <LOQ, 2 = quantified, matching lab3c).
  mutate(cat_obs = case_when(cen == 1L ~ 0L, cen == 2L ~ 1L, cen == 0L ~ 2L)) %>%
  mutate(cpd_idx   = as.integer(as.factor(Compound)),
         # Sampling-event index (compound x campaign): influent and effluent
         # from the same event share a baseline level.
         event_idx = as.integer(as.factor(paste(Compound, Season))))

compound_levels <- levels(as.factor(d_cens$Compound))
message("Observations: ", nrow(d_cens))
print(count(d_cens, Site, cen))
stopifnot(all(d_cens$y2[d_cens$cen == 2L] > d_cens$y[d_cens$cen == 2L]))

# Compound-specific residual SD, rather than one shared sigma: unpooled fits
# give residual SDs from 0.25 (acetaminophen, caffeine, sulfamethoxazole —
# 8/8 quantified) to 3.7 (ciprofloxacin — 2/8 quantified). A single shared
# sigma is dragged up by the barely-detected compounds, swamping the
# per-compound signal and shrinking every compound to the population mean.
# Letting sigma vary by compound (itself hierarchical, so sparse compounds
# borrow strength) decouples well-measured compounds from noisy ones. Priors
# are loosened accordingly: log removal ratios span roughly -3.3
# (acetaminophen) to +1.1 (carbamazepine), so sigma_b needs room above 1.
stan_code <- '
data {
  int<lower=1> N;
  int<lower=1> J;
  int<lower=1> E;
  array[N] int<lower=1, upper=J> cpd;
  array[N] int<lower=1, upper=E> event;   // compound x campaign
  vector[N] eff;                          // 0 = influent, 1 = effluent
  array[N] int<lower=0, upper=2> cen;     // 0 none, 1 left, 2 interval
  vector[N] y;                            // log value, or log(LOD)
  vector[N] y2;                           // log(LOQ), interval rows only
  // Priors passed as data so one compiled model serves every
  // prior-sensitivity refit without recompiling.
  real p_beff_mu;
  real<lower=0> p_beff_sd;
  real<lower=0> p_sigb_rate;
  real<lower=0> p_tau_rate;
}
parameters {
  real a;                                 // mean event baseline (log ng/L)
  real b_eff;                             // mean log removal ratio
  vector[E] u_z;                          // event baselines
  vector[J] b_cpd_z;                      // compound removal offsets
  vector[J] s_cpd_z;                      // compound residual SDs
  real<lower=0> sigma_u;
  real<lower=0> sigma_b;
  real log_sigma_bar;
  real<lower=0> tau_sigma;
}
transformed parameters {
  vector[E] u     = a + u_z * sigma_u;    // non-centred
  vector[J] b_cpd = b_cpd_z * sigma_b;
  vector<lower=0>[J] sigma = exp(log_sigma_bar + s_cpd_z * tau_sigma);
}
model {
  a             ~ normal(4, 3);           // log ng/L scale
  b_eff         ~ normal(p_beff_mu, p_beff_sd);   // wide: must admit negative removal
  u_z           ~ std_normal();
  b_cpd_z       ~ std_normal();
  s_cpd_z       ~ std_normal();
  sigma_u       ~ exponential(0.5);       // baselines span several log units
  sigma_b       ~ exponential(p_sigb_rate);
  log_sigma_bar ~ normal(-0.5, 1);        // median sigma ~0.6
  tau_sigma     ~ exponential(p_tau_rate);

  for (n in 1:N) {
    real mu = u[event[n]] + (b_eff + b_cpd[cpd[n]]) * eff[n];
    real sg = sigma[cpd[n]];
    if (cen[n] == 0)
      target += normal_lpdf(y[n] | mu, sg);
    else if (cen[n] == 1)
      target += normal_lcdf(y[n] | mu, sg);                // P(C < LOD)
    else
      target += log_diff_exp(normal_lcdf(y2[n] | mu, sg),
                             normal_lcdf(y[n]  | mu, sg)); // P(LOD < C < LOQ)
  }
}
generated quantities {
  vector[J] log_ratio;                    // log(C_effluent / C_influent)
  vector[J] removal;
  real removal_bar = 100 * (1 - exp(b_eff));
  vector[N] log_lik;                      // for PSIS-LOO
  vector[N] y_rep;                        // for the posterior predictive check
  for (j in 1:J) {
    log_ratio[j] = b_eff + b_cpd[j];
    removal[j]   = 100 * (1 - exp(log_ratio[j]));
  }
  for (n in 1:N) {
    real mu = u[event[n]] + (b_eff + b_cpd[cpd[n]]) * eff[n];
    real sg = sigma[cpd[n]];
    y_rep[n] = normal_rng(mu, sg);        // latent scale; censoring applied in R
    if (cen[n] == 0)
      log_lik[n] = normal_lpdf(y[n] | mu, sg);
    else if (cen[n] == 1)
      log_lik[n] = normal_lcdf(y[n] | mu, sg);
    else
      log_lik[n] = log_diff_exp(normal_lcdf(y2[n] | mu, sg),
                                normal_lcdf(y[n]  | mu, sg));
  }
}
'

mod_cens <- cmdstan_model(write_stan_file(stan_code))

# Data builder so every prior-sensitivity refit below is a one-liner.
make_stan_data <- function(d, beff_mu = -0.7, beff_sd = 1.5,
                           sigb_rate = 0.5, tau_rate = 1) {
  list(N = nrow(d), J = max(d$cpd_idx), E = max(d$event_idx),
       cpd = d$cpd_idx, event = d$event_idx,
       eff = as.numeric(d$Site == "RWE"),
       cen = d$cen, y = d$y, y2 = d$y2,
       p_beff_mu = beff_mu, p_beff_sd = beff_sd,
       p_sigb_rate = sigb_rate, p_tau_rate = tau_rate)
}

fit_censored <- function(d, ..., seed = 20240115) {
  mod_cens$sample(data = make_stan_data(d, ...),
                  chains = 4, parallel_chains = 4,
                  iter_warmup = 1500, iter_sampling = 2000,
                  adapt_delta = 0.99, max_treedepth = 12,
                  seed = seed, refresh = 0)
}

fit_cens <- fit_censored(d_cens)

diag_cens <- fit_cens$summary(c("a", "b_eff", "sigma_u", "sigma_b",
                                "log_sigma_bar", "tau_sigma"))
print(diag_cens)
message("max R-hat: ", round(max(fit_cens$summary()$rhat, na.rm = TRUE), 4))
fit_cens$diagnostic_summary()          # divergences / treedepth / E-BFMI

# Per-compound residual SD: check against the expected spread. If they have
# all collapsed toward a common value, tau_sigma is still too tight and the
# well-measured compounds are being given borrowed noise.
print(fit_cens$summary("sigma") %>%
        mutate(Compound = compound_levels) %>%
        select(Compound, mean, q5, q95) %>% arrange(mean), n = Inf)

# Plot the log ratio, not the percentage. Removal % = 100*(1 - exp(log_ratio))
# is bounded above at 100 but unbounded below, so its posterior is severely
# asymmetric — a long negative tail is a property of the scale as much as of
# the uncertainty. The log ratio is symmetric and well behaved; the axis is
# labelled in % so the figure stays readable, and the table below reports %
# directly.
draws_lr <- fit_cens$draws("log_ratio", format = "df") %>%
  as_tibble() %>% select(starts_with("log_ratio[")) %>%
  pivot_longer(everything(), names_to = "par", values_to = "log_ratio") %>%
  mutate(Compound = compound_levels[as.integer(str_extract(par, "\\d+"))],
         lr10     = log_ratio / log(10))

pct_breaks <- c(99, 90, 50, 0, -100, -300)
brk <- log10(1 - pct_breaks / 100)

plot_rem_cens <- ggplot(draws_lr, aes(lr10, fct_reorder(Compound, -lr10))) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "red", alpha = 0.8) +
  stat_halfeye(.width = c(0.66, 0.95), fill = "#0077b6", alpha = 0.8) +
  scale_x_continuous(breaks = brk, labels = paste0(pct_breaks, "%"),
                     limits = c(min(brk), max(brk))) +
  theme_minimal(base_size = 13) +
  labs(x = "Apparent removal (log concentration-ratio scale)", y = NULL,
       caption = "Censored log-normal model; 2 sampling events, partially pooled")

ggsave("plots/15_removal_censored.jpg", plot_rem_cens, width = 9, height = 8, dpi = 320)

# rem_summary is reported on medians and ratios, not on the mean percentage,
# for two reasons. (1) removal = 100*(1 - exp(log_ratio)) and exp is convex,
# so the posterior MEAN of removal is dragged far more negative than the
# median; the median transforms exactly and is the honest point summary on a
# scale that is bounded above at 100% but unbounded below. (2) For compounds
# where effluent exceeds influent, the concentration ratio ("effluent was
# 2.4x influent") is interpretable, whereas "-140% removal" is the same
# number in a form that invites disbelief. Report the ratio for those, the
# percentage for the rest.

n_quant <- d_cens %>% filter(cen == 0L) %>% count(Compound, name = "n_quantified")

rem_summary <- draws_lr %>%
  summarise(
    ratio_median   = exp(median(log_ratio)),
    ratio_lo       = exp(quantile(log_ratio, 0.025)),
    ratio_hi       = exp(quantile(log_ratio, 0.975)),
    removal_median = 100 * (1 - exp(median(log_ratio))),
    # bounds swap under the minus sign
    removal_lo     = 100 * (1 - exp(quantile(log_ratio, 0.975))),
    removal_hi     = 100 * (1 - exp(quantile(log_ratio, 0.025))),
    p_negative     = mean(log_ratio > 0),      # posterior P(effluent > influent)
    .by = Compound) %>%
  left_join(n_quant, by = "Compound") %>%
  mutate(n_total = 8L, across(where(is.numeric), ~round(.x, 2))) %>%
  arrange(desc(removal_median))

write_csv(rem_summary, "tables/S4_removal_censored.csv")
print(rem_summary, n = Inf)

# p_negative is the number to quote for the recalcitrant compounds: "the
# posterior probability that effluent exceeded influent was 0.97" is a claim
# the data support, whereas a point estimate of -150% is not.


# ==============================================================================
# DIAGNOSTICS FOR THE CENSORED MODEL
# ==============================================================================
# Standard posterior-predictive overlays don't transfer directly: ~40% of
# these observations are not point values, so the checks below are
# censoring-aware.

library(loo)

# --- (i) Censoring-aware posterior predictive check ---------------------------
# Simulate latent concentrations, apply each observation's own campaign-
# specific limits, and compare the resulting censoring pattern to the observed
# one. If the model reproduces how many results fall <LOD and <LOQ at each
# site, it has the location and spread right — the most informative check
# available for this model.
yrep   <- fit_cens$draws("y_rep", format = "matrix")
n_pp   <- 500
idx_pp <- sample(nrow(yrep), n_pp)

logLOD <- log(d_cens$LOD)
logLOQ <- log(d_cens$LOQ)
lab3c  <- c("<LOD", "<LOQ", "Quantified")

# Category factor built as a column rather than inside aes(): ggdist
# re-evaluates aes expressions against the slab data (~1000 density points
# per group), so an inline expression fails a length check inside
# stat_halfeye(). Orientation mirrors plot_trans in 06_final_figure.R:
# continuous x, discrete y.
Y    <- yrep[idx_pp, , drop = FALSE]
LODm <- matrix(logLOD, n_pp, length(logLOD), byrow = TRUE)
LOQm <- matrix(logLOQ, n_pp, length(logLOQ), byrow = TRUE)
catm <- ifelse(Y < LODm, 0L, ifelse(Y < LOQm, 1L, 2L))

ppc_cat <- as_tibble(catm, .name_repair = "minimal") %>%
  setNames(seq_len(ncol(catm))) %>%
  mutate(draw = row_number()) %>%
  pivot_longer(-draw, names_to = "obs", values_to = "cat") %>%
  mutate(Site     = rep(d_cens$Site, times = n_pp),
         Category = factor(cat, levels = 0:2, labels = lab3c)) %>%
  count(draw, Site, Category, .drop = FALSE) %>%     # keep empty categories
  mutate(prop = n / sum(n), .by = c(draw, Site))

obs_cat <- d_cens %>%
  mutate(Category = factor(cat_obs, levels = 0:2, labels = lab3c)) %>%
  count(Site, Category, .drop = FALSE) %>%
  mutate(prop = n / sum(n), .by = Site)

plot_ppc_cens <- ggplot(ppc_cat, aes(x = prop, y = Category)) +
  stat_halfeye(.width = c(0.5, 0.95), fill = "#0077b6", alpha = 0.7) +
  geom_point(data = obs_cat, aes(x = prop, y = Category),
             colour = "red", size = 3, inherit.aes = FALSE) +
  facet_wrap(~Site) + theme_minimal() +
  labs(x = "Proportion of observations", y = NULL,
       subtitle = "Simulated censoring pattern (blue) vs observed (red)")

# Quantified values only: does the model reproduce the distribution of the
# results that WERE measurable?
ppc_val <- bind_rows(lapply(seq_len(100), function(i) {
  v <- Y[i, ]
  tibble(value = v[catm[i, ] == 2L], draw = i)
}))
plot_ppc_val <- ggplot() +
  geom_line(data = ppc_val, stat = "density", aes(value, group = draw),
            colour = "#0077b6", alpha = 0.12) +
  geom_density(data = filter(d_cens, cen == 0L), aes(y), linewidth = 1.2) +
  theme_minimal() +
  labs(x = "log(concentration), quantified results only", y = "Density")

ggsave("plots/16_ppc_censored.jpg", plot_ppc_cens / plot_ppc_val,
       width = 10, height = 9, dpi = 320)

# --- (ii) Prior predictive check ----------------------------------------------
# Does the prior on (b_eff, sigma_b) imply a defensible range of removals?
set.seed(1)
n_pr <- 8000
prior_rem <- tibble(b_eff = rnorm(n_pr, -0.7, 1.5),
                    sigma_b = rexp(n_pr, 0.5)) %>%
  mutate(b_cpd = rnorm(n_pr, 0, sigma_b),
         Removal = 100 * (1 - exp(b_eff + b_cpd)))
message(sprintf("Prior on compound removal: median %.0f%%, 90%% interval %.0f%% to %.0f%%",
                median(prior_rem$Removal),
                quantile(prior_rem$Removal, 0.05), quantile(prior_rem$Removal, 0.95)))

plot_prior_cens <- ggplot(prior_rem, aes(log10(exp(b_eff + b_cpd)))) +
  geom_density(fill = "darkgreen", alpha = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "red") +
  coord_cartesian(xlim = c(-3, 2)) + theme_minimal() +
  labs(x = "log10(effluent / influent), prior", y = "Density",
       subtitle = "Mass on both sides of zero: the prior does not assume removal")
ggsave("plots/17_prior_predictive_censored.jpg", plot_prior_cens,
       width = 8, height = 5, dpi = 320)

# --- (iii) PSIS-LOO and influence ---------------------------------------------
loo_cens <- loo(fit_cens$draws("log_lik"))
print(loo_cens)
# Leave-one-out is hard in a hierarchical model where each compound has only 8
# observations: dropping one materially changes that compound's parameters,
# so high k is expected rather than a sign of misfit. State the count in the
# Methods; do not quote elpd_loo as reliable when many k exceed 0.7.
k_all <- loo_cens$diagnostics$pareto_k
message(sprintf("Pareto k: %d of %d above 0.7, %d above 0.5",
                sum(k_all > 0.7), length(k_all), sum(k_all > 0.5)))

k_cens <- tibble(Index = seq_len(nrow(d_cens)),
                 k = loo_cens$diagnostics$pareto_k,
                 Compound = d_cens$Compound, Site = d_cens$Site,
                 cen = factor(d_cens$cat_obs, 0:2, lab3c))
plot_k_cens <- ggplot(k_cens, aes(Index, k, colour = cen)) +
  geom_hline(yintercept = c(0.5, 0.7), linetype = "dashed",
             colour = c("grey50", "red")) +
  geom_point(size = 2.5, alpha = 0.85) +
  geom_text_repel(data = filter(k_cens, k > 0.7), aes(label = Compound),
                  colour = "black", size = 3) +
  scale_colour_manual(values = c("<LOD" = "#abd1c6", "<LOQ" = "#e9c46a",
                                 "Quantified" = "#e76f51")) +
  theme_bw() + labs(x = "Observation index", y = "Pareto k", colour = NULL)
ggsave("plots/18_loo_censored.jpg", plot_k_cens, width = 9, height = 6, dpi = 320)
# Coloured by censoring type to answer a model-specific question: are the
# influential observations the censored ones? If so, say so in the limitations.

# --- (iv) Prior sensitivity ---------------------------------------------------
fit_flat   <- fit_censored(d_cens, beff_sd = 5,   sigb_rate = 0.1, tau_rate = 0.1)
fit_strict <- fit_censored(d_cens, beff_sd = 0.5, sigb_rate = 2,   tau_rate = 4)

grab <- function(f, lab) f$summary(c("b_eff", "sigma_b", "tau_sigma")) %>%
  select(variable, mean, q5, q95) %>% mutate(Prior = lab)

sens_cens <- bind_rows(grab(fit_flat, "1. Flat"), grab(fit_cens, "2. Baseline"),
                       grab(fit_strict, "3. Strict"))
plot_sens_cens <- ggplot(sens_cens, aes(mean, fct_rev(Prior), colour = Prior)) +
  geom_pointrange(aes(xmin = q5, xmax = q95), linewidth = 1) +
  facet_wrap(~variable, scales = "free_x") +
  scale_colour_manual(values = c("1. Flat" = "#2a9d8f", "2. Baseline" = "black",
                                 "3. Strict" = "#e76f51")) +
  theme_bw() + theme(legend.position = "none") + labs(x = "Estimate (90% CrI)", y = NULL)
ggsave("plots/19_prior_sensitivity_censored.jpg", plot_sens_cens,
       width = 10, height = 4, dpi = 320)

# --- (v) Substitution comparison ----------------------------------------------
# The methodological justification for the whole approach. Refit the SAME
# model with the censored values replaced by LOD/2 (the substitution Helsel
# 2006 warns against) and show what it does to the estimates. If substitution
# shifts the removals materially, that is the argument for the censored
# likelihood, made on this dataset rather than by citation alone.
d_subs <- d_cens %>%
  mutate(y = case_when(cen == 0L ~ y,
                       cen == 1L ~ log(LOD / 2),
                       cen == 2L ~ log((LOD + LOQ) / 2)),
         y2 = y, cen = 0L)                      # all treated as observed
fit_subs <- fit_censored(d_subs)

cmp_subs <- bind_rows(
  fit_cens$summary("removal") %>% mutate(Approach = "Censored likelihood"),
  fit_subs$summary("removal") %>% mutate(Approach = "LOD/2 substitution")
) %>%
  mutate(Compound = rep(compound_levels, 2)) %>%
  select(Compound, Approach, mean, q5, q95)

plot_subs <- ggplot(cmp_subs, aes(mean, fct_reorder(Compound, mean), colour = Approach)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "red", alpha = 0.6) +
  geom_pointrange(aes(xmin = q5, xmax = q95), position = position_dodge(0.5)) +
  scale_colour_manual(values = c("Censored likelihood" = "#0077b6",
                                 "LOD/2 substitution" = "#e76f51")) +
  coord_cartesian(xlim = c(-200, 100)) + theme_bw() +
  labs(x = "Apparent removal (%)", y = NULL, colour = NULL)
ggsave("plots/20_substitution_comparison.jpg", plot_subs, width = 9, height = 8, dpi = 320)
write_csv(cmp_subs, "tables/S9_substitution_comparison.csv")

# --- (vi) Leave-one-campaign-out ----------------------------------------------
# The most important robustness check for this dataset. With two sampling
# events, how much does each one drive the result? Refit on each campaign
# alone. Where the two disagree, the pooled estimate is an average of two
# occasions rather than a plant characteristic, and should be reported as such.
loco <- bind_rows(lapply(c("Winter", "Summer"), function(se) {
  d <- d_cens %>% filter(Season == se) %>%
    mutate(cpd_idx = as.integer(as.factor(Compound)),
           event_idx = as.integer(as.factor(paste(Compound, Season))))
  f <- fit_censored(d)
  f$summary("removal") %>%
    mutate(Compound = levels(as.factor(d$Compound)), Campaign = se)
})) %>%
  bind_rows(fit_cens$summary("removal") %>%
              mutate(Compound = compound_levels, Campaign = "Both")) %>%
  select(Compound, Campaign, median, q5, q95)   # median, not mean — see rem_summary above

# Annotated with the number of QUANTIFIED observations behind each estimate,
# with estimates resting on none faded out. Without this the figure would be
# misleading: trimethoprim, diclofenac and erythromycin have 0/4 quantified
# results in summer, so their summer posteriors are the population mean
# showing through an absence of data — centred near the global +50% with very
# wide intervals. A reader would read that as "positive removal in summer"
# when it is really "no information in summer". The distinction separates
# compounds where the two campaigns genuinely disagree (azithromycin 4/4
# both; carbamazepine 4/4 summer vs 2/4 winter) from those where only one
# campaign is informative.
n_counts <- bind_rows(
  d_cens %>% filter(cen == 0L) %>% count(Compound, Campaign = Season, name = "n_q"),
  d_cens %>% filter(cen == 0L) %>% count(Compound, name = "n_q") %>%
    mutate(Campaign = "Both")
) %>%
  complete(Compound = compound_levels,
           Campaign = c("Winter", "Summer", "Both"),
           fill = list(n_q = 0L))

loco <- loco %>%
  left_join(n_counts, by = c("Compound", "Campaign")) %>%
  mutate(n_max       = if_else(Campaign == "Both", 8L, 4L),
         informative = n_q > 0,
         label       = paste0(n_q, "/", n_max),
         Campaign    = factor(Campaign, levels = c("Both", "Summer", "Winter")))

plot_loco <- ggplot(loco, aes(median, fct_reorder(Compound, median),
                              colour = Campaign, alpha = informative)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "red", alpha = 0.6) +
  geom_pointrange(aes(xmin = q5, xmax = q95, shape = informative),
                  position = position_dodge(0.7), fatten = 2.5) +
  geom_text(aes(x = 118, label = label), position = position_dodge(0.7),
            hjust = 0, size = 2.5, show.legend = FALSE) +
  scale_colour_manual(values = c(pal_campaign, Both = "black")) +
  scale_alpha_manual(values = c(`FALSE` = 0.28, `TRUE` = 1), guide = "none") +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), guide = "none") +
  coord_cartesian(xlim = c(-220, 150)) +
  scale_x_continuous(breaks = seq(-200, 100, 100)) +
  theme_bw() +
  labs(x = "Apparent removal (%, posterior median)", y = NULL, colour = NULL,
       caption = paste("Numbers give quantified observations / total.",
                       "Faded, hollow estimates rest on no quantified data and",
                       "reflect the population mean, not evidence of removal."))

ggsave("plots/21_leave_one_campaign_out.jpg", plot_loco, width = 10, height = 8, dpi = 320)
write_csv(loco, "tables/S10_leave_one_campaign_out.csv")

# Which compounds have a campaign contributing nothing? These should be
# described as winter-only (or summer-only) observations in the text.
message("Campaign-specific estimates resting on zero quantified results:")
print(loco %>% filter(!informative, Campaign != "Both") %>%
        select(Compound, Campaign, n_q))

# Which genuinely disagree between campaigns (both informative, intervals not
# overlapping)? Those are the real conflicts.
conflict <- loco %>% filter(Campaign != "Both", informative) %>%
  select(Compound, Campaign, median, q5, q95) %>%
  pivot_wider(names_from = Campaign, values_from = c(median, q5, q95)) %>%
  filter(!is.na(median_Winter), !is.na(median_Summer),
         q5_Winter > q95_Summer | q5_Summer > q95_Winter)
message("Compounds where the two campaigns genuinely conflict:")
print(conflict)


# CROSS-CHECK against the quantitative tracer model (04_quantitative_model.R):
# acetaminophen, caffeine, sulfamethoxazole and atenolol are estimated by both
# models. If the censored estimates land near 95/95/63/55, the two approaches
# agree wherever both apply, which supports trusting the censored estimates on
# the remaining fifteen compounds.
print(rem_summary %>% filter(Compound %in% tracers))


# ==============================================================================
# SESSION INFO
# ==============================================================================
writeLines(capture.output(sessionInfo()), "tables/sessionInfo.txt")
