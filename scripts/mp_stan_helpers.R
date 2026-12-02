# ==============================================================================
# Shared helpers for the microplastic Bayesian models (scripts 11, 12, 13)
# ==============================================================================
# Sourced by 11_mp_count_model.R, 12_mp_size_models.R, 13_mp_point_process.R.
# Builds the plant data (influent/effluent only, fibres and fragments), and
# provides the convergence guard, interval summaries and plotting helpers used
# by all three, so the diagnostics are identical across models.

library(tidyverse)
library(cmdstanr)
library(posterior)
library(loo)
library(patchwork)

set.seed(20240115)

harm_path <- "cache/08_harmonised_blocks.rds"
if (!file.exists(harm_path)) source("scripts/08_harmonise_blocks.R")
harm <- readRDS(harm_path)

dir.create("plots/mp_bayes",  showWarnings = FALSE, recursive = TRUE)
dir.create("tables/mp_bayes", showWarnings = FALSE, recursive = TRUE)
dir.create("cache",           showWarnings = FALSE)

pal_campaign  <- c(Winter = "#0077b6", Summer = "#e76f51")
season_levels <- c("Winter", "Summer")
shape_levels  <- c("fibre", "fragment")

# Lower size limit of the method (smallest particle that can be detected and
# measured). Particles below it are never observed, so size likelihoods are
# truncated here. PROVISIONAL: the smallest measured particle is 28.8 um;
# replace with the filter mesh / detection limit of the protocol.
size_min_um <- 25
z_min       <- log10(size_min_um)

# MCMC settings shared by every fit (same as 07_censored_model.R).
mcmc_args <- list(chains = 4, parallel_chains = 4, iter_warmup = 1500,
                  iter_sampling = 2000, adapt_delta = 0.99, max_treedepth = 12,
                  refresh = 0)

# Single-campaign refits (leave-one-campaign-out) leave only 2 cells for each
# hierarchical SD, a funnel-shaped posterior: sample more cautiously there.
mcmc_args_loco <- modifyList(mcmc_args, list(adapt_delta = 0.999, max_treedepth = 14))


# 1. PLANT DATA ================================================================
# Plant only: the river is excluded (counts near background, no blanks; see
# 08/10). The single pellet is excluded: one particle cannot inform a shape.

mp_reps <- harm$mp_samples %>%
  mutate(across(c(Season, Site), as.character)) %>%
  filter(Site %in% c("RWI", "RWE")) %>%
  transmute(sample_id, Season, Site, Rep,
            # V is back-calculated as n_particles / reported concentration (08).
            # The reported concentrations are blank-corrected (Methods 2.3.3),
            # so V is an "effective" volume: n / V reproduces the authors'
            # blank-corrected concentration, but blank particles remain in the
            # counts and size data and the uncertainty is somewhat understated.
            # Replace with real volumes and blank counts when available.
            V = implied_volume_L,
            eff = as.integer(Site == "RWE")) %>%
  arrange(factor(Season, season_levels), desc(Site), Rep) %>%
  mutate(rep_idx = row_number(),
         season_idx = match(Season, season_levels))

mp_parts <- harm$mp_particles %>%
  mutate(across(c(Season, Site), as.character)) %>%
  filter(Site %in% c("RWI", "RWE"), shape %in% shape_levels) %>%
  left_join(select(mp_reps, sample_id, rep_idx, season_idx, eff), by = "sample_id") %>%
  mutate(shape_idx = match(shape, shape_levels))

stopifnot(!anyNA(mp_parts$rep_idx), nrow(mp_reps) == 8)

# Counts per replicate x shape (zeros kept: a shape absent from a replicate is
# an observation of zero).
mp_counts <- expand_grid(rep_idx = mp_reps$rep_idx, shape_idx = seq_along(shape_levels)) %>%
  left_join(count(mp_parts, rep_idx, shape_idx, name = "y"), by = c("rep_idx", "shape_idx")) %>%
  mutate(y = replace_na(y, 0L)) %>%
  left_join(mp_reps, by = "rep_idx") %>%
  mutate(shape = shape_levels[shape_idx])

message("Plant particles used: ", nrow(mp_parts), " (fibres ",
        sum(mp_parts$shape == "fibre"), ", fragments ",
        sum(mp_parts$shape == "fragment"), "); replicates: ", nrow(mp_reps),
        "; size truncation at ", size_min_um, " um.")


# 2. DIAGNOSTICS ===============================================================

# Hard convergence guard (same rule as check_convergence() in 00_setup.R):
# never let a non-converged fit reach a figure without a loud warning.
check_fit <- function(fit, name, pars = NULL) {
  s  <- fit$summary(pars)
  r  <- max(s$rhat, na.rm = TRUE)
  eb <- min(s$ess_bulk, na.rm = TRUE)
  et <- min(s$ess_tail, na.rm = TRUE)
  d  <- fit$diagnostic_summary()
  ndiv <- sum(d$num_divergent); ntd <- sum(d$num_max_treedepth)
  ok <- r <= 1.01 && eb >= 400 && et >= 400 && ndiv == 0
  msg <- sprintf("%s: max R-hat %.3f | min ESS bulk %.0f, tail %.0f | divergences %d | max treedepth hits %d | min E-BFMI %.2f",
                 name, r, eb, et, ndiv, ntd, min(d$ebfmi))
  if (ok) message(msg, "  OK") else warning(msg, "  -- DO NOT REPORT", call. = FALSE)
  invisible(tibble(model = name, max_rhat = r, min_ess_bulk = eb, min_ess_tail = et,
                   divergences = ndiv, treedepth_hits = ntd, min_ebfmi = min(d$ebfmi),
                   ok = ok))
}

# PSIS-LOO with relative efficiency (r_eff) and a Pareto-k summary line.
loo_fit <- function(fit, name, var = "log_lik") {
  ll <- fit$draws(var)
  l  <- loo(ll, r_eff = relative_eff(exp(ll)))
  k  <- l$diagnostics$pareto_k
  message(sprintf("%s LOO: elpd %.1f (SE %.1f); Pareto k > 0.7: %d of %d, > 0.5: %d",
                  name, l$estimates["elpd_loo", 1], l$estimates["elpd_loo", 2],
                  sum(k > 0.7), length(k), sum(k > 0.5)))
  l
}

# Posterior median and 66 / 95 % intervals of a vector of draws.
qsum <- function(x) tibble(median = median(x),
                           lo66 = quantile(x, 0.17), hi66 = quantile(x, 0.83),
                           lo95 = quantile(x, 0.025), hi95 = quantile(x, 0.975))

# Long table of the draws of an indexed parameter, e.g. "beta[2,1]".
draws_long <- function(fit, var) {
  fit$draws(var, format = "draws_df") %>%
    as_tibble() %>%
    select(starts_with(paste0(var, "["))) %>%
    mutate(.draw = row_number()) %>%
    pivot_longer(-.draw, names_to = "par", values_to = "value") %>%
    mutate(idx = str_match(par, "\\[(.*)\\]")[, 2]) %>%
    separate(idx, into = c("i", "j"), sep = ",", fill = "right", convert = TRUE)
}


# 3. PLOT HELPERS ==============================================================

theme_mp <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"),
        legend.position = "bottom")

# Point + 66 % (thick) + 95 % (thin) interval, the summary used in every
# coefficient plot of these scripts. Works on a table built with qsum().
geom_interval <- function(...) {
  list(geom_linerange(aes(xmin = lo95, xmax = hi95), linewidth = 0.6, ...),
       geom_linerange(aes(xmin = lo66, xmax = hi66), linewidth = 1.6, ...),
       geom_point(size = 2.6, ...))
}

# Removal-percentage labels on a log10(E/I) axis (as in 07 and 10).
pct_breaks <- c(99, 90, 50, 0, -100, -300, -900)
lr10_breaks <- log10(1 - pct_breaks / 100)
# Zooms with coord_cartesian (does not drop data, so densities and intervals
# that extend past the window are drawn correctly).
scale_x_removal <- function(limits = c(-2.2, 1.1)) {
  keep <- lr10_breaks >= limits[1] & lr10_breaks <= limits[2]
  list(scale_x_continuous(breaks = lr10_breaks[keep], labels = paste0(pct_breaks[keep], "%")),
       coord_cartesian(xlim = limits))
}

# Prior-sensitivity panel shared by the three scripts: one row per prior set,
# one facet per parameter, points with 90 % intervals.
plot_prior_sensitivity <- function(sens, title) {
  ggplot(sens, aes(median, fct_rev(Prior), colour = Prior)) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_linerange(aes(xmin = q5, xmax = q95), linewidth = 1) +
    geom_point(size = 2.4) +
    facet_wrap(~ variable, scales = "free_x") +
    scale_colour_manual(values = c("1. Wide" = "#2a9d8f", "2. Baseline" = "black",
                                   "3. Narrow" = "#e76f51")) +
    labs(x = "Posterior median and 90% interval", y = NULL, title = title) +
    theme_mp + theme(legend.position = "none")
}

# Pareto-k plot shared by the three scripts.
plot_pareto_k <- function(l, labels, title) {
  k <- tibble(Index = seq_along(l$diagnostics$pareto_k),
              k = l$diagnostics$pareto_k, label = labels)
  ggplot(k, aes(Index, k)) +
    geom_hline(yintercept = c(0.5, 0.7), linetype = "dashed",
               colour = c("grey50", "#c1440e")) +
    geom_point(size = 2.2, alpha = 0.8, colour = "#0077b6") +
    ggrepel::geom_text_repel(data = filter(k, k > 0.7), aes(label = label),
                             size = 3, seed = 1) +
    labs(x = "Observation", y = "Pareto k", title = title) + theme_mp
}
