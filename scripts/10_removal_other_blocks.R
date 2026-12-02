# ==============================================================================
# 10. APPARENT REMOVAL IN THE WWTP FOR THE NON-PHARMACEUTICAL BLOCKS
#     (solids/organic matter, nutrients, microbiology, metals, microplastics)
# ==============================================================================
# Same metric and scale as the pharmaceutical analysis (07_censored_model.R):
#
#   ratio   = effluent / influent   (E / I)
#   removal = 100 * (1 - ratio)     (%; negative = effluent > influent)
#
# plotted on the log concentration-ratio scale, so that "-140 %" reads as
# "effluent 2.4x influent" and removals near 100 % are not squashed.
#
# What can and cannot be estimated, by block
#   * Physico-chemistry, nutrients, microbiology, metals: ONE value per Site x
#     Season (no replicates). Each season gives one ratio, with no measure of
#     uncertainty. The two seasons are shown separately and summarised by the
#     geometric mean ratio. No model is fitted: with 2 ratios per variable any
#     interval would come from the prior, not the data.
#   * Censored values ("<DL") turn the ratio into a bound:
#        I quantified, E < DL  ->  ratio < DL / I     (removal >= ...)
#        I < DL, E quantified  ->  ratio > E / DL     (removal <= ...)
#        both < DL             ->  not estimable
#   * Microplastics: particle counts with filtered volume per replicate, so the
#     ratio of rates E/I gets an exact Poisson interval (conditional binomial
#     test), pooling the A/B replicates. Two caveats: volumes are back-calculated
#     (n_particles / items_L, see 08), and the Poisson interval ignores
#     between-replicate overdispersion, so it is a lower bound on uncertainty.
#   * Grab samples: influent and effluent are not the same parcel of water
#     (no correction for hydraulic retention time). Report as "apparent" removal.
#
# Requires: 08_harmonise_blocks.R (cache/08_harmonised_blocks.rds)
# Optional: tables/S4_removal_censored.csv (pharma, from 07) to draw all blocks
#           in one figure.
# Packages: tidyverse, patchwork
# Outputs : tables/removal/*.csv, plots/removal/*.jpg, cache/10_removal.rds
#           (incl. microplastics_size_ecdf.jpg and
#            microplastics_shape_change_I_vs_E.csv: size and concentration
#            change by particle shape)
# ==============================================================================

library(tidyverse)
library(patchwork)

harm_path <- "cache/08_harmonised_blocks.rds"
if (!file.exists(harm_path)) source("scripts/08_harmonise_blocks.R")
harm <- readRDS(harm_path)

dir.create("plots/removal",  showWarnings = FALSE, recursive = TRUE)
dir.create("tables/removal", showWarnings = FALSE, recursive = TRUE)

pal_campaign  <- c(Winter = "#0077b6", Summer = "#e76f51")
season_levels <- c("Winter", "Summer")

block_labels <- c(solids_organic = "Solids / organic matter",
                  nutrients      = "Nutrients",
                  microbiology   = "Microbiology",
                  metals         = "Metals (total)",
                  microplastics  = "Microplastics")

# Field parameters (temperature, pH, DO, ORP, conductivity, TDS) are not
# "removed" by treatment and are left out. VSS_pct is a ratio, not a load.
exclude_vars <- c("temperature", "pH", "DO", "ORP", "conductivity", "TDS",
                  "VSS_pct")


# 1. PHYSICO-CHEMISTRY, NUTRIENTS, MICROBIOLOGY, METALS ========================

io <- harm$phys_long %>%
  mutate(across(c(Season, Site), as.character)) %>%
  filter(Site %in% c("RWI", "RWE"), !variable %in% exclude_vars) %>%
  mutate(stage = if_else(Site == "RWI", "I", "E")) %>%
  select(Season, group, variable, unit, stage, raw, censored, DL, value) %>%
  pivot_wider(names_from = stage,
              values_from = c(raw, censored, DL, value), names_sep = "_")

removal_phys <- io %>%
  mutate(
    case = case_when(
      censored_I == "quantified" & censored_E == "quantified" ~ "exact",
      censored_I == "quantified" & censored_E == "<DL"        ~ "upper_ratio",
      censored_I == "<DL"        & censored_E == "quantified" ~ "lower_ratio",
      TRUE                                                    ~ "not_estimable"
    ),
    ratio = case_when(
      case == "exact"       ~ value_E / value_I,
      case == "upper_ratio" ~ DL_E    / value_I,   # true ratio is below this
      case == "lower_ratio" ~ value_E / DL_I,      # true ratio is above this
      TRUE                  ~ NA_real_
    ),
    removal = 100 * (1 - ratio),
    removal_type = recode(case,
                          exact         = "point",
                          upper_ratio   = ">= (effluent < DL)",
                          lower_ratio   = "<= (influent < DL)",
                          not_estimable = "not estimable (both < DL)"),
    # Log10 reduction: the usual metric for microbial indicators.
    log10_reduction = -log10(ratio)
  ) %>%
  mutate(Season = factor(Season, levels = season_levels)) %>%
  arrange(group, variable, Season)

# Season summary: geometric mean of the two ratios, only when both are exact.
# A bound combined with a point is still a bound, so it is not averaged.
summary_phys <- removal_phys %>%
  summarise(
    n_exact        = sum(case == "exact"),
    gm_ratio       = if_else(n_exact == 2, exp(mean(log(ratio))), NA_real_),
    removal_gm     = 100 * (1 - gm_ratio),
    removal_winter = removal[Season == "Winter"],
    removal_summer = removal[Season == "Summer"],
    type_winter    = removal_type[Season == "Winter"],
    type_summer    = removal_type[Season == "Summer"],
    .by = c(group, variable, unit)
  )

write_csv(removal_phys %>%
            select(Season, group, variable, unit, raw_I, raw_E, case,
                   ratio, removal, removal_type, log10_reduction),
          "tables/removal/removal_physchem_by_season.csv", na = "")
write_csv(summary_phys, "tables/removal/removal_physchem_summary.csv", na = "")


# 2. MICROPLASTICS: RATE RATIO WITH EXACT POISSON INTERVAL =====================

mp_io <- harm$mp_samples %>%
  mutate(across(c(Season, Site), as.character)) %>%
  filter(Site %in% c("RWI", "RWE")) %>%
  summarise(n = sum(n_particles), V = sum(implied_volume_L),
            .by = c(Season, Site))

rate_ratio <- function(nE, VE, nI, VI) {
  # Conditional on the total count, nE ~ Binomial(nE + nI, p) with
  # p = VE*rE / (VE*rE + VI*rI); invert the exact binomial interval for p.
  ci_p <- binom.test(nE, nE + nI)$conf.int
  to_rr <- function(p) (p / (1 - p)) * (VI / VE)
  c(rr = (nE / VE) / (nI / VI), lo = to_rr(ci_p[1]), hi = to_rr(ci_p[2]))
}

removal_mp <- mp_io %>%
  pivot_wider(names_from = Site, values_from = c(n, V)) %>%
  rowwise() %>%
  mutate(rr = list(rate_ratio(n_RWE, V_RWE, n_RWI, V_RWI))) %>%
  ungroup() %>%
  mutate(ratio    = map_dbl(rr, "rr"),
         ratio_lo = map_dbl(rr, "lo"),
         ratio_hi = map_dbl(rr, "hi"),
         removal    = 100 * (1 - ratio),
         removal_lo = 100 * (1 - ratio_hi),     # higher ratio = lower removal
         removal_hi = 100 * (1 - ratio_lo),
         variable = "MP concentration", group = "microplastics",
         case = "exact", removal_type = "point (95% exact Poisson CI)",
         Season = factor(Season, levels = season_levels)) %>%
  select(-rr)

write_csv(removal_mp, "tables/removal/removal_microplastics.csv")

# Shape and size are not removal: compare the particle size distribution
# between influent and effluent within each season (log10 size, Wilcoxon).
# Particles from both replicates are pooled; descriptive only.
mp_size_test <- harm$mp_particles %>%
  mutate(across(c(Season, Site), as.character)) %>%
  filter(Site %in% c("RWI", "RWE"), !is.na(size_um)) %>%
  summarise(
    n_I = sum(Site == "RWI"), n_E = sum(Site == "RWE"),
    median_size_I = median(size_um[Site == "RWI"]),
    median_size_E = median(size_um[Site == "RWE"]),
    pct_fibre_I = 100 * mean(shape[Site == "RWI"] == "fibre"),
    pct_fibre_E = 100 * mean(shape[Site == "RWE"] == "fibre"),
    p_wilcox_size = wilcox.test(log10_size[Site == "RWI"],
                                log10_size[Site == "RWE"])$p.value,
    .by = Season
  )
write_csv(mp_size_test, "tables/removal/microplastics_size_shape_I_vs_E.csv")
print(mp_size_test)

# 2b. Shape-specific change through the plant ---------------------------------
# Separates two processes that both move the pooled size distribution:
#   * size-selective retention (the plant keeps small particles, so the
#     effluent is enriched in long fibres) and
#   * transformation (fibres breaking: more fibres per litre AND shorter).
# For each Season x shape:
#   - size shift: Hodges-Lehmann estimate of log10(size_E) - log10(size_I),
#     Wilcoxon 95% CI, reported also as a multiplicative factor (10^shift);
#     only when both sides have >= 3 particles.
#   - concentration ratio E/I of that shape (particles per litre), exact
#     Poisson CI, same volumes as section 2.
# Descriptive; particles within a sample are not independent draws, so the
# intervals are optimistic.

vol <- mp_io %>% select(Season, Site, V)

mp_shape_change <- harm$mp_particles %>%
  mutate(across(c(Season, Site), as.character)) %>%
  filter(Site %in% c("RWI", "RWE"), shape %in% c("fibre", "fragment")) %>%
  group_by(Season, shape) %>%
  group_modify(function(d, key) {
    a <- d$log10_size[d$Site == "RWI" & !is.na(d$log10_size)]
    b <- d$log10_size[d$Site == "RWE" & !is.na(d$log10_size)]
    nI <- sum(d$Site == "RWI"); nE <- sum(d$Site == "RWE")
    V_I <- vol$V[vol$Season == key$Season & vol$Site == "RWI"]
    V_E <- vol$V[vol$Season == key$Season & vol$Site == "RWE"]
    rr  <- rate_ratio(nE, V_E, nI, V_I)
    w <- if (length(a) >= 3 && length(b) >= 3)
      wilcox.test(b, a, conf.int = TRUE, exact = FALSE) else NULL
    tibble(
      n_I = nI, n_E = nE,
      conc_I_L = nI / V_I, conc_E_L = nE / V_E,
      conc_ratio = rr[["rr"]], conc_ratio_lo = rr[["lo"]], conc_ratio_hi = rr[["hi"]],
      median_size_I = if (length(a)) 10^median(a) else NA_real_,
      median_size_E = if (length(b)) 10^median(b) else NA_real_,
      size_shift_log10 = if (!is.null(w)) unname(w$estimate) else NA_real_,
      size_factor      = if (!is.null(w)) 10^unname(w$estimate) else NA_real_,
      size_factor_lo   = if (!is.null(w)) 10^w$conf.int[1] else NA_real_,
      size_factor_hi   = if (!is.null(w)) 10^w$conf.int[2] else NA_real_,
      p_wilcox         = if (!is.null(w)) w$p.value else NA_real_,
      note = if (is.null(w)) "size test not run (< 3 particles on one side)" else ""
    )
  }) %>%
  ungroup() %>%
  mutate(Season = factor(Season, levels = season_levels)) %>%
  arrange(Season, shape)

write_csv(mp_shape_change, "tables/removal/microplastics_shape_change_I_vs_E.csv", na = "")
print(mp_shape_change %>%
        select(Season, shape, n_I, n_E, conc_ratio, median_size_I, median_size_E,
               size_factor, size_factor_lo, size_factor_hi, p_wilcox),
      width = Inf)

# ECDF of particle size, influent vs effluent, by season and shape. Preferred
# over kernel densities: with 2 to 5 particles a density invents peaks, an ECDF
# just shows the steps. A curve shifted right = larger particles.
pal_stage <- c(Influent = "#eb6834", Effluent = "#2a78d6")

ecdf_df <- harm$mp_particles %>%
  mutate(across(c(Season, Site), as.character)) %>%
  filter(Site %in% c("RWI", "RWE"), shape %in% c("fibre", "fragment"),
         !is.na(size_um)) %>%
  mutate(Stage  = factor(if_else(Site == "RWI", "Influent", "Effluent"),
                         levels = names(pal_stage)),
         Season = factor(Season, levels = season_levels),
         shape  = factor(shape, levels = c("fibre", "fragment"),
                         labels = c("Fibres", "Fragments")))

ecdf_labels <- ecdf_df %>%
  count(Season, shape, Stage) %>%
  pivot_wider(names_from = Stage, values_from = n, values_fill = 0) %>%
  left_join(mp_shape_change %>%
              transmute(Season,
                        shape = factor(shape, levels = c("fibre", "fragment"),
                                       labels = c("Fibres", "Fragments")),
                        size_factor, size_factor_lo, size_factor_hi, p_wilcox),
            by = c("Season", "shape")) %>%
  mutate(label = if_else(
    is.na(size_factor),
    sprintf("n: I = %d, E = %d\nsize test not run", Influent, Effluent),
    sprintf("n: I = %d, E = %d\nE/I size x%.2f (%.2f-%.2f)\np = %.3f",
            Influent, Effluent, size_factor, size_factor_lo, size_factor_hi, p_wilcox)))

p_ecdf <- ggplot(ecdf_df, aes(size_um, colour = Stage)) +
  stat_ecdf(geom = "step", linewidth = 0.8, pad = FALSE) +
  geom_point(aes(y = -0.04), shape = "|", size = 2.5, alpha = 0.7) +   # rug
  geom_text(data = ecdf_labels, aes(x = 10, y = 0.97, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.9,
            colour = "grey25", lineheight = 0.95) +
  facet_grid(Season ~ shape) +
  scale_x_log10(limits = c(10, 2e4), breaks = c(10, 100, 1000, 10000),
                labels = c("10", "100", "1,000", "10,000")) +
  scale_y_continuous(limits = c(-0.06, 1), breaks = seq(0, 1, 0.25)) +
  scale_colour_manual(values = pal_stage, name = NULL) +
  labs(x = "Particle size (µm, log scale)", y = "Cumulative proportion",
       title = "Microplastic size distribution through the WWTP",
       subtitle = paste("ECDF by season and shape; ticks below 0 are individual particles.",
                        "\nE/I size factor: Hodges-Lehmann shift with Wilcoxon 95% CI",
                        "(> 1 = larger in effluent).")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"),
        legend.position = "bottom")

ggsave("plots/removal/microplastics_size_ecdf.jpg", p_ecdf,
       width = 9, height = 7, dpi = 300)

# 2c. Fibre count vs total fibre length (illustrative) -------------------------
# Breakage multiplies fibres but conserves their total length; retention lowers
# both; fibres added in the plant (shedding, contamination) raise both. So:
#   count E/I > 1 and length E/I ~ 1  -> breakage
#   count E/I < length E/I < 1         -> short fibres retained preferentially
#   count E/I > 1 and length E/I > 1   -> fibres added
# Descriptive only: no interval for the pooled ratios; replicate values are
# shown to make the between-replicate spread visible. Fibres without a size
# are excluded from the length sum (1 particle).

fibre_rep <- harm$mp_particles %>%
  mutate(across(c(Season, Site), as.character)) %>%
  filter(Site %in% c("RWI", "RWE"), shape == "fibre", !is.na(size_um)) %>%
  group_by(sample_id, Season, Site, Rep) %>%
  summarise(n_fibres = n(), length_mm = sum(size_um) / 1000, .groups = "drop") %>%
  left_join(harm$mp_samples %>% select(sample_id, V = implied_volume_L), by = "sample_id") %>%
  mutate(fibres_L = n_fibres / V, length_mm_L = length_mm / V,
         Stage = factor(if_else(Site == "RWI", "Influent", "Effluent"),
                        levels = c("Influent", "Effluent")),
         Season = factor(Season, levels = season_levels))

fibre_ratio <- fibre_rep %>%
  group_by(Season, Stage) %>%
  summarise(fibres_L = sum(n_fibres) / sum(V), length_mm_L = sum(length_mm) / sum(V),
            .groups = "drop") %>%
  pivot_wider(names_from = Stage, values_from = c(fibres_L, length_mm_L)) %>%
  mutate(ratio_count  = fibres_L_Effluent / fibres_L_Influent,
         ratio_length = length_mm_L_Effluent / length_mm_L_Influent)

write_csv(fibre_rep,   "tables/removal/fibre_count_length_by_replicate.csv")
write_csv(fibre_ratio, "tables/removal/fibre_count_vs_length_ratio.csv")
print(fibre_ratio %>% select(Season, ratio_count, ratio_length))

p_len <- fibre_rep %>%
  pivot_longer(c(fibres_L, length_mm_L), names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric, fibres_L = "Fibres per litre",
                         length_mm_L = "Total fibre length (mm per litre)")) %>%
  ggplot(aes(Stage, value, colour = Season)) +
  geom_line(aes(group = interaction(Season, Rep)), alpha = 0.4, linewidth = 0.5) +
  geom_point(aes(shape = Rep), size = 2.8) +
  stat_summary(aes(group = Season), fun = mean, geom = "line", linewidth = 1.1) +
  facet_wrap(~ metric, scales = "free_y") +
  scale_colour_manual(values = pal_campaign) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = NULL, y = NULL, shape = "Replicate",
       title = "Fibres through the WWTP: number vs total length (illustrative)",
       subtitle = paste0("Breakage raises the number but conserves total length.\n",
                         "Pooled E/I ratios, number / length: ",
                         paste(sprintf("%s %.2f / %.2f", fibre_ratio$Season,
                                       fibre_ratio$ratio_count, fibre_ratio$ratio_length),
                               collapse = "; "))) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"), legend.position = "bottom")
ggsave("plots/removal/fibre_count_vs_length.jpg", p_len, width = 9, height = 4.8, dpi = 300)


# 3. FIGURE ====================================================================
# One panel per block, each with its own x range (microbial indicators span
# five orders of magnitude and would flatten everything else). x axis: E/I on
# log scale, labelled as removal (%). Bounds are drawn as an arrow pointing to
# where the true value lies.

plot_df <- bind_rows(
  removal_phys %>% filter(case != "not_estimable") %>%
    mutate(ratio_lo = NA_real_, ratio_hi = NA_real_),
  removal_mp
) %>%
  mutate(block = block_labels[group])

not_estimable <- removal_phys %>% filter(case == "not_estimable") %>%
  distinct(group, variable, Season)

ratio_to_removal_lab <- function(r) {
  rem <- 100 * (1 - r)
  ifelse(abs(rem) >= 1000, sprintf("%.0f%%", rem),
         ifelse(abs(rem) >= 99, sprintf("%.4g%%", rem), sprintf("%.0f%%", rem)))
}

shape_levels <- c("Measured", "Bound (< DL)")

panel <- function(b, show_x_title = FALSE) {
  d <- filter(plot_df, block == b) %>%
    mutate(variable = fct_reorder(variable, log(ratio), .fun = mean, .desc = TRUE))
  rng <- range(c(d$ratio, d$ratio_lo, d$ratio_hi, 1), na.rm = TRUE)
  rng <- 10^c(floor(log10(rng[1]) - 0.15), ceiling(log10(rng[2]) + 0.15))
  arrow_len <- 0.25 * diff(log10(rng)) / 4   # in decades

  d <- d %>% mutate(
    x_end = case_when(case == "upper_ratio" ~ ratio / 10^arrow_len,
                      case == "lower_ratio" ~ ratio * 10^arrow_len,
                      TRUE ~ NA_real_),
    y_dodge = as.numeric(variable) + if_else(Season == "Winter", 0.15, -0.15)
  )
  brks <- 10^seq(log10(rng[1]), log10(rng[2]))

  ggplot(d) +
    geom_vline(xintercept = 1, colour = "grey50", linetype = "dashed", linewidth = 0.4) +
    geom_segment(aes(x = ratio_lo, xend = ratio_hi, y = y_dodge, yend = y_dodge,
                     colour = Season), linewidth = 0.8, na.rm = TRUE) +
    geom_segment(aes(x = ratio, xend = x_end, y = y_dodge, yend = y_dodge,
                     colour = Season),
                 arrow = arrow(length = unit(5, "pt"), type = "closed"),
                 linewidth = 0.6, na.rm = TRUE) +
    geom_point(aes(ratio, y_dodge, colour = Season,
                   shape = factor(if_else(case == "exact", "Measured", "Bound (< DL)"),
                                  levels = shape_levels)),
               size = 2.8, stroke = 1) +
    scale_x_log10(limits = rng, breaks = brks, labels = ratio_to_removal_lab,
                  sec.axis = dup_axis(name = if (show_x_title) "Effluent / influent" else NULL,
                                      labels = function(r) format(r, scientific = FALSE,
                                                                  drop0trailing = TRUE))) +
    scale_y_continuous(breaks = seq_along(levels(d$variable)),
                       labels = levels(d$variable),
                       expand = expansion(add = 0.6)) +
    scale_colour_manual(values = pal_campaign, drop = FALSE) +
    scale_shape_manual(values = c(Measured = 16, `Bound (< DL)` = 1),
                       limits = shape_levels, drop = FALSE, name = NULL) +
    labs(title = b, x = if (show_x_title) "Apparent removal (%)" else NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          plot.title = element_text(face = "bold", size = 11),
          legend.position = "bottom")
}

blocks_present <- intersect(block_labels, unique(plot_df$block))
n_vars <- map_int(blocks_present, ~ n_distinct(plot_df$variable[plot_df$block == .x]))

p_all <- wrap_plots(map2(blocks_present, seq_along(blocks_present),
                         ~ panel(.x, show_x_title = .y == length(blocks_present))),
                    ncol = 1, heights = n_vars + 1.2) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Apparent removal in the Rawson WWTP by block and season",
    subtitle = paste0("Grab samples, one value per season (microplastics: pooled ",
                      "replicates, 95% exact Poisson CI).\nHollow points with arrows: ",
                      "one side < detection limit, the true value lies in the arrow's direction."),
    caption = if (nrow(not_estimable) > 0)
      paste("Not estimable (influent and effluent < DL):",
            not_estimable %>% mutate(l = paste0(variable, " (", Season, ")")) %>%
              pull(l) %>% paste(collapse = ", "))
  ) &
  theme(legend.position = "bottom")

ggsave("plots/removal/removal_other_blocks.jpg", p_all,
       width = 8.5, height = 2.2 + 0.42 * sum(n_vars + 1.2), dpi = 300)


# 4. OPTIONAL: ALL BLOCKS NEXT TO THE PHARMA MODEL =============================
# Puts the pharma removals (censored model, 07: posterior median and 95% CrI,
# pooled over seasons) beside the other blocks. The other blocks are NOT
# averaged over seasons: several change sign between campaigns (e.g. Zn, FSS,
# microplastics) and a mean would hide that. Each season is drawn separately.
# Microbiology is left out of this figure (log reductions > 3, i.e. > 99.9 %,
# would compress the axis); it is in removal_other_blocks.jpg.

pharma_path <- "tables/S4_removal_censored.csv"
if (file.exists(pharma_path)) {
  pharma <- read_csv(pharma_path, show_col_types = FALSE) %>%
    transmute(block = "Pharmaceuticals", variable = Compound,
              estimate = "Pooled (censored model)",
              ratio = ratio_median, ratio_lo, ratio_hi, bound = "Measured")

  others <- plot_df %>%
    filter(group != "microbiology") %>%
    transmute(block = unname(block_labels[group]), variable,
              estimate = as.character(Season), ratio, ratio_lo, ratio_hi,
              bound = if_else(case == "exact", "Measured", "Bound (< DL)"))

  pal_est <- c(`Pooled (censored model)` = "grey20", pal_campaign)

  combo <- bind_rows(pharma, others) %>%
    mutate(block = factor(block, levels = c("Pharmaceuticals",
                                            setdiff(unname(block_labels), "Microbiology"))),
           estimate = factor(estimate, levels = names(pal_est)),
           bound = factor(bound, levels = shape_levels)) %>%
    mutate(variable = fct_reorder(variable, ratio, .fun = function(x) exp(mean(log(x))),
                                  .desc = TRUE))

  p_combo <- ggplot(combo, aes(ratio, variable, colour = estimate)) +
    geom_vline(xintercept = 1, colour = "grey50", linetype = "dashed", linewidth = 0.4) +
    geom_linerange(aes(xmin = ratio_lo, xmax = ratio_hi),
                   linewidth = 0.7, na.rm = TRUE,
                   position = position_dodge(width = 0.5)) +
    geom_point(aes(shape = bound), size = 2.6, stroke = 1,
               position = position_dodge(width = 0.5)) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y") +
    scale_x_log10(breaks = c(0.01, 0.1, 0.5, 1, 2, 10, 30),
                  labels = ratio_to_removal_lab) +
    scale_colour_manual(values = pal_est, name = NULL) +
    scale_shape_manual(values = c(Measured = 16, `Bound (< DL)` = 1),
                       limits = shape_levels, drop = FALSE, name = NULL) +
    labs(x = "Apparent removal (%), log concentration-ratio scale", y = NULL,
         title = "Apparent removal across all blocks",
         caption = str_wrap(paste(
           "Pharmaceuticals: posterior median and 95% CrI from the censored model,",
           "pooled over seasons. Other blocks: one value per season (microplastics:",
           "95% exact Poisson CI). Hollow points are bounds (one side < DL).",
           "Microbiology (> 99.9% removal) is shown in removal_other_blocks.jpg."), 120)) +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
          strip.text.y = element_text(angle = 0, hjust = 0, face = "bold"),
          plot.title = element_text(face = "bold"),
          plot.caption = element_text(hjust = 0),
          plot.caption.position = "plot",
          legend.position = "bottom")

  ggsave("plots/removal/removal_all_blocks.jpg", p_combo,
         width = 10, height = 0.3 * n_distinct(combo$variable) + 3, dpi = 300)
  write_csv(combo, "tables/removal/removal_all_blocks.csv", na = "")
} else {
  message("tables/S4_removal_censored.csv not found: run 07_censored_model.R ",
          "to get the combined figure with pharmaceuticals.")
}


# 5. EFFLUENT FRACTION IN THE RIVER, BY TRACER =================================
# Two-end-member mixing: downstream = (1 - f) * upstream + f * effluent, so
#   f = (D - U) / (E - U).
# f is only informative for tracers whose effluent concentration differs
# strongly from the river ((E - U) / U large); otherwise analytical noise in D
# and U is amplified without bound. Uncertainty: Monte Carlo with an assumed
# 10% analytical CV on U, E and D (no replicates are available for these
# variables, so this is an illustration of sensitivity, not a measured error).
# Carbamazepine (conservative pharmaceutical tracer) is below the LOD at both
# river sites, so it gives an upper bound: f < LOD(RD) / C(effluent).

set.seed(20240115)
mix_vars <- c("conductivity", "TDS", "NH4", "NO2_NO3", "PO4",
              "Cd", "Cr", "Cu", "Fe", "Ni", "Pb", "Zn")
mix_in <- harm$phys_long %>%
  mutate(across(c(Season, Site), as.character)) %>%
  filter(variable %in% mix_vars, Site %in% c("RWE", "RU", "RD"),
         censored == "quantified") %>%
  select(Season, variable, group, Site, value) %>%
  pivot_wider(names_from = Site, values_from = value) %>%
  filter(!is.na(RWE), !is.na(RU), !is.na(RD))

mc_f <- function(U, E, D, cv = 0.1, n = 20000) {
  f <- (D * rnorm(n, 1, cv) - U * rnorm(n, 1, cv)) /
       (E * rnorm(n, 1, cv) - U * rnorm(n, 1, cv))
  c(lo95 = unname(quantile(f, 0.025)), hi95 = unname(quantile(f, 0.975)))
}
mixing <- mix_in %>%
  rowwise() %>%
  mutate(contrast = (RWE - RU) / RU,
         f = (RD - RU) / (RWE - RU),
         ci = list(mc_f(RU, RWE, RD))) %>%
  ungroup() %>%
  mutate(f_lo95 = map_dbl(ci, "lo95"), f_hi95 = map_dbl(ci, "hi95"),
         informative = abs(contrast) >= 10) %>%
  select(-ci) %>%
  mutate(Season = factor(Season, season_levels)) %>%
  arrange(desc(informative), Season, desc(abs(contrast)))

# Carbamazepine upper bound from the pharmaceutical workbook (same ranges as
# 01_data_prep.R): effluent mean and the downstream LOD in each campaign.
path_pharma <- file.path("Datos", "Fármacos CENPAT- Paper 1.xlsx")
if (file.exists(path_pharma)) {
  rd_block <- function(rng, season) {
    readxl::read_xlsx(path_pharma, sheet = 1, range = rng, col_types = "text") %>%
      rename_with(str_trim) %>% mutate(Season = season)
  }
  ph <- bind_rows(rd_block("B5:BN13", "Winter"), rd_block("B19:BN27", "Summer"))
  cbz_col <- grep("CARBAMAZEPINA", names(ph), value = TRUE)
  lod_row <- function(rng) {
    v <- readxl::read_xlsx(path_pharma, sheet = 1, range = rng, col_names = FALSE,
                           col_types = "text", .name_repair = "minimal")
    as.numeric(unlist(v))
  }
  hdr <- names(readxl::read_xlsx(path_pharma, sheet = 1, range = "K5:BN5",
                                 col_types = "text"))
  j <- grep("CARBAMAZEPINA", hdr)
  cbz_lod <- c(Winter = lod_row("K16:BN16")[j], Summer = lod_row("K30:BN30")[j])
  cbz <- ph %>%
    transmute(Season, Site = str_trim(`Nombre del Sitio`),
              conc = suppressWarnings(as.numeric(.data[[cbz_col]]))) %>%
    filter(Site == "RWE") %>%
    group_by(Season) %>% summarise(C_eff = mean(conc, na.rm = TRUE), .groups = "drop") %>%
    mutate(LOD_river = cbz_lod[Season], f_upper = LOD_river / C_eff)
  write_csv(cbz, "tables/removal/mixing_carbamazepine_bound.csv")
  print(cbz)
}
write_csv(mixing, "tables/removal/mixing_effluent_fraction.csv")
print(mixing %>% select(Season, variable, contrast, f, f_lo95, f_hi95, informative), n = Inf)


# 6. PLAUSIBILITY OF THE TOTAL METAL DATA ======================================
# In the oxic, near-neutral river (DO 7.6-9.3 mg/L, pH 7.4-7.6) these metals
# are expected to be mostly particulate, so total metal / suspended solids
# gives an (upper-bound) metal content of the suspended matter. Compared with
# the upper continental crust (Rudnick and Gao 2003): Cd 0.09, Cr 92, Cu 28,
# Fe 39,200, Ni 47, Pb 17, Zn 67 mg/kg. TSS is used (conservative: FSS would
# give higher contents). Enrichment factors of several hundred in a river with
# no major mining upstream point to an analytical or sampling problem rather
# than to real contamination.

ucc <- c(Cd = 0.09, Cr = 92, Cu = 28, Fe = 39200, Ni = 47, Pb = 17, Zn = 67)
metal_spm <- harm$phys_long %>%
  mutate(across(c(Season, Site), as.character)) %>%
  filter(Site %in% c("RU", "RD"), variable %in% c(names(ucc), "TSS")) %>%
  select(Season, Site, variable, value, censored) %>%
  pivot_wider(names_from = variable, values_from = c(value, censored)) %>%
  pivot_longer(starts_with("value_") & !ends_with("TSS"),
               names_to = "metal", names_prefix = "value_", values_to = "metal_mg_L") %>%
  mutate(content_mg_kg = metal_mg_L / value_TSS * 1e6,
         ucc_mg_kg = ucc[metal],
         enrichment = content_mg_kg / ucc_mg_kg,
         Season = factor(Season, season_levels)) %>%
  filter(!is.na(content_mg_kg)) %>%
  select(Season, Site, metal, metal_mg_L, TSS_mg_L = value_TSS, content_mg_kg,
         ucc_mg_kg, enrichment) %>%
  arrange(Season, metal, Site)
write_csv(metal_spm, "tables/removal/metal_plausibility_spm.csv")
print(metal_spm, n = Inf)


# Handoff ----------------------------------------------------------------------
saveRDS(list(removal_phys = removal_phys, summary_phys = summary_phys,
             removal_mp = removal_mp, mp_size_test = mp_size_test,
             mp_shape_change = mp_shape_change, mixing = mixing,
             metal_spm = metal_spm),
        "cache/10_removal.rds")
