# ==============================================================================
# PHARMACEUTICAL APPARENT REMOVAL ANALYSIS — MASTER PIPELINE
# ==============================================================================
# Loads the CENPAT dataset (winter + summer campaigns), builds an ordinal and a
# quantitative Bayesian model of apparent removal across the treatment plant,
# and fits a censored log-normal model (the recommended primary analysis).
# Outputs: tables/ (CSV) and plots/ (JPEG), numbered to match the manuscript.
# ==============================================================================

# 0. LIBRARIES AND SETUP ========================================================
library(tidyverse)
library(readxl)
library(Gifi)       # CATPCA
library(ggrepel)
library(ggnewscale)
library(ggalluvial)
library(rethinking) # Bayesian inference (ulam)
library(tidybayes)
library(patchwork)

set.seed(20240115)

# Campaign palette used across every figure: cold for winter, warm for summer.
pal_campaign <- c(Winter = "#0077b6", Summer = "#e76f51")
pal_cold     <- "#0077b6"
pal_warm     <- "#c1440e"

dir.create("plots",  showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)

path <- "Datos/Fármacos CENPAT- Paper 1.xlsx"
stopifnot(file.exists(path))


# 1. DATA LOADING AND PREPROCESSING ============================================

# Read as text: analyte columns are numeric in one campaign and mixed text in
# the other, so col_types = "text" keeps both blocks compatible for bind_rows().
# Column names are trimmed (the winter header carries trailing spaces the
# summer one lacks) so the two blocks share columns instead of half-filling two.
read_block <- function(rng, season) {
  read_xlsx(path, sheet = 1, range = rng, col_types = "text") %>%
    rename_with(str_trim) %>%
    mutate(Season = season)
}

data_raw <- bind_rows(
  read_block("B5:BN13",  "Winter"),
  read_block("B19:BN27", "Summer")
) %>%
  rename(Site = `Nombre del Sitio`, Code = `CÓDIGO MUESTRA`) %>%
  select(-any_of("Fecha Monitoreo")) %>%
  # Replicate ID from the sample code. Site prefixes vary in length (RWIA vs
  # RUA), so match the prefix explicitly rather than slicing a fixed position.
  mutate(Rep = str_match(Code, "^(RWI|RWE|RU|RD)([AB])")[, 3])

stopifnot(!anyNA(data_raw$Rep), nrow(data_raw) == 16)

# Clean analyte column names (source has leading spaces, e.g. " azythromycin").
data_raw <- data_raw %>%
  rename_with(~ .x %>%
                str_extract("(?<=\\[).+(?=\\])") %>%
                str_to_lower() %>%
                str_trim(),
              .cols = starts_with("["))

# Normalise analyte names to English INN spellings (the source mixes Spanish
# forms and misspellings) so every downstream figure and table is consistent.
name_fix <- c(
  "amoxicilina"            = "amoxicillin",
  "azythromycin"           = "azithromycin",
  "cafeina"                = "caffeine",
  "carbamazepina"          = "carbamazepine",
  "doxycline"              = "doxycycline",
  "nitrofurantoine"        = "nitrofurantoin",
  "oxacilin"               = "oxacillin",
  "oxcarbazepina"          = "oxcarbazepine",
  "penicilina g"           = "penicillin G",
  "penicilina v"           = "penicillin V",
  "roxythromycin"          = "roxithromycin",
  "sulfaguanidin"          = "sulfaguanidine",
  "sulfamethoxipyridazine" = "sulfamethoxypyridazine",
  "sulfixosazol"           = "sulfisoxazole"
)
data_raw <- data_raw %>%
  rename_with(~ unname(ifelse(.x %in% names(name_fix), name_fix[.x], .x)))

id_cols   <- c("Nombre completo muestra", "Code", "Matriz", "Solicitante",
               "Fracción", "Determinaciones", "Proyecto", "Site", "Season", "Rep")
chem_cols <- setdiff(names(data_raw), id_cols)
message("Analytes screened: ", length(chem_cols))


# LOD/LOQ tables for both campaigns, needed for the harmonised recoding (§1b)
# and the analytical-shift covariate (§5). Excel rows: winter LOQ 15, LOD 16;
# summer LOQ 29, LOD 30.
read_limits <- function(rng, season, kind) {
  read_xlsx(path, sheet = 1, range = rng, col_names = FALSE, col_types = "text") %>%
    unlist(use.names = FALSE) %>%
    as.numeric() %>%
    set_names(chem_cols) %>%
    enframe(name = "Compound", value = kind) %>%
    mutate(Season = season)
}

limits <- purrr::reduce(
  list(
    bind_rows(read_limits("K15:BN15", "Winter", "LOQ"),
              read_limits("K29:BN29", "Summer", "LOQ")),
    bind_rows(read_limits("K16:BN16", "Winter", "LOD"),
              read_limits("K30:BN30", "Summer", "LOD"))
  ),
  left_join, by = c("Compound", "Season")
) %>%
  group_by(Compound) %>%
  mutate(LOD_h     = max(LOD, na.rm = TRUE),      # harmonised = worse of the two
         LOQ_h     = max(LOQ, na.rm = TRUE),
         log_ratio = log10(LOD[Season == "Summer"] / LOD[Season == "Winter"])) %>%
  ungroup() %>%
  mutate(across(c(LOD_h, LOQ_h), ~ if_else(is.infinite(.x), NA_real_, .x)))

write_csv(limits, "tables/S1_detection_limits.csv")


# Long format, built once here so it is not re-derived downstream with
# inconsistent filters.
data_long <- data_raw %>%
  select(all_of(c("Code", "Site", "Season", "Rep", chem_cols))) %>%
  pivot_longer(all_of(chem_cols), names_to = "Compound", values_to = "raw") %>%
  mutate(raw = str_replace(str_trim(raw), "^˂", "<")) %>%   # stray U+02C2 in legends
  left_join(limits, by = c("Compound", "Season"))

# Campaign-specific ordinal scale (primary analysis).
to_ordinal <- function(raw) {
  v <- suppressWarnings(as.numeric(raw))
  case_when(
    raw == "<LOD"               ~ 0L,
    raw %in% c("<LOQ", "<LLOQ") ~ 1L,
    !is.na(v) & v > 0           ~ 2L,
    TRUE                        ~ NA_integer_
  )
}

# Harmonised recoding, against the worse limit of the two campaigns. Exact for
# quantified values; for censored values it is determinate only when the
# censoring interval falls entirely inside one harmonised category, otherwise
# NA (dropped from the sensitivity analysis). Asymmetric: it can tell you which
# winter detections survive, but not whether a summer non-detect hides a real
# occurrence below the summer LOD.
to_ordinal_harm <- function(raw, LOD_c, LOQ_c, LOD_h, LOQ_h) {
  v <- suppressWarnings(as.numeric(raw))
  out <- rep(NA_integer_, length(raw))

  q <- !is.na(v)                                   # quantified: recompute directly
  out[q] <- if_else(v[q] <  LOD_h[q], 0L,
            if_else(v[q] <  LOQ_h[q], 1L, 2L))

  d <- !q & raw == "<LOD"                          # true value < LOD_c
  out[d] <- if_else(LOD_c[d] <= LOD_h[d], 0L, NA_integer_)

  l <- !q & raw %in% c("<LOQ", "<LLOQ")            # true value in (LOD_c, LOQ_c)
  out[l] <- case_when(
    LOQ_c[l] <= LOD_h[l]                          ~ 0L,
    LOD_c[l] >= LOQ_h[l]                          ~ 2L,
    LOD_c[l] >= LOD_h[l] & LOQ_c[l] <= LOQ_h[l]   ~ 1L,
    TRUE                                          ~ NA_integer_
  )
  out
}

data_long <- data_long %>%
  mutate(
    ord      = to_ordinal(raw),
    ord_harm = to_ordinal_harm(raw, LOD, LOQ, LOD_h, LOQ_h)
  )


# 1b. RECLASSIFICATION DIAGNOSTIC ==============================================
# Justifies keeping the campaign-specific scale over a blanket "LOD ratio < 2"
# screen: e.g. trimethoprim has a 6x shift and zero reclassification, while
# sulfathiazole has a 12x shift and four. Report the agreement rate and the
# per-compound table (S2) in the manuscript.

reclass <- data_long %>%
  filter(!is.na(ord)) %>%
  summarise(
    n_cells       = n(),
    n_determinate = sum(!is.na(ord_harm)),
    n_changed     = sum(!is.na(ord_harm) & ord != ord_harm),
    .by = NULL
  )
print(reclass)
message(sprintf("Agreement between scales: %.1f%%",
                100 * (1 - reclass$n_changed / reclass$n_determinate)))

reclass_by_cpd <- data_long %>%
  filter(!is.na(ord)) %>%
  summarise(changed        = sum(!is.na(ord_harm) & ord != ord_harm),
            indeterminate  = sum(is.na(ord_harm)),
            LOD_ratio      = round(10^first(log_ratio), 2),
            .by = Compound) %>%
  arrange(desc(changed))
write_csv(reclass_by_cpd, "tables/S2_reclassification_by_compound.csv")
print(reclass_by_cpd, n = Inf)


# 2. COMPOUND FILTERING ========================================================
all_na <- data_long %>% summarise(k = all(is.na(ord)), .by = Compound) %>%
            filter(k) %>% pull(Compound)
no_var <- data_long %>% filter(!is.na(ord)) %>%
            summarise(k = n_distinct(ord), .by = Compound) %>%
            filter(k <= 1) %>% pull(Compound)
compounds_keep <- setdiff(chem_cols, union(all_na, no_var))

message("Screened: ", length(chem_cols),
        " | no valid result: ", length(all_na), " (", paste(all_na, collapse = ", "), ")",
        " | zero variance: ", length(no_var), " (", paste(no_var, collapse = ", "), ")",
        " | retained: ", length(compounds_keep))
# Caffeine drops out here: quantified in every sample, hence zero ordinal
# variance, despite being the most informative tracer in the dataset. It is
# excluded on purely technical grounds here and reappears in §10.

# Optional recovery-based exclusion (lab-reported mean recovery per analyte;
# several are low: erythromycin 25%, penicillin G 24%, propranolol 28%).
# recovery_min <- 40
# compounds_keep <- setdiff(compounds_keep, low_recovery_compounds)

dat <- data_long %>% filter(Compound %in% compounds_keep)


# 3. MULTIVARIATE ORDINATION (CATPCA) ==========================================
# Hierarchical clustering was evaluated and dropped: under a valid Euclidean
# distance no linkage method supports k = 3, the best-supported partition
# (k = 2) merely isolates two compounds detected almost only in river samples,
# and its average silhouette (0.48) sits in Kaufman & Rousseeuw's weak band.
# The data show a continuous Dimension-2 gradient, not discrete groups, so the
# analysis stops at the biplot and loadings (see §3b for the supporting table).

ord_matrix <- dat %>%
  select(Code, Compound, ord) %>%
  pivot_wider(names_from = Compound, values_from = ord) %>%
  column_to_rownames("Code") %>%
  as.matrix()

meta <- data_raw %>% select(Code, Site, Season, Rep) %>%
  slice(match(rownames(ord_matrix), Code))

res_catpca <- princals(as.data.frame(ord_matrix), ndim = 4, ordinal = TRUE)

vaf  <- 100 * res_catpca$evals / ncol(ord_matrix)
vaf4 <- vaf[1:4]
message(sprintf("VAF: D1 %.1f%%  D2 %.1f%%  cumulative (4 dims) %.1f%%",
                vaf4[1], vaf4[2], sum(vaf4)))

res_scores <- as_tibble(res_catpca$objectscores) %>%
  mutate(Site = meta$Site, Season = meta$Season) %>% rename(D1 = 1, D2 = 2)

res_loadings <- as_tibble(res_catpca$loadings) %>%
  mutate(Compound = rownames(res_catpca$loadings)) %>% rename(D1 = 1, D2 = 2)

# Arrows coloured by their own D2 loading: the gradient is the result, so the
# figure shows it continuously rather than cut into arbitrary groups.
plot_catpca <- ggplot() +
  geom_point(data = res_scores, aes(D1, D2, color = Season, shape = Site), size = 3) +
  scale_color_manual(values = pal_campaign) +
  labs(color = "Campaign", shape = "Site",
       x = sprintf("Dimension 1 (%.1f%%)", vaf4[1]),
       y = sprintf("Dimension 2 (%.1f%%)", vaf4[2])) +
  new_scale_color() +
  geom_segment(data = res_loadings, aes(0, 0, xend = D1, yend = D2, color = D2),
               arrow = arrow(length = unit(0.2, "cm")), alpha = 0.8) +
  geom_text_repel(data = res_loadings, aes(D1, D2, label = Compound, color = D2),
                  size = 3, show.legend = FALSE) +
  scale_color_gradient2(low = pal_cold, mid = "grey70", high = pal_warm,
                        midpoint = 0, name = "D2 loading") +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", alpha = 0.5) +
  theme_minimal()

ggsave("plots/01_biplot_catpca.jpg", plot_catpca, width = 10, height = 8, dpi = 320)

lab_y <- res_loadings$Compound[which.max(res_loadings$D2)]
plot_loadings_bar <- res_loadings %>%
  ggplot() +
  geom_col(aes(D2, fct_reorder(Compound, D2), fill = D2)) +
  scale_fill_gradient2(low = pal_cold, mid = "grey80", high = pal_warm,
                       midpoint = 0, name = "D2 loading") +
  annotate("text", x = c(-0.5, 0.5), y = lab_y, label = c("Winter", "Summer")) +
  theme_bw() + xlim(-1, 1) +
  labs(x = "Loading on Dimension 2", y = "Compound")

ggsave("plots/01b_loadings_importance.jpg", plot_loadings_bar,
       width = 8, height = 6, dpi = 320)


# 3b. EVIDENCE BEHIND THE DIMENSION 2 GRADIENT (Table S8) ======================
# Per-compound loading, detection frequency by campaign, LOD ratio,
# reclassification count (§1b) and recovery, so any claim about the gradient
# can be checked directly.
#
# With only two sampling events, campaign is confounded with everything that
# differed between those two days (season, flow, rainfall, upstream inputs,
# analytical batch, detection limits). Report this as a CAMPAIGN contrast, not
# a seasonal effect, and do not run PERMANOVA: the 8 samples per campaign are
# 4 sites x 2 duplicates from a single day, so permutation would treat one
# sampling occasion as 8 independent replicates (pseudoreplication).

recovery_tab <- read_xlsx(path, sheet = 1, range = "K32:BN32",
                          col_names = FALSE, col_types = "text") %>%
  unlist(use.names = FALSE) %>% as.numeric() %>%
  set_names(chem_cols) %>%
  enframe(name = "Compound", value = "recovery_pct")

det_freq <- dat %>%
  filter(!is.na(ord)) %>%
  summarise(detected = sum(ord > 0), n = n(), .by = c(Compound, Season)) %>%
  mutate(freq = paste0(detected, "/", n)) %>%
  select(Compound, Season, freq) %>%
  pivot_wider(names_from = Season, values_from = freq, names_prefix = "det_")

d2_evidence <- res_loadings %>%
  select(Compound, D1, D2) %>%
  left_join(det_freq, by = "Compound") %>%
  left_join(select(reclass_by_cpd, Compound, reclassified = changed, LOD_ratio),
            by = "Compound") %>%
  left_join(recovery_tab, by = "Compound") %>%
  mutate(robust = (reclassified == 0 | LOD_ratio < 2) & recovery_pct >= 40) %>%
  arrange(desc(D2))

write_csv(d2_evidence, "tables/S8_dimension2_evidence.csv")
print(d2_evidence, n = Inf)
message("Compounds failing the robustness screen: ",
        paste(d2_evidence$Compound[!d2_evidence$robust], collapse = ", "))


# 4. ORDINAL TRANSITION FLOW (SANKEY) ==========================================
# Influent/effluent pairs matched on Season + Rep + Compound so each pairing is
# a genuine paired sample rather than an incidental positional match.

pairs_ord <- inner_join(
  filter(dat, Site == "RWI") %>% select(Season, Rep, Compound, ord, ord_harm),
  filter(dat, Site == "RWE") %>% select(Season, Rep, Compound, ord, ord_harm),
  by = c("Season", "Rep", "Compound"), suffix = c("_RWI", "_RWE")
)
stopifnot(nrow(pairs_ord) == length(compounds_keep) * 2 * 2)
message("Paired influent/effluent observations: ", nrow(pairs_ord))

lab3 <- c("<LOD", "<LOQ", "Quantified")
sankey_counts <- pairs_ord %>%
  mutate(across(c(ord_RWI, ord_RWE), ~ factor(.x, levels = 0:2, labels = lab3))) %>%
  count(Season, ord_RWI, ord_RWE) %>%
  drop_na()

plot_sankey <- ggplot(sankey_counts, aes(axis1 = ord_RWI, axis2 = ord_RWE, y = n)) +
  geom_alluvium(aes(fill = ord_RWI), width = 1/12, alpha = 0.6) +
  geom_stratum(width = 1/4, fill = "white", color = "grey") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_fill_manual(values = c("<LOD" = "#abd1c6", "<LOQ" = "#e9c46a",
                               "Quantified" = "#e76f51")) +
  facet_wrap(~Season) + theme_minimal() +
  labs(x = "Treatment stage", y = "Detection frequency", fill = "Influent level") +
  scale_x_discrete(limits = c("Influent (RWI)", "Effluent (RWE)"), expand = c(.05, .05))

ggsave("plots/02_sankey_removal.jpg", plot_sankey, width = 12, height = 7, dpi = 320)

# Compounds that increased across the plant — name them in the Results.
increases <- pairs_ord %>% filter(ord_RWE > ord_RWI) %>%
  mutate(survives_harmonisation = ord_harm_RWE > ord_harm_RWI)
print(increases %>% select(Compound, Season, Rep, ord_RWI, ord_RWE,
                           survives_harmonisation))


# ==============================================================================
# 5. BAYESIAN MODEL: ORDINAL REGRESSION (SYSTEMIC PERSISTENCE)
# ==============================================================================

# z is the compound's analytical shift: zero in winter, mean-centred within
# summer. b_lod (model 5.D) tests whether compounds with a larger-than-average
# limit shift show a larger apparent persistence change; a posterior
# concentrated near zero is evidence the seasonal signal is not a sensitivity
# artefact. Centring keeps b_lod identified separately from the season intercept.
z_tab <- limits %>% distinct(Compound, log_ratio) %>%
  filter(Compound %in% compounds_keep) %>%
  mutate(z_c = log_ratio - mean(log_ratio, na.rm = TRUE))

model_ord <- pairs_ord %>%
  left_join(z_tab, by = "Compound") %>%
  mutate(z = if_else(Season == "Summer", z_c, 0)) %>%
  drop_na(ord_RWI, ord_RWE, z)

stopifnot(nrow(model_ord) == 92)

d_clean <- list(
  S           = model_ord$ord_RWE + 1L,
  Ent         = model_ord$ord_RWI + 1L,
  id_season   = as.integer(as.factor(model_ord$Season)),
  id_compound = as.integer(as.factor(model_ord$Compound)),
  z           = model_ord$z
)
# Guard: a stray factor here would let as.integer() + 1 silently yield 2/3/4
# and dordlogit() would return nonsense instead of erroring.
stopifnot(all(d_clean$S %in% 1:3), all(d_clean$Ent %in% 1:3))

season_levels <- levels(as.factor(model_ord$Season))   # for labelling posteriors

# 5.A Hierarchical (partial pooling)
# Non-centred parameterisation with adapt_delta = 0.99: the centred version
# does not converge on this 92-row dataset (R-hat 1.4-1.6), from the usual
# hierarchical funnel plus a_bar running against the upper bound of rho
# (inv_logit saturates above a_bar ~ 3). If a_bar keeps running to +4 with rho
# piled at 1.0 after refitting, the bound is doing the work and the parameter
# is not identified by these data.
m_ordinal_pulled <- ulam(
  alist(
    S ~ dordlogit(phi, cutpoints),
    phi <- rho * (Ent - 1),
    logit(rho) <- a_bar + z_compound[id_compound] * sigma_f + b_season[id_season],
    a_bar ~ dnorm(0, 1),
    z_compound[id_compound] ~ dnorm(0, 1),
    b_season[id_season] ~ dnorm(0, 0.5),
    sigma_f ~ dexp(1),
    cutpoints ~ dnorm(0, 1.5)
  ),
  data = d_clean, chains = 4, cores = 4, iter = 4000, log_lik = TRUE,
  control = list(adapt_delta = 0.99, max_treedepth = 13)
)

# Hard convergence guard, run after every model: never let a non-converged fit
# reach a figure.
check_convergence <- function(m, name) {
  r <- max(precis(m, depth = 2)$rhat, na.rm = TRUE)
  if (r > 1.01) warning(sprintf("%s: max R-hat = %.3f — DO NOT REPORT", name, r),
                        call. = FALSE)
  else message(sprintf("%s: max R-hat = %.3f  OK", name, r))
  invisible(r)
}
check_convergence(m_ordinal_pulled, "m_ordinal_pulled")

# 5.B No pooling (fixed regularising prior)
m_ordinal_nopool <- ulam(
  alist(
    S ~ dordlogit(phi, cutpoints),
    phi <- rho * (Ent - 1),
    logit(rho) <- a_bar + a_compound[id_compound] + b_season[id_season],
    a_bar ~ dnorm(0, 1.5),
    a_compound[id_compound] ~ dnorm(0, 1),
    b_season[id_season] ~ dnorm(0, 0.5),
    cutpoints ~ dnorm(0, 1.5)
  ),
  data = d_clean, chains = 4, cores = 4, iter = 4000, log_lik = TRUE
)

# 5.C Null (uniform persistence)
m_ordinal_null <- ulam(
  alist(
    S ~ dordlogit(phi, cutpoints),
    phi <- rho * (Ent - 1),
    logit(rho) <- a_bar + b_season[id_season],
    a_bar ~ dnorm(0, 1.5),
    b_season[id_season] ~ dnorm(0, 0.5),
    cutpoints ~ dnorm(0, 1.5)
  ),
  data = d_clean, chains = 4, cores = 4, iter = 4000, log_lik = TRUE
)

# 5.D Analytical-shift model
m_ordinal_lod <- ulam(
  alist(
    S ~ dordlogit(phi, cutpoints),
    phi <- rho * (Ent - 1),
    logit(rho) <- a_bar + z_compound[id_compound] * sigma_f + b_season[id_season] + b_lod * z,
    a_bar ~ dnorm(0, 1),
    z_compound[id_compound] ~ dnorm(0, 1),
    b_season[id_season] ~ dnorm(0, 0.5),
    b_lod ~ dnorm(0, 0.5),
    sigma_f ~ dexp(1),
    cutpoints ~ dnorm(0, 1.5)
  ),
  data = d_clean, chains = 4, cores = 4, iter = 4000, log_lik = TRUE,
  control = list(adapt_delta = 0.99, max_treedepth = 13)
)
check_convergence(m_ordinal_lod, "m_ordinal_lod")

check_convergence(m_ordinal_nopool, "m_ordinal_nopool")
check_convergence(m_ordinal_null,   "m_ordinal_null")

waic_ordinal <- compare(m_ordinal_pulled, m_ordinal_nopool,
                                m_ordinal_null,  m_ordinal_lod)
print(waic_ordinal)
print(precis(m_ordinal_lod, depth = 2, pars = "b_lod"))

jpeg("plots/02b_waic_comparison_ordinal.jpg", width = 8, height = 6, units = "in", res = 320)
plot(waic_ordinal, main = "")
dev.off()

jpeg("plots/03_precis_ordinal_model.jpg", width = 8, height = 6, units = "in", res = 320)
plot(precis(m_ordinal_pulled, depth = 2), main = "")
dev.off()


# 5.E HARMONISED SENSITIVITY MODEL =============================================
# Fitted on the common-limit recoding. Some observations become indeterminate
# under harmonisation, so N differs from the primary model and this CANNOT go
# into compare() — WAIC is not comparable across different data. Compare the
# posteriors directly instead.

model_ord_h <- pairs_ord %>% drop_na(ord_harm_RWI, ord_harm_RWE)
message("Harmonised sensitivity: ", nrow(model_ord_h), " of ", nrow(pairs_ord), " pairs retained")

d_harm <- list(
  S           = model_ord_h$ord_harm_RWE + 1L,
  Ent         = model_ord_h$ord_harm_RWI + 1L,
  id_season   = as.integer(as.factor(model_ord_h$Season)),
  id_compound = as.integer(as.factor(model_ord_h$Compound))
)

m_ordinal_harm <- ulam(
  alist(
    S ~ dordlogit(phi, cutpoints),
    phi <- rho * (Ent - 1),
    logit(rho) <- a_bar + z_compound[id_compound] * sigma_f + b_season[id_season],
    a_bar ~ dnorm(0, 1),
    z_compound[id_compound] ~ dnorm(0, 1),
    b_season[id_season] ~ dnorm(0, 0.5),
    sigma_f ~ dexp(1),
    cutpoints ~ dnorm(0, 1.5)
  ),
  data = d_harm, chains = 4, cores = 4, iter = 4000, log_lik = TRUE,
  control = list(adapt_delta = 0.99, max_treedepth = 13)
)
check_convergence(m_ordinal_harm, "m_ordinal_harm")

jpeg("plots/03b_scale_sensitivity.jpg", width = 8, height = 6, units = "in", res = 320)
plot(coeftab(m_ordinal_pulled, m_ordinal_harm), pars = c("a_bar", "sigma_f"))
dev.off()


# ==============================================================================
# 6. BAYESIAN MODEL: QUANTITATIVE APPARENT REMOVAL
# ==============================================================================
# Influent/effluent pairs matched explicitly on Season + Rep + Compound (not by
# positional indexing), so row order in the source file can never mispair them.

tracers <- c("acetaminophen", "caffeine", "sulfamethoxazole", "atenolol")
stopifnot(all(tracers %in% chem_cols))

quant_long <- data_long %>%
  filter(Compound %in% tracers, Site %in% c("RWI", "RWE")) %>%
  mutate(Conc = suppressWarnings(as.numeric(raw)))

d_pair_quant <- inner_join(
  filter(quant_long, Site == "RWI") %>% select(Season, Rep, Compound, E = Conc),
  filter(quant_long, Site == "RWE") %>% select(Season, Rep, Compound, S = Conc),
  by = c("Season", "Rep", "Compound")
) %>% drop_na(E, S)

# Observed per-event removals: with N = 4 per compound, report the raw numbers
# alongside the shrunk posteriors.
obs_removal <- d_pair_quant %>% mutate(removal = 100 * (1 - S / E))
write_csv(obs_removal, "tables/S3_observed_tracer_removal.csv")
print(obs_removal %>% summarise(mean = mean(removal), min = min(removal),
                                max = max(removal), n = n(), .by = Compound))
message("Observations per compound: ", nrow(d_pair_quant) / length(tracers),
        " (2 campaigns x 2 field duplicates). Independent sampling events: 2.")

d_list_quant <- list(
  logS  = log(d_pair_quant$S),
  logE  = log(d_pair_quant$E),
  f_idx = as.integer(as.factor(d_pair_quant$Compound)),
  v_idx = as.integer(as.factor(d_pair_quant$Season))
)

# a_bar ~ dnorm(-1, 0.5) constrains the prior so rho < 1 (no net production of
# mass inside the plant), centring rho at ~0.37 with most mass below 1.
# b_season captures real seasonal variation (e.g. atenolol removal is 31-32%
# in winter vs 67-78% in summer) that would otherwise be absorbed into sigma.
m_quant <- ulam(
  alist(
    logS ~ dnorm(mu, sigma),
    mu <- logE + log_rho,
    log_rho <- a_bar + a_compound[f_idx] + b_season[v_idx],
    a_bar ~ dnorm(-1, 0.5),
    a_compound[f_idx] ~ dnorm(0, sigma_f),
    b_season[v_idx] ~ dnorm(0, 0.3),
    sigma_f ~ dexp(1),
    sigma ~ dexp(1)
  ),
  data = d_list_quant, chains = 4, cores = 4, iter = 2000, log_lik = TRUE
)

m_quant_null <- ulam(
  alist(
    logS ~ dnorm(mu, sigma),
    mu <- logE + a_bar,
    a_bar ~ dnorm(-1, 0.5),
    sigma ~ dexp(1)
  ),
  data = d_list_quant, chains = 4, cores = 4, iter = 2000, log_lik = TRUE
)

check_convergence(m_quant,      "m_quant")
check_convergence(m_quant_null, "m_quant_null")

waic_quant <- compare(m_quant, m_quant_null)
print(waic_quant)

jpeg("plots/03_precis_quantitative_model.jpg", width = 8, height = 6, units = "in", res = 320)
plot(precis(m_quant, depth = 2), main = "")
dev.off()

jpeg("plots/04_waic_comparison_quantitative.jpg", width = 8, height = 6, units = "in", res = 320)
plot(waic_quant, main = "")
dev.off()


# 7. BAYESIAN DIAGNOSTICS ======================================================

df_p_ord   <- as.data.frame(precis(m_ordinal_pulled, depth = 2)) %>% rownames_to_column("Param")
df_p_cuant <- as.data.frame(precis(m_quant,          depth = 2)) %>% rownames_to_column("Param")

rhat_plot <- function(df, col) {
  ggplot(df, aes(ess_bulk, rhat)) +
    geom_vline(xintercept = 1000, linetype = "dashed", color = "gray") +
    geom_hline(yintercept = 1.01, linetype = "dashed", color = "red") +
    geom_point(color = col, size = 3, alpha = 0.7) + theme_bw() +
    labs(x = "Bulk effective sample size", y = expression(hat(R)))
}
ggsave("plots/05_diagnostics_rhat.jpg",
       rhat_plot(df_p_ord, "#0077b6") | rhat_plot(df_p_cuant, "#e76f51"),
       width = 12, height = 5, dpi = 320)

# Posterior predictive checks. NOTE: this checks marginal category proportions
# only, not the proportional-odds assumption — a model with category-specific
# effects would reproduce these marginals equally well.
sim_ord    <- sim(m_ordinal_pulled)
df_ppc_ord <- tibble(
  Category   = rep(lab3, 2),
  Source     = rep(c("Observed", "Simulated"), each = 3),
  Proportion = c(as.numeric(table(factor(d_clean$S, levels = 1:3)) / length(d_clean$S)),
                 as.numeric(table(factor(sim_ord,   levels = 1:3)) / length(sim_ord)))
) %>% mutate(Category = factor(Category, levels = lab3))

plot_ppc_ord <- ggplot(df_ppc_ord, aes(Category, Proportion, fill = Source)) +
  geom_col(position = "dodge", color = "black", alpha = 0.8) +
  scale_fill_manual(values = c(Observed = "gray40", Simulated = "#0077b6")) +
  theme_minimal() + labs(x = NULL) +
  theme(legend.position = "top", legend.title = element_blank())

sim_logS <- sim(m_quant)
df_sims  <- as.data.frame(t(sim_logS[1:100, ])) %>%
  pivot_longer(everything(), names_to = "sim_id", values_to = "value")

plot_ppc_cuant <- ggplot() +
  geom_line(data = df_sims, stat = "density", aes(value, group = sim_id),
            color = "#e76f51", alpha = 0.1) +
  geom_density(data = tibble(value = d_list_quant$logS), aes(value),
               color = "black", linewidth = 1.2) +
  theme_minimal() + labs(x = "log(effluent concentration)", y = "Density")

ggsave("plots/06_diagnostics_ppc.jpg", plot_ppc_ord | plot_ppc_cuant,
       width = 12, height = 6, dpi = 320)

# Influence (Pareto k)
loo_plot <- function(k, labels, col) {
  df <- tibble(Index = seq_along(k), k = k, Compound = labels) %>%
    mutate(Alert = if_else(k > 0.5, "High influence", "Normal"))
  ggplot(df, aes(Index, k, color = Alert)) +
    geom_hline(yintercept = c(0.5, 0.7), linetype = "dashed",
               color = c("gray", "red")) +
    geom_point(size = 3, alpha = 0.8) +
    geom_text_repel(data = filter(df, k > 0.7), aes(label = Compound),
                    color = "black", size = 3.5, box.padding = 0.5) +
    scale_color_manual(values = c("High influence" = "red", Normal = col)) +
    theme_bw() + labs(x = "Observation index", y = "Pareto k") +
    theme(legend.position = "none")
}
loo_cuant <- PSIS(m_quant,          pointwise = TRUE)
loo_ord   <- PSIS(m_ordinal_pulled, pointwise = TRUE)
ggsave("plots/07_loo_quantitative.jpg",
       loo_plot(loo_cuant$k, d_pair_quant$Compound, "black"), width = 8, height = 6, dpi = 320)
ggsave("plots/08_loo_ordinal.jpg",
       loo_plot(loo_ord$k, model_ord$Compound, "#0077b6"), width = 8, height = 6, dpi = 320)

# Prior predictive checks
plot_prior_cuant <- ggplot(tibble(rho = exp(extract.prior(m_quant)$a_bar)), aes(rho)) +
  geom_density(fill = "darkgreen", color = "darkgreen", alpha = 0.5) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red", linewidth = 1) +
  coord_cartesian(xlim = c(0, 3)) + theme_minimal() +
  labs(x = "Baseline persistence rate (rho)", y = "Prior density")

plot_prior_ord <- ggplot(tibble(rho = inv_logit(extract.prior(m_ordinal_pulled)$a_bar)),
                         aes(rho)) +
  geom_density(fill = "#0077b6", color = "darkblue", alpha = 0.5) +
  coord_cartesian(xlim = c(0, 1)) + theme_minimal() +
  labs(x = "Baseline persistence coefficient (rho)", y = "Prior density")

ggsave("plots/09_prior_predictive.jpg", plot_prior_cuant | plot_prior_ord,
       width = 12, height = 5, dpi = 320)

# Outlier robustness. Subset list built explicitly rather than with a bare
# map(): rethinking exports its own map() (a quadratic-approximation fitter)
# and, loaded after tidyverse, shadows purrr::map().
safe <- which(loo_cuant$k <= 0.5)
d_list_quant_clean <- list(
  logS  = d_list_quant$logS[safe],
  logE  = d_list_quant$logE[safe],
  f_idx = d_list_quant$f_idx[safe],
  v_idx = d_list_quant$v_idx[safe]
)

m_quant_clean <- ulam(
  alist(
    logS ~ dnorm(mu, sigma),
    mu <- logE + log_rho,
    log_rho <- a_bar + a_compound[f_idx] + b_season[v_idx],
    a_bar ~ dnorm(-1, 0.5),
    a_compound[f_idx] ~ dnorm(0, sigma_f),
    b_season[v_idx] ~ dnorm(0, 0.3),
    sigma_f ~ dexp(1),
    sigma ~ dexp(1)
  ),
  data = d_list_quant_clean, chains = 4, cores = 4, iter = 2000, log_lik = TRUE
)
check_convergence(m_quant_clean, "m_quant_clean")

df_comparison <- bind_rows(
  as.data.frame(precis(m_quant, depth = 2)) %>% rownames_to_column("Parameter") %>%
    as_tibble() %>% mutate(Model = "1. Original"),
  as.data.frame(precis(m_quant_clean, depth = 2)) %>% rownames_to_column("Parameter") %>%
    as_tibble() %>% mutate(Model = "2. Outliers removed")
)

plot_outlier_comparison <- ggplot(df_comparison,
                                  aes(mean, fct_rev(Parameter), color = Model)) +
  geom_pointrange(aes(xmin = `5.5%`, xmax = `94.5%`),
                  position = position_dodge(width = 0.5), size = 0.8, linewidth = 1) +
  scale_color_manual(values = c("1. Original" = "black",
                                "2. Outliers removed" = "#e76f51")) +
  theme_bw() + theme(legend.position = "top") +
  labs(x = "Estimate (mean, 89% interval)", y = "Parameter", color = NULL)

ggsave("plots/13_outlier_comparison.jpg", plot_outlier_comparison,
       width = 8, height = 6, dpi = 320)


# 8. PRIOR SENSITIVITY =========================================================
m_quant_flat <- ulam(alist(logS ~ dnorm(mu, sigma), mu <- logE + log_rho,
  log_rho <- a_bar + a_compound[f_idx] + b_season[v_idx], a_bar ~ dnorm(0, 5),
  a_compound[f_idx] ~ dnorm(0, sigma_f), b_season[v_idx] ~ dnorm(0, 1),
  sigma_f ~ dexp(0.1), sigma ~ dexp(0.1)),
  data = d_list_quant, chains = 4, cores = 4, iter = 2000)

m_quant_strict <- ulam(alist(logS ~ dnorm(mu, sigma), mu <- logE + log_rho,
  log_rho <- a_bar + a_compound[f_idx] + b_season[v_idx], a_bar ~ dnorm(-1, 0.2),
  a_compound[f_idx] ~ dnorm(0, sigma_f), b_season[v_idx] ~ dnorm(0, 0.1),
  sigma_f ~ dexp(5), sigma ~ dexp(5)),
  data = d_list_quant, chains = 4, cores = 4, iter = 2000)

m_ord_flat <- ulam(alist(S ~ dordlogit(phi, cutpoints), phi <- rho * (Ent - 1),
  logit(rho) <- a_bar + b_season[id_season], a_bar ~ dnorm(0, 5),
  b_season[id_season] ~ dnorm(0, 2), cutpoints ~ dnorm(0, 5)),
  data = d_clean, chains = 4, cores = 4, iter = 4000)

m_ord_strict <- ulam(alist(S ~ dordlogit(phi, cutpoints), phi <- rho * (Ent - 1),
  logit(rho) <- a_bar + b_season[id_season], a_bar ~ dnorm(0, 0.5),
  b_season[id_season] ~ dnorm(0, 0.1), cutpoints ~ dnorm(0, 0.5)),
  data = d_clean, chains = 4, cores = 4, iter = 4000)

grab_param <- function(m, nombre, param = "a_bar") {
  as.data.frame(precis(m, depth = 2)) %>% rownames_to_column("Parametro") %>%
    as_tibble() %>% filter(Parametro == param) %>% mutate(Prior = nombre)
}

sens_plot <- function(df) {
  ggplot(df, aes(mean, fct_rev(Prior), color = Prior)) +
    geom_pointrange(aes(xmin = `5.5%`, xmax = `94.5%`), size = 1, linewidth = 1.2) +
    scale_color_manual(values = c("1. Flat" = "#2a9d8f", "2. Baseline" = "black",
                                  "3. Strict" = "#e76f51")) +
    theme_bw() + labs(x = "Estimate for a_bar (89% interval)", y = NULL) +
    theme(legend.position = "none")
}

ggsave("plots/11_prior_sensitivity.jpg",
       sens_plot(bind_rows(grab_param(m_quant_flat,   "1. Flat"),
                           grab_param(m_quant,        "2. Baseline"),
                           grab_param(m_quant_strict, "3. Strict"))) /
       sens_plot(bind_rows(grab_param(m_ord_flat,        "1. Flat"),
                           grab_param(m_ordinal_pulled,  "2. Baseline"),
                           grab_param(m_ord_strict,      "3. Strict"))),
       width = 10, height = 8, dpi = 320)


# ==============================================================================
# 9. FINAL FIGURE
# ==============================================================================
# The ordinal panel reports rho on its own (logit) scale plus posterior
# transition probabilities, not "apparent removal (%)": rho is a coefficient
# on the latent logit scale of a cumulative-link model, not a mass ratio, so
# (1 - rho) * 100 has no concentration interpretation.

post_ord <- extract.samples(m_ordinal_pulled)

df_rho_ord <- bind_rows(lapply(seq_along(season_levels), function(s) {
  tibble(rho = inv_logit(post_ord$a_bar + post_ord$b_season[, s]),
         Season = season_levels[s])
}))

plot_rho_systemic <- ggplot(df_rho_ord, aes(rho, fill = Season)) +
  geom_density(alpha = 0.6, color = "white") +
  scale_fill_manual(values = pal_campaign) +
  theme_minimal(base_size = 14) + coord_cartesian(xlim = c(0, 1)) +
  labs(x = expression("Latent persistence coefficient  " * rho),
       y = "Posterior density",
       caption = "Logit-scale coefficient, not a mass-balance removal fraction") +
  theme(legend.position = "top", legend.title = element_blank())

# Transition probabilities given a quantified influent (Ent = 3, so phi = 2*rho)
df_trans <- bind_rows(lapply(seq_along(season_levels), function(s) {
  phi <- 2 * inv_logit(post_ord$a_bar + post_ord$b_season[, s])
  c1  <- inv_logit(post_ord$cutpoints[, 1] - phi)
  c2  <- inv_logit(post_ord$cutpoints[, 2] - phi)
  tibble(Season = season_levels[s],
         `<LOD` = c1, `<LOQ` = c2 - c1, `Quantified` = 1 - c2)
})) %>% pivot_longer(-Season, names_to = "Effluent", values_to = "p") %>%
  mutate(Effluent = factor(Effluent, levels = lab3))

plot_trans <- ggplot(df_trans, aes(p, Effluent, fill = Season)) +
  stat_halfeye(.width = c(0.66, 0.95), alpha = 0.7, position = "dodge") +
  scale_fill_manual(values = pal_campaign) +
  theme_minimal(base_size = 14) +
  labs(x = "P(effluent category | influent quantified)", y = NULL) +
  theme(legend.position = "top", legend.title = element_blank())

# Compound-specific removal from the quantitative model (a genuine percentage)
post_cuant    <- extract.samples(m_quant)
tracer_levels <- levels(as.factor(d_pair_quant$Compound))

df_rem_quant <- bind_rows(lapply(seq_along(tracer_levels), function(i) {
  tibble(Compound = tracer_levels[i],
         Removal  = (1 - exp(post_cuant$a_bar + post_cuant$a_compound[, i])) * 100)
}))

plot_rem_compound <- ggplot(df_rem_quant, aes(Removal, Compound, fill = Compound)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red", alpha = 0.8) +
  stat_halfeye(.width = c(0.66, 0.95), alpha = 0.8) +
  scale_fill_viridis_d(option = "plasma", end = 0.8) +
  theme_minimal(base_size = 14) + coord_cartesian(xlim = c(-10, 100)) +
  labs(x = "Apparent removal (%)", y = NULL,
       caption = "Season-averaged; estimates are partially pooled (N = 4 per compound)") +
  theme(legend.position = "none")

ggsave("plots/12_unified_apparent_removal.jpg",
       (plot_rho_systemic | plot_trans) / plot_rem_compound,
       width = 13, height = 10, dpi = 320)

print(df_rem_quant %>%
        summarise(mean = mean(Removal),
                  lo = quantile(Removal, 0.025),
                  hi = quantile(Removal, 0.975), .by = Compound))


# ==============================================================================
# 10. CENSORED LOG-NORMAL MODEL (recommended primary analysis)
# ==============================================================================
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
# comparability problem of §1b: each observation carries its own
# campaign-specific censoring bound, so no harmonisation or ordinal scale is
# needed, and season is no longer confounded with analytical sensitivity.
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
# 10b. DIAGNOSTICS FOR THE CENSORED MODEL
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
# stat_halfeye(). Orientation mirrors plot_trans: continuous x, discrete y.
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
  select(Compound, Campaign, median, q5, q95)   # median, not mean — see §10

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


# CROSS-CHECK against §6: acetaminophen, caffeine, sulfamethoxazole and
# atenolol are estimated by both models. If the censored estimates land near
# 95/95/63/55, the two approaches agree wherever both apply, which supports
# trusting the censored estimates on the remaining fifteen compounds.
print(rem_summary %>% filter(Compound %in% tracers))


# ==============================================================================
# SESSION INFO
# ==============================================================================
writeLines(capture.output(sessionInfo()), "tables/sessionInfo.txt")
