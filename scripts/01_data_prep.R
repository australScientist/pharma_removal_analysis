# ==============================================================================
# 01. DATA LOADING, HARMONISATION AND COMPOUND FILTERING
# ==============================================================================
source("scripts/00_setup.R")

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
# and the analytical-shift covariate (03_ordinal_model.R). Excel rows: winter
# LOQ 15, LOD 16; summer LOQ 29, LOD 30.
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
# excluded on purely technical grounds here and reappears in the censored model.

# Optional recovery-based exclusion (lab-reported mean recovery per analyte;
# several are low: erythromycin 25%, penicillin G 24%, propranolol 28%).
# recovery_min <- 40
# compounds_keep <- setdiff(compounds_keep, low_recovery_compounds)

dat <- data_long %>% filter(Compound %in% compounds_keep)


# Handoff to downstream scripts ------------------------------------------------
saveRDS(
  list(data_raw = data_raw, data_long = data_long, dat = dat, limits = limits,
       compounds_keep = compounds_keep, chem_cols = chem_cols,
       reclass_by_cpd = reclass_by_cpd),
  "cache/01_data_prep.rds"
)
