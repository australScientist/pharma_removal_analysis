# ==============================================================================
# 08. HARMONISATION OF THE ADDITIONAL DATA BLOCKS
#     (physico-chemistry + metals, microplastics) AGAINST THE PHARMA BLOCK
# ==============================================================================
# Puts Datos/Metales_y_otros.tsv, Datos/mp_summary.tsv and Datos/mp.csv on the
# same identifiers used for "Datos/Fármacos CENPAT- Paper 1.xlsx" in
# 01_data_prep.R, so every block can be joined and compared:
#
#   Season      : "Winter" (2023) | "Summer" (2024)
#   Site        : "RWI" influent | "RWE" effluent | "RU" river upstream |
#                 "RD" river downstream
#   Rep         : "A" | "B" (NA for blocks without field replicates)
#   site_season : "<Site>-<Season>", e.g. "RWI-Winter"   -> joins ALL blocks
#   sample_id   : "<Site><Rep>-<Season>", e.g. "RWIA-Winter" -> joins blocks
#                 that have replicates (pharma, microplastics)
#
# Standalone: needs only tidyverse + readxl. Run from the project root (same
# working directory as the rest of the pipeline).
#
# Outputs (Datos/harmonised/):
#   sample_key.csv                 one row per Site x Season x Rep, with the
#                                  original code of each block
#   physchem_metals_long.csv       one row per site_season x variable
#   physchem_metals_wide.csv       one row per site_season
#   mp_samples.csv                 one row per sample_id (concentration +
#                                  composition recomputed from particles)
#   mp_particles.csv               one row per particle
#   qc_mp_summary_vs_particles.csv check of mp_summary.tsv against mp.csv
# and cache/08_harmonised_blocks.rds with all of the above as a list.
# ==============================================================================

library(tidyverse)
library(readxl)

dir_in  <- "Datos"
dir_out <- file.path(dir_in, "harmonised")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
dir.create("cache", showWarnings = FALSE)

path_pharma <- file.path(dir_in, "Fármacos CENPAT- Paper 1.xlsx")
path_phys   <- file.path(dir_in, "Metales_y_otros.tsv")
path_mp_sum <- file.path(dir_in, "mp_summary.tsv")
path_mp_prt <- file.path(dir_in, "mp.csv")
stopifnot(file.exists(c(path_pharma, path_phys, path_mp_sum, path_mp_prt)))

site_levels   <- c("RWI", "RWE", "RU", "RD")
season_levels <- c("Winter", "Summer")

site_labels <- c(RWI = "WWTP influent",  RWE = "WWTP effluent",
                 RU  = "River upstream", RD  = "River downstream")

add_keys <- function(df) {
  df %>%
    mutate(
      Season      = factor(Season, levels = season_levels),
      Site        = factor(Site,   levels = site_levels),
      Compartment = if_else(Site %in% c("RWI", "RWE"), "WWTP", "River"),
      site_season = paste(Site, Season, sep = "-"),
      sample_id   = if_else(is.na(Rep), NA_character_,
                            paste0(Site, Rep, "-", Season))
    ) %>%
    relocate(sample_id, site_season, Season, Site, Rep, Compartment)
}

# Season from any of the spellings used across files ("WINTER 2023",
# "Invierno 2023", "invierno 23", "-I-", ...).
parse_season <- function(x) {
  x <- str_to_lower(x)
  case_when(
    str_detect(x, "winter|invierno") ~ "Winter",
    str_detect(x, "summer|verano")   ~ "Summer",
    TRUE                             ~ NA_character_
  )
}

# Site from any of the spellings used across files. Matching on the role
# (IN/EF/UP/DW, Influent/Effluent/Upstream/Downstream) rather than on the full
# string sidesteps the RW- vs RAW- prefix and the accent in "Río".
parse_site <- function(x) {
  x <- str_to_lower(x)
  case_when(
    str_detect(x, "influent|-in\\b|-in-")   ~ "RWI",
    str_detect(x, "effluent|-ef\\b|-ef-")   ~ "RWE",
    str_detect(x, "upstream|-up\\b|-up-")   ~ "RU",
    str_detect(x, "downstream|-dw\\b|-dw-") ~ "RD",
    TRUE                                    ~ NA_character_
  )
}


# 1. PHARMA BLOCK: reference identifiers =======================================
# Same ranges and code parsing as 01_data_prep.R, identifier columns only.
read_pharma_ids <- function(rng, season) {
  read_xlsx(path_pharma, sheet = 1, range = rng, col_types = "text") %>%
    rename_with(str_trim) %>%
    transmute(code_pharma = str_trim(`CÓDIGO MUESTRA`),
              Site        = str_trim(`Nombre del Sitio`),
              Season      = season)
}

pharma_ids <- bind_rows(
  read_pharma_ids("B5:J13",  "Winter"),
  read_pharma_ids("B19:J27", "Summer")
) %>%
  mutate(Rep = str_match(code_pharma, "^(RWI|RWE|RU|RD)([AB])")[, 3])

stopifnot(nrow(pharma_ids) == 16, !anyNA(pharma_ids$Rep),
          all(pharma_ids$Site %in% site_levels))


# 2. PHYSICO-CHEMISTRY + METALS (Metales_y_otros.tsv) ==========================
# One value per Site x Season (no field replicates): Rep = NA.

phys_raw <- read_tsv(path_phys, col_types = cols(.default = col_character()),
                     na = "") %>%
  rename_with(str_trim) %>%
  mutate(across(everything(), str_trim))

# Variable dictionary: harmonised name, unit and analysis group. Edit here,
# not downstream. Groups follow the planned per-block removal models.
var_dict <- tribble(
  ~source,             ~variable,         ~unit,         ~group,
  "Temp",              "temperature",     "°C",          "field",
  "pH",                "pH",              "",            "field",
  "Conductivity",      "conductivity",    "µS/cm",       "field",
  "Dissolved oxygen",  "DO",              "mg/L",        "field",
  "Redox potential",   "ORP",             "mV",          "field",
  "TDS",               "TDS",             "g/L",         "field",
  "TSS",               "TSS",             "mg/L",        "solids_organic",
  "VSS",               "VSS",             "mg/L",        "solids_organic",
  "FSS",               "FSS",             "mg/L",        "solids_organic",
  "%VSS",              "VSS_pct",         "%",           "solids_organic",
  "COD",               "COD",             "mg/L",        "solids_organic",
  "BOD5 Total",        "BOD5",            "mg/L",        "solids_organic",
  "Total coliforms",   "total_coliforms", "MPN/100 mL",  "microbiology",
  "Escherichia coli",  "E_coli",          "MPN/100 mL",  "microbiology",
  "Amonio",            "NH4",             "mg/L",        "nutrients",
  "Nitrito+Nitrato",   "NO2_NO3",         "mg/L",        "nutrients",
  "Fosfato",           "PO4",             "mg/L",        "nutrients",
  "As",                "As",              "mg/L",        "metals",
  "Cd",                "Cd",              "mg/L",        "metals",
  "Cr",                "Cr",              "mg/L",        "metals",
  "Cu",                "Cu",              "mg/L",        "metals",
  "Fe",                "Fe",              "mg/L",        "metals",
  "Ni",                "Ni",              "mg/L",        "metals",
  "Pb",                "Pb",              "mg/L",        "metals",
  "Zn",                "Zn",              "mg/L",        "metals"
)

unmapped <- setdiff(names(phys_raw), c("campaign", "Location", "Parameter",
                                       var_dict$source))
if (length(unmapped) > 0)
  stop("Columns without an entry in var_dict: ", paste(unmapped, collapse = ", "))

phys_long <- phys_raw %>%
  mutate(Season = parse_season(campaign),
         Site   = parse_site(Parameter),
         Rep    = NA_character_) %>%
  select(-campaign, -Location, -Parameter) %>%
  pivot_longer(-c(Season, Site, Rep), names_to = "source", values_to = "raw") %>%
  left_join(var_dict, by = "source") %>%
  mutate(
    # Censoring: "<x" = below detection limit x; "nd" = not determined.
    censored = case_when(
      str_detect(raw, "^<")         ~ "<DL",
      str_to_lower(raw) == "nd"     ~ "nd",
      is.na(raw) | raw == ""        ~ "missing",
      TRUE                          ~ "quantified"
    ),
    DL    = if_else(censored == "<DL",
                    suppressWarnings(parse_number(str_remove(raw, "^<"))),
                    NA_real_),
    value = if_else(censored == "quantified",
                    suppressWarnings(as.numeric(raw)), NA_real_)
  ) %>%
  select(-source)

stopifnot(nrow(phys_long) == 8 * nrow(var_dict),
          !anyNA(phys_long$Season), !anyNA(phys_long$Site),
          !any(phys_long$censored == "quantified" & is.na(phys_long$value)))

# Known transcription error: in Summer 2024 the influent/effluent conductivity
# values are swapped in the summary table. The field readings (Resumen Datos
# RAWSON y Rio Chubut, sheet Rw) give influent ("Crudo") mean 1644.2 and
# effluent ("Tratado") 1766 µS/cm, and the TDS of the same table (influent
# 1.07, effluent 1.15 g/L; TDS ~ 0.65 x conductivity) agrees with the field
# readings. Set to FALSE to keep the table as delivered.
fix_summer_conductivity <- TRUE

if (fix_summer_conductivity) {
  i_in <- which(with(phys_long, Season == "Summer" & Site == "RWI" & variable == "conductivity"))
  i_ef <- which(with(phys_long, Season == "Summer" & Site == "RWE" & variable == "conductivity"))
  stopifnot(length(i_in) == 1, length(i_ef) == 1)
  if (phys_long$value[i_in] == 1766 && phys_long$value[i_ef] == 1644) {
    phys_long$value[c(i_in, i_ef)] <- c(1644.2, 1766)
    phys_long$raw[c(i_in, i_ef)]   <- c("1644.2", "1766")
    message("Summer conductivity: influent/effluent swap corrected (1644.2 / 1766 µS/cm).")
  } else {
    message("Summer conductivity: values differ from the known swap; left unchanged.")
  }
}

phys_long <- phys_long %>% add_keys() %>%
  relocate(group, variable, unit, raw, censored, DL, value, .after = Compartment)

# Wide version for quick inspection / ordinations: censored cells stay NA,
# their status is kept in the long table.
phys_wide <- phys_long %>%
  mutate(col = if_else(unit == "", variable, paste0(variable, "_", unit)),
         col = str_replace_all(col, c("µ" = "u", "°" = "", "/" = "_",
                                      "%" = "pct", " " = ""))) %>%
  select(site_season, Season, Site, Compartment, col, value) %>%
  pivot_wider(names_from = col, values_from = value) %>%
  arrange(Season, Site)


# 3. MICROPLASTICS: particle level (mp.csv) ====================================
# Tab-separated, decimal comma.

shape_en  <- c(fibra = "fibre", bibra = "fibre",           # "bibra" = typo
               fragmento = "fragment", pellet = "pellet")
colour_en <- c(negro = "black", azul = "blue", UV = "UV", rojo = "red",
               violeta = "violet", marron = "brown", amarillo = "yellow",
               verde = "green", gris = "grey", transp = "transparent",
               blanco = "white", rosa = "pink")

mp_particles <- read_tsv(path_mp_prt, locale = locale(decimal_mark = ","),
                         col_types = cols(.default = col_character())) %>%
  rename_with(str_trim) %>%
  mutate(across(everything(), str_trim)) %>%
  transmute(
    Season       = parse_season(temporada),
    Site         = parse_site(replica),
    Rep          = str_extract(replica, "[AB]$"),
    replica_mp   = replica,
    shape        = unname(shape_en[forma]),
    colour       = unname(colour_en[color]),
    size_um      = parse_number(talla, locale = locale(decimal_mark = ",")),
    log_src      = parse_number(`log talla`, locale = locale(decimal_mark = ","))
  )

# Cross-check size against the source "log talla" column. A lost decimal
# separator on export turns e.g. 1086,714 um into 1086714 um (RAW-IN-A, winter);
# the log column keeps the right value (3.036). Where the two disagree, the
# size is rebuilt from the log column and the row is reported.
bad_size <- with(mp_particles, !is.na(size_um) & !is.na(log_src) &
                   abs(log10(size_um) - log_src) > 0.01)
if (any(bad_size)) {
  message(sum(bad_size), " particle size(s) inconsistent with 'log talla', ",
          "rebuilt as 10^log: ",
          paste(sprintf("%s %s: %.0f -> %.1f um",
                        mp_particles$Season[bad_size], mp_particles$replica_mp[bad_size],
                        mp_particles$size_um[bad_size], 10^mp_particles$log_src[bad_size]),
                collapse = "; "))
  mp_particles$size_um[bad_size] <- 10^mp_particles$log_src[bad_size]
}
mp_particles <- mp_particles %>%
  mutate(log10_size = log10(size_um)) %>%
  select(-log_src)

stopifnot(!anyNA(mp_particles$Season), !anyNA(mp_particles$Site),
          !anyNA(mp_particles$Rep))
if (anyNA(mp_particles$shape) || anyNA(mp_particles$colour))
  stop("Unmapped shape/colour labels: extend shape_en / colour_en.")
if (any(is.na(mp_particles$size_um)))
  message(sum(is.na(mp_particles$size_um)),
          " particle(s) without size (kept; size_um = NA).")

mp_particles <- mp_particles %>%
  mutate(particle = row_number(), .by = c(Season, Site, Rep)) %>%
  add_keys()

# Composition per sample, recomputed from the particles.
mp_comp <- mp_particles %>%
  summarise(
    n_particles    = n(),
    pct_fibre      = 100 * mean(shape  == "fibre"),
    pct_fragment   = 100 * mean(shape  == "fragment"),
    pct_black      = 100 * mean(colour == "black"),
    pct_blue       = 100 * mean(colour == "blue"),
    pct_UV         = 100 * mean(colour == "UV"),
    median_size_um = median(size_um, na.rm = TRUE),
    .by = c(sample_id, site_season, Season, Site, Rep, Compartment, replica_mp)
  )


# 4. MICROPLASTICS: sample summary (mp_summary.tsv) ============================
# The file has no replicate column. Replicates are assigned by row order
# (first row = A, second = B within Season x Site). The QC below shows that
# colour percentages follow that order in 15 of 16 rows, so the order is
# probably right for the concentrations too, but it cannot be verified from
# these files: confirm with the filtered volume of each replicate.

mp_sum <- read_tsv(path_mp_sum, col_types = cols(.default = col_character())) %>%
  rename_with(str_trim) %>%
  mutate(across(everything(), str_trim)) %>%
  transmute(
    Season        = parse_season(temporada),
    Site          = parse_site(sitio),
    mp_items_L    = as.numeric(`cc (items/L)`),
    sum_pct_black = as.numeric(`%negro`),
    sum_pct_blue  = as.numeric(`%azul`),
    sum_pct_UV    = as.numeric(`%UV`),
    sum_pct_fibre = as.numeric(`%fibras`)
  ) %>%
  mutate(Rep = c("A", "B")[row_number()], .by = c(Season, Site))

stopifnot(nrow(mp_sum) == 16, !anyNA(mp_sum$Season), !anyNA(mp_sum$Site),
          all(count(mp_sum, Season, Site)$n == 2))

mp_sum <- add_keys(mp_sum)

# QC: summary percentages vs. recomputed from particles.
qc_mp <- mp_sum %>%
  select(sample_id, starts_with("sum_pct")) %>%
  left_join(select(mp_comp, sample_id, n_particles, pct_black, pct_blue,
                   pct_UV, pct_fibre), by = "sample_id") %>%
  mutate(
    d_black = round(sum_pct_black - pct_black, 2),
    d_blue  = round(sum_pct_blue  - pct_blue,  2),
    d_UV    = round(sum_pct_UV    - pct_UV,    2),
    d_fibre = round(sum_pct_fibre - pct_fibre, 2),
    consistent = pmax(abs(d_black), abs(d_blue), abs(d_UV), abs(d_fibre)) < 0.5
  )

n_bad <- sum(!qc_mp$consistent)
if (n_bad > 0) {
  message(n_bad, " mp_summary row(s) disagree with the particle data; ",
          "composition is taken from mp.csv. Details: ",
          file.path(dir_out, "qc_mp_summary_vs_particles.csv"))
  print(filter(qc_mp, !consistent) %>% select(sample_id, starts_with("d_")))
}

# Final sample table: concentration from the summary (cannot be recomputed:
# filtered volumes are not in the files), composition from the particles.
# implied_volume_L = n_particles / concentration, as a sanity check.
mp_samples <- mp_sum %>%
  select(sample_id, site_season, Season, Site, Rep, Compartment, mp_items_L) %>%
  left_join(select(mp_comp, sample_id, replica_mp, n_particles, pct_fibre,
                   pct_fragment, pct_black, pct_blue, pct_UV, median_size_um),
            by = "sample_id") %>%
  mutate(implied_volume_L = n_particles / mp_items_L) %>%
  arrange(Season, Site, Rep)

stopifnot(nrow(mp_samples) == 16, !anyNA(mp_samples$n_particles))


# 5. SAMPLE KEY ACROSS BLOCKS ==================================================

sample_key <- expand_grid(Season = season_levels, Site = site_levels,
                          Rep = c("A", "B")) %>%
  add_keys() %>%
  mutate(site_label = site_labels[as.character(Site)]) %>%
  left_join(pharma_ids %>% mutate(sample_id = paste0(Site, Rep, "-", Season)) %>%
              select(sample_id, code_pharma), by = "sample_id") %>%
  left_join(select(mp_samples, sample_id, replica_mp), by = "sample_id") %>%
  mutate(in_physchem = site_season %in% phys_long$site_season) %>%
  arrange(Season, Site, Rep)

stopifnot(!anyNA(sample_key$code_pharma), !anyNA(sample_key$replica_mp),
          all(sample_key$in_physchem))
message("All 16 pharma samples matched in microplastics; ",
        "all 8 Site x Season combinations matched in physico-chemistry/metals.")


# 6. EXPORT ====================================================================

write_csv(sample_key,  file.path(dir_out, "sample_key.csv"),               na = "")
write_csv(phys_long,   file.path(dir_out, "physchem_metals_long.csv"),     na = "")
write_csv(phys_wide,   file.path(dir_out, "physchem_metals_wide.csv"),     na = "")
write_csv(mp_samples,  file.path(dir_out, "mp_samples.csv"),               na = "")
write_csv(mp_particles,file.path(dir_out, "mp_particles.csv"),             na = "")
write_csv(qc_mp,       file.path(dir_out, "qc_mp_summary_vs_particles.csv"), na = "")

saveRDS(list(sample_key = sample_key, phys_long = phys_long,
             phys_wide = phys_wide, mp_samples = mp_samples,
             mp_particles = mp_particles, qc_mp = qc_mp, var_dict = var_dict),
        "cache/08_harmonised_blocks.rds")

# Joining with the pharma block (data_long from 01_data_prep.R):
#   pharma has Site/Season/Rep with identical codes, so
#   left_join(data_long, mp_samples, by = c("Season", "Site", "Rep"))
#   left_join(data_long, phys_wide,  by = c("Season", "Site"))
# (convert data_long$Season/Site to factors with the same levels, or the
#  harmonised ones to character, before joining).
