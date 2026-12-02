# ==============================================================================
# 09. EXPLORATORY MULTIPLE FACTOR ANALYSIS (MFA) ACROSS DATA BLOCKS
# ==============================================================================
# Purpose: a descriptive, integrative view of all blocks (pharmaceuticals,
# microplastics, metals, nutrients, solids/organic matter, microbiology, field
# parameters) on a common set of observations.
#
# Observation unit: Site x Season (n = 8). Pharma and microplastics have two
# field replicates (A/B, pseudo-replicates of one sampling event); they are
# averaged so every block shares the 8 rows of physico-chemistry/metals, which
# has one value per Site x Season.
#
# READ BEFORE INTERPRETING
#   * n = 8 with ~70 variables: this is a map of the main gradients, not a test.
#     No p-values, no inference. Expect Dim 1 = sewage vs river and Dim 2 =
#     season; anything finer is fragile.
#   * Metals (winter values physically implausible, pending lab check) and
#     river microplastics (counts near background, no blanks) carry known data
#     quality issues. Section 6 refits without each of them to show how much
#     the picture depends on them.
#
# Requires: 08_harmonise_blocks.R (run it first; cache/08_harmonised_blocks.rds)
# Packages: tidyverse, readxl, FactoMineR, ggrepel, patchwork
# Outputs : plots/mfa/*.jpg, tables/mfa/*.csv, cache/09_mfa.rds
# ==============================================================================

library(tidyverse)
library(readxl)
library(FactoMineR)
library(ggrepel)
library(patchwork)

set.seed(20240115)

harm_path <- "cache/08_harmonised_blocks.rds"
if (!file.exists(harm_path)) source("scripts/08_harmonise_blocks.R")
harm <- readRDS(harm_path)

dir.create("plots/mfa",  showWarnings = FALSE, recursive = TRUE)
dir.create("tables/mfa", showWarnings = FALSE, recursive = TRUE)

path_pharma   <- "Datos/Fármacos CENPAT- Paper 1.xlsx"
site_levels   <- c("RWI", "RWE", "RU", "RD")
season_levels <- c("Winter", "Summer")
row_levels    <- paste(rep(site_levels, 2), rep(season_levels, each = 4), sep = "-")

# Same palette as the rest of the pipeline (00_setup.R).
pal_campaign <- c(Winter = "#0077b6", Summer = "#e76f51")
shape_site   <- c(RWI = 15, RWE = 17, RU = 16, RD = 18)   # filled, >= 8 px
site_labels  <- c(RWI = "Influent", RWE = "Effluent",
                  RU = "River upstream", RD = "River downstream")

# Censored-value substitution used for every block (exploratory only):
#   < LOD           -> LOD / 2
#   LOD < x < LOQ   -> (LOD + LOQ) / 2
# Concentrations are then log10-transformed and replicates averaged on the log
# scale (geometric mean).


# 1. PHARMACEUTICALS ===========================================================
# Reading and name cleaning mirror 01_data_prep.R.

read_block <- function(rng, season) {
  read_xlsx(path_pharma, sheet = 1, range = rng, col_types = "text") %>%
    rename_with(str_trim) %>%
    mutate(Season = season)
}
ph_raw <- bind_rows(read_block("B5:BN13", "Winter"),
                    read_block("B19:BN27", "Summer")) %>%
  rename(Site = `Nombre del Sitio`, Code = `CÓDIGO MUESTRA`) %>%
  mutate(Rep = str_match(Code, "^(RWI|RWE|RU|RD)([AB])")[, 3]) %>%
  rename_with(~ .x %>% str_extract("(?<=\\[).+(?=\\])") %>%
                str_to_lower() %>% str_trim(),
              .cols = starts_with("["))
chem_cols <- names(ph_raw)[str_detect(names(ph_raw), "^[a-z]") &
                           !names(ph_raw) %in% c("Season", "Site", "Code", "Rep")]
chem_cols <- setdiff(chem_cols, c("Nombre completo muestra", "Matriz",
                                  "Solicitante", "Fracción", "Determinaciones",
                                  "Proyecto", "Fecha Monitoreo"))
stopifnot(nrow(ph_raw) == 16, !anyNA(ph_raw$Rep))

read_limits <- function(rng, season, kind) {
  read_xlsx(path_pharma, sheet = 1, range = rng, col_names = FALSE,
            col_types = "text", .name_repair = "minimal") %>%
    unlist(use.names = FALSE) %>% as.numeric() %>%
    set_names(chem_cols) %>%
    enframe(name = "compound", value = kind) %>%
    mutate(Season = season)
}
ph_limits <- reduce(list(
  bind_rows(read_limits("K15:BN15", "Winter", "LOQ"),
            read_limits("K29:BN29", "Summer", "LOQ")),
  bind_rows(read_limits("K16:BN16", "Winter", "LOD"),
            read_limits("K30:BN30", "Summer", "LOD"))),
  left_join, by = c("compound", "Season")) %>%
  # Non-detects are substituted with the WORSE (higher) LOD of the two
  # campaigns, so a change of analytical sensitivity between campaigns does not
  # masquerade as a seasonal difference.
  mutate(LOD_h = suppressWarnings(max(LOD, na.rm = TRUE)), .by = compound) %>%
  mutate(LOD_h = if_else(is.infinite(LOD_h), NA_real_, LOD_h))

ph_long <- ph_raw %>%
  select(Season, Site, Rep, all_of(chem_cols)) %>%
  pivot_longer(all_of(chem_cols), names_to = "compound", values_to = "raw") %>%
  mutate(raw = str_trim(str_replace(raw, "^˂", "<"))) %>%
  left_join(ph_limits, by = c("compound", "Season")) %>%
  mutate(
    num    = suppressWarnings(as.numeric(raw)),
    status = case_when(!is.na(num) & num > 0          ~ "quantified",
                       raw == "<LOD"                   ~ "<LOD",
                       raw %in% c("<LOQ", "<LLOQ")     ~ "<LOQ",
                       TRUE                            ~ "missing"),
    value  = case_when(status == "quantified" ~ num,
                       status == "<LOD"       ~ LOD_h / 2,
                       status == "<LOQ"       ~ (LOD + LOQ) / 2,
                       TRUE                   ~ NA_real_)
  )

# Keep compounds detected (quantified or <LOQ) in at least 2 of the 16
# samples and with a value for every sample after substitution.
ph_keep <- ph_long %>%
  summarise(n_det = sum(status %in% c("quantified", "<LOQ")),
            complete = !anyNA(value), .by = compound) %>%
  filter(n_det >= 2, complete) %>% pull(compound)

ph_block <- ph_long %>%
  filter(compound %in% ph_keep) %>%
  summarise(value = mean(log10(value)), .by = c(Season, Site, compound)) %>%
  mutate(site_season = paste(Site, Season, sep = "-")) %>%
  select(site_season, compound, value) %>%
  pivot_wider(names_from = compound, values_from = value)

message("Pharma: ", length(chem_cols), " screened, ", length(ph_keep),
        " retained (detected in >= 2 samples, no missing values).")


# 2. MICROPLASTICS =============================================================
# Concentration: geometric mean of replicates. Composition and size: pooled
# over the particles of both replicates (more stable than averaging
# percentages built on 5 to 44 particles).

mp_conc <- harm$mp_samples %>%
  summarise(mp_items_L = mean(log10(mp_items_L)), .by = site_season)

mp_comp <- harm$mp_particles %>%
  summarise(
    mp_pct_fibre      = 100 * mean(shape  == "fibre"),
    mp_pct_black      = 100 * mean(colour == "black"),
    mp_pct_blue       = 100 * mean(colour == "blue"),
    mp_pct_UV         = 100 * mean(colour == "UV"),
    mp_log_median_size = log10(median(size_um, na.rm = TRUE)),
    .by = site_season
  )

mp_block <- left_join(mp_conc, mp_comp, by = "site_season")


# 3. PHYSICO-CHEMISTRY, METALS, NUTRIENTS, MICROBIOLOGY ========================
# One value per Site x Season. "<DL" -> DL / 2. BOD5 is dropped: not determined
# ("nd") at both river sites in summer, and COD covers the same information.
# VSS, FSS, VSS% and Fe are dropped because they are not reported in the
# manuscript (Table 1); every variable in the MFA must be traceable to a
# reported value (co-authors' request, Dec 2026).
# A variable is kept only if quantified in >= 2 of the 8 Site x Season cells.

pc_not_reported <- c("BOD5", "VSS", "FSS", "VSS_pct", "Fe")

log_vars <- c("conductivity", "TDS", "TSS", "VSS", "FSS", "COD",
              "total_coliforms", "E_coli", "NH4", "NO2_NO3", "PO4",
              "As", "Cd", "Cr", "Cu", "Fe", "Ni", "Pb", "Zn")

pc_long <- harm$phys_long %>%
  mutate(across(c(Season, Site), as.character)) %>%
  filter(!variable %in% pc_not_reported) %>%
  mutate(v = case_when(censored == "quantified" ~ value,
                       censored == "<DL"        ~ DL / 2,
                       TRUE                     ~ NA_real_),
         v = if_else(variable %in% log_vars, suppressWarnings(log10(v)), v))

pc_keep <- pc_long %>%
  summarise(n_q = sum(censored == "quantified"), complete = !anyNA(v),
            .by = c(group, variable)) %>%
  filter(n_q >= 2, complete)

dropped <- setdiff(unique(pc_long$variable), pc_keep$variable)
message("Physico-chemistry: dropped ", paste(c(pc_not_reported, dropped), collapse = ", "),
        " (not determined or quantified in < 2 of 8 cells).")

pc_block <- function(g) {
  pc_long %>%
    filter(group == g, variable %in% pc_keep$variable) %>%
    select(site_season, variable, v) %>%
    pivot_wider(names_from = variable, values_from = v)
}


# 4. ASSEMBLE THE MFA TABLE ====================================================

blocks <- list(
  Pharmaceuticals  = ph_block,
  Microplastics    = mp_block,
  Metals           = pc_block("metals"),
  Nutrients        = pc_block("nutrients"),
  `Solids/organic` = pc_block("solids_organic"),
  Microbiology     = pc_block("microbiology"),
  Field            = pc_block("field")
)

# Prefix variable names with the block so names stay unique and traceable.
blocks <- imap(blocks, function(b, nm) {
  b %>% rename_with(~ paste0(nm, "::", .x), -site_season)
})

mfa_df <- reduce(blocks, left_join, by = "site_season") %>%
  mutate(site_season = factor(site_season, levels = row_levels)) %>%
  arrange(site_season) %>%
  column_to_rownames("site_season")

stopifnot(nrow(mfa_df) == 8, !anyNA(mfa_df))

block_sizes <- map_int(blocks, ~ ncol(.x) - 1L)
print(block_sizes)

obs_info <- tibble(site_season = rownames(mfa_df)) %>%
  separate(site_season, c("Site", "Season"), sep = "-", remove = FALSE) %>%
  mutate(Site = factor(Site, levels = site_levels),
         Season = factor(Season, levels = season_levels))

# Standardised variables ("s"); MFA weights each block by 1 / its first
# eigenvalue, so pharma (many variables) does not dominate by sheer size.
run_mfa <- function(df, sizes) {
  MFA(df, group = unname(sizes), type = rep("s", length(sizes)),
      name.group = names(sizes), ncp = 5, graph = FALSE)
}
mfa <- run_mfa(mfa_df, block_sizes)


# 5. TABLES ====================================================================

eig <- as_tibble(mfa$eig, rownames = "dim") %>%
  rename(eigenvalue = 2, pct_var = 3, cum_pct_var = 4)
write_csv(eig, "tables/mfa/mfa_eigenvalues.csv")

ind <- as_tibble(mfa$ind$coord[, 1:3], rownames = "site_season") %>%
  rename_with(~ str_replace(.x, "Dim\\.", "Dim")) %>%
  left_join(obs_info, by = "site_season")
write_csv(ind, "tables/mfa/mfa_individuals.csv")

groups_tab <- tibble(
  block   = names(block_sizes),
  n_vars  = unname(block_sizes),
  Lg_Dim1 = mfa$group$coord[, 1], Lg_Dim2 = mfa$group$coord[, 2],
  contrib_Dim1 = mfa$group$contrib[, 1], contrib_Dim2 = mfa$group$contrib[, 2]
)
write_csv(groups_tab, "tables/mfa/mfa_groups.csv")

# RV coefficients between blocks: 0 = unrelated configurations of the 8
# observations, 1 = identical up to rotation/scale. With n = 8 RV is biased
# upwards; read it relatively.
rv <- mfa$group$RV[names(block_sizes), names(block_sizes)]
write_csv(as_tibble(rv, rownames = "block"), "tables/mfa/mfa_RV.csv")

var_cor <- as_tibble(mfa$quanti.var$cor[, 1:2], rownames = "var") %>%
  rename(r_Dim1 = Dim.1, r_Dim2 = Dim.2) %>%
  separate(var, c("block", "variable"), sep = "::") %>%
  mutate(contrib = rowSums(mfa$quanti.var$contrib[, 1:2]))
write_csv(var_cor, "tables/mfa/mfa_variable_correlations.csv")


# 6. SENSITIVITY: REFIT WITHOUT THE QUESTIONABLE BLOCKS ========================
# RV between the consensus configuration of the full MFA and that of each
# reduced MFA (first 2 dims). Close to 1 = conclusions do not hinge on it.

sens <- map_dfr(c("Metals", "Microplastics"), function(drop) {
  keep <- setdiff(names(block_sizes), drop)
  cols <- unlist(map(keep, ~ grep(paste0("^", .x, "::"), names(mfa_df), value = TRUE)))
  m <- run_mfa(mfa_df[, cols], block_sizes[keep])
  tibble(without = drop,
         RV_vs_full = coeffRV(mfa$ind$coord[, 1:2], m$ind$coord[, 1:2])$rv,
         pct_Dim1 = m$eig[1, 2], pct_Dim2 = m$eig[2, 2])
})
print(sens)
write_csv(sens, "tables/mfa/mfa_sensitivity.csv")


# 7. FIGURES ===================================================================

theme_mfa <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
        legend.position  = "bottom",
        plot.title       = element_text(face = "bold"),
        strip.text       = element_text(face = "bold"))

axis_lab <- function(d) sprintf("Dim %d (%.1f%%)", d, mfa$eig[d, 2])
ref_lines <- list(geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3),
                  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3))

# 7a. Consensus map of the 8 observations.
p_ind <- ggplot(ind, aes(Dim1, Dim2)) +
  ref_lines +
  geom_point(aes(colour = Season, shape = Site), size = 3.5) +
  geom_text_repel(aes(label = site_season), size = 3, colour = "grey25",
                  seed = 1, min.segment.length = 0) +
  scale_colour_manual(values = pal_campaign) +
  scale_shape_manual(values = shape_site, labels = site_labels) +
  labs(x = axis_lab(1), y = axis_lab(2),
       title = "MFA consensus map (Site x Season, n = 8)") +
  guides(shape = guide_legend(nrow = 2), colour = guide_legend(nrow = 2)) +
  coord_equal() + theme_mfa
ggsave("plots/mfa/mfa_01_individuals.jpg", p_ind, width = 7, height = 6.5, dpi = 300)

# 7b. Partial individuals: where each block alone would place each
# observation (segment from the consensus point). Short segments = the block
# agrees with the overall picture. One panel per block.
partial <- map_dfr(names(block_sizes), function(b) {
  as_tibble(mfa$ind$coord.partiel[, 1:2], rownames = "id") %>%
    filter(str_detect(id, paste0("\\.", fixed(b), "$"))) %>%
    transmute(site_season = str_remove(id, paste0("\\.", fixed(b), "$")),
              pDim1 = Dim.1, pDim2 = Dim.2, block = b)
}) %>%
  left_join(ind, by = "site_season") %>%
  mutate(block = factor(block, levels = names(block_sizes)))

p_part <- ggplot(partial) +
  ref_lines +
  geom_segment(aes(Dim1, Dim2, xend = pDim1, yend = pDim2, colour = Season),
               linewidth = 0.5, alpha = 0.7) +
  geom_point(aes(Dim1, Dim2, shape = Site), colour = "grey55", size = 1.8) +
  geom_point(aes(pDim1, pDim2, colour = Season, shape = Site), size = 2.4) +
  facet_wrap(~ block, ncol = 4) +
  scale_colour_manual(values = pal_campaign) +
  scale_shape_manual(values = shape_site, labels = site_labels) +
  labs(x = axis_lab(1), y = axis_lab(2),
       title = "Partial individuals by block",
       subtitle = "Grey: consensus position. Coloured: position according to each block alone.") +
  theme_mfa
ggsave("plots/mfa/mfa_02_partial_individuals.jpg", p_part, width = 11, height = 6.5, dpi = 300)

# 7c. Blocks: groups map (Lg) and RV matrix.
p_grp <- ggplot(groups_tab, aes(Lg_Dim1, Lg_Dim2)) +
  geom_point(size = 3, colour = "#2a78d6") +
  geom_text_repel(aes(label = block), size = 3.2, seed = 1) +
  scale_x_continuous(limits = c(0, 1)) + scale_y_continuous(limits = c(0, 1)) +
  labs(x = axis_lab(1), y = axis_lab(2), title = "Blocks (groups map)") +
  coord_equal() + theme_mfa

rv_long <- as_tibble(rv, rownames = "b1") %>%
  pivot_longer(-b1, names_to = "b2", values_to = "RV") %>%
  mutate(RV = pmin(RV, 1)) %>%                     # diagonal can be 1 + 1e-16
  mutate(across(c(b1, b2), ~ factor(.x, levels = names(block_sizes))))
p_rv <- ggplot(rv_long, aes(b1, b2, fill = RV)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", RV),
                colour = RV > 0.6), size = 3, show.legend = FALSE) +
  scale_fill_gradient(low = "#cde2fb", high = "#184f95", limits = c(0, 1)) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
  labs(x = NULL, y = NULL, title = "RV coefficients between blocks") +
  coord_equal() + theme_mfa +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        panel.grid = element_blank(), legend.position = "right")

ggsave("plots/mfa/mfa_03_blocks.jpg", p_grp + p_rv + plot_layout(widths = c(1, 1.2)),
       width = 12, height = 5.5, dpi = 300)

# 7d. Variables most associated with Dim 1 and Dim 2 (top 30 by contribution),
# one panel per dimension; bars = correlation with the dimension.
top_vars <- var_cor %>% slice_max(contrib, n = 30) %>%
  mutate(label = paste0(variable, "  [", block, "]"),
         label = fct_reorder(label, r_Dim1)) %>%
  pivot_longer(c(r_Dim1, r_Dim2), names_to = "dim", values_to = "r") %>%
  mutate(dim = recode(dim, r_Dim1 = axis_lab(1), r_Dim2 = axis_lab(2)))

p_var <- ggplot(top_vars, aes(r, label)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_col(aes(fill = r > 0), width = 0.65, show.legend = FALSE) +
  scale_fill_manual(values = c(`TRUE` = "#2a78d6", `FALSE` = "#eb6834")) +
  facet_wrap(~ dim) +
  scale_x_continuous(limits = c(-1, 1)) +
  labs(x = "Correlation with dimension", y = NULL,
       title = "Variables driving the first two dimensions (top 30 by contribution)") +
  theme_mfa + theme(panel.grid.major.y = element_blank())
ggsave("plots/mfa/mfa_04_variables.jpg", p_var, width = 10, height = 8, dpi = 300)

# 7e. Biplot (manuscript Fig. 9): observations plus the variables best
# represented on Dims 1-2, chosen WITHIN each block.
#
# Why per block: MFA weights every block by 1 / its first eigenvalue, so a
# block with many variables (pharmaceuticals, 21) spreads its weight thinly and
# none of its variables reaches a global top-15 by contribution, even though
# the block as a whole is one of the main drivers of Dim 1. Selecting a fixed
# number of variables per block by cos2 (quality of representation on the
# Dim 1-2 plane, r1^2 + r2^2, which does not depend on block weights) shows
# every block, and pharmaceuticals with a few more arrows because the text
# discusses them.
#
# Arrows are correlations with the dimensions (= loadings of standardised
# variables), rescaled to the spread of the observations, so only direction
# and relative length are meaningful. Full table of loadings: Table S5.

block_display <- c(
  Pharmaceuticals  = "Pharmaceuticals",
  Microplastics    = "Anthropogenic particles",
  Metals           = "Trace elements",
  Nutrients        = "Nutrients",
  `Solids/organic` = "Solids and organic matter",
  Microbiology     = "Indicator bacteria",
  Field            = "Field parameters"
)
var_display <- c(
  temperature = "Temperature", pH = "pH", conductivity = "EC", DO = "DO",
  ORP = "Eh", TDS = "TDS", TSS = "TSS", COD = "COD",
  total_coliforms = "Total coliforms", E_coli = "E. coli",
  NH4 = "N-NH4", NO2_NO3 = "N-NO3+NO2", PO4 = "P-PO4",
  mp_items_L = "AP concentration", mp_pct_fibre = "AP fibres (%)",
  mp_pct_black = "AP black (%)", mp_pct_blue = "AP blue (%)",
  mp_pct_UV = "AP UV-fluorescent (%)", mp_log_median_size = "AP median size",
  # pharmaceutical column names in the raw lab file that are not in English
  azythromycin = "azithromycin", cafeina = "caffeine",
  carbamazepina = "carbamazepine", oxcarbazepina = "oxcarbazepine"
)
# Categorical slots validated for CVD separation (dataviz reference palette).
pal_block <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600",
                        "#ee7fac", "#008a17", "#6a4ce2"), block_display)

n_per_block <- c(Pharmaceuticals = 4)       # all other blocks: 2
loadings <- var_cor %>%
  mutate(cos2_12 = r_Dim1^2 + r_Dim2^2,
         block_lab = factor(block_display[block], levels = block_display),
         var_lab = coalesce(unname(var_display[variable]), variable))

arrows <- loadings %>%
  group_by(block) %>%
  arrange(desc(cos2_12), .by_group = TRUE) %>%
  filter(row_number() <= coalesce(unname(n_per_block[first(block)]), 2L)) %>%
  ungroup()

k_scale <- 0.95 * max(abs(c(ind$Dim1, ind$Dim2))) /
  max(sqrt(arrows$r_Dim1^2 + arrows$r_Dim2^2))
arrows <- arrows %>% mutate(x = r_Dim1 * k_scale, y = r_Dim2 * k_scale)
write_csv(arrows, "tables/mfa/mfa_biplot_top_variables.csv")

ind_plot <- ind %>%
  mutate(lab = paste0(Site, "-", if_else(Season == "Winter", "W", "S")))

p_biplot <- ggplot() +
  ref_lines +
  geom_segment(data = arrows, aes(x = 0, y = 0, xend = x, yend = y,
                                  colour = block_lab),
               linewidth = 0.6,
               arrow = arrow(length = unit(5, "pt"), type = "closed")) +
  geom_text_repel(data = arrows, aes(x, y, label = var_lab),
                  size = 2.9, colour = "grey20", seed = 3,
                  min.segment.length = 0, segment.colour = "grey70",
                  segment.size = 0.25, max.overlaps = Inf,
                  box.padding = 0.35, point.padding = 0.15) +
  geom_point(data = ind_plot, aes(Dim1, Dim2, shape = Site, fill = Season),
             colour = "grey15", size = 3.6, stroke = 0.7) +
  geom_text_repel(data = ind_plot, aes(Dim1, Dim2, label = lab),
                  size = 3, fontface = "bold", colour = "grey15", seed = 1,
                  box.padding = 0.5, min.segment.length = 0.3) +
  scale_colour_manual(values = pal_block, name = NULL, drop = FALSE) +
  scale_shape_manual(values = c(RWI = 22, RWE = 24, RU = 21, RD = 23),
                     labels = site_labels, name = NULL) +
  scale_fill_manual(values = c(Winter = "grey15", Summer = "white"),
                    labels = c(Winter = "Winter (filled)",
                               Summer = "Summer (open)"), name = NULL) +
  guides(colour = guide_legend(order = 1, ncol = 1,
                               override.aes = list(linewidth = 1.2)),
         shape  = guide_legend(order = 2, ncol = 1,
                               override.aes = list(fill = "grey60")),
         fill   = guide_legend(order = 3, ncol = 1,
                               override.aes = list(shape = 21))) +
  labs(x = axis_lab(1), y = axis_lab(2)) +
  coord_equal() + theme_mfa +
  theme(legend.position = "right", legend.key.height = unit(13, "pt"),
        legend.text = element_text(size = 9))
ggsave("plots/mfa/mfa_05_biplot.jpg", p_biplot, width = 10, height = 7.2, dpi = 300)
ggsave("plots/mfa/mfa_05_biplot.tiff", p_biplot, width = 10, height = 7.2,
       dpi = 600, compression = "lzw")

# Table S5: loadings (correlations with Dims 1-3), contribution to each
# dimension and cos2 on the Dim 1-2 plane, for every variable in the MFA.
tab_S5 <- as_tibble(mfa$quanti.var$cor[, 1:3], rownames = "var") %>%
  left_join(as_tibble(mfa$quanti.var$contrib[, 1:2], rownames = "var"),
            by = "var", suffix = c("_r", "_ctr")) %>%
  separate(var, c("block", "variable"), sep = "::") %>%
  transmute(Block = block_display[block],
            Variable = coalesce(unname(var_display[variable]), variable),
            `Loading Dim 1` = Dim.1_r, `Loading Dim 2` = Dim.2_r,
            `Loading Dim 3` = Dim.3,
            `Contribution Dim 1 (%)` = Dim.1_ctr,
            `Contribution Dim 2 (%)` = Dim.2_ctr,
            `cos2 Dim 1-2` = Dim.1_r^2 + Dim.2_r^2,
            `Shown in Fig. 9` = paste(block, variable) %in%
              paste(arrows$block, arrows$variable)) %>%
  mutate(Block = factor(Block, levels = block_display)) %>%
  arrange(Block, desc(abs(`Loading Dim 1`)))
write_csv(tab_S5, "tables/mfa/TableS5_mfa_loadings.csv")


# Handoff ----------------------------------------------------------------------
saveRDS(list(mfa = mfa, mfa_df = mfa_df, block_sizes = block_sizes,
             obs_info = obs_info, ph_keep = ph_keep, sensitivity = sens),
        "cache/09_mfa.rds")
