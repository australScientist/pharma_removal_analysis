# ==============================================================================
# 02. MULTIVARIATE ORDINATION (CATPCA) AND THE DIMENSION 2 EVIDENCE TABLE
# ==============================================================================
source("scripts/00_setup.R")
list2env(readRDS("cache/01_data_prep.rds"), envir = environment())

# Hierarchical clustering was evaluated and dropped: under a valid Euclidean
# distance no linkage method supports k = 3, the best-supported partition
# (k = 2) merely isolates two compounds detected almost only in river samples,
# and its average silhouette (0.48) sits in Kaufman & Rousseeuw's weak band.
# The data show a continuous Dimension-2 gradient, not discrete groups, so the
# analysis stops at the biplot and loadings (see below for the supporting table).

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


# EVIDENCE BEHIND THE DIMENSION 2 GRADIENT (Table S8) ==========================
# Per-compound loading, detection frequency by campaign, LOD ratio,
# reclassification count and recovery, so any claim about the gradient can be
# checked directly.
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
