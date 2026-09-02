# ==============================================================================
# 06. FINAL FIGURE — ordinal persistence + quantitative removal, combined
# ==============================================================================
source("scripts/00_setup.R")
list2env(readRDS("cache/03_ordinal_model.rds"),      envir = environment())
list2env(readRDS("cache/04_quantitative_model.rds"), envir = environment())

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
