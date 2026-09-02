# ==============================================================================
# 03. ORDINAL TRANSITION FLOW (SANKEY) AND THE ORDINAL BAYESIAN MODELS
# ==============================================================================
source("scripts/00_setup.R")
list2env(readRDS("cache/01_data_prep.rds"), envir = environment())

# Influent/effluent pairs matched on Season + Rep + Compound so each pairing is
# a genuine paired sample rather than an incidental positional match.

pairs_ord <- inner_join(
  filter(dat, Site == "RWI") %>% select(Season, Rep, Compound, ord, ord_harm),
  filter(dat, Site == "RWE") %>% select(Season, Rep, Compound, ord, ord_harm),
  by = c("Season", "Rep", "Compound"), suffix = c("_RWI", "_RWE")
)
stopifnot(nrow(pairs_ord) == length(compounds_keep) * 2 * 2)
message("Paired influent/effluent observations: ", nrow(pairs_ord))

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
# BAYESIAN MODEL: ORDINAL REGRESSION (SYSTEMIC PERSISTENCE)
# ==============================================================================

# z is the compound's analytical shift: zero in winter, mean-centred within
# summer. b_lod (model D below) tests whether compounds with a larger-than-
# average limit shift show a larger apparent persistence change; a posterior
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

# A. Hierarchical (partial pooling)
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
check_convergence(m_ordinal_pulled, "m_ordinal_pulled")

# B. No pooling (fixed regularising prior)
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

# C. Null (uniform persistence)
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

# D. Analytical-shift model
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


# E. HARMONISED SENSITIVITY MODEL ==============================================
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


# Handoff to downstream scripts ------------------------------------------------
saveRDS(
  list(m_ordinal_pulled = m_ordinal_pulled, d_clean = d_clean,
       model_ord = model_ord, season_levels = season_levels),
  "cache/03_ordinal_model.rds"
)
