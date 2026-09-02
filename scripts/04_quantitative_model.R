# ==============================================================================
# 04. BAYESIAN MODEL: QUANTITATIVE APPARENT REMOVAL
# ==============================================================================
source("scripts/00_setup.R")
list2env(readRDS("cache/01_data_prep.rds"), envir = environment())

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


# Handoff to downstream scripts ------------------------------------------------
saveRDS(
  list(m_quant = m_quant, d_list_quant = d_list_quant, d_pair_quant = d_pair_quant),
  "cache/04_quantitative_model.rds"
)
