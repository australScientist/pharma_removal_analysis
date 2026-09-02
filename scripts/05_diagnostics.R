# ==============================================================================
# 05. JOINT DIAGNOSTICS AND PRIOR SENSITIVITY (ordinal + quantitative models)
# ==============================================================================
source("scripts/00_setup.R")
list2env(readRDS("cache/03_ordinal_model.rds"),      envir = environment())
list2env(readRDS("cache/04_quantitative_model.rds"), envir = environment())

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


# PRIOR SENSITIVITY =============================================================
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
