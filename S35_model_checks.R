#### S35: model checks and comparison

# Input files
# 01_main_2214.rds
# 02_sampling_only_2214.rds
# 03_additive_2214.rds
# site_model_sampling_2214.rds

# Output files
# model diagnostic summaries
# posterior predictive checks
# bayesian R2
# LOO model comparison and Pareto k diagnostics
# main model residual diagnostic plots

# packages 
library(brms)
library(dplyr)
library(ggplot2)
library(posterior)
library(loo)
# output directory 
# directories
root_dir <- getwd()

out_dir <- file.path(root_dir, "Outputs", "S35_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# load models and data

model_dir <- file.path(root_dir, "Outputs", "S34_outputs", "models")

s33_tables <- file.path(root_dir, "Outputs", "S33_outputs", "tables")

b_main <- readRDS(file.path(model_dir, "01_main_2214.rds"))
b_sampling <- readRDS(file.path(model_dir, "02_sampling_only_2214.rds"))
b_additive <- readRDS(file.path(model_dir, "03_additive_2214.rds"))

site_model_sampling <- readRDS(file.path(s33_tables, "site_model_sampling_2214.rds"))

# convergence diagnostics
# rhat and ESS

# main model
diagnostics_main <- posterior::summarise_draws(
  posterior::as_draws_df(b_main))
print(diagnostics_main)

# save
write.csv(diagnostics_main, file.path(out_tables, "main_mcmc.csv"),row.names = FALSE)

max(diagnostics_main$rhat)

sum(diagnostics_main$rhat > 1.01)

min(diagnostics_main$ess_bulk)

min(diagnostics_main$ess_tail)

# divergent transitions
nuts_main <- brms::nuts_params(b_main)

n_divergent_main <- sum(nuts_main$Value[nuts_main$Parameter == "divergent__"] == 1,na.rm = TRUE)
n_divergent_main

# Maximum tree depth reached
n_treedepth_main <- sum(nuts_main$Value[nuts_main$Parameter == "treedepth__"] >= 15,na.rm = TRUE)
n_treedepth_main

# sampling only model
diagnostics_sampling <- posterior::summarise_draws(posterior::as_draws_df(b_sampling))
print(diagnostics_sampling)

write.csv(diagnostics_sampling,file.path(out_tables, "sampling_mcmc.csv"),row.names = FALSE)

max(diagnostics_sampling$rhat, na.rm = TRUE)

sum(diagnostics_sampling$rhat > 1.01, na.rm = TRUE)

min(diagnostics_sampling$ess_bulk, na.rm = TRUE)

min(diagnostics_sampling$ess_tail, na.rm = TRUE)

nuts_sampling <- brms::nuts_params(b_sampling)
n_divergent_sampling <- sum(nuts_sampling$Value[nuts_sampling$Parameter == "divergent__"] == 1,na.rm = TRUE)
n_divergent_sampling

n_treedepth_sampling <- sum(nuts_sampling$Value[nuts_sampling$Parameter == "treedepth__"] >= 15,na.rm = TRUE)
n_treedepth_sampling

# additive model
diagnostics_additive <- posterior::summarise_draws(posterior::as_draws_df(b_additive))
print(diagnostics_additive)

write.csv(diagnostics_additive,file.path(out_tables, "additive_mcmc.csv"),row.names = FALSE)

max(diagnostics_additive$rhat, na.rm = TRUE)

sum(diagnostics_additive$rhat > 1.01, na.rm = TRUE)

min(diagnostics_additive$ess_bulk, na.rm = TRUE)

min(diagnostics_additive$ess_tail, na.rm = TRUE)

nuts_additive <- brms::nuts_params(b_additive)
n_divergent_additive <- sum(nuts_additive$Value[nuts_additive$Parameter == "divergent__"] == 1,na.rm = TRUE)
n_divergent_additive

n_treedepth_additive <- sum(nuts_additive$Value[nuts_additive$Parameter == "treedepth__"] >= 15,na.rm = TRUE)
n_treedepth_additive


# posterior predictive checks
# main model
p_main <- pp_check(b_main, ndraws = 100)
print(p_main)

ggsave(file.path(out_plots, "main_pp_check.png"),
  plot = p_main,
  width = 8,
  height = 5,
  dpi = 300)

# sampling only model
p_sampling <- pp_check(b_sampling, ndraws = 100)
print(p_sampling)

ggsave(file.path(out_plots, "sampling_pp_check.png"),
  plot = p_sampling,
  width = 8,
  height = 5,
  dpi = 300)

# additive model
p_additive <- pp_check(b_additive, ndraws = 100)
print(p_additive)

ggsave(file.path(out_plots, "additive_pp_check.png"),
  plot = p_additive,
  width = 8,
  height = 5,
  dpi = 300)

# bayesian r-squared 
# population level estimates excluding biome random effects

# main model
r2_main <- bayes_R2(b_main,re_formula = NA)
print(r2_main)

# sampling onl model
r2_sampling <- bayes_R2(b_sampling,re_formula = NA)
print(r2_sampling)

# additive model
r2_additive <- bayes_R2(b_additive,re_formula = NA)
print(r2_additive)

# LOO

# main model
loo_main <- loo(b_main)
print(loo_main)
saveRDS(loo_main,file.path(out_tables, "loo_main.rds"))

# sampling only model
loo_sampling <- loo(b_sampling)
print(loo_sampling)
saveRDS(loo_sampling,file.path(out_tables, "loo_sampling.rds"))

# additive model
loo_additive <- loo(b_additive)
print(loo_additive)
saveRDS(loo_additive,file.path(out_tables, "loo_additive.rds"))

# compare models using LOO
# does including the STA x SPA interaction improve predictions?

loo_interaction <- loo_compare(loo_main,loo_additive)
print(loo_interaction)

# compare all three models
loo_all <- loo_compare(loo_main, loo_additive,loo_sampling)
print(loo_all)

# Pareto k diagnostics

# main model
k_main <- loo::pareto_k_values(loo_main)
n_k_main_07 <- sum(k_main > 0.7, na.rm = TRUE) # check above 0.7
n_k_main_1 <- sum(k_main >= 1, na.rm = TRUE) # check at last 1
max_k_main <- max(k_main, na.rm = TRUE)

n_k_main_07
n_k_main_1
max_k_main

# sampling only model
k_sampling <- loo::pareto_k_values(loo_sampling)
n_k_sampling_07 <- sum(k_sampling > 0.7, na.rm = TRUE)
n_k_sampling_1 <- sum(k_sampling >= 1, na.rm = TRUE)
max_k_sampling <- max(k_sampling, na.rm = TRUE)

n_k_sampling_07
n_k_sampling_1
max_k_sampling

# additive model
k_additive <- loo::pareto_k_values(loo_additive)
n_k_additive_07 <- sum(k_additive > 0.7, na.rm = TRUE)
n_k_additive_1 <- sum(k_additive >= 1, na.rm = TRUE)
max_k_additive <- max(k_additive, na.rm = TRUE)

n_k_additive_07
n_k_additive_1
max_k_additive

# main-model residual checks

# extract population level fitted values + residuals
resid_main <- site_model_sampling %>%
  mutate(fitted_value = fitted(b_main,re_formula = NA)[, "Estimate"],residual = residuals(b_main, re_formula = NA)[, "Estimate"], abs_residual = abs(residual))

# plot residuals against fitted values
p_resid_fitted <- ggplot(resid_main,
  aes(x = fitted_value, y = residual)) +
  geom_point(alpha = 0.35, size = 1) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_smooth(method = "loess", se = TRUE) +
  theme_classic() +
  labs(x = "Fitted occupancy change", y = "Residual")
print(p_resid_fitted)
# save
ggsave(file.path(out_plots, "residuals_vs_fitted.png"),
  plot = p_resid_fitted,
  width = 7,
  height = 5,
  dpi = 300)

# residuals against recording effort
p_resid_sampling <- ggplot(resid_main,
  aes(x = log_record_ratio, y = residual)) +
  geom_point(alpha = 0.35, size = 1) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_smooth(method = "loess", se = TRUE) +
  theme_classic() +
  labs(x = "Log raw record ratio (T3/T1)", y = "Residual")
print(p_resid_sampling)
# save
ggsave(file.path(out_plots, "residuals_vs_sampling.png"),
  plot = p_resid_sampling,
  width = 7,
  height = 5,
  dpi = 300)

# absolute residuals against recording effort
p_abs_resid_sampling <- ggplot(resid_main,
  aes(x = log_record_ratio, y = abs_residual)) +
  geom_point(alpha = 0.35, size = 1) +
  geom_smooth(method = "loess", se = TRUE) +
  theme_classic() +
  labs(x = "Log raw record ratio (T3/T1)", y = "Absolute residual")

print(p_abs_resid_sampling)
# save
ggsave(
  file.path(out_plots, "absolute_residuals_vs_sampling.png"),
  plot = p_abs_resid_sampling,
  width = 7,
  height = 5,
  dpi = 300)

# residuals against dry month anomaly
p_resid_drought <- ggplot(
  resid_main,
  aes(x = z_drought, y = residual)) +
  geom_point(alpha = 0.35, size = 1) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_smooth(method = "loess", se = TRUE) +
  theme_classic() +
  labs(x = "Standardised dry-month anomaly change", y = "Residual")

print(p_resid_drought)
# save
ggsave(file.path(out_plots, "residuals_vs_drymonth.png"),
  plot = p_resid_drought,
  width = 7,
  height = 5,
  dpi = 300)

