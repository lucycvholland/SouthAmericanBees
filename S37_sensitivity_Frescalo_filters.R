#### S37: Sensitivity analyses - Frescalo filters

# Test whether the climate-model results are robust to:
# 1. relaxed occupancy threshold (0.0025)
# 2. strict occupancy threshold (0.01)
# 3. exclusion of high frescalo tFactors (top 5%)
# 4. exclusion of high frescalo alpha values (top 1%)
# (main occupancy threshold = T1 > 0.005 OR T3 > 0.005)
# (main model fitted in S34)

# packages 
library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(ggplot2)
library(brms)
library(posterior)
library(tidybayes)

# output folders
# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# outputs
out_dir <- file.path(root_dir, "Outputs", "S37_outputs")
out_models <- file.path(out_dir, "models")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_models, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)


# load final model and data
# load final model and data

model_dir <- file.path(root_dir, "Outputs", "S34_outputs", "models")
s33_dir <- file.path(root_dir, "Outputs", "S33_outputs", "tables")
s25_dir <- file.path(root_dir, "Outputs", "S25_outputs", "tables")
s21_dir <- file.path(root_dir, "Outputs", "S21_outputs", "tables")
s20_dir <- file.path(root_dir, "Outputs", "S20_outputs", "tables")

# S34 main model
b_main <- readRDS(file.path(model_dir, "01_main_2214.rds"))

# S33 final site-level modelling dataset
site_model_sampling <- readRDS(
  file.path(s33_dir, "site_model_sampling_2214.rds")) %>%
  dplyr::mutate(location = as.character(location),
    BIOME_group = factor(BIOME_group))

# S25 occupancy predictions
p_occ <- readr::read_csv(file.path(s25_dir, "p_occ_10km_k200_filtered.csv"),show_col_types = FALSE)

# S21 filtered tFactors
trend_t1 <- readr::read_csv(file.path(s21_dir, "tFactor_T1_filtered.csv"),show_col_types = FALSE)

trend_t3 <- readr::read_csv(file.path(s21_dir, "tFactor_T3_filtered.csv"),show_col_types = FALSE)

# S20 location-level scaling results
scaling_table <- readRDS(file.path(s20_dir, "main_scaling.rds"))

alpha_locs <- readr::read_csv(
  file.path(s20_dir, scaling_table$locs_file),
  show_col_types = FALSE)

# keep the same climate scaling and recording-effort values as the final 2,214-cell main model
site_covars <- site_model_sampling %>%
  select(location,
    z_sta,
    z_spa,
    z_drought,
    log_record_ratio,
    BIOME_group)

# reconstruct species x cell occupancy changes
p_occ_model <- p_occ %>%
  mutate(species = as.character(species),
    location = as.character(location),
    time_bin = case_when(
      as.character(time) %in% c("1979", "T1") ~ "T1",
      as.character(time) %in% c("1995", "T2") ~ "T2",
      as.character(time) %in% c("2010", "T3") ~ "T3",
      TRUE ~ as.character(time)))

dat_delta <- p_occ_model %>%
  filter(time_bin %in% c("T1", "T3")) %>%
  select(species, location, time_bin, p_occ) %>%
  pivot_wider(
    names_from = time_bin,
    values_from = p_occ) %>%
  mutate(delta_p = T3 - T1)

# reproduce the main 0.005 occ threshold (as in S33)
valid_main <- dat_delta %>% filter(T1 > 0.005 | T3 > 0.005)

# recalculate cell means (restricted to final main model cells)
site_main_check <- valid_main %>%
  semi_join(site_covars, by = "location") %>%
  group_by(location) %>%
  summarise(
    reconstructed_mean = mean(delta_p, na.rm = TRUE),
    .groups = "drop") %>%
  right_join(site_model_sampling %>%
      select(location, main_mean = mean_delta_p),
    by = "location") %>%
  mutate(absolute_difference = abs(reconstructed_mean - main_mean))
# check (should be 0)
print(max(site_main_check$absolute_difference, na.rm = TRUE))
# save
write_csv(site_main_check, file.path(out_tables, "Check_main_0005_reconstruction.csv"))

# sensitivity test: relaxed threshold occ 0.0025
# keep species x cell pairs with occupancy > 0.0025 in either T1 or T3
valid_loose <- dat_delta %>% filter(T1 > 0.0025 | T3 > 0.0025)

# recalculate mean occupancy change at each grid cell
site_model_loose <- valid_loose %>%
  group_by(location) %>%
  summarise(mean_delta_p = mean(delta_p, na.rm = TRUE),
    n_modelled_species = n_distinct(species),
    .groups = "drop") %>%
  inner_join(site_covars, by = "location") %>%
  filter(is.finite(mean_delta_p))
saveRDS(site_model_loose,file.path(out_dir, "site_model_loose_00025.rds"))

# Fit full main formula
b_loose <- brm(
  formula = mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_loose,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "01_loose_00025"),
  file_refit = "on_change")

summary(b_loose)
# save
writeLines(capture.output(summary(b_loose)), file.path(out_tables, "01_loose_summary.txt"))

# sensitivity: strict threshold 0.01 
# keep species x cell pairs with occupancy > 0.01 in either T1 or T3.
valid_strict <- dat_delta %>% filter(T1 > 0.01 | T3 > 0.01)

site_model_strict <- valid_strict %>%
  group_by(location) %>%
  summarise(mean_delta_p = mean(delta_p, na.rm = TRUE),
    n_modelled_species = n_distinct(species),
    .groups = "drop") %>%
  inner_join(site_covars, by = "location") %>%
  filter(is.finite(mean_delta_p))

cat("Strict threshold cells:", nrow(site_model_strict), "\n")
# save
saveRDS(site_model_strict, file.path(out_dir, "site_model_strict_001.rds"))

# fit full main formula
b_strict <- brm(
  formula = mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_strict,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "02_strict_001"),
  file_refit = "on_change")
summary(b_strict)
# save
writeLines(capture.output(summary(b_strict)), file.path(out_tables, "02_strict_summary.txt"))

# sensitivity: high Frescalo tFactors
# exclude species with tFactor above the 95th percentile in T1 or T3
# (the cutoffs are calculated separately for the two time periods)

trend_all <- bind_rows(trend_t1, trend_t3) %>%
  mutate(species = as.character(species),
    time_bin = case_when(
      as.character(time) %in% c("1979", "T1") ~ "T1",
      as.character(time) %in% c("2010", "T3") ~ "T3",
      TRUE ~ as.character(time)),
    tFactor = as.numeric(tFactor))

stopifnot(all(c("T1", "T3") %in% trend_all$time_bin))

# 95th percentile cutoff within each time period
tfactor_cutoffs <- trend_all %>%
  group_by(time_bin) %>%
  summarise(tfactor_cutoff = quantile(
      tFactor, 0.95, na.rm = TRUE),
    .groups = "drop")
print(tfactor_cutoffs)

# find highly corrected species x period combinations
high_tfactor <- trend_all %>%
  left_join(tfactor_cutoffs, by = "time_bin") %>%
  filter(tFactor > tfactor_cutoff) %>%
  distinct(species, time_bin, tFactor, tfactor_cutoff)
print(high_tfactor)

# A T3-T1 occupancy change needs both periods so if either period has an unusually high correction,
# exclude that species from this sensitivity analysis
species_high_tfactor <- high_tfactor %>%
  distinct(species)

# apply to the original 0.005 threshold species x cell data
valid_tfactor <- valid_main %>%
  anti_join(species_high_tfactor, by = "species")

# recalculate site level mean occupancy change
site_model_tfactor <- valid_tfactor %>%
  group_by(location) %>%
  summarise(
    mean_delta_p = mean(delta_p, na.rm = TRUE),
    n_modelled_species = n_distinct(species),
    .groups = "drop") %>%
  inner_join(site_covars, by = "location") %>%
  filter(is.finite(mean_delta_p))

cat("tFactor sensitivity cells:", nrow(site_model_tfactor), "\n")
# save
write_csv(tfactor_cutoffs, file.path(out_tables, "tfactor_cutoffs.csv"))
write_csv(high_tfactor, file.path(out_tables, "tfactor_excluded_species_periods.csv"))
saveRDS(site_model_tfactor,file.path(out_dir, "site_model_tfactor_top5.rds"))

# fit full main formula
b_tfactor <- brm(
  formula = mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_tfactor,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "03_tfactor_top5"),
  file_refit = "on_change")
summary(b_tfactor)
# save
writeLines(capture.output(summary(b_tfactor)), file.path(out_tables, "03_tfactor_summary.txt"))

# sensitivity: high frescalo alpha values
# remove cells with alpha above the 99th percentile of the S20 alpha values
alpha_locs <- alpha_locs %>%
  mutate(location = as.character(location), alpha = as.numeric(alpha))

stopifnot(!anyDuplicated(alpha_locs$location), all(is.finite(alpha_locs$alpha)))

alpha_cutoff <- quantile(alpha_locs$alpha, 0.99, na.rm = TRUE)
print(alpha_cutoff)

high_alpha <- alpha_locs %>%
  filter(alpha > alpha_cutoff) %>%
  select(location, alpha)
print(high_alpha)

# exclude the high alpha grid cells
site_model_alpha <- site_model_sampling %>%
  anti_join(high_alpha %>% select(location), by = "location")

cat("Alpha sensitivity cells:",
    nrow(site_model_alpha), "\n")
# save
write_csv(high_alpha, file.path(out_tables, "alpha_excluded_locations.csv"))
saveRDS(site_model_alpha, file.path(out_dir, "site_model_alpha_top1.rds"))

# fit full main formula
b_alpha <- brm(
  formula = mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_alpha,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "04_alpha_top1"),
  file_refit = "on_change")
summary(b_alpha)
# save
writeLines(capture.output(summary(b_alpha)), file.path(out_tables, "04_alpha_summary.txt"))

# model convergence checks
# relaxed threshold
diag_loose <- posterior::summarise_draws(posterior::as_draws_df(b_loose))
nuts_loose <- brms::nuts_params(b_loose)

# strict threshold
diag_strict <- posterior::summarise_draws(posterior::as_draws_df(b_strict))
nuts_strict <- brms::nuts_params(b_strict)

# tFactor
diag_tfactor <- posterior::summarise_draws(posterior::as_draws_df(b_tfactor))
nuts_tfactor <- brms::nuts_params(b_tfactor)

# alpha
diag_alpha <- posterior::summarise_draws(posterior::as_draws_df(b_alpha))
nuts_alpha <- brms::nuts_params(b_alpha)
# summarise
convergence_summary <- tibble(
  model = c("Relaxed","Strict","tFactor","Alpha"),
  max_rhat = c(max(diag_loose$rhat, na.rm = TRUE),
    max(diag_strict$rhat, na.rm = TRUE),
    max(diag_tfactor$rhat, na.rm = TRUE),
    max(diag_alpha$rhat, na.rm = TRUE)),
  n_divergences = c(sum(nuts_loose$Value[nuts_loose$Parameter == "divergent__"] == 1),
    sum(nuts_strict$Value[nuts_strict$Parameter == "divergent__"] == 1),
    sum(nuts_tfactor$Value[nuts_tfactor$Parameter == "divergent__"] == 1),
    sum(nuts_alpha$Value[nuts_alpha$Parameter == "divergent__"] == 1)))
print(convergence_summary)
# save
write_csv(convergence_summary,file.path(out_tables, "S37_convergence_summary.csv"))

# plot the interaction for each sensitivity test 
# all predictions are made using common reference values from the main 2,214-cell dataset so that the sensitivity models are directly comparable

# colours used in S36
precip_cols <- c(
  "High precipitation anomaly" = "#4A148C",
  "Median precipitation anomaly" = "#CC3B73",
  "Low precipitation anomaly" = "#E8B46A")

# predictor values from the main dataset
# full observed range
sta_limits <- range(site_model_sampling$z_sta, na.rm = TRUE)

# full observed range
drought_limits <- range(site_model_sampling$z_drought, na.rm = TRUE)
# ppt levels
z_spa_low <- quantile(site_model_sampling$z_spa,0.10,na.rm = TRUE)

z_spa_median <- quantile(site_model_sampling$z_spa,0.50,na.rm = TRUE)

z_spa_high <- quantile(site_model_sampling$z_spa,0.90,na.rm = TRUE)

z_sta_median <- median(site_model_sampling$z_sta,na.rm = TRUE)

z_drought_median <- median(site_model_sampling$z_drought,na.rm = TRUE)

log_record_ratio_median <- median(site_model_sampling$log_record_ratio,na.rm = TRUE)

biome_reference <- levels(site_model_sampling$BIOME_group)[1]

# temperature x precipitation sensitivity plots
# relaxed occupancy threshold

newdata_loose_interaction <- expand_grid(
  z_sta = seq(sta_limits[1], sta_limits[2], length.out = 200),
  precipitation_context = c(
    "High precipitation anomaly",
    "Median precipitation anomaly",
    "Low precipitation anomaly")) %>%
  mutate(z_spa = case_when(
      precipitation_context == "High precipitation anomaly" ~ as.numeric(z_spa_high),
      precipitation_context == "Median precipitation anomaly" ~ as.numeric(z_spa_median),
      precipitation_context == "Low precipitation anomaly" ~ as.numeric(z_spa_low)),
    z_drought = z_drought_median,
    log_record_ratio = log_record_ratio_median,
    BIOME_group = factor(biome_reference,
      levels = levels(site_model_sampling$BIOME_group)),
    precipitation_context = factor(
      precipitation_context,
      levels = c(
        "High precipitation anomaly",
        "Median precipitation anomaly",
        "Low precipitation anomaly")))

plot_loose_interaction <- newdata_loose_interaction %>%
  add_epred_draws(b_loose,
    re_formula = NA,
    ndraws = 2000) %>%
  mutate(estimate_pp = 100 * .epred) %>%
  group_by(z_sta,precipitation_context) %>%
  median_qi(estimate_pp,
    .width = 0.67) %>%
  ungroup()

p_loose_interaction <- ggplot(
  plot_loose_interaction,
  aes(x = z_sta,
    y = estimate_pp,
    colour = precipitation_context,
    fill = precipitation_context)) +
  geom_ribbon(
    aes(ymin = .lower,
      ymax = .upper),
    alpha = 0.22,
    colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    linewidth = 0.8,
    colour = "grey30") +
  scale_colour_manual(
    values = precip_cols) +
  scale_fill_manual(
    values = precip_cols) +
  geom_rug(data = site_model_sampling,
    aes(x = z_sta),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  coord_cartesian(
    xlim = c(sta_limits[1], sta_limits[2])) +
  theme_classic(
    base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
    y = "Predicted mean occupancy change\n(percentage points)",
    colour = "Precipitation anomaly",
    fill = "Precipitation anomaly") +
  theme(legend.position = "right",
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.6))
print(p_loose_interaction)
# save
ggsave(file.path(out_plots, "01_loose_interaction.png"),
  plot = p_loose_interaction,
  width = 8,
  height = 6,
  dpi = 600,
  bg = "white")

# strict occupancy threshold
newdata_strict_interaction <- expand_grid(
  z_sta = seq(sta_limits[1], sta_limits[2], length.out = 200),
  precipitation_context = c("High precipitation anomaly",
    "Median precipitation anomaly",
    "Low precipitation anomaly")) %>%
  mutate(z_spa = case_when(
      precipitation_context == "High precipitation anomaly" ~ as.numeric(z_spa_high),
      precipitation_context == "Median precipitation anomaly" ~ as.numeric(z_spa_median),
      precipitation_context == "Low precipitation anomaly" ~ as.numeric(z_spa_low)),
    z_drought = z_drought_median,
    log_record_ratio = log_record_ratio_median,
    BIOME_group = factor(
      biome_reference,
      levels = levels(site_model_sampling$BIOME_group)),
    precipitation_context = factor(
      precipitation_context,
      levels = c(
        "High precipitation anomaly",
        "Median precipitation anomaly",
        "Low precipitation anomaly")))

plot_strict_interaction <- newdata_strict_interaction %>%
  add_epred_draws(
    b_strict,
    re_formula = NA,
    ndraws = 2000) %>%
  mutate(estimate_pp = 100 * .epred) %>%
  group_by(
    z_sta,
    precipitation_context) %>%
  median_qi(
    estimate_pp,
    .width = 0.67) %>%
  ungroup()

p_strict_interaction <- ggplot(
  plot_strict_interaction,
  aes(x = z_sta,
    y = estimate_pp,
    colour = precipitation_context,
    fill = precipitation_context)) +
  geom_ribbon(
    aes(ymin = .lower,
      ymax = .upper),
    alpha = 0.22,
    colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    linewidth = 0.8,
    colour = "grey30") +
  scale_colour_manual(
    values = precip_cols) +
  scale_fill_manual(
    values = precip_cols) +
  geom_rug(
    data = site_model_sampling,
    aes(x = z_sta),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  coord_cartesian(
    xlim = c(sta_limits[1], sta_limits[2])) +
  theme_classic(
    base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
    y = "Predicted mean occupancy change\n(percentage points)",
    colour = "Precipitation anomaly",
    fill = "Precipitation anomaly") +
  theme(legend.position = "right",
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.6))
print(p_strict_interaction)
# save
ggsave(
  file.path(out_plots, "02_strict_interaction.png"),
  plot = p_strict_interaction,
  width = 8,
  height = 6,
  dpi = 600,
  bg = "white")

# high tFactor exclusion
newdata_tfactor_interaction <- expand_grid(
  z_sta = seq(sta_limits[1], sta_limits[2], length.out = 200),
  precipitation_context = c(
    "High precipitation anomaly",
    "Median precipitation anomaly",
    "Low precipitation anomaly")) %>%
  mutate(z_spa = case_when(
      precipitation_context == "High precipitation anomaly" ~ as.numeric(z_spa_high),
      precipitation_context == "Median precipitation anomaly" ~ as.numeric(z_spa_median),
      precipitation_context == "Low precipitation anomaly" ~ as.numeric(z_spa_low)),
    z_drought = z_drought_median,
    log_record_ratio = log_record_ratio_median,
    BIOME_group = factor(
      biome_reference,
      levels = levels(site_model_sampling$BIOME_group)),
    precipitation_context = factor(
      precipitation_context,
      levels = c("High precipitation anomaly",
        "Median precipitation anomaly",
        "Low precipitation anomaly")))

plot_tfactor_interaction <- newdata_tfactor_interaction %>%
  add_epred_draws(
    b_tfactor,
    re_formula = NA,
    ndraws = 2000) %>%
  mutate(estimate_pp = 100 * .epred) %>%
  group_by(z_sta,
    precipitation_context) %>%
  median_qi(
    estimate_pp,
    .width = 0.67) %>%
  ungroup()

p_tfactor_interaction <- ggplot(
  plot_tfactor_interaction,
  aes(x = z_sta,
    y = estimate_pp,
    colour = precipitation_context,
    fill = precipitation_context)) +
  geom_ribbon(
    aes(ymin = .lower,
      ymax = .upper),
    alpha = 0.22,
    colour = NA) +
  geom_line(
    linewidth = 1.4) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    linewidth = 0.8,
    colour = "grey30") +
  scale_colour_manual(
    values = precip_cols) +
  scale_fill_manual(
    values = precip_cols) +
  geom_rug(data = site_model_sampling,
    aes(x = z_sta),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  coord_cartesian(
    xlim = c(sta_limits[1], sta_limits[2])) +
  theme_classic(
    base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
    y = "Predicted mean occupancy change\n(percentage points)",
    colour = "Precipitation anomaly",
    fill = "Precipitation anomaly") +
  theme(legend.position = "right",
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.6))
print(p_tfactor_interaction)
# save
ggsave(file.path(out_plots, "03_tfactor_interaction.png"),
  plot = p_tfactor_interaction,
  width = 8,
  height = 6,
  dpi = 600,
  bg = "white")

# high alpha exclusion
newdata_alpha_interaction <- expand_grid(
  z_sta = seq(sta_limits[1], sta_limits[2], length.out = 200),
  precipitation_context = c(
    "High precipitation anomaly",
    "Median precipitation anomaly",
    "Low precipitation anomaly")) %>%
  mutate(z_spa = case_when(
      precipitation_context == "High precipitation anomaly" ~ as.numeric(z_spa_high),
      precipitation_context == "Median precipitation anomaly" ~ as.numeric(z_spa_median),
      precipitation_context == "Low precipitation anomaly" ~ as.numeric(z_spa_low)),
    z_drought = z_drought_median,
    log_record_ratio = log_record_ratio_median,
    BIOME_group = factor(
      biome_reference,
      levels = levels(site_model_sampling$BIOME_group)),
    precipitation_context = factor(
      precipitation_context,
      levels = c(
        "High precipitation anomaly",
        "Median precipitation anomaly",
        "Low precipitation anomaly")))

plot_alpha_interaction <- newdata_alpha_interaction %>%
  add_epred_draws(
    b_alpha,
    re_formula = NA,
    ndraws = 2000) %>%
  mutate(
    estimate_pp = 100 * .epred) %>%
  group_by(
    z_sta,
    precipitation_context) %>%
  median_qi(
    estimate_pp,
    .width = 0.67) %>%
  ungroup()

p_alpha_interaction <- ggplot(
  plot_alpha_interaction,
  aes(x = z_sta,
    y = estimate_pp,
    colour = precipitation_context,
    fill = precipitation_context)) +
  geom_ribbon(
    aes(ymin = .lower,
      ymax = .upper),
    alpha = 0.22,
    colour = NA) +
  geom_line(
    linewidth = 1.4) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    linewidth = 0.8,
    colour = "grey30") +
  scale_colour_manual(
    values = precip_cols) +
  scale_fill_manual(
    values = precip_cols) +
  geom_rug(data = site_model_sampling,
    aes(x = z_sta),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  coord_cartesian(
    xlim = c(sta_limits[1], sta_limits[2])) +
  theme_classic(
    base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
    y = "Predicted mean occupancy change\n(percentage points)",
    colour = "Precipitation anomaly",
    fill = "Precipitation anomaly") +
  theme(legend.position = "right",
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.6))
print(p_alpha_interaction)
# save
ggsave(file.path(out_plots, "04_alpha_interaction.png"),
  plot = p_alpha_interaction,
  width = 8,
  height = 6,
  dpi = 600,
  bg = "white")

# drought sensitivity plots
# relaxed occupancy threshold
newdata_loose_drought <- tibble(
  z_drought = seq(drought_limits[1], drought_limits[2], length.out = 200),
  z_sta = z_sta_median,
  z_spa = z_spa_median,
  log_record_ratio = log_record_ratio_median,
  BIOME_group = factor(
    biome_reference,
    levels = levels(site_model_sampling$BIOME_group)))

plot_loose_drought <- newdata_loose_drought %>%add_epred_draws(b_loose,
    re_formula = NA,
    ndraws = 2000) %>%
  mutate(estimate_pp = 100 * .epred ) %>%
  group_by(z_drought) %>%
  median_qi(estimate_pp,
    .width = 0.67) %>%
  ungroup()

p_loose_drought <- ggplot(
  plot_loose_drought,
  aes(x = z_drought,
    y = estimate_pp)) +
  geom_ribbon(
    aes(ymin = .lower,
      ymax = .upper),
    fill = "#E8B46A",
    alpha = 0.30,
    colour = NA) +
  geom_line(colour = "#E8B46A",
    linewidth = 1.4) +
  geom_hline(yintercept = 0,
    linetype = "dotted",
    linewidth = 0.8,
    colour = "grey30") +
  geom_rug(data = site_model_sampling,
    aes(x = z_drought),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  coord_cartesian(
    xlim = c(drought_limits[1], drought_limits[2])) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
    y = "Predicted mean occupancy change\n(percentage points)") +
  theme(legend.position = "none",
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.6))
print(p_loose_drought)
# save
ggsave(file.path(out_plots, "01_loose_drought.png"),
  plot = p_loose_drought,
  width = 8,
  height = 6,
  dpi = 600,
  bg = "white")

# strict occupancy threshold
newdata_strict_drought <- tibble(
  z_drought = seq(drought_limits[1], drought_limits[2], length.out = 200),
  z_sta = z_sta_median,
  z_spa = z_spa_median,
  log_record_ratio = log_record_ratio_median,
  BIOME_group = factor(biome_reference,
    levels = levels(site_model_sampling$BIOME_group)))

plot_strict_drought <- newdata_strict_drought %>%add_epred_draws(b_strict,
    re_formula = NA,
    ndraws = 2000) %>%
  mutate(estimate_pp = 100 * .epred) %>%
  group_by(z_drought) %>%
  median_qi(estimate_pp,
    .width = 0.67) %>%
  ungroup()

p_strict_drought <- ggplot(plot_strict_drought,
  aes(x = z_drought,
    y = estimate_pp)) + 
  geom_ribbon(aes(ymin = .lower,
      ymax = .upper),
    fill = "#E8B46A",
    alpha = 0.30,
    colour = NA) +
  geom_line(
    colour = "#E8B46A",
    linewidth = 1.4) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    linewidth = 0.8,
    colour = "grey30") +
  geom_rug(data = site_model_sampling,
    aes(x = z_drought),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  coord_cartesian(xlim = c(drought_limits[1], drought_limits[2])) +
  theme_classic(
    base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
    y = "Predicted mean occupancy change\n(percentage points)") +
  theme(legend.position = "none",
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.6))
print(p_strict_drought)
# save
ggsave(file.path(out_plots, "02_strict_drought.png"),
  plot = p_strict_drought,
  width = 8,
  height = 6,
  dpi = 600,
  bg = "white")

# high tFactor exclusion
newdata_tfactor_drought <- tibble(
  z_drought = seq(drought_limits[1], drought_limits[2], length.out = 200),
  z_sta = z_sta_median,
  z_spa = z_spa_median,
  log_record_ratio = log_record_ratio_median,
  BIOME_group = factor(
    biome_reference,
    levels = levels(site_model_sampling$BIOME_group)))

plot_tfactor_drought <- newdata_tfactor_drought %>%
  add_epred_draws(
    b_tfactor,
    re_formula = NA,
    ndraws = 2000) %>%
  mutate(
    estimate_pp = 100 * .epred) %>%
  group_by(z_drought) %>%
  median_qi(
    estimate_pp,
    .width = 0.67) %>%
  ungroup()

p_tfactor_drought <- ggplot(
  plot_tfactor_drought,
  aes(x = z_drought,
    y = estimate_pp)) +
  geom_ribbon(
    aes(ymin = .lower,
      ymax = .upper),
    fill = "#E8B46A",
    alpha = 0.30,
    colour = NA) +
  geom_line(
    colour = "#E8B46A",
    linewidth = 1.4) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    linewidth = 0.8,
    colour = "grey30") +
  geom_rug(
    data = site_model_sampling,
    aes(x = z_drought),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  coord_cartesian(
    xlim = c(drought_limits[1], drought_limits[2])) +
  theme_classic(
    base_size = 16) +
  labs(
    x = "Change in standardised dry-month anomaly",
    y = "Predicted mean occupancy change\n(percentage points)") +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.6))
print(p_tfactor_drought)
# save
ggsave(file.path(out_plots, "03_tfactor_drought.png"),
  plot = p_tfactor_drought,
  width = 8,
  height = 6,
  dpi = 600,
  bg = "white")

# high alpha exclusion
newdata_alpha_drought <- tibble(
  z_drought = seq(drought_limits[1], drought_limits[2], length.out = 200),
  z_sta = z_sta_median,
  z_spa = z_spa_median,
  log_record_ratio = log_record_ratio_median,
  BIOME_group = factor(
    biome_reference,
    levels = levels(site_model_sampling$BIOME_group)))

plot_alpha_drought <- newdata_alpha_drought %>%
  add_epred_draws(
    b_alpha,
    re_formula = NA,
    ndraws = 2000) %>%
  mutate(
    estimate_pp = 100 * .epred) %>%
  group_by(z_drought) %>%
  median_qi(
    estimate_pp,
    .width = 0.67) %>%
  ungroup()

p_alpha_drought <- ggplot(
  plot_alpha_drought,
  aes(x = z_drought,
    y = estimate_pp)) +
  geom_ribbon(
    aes(ymin = .lower,
      ymax = .upper),
    fill = "#E8B46A",
    alpha = 0.30,
    colour = NA) +
  geom_line(
    colour = "#E8B46A",
    linewidth = 1.4) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    linewidth = 0.8,
    colour = "grey30") +
  geom_rug(
    data = site_model_sampling,
    aes(x = z_drought),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  coord_cartesian(xlim = c(drought_limits[1], drought_limits[2])) +
  theme_classic(
    base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
    y = "Predicted mean occupancy change\n(percentage points)") +
  theme(legend.position = "none",
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.6))
print(p_alpha_drought)
# save
ggsave(file.path(out_plots, "04_alpha_drought.png"),
  plot = p_alpha_drought,
  width = 8,
  height = 6,
  dpi = 600,
  bg = "white")
