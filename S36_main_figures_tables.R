## S36: main figures and tables

# models are fitted in S34 and checked in S35

# Input files
# 01_main_2214.rds
# 02_sampling_only_2214.rds
# 03_additive_2214.rds
# site_model_sampling_2214.rds
# modelling_data2_biomegroup.rds
# grid_sf_10km_frescalo_locations.rds

# packages
library(brms)
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(patchwork)

# output folders
# directories
root_dir <- getwd()

out_dir <- file.path(root_dir, "Outputs", "S36_outputs")
out_plots <- file.path(out_dir, "plots")
out_tables <- file.path(out_dir, "tables")

dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)

# load final models and datasets
model_dir <- file.path(root_dir, "Outputs", "S34_outputs", "models")

s33_tables <- file.path(root_dir, "Outputs", "S33_outputs", "tables")

b_main <- readRDS(file.path(model_dir, "01_main_2214.rds"))
b_sampling <- readRDS(file.path(model_dir, "02_sampling_only_2214.rds"))
b_additive <- readRDS(file.path(model_dir, "03_additive_2214.rds"))

site_model_sampling <- readRDS(file.path(s33_tables, "site_model_sampling_2214.rds"))

modelling_data2 <- readRDS(file.path(s33_tables, "modelling_data2_biomegroup.rds"))

grid_sf <- readRDS(file.path(root_dir, "Outputs", "S26_outputs","tables", "grid_sf_10km_frescalo_locations.rds"))

# use the same figure colours and levels for interaction plots
# precipitation levels
precip_cols <- c(
  "High precipitation anomaly" = "#4A148C",
  "Median precipitation anomaly" = "#CC3B73",
  "Low precipitation anomaly" = "#E8B46A")

precip_levels <- c(
  "High precipitation anomaly",
  "Median precipitation anomaly",
  "Low precipitation anomaly")

# to plot the main STA x SPA interaction we need the full observed STA range and ppt levels defined

# precipitation at the 10th, 50th and 90th percentiles
z_spa_values <- quantile(site_model_sampling$z_spa,probs = c(0.10, 0.50, 0.90), na.rm = TRUE)

# temperature across the full observed marginal range
z_sta_seq_full <- seq(min(site_model_sampling$z_sta, na.rm = TRUE),max(site_model_sampling$z_sta, na.rm = TRUE), length.out = 150)

# prediction data
newdata_full <- expand.grid(
  z_sta = z_sta_seq_full,
  z_spa = as.numeric(z_spa_values)) %>%
  as_tibble() %>%
  mutate(z_drought = median(site_model_sampling$z_drought, na.rm = TRUE), # old dry-month and sampling at their median values
    log_record_ratio = median(site_model_sampling$log_record_ratio, na.rm = TRUE),
    BIOME_group = site_model_sampling$BIOME_group[1],
    precipitation_context = case_when(z_spa == as.numeric(z_spa_values[1]) ~"Low precipitation anomaly",
      z_spa == as.numeric(z_spa_values[2]) ~"Median precipitation anomaly",
      z_spa == as.numeric(z_spa_values[3]) ~"High precipitation anomaly"),
    precipitation_context = factor(precipitation_context,levels = precip_levels))

# population level expected predictions
pred_full <- posterior_epred(b_main,newdata = newdata_full,re_formula = NA)

# posterior medians and 67% credible intervals
plot_full_67 <- newdata_full %>% mutate(estimate_pp = 100 * apply(pred_full, 2, median), # percentage points
    lower_pp = 100 * apply(pred_full, 2, quantile, 0.165), # 67% CrIs
    upper_pp = 100 * apply(pred_full, 2, quantile, 0.835))

# full-range interaction figure
p_main_full_67 <- ggplot(plot_full_67,
  aes(x = z_sta,
      y = estimate_pp,
    colour = precipitation_context,
    fill = precipitation_context)) +
  geom_ribbon(
    aes(ymin = lower_pp, ymax = upper_pp),
    alpha = 0.22,
    colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    linewidth = 0.8,
    colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_model_sampling, # add rug plot
    aes(x = z_sta),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
    y = "Predicted mean occupancy change\n(percentage points)",
    colour = "Change in\nprecipitation anomaly",
    fill = "Change in\nprecipitation anomaly") +
  theme(legend.position = "right",
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black", fill = NA, linewidth = 0.6))
print(p_main_full_67)
# save
ggsave(filename = file.path(out_plots, "main_interaction_full_67.png"),
  plot = p_main_full_67,
  width = 10,
  height = 7,
  units = "in",
  dpi = 600,
  bg = "white")

write_csv(plot_full_67, file.path(out_tables, "main_interaction_full_predictions.csv"))

# main interaction with central 95% of observed STA range
# nb this is a restriction of the plotted temperature range not a restriction of the model fitting dataset

z_sta_limits_95 <- quantile(site_model_sampling$z_sta,probs = c(0.025, 0.975),  na.rm = TRUE)

z_sta_seq_95 <- seq(z_sta_limits_95[1], z_sta_limits_95[2],length.out = 150)

newdata_95 <- expand.grid(
  z_sta = z_sta_seq_95,
  z_spa = as.numeric(z_spa_values)) %>%
  as_tibble() %>%
  mutate(z_drought = median(site_model_sampling$z_drought, na.rm = TRUE), # hold dry month and sampling at their median value
    log_record_ratio = median(site_model_sampling$log_record_ratio, na.rm = TRUE),
    BIOME_group = site_model_sampling$BIOME_group[1],
    precipitation_context = case_when(z_spa == as.numeric(z_spa_values[1]) ~"Low precipitation anomaly",
      z_spa == as.numeric(z_spa_values[2]) ~ "Median precipitation anomaly",
      z_spa == as.numeric(z_spa_values[3]) ~ "High precipitation anomaly"),
    precipitation_context = factor(precipitation_context, levels = precip_levels))

pred_95 <- posterior_epred(b_main, newdata = newdata_95, re_formula = NA)

# Calculate both 67% and 95% credible intervals
plot_95 <- newdata_95 %>%mutate(
    estimate_pp = 100 * apply(pred_95, 2, median),
    lower_67_pp = 100 * apply(pred_95, 2, quantile, 0.165),
    upper_67_pp = 100 * apply(pred_95, 2, quantile, 0.835),
    lower_95_pp = 100 * apply(pred_95, 2, quantile, 0.025),
    upper_95_pp = 100 * apply(pred_95, 2, quantile, 0.975))

# central STA range with 67% credible intervals

p_main_95range_67 <- ggplot(plot_95,
  aes(x = z_sta,
    y = estimate_pp,
    colour = precipitation_context,
    fill = precipitation_context)) +
  geom_ribbon(
    aes(ymin = lower_67_pp, ymax = upper_67_pp),
    alpha = 0.22,
    colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    linewidth = 0.8,
    colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(
    data = site_model_sampling,
    aes(x = z_sta),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  coord_cartesian(
    xlim = as.numeric(z_sta_limits_95)) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
    y = "Predicted mean occupancy change\n(percentage points)",
    colour = "Change in\nprecipitation anomaly",
    fill = "Change in\nprecipitation anomaly") +
  theme(legend.position = "right",
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black", fill = NA, linewidth = 0.6))
print(p_main_95range_67)
# save
ggsave(filename = file.path(out_plots, "main_interaction_central95range_67CI.png"),
  plot = p_main_95range_67,
  width = 10,
  height = 7,
  units = "in",
  dpi = 600,
  bg = "white")

# central STA range with 95% credible intervals
# same model and x axis with wider posterior intervals
p_main_95range_95 <- ggplot(plot_95,
  aes(x = z_sta,
    y = estimate_pp,
    colour = precipitation_context,
    fill = precipitation_context)) +
  geom_ribbon(
    aes(ymin = lower_95_pp, ymax = upper_95_pp),
    alpha = 0.22,
    colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    linewidth = 0.8,
    colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(
    data = site_model_sampling,
    aes(x = z_sta),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  coord_cartesian(
    xlim = as.numeric(z_sta_limits_95)) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
    y = "Predicted mean occupancy change\n(percentage points)",
    colour = "Change in\nprecipitation anomaly",
    fill = "Change in\nprecipitation anomaly") +
  theme(legend.position = "right",
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black", fill = NA, linewidth = 0.6))
print(p_main_95range_95)
# save
ggsave(filename = file.path(
    out_plots, "main_interaction_central95range_95CI.png"),
  plot = p_main_95range_95,
  width = 10,
  height = 7,
  units = "in",
  dpi = 600,
  bg = "white")
# save
write_csv(plot_95,file.path(out_tables, "Main_interaction_central95_predictions.csv"))

# main model dry-month anomaly effect
# predictions across the observed dry month anomaly range
# temp, ppt and recording effort are held at their observed medians

z_drought_seq <- seq(min(site_model_sampling$z_drought, na.rm = TRUE), max(site_model_sampling$z_drought, na.rm = TRUE), length.out = 150)

newdata_drought_curve <- tibble(z_drought = z_drought_seq,
  z_sta = median(site_model_sampling$z_sta, na.rm = TRUE),
  z_spa = median(site_model_sampling$z_spa, na.rm = TRUE),
  log_record_ratio = median(site_model_sampling$log_record_ratio, na.rm = TRUE),
  BIOME_group = site_model_sampling$BIOME_group[1] )

pred_drought_curve <- posterior_epred(b_main, newdata = newdata_drought_curve,re_formula = NA)

plot_drought <- newdata_drought_curve %>%
  mutate(estimate_pp = 100 * apply(pred_drought_curve, 2, median),
    lower_67_pp = 100 * apply(pred_drought_curve, 2, quantile, 0.165),
    upper_67_pp = 100 * apply(pred_drought_curve, 2, quantile, 0.835),
    lower_95_pp = 100 * apply(pred_drought_curve, 2, quantile, 0.025),
    upper_95_pp = 100 * apply(pred_drought_curve, 2, quantile, 0.975))

# Dry-month effect with 67% credible intervals
p_drought_67 <- ggplot(plot_drought,
  aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(
    aes(ymin = lower_67_pp, ymax = upper_67_pp),
    fill = "#E8B46A",
    alpha = 0.22) +
  geom_line(
    colour = "#E8B46A",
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
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
    y = "Predicted mean occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black", fill = NA, linewidth = 0.6))
print(p_drought_67)
# save
ggsave(filename = file.path(out_plots, "dry_month_effect_67.png"),
  plot = p_drought_67,
  width = 10,
  height = 7,
  units = "in",
  dpi = 600,
  bg = "white")

# dry month effect with 95% credible intervals
p_drought_95 <- ggplot(plot_drought,
  aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_95_pp, ymax = upper_95_pp),
    fill = "#E8B46A",
    alpha = 0.22) +
  geom_line(
    colour = "#E8B46A",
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
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
    y = "Predicted mean occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
    axis.text = element_text(size = 15),
    panel.border = element_rect(
      colour = "black", fill = NA, linewidth = 0.6))
print(p_drought_95)
# save
ggsave(filename = file.path(out_plots, "dry_month_effect_95.png"),
  plot = p_drought_95,
  width = 10,
  height = 7,
  units = "in",
  dpi = 600,
  bg = "white")
# save
write_csv(plot_drought,file.path(out_tables, "dry_month_predictions.csv"))

# sampling-only model (recording effort relationship)
# comparison showing the relationship captured by the model without climate predictors
record_seq <- seq(min(site_model_sampling$log_record_ratio, na.rm = TRUE),
  max(site_model_sampling$log_record_ratio, na.rm = TRUE),
  length.out = 150)

newdata_sampling <- tibble(log_record_ratio = record_seq,
  BIOME_group = site_model_sampling$BIOME_group[1])

pred_sampling <- posterior_epred(b_sampling,
  newdata = newdata_sampling,
  re_formula = NA)

plot_sampling <- newdata_sampling %>%
  mutate(estimate_pp = 100 * apply(pred_sampling, 2, median),
    lower_pp = 100 * apply(pred_sampling, 2, quantile, 0.165),
    upper_pp = 100 * apply(pred_sampling, 2, quantile, 0.835))

p_sampling_curve <- ggplot(plot_sampling,
  aes(x = log_record_ratio, y = estimate_pp)) +
  geom_ribbon(
    aes(ymin = lower_pp, ymax = upper_pp),
    fill = "grey65",
    alpha = 0.25) +
  geom_line(linewidth = 1.2, colour = "grey25") +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    colour = "grey40") +
  geom_rug(
    data = site_model_sampling,
    aes(x = log_record_ratio),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15) +
  theme_classic(base_size = 14) +
  labs(x = "Log raw record ratio (T3/T1)",
    y = "Predicted mean occupancy change\n(percentage points)")
print(p_sampling_curve)
# save
ggsave(filename = file.path(out_plots, "sampling_only_effect_67.png"),
  plot = p_sampling_curve,
  width = 8,
  height = 5,
  units = "in",
  dpi = 600,
  bg = "white")
# save
write_csv(plot_sampling, file.path(out_tables, "Sampling_only_predictions.csv"))

# descriptive tables for the manuscript
# observed cell level occupancy change
cell_change_summary <- site_model_sampling %>%
  summarise(
    n_cells = n(),
    mean_change = mean(mean_delta_p),
    median_change = median(mean_delta_p),
    sd_change = sd(mean_delta_p),
    minimum_change = min(mean_delta_p),
    maximum_change = max(mean_delta_p),
    q025_change = quantile(mean_delta_p, 0.025),
    q975_change = quantile(mean_delta_p, 0.975))
print(cell_change_summary)
# save
write_csv(cell_change_summary,file.path(out_tables, "Observed_cell_change_summary.csv"))

# Species contributing to the final 2,214 model cells
model_species_summary <- modelling_data2 %>%
  filter(location %in% site_model_sampling$location) %>%
  summarise(
    n_cells = n_distinct(location),
    n_species = n_distinct(species),
    n_species_cell_rows = n())
print(model_species_summary)
# save
write_csv(model_species_summary, file.path(out_tables, "Model_species_summary.csv"))

# number of species contributing to each cell mean
cell_species_summary <- site_model_sampling %>%
  summarise(min_species_per_cell = min(n_modelled_species),
    q25_species_per_cell = quantile(n_modelled_species, 0.25),
    median_species_per_cell = median(n_modelled_species),
    mean_species_per_cell = mean(n_modelled_species),
    q75_species_per_cell = quantile(n_modelled_species, 0.75),
    max_species_per_cell = max(n_modelled_species))
print(cell_species_summary)
# save
write_csv(cell_species_summary,file.path(out_tables, "Species_per_cell_summary.csv"))

# sampling coverage of the final model cells
sampling_status_table <- site_model_sampling %>%
  count(sampling_status, name = "n_cells") %>%
  mutate(percent_cells = 100 * n_cells / sum(n_cells))
print(sampling_status_table)
# save
write_csv(sampling_status_table,file.path(out_tables, "Sampling_status_summary.csv"))

# main model high-warming precipitation contrast
# compare low and high precipitation anomalies at high warming
# high warming = observed 90th percentile of z_sta
# low/high precipitation = observed 10th/90th percentiles
# (other predictors are held at their medians)

z_sta_high <- quantile(site_model_sampling$z_sta, 0.90, na.rm = TRUE)
z_spa_low <- quantile(site_model_sampling$z_spa, 0.10, na.rm = TRUE)
z_spa_high <- quantile(site_model_sampling$z_spa, 0.90, na.rm = TRUE)

newdata_interaction <- tibble(scenario = c("High warming + low precipitation anomaly", "High warming + high precipitation anomaly"),
  z_sta = as.numeric(z_sta_high),
  z_spa = c(as.numeric(z_spa_low), as.numeric(z_spa_high)),
  z_drought = median(site_model_sampling$z_drought, na.rm = TRUE),
  log_record_ratio = median(site_model_sampling$log_record_ratio, na.rm = TRUE),
  BIOME_group = site_model_sampling$BIOME_group[1])

pred_interaction <- posterior_epred(b_main,
  newdata = newdata_interaction,
  re_formula = NA)

# predicted occupancy change in percentage points
interaction_prediction_table <- newdata_interaction %>%
  mutate(
    estimate_pp = 100 * apply(pred_interaction, 2, median),
    lower_95_pp = 100 * apply(pred_interaction, 2, quantile, 0.025),
    upper_95_pp = 100 * apply(pred_interaction, 2, quantile, 0.975))
print(interaction_prediction_table)
# save
write_csv(interaction_prediction_table, file.path(out_tables, "Interaction_scenario_predictions.csv"))

# posterior difference, low - high precipitation anomaly
# this subtracts predictions draw by draw (so we preserve uncertainty)
interaction_difference_draws <- 100 * (pred_interaction[, 1] - pred_interaction[, 2])

interaction_difference_table <- tibble(
  comparison = "low - high precipitation under high warming",
  estimate_pp = median(interaction_difference_draws),
  lower_95_pp = quantile(
    interaction_difference_draws, 0.025),
  upper_95_pp = quantile(
    interaction_difference_draws, 0.975),
  probability_difference_below_zero = mean(
    interaction_difference_draws < 0))
print(interaction_difference_table)
# save
write_csv(interaction_difference_table,file.path(out_tables, "Interaction_precipitation_contrast.csv"))

# main model dry month contrast

# predicted change at low and high dry month anomaly
# low/high = 10th/90th percentiles of z_drought
# (temperature, precipitation and sampling held at median)

z_drought_low <- quantile(site_model_sampling$z_drought, 0.10, na.rm = TRUE)

z_drought_high <- quantile(site_model_sampling$z_drought, 0.90, na.rm = TRUE)

newdata_drought_contrast <- tibble(
  scenario = c("Low dry-month anomaly change",
    "High dry-month anomaly change"),
  z_sta = median(
    site_model_sampling$z_sta, na.rm = TRUE),
  z_spa = median(
    site_model_sampling$z_spa, na.rm = TRUE),
  z_drought = c(
    as.numeric(z_drought_low),
    as.numeric(z_drought_high)),
  log_record_ratio = median(
    site_model_sampling$log_record_ratio, na.rm = TRUE),
  BIOME_group = site_model_sampling$BIOME_group[1])

pred_drought_contrast <- posterior_epred(b_main,
  newdata = newdata_drought_contrast,
  re_formula = NA)

drought_prediction_table <- newdata_drought_contrast %>%
  mutate(estimate_pp = 100 * apply(
      pred_drought_contrast, 2, median),
    lower_95_pp = 100 * apply(
      pred_drought_contrast, 2, quantile, 0.025),
    upper_95_pp = 100 * apply(
      pred_drought_contrast, 2, quantile, 0.975))
print(drought_prediction_table)
# save
write_csv(drought_prediction_table, file.path(out_tables, "Drought_scenario_predictions.csv"))

# posterior difference, high minus low dry-month anomaly
drought_difference_draws <- 100 * (pred_drought_contrast[, 2] - pred_drought_contrast[, 1])
drought_difference_table <- tibble(
  comparison = "High minus low dry-month anomaly",
  estimate_pp = median(drought_difference_draws),
  lower_95_pp = quantile(drought_difference_draws, 0.025),
  upper_95_pp = quantile(drought_difference_draws, 0.975),
  probability_difference_below_zero = mean(drought_difference_draws < 0))
print(drought_difference_table)
# save
write_csv(drought_difference_table,file.path(out_tables, "drymonth_contrast.csv"))

# fixed-effect coefficient tables
# main model
fixed_main <- as.data.frame(
  fixef(b_main, probs = c(0.025, 0.975))) %>%
  rownames_to_column("parameter") %>%
  mutate(model = "Main", .before = 1)
print(fixed_main)
# save
write_csv(fixed_main, file.path(out_tables, "main_fixed_effects.csv"))

# sampling only model
fixed_sampling <- as.data.frame(fixef(b_sampling, probs = c(0.025, 0.975))) %>%
  rownames_to_column("parameter") %>%
  mutate(model = "Sampling only", .before = 1)
print(fixed_sampling)
# save
write_csv(fixed_sampling, file.path(out_tables, "Sampling_fixed_effects.csv"))

# additive model
fixed_additive <- as.data.frame(fixef(b_additive, probs = c(0.025, 0.975))) %>%
  rownames_to_column("parameter") %>%
  mutate(model = "Additive", .before = 1)
print(fixed_additive)
# save
write_csv(fixed_additive, file.path(out_tables, "Additive_fixed_effects.csv"))

# map of observed mean occupancy change

# Select grid_sf_10km_frescalo_locations.rds from the spatial data folder
#grid_sf <- readRDS(file.choose()) %>% mutate(location = as.character(location)) # already loaded

# South American country outlines
sa_outline <- rnaturalearth::ne_countries(
  scale = "medium",
  returnclass = "sf") %>%
  filter(continent == "South America") %>%
  st_make_valid() %>%
  st_transform(4326)

# join observed site level occupancy changes to the grid
model_map <- grid_sf %>%
  inner_join(site_model_sampling %>%
      select(location, mean_delta_p),
    by = "location") %>%
  mutate(change_pp = 100 * mean_delta_p)

# change categories
model_map <- model_map %>%
  mutate(change_class = case_when(
      change_pp < -25 ~ "Large decline",
      change_pp >= -25 & change_pp < -5 ~ "Moderate decline",
      change_pp >= -5 & change_pp <= 5 ~ "Stable",
      change_pp > 5 & change_pp <= 25 ~ "Moderate increase",
      change_pp > 25 ~ "Large increase"),
    change_class = factor(
      change_class,
      levels = c(
        "Large decline",
        "Moderate decline",
        "Stable",
        "Moderate increase",
        "Large increase")))

# convert cells to points on their surfaces
model_map_pts <- model_map %>%
  st_make_valid() %>%
  st_transform(3857) %>%
  st_point_on_surface() %>%
  st_transform(4326)

change_cols <- c(
  "Large decline" = "#a50026",
  "Moderate decline" = "#f46d43",
  "Stable" = "#fee090",
  "Moderate increase" = "#74add1",
  "Large increase" = "#313695")

# main map
p_map <- ggplot() +
  geom_sf(data = sa_outline,
    fill = "grey97",
    colour = "grey40",
    linewidth = 0.2) +
  geom_sf(
    data = model_map_pts,
    aes(colour = change_class),
    size = 2.0,
    alpha = 0.9) +
  coord_sf(
    xlim = c(-85, -30),
    ylim = c(-60, 15),
    expand = FALSE) +
  scale_colour_manual(
    values = change_cols,
    drop = FALSE,
    na.value = "grey80") +
  labs(colour = "Mean occupancy\nchange") +
  guides(colour = guide_legend(
      override.aes = list(size = 4))) +
  theme_classic(base_size = 16) +
  theme(legend.position = "right",
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_blank())
print(p_map)
# save
ggsave(filename = file.path(out_plots, "Observed_occupancy_change_map.png"),
  plot = p_map,
  width = 10,
  height = 7,
  units = "in",
  dpi = 600,
  bg = "white")


# donut plot of occupancy change categories 
# counts and proportions of the 2,214 final grid cells

donut_data <- model_map_pts %>%
  st_drop_geometry() %>%
  count(
    change_class,
    name = "n_cells",
    .drop = FALSE) %>%
  mutate(percent = 100 * n_cells / sum(n_cells),
    label = if_else(
      n_cells > 0,
      paste0(round(percent, 1), "%"),
      ""))
print(donut_data)
# save
write_csv(donut_data,file.path(out_tables, "Occupancy_change_categories.csv"))

# donut chart
p_donut <- ggplot(donut_data,
  aes(x = 2, y = n_cells, fill = change_class)) +
  geom_col(
    width = 1,
    colour = "white",
    linewidth = 0.4) +
  coord_polar(theta = "y") +
  xlim(0.5, 2.5) +
  scale_fill_manual(
    values = change_cols,
    drop = FALSE) +
  theme_void(base_size = 14) +
  theme(legend.position = "none")
print(p_donut)
# save
ggsave(filename = file.path(out_plots, "Occupancy_change_donut.png"),
  plot = p_donut,
  width = 6,
  height = 6,
  units = "in",
  dpi = 600,
  bg = "white")

# combine the map and the donut plot
p_map_donut <- p_map + p_donut +
  plot_layout(widths = c(3, 1))
print(p_map_donut)
# save
ggsave(filename = file.path(out_plots, "Map_donut_plot.png"),
  plot = p_map_donut,
  width = 12,
  height = 7,
  units = "in",
  dpi = 600,
  bg = "white")
