#### S40: Sensitivity analysis - spatial structure

# test whether the main interaction persists afteraccounting for broad-scale spatial patterns
# 1. calculate the first two PCNM spatial eigenvectors
# 2. add PCNM1 + PCNM2 and their interaction to the main model
# 3. test residual spatial autocorrelation using Moran's I

# packages
library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(ggplot2)
library(brms)
library(posterior)
library(sf)
library(vegan)
library(spdep)

# output folders
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

out_dir <- file.path(root_dir, "Outputs", "S40_outputs")
out_models <- file.path(out_dir, "models")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_models, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# load final main model and data
model_dir <- file.path(root_dir, "Outputs", "S34_outputs", "models")
s33_dir <- file.path(root_dir, "Outputs", "S33_outputs", "tables")
s26_dir <- file.path(root_dir, "Outputs", "S26_outputs", "tables")

# Main Bayesian model from S34
# load final main model and data

model_dir <- file.path(root_dir, "Outputs", "S34_outputs", "models")
s33_dir <- file.path(root_dir, "Outputs", "S33_outputs", "tables")
s26_dir <- file.path(root_dir, "Outputs", "S26_outputs", "tables")

# Main Bayesian model from S34
b_main <- readRDS(file.path(model_dir, "01_main_2214.rds"))

# Final 2,214-cell dataset from S33
site_model_sampling <- readRDS(
  file.path(s33_dir, "site_model_sampling_2214.rds")) %>%
  dplyr::mutate(
    location = as.character(location),
    BIOME_group = factor(BIOME_group))

# 10 km Frescalo grid from S26
grid_sf <- readRDS(
  file.path(s26_dir, "grid_sf_10km_frescalo_locations.rds")) %>%
  dplyr::mutate(location = as.character(location))

# check that the main model uses the original S33 data
main_columns <- c("mean_delta_p", "z_sta", "z_spa",
                  "z_drought", "log_record_ratio", "BIOME_group")

stopifnot(isTRUE(all.equal(
  b_main$data[, main_columns],
  site_model_sampling[, main_columns],
  tolerance = 1e-8,
  check.attributes = FALSE)))

# spatial coordinates
# keep the grid cells in the final model dataset
# project to EPSG:5880
# calculate a point within each 10km grid polygon
grid_model <- grid_sf %>%
  filter(location %in% site_model_sampling$location) %>%
  select(location) %>%
  st_make_valid() %>%
  st_transform(5880) %>%
  st_point_on_surface()

# check all model cells have matching spatial geometries
stopifnot(nrow(grid_model) == 2214,
          setequal(grid_model$location, site_model_sampling$location))

# extract x and y coordinates for each grid cell
xy <- st_coordinates(grid_model)

coords <- tibble(
  location = grid_model$location,
  x = xy[, 1],
  y = xy[, 2])

stopifnot(nrow(coords) == 2214,
          all(is.finite(coords$x)),
          all(is.finite(coords$y)),
          !anyDuplicated(coords$location))

# join spatial coordinates to the main model data
# arrange by location so PCNM vectors and model rows align
site_pcnm <- site_model_sampling %>%
  inner_join(coords, by = "location") %>%
  arrange(location)

stopifnot(nrow(site_pcnm) == 2214,
          !anyDuplicated(site_pcnm$location))

# calculate PCNM spatial eigenvectors
# (PCNM uses distances between grid-cell locations)
# the first two vectors describe broad-scale spatial structure
pcnm_result <- vegan::pcnm(dist(as.matrix(site_pcnm[, c("x", "y")])))

# check there are at least two spatial eigenvectors
stopifnot(ncol(pcnm_result$vectors) >= 2)

# add the first two PCNM vectors to each model cell
site_pcnm <- site_pcnm %>% mutate(PCNM1 = pcnm_result$vectors[, 1], PCNM2 = pcnm_result$vectors[, 2])

# checks
stopifnot(all(is.finite(site_pcnm$PCNM1)),
          all(is.finite(site_pcnm$PCNM2)))

print(summary(site_pcnm$PCNM1))
print(summary(site_pcnm$PCNM2))

# save spatial model dataset
saveRDS(site_pcnm, file.path(out_dir, "site_model_pcnm_2214.rds"))

# sensitivity model: main climate model + spatial predictors
# PCNM1 * PCNM2 includes both PCNM terms and their interaction
b_pcnm <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    PCNM1 * PCNM2 +
    (1 | BIOME_group),
  data = site_pcnm,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "01_spatial_pcnm"),
  file_refit = "on_change")
summary(b_pcnm)

# save summary
writeLines(capture.output(summary(b_pcnm)), file.path(out_tables, "01_spatial_pcnm_summary.txt"))

# check model convergence
diag_pcnm <- posterior::summarise_draws(posterior::as_draws_df(b_pcnm))
nuts_pcnm <- brms::nuts_params(b_pcnm)

convergence_summary <- tibble(
  model = "Spatial PCNM",
  n_cells = nobs(b_pcnm),
  max_rhat = max(diag_pcnm$rhat, na.rm = TRUE),
  min_bulk_ess = min(diag_pcnm$ess_bulk, na.rm = TRUE),
  min_tail_ess = min(diag_pcnm$ess_tail, na.rm = TRUE),
  n_divergences = sum(
    nuts_pcnm$Value[nuts_pcnm$Parameter == "divergent__"] == 1),
  n_treedepth_hits = sum(
    nuts_pcnm$Value[nuts_pcnm$Parameter == "treedepth__"] >= 15))
print(convergence_summary)

# save
write_csv(convergence_summary,file.path(out_tables, "S40_convergence_summary.csv"))

# tmp x ppt interaction plot
precip_cols <- c("High precipitation anomaly" = "#4A148C",
  "Median precipitation anomaly" = "#CC3B73",
  "Low precipitation anomaly" = "#E8B46A")

precip_levels <- c("High precipitation anomaly",
                   "Median precipitation anomaly",
                   "Low precipitation anomaly")

# full STA range
sta_limits <- range(site_model_sampling$z_sta, na.rm = TRUE)

# precipitation at the 10th 50th and 90th percentiles
z_spa_values <- quantile(site_model_sampling$z_spa, probs = c(0.10, 0.50, 0.90), na.rm = TRUE)

# create prediction grid
# hold sampling/drought/spatial predictors at their medians (exclude biome random effects)
newdata_pcnm_interaction <- expand.grid(
  z_sta = seq(sta_limits[1], sta_limits[2], length.out = 150),
  z_spa = as.numeric(z_spa_values)) %>%
  as_tibble() %>%
  mutate(z_drought = median(site_model_sampling$z_drought, na.rm = TRUE),
         log_record_ratio = median(site_model_sampling$log_record_ratio, na.rm = TRUE),
         PCNM1 = median(site_pcnm$PCNM1, na.rm = TRUE),
         PCNM2 = median(site_pcnm$PCNM2, na.rm = TRUE),
         BIOME_group = site_model_sampling$BIOME_group[1],
         precipitation_context = case_when(
           z_spa == as.numeric(z_spa_values[1]) ~ "Low precipitation anomaly",
           z_spa == as.numeric(z_spa_values[2]) ~ "Median precipitation anomaly",
           z_spa == as.numeric(z_spa_values[3]) ~ "High precipitation anomaly"),
         precipitation_context = factor(precipitation_context,
                                        levels = precip_levels))

# posterior expected predictions
pred_pcnm_interaction <- posterior_epred(b_pcnm, newdata = newdata_pcnm_interaction,re_formula = NA, ndraws = 2000)

# posterior medians and 67% credible intervals
# convert changes in occupancy probability to percentage points
plot_pcnm_interaction <- newdata_pcnm_interaction %>%
  mutate(estimate_pp = 100 * apply(pred_pcnm_interaction, 2, median),
         lower_pp = 100 * apply(pred_pcnm_interaction, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_pcnm_interaction, 2, quantile, 0.835))

# plot
p_pcnm_interaction <- ggplot(plot_pcnm_interaction,
                             aes(x = z_sta, y = estimate_pp,
                                 colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_pcnm, aes(x = z_sta),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = sta_limits) +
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
print(p_pcnm_interaction)

# save
ggsave(file.path(out_plots, "01_pcnm_interaction.png"),
       plot = p_pcnm_interaction,
       width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")

write_csv(plot_pcnm_interaction, file.path(out_tables, "01_pcnm_interaction_predictions.csv"))

# dry month effect
drought_limits <- range(site_model_sampling$z_drought, na.rm = TRUE)

# prediction grid (hold temperature, precipitation, sampling and spatial predictors constant)
newdata_pcnm_drought <- tibble(
  z_drought = seq(drought_limits[1], drought_limits[2],
                  length.out = 150),
  z_sta = median(site_model_sampling$z_sta, na.rm = TRUE),
  z_spa = median(site_model_sampling$z_spa, na.rm = TRUE),
  log_record_ratio = median(site_model_sampling$log_record_ratio, na.rm = TRUE),
  PCNM1 = median(site_pcnm$PCNM1, na.rm = TRUE),
  PCNM2 = median(site_pcnm$PCNM2, na.rm = TRUE),
  BIOME_group = site_model_sampling$BIOME_group[1])

# posterior expected predictions
pred_pcnm_drought <- posterior_epred(b_pcnm, newdata = newdata_pcnm_drought, re_formula = NA, ndraws = 2000)

# posterior medians and 67% credible intervals
plot_pcnm_drought <- newdata_pcnm_drought %>%
  mutate(estimate_pp = 100 * apply(pred_pcnm_drought, 2, median),
         lower_pp = 100 * apply(pred_pcnm_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_pcnm_drought, 2, quantile, 0.835))

# plot
p_pcnm_drought <- ggplot(plot_pcnm_drought,
                         aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_pcnm, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))

print(p_pcnm_drought)

# save
ggsave(file.path(out_plots, "01_pcnm_drought.png"),
       plot = p_pcnm_drought,
       width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")

write_csv(plot_pcnm_drought, file.path(out_tables, "01_pcnm_drought_predictions.csv"))


# residual spatial autocorrelation
# Moran's I using neighbours within 25km
# (same neighbour network for the main and PCNM models)

# define neighbours using projected xy coordinates
nb <- spdep::dnearneigh(as.matrix(site_pcnm[, c("x", "y")]), 0, 25000)

# count neighbouring cells
neighbour_counts <- spdep::card(nb)

neighbour_summary <- tibble(
  n_cells = nrow(site_pcnm),
  n_cells_with_neighbours = sum(neighbour_counts > 0),
  n_cells_without_neighbours = sum(neighbour_counts == 0),
  minimum_neighbours = min(neighbour_counts),
  median_neighbours = median(neighbour_counts),
  maximum_neighbours = max(neighbour_counts))
print(neighbour_summary)

# save
write_csv(neighbour_summary, file.path(out_tables, "S40_neighbour_summary.csv"))

# neighbour weights
# zero.policy allows cells with no neighbours
lw <- spdep::nb2listw(nb,style = "W", zero.policy = TRUE)

# main model residuals
# add residuals then join by location
main_residual_table <- site_model_sampling %>%
  mutate(resid_main = residuals(b_main, re_formula = NULL)[, "Estimate"]) %>%
  select(location, resid_main)

# PCNM residuals follow the row order of site_pcnm
moran_data <- site_pcnm %>%
  select(location, x, y) %>%
  left_join(main_residual_table, by = "location") %>%
  mutate(resid_pcnm = residuals(b_pcnm, re_formula = NULL)[, "Estimate"])

# checks
stopifnot(nrow(moran_data) == 2214,
          identical(moran_data$location, site_pcnm$location),
          all(is.finite(moran_data$resid_main)),
          all(is.finite(moran_data$resid_pcnm)),
          sum(neighbour_counts > 0) > 10)

# Morans I for main model residuals
moran_main <- spdep::moran.test(moran_data$resid_main, lw, zero.policy = TRUE)
print(moran_main)

# Morans I for PCNM model residuals
moran_pcnm <- spdep::moran.test(moran_data$resid_pcnm,lw, zero.policy = TRUE)
print(moran_pcnm)

# compare residual spatial autocorrelation
moran_summary <- tibble(
  model = c("Main", "Spatial PCNM"),
  moran_I = c(as.numeric(moran_main$estimate[1]),
    as.numeric(moran_pcnm$estimate[1])),
  p_value = c(moran_main$p.value,
    moran_pcnm$p.value))
print(moran_summary)

# save
write_csv(moran_summary,file.path(out_tables, "S40_Moran_residual_summary.csv"))
writeLines(capture.output(print(moran_main)),file.path(out_tables, "S40_Moran_main_residuals.txt"))
writeLines(capture.output(print(moran_pcnm)), file.path(out_tables, "S40_Moran_pcnm_residuals.txt"))