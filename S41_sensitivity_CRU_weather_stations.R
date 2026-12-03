#### S41: Sensitivity analyses -CRU weather stations

# test whether the interaction depends on grid cells with weak observational support during the 1901-1930 baseline
# based on a review comment from Outhwaite et al., 2022
# This script:
# 1. extracts mean TMP station support for each 10km model cell
# 2. refit after retaining cells with >0, >1, >2 and >3 stations
# 3. extract mean PRE station support (ppt) and refit model

# packages
library(terra)
library(sf)
library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(ggplot2)
library(brms)
library(posterior)

# output folders
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

out_dir <- file.path(root_dir, "Outputs", "S41_outputs")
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
s26_dir <- file.path(root_dir, "Outputs", "S26_outputs", "tables")

# S34 main model
b_main <- readRDS(file.path(model_dir, "01_main_2214.rds"))

# S33 final model dataset
site_model_sampling <- readRDS(
  file.path(s33_dir, "site_model_sampling_2214.rds")) %>%
  dplyr::mutate(
    location = as.character(location),
    BIOME_group = factor(BIOME_group))

# S26 grid
grid_sf <- readRDS(file.path(s26_dir, "grid_sf_10km_frescalo_locations.rds")) %>%
  dplyr::mutate(location = as.character(location))

# Original CRU climate files
nc_tmp <- file.path(data_dir, "cru_ts4.04.1901.2019.tmp.dat.nc")

nc_pre <- file.path(data_dir, "cru_ts4.04.1901.2019.pre.dat.nc")

# check model data match S33
main_columns <- c("mean_delta_p", "z_sta", "z_spa",
                  "z_drought", "log_record_ratio", "BIOME_group")

stopifnot(isTRUE(all.equal(
  b_main$data[, main_columns],
  site_model_sampling[, main_columns],
  tolerance = 1e-8,
  check.attributes = FALSE)))

# spatial grid
model_grid <- grid_sf %>%
  filter(location %in% site_model_sampling$location) %>%
  select(location, geometry) %>%
  st_make_valid()

stopifnot(nrow(model_grid) == 2214,
          !anyDuplicated(model_grid$location),
          setequal(model_grid$location, site_model_sampling$location))

# Tmp station support
# the stn variable records observational support for each CRU cell
# calculate mean monthly support during the 1901-1930 baseline

stn_tmp <- terra::rast(nc_tmp, subds = "stn")

dates_tmp <- seq.Date(as.Date("1901-01-01"), by = "1 month", length.out = terra::nlyr(stn_tmp))

years_tmp <- as.integer(format(dates_tmp, "%Y"))

ix_base_tmp <- which(years_tmp >= 1901 & years_tmp <= 1930)

stopifnot(length(ix_base_tmp) == 360)

# average baseline TMP station support across the 360 months
stn_tmp_base_mean <- terra::app( stn_tmp[[ix_base_tmp]], mean, na.rm = TRUE)
names(stn_tmp_base_mean) <- "nstn_tmp_base_mean"

# transform the model grid to the tmp raster coordinate system
model_grid_tmp <- st_transform(model_grid, terra::crs(stn_tmp_base_mean))
model_grid_tmp_v <- terra::vect(model_grid_tmp)

# spatially extract mean tmp station support to each 10km grid cell
tmp_extract <- terra::extract(stn_tmp_base_mean, model_grid_tmp_v, fun = mean, na.rm = TRUE)

# check extraction order agrees with the model grid
stopifnot(nrow(tmp_extract) == 2214,
          all(tmp_extract$ID == seq_len(nrow(model_grid))))

# attach grid cell ids to extracted values
tmp_station_table <- tibble(location = model_grid$location, nstn_tmp_base_mean = tmp_extract$nstn_tmp_base_mean)
print(summary(tmp_station_table$nstn_tmp_base_mean))

# pre station support
# (use the precipitation NetCDF separately from temperature)
stn_pre <- terra::rast(nc_pre, subds = "stn")

dates_pre <- seq.Date(as.Date("1901-01-01"),by = "1 month", length.out = terra::nlyr(stn_pre))

years_pre <- as.integer(format(dates_pre, "%Y"))

ix_base_pre <- which(years_pre >= 1901 & years_pre <= 1930)

stopifnot(length(ix_base_pre) == 360)

# average baseline pre station support
stn_pre_base_mean <- terra::app(stn_pre[[ix_base_pre]],mean, na.rm = TRUE)

names(stn_pre_base_mean) <- "nstn_pre_base_mean"

# transform the model grid to the pre raster coordinates
model_grid_pre <- st_transform(model_grid, terra::crs(stn_pre_base_mean))
model_grid_pre_v <- terra::vect(model_grid_pre)

# spatially extract mean pre station support to each 10km grid cell
pre_extract <- terra::extract(stn_pre_base_mean, model_grid_pre_v, fun = mean,na.rm = TRUE)

stopifnot(nrow(pre_extract) == 2214,
          all(pre_extract$ID == seq_len(nrow(model_grid))))

pre_station_table <- tibble(location = model_grid$location, nstn_pre_base_mean = pre_extract$nstn_pre_base_mean)
print(summary(pre_station_table$nstn_pre_base_mean))

# join the station support variables to the final model data
site_model_stn <- site_model_sampling %>%
  left_join(tmp_station_table, by = "location") %>%
  left_join(pre_station_table, by = "location")

# checks
stopifnot(nrow(site_model_stn) == 2214,
          !anyDuplicated(site_model_stn$location))

# summary of station support in the corrected model dataset
station_summary <- site_model_stn %>%
  summarise(n_cells = n(),
            n_missing_tmp = sum(is.na(nstn_tmp_base_mean)),
            n_zero_tmp = sum(nstn_tmp_base_mean == 0, na.rm = TRUE),
            median_tmp = median(nstn_tmp_base_mean, na.rm = TRUE),
            mean_tmp = mean(nstn_tmp_base_mean, na.rm = TRUE),
            n_missing_pre = sum(is.na(nstn_pre_base_mean)),
            n_zero_pre = sum(nstn_pre_base_mean == 0, na.rm = TRUE),
            median_pre = median(nstn_pre_base_mean, na.rm = TRUE),
            mean_pre = mean(nstn_pre_base_mean, na.rm = TRUE))
print(station_summary)

# save station support matched to final S33 cells
saveRDS(site_model_stn, file.path(out_tables, "site_model_sampling_stations_2214.rds"))
write_csv(site_model_stn,file.path(out_tables, "S41_station_support_by_cell.csv"))
write_csv(station_summary,file.path(out_tables, "S41_station_support_summary.csv"))

# categorise baseline tmp and pre station support
# (this is the mean station support not integer counts)
tmp_station_bins <- site_model_stn %>%
  mutate(station_bin = case_when(
    is.na(nstn_tmp_base_mean) ~ "Missing",
    nstn_tmp_base_mean == 0 ~ "0",
    nstn_tmp_base_mean > 0 & nstn_tmp_base_mean <= 1 ~ "0-1",
    nstn_tmp_base_mean > 1 & nstn_tmp_base_mean <= 2 ~ "1-2",
    nstn_tmp_base_mean > 2 & nstn_tmp_base_mean <= 3 ~ "2-3",
    nstn_tmp_base_mean > 3 ~ "3+")) %>%
  count(station_bin, name = "n_cells") %>%
  mutate(percent_cells = 100 * n_cells / sum(n_cells))

pre_station_bins <- site_model_stn %>%
  mutate(station_bin = case_when(
    is.na(nstn_pre_base_mean) ~ "Missing",
    nstn_pre_base_mean == 0 ~ "0",
    nstn_pre_base_mean > 0 & nstn_pre_base_mean <= 1 ~ "0-1",
    nstn_pre_base_mean > 1 & nstn_pre_base_mean <= 2 ~ "1-2",
    nstn_pre_base_mean > 2 & nstn_pre_base_mean <= 3 ~ "2-3",
    nstn_pre_base_mean > 3 ~ "3+")) %>%
  count(station_bin, name = "n_cells") %>%
  mutate(percent_cells = 100 * n_cells / sum(n_cells))

print(tmp_station_bins)
print(pre_station_bins)

# save
write_csv(tmp_station_bins,file.path(out_tables, "S41_TMP_station_bins.csv"))
write_csv(pre_station_bins, file.path(out_tables, "S41_PRE_station_bins.csv"))

# tmp sensitivity datasets
# thresholds refer to the mean tmp station support over 1901-1930

site_tmp_gt0 <- site_model_stn %>% filter(is.finite(nstn_tmp_base_mean), nstn_tmp_base_mean > 0)
site_tmp_gt1 <- site_model_stn %>% filter(is.finite(nstn_tmp_base_mean), nstn_tmp_base_mean > 1)
site_tmp_gt2 <- site_model_stn %>% filter(is.finite(nstn_tmp_base_mean), nstn_tmp_base_mean > 2)
site_tmp_gt3 <- site_model_stn %>% filter(is.finite(nstn_tmp_base_mean), nstn_tmp_base_mean > 3)

# ppt sensitivity dataset
site_pre_gt1 <- site_model_stn %>% filter(is.finite(nstn_pre_base_mean), nstn_pre_base_mean > 1)

# check the data and cliamte space after filtering
threshold_summary <- tibble(
  analysis = c("Main", "TMP > 0", "TMP > 1", "TMP > 2","TMP > 3", "PRE > 1"),
  n_cells = c(nrow(site_model_sampling),
              nrow(site_tmp_gt0),
              nrow(site_tmp_gt1),
              nrow(site_tmp_gt2),
              nrow(site_tmp_gt3),
              nrow(site_pre_gt1)),
  n_biomes = c(n_distinct(site_model_sampling$BIOME_group),
               n_distinct(site_tmp_gt0$BIOME_group),
               n_distinct(site_tmp_gt1$BIOME_group),
               n_distinct(site_tmp_gt2$BIOME_group),
               n_distinct(site_tmp_gt3$BIOME_group),
               n_distinct(site_pre_gt1$BIOME_group)),
  minimum_sta = c(min(site_model_sampling$z_sta),
                  min(site_tmp_gt0$z_sta),
                  min(site_tmp_gt1$z_sta),
                  min(site_tmp_gt2$z_sta),
                  min(site_tmp_gt3$z_sta),
                  min(site_pre_gt1$z_sta)),
  maximum_sta = c(max(site_model_sampling$z_sta),
                  max(site_tmp_gt0$z_sta),
                  max(site_tmp_gt1$z_sta),
                  max(site_tmp_gt2$z_sta),
                  max(site_tmp_gt3$z_sta),
                  max(site_pre_gt1$z_sta)),
  minimum_spa = c(min(site_model_sampling$z_spa),
                  min(site_tmp_gt0$z_spa),
                  min(site_tmp_gt1$z_spa),
                  min(site_tmp_gt2$z_spa),
                  min(site_tmp_gt3$z_spa),
                  min(site_pre_gt1$z_spa)),
  maximum_spa = c(max(site_model_sampling$z_spa),
                  max(site_tmp_gt0$z_spa),
                  max(site_tmp_gt1$z_spa),
                  max(site_tmp_gt2$z_spa),
                  max(site_tmp_gt3$z_spa),
                  max(site_pre_gt1$z_spa)))
print(threshold_summary)

# save
write_csv(threshold_summary, file.path(out_tables, "S41_threshold_summary.csv"))

# save sensitivity datasets
saveRDS(site_tmp_gt0,file.path(out_tables, "site_tmp_gt0.rds"))
saveRDS(site_tmp_gt1,file.path(out_tables, "site_tmp_gt1.rds"))
saveRDS(site_tmp_gt2,file.path(out_tables, "site_tmp_gt2.rds"))
saveRDS(site_tmp_gt3,file.path(out_tables, "site_tmp_gt3.rds"))
saveRDS(site_pre_gt1,file.path(out_tables, "site_pre_gt1.rds"))

stopifnot(nrow(site_tmp_gt0) > 10,
          nrow(site_tmp_gt1) > 10,
          nrow(site_tmp_gt2) > 10,
          nrow(site_tmp_gt3) > 10,
          nrow(site_pre_gt1) > 10,
          n_distinct(site_tmp_gt0$BIOME_group) >= 2,
          n_distinct(site_tmp_gt1$BIOME_group) >= 2,
          n_distinct(site_tmp_gt2$BIOME_group) >= 2,
          n_distinct(site_tmp_gt3$BIOME_group) >= 2,
          n_distinct(site_pre_gt1$BIOME_group) >= 2)


# tmp station sensitivity: keep only cells with >0 baseline stations
b_tmp_gt0 <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_tmp_gt0,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "01_tmp_gt0"),
  file_refit = "on_change")

summary(b_tmp_gt0)
writeLines(capture.output(summary(b_tmp_gt0)), file.path(out_tables, "01_tmp_gt0_summary.txt"))

# Tmp station sensitivity: keep only cells with >1 baseline station
b_tmp_gt1 <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_tmp_gt1,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "02_tmp_gt1"),
  file_refit = "on_change")

summary(b_tmp_gt1)
writeLines(capture.output(summary(b_tmp_gt1)),
           file.path(out_tables, "02_tmp_gt1_summary.txt"))

# tmp station sensitivity: keep onl cells with >2 baseline stations
b_tmp_gt2 <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_tmp_gt2,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "03_tmp_gt2"),
  file_refit = "on_change")

summary(b_tmp_gt2)
writeLines(capture.output(summary(b_tmp_gt2)), file.path(out_tables, "03_tmp_gt2_summary.txt"))

# tmp station sensitivity: keep only cells with >3 baseline stations
b_tmp_gt3 <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_tmp_gt3,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "04_tmp_gt3"),
  file_refit = "on_change")

summary(b_tmp_gt3)
writeLines(capture.output(summary(b_tmp_gt3)), file.path(out_tables, "04_tmp_gt3_summary.txt"))

# pre station sensitivity: keep only cells with >1 baseline station
b_pre_gt1 <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_pre_gt1,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "05_pre_gt1"),
  file_refit = "on_change")

summary(b_pre_gt1)
writeLines(capture.output(summary(b_pre_gt1)), file.path(out_tables, "05_pre_gt1_summary.txt"))

# convergence checks
diag_tmp_gt0 <- posterior::summarise_draws(posterior::as_draws_df(b_tmp_gt0))
nuts_tmp_gt0 <- brms::nuts_params(b_tmp_gt0)

diag_tmp_gt1 <- posterior::summarise_draws(posterior::as_draws_df(b_tmp_gt1))
nuts_tmp_gt1 <- brms::nuts_params(b_tmp_gt1)

diag_tmp_gt2 <- posterior::summarise_draws(posterior::as_draws_df(b_tmp_gt2))
nuts_tmp_gt2 <- brms::nuts_params(b_tmp_gt2)

diag_tmp_gt3 <- posterior::summarise_draws(posterior::as_draws_df(b_tmp_gt3))
nuts_tmp_gt3 <- brms::nuts_params(b_tmp_gt3)

diag_pre_gt1 <- posterior::summarise_draws(posterior::as_draws_df(b_pre_gt1))
nuts_pre_gt1 <- brms::nuts_params(b_pre_gt1)

convergence_summary <- tibble(
  model = c("TMP > 0", "TMP > 1", "TMP > 2","TMP > 3", "PRE > 1"),
  n_cells = c(nobs(b_tmp_gt0), nobs(b_tmp_gt1),
              nobs(b_tmp_gt2), nobs(b_tmp_gt3), nobs(b_pre_gt1)),
  max_rhat = c(
    max(diag_tmp_gt0$rhat, na.rm = TRUE),
    max(diag_tmp_gt1$rhat, na.rm = TRUE),
    max(diag_tmp_gt2$rhat, na.rm = TRUE),
    max(diag_tmp_gt3$rhat, na.rm = TRUE),
    max(diag_pre_gt1$rhat, na.rm = TRUE)),
  min_bulk_ess = c(
    min(diag_tmp_gt0$ess_bulk, na.rm = TRUE),
    min(diag_tmp_gt1$ess_bulk, na.rm = TRUE),
    min(diag_tmp_gt2$ess_bulk, na.rm = TRUE),
    min(diag_tmp_gt3$ess_bulk, na.rm = TRUE),
    min(diag_pre_gt1$ess_bulk, na.rm = TRUE)),
  min_tail_ess = c(
    min(diag_tmp_gt0$ess_tail, na.rm = TRUE),
    min(diag_tmp_gt1$ess_tail, na.rm = TRUE),
    min(diag_tmp_gt2$ess_tail, na.rm = TRUE),
    min(diag_tmp_gt3$ess_tail, na.rm = TRUE),
    min(diag_pre_gt1$ess_tail, na.rm = TRUE)),
  n_divergences = c(
    sum(nuts_tmp_gt0$Value[nuts_tmp_gt0$Parameter == "divergent__"] == 1),
    sum(nuts_tmp_gt1$Value[nuts_tmp_gt1$Parameter == "divergent__"] == 1),
    sum(nuts_tmp_gt2$Value[nuts_tmp_gt2$Parameter == "divergent__"] == 1),
    sum(nuts_tmp_gt3$Value[nuts_tmp_gt3$Parameter == "divergent__"] == 1),
    sum(nuts_pre_gt1$Value[nuts_pre_gt1$Parameter == "divergent__"] == 1)))
print(convergence_summary)

# save
write_csv(convergence_summary, file.path(out_tables, "S41_convergence_summary.csv"))

# climate space plot coloured by tmp station support
# each point is one of the final modelled grid cells and x/y give observed temperature and precipitation anomaly changes

p_tmp_climate_space <- ggplot(site_model_stn,
                              aes(x = z_sta, y = z_spa, colour = nstn_tmp_base_mean)) +
  geom_point(alpha = 0.75, size = 1.4) +
  scale_colour_viridis_c(
    option = "plasma",
    na.value = "grey80",
    name = "Mean baseline\nTMP stations") +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Change in standardised precipitation anomaly") +
  theme(legend.position = "right",
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_tmp_climate_space)

# save
ggsave(file.path(out_plots, "01_TMP_station_climate_space.png"),
       plot = p_tmp_climate_space,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# climate space plot coloured by pre station support
p_pre_climate_space <- ggplot(site_model_stn,
                              aes(x = z_sta, y = z_spa, colour = nstn_pre_base_mean)) +
  geom_point(alpha = 0.75, size = 1.4) +
  scale_colour_viridis_c(
    option = "plasma",
    na.value = "grey80",
    name = "Mean baseline\nPRE stations") +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Change in standardised precipitation anomaly") +
  theme(legend.position = "right",
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))

print(p_pre_climate_space)

# save
ggsave(file.path(out_plots, "02_PRE_station_climate_space.png"),
       plot = p_pre_climate_space,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# show climate space after excluding TMP cells with <=1 station
tmp_gt1_climate_space <- site_model_stn %>%
  mutate(station_selection = if_else(is.finite(nstn_tmp_base_mean) & nstn_tmp_base_mean > 1, "Kept", "Excluded"))

p_tmp_gt1_space <- ggplot(tmp_gt1_climate_space,
                          aes(x = z_sta, y = z_spa)) +
  geom_point(data = tmp_gt1_climate_space %>%
               filter(station_selection == "Excluded"),
             colour = "grey80", alpha = 0.55, size = 1.3) +
  geom_point(data = tmp_gt1_climate_space %>%
               filter(station_selection == "Kept"),
             colour = "#4A148C", alpha = 0.75, size = 1.3) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Change in standardised precipitation anomaly") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_tmp_gt1_space)
# save
ggsave(file.path(out_plots, "03_TMP_gt1_kept_climate_space.png"),
       plot = p_tmp_gt1_space,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# show climate space kept after excluding tmp cells with <=2 stations
tmp_gt2_climate_space <- site_model_stn %>%
  mutate(station_selection = if_else(
    is.finite(nstn_tmp_base_mean) & nstn_tmp_base_mean > 2, "Kept", "Excluded"))

p_tmp_gt2_space <- ggplot(tmp_gt2_climate_space,
                          aes(x = z_sta, y = z_spa)) +
  geom_point(data = tmp_gt2_climate_space %>%
               filter(station_selection == "Excluded"),
             colour = "grey80", alpha = 0.55, size = 1.3) +
  geom_point(data = tmp_gt2_climate_space %>%
               filter(station_selection == "Kept"),
             colour = "#4A148C", alpha = 0.75, size = 1.3) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Change in standardised precipitation anomaly") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_tmp_gt2_space)
# save
ggsave(file.path(out_plots, "04_TMP_gt2_retained_climate_space.png"),
       plot = p_tmp_gt2_space,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# show climate space kept after excluding pre cells with <=1 station
pre_gt1_climate_space <- site_model_stn %>%
  mutate(station_selection = if_else(is.finite(nstn_pre_base_mean) & nstn_pre_base_mean > 1, "Kept","Excluded"))

p_pre_gt1_space <- ggplot(pre_gt1_climate_space,
                          aes(x = z_sta, y = z_spa)) +
  geom_point(data = pre_gt1_climate_space %>%
               filter(station_selection == "Excluded"),
             colour = "grey80", alpha = 0.55, size = 1.3) +
  geom_point(data = pre_gt1_climate_space %>%
               filter(station_selection == "Kept"),
             colour = "#4A148C", alpha = 0.75, size = 1.3) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Change in standardised precipitation anomaly") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_pre_gt1_space)
# save
ggsave(file.path(out_plots, "05_PRE_gt1_retained_climate_space.png"),
       plot = p_pre_gt1_space,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# interaction sensitivity plots
precip_cols <- c("High precipitation anomaly" = "#4A148C",
  "Median precipitation anomaly" = "#CC3B73",
  "Low precipitation anomaly" = "#E8B46A")

precip_levels <- c("High precipitation anomaly",
                   "Median precipitation anomaly",
                   "Low precipitation anomaly")

sta_limits <- range(site_model_sampling$z_sta, na.rm = TRUE)

z_spa_values <- quantile(site_model_sampling$z_spa, probs = c(0.10, 0.50, 0.90), na.rm = TRUE)

z_drought_median <- median(site_model_sampling$z_drought, na.rm = TRUE)
log_record_ratio_median <- median(site_model_sampling$log_record_ratio, na.rm = TRUE)
biome_reference <- site_model_sampling$BIOME_group[1]

# use a full prediction grid (instead of the STA range in each model)
newdata_interaction <- expand.grid(z_sta = seq(sta_limits[1], sta_limits[2], length.out = 400),
  z_spa = as.numeric(z_spa_values)) %>%
  as_tibble() %>%
  mutate(z_drought = z_drought_median,
         log_record_ratio = log_record_ratio_median,
         BIOME_group = biome_reference,
         precipitation_context = case_when(
           z_spa == as.numeric(z_spa_values[1]) ~ "Low precipitation anomaly",
           z_spa == as.numeric(z_spa_values[2]) ~ "Median precipitation anomaly",
           z_spa == as.numeric(z_spa_values[3]) ~ "High precipitation anomaly"),
         precipitation_context = factor(precipitation_context,
                                        levels = precip_levels))

interaction_theme <- theme_classic(base_size = 16) +
  theme(legend.position = "right",
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
# TMP > 0 interaction
newdata_tmp_gt0 <- newdata_interaction %>%
  filter(z_sta >= min(site_tmp_gt0$z_sta),
         z_sta <= max(site_tmp_gt0$z_sta))

pred_tmp_gt0 <- posterior_epred(b_tmp_gt0, newdata = newdata_tmp_gt0, re_formula = NA, ndraws = 2000)

plot_tmp_gt0 <- newdata_tmp_gt0 %>% mutate(estimate_pp = 100 * apply(pred_tmp_gt0, 2, median),
         lower_pp = 100 * apply(pred_tmp_gt0, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmp_gt0, 2, quantile, 0.835))

p_tmp_gt0 <- ggplot(plot_tmp_gt0,
                    aes(x = z_sta, y = estimate_pp,
                        colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_tmp_gt0, aes(x = z_sta),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = sta_limits) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Predicted mean occupancy change\n(percentage points)",
       colour = "Change in\nprecipitation anomaly",
       fill = "Change in\nprecipitation anomaly") +
  interaction_theme

print(p_tmp_gt0)

# save
ggsave(file.path(out_plots, "06_TMP_gt0_interaction.png"),
       plot = p_tmp_gt0, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_tmp_gt0, file.path(out_tables, "06_TMP_gt0_predictions.csv"))

# tmp > 1 interaction
newdata_tmp_gt1 <- newdata_interaction %>% filter(z_sta >= min(site_tmp_gt1$z_sta), z_sta <= max(site_tmp_gt1$z_sta))

pred_tmp_gt1 <- posterior_epred(b_tmp_gt1, newdata = newdata_tmp_gt1, re_formula = NA, ndraws = 2000)

plot_tmp_gt1 <- newdata_tmp_gt1 %>%
  mutate(estimate_pp = 100 * apply(pred_tmp_gt1, 2, median),
         lower_pp = 100 * apply(pred_tmp_gt1, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmp_gt1, 2, quantile, 0.835))

p_tmp_gt1 <- ggplot(plot_tmp_gt1,
                    aes(x = z_sta, y = estimate_pp,
                        colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_tmp_gt1, aes(x = z_sta),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = sta_limits) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Predicted mean occupancy change\n(percentage points)",
       colour = "Change in\nprecipitation anomaly",
       fill = "Change in\nprecipitation anomaly") +
  interaction_theme
print(p_tmp_gt1)

# save
ggsave(file.path(out_plots, "07_TMP_gt1_interaction.png"),
       plot = p_tmp_gt1, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")
write_csv(plot_tmp_gt1,file.path(out_tables, "07_TMP_gt1_predictions.csv"))

# tmp > 2 interaction
newdata_tmp_gt2 <- newdata_interaction %>% filter(z_sta >= min(site_tmp_gt2$z_sta), z_sta <= max(site_tmp_gt2$z_sta))

pred_tmp_gt2 <- posterior_epred(b_tmp_gt2, newdata = newdata_tmp_gt2, re_formula = NA, ndraws = 2000)

plot_tmp_gt2 <- newdata_tmp_gt2 %>%
  mutate(estimate_pp = 100 * apply(pred_tmp_gt2, 2, median),
         lower_pp = 100 * apply(pred_tmp_gt2, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmp_gt2, 2, quantile, 0.835))

p_tmp_gt2 <- ggplot(plot_tmp_gt2,
                    aes(x = z_sta, y = estimate_pp,
                        colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_tmp_gt2, aes(x = z_sta),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = sta_limits) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Predicted mean occupancy change\n(percentage points)",
       colour = "Change in\nprecipitation anomaly",
       fill = "Change in\nprecipitation anomaly") +
  interaction_theme
print(p_tmp_gt2)

# save
ggsave(file.path(out_plots, "08_TMP_gt2_interaction.png"),
       plot = p_tmp_gt2, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_tmp_gt2, file.path(out_tables, "08_TMP_gt2_predictions.csv"))

# tmp > 3 interaction
newdata_tmp_gt3 <- newdata_interaction %>% filter(z_sta >= min(site_tmp_gt3$z_sta),
         z_sta <= max(site_tmp_gt3$z_sta))

pred_tmp_gt3 <- posterior_epred(b_tmp_gt3, newdata = newdata_tmp_gt3, re_formula = NA, ndraws = 2000)

plot_tmp_gt3 <- newdata_tmp_gt3 %>%
  mutate(estimate_pp = 100 * apply(pred_tmp_gt3, 2, median),
         lower_pp = 100 * apply(pred_tmp_gt3, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmp_gt3, 2, quantile, 0.835))

p_tmp_gt3 <- ggplot(plot_tmp_gt3,
                    aes(x = z_sta, y = estimate_pp,
                        colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_tmp_gt3, aes(x = z_sta),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = sta_limits) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Predicted mean occupancy change\n(percentage points)",
       colour = "Change in\nprecipitation anomaly",
       fill = "Change in\nprecipitation anomaly") +
  interaction_theme
print(p_tmp_gt3)

# save
ggsave(file.path(out_plots, "09_TMP_gt3_interaction.png"),
       plot = p_tmp_gt3, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_tmp_gt3, file.path(out_tables, "09_TMP_gt3_predictions.csv"))

# pre > 1 interaction
newdata_pre_gt1 <- newdata_interaction %>%
  filter(z_sta >= min(site_pre_gt1$z_sta),
         z_sta <= max(site_pre_gt1$z_sta))

pred_pre_gt1 <- posterior_epred(b_pre_gt1, newdata = newdata_pre_gt1, re_formula = NA, ndraws = 2000)

plot_pre_gt1 <- newdata_pre_gt1 %>%
  mutate(estimate_pp = 100 * apply(pred_pre_gt1, 2, median),
         lower_pp = 100 * apply(pred_pre_gt1, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_pre_gt1, 2, quantile, 0.835))

p_pre_gt1 <- ggplot(plot_pre_gt1,
                    aes(x = z_sta, y = estimate_pp,
                        colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_pre_gt1, aes(x = z_sta),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = sta_limits) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Predicted mean occupancy change\n(percentage points)",
       colour = "Change in\nprecipitation anomaly",
       fill = "Change in\nprecipitation anomaly") +
  interaction_theme
print(p_pre_gt1)

# save
ggsave(file.path(out_plots, "10_PRE_gt1_interaction.png"),
       plot = p_pre_gt1, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_pre_gt1, file.path(out_tables, "10_PRE_gt1_predictions.csv"))

# dry month sensitivity plots
drought_limits <- range(site_model_sampling$z_drought, na.rm = TRUE)

# prediction grid
newdata_drought <- tibble(z_drought = seq(drought_limits[1], drought_limits[2],
                  length.out = 400),
  z_sta = median(site_model_sampling$z_sta, na.rm = TRUE),
  z_spa = median(site_model_sampling$z_spa, na.rm = TRUE),
  log_record_ratio = log_record_ratio_median,
  BIOME_group = biome_reference)

drought_theme <- theme_classic(base_size = 16) +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))

# tmp > 0 dry-month effect
newdata_tmp_gt0_drought <- newdata_drought %>%
  filter(z_drought >= min(site_tmp_gt0$z_drought),
         z_drought <= max(site_tmp_gt0$z_drought))

pred_tmp_gt0_drought <- posterior_epred(b_tmp_gt0, newdata = newdata_tmp_gt0_drought, re_formula = NA, ndraws = 2000)

plot_tmp_gt0_drought <- newdata_tmp_gt0_drought %>%
  mutate(estimate_pp = 100 * apply(pred_tmp_gt0_drought, 2, median),
         lower_pp = 100 * apply(pred_tmp_gt0_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmp_gt0_drought, 2, quantile, 0.835))

p_tmp_gt0_drought <- ggplot(plot_tmp_gt0_drought,
                            aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_tmp_gt0, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  drought_theme
print(p_tmp_gt0_drought)
# save
ggsave(file.path(out_plots, "06_TMP_gt0_drought.png"),
       plot = p_tmp_gt0_drought, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_tmp_gt0_drought, file.path(out_tables, "06_TMP_gt0_drought_predictions.csv"))

# tmp > 1 dry month effect
newdata_tmp_gt1_drought <- newdata_drought %>%
  filter(z_drought >= min(site_tmp_gt1$z_drought),
         z_drought <= max(site_tmp_gt1$z_drought))

pred_tmp_gt1_drought <- posterior_epred(b_tmp_gt1, newdata = newdata_tmp_gt1_drought, re_formula = NA, ndraws = 2000)

plot_tmp_gt1_drought <- newdata_tmp_gt1_drought %>%
  mutate(estimate_pp = 100 * apply(pred_tmp_gt1_drought, 2, median),
         lower_pp = 100 * apply(pred_tmp_gt1_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmp_gt1_drought, 2, quantile, 0.835))

p_tmp_gt1_drought <- ggplot(plot_tmp_gt1_drought,
                            aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_tmp_gt1, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  drought_theme
print(p_tmp_gt1_drought)
# save
ggsave(file.path(out_plots, "07_TMP_gt1_drought.png"),
       plot = p_tmp_gt1_drought, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_tmp_gt1_drought, file.path(out_tables, "07_TMP_gt1_drought_predictions.csv"))

# tmp > 2 dry month effect
newdata_tmp_gt2_drought <- newdata_drought %>%
  filter(z_drought >= min(site_tmp_gt2$z_drought),
         z_drought <= max(site_tmp_gt2$z_drought))

pred_tmp_gt2_drought <- posterior_epred(b_tmp_gt2, newdata = newdata_tmp_gt2_drought, re_formula = NA, ndraws = 2000)

plot_tmp_gt2_drought <- newdata_tmp_gt2_drought %>%
  mutate(estimate_pp = 100 * apply(pred_tmp_gt2_drought, 2, median),
         lower_pp = 100 * apply(pred_tmp_gt2_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmp_gt2_drought, 2, quantile, 0.835))

p_tmp_gt2_drought <- ggplot(plot_tmp_gt2_drought,
                            aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_tmp_gt2, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  drought_theme
print(p_tmp_gt2_drought)
# save
ggsave(file.path(out_plots, "08_TMP_gt2_drought.png"),
       plot = p_tmp_gt2_drought, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_tmp_gt2_drought, file.path(out_tables, "08_TMP_gt2_drought_predictions.csv"))

# tmp > 3 dry month effect
newdata_tmp_gt3_drought <- newdata_drought %>%
  filter(z_drought >= min(site_tmp_gt3$z_drought),
         z_drought <= max(site_tmp_gt3$z_drought))

pred_tmp_gt3_drought <- posterior_epred(b_tmp_gt3, newdata = newdata_tmp_gt3_drought, re_formula = NA, ndraws = 2000)

plot_tmp_gt3_drought <- newdata_tmp_gt3_drought %>%
  mutate(estimate_pp = 100 * apply(pred_tmp_gt3_drought, 2, median),
         lower_pp = 100 * apply(pred_tmp_gt3_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmp_gt3_drought, 2, quantile, 0.835))

p_tmp_gt3_drought <- ggplot(plot_tmp_gt3_drought,
                            aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_tmp_gt3, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  drought_theme
print(p_tmp_gt3_drought)
# save
ggsave(file.path(out_plots, "09_TMP_gt3_drought.png"),
       plot = p_tmp_gt3_drought, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_tmp_gt3_drought, file.path(out_tables, "09_TMP_gt3_drought_predictions.csv"))

# pre > 1 dry month effect
newdata_pre_gt1_drought <- newdata_drought %>%
  filter(z_drought >= min(site_pre_gt1$z_drought),
         z_drought <= max(site_pre_gt1$z_drought))

pred_pre_gt1_drought <- posterior_epred(b_pre_gt1, newdata = newdata_pre_gt1_drought, re_formula = NA, ndraws = 2000)

plot_pre_gt1_drought <- newdata_pre_gt1_drought %>%
  mutate(estimate_pp = 100 * apply(pred_pre_gt1_drought, 2, median),
         lower_pp = 100 * apply(pred_pre_gt1_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_pre_gt1_drought, 2, quantile, 0.835))

p_pre_gt1_drought <- ggplot(plot_pre_gt1_drought,
                            aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_pre_gt1, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  drought_theme
print(p_pre_gt1_drought)
# save
ggsave(file.path(out_plots, "10_PRE_gt1_drought.png"),
       plot = p_pre_gt1_drought, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_pre_gt1_drought, file.path(out_tables, "10_PRE_gt1_drought_predictions.csv"))