#### S33: Prepare the species x cell and site-level modelling datasets
# prepare the modelling datasets from Frescalo occupancy estimates,
# climate changes, biome classifications and raw recording information.

# Input files needed
# p_occ_10km_k200_filtered.csv (columns:species,location,time,p_occ)
# sta_delta_T3minusT1_10km.rds
# tmax_delta_T3minusT1_10km.rds 
# spa_delta_T3minusT1_10km.rds
# drought_delta_T3minusT1_10km.rds
# ecoregions_by_cell_10km.rds 
# myData_10km.csv (columns: taxa,site,year- 132,017 records, 1,060 specie)

# outputs
# modelling_data2_biomegroup.rds (species x cell modelling dataset)
# site_model_sampling_2214.rds (final site-level modelling dataset)

# summary of key choices in the script
# delta_p = T3 - T1 (retaining T1 > 0.005 or T3 > 0.005)
# remove BIOME 14 and 98
# log_record_ratio = log((n_records_T3 + 1)/(n_records_T1 + 1))
# delta_tmax_std and delta_tmax are identical, standardised values

# Packages
library(dplyr)
library(tidyr)
library(readr)
library(tibble)

# choose where to save the outputs
# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

out_dir <- file.path(root_dir, "Outputs", "S33_outputs")
out_tables <- file.path(out_dir, "tables")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)

# input files
# Frescalo occupancy predictions
p_occ <- readr::read_csv(file.path(root_dir, "Outputs", "S25_outputs","tables", "p_occ_10km_k200_filtered.csv"),show_col_types = FALSE)

# Climate change variables
sta_delta <- readRDS(file.path(root_dir, "Outputs", "S28_outputs","tables", "sta_delta_T3minusT1_10km.rds"))

tmax_delta <- readRDS(file.path(root_dir, "Outputs", "S29_outputs","tables", "tmax_delta_T3minusT1_10km.rds"))

spa_delta <- readRDS(file.path(root_dir, "Outputs", "S30_outputs","tables", "spa_delta_T3minusT1_10km.rds"))

drought_delta <- readRDS( file.path(root_dir, "Outputs", "S31_outputs","tables", "drought_delta_T3minusT1_10km.rds"))

# Ecoregions
eco <- readRDS(file.path(root_dir, "Outputs", "S32_outputs","tables", "ecoregions_by_cell_10km.rds"))

# Original occurrence records for recording effort calculations
myData_10km <- readr::read_csv(file.path(root_dir, "Outputs", "S11_outputs","tables", "myData_10km.csv"),show_col_types = FALSE)

# Species x cell occupancy changes
p_occ_model <- p_occ %>%
  mutate(species = as.character(species),
    location = as.character(location),
    time_bin = case_when(
      as.character(time) %in% c("1979", "T1") ~ "T1",
      as.character(time) %in% c("1995", "T2") ~ "T2",
      as.character(time) %in% c("2010", "T3") ~ "T3",
      TRUE ~ as.character(time)))
# create change in occupancy probability at the species level
dat_delta <- p_occ_model %>%
  filter(time_bin %in% c("T1", "T3")) %>%
  select(species, location, time_bin, p_occ) %>%
  pivot_wider(names_from = time_bin, values_from = p_occ) %>%
  mutate(delta_p = T3 - T1)

# filter out tiny values for occupancy probabilities
valid <- dat_delta %>% filter(T1 > 0.005 | T3 > 0.005)

#  add the climate variables and biome
modelling_joined <- valid %>%
  mutate(location = as.character(location)) %>%
  left_join(sta_delta, by = "location") %>%
  left_join(tmax_delta, by = "location") %>%
  left_join(spa_delta, by = "location") %>%
  left_join(drought_delta, by = "location") %>%
  left_join(eco %>% select(location, BIOME), by = "location") %>%
  mutate(species = factor(species),
    location = factor(location),
    BIOME = factor(BIOME))

# remove any NAs and no finite values
modelling_raw <- modelling_joined %>%
  filter(!is.na(BIOME),
    is.finite(delta_sta),
    is.finite(delta_tmax_std),
    is.finite(delta_spa),
    is.finite(delta_drought))

# predictor scaling
sta_mu <- mean(modelling_raw$delta_sta, na.rm = TRUE)
sta_sd <- sd(modelling_raw$delta_sta, na.rm = TRUE)
tmax_mu <- mean(modelling_raw$delta_tmax_std, na.rm = TRUE)
tmax_sd <- sd(modelling_raw$delta_tmax_std, na.rm = TRUE)
spa_mu <- mean(modelling_raw$delta_spa, na.rm = TRUE)
spa_sd <- sd(modelling_raw$delta_spa, na.rm = TRUE)
spei_mu <- mean(modelling_raw$delta_drought, na.rm = TRUE)
spei_sd <- sd(modelling_raw$delta_drought, na.rm = TRUE)

# z score
modelling_data <- modelling_raw %>%
  mutate(z_sta = (delta_sta - sta_mu) / sta_sd,
    z_tmax = (delta_tmax_std - tmax_mu) / tmax_sd,
    z_spa = (delta_spa - spa_mu) / spa_sd,
    z_drought = (delta_drought - spei_mu) / spei_sd)

# biome grouping and exclusions

modelling_data2 <- modelling_data %>%
  mutate(BIOME = as.integer(as.character(BIOME))) %>%
  filter(!BIOME %in% c(14, 98)) %>%
  mutate(BIOME_group = case_when(
      BIOME %in% c(1, 2, 4) ~ "Forest",
      BIOME %in% c(7, 8, 9, 10) ~ "Grassland",
      TRUE ~ as.character(BIOME)),
    BIOME_group = factor(BIOME_group))

# calculate raw recording effort in T1 and T3 (using the cleaned occurrence records that went into frescalo)

raw_period <- myData_10km %>%
  mutate(site = as.character(site),
    taxa = as.character(taxa),
    period = case_when(
      year >= 1970 & year <= 1988 ~ "T1",
      year >= 2002 & year <= 2019 ~ "T3",
      TRUE ~ NA_character_)) %>% # NA to all other records
  filter(!is.na(period)) # remove other records 

site_sampling_ratio <- raw_period %>%
  mutate(location = as.character(site)) %>%
  group_by(location, period) %>%
  summarise(n_records = n(),
    n_species_raw = n_distinct(taxa), # how many sp were recorded
    .groups = "drop") %>%
  pivot_wider(names_from = period, # changes the table from two rows per cell into one row per cell
    values_from = c(n_records, n_species_raw),
    values_fill = 0) %>% # 0 if no records recorded
  mutate(record_ratio_T3_T1 = (n_records_T3 + 1) / (n_records_T1 + 1),
    species_ratio_T3_T1 = (n_species_raw_T3 + 1) / (n_species_raw_T1 + 1),
    log_record_ratio = log(record_ratio_T3_T1),
    log_species_ratio = log(species_ratio_T3_T1),
    sampling_status = case_when( # recording effort ratios
      n_records_T1 > 0 & n_records_T3 > 0 ~ "Sampled both periods",
      n_records_T1 > 0 & n_records_T3 == 0 ~ "Sampled T1 only",
      n_records_T1 == 0 & n_records_T3 > 0 ~ "Sampled T3 only",
      TRUE ~ "Not sampled"))

# average occupancy change within each grid cell (for site level model)
site_change <- modelling_data2 %>%
  mutate(location = as.character(location)) %>%
  group_by(location) %>%
  summarise(mean_delta_p = mean(delta_p, na.rm = TRUE),
    median_delta_p = median(delta_p, na.rm = TRUE),
    sd_delta_p = sd(delta_p, na.rm = TRUE),
    n_species_model = n_distinct(species),
    .groups = "drop")

# add climate variables to the site level data
cell_climate <- modelling_data2 %>%
  mutate(location = as.character(location)) %>%
  group_by(location) %>%
  summarise(
    z_sta = first(z_sta),
    z_spa = first(z_spa),
    z_drought = first(z_drought),
    z_tmax = first(z_tmax),
    delta_sta = first(delta_sta),
    delta_spa = first(delta_spa),
    delta_drought = first(delta_drought),
    delta_tmax_std = first(delta_tmax_std),
    delta_tmax = first(delta_tmax_std),  # delta_tmax and delta_tmax_std are the same this is leftover from pevious scripts
    BIOME_group = first(BIOME_group),
    .groups = "drop")
# add sampling proxy
site_change_sampling <- site_change %>%
  left_join(site_sampling_ratio, by = "location") %>%
  left_join(cell_climate, by = "location")

# remove any NAs and non finite values
site_model_sampling <- site_change_sampling %>%
  filter(
    is.finite(mean_delta_p),
    is.finite(z_sta),
    is.finite(z_tmax),
    is.finite(z_spa),
    is.finite(z_drought),
    !is.na(BIOME_group),
    !is.na(log_species_ratio),
    !is.na(log_record_ratio),
    !is.na(sampling_status)) %>%
  mutate(n_modelled_species = n_species_model)
# check
stopifnot(nrow(site_model_sampling) == 2214)

# save
saveRDS(modelling_data2, file.path(out_dir, "modelling_data2_biomegroup.rds"))
saveRDS(site_model_sampling, file.path(out_dir, "site_model_sampling_2214.rds"))
write_csv(site_model_sampling, file.path(out_dir, "site_model_sampling_2214.csv"))

nrow(modelling_data2)
nrow(site_model_sampling)

# save
saveRDS(modelling_data2, file.path(out_tables, "modelling_data2_biomegroup.rds"))

saveRDS(site_model_sampling, file.path(out_tables, "site_model_sampling_2214.rds"))

readr::write_csv(site_model_sampling, file.path(out_tables, "site_model_sampling_2214.csv"))