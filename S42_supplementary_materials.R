#### S42: Supplementary figures and materials

# this script:
# 1. describes occupancy change and species per cell distributions
# 2. summarises raw sampling in T1 and T3
# 3. plots climate space by sampling coverage
# 4. identifies observed high-warming and low-ppt combinations
# 5. describes raw apparent species non-re-recording
# 6. produces frescalo k sensitivity test graphs
# any material needed for in text manuscript numbers/figures/supplementary material

# packages
library(dplyr)
library(tidyr)
library(readr)
library(tibble)
library(ggplot2)

# output folders
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

out_dir <- file.path(root_dir, "Outputs", "S42_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# load final model data
s33_dir <- file.path(root_dir, "Outputs", "S33_outputs", "tables")
s11_dir <- file.path(root_dir, "Outputs", "S11_outputs", "tables")

site_model_sampling <- readRDS(
  file.path(s33_dir, "site_model_sampling_2214.rds")) %>%
  dplyr::mutate(
    location = as.character(location),
    BIOME_group = factor(BIOME_group))

modelling_data2 <- readRDS(
  file.path(s33_dir, "modelling_data2_biomegroup.rds")) %>%
  dplyr::mutate(
    location = as.character(location),
    species = as.character(species))

myData_10km <- readr::read_csv(file.path(s11_dir, "myData_10km.csv"), show_col_types = FALSE)

# species contributing to each final model cell
species_per_cell <- modelling_data2 %>%
  filter(location %in% site_model_sampling$location) %>%
  group_by(location) %>%
  summarise(n_modelled_species = n_distinct(species),
            .groups = "drop")

# add species counts to the cell level dataset
site_descriptive <- site_model_sampling %>%
  select(-any_of("n_modelled_species")) %>%
  left_join(species_per_cell, by = "location")

stopifnot(nrow(site_descriptive) == 2214,
          all(is.finite(site_descriptive$n_modelled_species)))

# check species representation
model_species_summary <- modelling_data2 %>%
  filter(location %in% site_model_sampling$location) %>%
  summarise(n_cells = n_distinct(location),
            n_species = n_distinct(species),
            n_species_cell_rows = n())
print(model_species_summary)

stopifnot(model_species_summary$n_cells == 2214,
          model_species_summary$n_species == 521,
          model_species_summary$n_species_cell_rows == 35506)
# save
write_csv(model_species_summary, file.path(out_tables, "S42_model_species_summary.csv"))

# occupancy change summary
# use diff output names so summarise does not overwrite mean_delta_p
cell_change_summary <- site_descriptive %>%
  summarise(n_cells = n(),
            mean_change = mean(mean_delta_p),
            median_change = median(mean_delta_p),
            sd_change = sd(mean_delta_p),
            minimum_change = min(mean_delta_p),
            maximum_change = max(mean_delta_p),
            q025_change = quantile(mean_delta_p, 0.025),
            q975_change = quantile(mean_delta_p, 0.975))
print(cell_change_summary)
# save
write_csv(cell_change_summary, file.path(out_tables, "S42_cell_change_summary.csv"))

# supplementary figure: distribution of mean occupancy change
p_cell_change <- ggplot(site_descriptive, aes(x = 100 * mean_delta_p)) +
  geom_histogram(bins = 60,
                 fill = "grey55",
                 colour = "white") +
  geom_vline(xintercept = 0,
             linetype = "dotted",
             colour = "grey30",
             linewidth = 0.8) +
  theme_classic(base_size = 16) +
  labs(x = "Mean occupancy change (percentage points)",
       y = "Number of model cells") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_cell_change)

# save
ggsave(file.path(out_plots, "01_cell_change_distribution.png"),
       plot = p_cell_change,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# supplementary figure: number of contributing species per cell
species_cell_summary <- site_descriptive %>%
  summarise(n_cells = n(),
            minimum_species = min(n_modelled_species),
            median_species = median(n_modelled_species),
            mean_species = mean(n_modelled_species),
            maximum_species = max(n_modelled_species),
            n_one_species = sum(n_modelled_species == 1),
            n_four_or_fewer = sum(n_modelled_species <= 4))
print(species_cell_summary)
# save
write_csv(species_cell_summary, file.path(out_tables, "S42_species_per_cell_summary.csv"))

p_species_per_cell <- ggplot(site_descriptive, aes(x = n_modelled_species)) +
  geom_histogram(binwidth = 1,
                 fill = "#4A148C",
                 colour = "white") +
  theme_classic(base_size = 16) +
  labs(x = "Number of species contributing to each cell mean",
       y = "Number of model cells") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_species_per_cell)

# save
ggsave(file.path(out_plots, "02_species_per_cell_distribution.png"),
       plot = p_species_per_cell,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# raw recording effort
raw_cell_effort <- myData_10km %>%
  mutate(location = as.character(site),
         time_bin = case_when(
           year %in% 1970:1988 ~ "T1",
           year %in% 2002:2019 ~ "T3",
           TRUE ~ NA_character_)) %>%
  filter(!is.na(time_bin)) %>%
  count(location, time_bin, name = "n_raw") %>%
  pivot_wider(names_from = time_bin,
              values_from = n_raw,
              names_prefix = "n_raw_",
              values_fill = 0) # put 0 if missing

# join the raw record counts to the final model cells
site_descriptive <- site_descriptive %>%
  left_join(raw_cell_effort, by = "location") %>%
  mutate(log_record_ratio_check = log(
    (n_raw_T3 + 1) / (n_raw_T1 + 1)),
    sampling_status_check = case_when(
      n_raw_T1 > 0 & n_raw_T3 > 0 ~ "Sampled both periods",
      n_raw_T1 > 0 & n_raw_T3 == 0 ~ "Sampled T1 only",
      n_raw_T1 == 0 & n_raw_T3 > 0 ~ "Sampled T3 only"))

# confirm that the cleaned raw records reproduce S33 sampling
stopifnot(all(is.finite(site_descriptive$log_record_ratio_check)),
          max(abs(site_descriptive$log_record_ratio -
                    site_descriptive$log_record_ratio_check)) < 1e-8,
          identical(as.character(site_descriptive$sampling_status),
                    site_descriptive$sampling_status_check))

# raw sampling coverage by time period
sampling_status_table <- site_descriptive %>%
  count(sampling_status, name = "n_cells") %>%
  mutate(percent_cells = 100 * n_cells / sum(n_cells))
print(sampling_status_table)
# save
write_csv(sampling_status_table, file.path(out_tables, "S42_sampling_status_summary.csv"))

# bar plot of sampling coverage
p_sampling_status <- ggplot(sampling_status_table,
                            aes(x = sampling_status, y = percent_cells,
                                fill = sampling_status)) +
  geom_col(width = 0.7, colour = "white") +
  scale_fill_manual(values = c(
    "Sampled T1 only" = "#CC3B73",
    "Sampled T3 only" = "#4A148C",
    "Sampled both periods" = "#E8B46A")) +
  theme_classic(base_size = 16) +
  labs(x = "Raw sampling coverage",
       y = "Percentage of model cells") +
  theme(legend.position = "none",
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 14),
        axis.text.x = element_text(angle = 20, hjust = 1),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_sampling_status)

# save
ggsave(file.path(out_plots, "03_sampling_status.png"),
       plot = p_sampling_status,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# occupancy change vs raw recording effort
p_sampling_change <- ggplot(site_descriptive,
                            aes(x = log_record_ratio,
                                y = 100 * mean_delta_p)) +
  geom_point(alpha = 0.3, size = 1.2,
             colour = "#4A148C") +
  geom_hline(yintercept = 0,
             linetype = "dotted", colour = "grey30") +
  geom_vline(xintercept = 0,
             linetype = "dotted", colour = "grey30") +
  theme_classic(base_size = 16) +
  labs(x = "Log raw-record ratio (T3/T1)",
       y = "Mean occupancy change (percentage points)") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_sampling_change)

# save
ggsave(file.path(out_plots, "04_sampling_vs_occupancy_change.png"),
       plot = p_sampling_change,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# climate space (highlight cells sampled only in T1)
p_climate_T1_only <- ggplot(site_descriptive,
                            aes(x = z_sta, y = z_spa)) +
  geom_point(colour = "grey75",
             alpha = 0.25, size = 1) +
  geom_point(data = site_descriptive %>%
               filter(sampling_status == "Sampled T1 only"),
             colour = "#CC3B73",
             alpha = 0.75, size = 1.3) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Change in standardised precipitation anomaly") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_climate_T1_only)

# save
ggsave(file.path(out_plots, "05_climate_space_T1_only.png"),
       plot = p_climate_T1_only,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# climate space (highlight cells sampled in both periods)
p_climate_both <- ggplot(site_descriptive,
                         aes(x = z_sta, y = z_spa)) +
  geom_point(colour = "grey75",
             alpha = 0.25, size = 1) +
  geom_point(data = site_descriptive %>%
               filter(sampling_status == "Sampled both periods"),
             colour = "#4A148C",
             alpha = 0.75, size = 1.3) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Change in standardised precipitation anomaly") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_climate_both)

# save
ggsave(file.path(out_plots, "06_climate_space_sampled_both.png"),
       plot = p_climate_both,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# climate space (high warming and low ppt anomaly)
# 90 and 10th percentiles
sta_high <- quantile(site_descriptive$z_sta, 0.90, na.rm = TRUE)
spa_low <- quantile(site_descriptive$z_spa, 0.10, na.rm = TRUE)

site_hot_dry <- site_descriptive %>%
  mutate(hot_dry = z_sta >= sta_high & z_spa <= spa_low)

hot_dry_summary <- site_hot_dry %>%
  summarise(n_cells = n(),
            n_hot_dry = sum(hot_dry),
            percent_hot_dry = 100 * mean(hot_dry),
            sta_threshold = as.numeric(sta_high),
            spa_threshold = as.numeric(spa_low))
print(hot_dry_summary)
# save
write_csv(hot_dry_summary, file.path(out_tables, "S42_hot_dry_climate_space_summary.csv"))

# plot
p_hot_dry <- ggplot(site_hot_dry,
                    aes(x = z_sta, y = z_spa)) +
  geom_point(colour = "grey65",
             alpha = 0.45, size = 1.2) +
  geom_point(data = site_hot_dry %>% filter(hot_dry),
             colour = "#CC3B73",
             size = 2.3) +
  geom_vline(xintercept = sta_high,
             linetype = "dashed",
             colour = "grey30") +
  geom_hline(yintercept = spa_low,
             linetype = "dashed",
             colour = "grey30") +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Change in standardised precipitation anomaly") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_hot_dry)

# save
ggsave(file.path(out_plots, "07_hot_dry_climate_space.png"),
       plot = p_hot_dry,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# raw apparent non-re-recording
# were species recorded in T1 recorded again in T3 in the same cell

raw_species_period <- myData_10km %>%
  mutate(location = as.character(site),
         species = as.character(taxa),
         time_bin = case_when(
           year %in% 1970:1988 ~ "T1",
           year %in% 2002:2019 ~ "T3",
           TRUE ~ NA_character_)) %>%
  filter(!is.na(time_bin)) %>%
  distinct(location, species, time_bin)

# species recorded in T1
recorded_T1 <- raw_species_period %>%
  filter(time_bin == "T1") %>%
  select(location, species)

# species recorded in T3
recorded_T3 <- raw_species_period %>%
  filter(time_bin == "T3") %>%
  transmute(location, species, recorded_T3 = TRUE)

# compare T1 species against T3 species
# (filter to model cells with raw sampling in both periods)
species_cell_loss <- recorded_T1 %>%
  semi_join(site_descriptive %>%
              filter(sampling_status == "Sampled both periods") %>%
              select(location),
            by = "location") %>%
  left_join(recorded_T3,
            by = c("location", "species")) %>%
  mutate(not_rerecorded_T3 = is.na(recorded_T3))

# collapse species level apparent non re-recording to each cell
cell_raw_loss <- species_cell_loss %>%
  group_by(location) %>%
  summarise(n_species_T1 = n(),
            n_not_rerecorded_T3 = sum(not_rerecorded_T3),
            proportion_not_rerecorded = n_not_rerecorded_T3 / n_species_T1,
            .groups = "drop") %>%
  left_join(site_descriptive %>%
              select(location, z_sta, z_spa, log_record_ratio),
            by = "location")

# checks
stopifnot(nrow(cell_raw_loss) ==
            sum(site_descriptive$sampling_status == "Sampled both periods"),
          all(cell_raw_loss$proportion_not_rerecorded >= 0),
          all(cell_raw_loss$proportion_not_rerecorded <= 1))

raw_loss_summary <- cell_raw_loss %>%
  summarise(n_cells = n(),
            n_species_T1_total = sum(n_species_T1),
            n_not_rerecorded_T3 = sum(n_not_rerecorded_T3),
            proportion_not_rerecorded = sum(n_not_rerecorded_T3) /
              sum(n_species_T1))
print(raw_loss_summary)
# save
write_csv(cell_raw_loss, file.path(out_tables, "S42_raw_apparent_loss_by_cell.csv"))

write_csv(raw_loss_summary, file.path(out_tables, "S42_raw_apparent_loss_summary.csv"))

# distribution of raw apparent non re-recording across cells
p_raw_loss <- ggplot(cell_raw_loss,
                     aes(x = 100 * proportion_not_rerecorded)) +
  geom_histogram(bins = 25,
                 fill = "#CC3B73",
                 colour = "white") +
  theme_classic(base_size = 16) +
  labs(x = "T1 species not re-recorded in T3 (%)",
       y = "Number of cells sampled in both periods") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_raw_loss)

# save
ggsave(file.path(out_plots, "08_raw_apparent_non_rerecording.png"),
       plot = p_raw_loss,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# raw apparent non re-recording across climate space
p_raw_loss_climate <- ggplot(cell_raw_loss,
                             aes(x = z_sta, y = z_spa,
                                 colour = 100 * proportion_not_rerecorded)) +
  geom_point(alpha = 0.75, size = 1.7) +
  scale_colour_viridis_c(option = "plasma",
                         name = "Not re-recorded\nin T3 (%)") +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Change in standardised precipitation anomaly") +
  theme(legend.position = "right",
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_raw_loss_climate)

# save
ggsave(file.path(out_plots, "09_raw_loss_climate_space.png"),
       plot = p_raw_loss_climate,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# frescalo nb size figures
# Frescalo neighbourhood-size descriptive figures
# use previously saved S19 and S20 outputs
# this section can be run separately from the preceding S42 code

# S19 neighbourhood weights (all k sensitivity values)
wt_dir <- file.path(root_dir, "Outputs", "S19_outputs", "tables")

read_weights_k <- function(kk) {
  readr::read_csv(
    file.path(
      wt_dir,
      sprintf(
        "updated_myWeights_10km_k%d_n%d.csv",
        kk, kk / 2
      )
    ),
    show_col_types = FALSE
  ) %>%
    dplyr::mutate(k = kk)
}

weights_k50  <- read_weights_k(50)
weights_k100 <- read_weights_k(100)
weights_k200 <- read_weights_k(200)
weights_k250 <- read_weights_k(250)
weights_k300 <- read_weights_k(300)

# check that weighting values are present
stopifnot("w" %in% names(weights_k50),
          "w" %in% names(weights_k100),
          "w" %in% names(weights_k200),
          "w" %in% names(weights_k250),
          "w" %in% names(weights_k300))

# combine original weight tables
weights_all <- bind_rows(weights_k50,
                         weights_k100,
                         weights_k200,
                         weights_k250,
                         weights_k300)

# summarise weight distributions for each neighbourhood size
weight_summary <- weights_all %>%
  group_by(k) %>%
  summarise(median_weight = median(w, na.rm = TRUE),
            mean_weight = mean(w, na.rm = TRUE),
            cv_weight = sd(w, na.rm = TRUE) / mean(w, na.rm = TRUE),
            .groups = "drop")

print(weight_summary)

write_csv(weight_summary,
          file.path(out_tables, "S42_Frescalo_k_weight_summary.csv"))

# reshape for plotting
weight_summary_long <- weight_summary %>%
  select(k, median_weight, cv_weight) %>%
  pivot_longer(cols = c(median_weight, cv_weight),
               names_to = "metric",
               values_to = "value") %>%
  mutate(metric = recode(metric,
                         median_weight = "Median neighbourhood weight",
                         cv_weight = "Coefficient of variation of weights"))

# neighbourhood-weight plot
p_k_weights <- ggplot(weight_summary_long,
                      aes(x = k, y = value)) +
  geom_line(linewidth = 1.1, colour = "#4A148C") +
  geom_point(size = 2.5, colour = "#4A148C") +
  scale_x_continuous(breaks = c(50, 100, 200, 250, 300)) +
  facet_wrap(~metric, ncol = 1, scales = "free_y") +
  theme_classic(base_size = 16) +
  labs(x = "Number of nearest neighbours (k)",
       y = NULL) +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        strip.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))

print(p_k_weights)

# save
ggsave(file.path(out_plots, "10_Frescalo_k_weights.png"),
       plot = p_k_weights,
       width = 9, height = 8, units = "in",
       dpi = 600, bg = "white")

# Frescalo rank-frequency curves across neighbourhood sizes
# S20 sensitivity frequency tables

scale_dir <- file.path(root_dir, "Outputs", "S20_outputs", "tables")

scaling_table <- readRDS(file.path(scale_dir, "main_scaling.rds"))

read_freq_k <- function(kk) {
  
  # Main analysis uses the updated_freq filename
  # Other k values use the sensitivity filename
  filename <- sprintf(
    "freq_10km_k%d_Phi%.3f_R%.4f.csv",
    kk,
    scaling_table$Phi_auto,
    scaling_table$R_star
  )
  
  # Use the historical sensitivity output where available.
  # Fall back to the main k=200 output only if necessary.
  if (kk == 200 &&
      !file.exists(file.path(scale_dir, filename))) {
    filename <- scaling_table$freq_file
  }
  
  path <- file.path(scale_dir, filename)
  
  if (!file.exists(path)) {
    stop("Missing S20 frequency file: ", path)
  }
  
  readr::read_csv(
    path,
    show_col_types = FALSE
  ) %>%
    dplyr::mutate(k = kk)
}

freq_k50  <- read_freq_k(50)
freq_k100 <- read_freq_k(100)
freq_k200 <- read_freq_k(200)
freq_k250 <- read_freq_k(250)
freq_k300 <- read_freq_k(300)
# check required columns
stopifnot(all(c("rank", "freq_1") %in% names(freq_k50)),
          all(c("rank", "freq_1") %in% names(freq_k100)),
          all(c("rank", "freq_1") %in% names(freq_k200)),
          all(c("rank", "freq_1") %in% names(freq_k250)),
          all(c("rank", "freq_1") %in% names(freq_k300)))

# combine frequency tables
freq_all <- bind_rows(freq_k50, freq_k100, freq_k200, freq_k250, freq_k300)

# median corrected frequency at each species rank
freq_curve_summary <- freq_all %>%
  filter(is.finite(rank), is.finite(freq_1)) %>%
  group_by(k, rank) %>%
  summarise(median_freq_1 = median(freq_1),
            .groups = "drop")

# check whether any median frequencies are zero or negative
sum(freq_curve_summary$median_freq_1 <= 0, na.rm = TRUE)

# positive values only for the log-scale figure
freq_curve_plot <- freq_curve_summary %>%
  filter(median_freq_1 > 0)

# save 
write_csv(freq_curve_summary, file.path(out_tables, "S42_Frescalo_rank_frequency_summary.csv"))

# full rank frequency plot
p_freq_k <- ggplot(freq_curve_plot,
                   aes(x = rank, y = median_freq_1,
                       colour = factor(k))) +
  geom_line(linewidth = 1) +
  scale_y_log10() +
  theme_classic(base_size = 16) +
  labs(x = "Species rank within grid cell",
       y = "Median corrected local frequency",
       colour = "k") +
  theme(legend.position = "right",
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_freq_k)

# save
ggsave(file.path(out_plots, "11_Frescalo_rank_frequency.png"),
       plot = p_freq_k,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")

# zoom in on the first 50 species ranks
p_freq_k_zoom <- p_freq_k +
  coord_cartesian(xlim = c(1, 50)) +
  scale_x_continuous(breaks = seq(0, 50, 5))
print(p_freq_k_zoom)

# save
ggsave(file.path(out_plots, "12_Frescalo_rank_frequency_first50.png"),
       plot = p_freq_k_zoom,
       width = 9, height = 7, units = "in",
       dpi = 600, bg = "white")