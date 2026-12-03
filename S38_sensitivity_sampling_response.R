## S38: Sensitivity analyses - sampling and response
# testing models with:
# 1. same species recorded in the same cell in both T1 and T3
# 2. exclude the largest 1% of absolute mean occupancy changes
# 3. exclude cells with only one species contributing
# 4. exclude cells with four or fewer species contributing
# 5. remove the fitted sampling-only trend (a two-stage diagnostic)
# 6. gaussian rather than student t response distribution

# packages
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

out_dir <- file.path(root_dir, "Outputs", "S38_outputs")
out_models <- file.path(out_dir, "models")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_models, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# load final models and data
# load final models and data

model_dir <- file.path(root_dir, "Outputs", "S34_outputs", "models")
s33_dir <- file.path(root_dir, "Outputs", "S33_outputs", "tables")
s11_dir <- file.path(root_dir, "Outputs", "S11_outputs", "tables")

# S34 models
b_main <- readRDS(file.path(model_dir, "01_main_2214.rds"))

b_sampling <- readRDS(file.path(model_dir, "02_sampling_only_2214.rds"))

# S33 modelling datasets
site_model_sampling <- readRDS(
  file.path(s33_dir, "site_model_sampling_2214.rds")) %>%
  dplyr::mutate(
    location = as.character(location),
    BIOME_group = factor(BIOME_group))

modelling_data2 <- readRDS(file.path(s33_dir, "modelling_data2_biomegroup.rds")) %>%
  dplyr::mutate(location = as.character(location),
    species = as.character(species))

# S11 occurrence records 
myData_10km <- readr::read_csv(file.path(s11_dir, "myData_10km.csv"),
  show_col_types = FALSE)

# same recording-effort and climate predictors as S33
site_covars <- site_model_sampling %>%
  select(location,
         z_sta,
         z_spa,
         z_drought,
         log_record_ratio,
         BIOME_group)

# sensitivity: same species recorded in T1 and T3 within the same cell
# (stricter than requiring any raw records in both periods per cell)
species_cell_effort <- myData_10km %>%
  mutate(location = as.character(site),
         species = as.character(taxa),
         time_bin = case_when(year %in% 1970:1988 ~ "T1",
                              year %in% 2002:2019 ~ "T3",
                              TRUE ~ NA_character_)) %>%
  filter(!is.na(time_bin)) %>%
  group_by(species, location, time_bin) %>%
  summarise(n_records = n(),
            .groups = "drop") %>%
  pivot_wider(names_from = time_bin,
              values_from = n_records,
              values_fill = 0) %>%
  mutate(sampled_species_both = T1 > 0 & T3 > 0)

print(species_cell_effort %>%summarise(n_species_cell_pairs = n(),
                  n_sampled_species_both = sum(sampled_species_both),
                  n_cells_with_sampled_species_both = n_distinct(location[sampled_species_both])))
# keep only species x cell combinations where the same species was recorded in the raw occurrence data in both T1 and T3
valid_species_sampled_both <- modelling_data2 %>%
  semi_join(species_cell_effort %>%
              filter(sampled_species_both) %>%
              select(species, location),
            by = c("species", "location")) %>%
  semi_join(site_covars, by = "location") # restrict to cells in the final S33 model dataset
# recalculate the mean occupancy change for each retained grid cell
# ( so only sp recorded in both periods contribute to this mean)
site_model_sampled_both <- valid_species_sampled_both %>%
  group_by(location) %>%
  summarise(mean_delta_p = mean(delta_p),
            n_modelled_species = n_distinct(species),
            .groups = "drop") %>%
  inner_join(site_covars, by = "location") %>%  # add the original climate and sampling predictors
  filter(is.finite(mean_delta_p))
# check how much data remains after these filters
cat("Same-species sampled-both cells:", nrow(site_model_sampled_both), "\n")
cat("Same-species sampled-both species x cell rows:", nrow(valid_species_sampled_both), "\n")

saveRDS(site_model_sampled_both,file.path(out_dir, "site_model_sampled_both.rds"))

# model
b_sampled_both <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_sampled_both,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "01_same_species_sampled_both"),
  file_refit = "on_change")
summary(b_sampled_both)
# save
writeLines(capture.output(summary(b_sampled_both)),file.path(out_tables, "01_sampled_both_summary.txt"))

# sensitivity: grid cells sampled in both T1 and T3
# requires any raw species record in each period
# (the same species does not need to be recorded in both periods)
cell_effort <- myData_10km %>%
  mutate(location = as.character(site),
         time_bin = case_when(
           year %in% 1970:1988 ~ "T1",
           year %in% 2002:2019 ~ "T3",
           TRUE ~ NA_character_)) %>%
  filter(!is.na(time_bin)) %>%
  group_by(location, time_bin) %>%
  summarise(n_records_any = n(),
            .groups = "drop") %>%
  pivot_wider(names_from = time_bin,
              values_from = n_records_any,
              values_fill = 0) %>%
  mutate(sampled_both = T1 > 0 & T3 > 0)

# restrict the final model dataset to cells sampled in both periods
site_model_cells_both <- site_model_sampling %>%
  semi_join(cell_effort %>% filter(sampled_both) %>%
              select(location),
            by = "location")
# check
cat("Cells sampled in both periods:", nrow(site_model_cells_both), "\n") # 228
# ceck biomes
print(site_model_cells_both %>%count(BIOME_group))

# save
saveRDS(site_model_cells_both,file.path(out_dir, "site_model_cells_both.rds"))

# model
b_cells_both <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_cells_both,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "07_cells_sampled_both"),
  file_refit = "on_change")

summary(b_cells_both)

# save
writeLines(capture.output(summary(b_cells_both)),file.path(out_tables, "07_cells_sampled_both_summary.txt"))

# sensitivity: remove top 1% of absolute cell mean occupancy changes
occ_abs_cutoff <- quantile(abs(site_model_sampling$mean_delta_p), 0.99, na.rm = TRUE)
print(occ_abs_cutoff)

site_model_no_occ_extremes <- site_model_sampling %>%
  filter(abs(mean_delta_p) <= occ_abs_cutoff)

cat("Cells after excluding extreme occupancy changes:", nrow(site_model_no_occ_extremes), "\n")
# save
saveRDS(site_model_no_occ_extremes,file.path(out_dir, "site_model_no_occ_extremes.rds"))
# run model
b_no_occ_extremes <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_no_occ_extremes,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "02_no_extreme_occupancy"),
  file_refit = "on_change")
summary(b_no_occ_extremes)
# save
writeLines(capture.output(summary(b_no_occ_extremes)), file.path(out_tables, "02_no_extreme_occupancy_summary.txt"))

# sensitivity: exclude cells with only one modelled species
site_model_sp1 <- site_model_sampling %>% filter(n_modelled_species > 1)
saveRDS(site_model_sp1,file.path(out_dir, "site_model_sp1.rds"))
# run model
b_sp1 <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_sp1,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "03_more_than_one_species"),
  file_refit = "on_change")

summary(b_sp1)
writeLines(capture.output(summary(b_sp1)), file.path(out_tables, "03_more_than_one_species_summary.txt"))

# sensitivity: exclude cells with four or fewer modelled species
site_model_sp4 <- site_model_sampling %>%
  filter(n_modelled_species > 4)
cat("Cells with more than four modelled species:", nrow(site_model_sp4), "\n")
saveRDS(site_model_sp4, file.path(out_dir, "site_model_sp4.rds"))
# model
b_sp4 <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_sp4,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "04_more_than_four_species"),
  file_refit = "on_change")
summary(b_sp4)
# save
writeLines(capture.output(summary(b_sp4)),file.path(out_tables, "04_more_than_four_species_summary.txt"))

# sensitivity: remove fitted sampling-only trend from the response
# requires 02_sampling_only_2214.rds from S34

sampling_columns <- c("mean_delta_p", "log_record_ratio", "BIOME_group")

site_model_detrended <- site_model_sampling %>%
  mutate(resid_sampling = mean_delta_p -
           fitted(b_sampling, re_formula = NA)[, "Estimate"])
# save
saveRDS(site_model_detrended,file.path(out_dir, "site_model_detrended.rds"))
# fit model
b_detrended <- brm(
  resid_sampling ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    (1 | BIOME_group),
  data = site_model_detrended,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "05_sampling_detrended"),
  file_refit = "on_change")
summary(b_detrended)
# save
writeLines(capture.output(summary(b_detrended)), file.path(out_tables, "05_sampling_detrended_summary.txt"))

# sensitivity: gaussian instead of student likelihood
# fit model
b_gaussian <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_sampling,
  family = gaussian(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "06_gaussian_response"),
  file_refit = "on_change")
summary(b_gaussian)
# save
writeLines(capture.output(summary(b_gaussian)), file.path(out_tables, "06_gaussian_response_summary.txt"))

# model convergence checks
diag_sampled_both <- posterior::summarise_draws(posterior::as_draws_df(b_sampled_both))
nuts_sampled_both <- brms::nuts_params(b_sampled_both)

diag_cells_both <- posterior::summarise_draws(posterior::as_draws_df(b_cells_both))
nuts_cells_both <- brms::nuts_params(b_cells_both)

diag_no_occ_extremes <- posterior::summarise_draws(posterior::as_draws_df(b_no_occ_extremes))
nuts_no_occ_extremes <- brms::nuts_params(b_no_occ_extremes)

diag_sp1 <- posterior::summarise_draws(posterior::as_draws_df(b_sp1))
nuts_sp1 <- brms::nuts_params(b_sp1)

diag_sp4 <- posterior::summarise_draws(posterior::as_draws_df(b_sp4))
nuts_sp4 <- brms::nuts_params(b_sp4)

diag_detrended <- posterior::summarise_draws(posterior::as_draws_df(b_detrended))
nuts_detrended <- brms::nuts_params(b_detrended)

diag_gaussian <- posterior::summarise_draws(posterior::as_draws_df(b_gaussian))
nuts_gaussian <- brms::nuts_params(b_gaussian)
# summarise
convergence_summary <- tibble(
  model = c("Same species sampled both","Cells sampled in both periods", "No extreme occupancy",
            "More than one species", "More than four species", "Sampling detrended",
            "Gaussian"),
  max_rhat = c(max(diag_sampled_both$rhat, na.rm = TRUE),
    max(diag_cells_both$rhat, na.rm = TRUE),
    max(diag_no_occ_extremes$rhat, na.rm = TRUE),
    max(diag_sp1$rhat, na.rm = TRUE),
    max(diag_sp4$rhat, na.rm = TRUE),
    max(diag_detrended$rhat, na.rm = TRUE),
    max(diag_gaussian$rhat, na.rm = TRUE)),
  min_bulk_ess = c(min(diag_sampled_both$ess_bulk, na.rm = TRUE),
    min(diag_cells_both$ess_bulk, na.rm = TRUE),
    min(diag_no_occ_extremes$ess_bulk, na.rm = TRUE),
    min(diag_sp1$ess_bulk, na.rm = TRUE),
    min(diag_sp4$ess_bulk, na.rm = TRUE),
    min(diag_detrended$ess_bulk, na.rm = TRUE),
    min(diag_gaussian$ess_bulk, na.rm = TRUE)),
  min_tail_ess = c(min(diag_sampled_both$ess_tail, na.rm = TRUE),
    min(diag_cells_both$ess_tail, na.rm = TRUE),
    min(diag_no_occ_extremes$ess_tail, na.rm = TRUE),
    min(diag_sp1$ess_tail, na.rm = TRUE),
    min(diag_sp4$ess_tail, na.rm = TRUE),
    min(diag_detrended$ess_tail, na.rm = TRUE),
    min(diag_gaussian$ess_tail, na.rm = TRUE)),
  n_divergences = c(sum(nuts_sampled_both$Value[nuts_sampled_both$Parameter == "divergent__"] == 1),
    sum(nuts_cells_both$Value[nuts_cells_both$Parameter == "divergent__"] == 1),
    sum(nuts_no_occ_extremes$Value[nuts_no_occ_extremes$Parameter == "divergent__"] == 1),
    sum(nuts_sp1$Value[nuts_sp1$Parameter == "divergent__"] == 1),
    sum(nuts_sp4$Value[nuts_sp4$Parameter == "divergent__"] == 1),
    sum(nuts_detrended$Value[nuts_detrended$Parameter == "divergent__"] == 1),
    sum(nuts_gaussian$Value[nuts_gaussian$Parameter == "divergent__"] == 1)))

print(convergence_summary)
# save table
write_csv(convergence_summary, file.path(out_tables, "S38_convergence_summary.csv"))

# check gaussian posterior predictive values outside possible occupancy change range (-1 to +1)
pp_gaussian <- posterior_predict(b_gaussian, ndraws = 100)
gaussian_predictive_check <- tibble(
  n_draws = nrow(pp_gaussian),
  fraction_outside_minus1_plus1 = mean(pp_gaussian < -1 | pp_gaussian > 1),
  minimum_prediction = min(pp_gaussian),
  maximum_prediction = max(pp_gaussian))

print(gaussian_predictive_check)
# save
write_csv(gaussian_predictive_check, file.path(out_tables, "S38_gaussian_predictive_bounds.csv"))

# interaction plots
precip_cols <- c(
  "High precipitation anomaly" = "#4A148C",
  "Median precipitation anomaly" = "#CC3B73",
  "Low precipitation anomaly" = "#E8B46A")

precip_levels <- c("High precipitation anomaly",
                   "Median precipitation anomaly",
                   "Low precipitation anomaly")

sta_limits <- range(site_model_sampling$z_sta, na.rm = TRUE)
drought_limits <- range(site_model_sampling$z_drought, na.rm = TRUE)
z_spa_values <- quantile(site_model_sampling$z_spa, probs = c(0.10, 0.50, 0.90), na.rm = TRUE)

newdata_interaction <- expand.grid(
  z_sta = seq(sta_limits[1], sta_limits[2], length.out = 150),
  z_spa = as.numeric(z_spa_values)) %>%
  as_tibble() %>%
  mutate(z_drought = median(site_model_sampling$z_drought, na.rm = TRUE),
         log_record_ratio = median(site_model_sampling$log_record_ratio, na.rm = TRUE),
         BIOME_group = site_model_sampling$BIOME_group[1],
         precipitation_context = case_when(
           z_spa == as.numeric(z_spa_values[1]) ~ "Low precipitation anomaly",
           z_spa == as.numeric(z_spa_values[2]) ~ "Median precipitation anomaly",
           z_spa == as.numeric(z_spa_values[3]) ~ "High precipitation anomaly"),
         precipitation_context = factor(precipitation_context,
                                        levels = precip_levels))

newdata_drought <- tibble(
  z_drought = seq(drought_limits[1], drought_limits[2], length.out = 150),
  z_sta = median(site_model_sampling$z_sta, na.rm = TRUE),
  z_spa = median(site_model_sampling$z_spa, na.rm = TRUE),
  log_record_ratio = median(site_model_sampling$log_record_ratio, na.rm = TRUE),
  BIOME_group = site_model_sampling$BIOME_group[1])

# same species sampled both plots predict across the full main range.
# (so outside that models retained STA/drought range these are extrapolations)
print(range(site_model_sampled_both$z_sta))
print(range(site_model_sampled_both$z_drought))

# temp x ppt interaction for sampled both
pred_sampled_both_int <- posterior_epred(b_sampled_both, newdata = newdata_interaction, re_formula = NA, ndraws = 2000)

plot_sampled_both_int <- newdata_interaction %>%
  mutate(estimate_pp = 100 * apply(pred_sampled_both_int, 2, median),
         lower_pp = 100 * apply(pred_sampled_both_int, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_sampled_both_int, 2, quantile, 0.835))

p_sampled_both_int <- ggplot(plot_sampled_both_int,
                             aes(x = z_sta, y = estimate_pp,
                                 colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_model_sampled_both, aes(x = z_sta),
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
print(p_sampled_both_int)
# save
ggsave(file.path(out_plots, "01_sampled_both_interaction.png"),
       plot = p_sampled_both_int, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_sampled_both_int, file.path(out_tables, "01_sampled_both_interaction_predictions.csv"))

# dry-month effect for sampled both
pred_sampled_both_drought <- posterior_epred(b_sampled_both, newdata = newdata_drought, re_formula = NA, ndraws = 2000)

plot_sampled_both_drought <- newdata_drought %>%
  mutate(estimate_pp = 100 * apply(pred_sampled_both_drought, 2, median),
         lower_pp = 100 * apply(pred_sampled_both_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_sampled_both_drought, 2, quantile, 0.835))

p_sampled_both_drought <- ggplot(plot_sampled_both_drought,
                                 aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_model_sampled_both, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_sampled_both_drought)
# save
ggsave(file.path(out_plots, "01_sampled_both_drought.png"),
       plot = p_sampled_both_drought, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_sampled_both_drought, file.path(out_tables, "01_sampled_both_drought_predictions.csv"))

# temp x ppt interaction for cells sampled in both periods
pred_cells_both_int <- posterior_epred(b_cells_both,newdata = newdata_interaction, re_formula = NA, ndraws = 2000)

plot_cells_both_int <- newdata_interaction %>%
  mutate(estimate_pp = 100 * apply(pred_cells_both_int, 2, median),
         lower_pp = 100 * apply(pred_cells_both_int, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_cells_both_int, 2, quantile, 0.835))

p_cells_both_int <- ggplot(plot_cells_both_int, aes(x = z_sta, y = estimate_pp,
                               colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_model_cells_both, aes(x = z_sta),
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

print(p_cells_both_int)

# save
ggsave(file.path(out_plots, "07_cells_sampled_both_interaction.png"),
       plot = p_cells_both_int, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_cells_both_int, file.path(out_tables, "07_cells_sampled_both_interaction_predictions.csv"))

# dry-month effect for cells sampled in both periods
pred_cells_both_drought <- posterior_epred(b_cells_both, newdata = newdata_drought, re_formula = NA, ndraws = 2000)

plot_cells_both_drought <- newdata_drought %>%
  mutate(estimate_pp = 100 * apply(pred_cells_both_drought, 2, median),
         lower_pp = 100 * apply(pred_cells_both_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_cells_both_drought, 2, quantile, 0.835))

p_cells_both_drought <- ggplot(plot_cells_both_drought,
                               aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_model_cells_both, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))

print(p_cells_both_drought)

# save
ggsave(file.path(out_plots, "07_cells_sampled_both_drought.png"),
       plot = p_cells_both_drought, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_cells_both_drought,
          file.path(out_tables, "07_cells_sampled_both_drought_predictions.csv"))

# temp x ppt interaction for no extreme occupancy changes
pred_no_occ_int <- posterior_epred(b_no_occ_extremes,
                                   newdata = newdata_interaction, re_formula = NA, ndraws = 2000)

plot_no_occ_int <- newdata_interaction %>%
  mutate(estimate_pp = 100 * apply(pred_no_occ_int, 2, median),
         lower_pp = 100 * apply(pred_no_occ_int, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_no_occ_int, 2, quantile, 0.835))

p_no_occ_int <- ggplot(plot_no_occ_int,
                       aes(x = z_sta, y = estimate_pp,
                           colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_model_no_occ_extremes, aes(x = z_sta),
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
print(p_no_occ_int)
# save
ggsave(file.path(out_plots, "02_no_extreme_occupancy_interaction.png"),
       plot = p_no_occ_int, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_no_occ_int, file.path(out_tables, "02_no_extreme_occupancy_interaction_predictions.csv"))

# dry-month effect for no extreme occupancy changes
pred_no_occ_drought <- posterior_epred(b_no_occ_extremes,
                                       newdata = newdata_drought, re_formula = NA, ndraws = 2000)

plot_no_occ_drought <- newdata_drought %>%
  mutate(estimate_pp = 100 * apply(pred_no_occ_drought, 2, median),
         lower_pp = 100 * apply(pred_no_occ_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_no_occ_drought, 2, quantile, 0.835))

p_no_occ_drought <- ggplot(plot_no_occ_drought,
                           aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_model_no_occ_extremes, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_no_occ_drought)
# save
ggsave(file.path(out_plots, "02_no_extreme_occupancy_drought.png"),
       plot = p_no_occ_drought, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_no_occ_drought, file.path(out_tables, "02_no_extreme_occupancy_drought_predictions.csv"))

# tempx ppt interaction for model with grid cells with more than one species contributing to the mean
pred_sp1_int <- posterior_epred(b_sp1,newdata = newdata_interaction, re_formula = NA, ndraws = 2000)

plot_sp1_int <- newdata_interaction %>%
  mutate(estimate_pp = 100 * apply(pred_sp1_int, 2, median),
         lower_pp = 100 * apply(pred_sp1_int, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_sp1_int, 2, quantile, 0.835))

p_sp1_int <- ggplot(plot_sp1_int,
                    aes(x = z_sta, y = estimate_pp,
                        colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_model_sp1, aes(x = z_sta),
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

print(p_sp1_int)
ggsave(file.path(out_plots, "03_more_than_one_species_interaction.png"),
       plot = p_sp1_int, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_sp1_int, file.path(out_tables, "03_more_than_one_species_interaction_predictions.csv"))

# dry-month effect for more than one species
pred_sp1_drought <- posterior_epred(b_sp1, newdata = newdata_drought, re_formula = NA, ndraws = 2000)

plot_sp1_drought <- newdata_drought %>%
  mutate(estimate_pp = 100 * apply(pred_sp1_drought, 2, median),
         lower_pp = 100 * apply(pred_sp1_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_sp1_drought, 2, quantile, 0.835))

p_sp1_drought <- ggplot(plot_sp1_drought,
                        aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_model_sp1, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_sp1_drought)
# save
ggsave(file.path(out_plots, "03_more_than_one_species_drought.png"),
       plot = p_sp1_drought, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_sp1_drought, file.path(out_tables, "03_more_than_one_species_drought_predictions.csv"))

# tmp x ppt interaction for cells with more than four species contributing to the mean
pred_sp4_int <- posterior_epred(b_sp4,newdata = newdata_interaction, re_formula = NA, ndraws = 2000)

plot_sp4_int <- newdata_interaction %>%
  mutate(estimate_pp = 100 * apply(pred_sp4_int, 2, median),
         lower_pp = 100 * apply(pred_sp4_int, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_sp4_int, 2, quantile, 0.835))

p_sp4_int <- ggplot(plot_sp4_int,
                    aes(x = z_sta, y = estimate_pp,
                        colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_model_sp4, aes(x = z_sta),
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
print(p_sp4_int)
# save
ggsave(file.path(out_plots, "04_more_than_four_species_interaction.png"),
       plot = p_sp4_int, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_sp4_int,file.path(out_tables, "04_more_than_four_species_interaction_predictions.csv"))

# dry-month effect for more than four species
pred_sp4_drought <- posterior_epred(b_sp4,newdata = newdata_drought, re_formula = NA, ndraws = 2000)

plot_sp4_drought <- newdata_drought %>%
  mutate(estimate_pp = 100 * apply(pred_sp4_drought, 2, median),
         lower_pp = 100 * apply(pred_sp4_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_sp4_drought, 2, quantile, 0.835))

p_sp4_drought <- ggplot(plot_sp4_drought,
                        aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_model_sp4, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_sp4_drought)
# save
ggsave(file.path(out_plots, "04_more_than_four_species_drought.png"),
       plot = p_sp4_drought, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_sp4_drought, file.path(out_tables, "04_more_than_four_species_drought_predictions.csv"))

# tmp x ppt interaction for the detrended response
pred_detrended_int <- posterior_epred(b_detrended, newdata = newdata_interaction, re_formula = NA, ndraws = 2000)

plot_detrended_int <- newdata_interaction %>%
  mutate(estimate_pp = 100 * apply(pred_detrended_int, 2, median),
         lower_pp = 100 * apply(pred_detrended_int, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_detrended_int, 2, quantile, 0.835))

p_detrended_int <- ggplot(plot_detrended_int,aes(x = z_sta, y = estimate_pp,
                              colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_model_detrended, aes(x = z_sta),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = sta_limits) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised temperature anomaly",
       y = "Predicted sampling-detrended occupancy change\n(percentage points)",
       colour = "Change in\nprecipitation anomaly",
       fill = "Change in\nprecipitation anomaly") +
  theme(legend.position = "right",
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_detrended_int)
# save
ggsave(file.path(out_plots, "05_sampling_detrended_interaction.png"),
       plot = p_detrended_int, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_detrended_int, file.path(out_tables, "05_sampling_detrended_interaction_predictions.csv"))

# dry-month effect for detrended
pred_detrended_drought <- posterior_epred(b_detrended, newdata = newdata_drought, re_formula = NA, ndraws = 2000)

plot_detrended_drought <- newdata_drought %>%
  mutate(estimate_pp = 100 * apply(pred_detrended_drought, 2, median),
         lower_pp = 100 * apply(pred_detrended_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_detrended_drought, 2, quantile, 0.835))

p_detrended_drought <- ggplot(plot_detrended_drought,
                              aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_model_detrended, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted sampling-detrended occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_detrended_drought)
# save
ggsave(file.path(out_plots, "05_sampling_detrended_drought.png"),
       plot = p_detrended_drought, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_detrended_drought, file.path(out_tables, "05_sampling_detrended_drought_predictions.csv"))

# tmp x ppt interaction for the model with a gaussian distribution
pred_gaussian_int <- posterior_epred(b_gaussian, newdata = newdata_interaction, re_formula = NA, ndraws = 2000)

plot_gaussian_int <- newdata_interaction %>%
  mutate(estimate_pp = 100 * apply(pred_gaussian_int, 2, median),
         lower_pp = 100 * apply(pred_gaussian_int, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_gaussian_int, 2, quantile, 0.835))

p_gaussian_int <- ggplot(plot_gaussian_int,
                         aes(x = z_sta, y = estimate_pp,
                             colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_model_sampling, aes(x = z_sta),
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
print(p_gaussian_int)
# save
ggsave(file.path(out_plots, "06_gaussian_interaction.png"),
       plot = p_gaussian_int, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_gaussian_int, file.path(out_tables, "06_gaussian_interaction_predictions.csv"))

# dry-month effect for the model with a gaussian distribution
pred_gaussian_drought <- posterior_epred(b_gaussian, newdata = newdata_drought, re_formula = NA, ndraws = 2000)

plot_gaussian_drought <- newdata_drought %>%
  mutate(estimate_pp = 100 * apply(pred_gaussian_drought, 2, median),
         lower_pp = 100 * apply(pred_gaussian_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_gaussian_drought, 2, quantile, 0.835))

p_gaussian_drought <- ggplot(plot_gaussian_drought,
                             aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_model_sampling, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_gaussian_drought)
# save
ggsave(file.path(out_plots, "06_gaussian_drought.png"),
       plot = p_gaussian_drought, width = 10, height = 7, units = "in",
       dpi = 600, bg = "white")
write_csv(plot_gaussian_drought, file.path(out_tables, "06_gaussian_drought_predictions.csv"))