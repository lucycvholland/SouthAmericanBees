#### S39: Sensitivity analyses -climate extremes
# this script:
# 1. excludes grid cells with STA > 2 and refit the main model
# 2. predict across the full STA range using the restricted model
# 3. replace mean temperature anomaly (STA) with maximum temperature anomaly (Tmax)
# 4. exclude grid cells with Tmax > 3 and refit the Tmax model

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

out_dir <- file.path(root_dir, "Outputs", "S39_outputs")

out_models <- file.path(out_dir, "models")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_models, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# load final main model and data
model_dir <- file.path(root_dir, "Outputs", "S34_outputs", "models")
s33_dir <- file.path(root_dir, "Outputs", "S33_outputs", "tables")

b_main <- readRDS(file.path(model_dir, "01_main_2214.rds"))

site_model_sampling <- readRDS(
  file.path(s33_dir, "site_model_sampling_2214.rds")) %>%
  dplyr::mutate(location = as.character(location),
    BIOME_group = factor(BIOME_group))

main_columns <- c("mean_delta_p", "z_sta", "z_spa",
                  "z_drought", "log_record_ratio", "BIOME_group")

stopifnot(isTRUE(all.equal(
  b_main$data[, main_columns],
  site_model_sampling[, main_columns],
  tolerance = 1e-8,
  check.attributes = FALSE)))

# check all climate predictors are finite
stopifnot(
  all(is.finite(site_model_sampling$z_sta)),
  all(is.finite(site_model_sampling$z_tmax)),
  all(is.finite(site_model_sampling$z_spa)),
  all(is.finite(site_model_sampling$z_drought))
)

# temperature correlations
print(cor(site_model_sampling$z_sta, site_model_sampling$z_tmax, use = "complete.obs"))
# ranges
print(summary(site_model_sampling$z_sta))
print(summary(site_model_sampling$z_tmax))

# sensitivity: remove grid cells with STA > 2
# see if the interaction is driven by extremes
site_model_sta_le2 <- site_model_sampling %>% filter(z_sta <= 2)
# check numbers
cat("Original model cells:", nrow(site_model_sampling), "\n")
cat("Cells retained with STA <= 2:", nrow(site_model_sta_le2), "\n")
cat("Cells removed:", nrow(site_model_sampling) - nrow(site_model_sta_le2), "\n")

print(range(site_model_sta_le2$z_sta, na.rm = TRUE))
# save
saveRDS(site_model_sta_le2, file.path(out_dir, "site_model_sta_le2.rds"))

# model with STA <= 2
b_sta_le2 <- brm(
  mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_sta_le2,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "01_sta_le2"),
  file_refit = "on_change")
summary(b_sta_le2)

# save
writeLines(capture.output(summary(b_sta_le2)), file.path(out_tables, "01_sta_le2_summary.txt"))

# sensitivity: Tmax instead of STA
# (same formula but z_tmax replaces z_sta)
b_tmax <- brm(
  mean_delta_p ~
    poly(z_tmax, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_tmax, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_sampling,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "02_tmax_full"),
  file_refit = "on_change")
summary(b_tmax)
# save
writeLines(capture.output(summary(b_tmax)), file.path(out_tables, "02_tmax_full_summary.txt"))

# sensitivity: remove grid cells with Tmax > 3
# same Tmax formula but excludes its extreme upper tail
site_model_tmax_le3 <- site_model_sampling %>% filter(z_tmax <= 3)
# check numbers
cat("Cells retained with Tmax <= 3:", nrow(site_model_tmax_le3), "\n")
cat("Cells removed:", nrow(site_model_sampling) - nrow(site_model_tmax_le3), "\n")
print(range(site_model_tmax_le3$z_tmax, na.rm = TRUE))
# save
saveRDS(site_model_tmax_le3, file.path(out_dir, "site_model_tmax_le3.rds"))

# model with Tmax <= 3
b_tmax_le3 <- brm(
  mean_delta_p ~
    poly(z_tmax, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_tmax, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_tmax_le3,
  family = student(),
  iter = 15000,
  warmup = 7500,
  chains = 4,
  cores = 4,
  control = list(
    adapt_delta = 0.999,
    max_treedepth = 15),
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "03_tmax_le3"),
  file_refit = "on_change")
summary(b_tmax_le3)

# save
writeLines(capture.output(summary(b_tmax_le3)), file.path(out_tables, "03_tmax_le3_summary.txt"))

# look at dataset sizes for reporting
dataset_summary <- tibble(analysis = c("Main STA", "STA <= 2", "Full Tmax", "Tmax <= 3"),
  n_cells = c(nrow(site_model_sampling),
              nrow(site_model_sta_le2),
              nrow(site_model_sampling),
              nrow(site_model_tmax_le3)),
  n_removed = c(0,nrow(site_model_sampling) - nrow(site_model_sta_le2),0,nrow(site_model_sampling) - nrow(site_model_tmax_le3)))
print(dataset_summary)

# save
write_csv(dataset_summary, file.path(out_tables, "S39_dataset_summary.csv"))

# model convergence checks
diag_sta_le2 <- posterior::summarise_draws(posterior::as_draws_df(b_sta_le2))
nuts_sta_le2 <- brms::nuts_params(b_sta_le2)

diag_tmax <- posterior::summarise_draws(posterior::as_draws_df(b_tmax))
nuts_tmax <- brms::nuts_params(b_tmax)

diag_tmax_le3 <- posterior::summarise_draws(posterior::as_draws_df(b_tmax_le3))
nuts_tmax_le3 <- brms::nuts_params(b_tmax_le3)

convergence_summary <- tibble(
  model = c("STA <= 2", "Full Tmax", "Tmax <= 3"),
  max_rhat = c(
    max(diag_sta_le2$rhat, na.rm = TRUE),
    max(diag_tmax$rhat, na.rm = TRUE),
    max(diag_tmax_le3$rhat, na.rm = TRUE)),
  min_bulk_ess = c(
    min(diag_sta_le2$ess_bulk, na.rm = TRUE),
    min(diag_tmax$ess_bulk, na.rm = TRUE),
    min(diag_tmax_le3$ess_bulk, na.rm = TRUE)),
  min_tail_ess = c(
    min(diag_sta_le2$ess_tail, na.rm = TRUE),
    min(diag_tmax$ess_tail, na.rm = TRUE),
    min(diag_tmax_le3$ess_tail, na.rm = TRUE)),
  n_divergences = c(
    sum(nuts_sta_le2$Value[nuts_sta_le2$Parameter == "divergent__"] == 1),
    sum(nuts_tmax$Value[nuts_tmax$Parameter == "divergent__"] == 1),
    sum(nuts_tmax_le3$Value[nuts_tmax_le3$Parameter == "divergent__"] == 1)))
print(convergence_summary)

# save table
write_csv(convergence_summary, file.path(out_tables, "S39_convergence_summary.csv"))

# LOO comparison between STA and Tmax models
loo_sta <- loo(b_main)
loo_tmax <- loo(b_tmax)
print(loo_compare(loo_sta, loo_tmax))

# save
writeLines(capture.output(print(loo_compare(loo_sta, loo_tmax))), file.path(out_tables, "S39_LOO_STA_vs_Tmax.txt"))

# plots
# colours
precip_cols <- c("High precipitation anomaly" = "#4A148C",
  "Median precipitation anomaly" = "#CC3B73",
  "Low precipitation anomaly" = "#E8B46A")

precip_levels <- c("High precipitation anomaly",
                   "Median precipitation anomaly",
                   "Low precipitation anomaly")

# ppt levels
z_spa_values <- quantile(site_model_sampling$z_spa, probs = c(0.10, 0.50, 0.90), na.rm = TRUE)

# refernece values for drought/sampling/biome
z_drought_median <- median(site_model_sampling$z_drought, na.rm = TRUE)
log_record_ratio_median <- median(site_model_sampling$log_record_ratio, na.rm = TRUE)
biome_reference <- site_model_sampling$BIOME_group[1]

# predictor ranges
sta_limits <- range(site_model_sampling$z_sta, na.rm = TRUE)
tmax_limits_95 <- quantile(site_model_sampling$z_tmax, probs = c(0.025, 0.975), na.rm = TRUE)

# STA restricted model (use solid lines within the retained range)
newdata_sta_le2 <- expand.grid(
  z_sta = seq(sta_limits[1], max(site_model_sta_le2$z_sta), length.out = 150),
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

pred_sta_le2 <- posterior_epred(b_sta_le2, newdata = newdata_sta_le2, re_formula = NA, ndraws = 2000)

plot_sta_le2 <- newdata_sta_le2 %>%
  mutate(estimate_pp = 100 * apply(pred_sta_le2, 2, median),
         lower_pp = 100 * apply(pred_sta_le2, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_sta_le2, 2, quantile, 0.835))

p_sta_le2 <- ggplot(plot_sta_le2,
                    aes(x = z_sta, y = estimate_pp,
                        colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_vline(xintercept = 2, linetype = "dashed",
             linewidth = 0.6, colour = "grey40") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_model_sta_le2, aes(x = z_sta),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = c(sta_limits[1], 2)) +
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
print(p_sta_le2)

# save
ggsave(file.path(out_plots, "01_sta_le2_interaction.png"),
       plot = p_sta_le2, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_sta_le2, file.path(out_tables, "01_sta_le2_interaction_predictions.csv"))

# full observed STA range with dashed extrapolation from STA = 2
newdata_sta_extrapolated <- bind_rows(
  expand.grid(
    z_sta = seq(sta_limits[1], 2, length.out = 120),
    z_spa = as.numeric(z_spa_values)) %>%
    as_tibble() %>%
    mutate(prediction_region = "Retained range"),
  
  expand.grid(
    z_sta = seq(2, sta_limits[2], length.out = 120),
    z_spa = as.numeric(z_spa_values)) %>%
    as_tibble() %>%
    mutate(prediction_region = "Extrapolated range")) %>%
  mutate(z_drought = z_drought_median,
         log_record_ratio = log_record_ratio_median,
         BIOME_group = biome_reference,
         precipitation_context = case_when(
           z_spa == as.numeric(z_spa_values[1]) ~ "Low precipitation anomaly",
           z_spa == as.numeric(z_spa_values[2]) ~ "Median precipitation anomaly",
           z_spa == as.numeric(z_spa_values[3]) ~ "High precipitation anomaly"),
         precipitation_context = factor(precipitation_context,
                                        levels = precip_levels),
         prediction_region = factor(prediction_region,
                                    levels = c("Retained range", "Extrapolated range")))

pred_sta_extrapolated <- posterior_epred(b_sta_le2,newdata = newdata_sta_extrapolated, re_formula = NA, ndraws = 2000)

plot_sta_extrapolated <- newdata_sta_extrapolated %>%
  mutate(estimate_pp = 100 * apply(pred_sta_extrapolated, 2, median),
         lower_pp = 100 * apply(pred_sta_extrapolated, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_sta_extrapolated, 2, quantile, 0.835))

p_sta_extrapolated <- ggplot(plot_sta_extrapolated,
                             aes(x = z_sta, y = estimate_pp,
                                 colour = precipitation_context, fill = precipitation_context,
                                 group = interaction(precipitation_context, prediction_region))) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(aes(linetype = prediction_region),
            linewidth = 1.4) +
  geom_vline(xintercept = 2, linetype = "dashed",
             linewidth = 0.8, colour = "grey40") +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  scale_linetype_manual(values = c(
    "Retained range" = "solid",
    "Extrapolated range" = "dashed"),
    guide = "none") +
  geom_rug(data = site_model_sta_le2, aes(x = z_sta),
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
print(p_sta_extrapolated)

# save
ggsave(file.path(out_plots, "02_sta_le2_dashed_extrapolation.png"),
       plot = p_sta_extrapolated, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_sta_extrapolated, file.path(out_tables, "02_sta_le2_dashed_predictions.csv"))

# Tmax
# central 95% of observed Tmax values (has extremes of 17 because of low baseline variation)
newdata_tmax <- expand.grid(
  z_tmax = seq(tmax_limits_95[1], tmax_limits_95[2],
               length.out = 150),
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

pred_tmax <- posterior_epred(b_tmax, newdata = newdata_tmax, re_formula = NA, ndraws = 2000)

plot_tmax <- newdata_tmax %>%
  mutate(estimate_pp = 100 * apply(pred_tmax, 2, median),
         lower_pp = 100 * apply(pred_tmax, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmax, 2, quantile, 0.835))

p_tmax <- ggplot(plot_tmax,
                 aes(x = z_tmax, y = estimate_pp,
                     colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_model_sampling, aes(x = z_tmax),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = as.numeric(tmax_limits_95)) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised maximum temperature anomaly",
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
print(p_tmax)

# save
ggsave(file.path(out_plots, "03_tmax_central95_interaction.png"),
       plot = p_tmax, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_tmax, file.path(out_tables, "03_tmax_central95_predictions.csv"))

# Tmax restricted model (so only values within the fitting range)
# upper limit is 3
tmax_min <- min(site_model_tmax_le3$z_tmax, na.rm = TRUE)

newdata_tmax_le3 <- expand.grid(
  z_tmax = seq(tmax_min, max(site_model_tmax_le3$z_tmax, na.rm = TRUE),length.out = 150),   # predict only over the temperature range in the model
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

pred_tmax_le3 <- posterior_epred(b_tmax_le3, newdata = newdata_tmax_le3, re_formula = NA, ndraws = 2000)

plot_tmax_le3 <- newdata_tmax_le3 %>%
  mutate(estimate_pp = 100 * apply(pred_tmax_le3, 2, median),
         lower_pp = 100 * apply(pred_tmax_le3, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmax_le3, 2, quantile, 0.835))

p_tmax_le3 <- ggplot(plot_tmax_le3,
                     aes(x = z_tmax, y = estimate_pp,
                         colour = precipitation_context, fill = precipitation_context)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_vline(xintercept = 3, linetype = "dashed",
             linewidth = 0.6, colour = "grey40") +
  scale_colour_manual(values = precip_cols) +
  scale_fill_manual(values = precip_cols) +
  geom_rug(data = site_model_tmax_le3, aes(x = z_tmax),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = c(tmax_min, 3)) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised maximum temperature anomaly",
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
print(p_tmax_le3)

# save
ggsave(file.path(out_plots, "04_tmax_le3_interaction.png"),
       plot = p_tmax_le3, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_tmax_le3, file.path(out_tables, "04_tmax_le3_predictions.csv"))

# dry month figres
# dry month prediction grid
drought_limits <- range(site_model_sampling$z_drought, na.rm = TRUE)

newdata_sta_drought <- tibble(
  z_drought = seq(drought_limits[1], drought_limits[2], length.out = 150),
  z_sta = median(site_model_sampling$z_sta, na.rm = TRUE),
  z_spa = median(site_model_sampling$z_spa, na.rm = TRUE),
  log_record_ratio = log_record_ratio_median,
  BIOME_group = biome_reference)

# dry month effect from STA <= 2 model
pred_sta_drought <- posterior_epred(b_sta_le2, newdata = newdata_sta_drought, re_formula = NA, ndraws = 2000)

plot_sta_drought <- newdata_sta_drought %>%
  mutate(estimate_pp = 100 * apply(pred_sta_drought, 2, median),
         lower_pp = 100 * apply(pred_sta_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_sta_drought, 2, quantile, 0.835))

p_sta_drought <- ggplot(plot_sta_drought,
                        aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_model_sta_le2, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_sta_drought)

# save
ggsave(file.path(out_plots, "01_sta_le2_drought.png"),
       plot = p_sta_drought, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_sta_drought, file.path(out_tables, "01_sta_le2_drought_predictions.csv"))

# Tmax dry month prediction grid
newdata_tmax_drought <- tibble(
  z_drought = seq(drought_limits[1], drought_limits[2], length.out = 150),
  z_tmax = median(site_model_sampling$z_tmax, na.rm = TRUE),
  z_spa = median(site_model_sampling$z_spa, na.rm = TRUE),
  log_record_ratio = log_record_ratio_median,
  BIOME_group = biome_reference)

# dry-month effect from full Tmax model
pred_tmax_drought <- posterior_epred(b_tmax, newdata = newdata_tmax_drought, re_formula = NA, ndraws = 2000)

plot_tmax_drought <- newdata_tmax_drought %>%
  mutate(estimate_pp = 100 * apply(pred_tmax_drought, 2, median),
         lower_pp = 100 * apply(pred_tmax_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmax_drought, 2, quantile, 0.835))

p_tmax_drought <- ggplot(plot_tmax_drought,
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
print(p_tmax_drought)

# save
ggsave(file.path(out_plots, "03_tmax_drought.png"),
       plot = p_tmax_drought, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_tmax_drought, file.path(out_tables, "03_tmax_drought_predictions.csv"))

# dry month effect from Tmax <= 3 model
pred_tmax_le3_drought <- posterior_epred(b_tmax_le3,  newdata = newdata_tmax_drought, re_formula = NA, ndraws = 2000)

plot_tmax_le3_drought <- newdata_tmax_drought %>%
  mutate(estimate_pp = 100 * apply(pred_tmax_le3_drought, 2, median),
         lower_pp = 100 * apply(pred_tmax_le3_drought, 2, quantile, 0.165),
         upper_pp = 100 * apply(pred_tmax_le3_drought, 2, quantile, 0.835))

p_tmax_le3_drought <- ggplot(plot_tmax_le3_drought,
                             aes(x = z_drought, y = estimate_pp)) +
  geom_ribbon(aes(ymin = lower_pp, ymax = upper_pp),
              fill = "#E8B46A", alpha = 0.22, colour = NA) +
  geom_line(colour = "#E8B46A", linewidth = 1.4) +
  geom_hline(yintercept = 0, linetype = "dotted",
             linewidth = 0.8, colour = "grey30") +
  geom_rug(data = site_model_tmax_le3, aes(x = z_drought),
           inherit.aes = FALSE, sides = "b", alpha = 0.15) +
  coord_cartesian(xlim = drought_limits) +
  theme_classic(base_size = 16) +
  labs(x = "Change in standardised dry-month anomaly",
       y = "Predicted mean occupancy change\n(percentage points)") +
  theme(axis.title = element_text(size = 18),
        axis.text = element_text(size = 15),
        panel.border = element_rect(
          colour = "black", fill = NA, linewidth = 0.6))
print(p_tmax_le3_drought)

# save
ggsave(file.path(out_plots, "04_tmax_le3_drought.png"),
       plot = p_tmax_le3_drought, width = 10, height = 7,
       units = "in", dpi = 600, bg = "white")

write_csv(plot_tmax_le3_drought, file.path(out_tables, "04_tmax_le3_drought_predictions.csv"))