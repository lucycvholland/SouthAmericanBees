#### S34: fit main and comparison Bayesian models

# Input files
# site_model_sampling_2214.rds (created by S33)

# Output files
# 01_main_2214.rds
# 02_sampling_only_2214.rds
# 03_additive_2214.rds
# model summary files

# packages
library(dplyr)
library(brms)

# output folder and directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

out_dir <- file.path(root_dir, "Outputs", "S34_outputs")
out_models <- file.path(out_dir, "models")
out_tables <- file.path(out_dir, "tables")

dir.create(out_models, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)

# load final modelling dataset
site_model_sampling <- readRDS(file.path(root_dir, "Outputs", "S33_outputs","tables", "site_model_sampling_2214.rds"))

site_model_sampling <- site_model_sampling %>%
  mutate(BIOME_group = factor(BIOME_group))


# model settings
iter <- 15000
warmup <- 7500
chains <- 4
cores <- 4
control <- list(adapt_delta = 0.999, max_treedepth = 15)

# main model
# climate predictors, STAxSPA interaction and recording effort
b_main <- brm(
  formula = mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(z_sta, 2):poly(z_spa, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_sampling,
  family = student(),
  iter = iter,
  warmup = warmup,
  chains = chains,
  cores = cores,
  control = control,
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "01_main_2214"),
  file_refit = "on_change") # this allows us to rerun S34 and reuse saved model fits

# save summary
writeLines(capture.output(summary(b_main)), file.path(out_tables, "01_main_summary.txt"))

# run a sampling only model

# recording effort without climate predictors
b_sampling <- brm(
  formula = mean_delta_p ~
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_sampling,
  family = student(),
  iter = iter,
  warmup = warmup,
  chains = chains,
  cores = cores,
  control = control,
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "02_sampling_only_2214"),
  file_refit = "on_change")

# save
writeLines(capture.output(summary(b_sampling)), file.path(out_tables, "02_sampling_only_summary.txt"))

# additive climate model
# climate predictors and recording effort but without the STAxSPA interaction
b_additive <- brm(
  formula = mean_delta_p ~
    poly(z_sta, 2) +
    poly(z_spa, 2) +
    poly(z_drought, 2) +
    poly(log_record_ratio, 3) +
    (1 | BIOME_group),
  data = site_model_sampling,
  family = student(),
  iter = iter,
  warmup = warmup,
  chains = chains,
  cores = cores,
  control = control,
  save_pars = save_pars(all = TRUE),
  file = file.path(out_models, "03_additive_2214"),
  file_refit = "on_change")
# save
writeLines(capture.output(summary(b_additive)),file.path(out_tables, "03_additive_summary.txt"))