################################################################################
## INT_S14_frescalo_predict_occurrence.R
## Predict Frescalo occupancy probabilities
## Uses code from Colin Harrower's github
################################################################################

source("INT_S6_frescalo_setup.R")

# load packages

required_packages <- c(
  "dplyr",
  "readr",
  "tidyr",
  "ggplot2")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)}
  library(pkg, character.only = TRUE)}

dir.create(FrescaloPoccPath, recursive = TRUE, showWarnings = FALSE)
dir.create(FrescaloFigurePath, recursive = TRUE, showWarnings = FALSE)

# set parameters
g <- frescalo_grid$main_grid_km
k <- frescalo_neighbourhood$k_main

if (frescalo_neighbourhood$n_sim_rule == "half_k") {
  n <- as.integer(floor(k / 2))} else {
  n <- frescalo_neighbourhood$n_sim_main}

R_star <- frescalo_scaling$R_star
time_labels <- frescalo_trends$time_labels

if (frescalo_predict_occ$trend_output_type == "filtered") {
  suffix <- "_filtered"} else {
  suffix <- ""}

# define function
#' Predict Species Occupancies across locations and time
#'
#' @param freq the frequency results `data.frame` returned from `frescalo()`
#' @param trend the trend results `data.frame` returned from `frescalo()`
#'
#' @return a data.frame containing the predicted occupancies (`p_occ`) for the
#'   location, species, time combinations
#'
#' @description The outputs from the frescalo model are used to predict
#' occupancies for each species, location, time combination.

predict_occ <- function(freq, trend){
  list_data <- by(
    data = freq, freq[,c("location","species")],
    function(x,trend){
      cur_t = trend[trend$species==x$species,]
      cur_p = (1-(1-x$freq_1)^cur_t$tFactor)
      ret_obj = data.frame(species = x$species, location = x$location, time = cur_t$time, p_occ = cur_p)
      return(ret_obj)
    }, trend = trend, simplify = FALSE)
  # Collapse list
  df = do.call("rbind",list_data)
  # Now return
  return(df)
}

# load frequency output

# The frequency file contains freq_1 (the corrected local frequency for
# each species x location)

# The filename includes phi which may vary if phi is calculated automatically
# so search for the matching grid size, k, and R_star

freq_file <- list.files(
  FrescaloScalingPath,
  pattern = sprintf("^updated_freq_%dkm_k%d_.*R%.4f\\.csv$", g, k, R_star),
  full.names = TRUE)

if (length(freq_file) > 1) {
  warning("More than one matching frequency file found. Using the first:\n", freq_file[1])}

freq_full <- readr::read_csv(
  freq_file[1],
  show_col_types = FALSE) %>%
  dplyr::mutate(
    location = as.character(location),
    species = as.character(species))

message("Using frequency file: ", freq_file[1])

# load (optional) species filter
# The filtered species list is created in the trend script
# It usually contains species that occur in enough time bins and have enough
# records to produce more stable tFactors

if (isTRUE(frescalo_predict_occ$use_species_filter)) {
  
  species_filter_file <- file.path(
    FrescaloTrendPath,
    paste0(
      "species_filter_",
      frescalo_trends$min_time_bins_per_species,
      "bins_",
      frescalo_trends$min_records_per_species,
      "records.csv"))
  
  if (!file.exists(species_filter_file)) {
    stop("Species filter file not found: ", species_filter_file,
         "\nRun the Frescalo trend script first, or set use_species_filter = FALSE.")}
  
  species_filter <- readr::read_csv(
    species_filter_file,
    show_col_types = FALSE)
  
  species_filtered <- species_filter$species
  
  freq_use <- freq_full %>%
    dplyr::filter(species %in% species_filtered) } else {
  
  species_filtered <- unique(freq_full$species)
  freq_use <- freq_full}

# Keep only columns needed by predict_occ() and diagnostics

freq_use <- freq_use %>%
  dplyr::select(location, species, freq_1, rank_1, benchmark)

# load S11 tFactor outputs
# The trend script saves one tFactor file per time bin

# For filtered outputs use tFactor_T1_filtered.csv and for unfiltered outputs
#  use tFactor_T1.csv

trend_list <- list()

for (tb in time_labels) {
  
  trend_file <- file.path(
    FrescaloTrendPath,
    paste0("tFactor_", tb, suffix, ".csv"))
  
  if (!file.exists(trend_file)) {
    stop("Missing tFactor file: ", trend_file,
         "\nRun the Frescalo trend script first.")}
  
  trend_list[[tb]] <- readr::read_csv(
    trend_file,
    show_col_types = FALSE)}

trend_use <- dplyr::bind_rows(trend_list) %>%
  dplyr::mutate(
    species = as.character(species),
    time = as.character(time)) %>%
  dplyr::filter(species %in% species_filtered)

# Save combined tFactors used in this script

readr::write_csv(trend_use,
  file.path(FrescaloPoccPath, paste0("tFactors_combined", suffix, ".csv")))

# predict p_occ

if (isTRUE(frescalo_predict_occ$run_predict_occ)) {
  
  p_occ <- predict_occ(
    freq = freq_use,
    trend = trend_use)
  
  p_occ <- p_occ %>%
    dplyr::mutate(
      grid_km = g,
      k = k,
      n_sim = n,
      trend_output_type = frescalo_predict_occ$trend_output_type)
  
  # simple checks
  
  print(summary(p_occ$p_occ))
  print(range(p_occ$p_occ, na.rm = TRUE))
  print(mean(is.na(p_occ$p_occ)))
  print(any(p_occ$p_occ < -1e-10 | p_occ$p_occ > 1 + 1e-10, na.rm = TRUE))
  
  # save final p_occ output
  
  p_occ_file <- file.path(
    FrescaloPoccPath,
    sprintf("p_occ_%dkm_k%d%s.csv", g, k, suffix))
  
  readr::write_csv(p_occ, p_occ_file)
  
  message("Saved predicted occupancy output to: ", p_occ_file)}

# diagnostics

if (isTRUE(frescalo_predict_occ$make_diagnostics)) {
  
  # basic p_occ summary
  p_occ_summary <- tibble::tibble(
    n_rows = nrow(p_occ),
    n_species = dplyr::n_distinct(p_occ$species),
    n_locations = dplyr::n_distinct(p_occ$location),
    n_time_bins = dplyr::n_distinct(p_occ$time),
    min_p_occ = min(p_occ$p_occ, na.rm = TRUE),
    max_p_occ = max(p_occ$p_occ, na.rm = TRUE),
    mean_p_occ = mean(p_occ$p_occ, na.rm = TRUE),
    median_p_occ = stats::median(p_occ$p_occ, na.rm = TRUE),
    prop_na = mean(is.na(p_occ$p_occ)),
    prop_zero = mean(p_occ$p_occ == 0, na.rm = TRUE),
    any_outside_0_1 = any(p_occ$p_occ < -1e-10 | p_occ$p_occ > 1 + 1e-10, na.rm = TRUE))
  
  readr::write_csv(p_occ_summary,
    file.path(FrescaloPoccPath, sprintf("p_occ_summary_%dkm_k%d%s.csv", g, k, suffix)))}
  