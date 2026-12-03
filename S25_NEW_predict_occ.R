################################################################################
## S22: NEW_predict_occ
## Author: Lucy Holland
## Aim: Using outputs from S20 (freq_1) and S21 (tFactors), predict species
##   occupancies p_occ for each species × location × time bin (T1/T2/T3),
##   following Colin Harrower’s predict_occ vignette.
##   Uses:
##     - S20: updated_freq_10km_k200_Phi0.206_R0.1000.csv
##     - S21: tFactor_T{1,2,3}_filtered.csv
##     - S21: species_filter_2bins_10records.csv (filtered species set)
################################################################################
# libraries
library(dplyr)
library(readr)
library(tidyr)

# directories
root_dir <- getwd()

# inputs
scale_dir <- file.path(root_dir, "Outputs", "S20_outputs", "tables")
trend_dir <- file.path(root_dir, "Outputs", "S21_outputs", "tables")

# outputs
out_dir <- file.path(root_dir, "Outputs", "S25_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

#' Predict Species Occupancies across locations and time
#'
#' @param freq the frequency results `data.frame` returned from `frescalo()`
#' @param trend the trend results `data.frame` returned from `frescalo()`
#'
#' @return a data.frame containing the predicted occupancies (`p_occ`) for the
#'   location, species, time combinations
#' @export
#'
#' @description The outputs from the frescalo model are used to predict
#' occupancies for each species, location, time combination.
#'
#'
#' @examples
#' \dontrun{
#' ## Run frescalo on the included example dataset
#'   fres_res = frescalo(s,d,filter_wts = TRUE)
#'
#' ## Predict occupancies for all species,location,time combinations
#'   p_occ = predict_occ(fres_res$freq, fres_res$trend)
#' }
#'
#'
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

# load freq (S20) and trend (S21), restrict to filtered species

# filtered species list (≥2 bins & >10 records)
species_filter <- read_csv(
  file.path(trend_dir, "species_filter_2bins_10records.csv"),
  show_col_types = FALSE)
species_filtered <- species_filter$species

# S20 frequency output
scaling_table <- readRDS(file.path(scale_dir, "main_scaling.rds"))

freq_full <- readr::read_csv(
  file.path(scale_dir, scaling_table$freq_file),
  show_col_types = FALSE) %>%
  dplyr::mutate(
    location = as.character(location),
    species = as.character(species))

# filter species and keep columns
freq_filtered <- freq_full %>%
  filter(species %in% species_filtered) %>%
  select(location, species, freq_1, rank_1, benchmark)

# load filtered time factors from S21
trend_T1 <- read_csv(file.path(trend_dir, "tFactor_T1_filtered.csv"),
                     show_col_types = FALSE)

trend_T2 <- read_csv(file.path(trend_dir, "tFactor_T2_filtered.csv"),
                     show_col_types = FALSE)

trend_T3 <- read_csv(file.path(trend_dir, "tFactor_T3_filtered.csv"),
                     show_col_types = FALSE)

# species x time with tfactors and stdevs 
trend_filtered <- bind_rows(trend_T1, trend_T2, trend_T3) %>%
  mutate(
    species = as.character(species),
    time    = as.character(time)
  ) %>%
  filter(species %in% species_filtered)

# predict p_occ for all species × locations × time
p_occ <- predict_occ(freq_filtered, trend_filtered)

# basic checks
summary(p_occ$p_occ)
range(p_occ$p_occ, na.rm = TRUE)   # should be 0,1
mean(is.na(p_occ$p_occ))   # proportion of NA (if any)
any(p_occ$p_occ < -1e-10 | p_occ$p_occ > 1 + 1e-10, na.rm = TRUE)

head(p_occ)

# save occupancy probabilities for S26 and S33
write_csv(p_occ, file.path(out_tables, "p_occ_10km_k200_filtered.csv"))

# checks and diagnostics 

# NAs
na_prop <- mean(is.na(p_occ$p_occ))
na_prop

# 0s
n_zero  <- sum(p_occ$p_occ == 0, na.rm = TRUE)
n_zero 
# 588712
# total rows
n_total <- nrow(p_occ)
# proportion of zeros
frac_zero <- n_zero / n_total
c(n_total   = n_total,
  n_zero    = n_zero,
  frac_zero = frac_zero)

# chnage format(species × location × (T1,T2,T3))
p_occ_wide <- p_occ %>%
  tidyr::pivot_wider(
    id_cols     = c(species, location),
    names_from  = time,
    values_from = p_occ)

# summary of p_occ per bin
p_occ_wide %>%
  summarise(
    T1_min = min(T1, na.rm = TRUE),
    T1_max = max(T1, na.rm = TRUE),
    T2_min = min(T2, na.rm = TRUE),
    T2_max = max(T2, na.rm = TRUE),
    T3_min = min(T3, na.rm = TRUE),
    T3_max = max(T3, na.rm = TRUE))

# how often do we have p_occ > 0 in at least one bin and 0 in at least one other?
p_occ_diff <- p_occ_wide %>%
  mutate(
    max_p = pmax(T1, T2, T3, na.rm = TRUE),
    min_p = pmin(T1, T2, T3, na.rm = TRUE),
    any_poccs  = max_p > 0,
    any_zero = min_p == 0)

change <- sum(p_occ_diff$any_poccs & p_occ_diff$any_zero, na.rm = TRUE)
total_rows       <- nrow(p_occ_diff)

c(n_species_loc_combos = total_rows,
  n_with_poccs_and_zero  = change,
  frac_with_poccs_and_zero = change / total_rows)

# chec is any 0 values for p_occ are from freq or only tfactor 
# recall that  p_occ = 1 - (1 - freq_1)^tFactor

trend_all <- bind_rows(
  trend_T1,
  trend_T2,
  trend_T3)

p_inputs <- p_occ %>%
  left_join(
    freq_filtered %>% select(location, species, freq_1),
    by = c("location", "species")
  ) %>%
  left_join(
    trend_all %>% select(species, time, tFactor),
    by = c("species", "time")
  )

zeros <- p_inputs %>% filter(p_occ == 0)

zeros %>%
  summarise(
    n_zero          = n(),
    n_freq_zero     = sum(freq_1 == 0, na.rm = TRUE),
    n_tfactor_zero  = sum(tFactor == 0, na.rm = TRUE),
    n_both_zero     = sum(freq_1 == 0 & tFactor == 0, na.rm = TRUE))
# so all zeroes come from the tfactors 

# proportion of zeroes in each time bin
p_occ %>%
  mutate(
    time_bin = case_when(
      time == 1 ~ "T1",
      time == 2 ~ "T2",
      time == 3 ~ "T3",
      TRUE      ~ as.character(time)) ) %>%
  group_by(time_bin) %>%
  summarise(
    n         = n(),
    prop_zero = mean(p_occ == 0, na.rm = TRUE))