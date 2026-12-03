##################################################################################
## INT_S11_frescalo_trends.R
## Estimates frescalo tFactors for each species in a single time bin, 
## based on how frequently they're observed compared to their expected frequency
## from nearby locations
## Uses code from Colin Harrower's github
##################################################################################
source("INT_S6_frescalo_setup.R")

# libraries
library(dplyr)
library(readr)

g <- frescalo_grid$main_grid_km
k <- frescalo_neighbourhood$k_main

if (frescalo_neighbourhood$n_sim_rule == "half_k") {
  n <- as.integer(floor(k / 2))} else {
  n <- frescalo_neighbourhood$n_sim_main}

R_star <- frescalo_scaling$R_star

# function descriptions and define functions 
# These functions are retained as close as possible to the existing Colin
# Harrower Frescalo code
#' Estimate frescalo tFactors for occupancy data based on corrected
#' neighbourhood frequencies
#'
#' @param s_data occupancy dataset. Supplied as a data.frame with the following
#'   named columns; `time`, `location`, `species`. The dataset should contain a
#'   row corresponding to the recording or presence of the specified species at
#'   the specified location during the specified time period.
#' @param freq corrected neighbourhood frequencies returned by `fresc_scaling`.
#'   A data.frame containing the following columns; `location` `species`,
#'   `freq_1`,`rank_` and `benchmark`.
#' @param all_spp character vector containing all species identifiers. The
#'   default `all_spp = unique(s_data)` will determine this from `s_data`. If
#'   running in batches, i.e. in parallel, the list from the full dataset can
#'   instead be supplied overiding this behaviour
#'
#' @return a list with two elements each containing a data.frame. The
#'   first element `trend` cotains a data.frame with the tFactors for each
#'   species. This table is equiavlent to the `trend.out` file produced by the
#'   original fortan frescalo program. The second element `site_time` contains
#'   site x time period recording effort information used to make site/time
#'   period effort adjustments.
#'
#' @description Fits the second part of frescalo analyses which utilises the
#'   corrected neighbourhood frequencies to determine differences in frequency
#'   between the time periods.

fresc_trend = function(s_data, freq, all_spp = unique(s_data)) {
  # Frescalo trend analysis
  # Function to calculate the time scaling factor for each species in a single year bin
  #
  # s_data are the records from a single time period. Each row is a reocrd of a species.
  # The data frame needs at least 3 columns:
  #      location  an identifier for the location of the record
  #      species   an identifier for the species
  #      time      an identifier for the time bin
  #
  # freq is a data frame with the corrected neighbourhood frequencies from a FRESCALO analysis (see the frescalo function).
  # This data frame should have columns:
  #      location  an identifier for the location
  #      species   an identifier for the species
  #      freq_1    the corrected neighbourhood frequency
  #      rank_1    the rank of the corrected neighbourhood frequency
  #      benchmark =1 if this species should be used as a benchmark species
  
  # Check that the input data (s_data) is from a single time bin
  timeBin = unique(s_data$time)
  if (length(timeBin)>1) {
    warning('More than one time bin supplied to trend() function')
  }

  locationList = as.character(unique(freq$location))
  
  # Calculate the proportion of benchmark species in each hectad (for this time bin)
  focal_s = split(s_data, factor(s_data$location, levels=locationList))
  focal_bench = split(freq, factor(freq$location, levels=locationList))
  s_it = mapply(FUN=function(x,y) {sum(x$benchmark[x$species %in% y$species])/sum(x$benchmark)},
                x=focal_bench, y=focal_s, SIMPLIFY=T, USE.NAMES=F)
  s_it[is.na(s_it)] = 1.0E-7 # added by OL Pescott Apr 2024, as apparently sometimes x$benchmark can be zero (and so s_it is NaN)
  # Calculate weights to downweight infrequenctly sampled locations
  # i.e. seeing fewer than 9.95% of the benchmark species (s_it<0.0995)
  w = rep(1, each=length(locationList))
  w[s_it<0.0995] = 10*s_it[s_it<0.0995]+0.005
  # Add site x time period recording effort info to output
  site_time = data.frame(
    location = locationList,
    time = rep(unique(s_data$time), times = length(locationList)),
    s_it = s_it,
    w = w
  )
  
  focal_s2 = split(s_data, factor(s_data$species, levels=all_spp))
  sumP_ijtw =  unlist(lapply(FUN=function(X){sum(w[locationList%in%X$location])}, X=focal_s2), use.names=F)
  
  focal_f = split(freq, factor(freq$species, levels=all_spp))
  sf = lapply(FUN=function(x) {x$freq_1[match(locationList,x$location)]*s_it}, focal_f)
  
  # Calculate Q_ijt. If sf>0.98 Set Q_ijt=-log(1-0.98)=3.912023
  # P_ijt = 1-exp(-Q_ijt x_jt) where x_jt is the time factor for species j at time t
  # and P_ijt is prob of observing species j in hectad i at time t
  Q_ijt = lapply(FUN=function(x){y=-log1p(-x); y[y>3.912023]=3.912023; return(y)}, X=sf)
  
  StDev = x = xSD = rep(NA, times=length(all_spp))   # Vector to contain the time factors
  sptot1 = estvar = rep(0, times=length(all_spp))   # Vector to contain the time factor standard deviations
  for (i in 1:length(all_spp)) {
    # Rescale frequencies by effort for all hectads

    
    # Select a x max that ensures a sign change in min_trend_fun
    if (any(Q_ijt[[i]]>0)) {
      xMax = 5 # Yearsley original

      while(min_trend_fun(xMax, Q_ijt[[i]], w, sumP_ijtw[i])<0) {xMax = xMax+5}
      sol = uniroot(min_trend_fun,interval=c(0,xMax), tol=0.0005, Q_ijt[[i]], w, sumP_ijtw[i])
      x[i] = sol$root
      # Calculate time factor SDs
      estvar[i] = sum((1-exp(-Q_ijt[[i]]*x[i])) * (1-(1-exp(-Q_ijt[[i]]*x[i]))) * w * w)
      sptot1[i] = sumP_ijtw[i] + sqrt(estvar[i])
      xSD[i] = sptot1[i]/(sumP_ijtw[i]+0.0000001)
      while(min_trend_fun(xSD[i], Q_ijt[[i]], w, sptot1[i])<0) {xSD[i]  = xSD[i] + 1}
      # Small value added to xSD[i] to accommodate species with no data in a time bin (stops uniroot failing)
      sol2 = uniroot(min_trend_fun,interval=c(0,xSD[i]+1.0E-10), tol=0.0005, Q_ijt[[i]], w, sptot1[i])
      xSD[i] = sol2$root
      StDev[i] = abs(xSD[i] - x[i])
    }
  }
  df = data.frame(species=all_spp, time=timeBin, tFactor=x, StDev = StDev)
  df = df[order(df$species, df$time),]
  # Reset row.names
  row.names(df) = NULL
  return(list(trend = df, site_time = site_time))
}


min_trend_fun = function(x, Q, w, sumPw) {
  # A function to solve sum_i P_ijt * w_i = sum_i (1-exp(-Q_ijt*x))*w_i in the Frescalo trend analysis Hill (2012)
  # P_ijt = 1-exp(-Q_ijt*x)
  # w_i is a weighting factor to downweight area with low fraction of benchmark species (s_it<0.095)
  # P_ijt = probability of observing species j in region i at time t
  return(sum((1-exp(-Q*x))*w) - sumPw)
}

# time bins 
time_breaks <- frescalo_trends$time_breaks
time_labels <- frescalo_trends$time_labels

# read in the occurrence data 
myData <- readr::read_csv(
  file.path(FrescaloInputPath, sprintf("myData_%dkm.csv", g)),
  show_col_types = FALSE) %>%
  dplyr::rename(location = site, species = taxa, year = year) %>%
  dplyr::mutate(year = as.integer(year),
    time_bin = cut(
      year,
      breaks = time_breaks,
      labels = time_labels,
      right = TRUE),
    time_bin = as.character(time_bin),
    time = time_bin) %>%
  dplyr::filter(!is.na(time_bin))

# Load Frescalo scaling output from S10

freq_file <- list.files(
  FrescaloScalingPath,
  pattern = sprintf("^updated_freq_%dkm_k%d_.*R%.4f\\.csv$", g, k, R_star),
  full.names = TRUE)

if (length(freq_file) > 1) {
  warning("More than one matching frequency file found. Using the first:\n", freq_file[1])}

freq <- readr::read_csv(freq_file[1], show_col_types = FALSE) %>%
  dplyr::mutate(
    location = as.character(location),
    species = as.character(species))

# run fresc_trends for each time bin
all_spp <- unique(myData$species)

trend_outputs <- list()

for (tb in time_labels) {
  
  message("Running fresc_trend for ", tb)
  
  s_data_tb <- myData %>%
    dplyr::filter(time_bin == tb)
  
  trend_outputs[[tb]] <- fresc_trend(
    s_data = s_data_tb,
    freq = freq,
    all_spp = all_spp)
  
  readr::write_csv(
    trend_outputs[[tb]]$trend,
    file.path(FrescaloTrendPath, paste0("tFactor_", tb, ".csv")))
  
  readr::write_csv(
    trend_outputs[[tb]]$site_time,
    file.path(FrescaloTrendPath, paste0("site_time_", tb, ".csv")))}

# species filtering 
species_stats <- myData %>%
dplyr::group_by(species) %>%
  dplyr::summarise(n_time_bins = dplyr::n_distinct(time_bin),
    n_records = dplyr::n(),
    .groups = "drop")

species_filter <- species_stats %>%
  dplyr::filter(n_time_bins >= frescalo_trends$min_time_bins_per_species,
    n_records > frescalo_trends$min_records_per_species)

readr::write_csv(species_stats, file.path(FrescaloTrendPath, "species_stats_full.csv"))

readr::write_csv(species_filter,
  file.path(FrescaloTrendPath,paste0("species_filter_",frescalo_trends$min_time_bins_per_species,"bins_",frescalo_trends$min_records_per_species,"records.csv")))

# Rerun trends using only species that pass the sufficiency filter

filtered_species <- species_filter$species

myData_filtered <- myData %>%
  dplyr::filter(species %in% filtered_species)

freq_filtered <- freq %>%
  dplyr::filter(species %in% filtered_species)

all_spp_filtered <- unique(myData_filtered$species)

trend_outputs_filtered <- list()

for (tb in time_labels) {
  
  message("Running filtered fresc_trend for ", tb)
  
  s_data_tb_filtered <- myData_filtered %>%
    dplyr::filter(time_bin == tb)
  
  trend_outputs_filtered[[tb]] <- fresc_trend(
    s_data = s_data_tb_filtered,
    freq = freq_filtered,
    all_spp = all_spp_filtered)
  
  readr::write_csv(
    trend_outputs_filtered[[tb]]$trend,
    file.path(FrescaloTrendPath, paste0("tFactor_", tb, "_filtered.csv")))
  
  readr::write_csv(
    trend_outputs_filtered[[tb]]$site_time,
    file.path(FrescaloTrendPath, paste0("site_time_", tb, "_filtered.csv")))}

# should return
# trend = table of species + tFactor for that time
# site_time = s_it and w_i for every site in that bin


