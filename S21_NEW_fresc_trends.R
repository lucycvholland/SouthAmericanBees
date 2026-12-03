###################################################################################
## S21: NEW_fresc_trends
## Author: Lucy Holland 
## Aim: This script, following code by Goury et al. 2025, estimates frescalo tFactors
## for occupancy data based on corrected neighbourhood frequencies. So it
## Estimates time factors (tFactor) for each species in a single time bin, 
## based on how frequently they're observed compared to their expected frequency
## from nearby locations.It adjusts for recording effort and these tFactors are used
## to track species trends over time. This requires objects created in S19 and S20.
## upstream inputs:
##   - S20: updated_freq_10km_k200_Phi_R.csv  (dir: output/frescalo_scaling)
##   - S18.5/S19: myData_10km.csv  (dir: output/frescalo_inputs)
## outputs:
##   - tFactor_T{1,2,3}.csv (dir: output/frescalo_trends)
##   - tFactor_T{1,2,3}_filtered.csv (dir: output/frescalo_trends)
##   - species_stats_full.csv (dir: output/frescalo_trends)
##   - species_filter_2bins_10records.csv (dir: output/frescalo_trends)
##
## Frescalo notes/ decisions 
##   - Uses Colin Harrower’s fresc_trend() and min_trend_fun()
##   - three time bins: T1=1970–1988, T2=1989–2001, T3=2002–2019
##   - species filtered for trends must be in  ≥2 time bins and have >10 records total
####################################################################################
# libraries
library(dplyr)
library(readr)
library(ggplot2)

# directories
root_dir <- getwd()

# inputs
in_dir <- file.path(root_dir, "Outputs", "S11_outputs", "tables")
scale_dir <- file.path(root_dir, "Outputs", "S20_outputs", "tables")
weights_dir <- file.path(root_dir, "Outputs", "S19_outputs", "tables")

# outputs
out_dir <- file.path(root_dir, "Outputs", "S21_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# function descriptions and define functions 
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
#' @export
#'
#' @description Fits the second part of frescalo analyses which utilises the
#'   corrected neighbourhood frequencies to determine differences in frequency
#'   between the time periods.
#'
#' @seealso [frescalo()] for a convenience wrapper function that applies both
#' stages of the frescalo analyses or [fresc_scaling()] for the function to determine
#' rescaling factors and corrected frequencies required by `fresc_trends()`.
#'
#' @examples
#'
#' ### First part of this example is taken from the example for fresc_scaling()
#'
#' ## Extract results for a couple of focal locations from included
#' ## unicorns example dataset
#'
#' # Get subset of 250 locations from this dataset
#'   test_locs = unique(s$location)[1:250]
#'   test_spp = unique(s$species)
#'
#' # Extract data from weights and occ data
#'   test_wts = d[which(d$location1 %in% test_locs),]
#'   test_occ = s[which(s$location %in% test_locs),]
#' # Convert to list of prescence/absence
#'   pa_lt = frescalo:::speciesListFun(test_occ, species = test_spp)
#'
#' ## Now determine rescaling parameter and adjust frequencies using
#' ## using fresc_scaling()
#'
#'  out_freq = fresc_scaling(
#'   test_wts,pa_lt,
#'   all_loc = test_locs,
#'   all_spp = test_spp
#'  )
#'
#'  ## Now determine tFactor for first time period
#'  out_trend = fresc_trend(
#'   test_occ[which(test_occ$time == 1),],
#'   out_freq$freq,
#'   test_spp
#'  )
#'
#'  ## View results
#'  head(out_trend[["trend"]])
#'  head(out_trend[["site_time"]])
#'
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
  #freq <- output$freq
  #sSplit2 = split(s, as.factor(s$time))
  #s_data = sSplit2[[1]]
  #Species 5 in time period has zero TF, check how I cna keep this
  locationList = as.character(unique(freq$location))
  #spList = unique(s_data$species)
  # OLP: use full list of species so that time-period specific zeros are kept
  #spList = unique(s$species) # TODO fix this so that it is not using objects from the  not passed directly to the f
  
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
    # tmp = subset(freq, species==all_spp[s])
    # sf_tmp = tmp$freq_1[match(locationList,tmp$location)]*s_it
    
    # # Calculate Q_ijt
    # # P_ijt = 1-exp(-Q_ijt x_jt) where x_jt is the time factor for species j at time t
    # # and P_ijt is prob of observing species j in hectad i at time t
    # Q_ijt = rep(-log(1-0.98), each=length(locationList))
    # Q_ijt[sf[[s]]<0.98] = -log(1-sf[[s]][sf[[s]]<0.98])
    
    # Select a x max that ensures a sign change in min_trend_fun
    if (any(Q_ijt[[i]]>0)) {
      xMax = 5 # Yearsley original
      #xMax = 1
      while(min_trend_fun(xMax, Q_ijt[[i]], w, sumP_ijtw[i])<0) {xMax = xMax+5}
      sol = uniroot(min_trend_fun,interval=c(0,xMax), tol=0.0005, Q_ijt[[i]], w, sumP_ijtw[i])
      x[i] = sol$root
      #x = sol$root
      #i = 52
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

# load in frequency output (from S20)
scaling_table <- readRDS(file.path(scale_dir, "main_scaling.rds"))

freq <- readr::read_csv(file.path(scale_dir, scaling_table$freq_file),show_col_types = FALSE)
# should be updated_freq_10km_k200_Phi0.206_R0.1000.csv

# load the occurrence table and assign time bins 
myData <- read_csv(
  file.path(in_dir, "myData_10km.csv"),
  show_col_types = FALSE
) %>%
  rename(location = site, species = taxa, year = year) %>%
  mutate(
    year = as.integer(year),
    time_bin = cut(
      year,
      breaks = c(1969, 1988, 2001, 2019),
      labels = c("T1", "T2", "T3"),
      right = TRUE
    ),
    time_bin = as.character(time_bin),
    time     = time_bin            # fresc_trend expects a 'time' column
  ) %>%
  filter(!is.na(time_bin))
# verify that the corrected Frescalo occurrence dataset is used
stopifnot(nrow(myData) == 132017,
          dplyr::n_distinct(myData$species) == 1060,
          !any(myData$species == "Apis mellifera"))

# build dataframes
s_T1 <- myData %>% filter(time_bin == "T1")
s_T2 <- myData %>% filter(time_bin == "T2")
s_T3 <- myData %>% filter(time_bin == "T3")

# prepare spp
all_spp <- unique(myData$species)

# run fresc_trend separately for each time bin
trend_T1 <- fresc_trend(s_data = s_T1, freq = freq, all_spp = all_spp)
trend_T2 <- fresc_trend(s_data = s_T2, freq = freq, all_spp = all_spp)
trend_T3 <- fresc_trend(s_data = s_T3, freq = freq, all_spp = all_spp)
# should return
# trend = table of species + tFactor for that time
# site_time = s_it and w_i for every site in that bin

# save outputs
write_csv(trend_T1$trend, file.path(out_tables, "tFactor_T1.csv"))
write_csv(trend_T2$trend, file.path(out_tables, "tFactor_T2.csv"))
write_csv(trend_T3$trend, file.path(out_tables, "tFactor_T3.csv"))


# checks
summary(trend_T1$trend$tFactor)
summary(trend_T2$trend$tFactor)
summary(trend_T3$trend$tFactor)

# check zeroes 
sum(trend_T1$trend$tFactor == 0) / nrow(trend_T1$trend)
sum(trend_T2$trend$tFactor == 0) / nrow(trend_T2$trend)
sum(trend_T3$trend$tFactor == 0) / nrow(trend_T3$trend)

# plot the distributions
# combine tfactor tables
trend_all <- bind_rows(
  trend_T1$trend %>% mutate(time_bin = "T1"),
  trend_T2$trend %>% mutate(time_bin = "T2"),
  trend_T3$trend %>% mutate(time_bin = "T3"))

# remove NA, zero tFactors for plotting log10 
trend_nonzero <- trend_all %>%
  filter(is.finite(tFactor), tFactor > 0)

# log10 histogram
ggplot(trend_nonzero, aes(x = log10(tFactor))) +
  geom_histogram(bins = 50) +
  facet_wrap(~ time_bin, scales = "free_y") +
  labs(
    x = "log10(tFactor)",
    y = "Species count",
    title = "Distribution of tFactors by time bin (log10 scale)"
  ) +
  theme_classic()

# boxplot
ggplot(trend_nonzero, aes(x = time_bin, y = tFactor)) +
  geom_boxplot() +
  scale_y_log10() +
  labs(x = "Time bin", y = "tFactor (log10)",
       title = "tFactor distribution by time bin") +
  theme_classic()

# which species are producing huge tfactors?
# identofy the top 1% tFactors in each bin and look at species
# threshold per time bin: 99th percentile of tFactor
high_tf <- trend_all %>%
  filter(is.finite(tFactor)) %>%
  group_by(time_bin) %>%
  mutate(thresh_99 = quantile(tFactor, 0.99, na.rm = TRUE)) %>%
  ungroup() %>%
  filter(tFactor >= thresh_99)

high_tf %>%
  arrange(desc(tFactor)) %>%
  head(30)

# per bin record counts
occ_spp_bin <- myData %>%
  group_by(time_bin, species) %>%
  summarise(
    n_records = n(),
    n_sites   = n_distinct(location),
    .groups   = "drop")

high_tf_counts <- high_tf %>%
  left_join(occ_spp_bin, by = c("time_bin", "species"))

high_tf_counts %>%
  arrange(desc(tFactor)) %>%
  select(time_bin, species, tFactor, n_records, n_sites) %>%
  head(30) %>%
  print(n= 30)

# investigtaing potential taxonomic changes driving extreme tfactors
# ie species with unbalanced tfactors
tf_wide <- trend_all %>%
  select(species, time_bin, tFactor) %>%
  tidyr::pivot_wider(names_from = time_bin, values_from = tFactor,
                     names_prefix = "t_")

# species with extreme differences between time bins 
taxon_investigation <- tf_wide %>%
  filter(
    (is.na(t_T1) | t_T1 == 0) & (t_T2 > 100 | t_T3 > 100) |
      (t_T1 > 100 & (is.na(t_T2) | t_T2 == 0) & (is.na(t_T3) | t_T3 == 0)))

taxon_investigation %>% head(50) %>% print(n = 30)

myData %>%
  filter(species %in% taxon_investigation$species[1:30]) %>%
  count(species, time_bin) %>%
  arrange(species, time_bin) %>%
  print(n = 30)

# tFactor vs number of records of species
trend_counts <- trend_all %>%
  left_join(occ_spp_bin, by = c("time_bin", "species"))

ggplot(trend_counts, aes(x = n_records, y = tFactor)) +
  geom_point(alpha = 0.3) +
  scale_x_log10() +
  scale_y_log10() +
  facet_wrap(~ time_bin) +
  labs(
    x = "Number of records per species (log10)",
    y = "tFactor (log10)",
    title = "tFactor vs records per species"
  ) +
  theme_classic()

# data sufficiency filtering for species with few records and sampling in only one bin
# eg 

species_stats <- myData %>%
  group_by(species) %>%
  summarise(
    n_time_bins = n_distinct(time_bin),  # in how many bins does it occur?
    n_records   = n(),                   # total number of records
    .groups     = "drop")

head(species_stats)

# simple example filter
species_filter <- species_stats %>%
  filter(n_time_bins >= 2, n_records > 10)

nrow(species_stats)  # total number of species
nrow(species_filter)   # species that pass the filter

# with this filter, we have retained the 530 species (50% of the fauna) that occurred in at least two of three time periods and had more than 10 records total, representing 95.5% of all records

# save the full species list stats table
write_csv(species_stats,file.path(out_tables, "species_stats_full.csv"))

# filtered list (≥2 bins and >10 records)
write_csv(species_filter,file.path(out_tables, "species_filter_2bins_10records.csv"))

# vector of species to retain
filtered_species <- species_filter$species

# now restrict freq and occurrence data to "good" filtered species set
# build reduced freq and reduced myData

freq_filtered <- freq %>% 
  filter(species %in% filtered_species)

myData_filtered <- myData %>%
  filter(species %in% filtered_species)

# Recreate the per-bin datasets for trend fitting
s_T1_filtered <- myData_filtered %>% filter(time_bin == "T1")
s_T2_filtered <- myData_filtered %>% filter(time_bin == "T2")
s_T3_filtered <- myData_filtered %>% filter(time_bin == "T3")

# updated species list for trend function
all_spp_filtered <- unique(myData_filtered$species)

# re-run the fresc_trend() for each time bin on filtered species
trend_T1_filtered <- fresc_trend(s_data = s_T1_filtered, freq = freq_filtered, all_spp = all_spp_filtered)
trend_T2_filtered <- fresc_trend(s_data = s_T2_filtered, freq = freq_filtered, all_spp = all_spp_filtered)
trend_T3_filtered <- fresc_trend(s_data = s_T3_filtered, freq = freq_filtered, all_spp = all_spp_filtered)

# save
write_csv(trend_T1_filtered$trend, file.path(out_tables, "tFactor_T1_filtered.csv"))
write_csv(trend_T2_filtered$trend, file.path(out_tables, "tFactor_T2_filtered.csv"))
write_csv(trend_T3_filtered$trend, file.path(out_tables, "tFactor_T3_filtered.csv"))

# check
summary(trend_T1_filtered$trend$tFactor)
summary(trend_T2_filtered$trend$tFactor)
summary(trend_T3_filtered$trend$tFactor)

# how many zeros?
mean(trend_T1_filtered$trend$tFactor == 0, na.rm = TRUE)
mean(trend_T2_filtered$trend$tFactor == 0, na.rm = TRUE)
mean(trend_T3_filtered$trend$tFactor == 0, na.rm = TRUE)

# checking a final taxonomic issue
# Bombus pauloensis was previously called Bombus atratus, so let's make sure this name change isn't imapciting the dataset

bp_ba <- myData %>%
  filter(species %in% c("Bombus pauloensis", "Bombus atratus"))

bp_ba %>%
  count(species, time_bin) %>%
  arrange(species, time_bin)
# bombus atratus does not appear
