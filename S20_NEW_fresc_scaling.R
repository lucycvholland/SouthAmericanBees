################################################################################
## S20_NEW_fresc_scaling.R 
## (an update from aprevious S20 version which included incorrect scaling)
## This script:
##   1) Computes Φ_auto (98.5th percentile of phi (HIll(2012)))
##   2) Runs Frescalo scaling with Φ_auto and R* = 0.1
##   3) Write location-level and species-level outputs
##   4) k sensitivity analyses- including rank–frequency (rf) curves
## upstream inputs:
##   - S19: updated_myWeights_10km_k_n.csv  (dir: output/frescalo_weights)
##   - S18.5/S19: myData_10km.csv  (dir: output/frescalo_inputs)
## outputs:
##   - S21: updated_freq_10km_k200_Phi_R.csv(dir: output/frescalo_scaling)
##
## Frescalo notes/decisions:
##   - Follows Colin Harrower’s fresc_scaling() + freq_min_f().
##   - Phi is not fixed at 0.74- instead Phi_auto is the 98.5th percentile
##     of phi_i(1) across focal locations (Hill 2012)
##   - Benchmark rank proportion set to R_star = 0.1 (top 10% of species)
##   - filter_wts = TRUE (only locations present in occupancy data)
##   - missing_data = 2 (neighbourhood locations with no data treated as all-zero)
################################################################################
# libraries 
library(dplyr)
library(readr)
library(ggplot2)

# directories
root_dir <- getwd()

# inputs
in_dir <- file.path(root_dir, "Outputs", "S11_outputs", "tables")
wt_dir <- file.path(root_dir, "Outputs", "S19_outputs", "tables")

# outputs
out_dir <- file.path(root_dir, "Outputs", "S20_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# Parameters
g <- 10      # 10 km
k <- 200
n <- 100     # n = k/2
R_star <- 0.1     # R* (benchmark rank proportion)
phi_q  <- 0.985   # 98.5th percentile

# define functions and information
#' Determine Frequency Scaling Factor Based on Local Occupancy
#'
#' @param neigh_wts neighbourhoods weighs data. A data.frame with the following
#'   named columns `location1`, `location2`, `w` containing 1) location
#'   identifier for the focal location of the neighbourhood, 2) location
#'   identifiers for locations in the neighbourhood for the current focal
#'   location, 3) weighting values specifying the similarity between the focal
#'   location and the specific location within it's neighbourhood.
#' @param spp_pa list specifying presence or absence of species at each
#'   location. The list should correspond to `all_loc` where the ith element of
#'   `spp_pa` list is the presence/absence data for ith location in `all_loc`.
#'   Each element of `spp_pa` should contain a vector of 0 or 1 values of length
#'   = `length(all_spp)` where 0 represents absence and 1 presence of that given
#'   species in the given location. The order of the presence and absence data
#'   should match the order of species in `all_spp`
#' @param all_loc Vector containing all unique locations in the occupancy data.
#'   The order should match the order of locations in `spp_pa`.
#' @param all_spp vector containing all unique taxa or species names in the
#'   occupancy data. The order should match the order of species presence and
#'   absence data in `spp_pa`.
#' @param Phi The target neighbourhood frequency. The default is `Phi = 0.74`.
#' @param R_star The benchmarking species rank proportion. The default `R_star =
#'   0.2703` means that after correction for recording effort the top 27% of
#'   species are used as benchmarks.
#' @param filter_wts Logical value determining whether neigh_wts should be
#'   filtered to only use neighbourhood info for locations in the occupancy
#'   data. The default `filter_wts = FALSE` will attempt to determine statistics
#'   for every focal location in `neigh_wts` while `TRUE` will exclude any focal
#'   locations in `neigh_wts` that are not appear in the occupancy data.
#' @param missing_data action to take when locations in neighbourhoods are
#'   missing from the occupancy dataset. The default `missing_data = 2` assumes
#'   that all species are absent or not recorded from the missing locations,
#'   which . The alternative `missing_data = 1` will exclude any neighbourhoods
#'   that contain locations missing from the occupancy data.
#'
#' @return A list comprised of two elements each containing a data.frame. The
#'   first element `locs` contains location metrics while the the second `freq`
#'   contains the original and re-scaled species frequencies. These two outputs
#'   are equivalent to `samples.txt` and `frequencies.out` output files produced
#'   by Mark Hill's original frescalo fortran program.
#'
#'   The data.frame in `locs` has a row for each location in `spp_pa` with the
#'   following columns: \item{location}{the location name(s) or identifier(s)}
#'   \item{nSpecies}{the total number of species or taxa observed}
#'   \item{phi_in}{the `phi_i`, i.e. local frequency-weighted mean frequency,
#'   for the local neighbourhood for the given location}
#'   \item{alpha}{the
#'   rescaling factor used to adjust the resepective neighbourhood `phi` so that
#'   it matches the target `phi` specied in the `Phi` argument to the function}
#'   \item{phi_out}{the final `phi` after rescaling, which should match the
#'   value supplied to the input argument `Phi `}
#'   \item{spnum_in}{}
#'   \item{iter}{the number of iterations required to determine the scaling
#'   factor `alpha` required}
#'
#'   The data.frame in `freq` has rows for each location taxa combination with
#'   the following columns: \item{location}{the location name(s) or
#'   identifier(s)} \item{species}{the species/taxa name(s) or identifier(s)}
#'   \item{pres}{logical determining prescence (`1`) or absence (`0`) of the
#'   species/taxa at that location}
#'   \item{freq}{the localisied frequency for that species & neighbourhood
#'   before rescaling}
#'   \item{freq_1}{the local frequency for that species &
#'   neighbourhood after rescaling}
#'   \item{rank}{the original frequency rank} \item{rank_1}{the frequency rank
#'   after rescaling}
#'   \item{benchmark}{indicates whether the species was a benchmark
#'   species for the local neighbourhood (`1` = benchmark species/taxa)}
#'
#' @export
#'
#' @importFrom foreach foreach
#' @importFrom foreach %dopar%
#' @importFrom foreach %do%
#'
#' @description Determines and applies frequency scaling factors in order to
#'   attempt to correct for variation in recording effort in a biological
#'   records dataset.
#'
#' @seealso [frescalo()] for a convenience wrapper function that applies both
#' stages of the frescalo analyses or [fresc_trends()] for the function to determine
#' time factors for a given time period using the outputs of `fresc_scaling()`.
#'
#' @examples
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
#' ## View outputs
#'   head(out_freq[["locs"]])
#'   head(out_freq[["freq"]])
#'
#'
#'
speciesListFun = function(spList, species){
  # A function that returns the presences and absences of species per region
  # spList should be a data frame with columns location, species and time
  
  # Create list of all locations
  locationList = unique(spList$location)
  
  # Initialize output list
  out = lapply(c(1:length(locationList)), function(i) {i})
  
  for (i in 1:length(locationList)) {
    spListSub = subset(spList, location==locationList[i])
    out[[i]] = as.integer(species %in% spListSub$species)
  }
  return(out)
}

fresc_scaling = function(neigh_wts, spp_pa, all_loc, all_spp, Phi=0.74, R_star=0.2703, filter_wts = FALSE, missing_data = 2){
  # Determine all unique focal locations in neigh_wts and filter to locations in spp_pa if necessary
  foc_locs = unique(neigh_wts$location1)
  n_foc = length(foc_locs)
  # Determine how many of these are not in the occupancy data
  nd_inds = foc_locs[which(!foc_locs %in% all_loc)]
  n_nd = length(nd_inds)
  # If filter_wts TRUE the reduce neigh_wts to only rows where location1 is in all_loc
  if(filter_wts){
    neigh_wts = neigh_wts[which(neigh_wts$location1 %in% all_loc),]
    # Redetermine foc_locs and n_foc after removal
    foc_locs = unique(neigh_wts$location1)
    n_foc = length(foc_locs)
  } else {
    if(n_nd > 10 & (n_nd/n_foc) >= 0.5)
      warning(paste0("A large proportion of focal locations in 'neigh_wts' are not present in 'spp_pa'\n"))
  }
  # Cleanup
  rm(nd_inds, n_nd)
  
  # Calculate no. of spp for each focal location
  nSpecies = sapply(spp_pa[match(foc_locs,all_loc,nomatch=length(all_loc)+1)], FUN=sum, simplify=T) # CH length(all_loc)+1 for nomatch so now if foc_loc not in all_loc then nSpecies = 0 should be returned (though due to filtering of weights dataset I don't think this should ever actually happen)
  # Create data.frame to hold output location summary statistics for focal locs
  out_loc = data.frame(
    location=foc_locs,
    nSpecies=nSpecies,
    phi_in=NA, alpha=NA, phi_out=Phi, spnum_in=NA, spnum_out=NA, iter=NA
  )
  
  # Setup temporary object to hold location species frequency statistics (use temp list and collapse afterwards to avoid growing object)
  temp_freq = vector("list",n_foc)
  #freq.out = data.frame(location=c(), species=c(), pres=c(), freq=c(), rank=c(), rank_1=c(), benchmark=c())
  
  for(i_f in 1:n_foc){
    focal = foc_locs[i_f]
    focal_d = neigh_wts[which(neigh_wts$location1==focal),]
    #cat("DEBUG: i_f = ",i_f," - ",focal,"\n",sep="")
    
    # Identify species in neighbourhood of focal region
    # If data missing for any neighbourhood locations for current focal location assign (e.g. nomatch) give it a index 1 greater than length of (spp_pa) so it will have a NULL value in speciesRegional
    neighbourhood = match(focal_d$location2, all_loc, nomatch=length(spp_pa)+1) # empty neighbourhood sites are NULL
    speciesRegional = spp_pa[neighbourhood]
    # Find any locations in the neighbourhood that are not in spp_pa (should be NULL in speciesRegional) and create a spp_pa like vector for them with zeros for every species
    speciesRegional = lapply(speciesRegional, function(x) if(is.null(x)) rep(0, times = length(all_spp)) else x)
    
    missingData = neighbourhood==length(spp_pa)+1 # length(spp_pa) is number of locations; missing data is neighbourhoods with
    if (all(missingData) | (any(missingData) & missing_data==1)){
      if(all(missingData)){
        # Species data missing from a location in the neighbourhood. Ignore this focal location
        warning(paste('Removing location ',focal,'. No data for any location in the neighbourhood.', sep=''))
      } else {
        # Species data missing from a location in the neighbourhood. Ignore this focal location
        warning(paste('Removing location ',focal,'. Missing data for locations in the neighbourhood.', sep=''))
      }
      
      out_loc$alpha[i_f] = NA
      out_loc$iter[i_f] = NA
      out_loc$phi_in[i_f]= NA
    } else {
      # Calculate weights of locations in the neighbourhood
      weights = focal_d$w/(sum(focal_d$w)+1.0E-10)
      
      # Create weighted neighbourhood frequencies (checked against Frescalo)
      frequency = Reduce('+',Map('*',as.list(weights), speciesRegional))
      # Added by Oli Pescott, Apr 2024, to avoid zeros and match Hill (2012) outputs
      frequency = ifelse(frequency==0, frequency+1.0E-10, frequency)
      phi_in = sum(frequency^2) / sum(frequency)
      
      # Calculate the multiplier (alpha) that equalises recording effort
      # Modified from Jon/Oli's original code to try and deal with situations with sparse data
      # and unfiltered neight_wts object were resulting in infinite while loops. There is probably
      # a better way to deal with this but for now seems to work (batches of 10 and break if no improvement)
      alpha_min = 1  # Minimum alpha ( =1 means no correction required)
      alpha_max = 5
      
      cur_alpha_rng = seq(alpha_max,by = 5,length.out = 10)
      cur_min_f = -1
      # Increase alpha_max until freq_min_f() becomes positive (i.e. ensure there is a zero)
      while (all(cur_min_f < 0)) {
        cur_min_f = sapply(cur_alpha_rng, freq_min_f, fij = frequency, Phi = Phi)
        if(any(cur_min_f > 0)){
          alpha_max = cur_alpha_rng[which.max(cur_min_f > 0)]
        } else {
          if(length(unique(cur_min_f)) == 1){
            break
          }
          cur_alpha_rng = seq(max(cur_alpha_rng)+5,by = 5,length.out = 10)
        }
      }
      # Look for cur_min_f all being the same value
      if(length(unique(cur_min_f)) == 1){
        warning(paste('Removing location ',focal,'. Changing alpha_max had no effect.', sep=''))
        
        # Set values to NA
        out_loc$alpha[i_f] = NA
        out_loc$iter[i_f] = NA
        out_loc$phi_in[i_f]= NA
        
        # Skip
        next
      }
      
      cur_alpha_rng = rep(alpha_min,10)*0.5^(0:9)
      cur_min_f = 1
      while (all(cur_min_f > 0)) {
        cur_min_f = sapply(cur_alpha_rng, freq_min_f, fij = frequency, Phi = Phi)
        if(any(cur_min_f < 0)){
          alpha_min = cur_alpha_rng[which.max(cur_min_f < 0)]
        }
        if(length(unique(cur_min_f)) == 1){
          break
        }
        cur_alpha_rng = rep(min(cur_alpha_rng)/2,10)*0.5^(0:9)
      }
      if(length(unique(cur_min_f)) == 1){
        
        warning(paste('Removing location ',focal,'. Changing alpha_min had no effect.', sep=''))
        # Set values to NA
        out_loc$alpha[i_f] = NA
        out_loc$iter[i_f] = NA
        out_loc$phi_in[i_f]= NA
        
        # Skip
        next
      }
      #while (freq_min_f(alpha_min, frequency, Phi)>0) { alpha_min = alpha_min/2}
      
      # Find sampling-effort multiplier
      sol=uniroot(freq_min_f,interval=c(alpha_min,alpha_max), tol=0.0003, frequency, Phi)
      out_loc$alpha[i_f] = sol$root
      out_loc$phi_in[i_f] = phi_in
      out_loc$iter[i_f] = sol$iter
      # Expected species richness before recorder effort correct
      out_loc$spnum_in[i_f] = sum(frequency)
      # Expected species richness after recorder effort correct
      out_loc$spnum_out[i_f] = sum(1-exp(sol$root*log(1-frequency)))
      
      # Create the data frame with the local species frequencies after correction
      freq_ord = order(frequency, decreasing=T) # no explicit method to deal with ties, so any ties just arranged using original name order
      foc_ind = match(focal,all_loc,nomatch=length(all_loc))
      
      # Pick out benchmark species (assumes that species are ordered by rank)
      benchmarkSpecies = rep(0, times=length(frequency))
      R_prime = c(1:length(spp_pa[[foc_ind]]))/out_loc$spnum_out[i_f] # rescaled rank
      # Benchmark species are either those where rescaled rank < R_star, or are ranked number 1 even tho all R_prime > R_star
      benchmarkSpecies[R_prime<R_star | c(1:length(spp_pa[[foc_ind]]))==1 ] = 1
      #benchmarkSpecies[R_prime<R_star] = 1 ## Yearsley original only had one condition. Adding second increases correlation with Hill fortran marginally
      
      # freq_1 is the corrected neighbourhood frequencies
      temp_freq[[i_f]] = data.frame(
        location=focal,
        species=all_spp[freq_ord],
        pres=spp_pa[[foc_ind]][freq_ord],
        freq=frequency[freq_ord],
        freq_1=1-exp(sol$root*log(1-frequency[freq_ord])),
        rank=c(1:length(spp_pa[[foc_ind]])),
        rank_1=R_prime,
        benchmark=benchmarkSpecies
      )
    }
  }
  # Collapse temp_freq to single data.frame
  out_freq = do.call("rbind",temp_freq)
  # Return outputs as list
  return(list(locs=out_loc, freq=out_freq))
}

#' Determine the difference between the rescaled neighbourhod frequency and the target Phi
#' for a given value of alpha
#'
#' @param alpha the value of alpha
#' @param fij the frequencies of each species in a given neighbourhood
#' @param Phi The target Phi value
#'
#' @return The difference between the target Phi and the current rescaled Neighbourhood
#'   frequency. The alpha value at which this equals zero indicates the
#'   scaling factor required for that neighbourhood to reach the target Phi.
#'
#' @description
#' This function is iteratively called within `fresc_scaling` when attempting to determine the appropriate alpha values for each neighbourhood.
#' The goal is to find the alpha value that minimises the value returned by this function (i.e. where it reaches zero).
#'
#'
#'
#' @examples
#'
#' ## Create a set of frequency values
#'   test_freq = runif(1000,0,1)
#'
#' ## Run freq_min_f on these test_frequencies
#'   freq_min_f(5,test_freq,0.74)
#'
#'
freq_min_f <- function(alpha,fij,Phi){
  # The function to minimise to fit Frescalo model to the data
  # Page 5 column 2 in Hill (2011)
  fr=1-(1-fij)^alpha
  #fr[abs(fij-1)<1e-10] = 1 # Yearsley
  fr[abs(fij-1)<1.0E-10] = 0.99999 # to match Hill (2012), although not needed for Yearlsey calc strictly
  fr[abs(fij-1)>0.99999] = 1.0E-10
  out = sum(fr^2)/sum(fr) - Phi
  return(out)
}
# end of functions

# S19 weights- k=200, n=100
wt_file <- file.path(
  wt_dir,
  sprintf("updated_myWeights_%dkm_k%d_n%d.csv", g, k, n))

neigh_wts <- read_csv(wt_file, show_col_types = FALSE)

# Occurrence data
myData <- read_csv(
  file.path(in_dir, sprintf("myData_%dkm.csv", g)),
  show_col_types = FALSE)
# verify that the corrected Frescalo occurrence dataset is used
stopifnot(nrow(myData) == 132017,
          dplyr::n_distinct(myData$taxa) == 1060,
          !any(myData$taxa == "Apis mellifera"))

# rename to function expectations
occ <- myData %>%
  rename(
    location = site,
    species  = taxa,
    time     = year   
  ) %>%
  mutate(
    location = as.character(location),
    species  = as.character(species))

# All unique locations and species in the dataset
all_loc <- unique(occ$location)
all_spp <- unique(occ$species)

# Presence–absence list aligned to all_spp
spp_pa <- speciesListFun(occ, species = all_spp)

# compute φᵢ(1) for each focal then find Φ_auto which is the 98.5th percentile of observed neighbourhood frequencies (after Hill (2012))
# compute φᵢ when α = 1 for each focal neighbourhood in neigh_wts, using the pooled spp_pa
compute_phi1 <- function(neigh_wts, spp_pa, all_loc, all_spp) {
  foc_locs <- unique(neigh_wts$location1)
  out      <- numeric(length(foc_locs))
  
  for (i in seq_along(foc_locs)) {
    focal   <- foc_locs[i]
    focal_d <- neigh_wts[neigh_wts$location1 == focal, ]
    
    # neighbour indices into spp_pa /all_loc
    nb_idx <- match(focal_d$location2, all_loc, nomatch = length(spp_pa) + 1)
    
    # if no neighbours are in the occ data, skip
    if (all(nb_idx == length(spp_pa) + 1)) {
      out[i] <- NA_real_
      next
    }
    
    # weights normalised
    w <- focal_d$w / sum(focal_d$w)
    
    # neighbourhood presence–absence vectors
    reg <- lapply(nb_idx, function(x) {
      if (x > length(spp_pa)) rep(0L, length(all_spp)) else spp_pa[[x]]
    })
    
    # weighted neighbourhood frequency
    f <- Reduce(`+`, Map(`*`, as.list(w), reg))
    f[f == 0] <- 1e-10   # same tweak as in fresc_scaling
    
    out[i] <- sum(f^2) / sum(f)  # phi_i at alpha = 1
  }
  
  out
}

# Compute phi_i[1] for all focal cells
phi1_vec <- compute_phi1(neigh_wts, spp_pa, all_loc, all_spp)

# Clean and compute global Phi_auto
phi1_clean      <- phi1_vec[is.finite(phi1_vec) & !is.na(phi1_vec)]
Phi_auto <- as.numeric(quantile(phi1_clean, probs = phi_q, na.rm = TRUE))

Phi_auto
# 0.20

# run fresc_scaling()
scaling <- fresc_scaling(
  neigh_wts    = neigh_wts,
  spp_pa       = spp_pa,
  all_loc      = all_loc,
  all_spp      = all_spp,
  Phi          = Phi_auto,
  R_star       = R_star,
  filter_wts   = TRUE,  # only locations with occurrence data
  missing_data = 2      # treat missing neighbours as 0
)

# save outputs
locs <- scaling$locs %>%
  mutate(
    grid_km = g,
    k       = k,
    n_sim   = n,
    Phi     = Phi_auto,
    R_star  = R_star)

freq <- scaling$freq %>%
  mutate(
    grid_km = g,
    k       = k,
    n_sim   = n,
    Phi     = Phi_auto,
    R_star  = R_star)

# Save main Frescalo scaling results
locs_name <- sprintf("updated_locs_%dkm_k%d_Phi%.3f_R%.4f.csv",g, k, Phi_auto, R_star)

freq_name <- sprintf("updated_freq_%dkm_k%d_Phi%.3f_R%.4f.csv", g, k, Phi_auto, R_star)

readr::write_csv(locs, file.path(out_tables, locs_name))
readr::write_csv(freq, file.path(out_tables, freq_name))

# Record the exact filenames and parameters for downstream scripts
scaling_table <- list(
  grid_km = g,
  k = k,
  n = n,
  Phi_auto = Phi_auto,
  R_star = R_star,
  locs_file = locs_name,
  freq_file = freq_name)

saveRDS(scaling_table,file.path(out_tables, "main_scaling.rds"))
# outputs:
# occ  = pooled occurrence table with columns: location, species, time
# locs = location-level output from fresc_scaling
# freq = species-level output from fresc_scaling

# we now want to do some checks to investigate:
# benchmarks 
# how many focal sites were solved (produced an alpha)
# neighbourhood species frequency curves 

# How many sites are unresolved (have alpha = NA)
alpha_summary <- locs %>%
  mutate(solved = is.finite(alpha)) %>%
  summarise(
    n_total    = n(),
    n_solved   = sum(solved),
    n_unsolved = n_total - n_solved,
    pct_solved = round(100 * n_solved / n_total, 1))

alpha_summary
# all resolved 

# benchmarks
# which species are most often benchmarks across neighbourhoods 
benchmark_species <- freq %>%
  filter(benchmark == 1L) %>%
  group_by(species) %>%
  summarise(
    n_bench_sites = n(),  # how many (location, species) rows where it is benchmark
    .groups = "drop"
  ) %>%
  arrange(desc(n_bench_sites))

head(benchmark_species, 20)  # top 20 benchmark species consistently 

# rank frequency curves
# Sample sites
set.seed(1)

unique_sites <- unique(freq$location) # vector of distinct site ids
n_sites_to_plot <- min(16, length(unique_sites)) # plot eg 16 sites 

sites_sample <- sample(unique_sites, size = n_sites_to_plot, replace = FALSE) # randomly selects n sites to plot from unique_sites
# replace for no repeats 

df_sample <- freq %>%
  filter(location %in% sites_sample) # keep only rows where location is in sites_sample

# median rank–frequency curve across all sites
med_curve <- freq %>%
  group_by(rank) %>%
  summarise(
    med_freq1 = median(freq_1, na.rm = TRUE),
    .groups   = "drop")

# plot sample of site curves + median curve
ggplot() +
  geom_line(data = df_sample,
            aes(rank, freq_1, group = location),
            alpha = 0.25) +
  geom_line(data = med_curve,
            aes(rank, med_freq1),
            linewidth = 1) +
  labs(
    title = "Rank–frequency curves (freq_1), sample of sites",
    x = "Species rank",
    y = "Adjusted local frequency (freq_1)"
  ) +
  theme_minimal()

# head of the distribution
N_head <- 75

ggplot(med_curve %>% filter(rank <= N_head),
       aes(rank, med_freq1)) +
  geom_line() +
  labs(
    title = "Median rank–frequency curve (top 75 ranks)",
    x = "Rank",
    y = "Adjusted local frequency (freq_1)"
  ) +
  theme_minimal()

# how often is freq_1<freq
# in what fraction of location×species cases did Frescalo inflate or leave unchanged the frequencies?
mean(freq$freq_1 >= freq$freq - 1e-12, na.rm = TRUE)
# almost all frequencies are being inflated or left alone


# sensitivity tests
# run the scaling for different values of k then inspect the rank frequency curves 
# k values to test
k_values <- c(50, 100, 200, 250, 300)

locs_list <- list()
freq_list <- list()

for (kk in k_values) {
  nn <- kk / 2  #n_sim
  
  wt_file_k <- file.path(
    wt_dir,
    sprintf("updated_myWeights_%dkm_k%d_n%d.csv", g, kk, nn)
  )
  
  if (!file.exists(wt_file_k)) {
    warning("Missing weights for k = ", kk, ": ", wt_file_k)
    next
  }
  
  message("Running fresc_scaling for k = ", kk, ", n = ", nn)
  
  neigh_wts_k <- readr::read_csv(wt_file_k, show_col_types = FALSE)
  
  sensitivity_k <- fresc_scaling(
    neigh_wts    = neigh_wts_k,
    spp_pa       = spp_pa,
    all_loc      = all_loc,
    all_spp      = all_spp,
    Phi          = Phi_auto, # same phi
    R_star       = R_star,
    filter_wts   = TRUE,# keep only focal cells with occ data
    missing_data = 2  # treat missing neighbours as all-zero
  )
  
  locs_k <- sensitivity_k$locs %>%
    mutate(
      grid_km = g,
      k       = kk,
      n_sim   = nn,
      Phi     = Phi_auto,
      R_star  = R_star
    )
  
  freq_k <- sensitivity_k$freq %>%
    mutate(
      grid_km = g,
      k       = kk,
      n_sim   = nn,
      Phi     = Phi_auto,
      R_star  = R_star
    )
  
  # store in lists
  locs_list[[as.character(kk)]] <- locs_k
  freq_list[[as.character(kk)]] <- freq_k
  
  # save per-k outputs
  readr::write_csv(
    locs_k,
    file.path(out_tables, sprintf("locs_%dkm_k%d_Phi%.3f_R%.4f.csv",
                               g, kk, Phi_auto, R_star))
  )
  
  readr::write_csv(
    freq_k,
    file.path(out_tables, sprintf("freq_%dkm_k%d_Phi%.3f_R%.4f.csv",
                               g, kk, Phi_auto, R_star))
  )
}

# combine all k runs into single tables
locs_all <- dplyr::bind_rows(locs_list)
freq_all <- dplyr::bind_rows(freq_list)

# Median rank frequency curves
# median freq_1 per (k, rank)
medk <- freq_all %>%
  group_by(k, rank) %>%
  summarise(
    med_freq1 = median(freq_1, na.rm = TRUE),
    .groups   = "drop")

# top n ranks 
medk_head <- medk %>%
  filter(rank <= N_head)

ggplot(medk_head, aes(x = rank, y = med_freq1, colour = factor(k))) +
  geom_line() +
  labs(
    title  = sprintf("Median rank–frequency curves by k (%dkm, pooled)", g),
    x      = "Species rank",
    y      = "Adjusted local frequency (freq_1)",
    colour = "k"
  ) +
  theme_minimal()

# load neighbourhood sampling summary produced in S19
nbh200 <- readRDS(file.path(wt_dir, "nbh200_k200.rds"))

# phi stability checks
#see if phi plateaus with different numbers of neighbours, given we have very patchy neighbourhoods 
# recompute φᵢ(1) for the same focal sites using only the top m neighbours by weight for: m = 5, 10, 20, 50, 100
# if phi converges then then adding lots of extra (mostly unsampled, low-weight) neighbours doesn’t change it much so its stable enough that we have neighbourhoods with a low proprtion of sampled cells 

# helper for a focal site given m neighbours (created with chat gpt!!)
phi_for_focal_m <- function(focal_id, m, neigh_wts, spp_pa, all_loc, all_spp) {
  # subset neigh_wts to rows for a given location1 (focal_id)
  focal_d <- neigh_wts[neigh_wts$location1 == focal_id, ]
  if (nrow(focal_d) == 0) return(NA_real_)
  
  # take the top m neighbours by weight (most influential first)
  focal_d <- focal_d[order(focal_d$w, decreasing = TRUE), ]
  focal_d <- focal_d[seq_len(min(m, nrow(focal_d))), ]
  
  # map each neighbour to its index in  spp_pa/all_loc
  nb_idx <- match(focal_d$location2, all_loc, nomatch = length(spp_pa) + 1)
  
  # if nothing matches occ data
  if (all(nb_idx == length(spp_pa) + 1)) return(NA_real_)
  
  # normalised weights
  w <- focal_d$w / sum(focal_d$w)
  
  # neighbourhood presence–absence vectors
  reg <- lapply(nb_idx, function(i) {
    if (i > length(spp_pa)) rep(0L, length(all_spp)) else spp_pa[[i]]
  })
  
  # weighted neighbourhood frequency (same as compute_phi1)
  f <- Reduce(`+`, Map(`*`, as.list(w), reg))
  f[f == 0] <- 1e-10
  
  # phi_i(1)
  sum(f^2) / sum(f)
}

# choose a few focal sites (low/medium/high support)
set.seed(1)
# nhb200 has prop_sampled per focal cell
focal_low  <- nbh200 %>% arrange(prop_sampled)            %>% slice(1) %>% pull(location1) # few sampled neighbours 
focal_mid  <- nbh200 %>% arrange(abs(prop_sampled - 0.5)) %>% slice(1) %>% pull(location1) # focal with prop_sampled closest to 0.5
focal_high <- nbh200 %>% arrange(desc(prop_sampled))      %>% slice(1) %>% pull(location1)

focals <- c(low = focal_low, mid = focal_mid, high = focal_high) # focal with highest prop_sampled
focals

# Compute φ_i(1) as you add neighbours
m_values <- c(5, 10, 20, 50, 100)
phi_plateau <- lapply(names(focals), function(label) {
  id <- focals[[label]]
  data.frame(
    focal     = label,
    location1 = id,
    m         = m_values,
    phi       = sapply(m_values, phi_for_focal_m,
                       focal_id  = id,
                       neigh_wts = neigh_wts,
                       spp_pa    = spp_pa,
                       all_loc   = all_loc,
                       all_spp   = all_spp)
  )
}) %>% bind_rows()
# plot 
ggplot(phi_plateau, aes(x = m, y = phi, colour = focal)) +
  geom_line() +
  geom_point() +
  theme_classic() +
  labs(
    title = expression(paste("Plateau test for ", phi[i], "(1)")),
    x     = "Number of neighbours m (top-m by w)",
    y     = expression(phi),
    colour = "Focal site"
  )

# ONE-TIME AUDIT: required saved outputs for S19-S25

root_dir <- getwd()

s11 <- file.path(root_dir, "Outputs", "S11_outputs", "tables")
s185 <- file.path(root_dir, "Outputs", "S18.5_outputs")
s19 <- file.path(root_dir, "Outputs", "S19_outputs", "tables")
s20 <- file.path(root_dir, "Outputs", "S20_outputs", "tables")
s21 <- file.path(root_dir, "Outputs", "S21_outputs", "tables")
s25 <- file.path(root_dir, "Outputs", "S25_outputs", "tables")

required <- c(
  "S18.5 grid" = file.path(s185, "tables", "grid_polys_10km.rds"),
  "S18.5 land cover" = file.path(s185, "tables", "proportions_land_10km.rds"),
  "S18.5 elevation" = file.path(s185, "tables", "elevation_cv_10km.rds"),
  
  "S11 occurrences" = file.path(s11, "myData_10km.csv"),
  
  "S19 main weights" = file.path(
    s19, "updated_myWeights_10km_k200_n100.csv"
  ),
  "S19 neighbourhood summary" = file.path(s19, "nbh200_k200.rds"),
  
  "S20 scaling manifest" = file.path(s20, "main_scaling.rds"),
  
  "S21 species filter" = file.path(
    s21, "species_filter_2bins_10records.csv"
  ),
  "S21 T1" = file.path(s21, "tFactor_T1_filtered.csv"),
  "S21 T2" = file.path(s21, "tFactor_T2_filtered.csv"),
  "S21 T3" = file.path(s21, "tFactor_T3_filtered.csv"),
  
  "S25 predictions" = file.path(s25, "p_occ_10km_k200_filtered.csv")
)

check <- data.frame(
  file = names(required),
  exists = file.exists(required)
)

print(check, row.names = FALSE)

# Check all S19 sensitivity weights
for (kk in c(50, 100, 200, 250, 300)) {
  f <- file.path(
    s19,
    sprintf("updated_myWeights_10km_k%d_n%d.csv", kk, kk / 2)
  )
  cat("Weights k =", kk, ":", file.exists(f), "\n")
}

# Check both S20 main results using the saved manifest
manifest_file <- file.path(s20, "main_scaling.rds")

if (file.exists(manifest_file)) {
  m <- readRDS(manifest_file)
  
  cat("Main frequency file:",
      file.exists(file.path(s20, m$freq_file)), "\n")
  
  cat("Main location file:",
      file.exists(file.path(s20, m$locs_file)), "\n")
}