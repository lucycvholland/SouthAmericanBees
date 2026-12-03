###############################################################################
## 06_frescalo_setup.R
## Set filepaths, decide on which scripts and functions to run alongside 
## parameter choices for the Frescalo correction
###############################################################################
source("INT_S1_configuration.R")

# Frescalo paths

FrescaloPath <- file.path(RootPath, "Frescalo_workflow")

FrescaloInterPath <- file.path(FrescaloPath, "intermediate")
FrescaloInputPath <- file.path(FrescaloPath, "frescalo_inputs")
FrescaloWeightPath <- file.path(FrescaloPath, "frescalo_weights")
FrescaloScalingPath <- file.path(FrescaloPath, "frescalo_scaling")
FrescaloTrendPath <- file.path(FrescaloPath, "frescalo_trends")
FrescaloFigurePath <- file.path(FrescaloPath, "figures")
FrescaloPoccPath <- file.path(FrescaloPath, "frescalo_pocc")

# Cleaned occurrence file to use as the Frescalo input
# "strict"  uses 05_cleaned_database.csv
# "relaxed" uses 05_relaxed_cleaned_database.csv
frescalo_cleaning_level <- "relaxed"

# toggles for frescalo scripts
frescalo_options <- list(
  run_nbh_features = TRUE,
  run_prepare_occurrence_data = TRUE,
  run_sparta_diagnostics = FALSE,
  run_weight_creation = TRUE,
  run_weight_sensitivity = TRUE,
  run_scaling = TRUE,
  run_scaling_sensitivity = FALSE,
  run_trends = TRUE,
  run_mapping = TRUE,
  run_tfactor_plots = TRUE,
  run_predict_occ = TRUE)

# Grid settings
frescalo_grid <- list(
  grid_sizes_km = c(10, 15, 20), # adjust to fit the grid size of the analyses
  main_grid_km = 10,
  crs_projected = "ESRI:102033",
  crs_wgs84 = 4326)

# Environmental feature settings
# These settings are used by INT_S7_frescalo_nbh_features.R.
# The output covariates are later used to create Frescalo neighbourhood weights

frescalo_environment <- list(
  run_landcover = TRUE,
  run_elevation = TRUE,
  
  # Input rasters
  # the landcover here is taken from GLiTRS
  landcover_raster = file.path(
    FrescaloPath,
    "Landcover_rasters_SA",
    "SA_land_use_raster.tif"),
  elevation_dir = file.path(FrescaloPath, "Elevation"),
  elevation_mean_file = "elevation_1KMmn_SRTM.tif",
  elevation_sd_file = "elevation_1KMsd_SRTM.tif",
  
  # Region and projection
  # adapt these for your region of interest
  continent = "South America",
  target_crs = "ESRI:102033",

  # Land-cover classification tolerance
  # (useful because raster values can shift slightly after reprojection)
  landcover_code_tolerance = 0.4,
  
  # Elevation coefficient of varation settings
  # very small mean elevation values are floored to avoid unstable division
  # close to zero
  elevation_cv_floor_m = 25,
  
  # whether to save projected rasters
  save_projected_rasters = TRUE)

# Land cover class definitions
# These can be edited for a different land-cover products or grouping

frescalo_landcover_classes <- list(
  broadleaf_evergreen  = c(50, 160, 170),
  broadleaf_deciduous  = c(60),
  needleleaf_evergreen = c(70),
  needleleaf_deciduous = c(80),
  mixed_forest         = c(90, 100, 110),
  savanna_grassland    = c(11, 12, 130, 140, 153),
  shrubland            = c(120, 121, 122, 150, 151, 152),
  cropland_mosaic      = c(10, 20, 30, 40),
  wetland              = c(180, 210),
  urban                = c(190),
  bare                 = c(0, 200, 201, 202, 220))

# Occurrence preparation settings

frescalo_occurrence <- list(
  min_year = 1970, # start year of analysis 
  max_year = 2019, # end year of analysis 
  
  # column names in the cleaned occurrence output
  species_column = "scientificName",
  lat_column = "decimalLatitude",
  lon_column = "decimalLongitude",
  year_column = "year",
  event_date_column = "eventDate",
  
  # should the script remove records without species/site/year after grid assignment?
  drop_missing_frescalo_fields = TRUE)

# Species removal and taxonomic diagnostic settings

# These are not universal cleaning rules but analysis-specific choices
# These are optional to remove certain species 

frescalo_species_filters <- list(
  remove_species = TRUE,
  
  # species to remove (example from the GLiTRS analysis)
  species_to_remove = c(
    "Bombus ruderatus",
    "Bombus terrestris",
    "Apis mellifera"),
  
  # Use for variants of the names above (this is one example)
  species_patterns_to_remove = c(
    "^apis\\s+mellifera(\\b|\\s)"),
  
  run_taxon_diagnostics = TRUE,
  
  cryptic_species_to_check = c( # Examples from GLiTRS of cryptic species to investigate
    "Euglossa clausi",
    "Euglossa moratoi",
    "Euglossa pepei"),
  
  genera_to_check = c( # Examples from GLiTRS of genera whose trends needed checking 
    "Bombus",
    "Melipona",
    "Centris",
    "Epicharis"))

# Neighbourhood weight settings (for script S8)

frescalo_neighbourhood <- list(
  k_main = 200, # number of grid cells included in a neighbourhood initially
  n_sim_main = 100, # number of final grid cells identified as a neighbourhood based on similarity and proximity (typically k_main/2 see Hill (2012))
  
  # sensitivity values for k (n_sim will normally be k/2 see Hill (2012)
  k_sensitivity = c(50, 100, 200, 250, 300),
  
  # Options:
  # half_k: n_sim = floor(k/2)
  # fixed: use n_sim_main
  n_sim_rule = "half_k",
  
  # Options:
  # sampled_only: only cells with records are focal cells (less computationally expensive)
  # all_cells: all grid cells with environmental data are focal cells (follows the original frescalo workflow)
  focal_cells = "sampled_only",
  
  # whether unsampled cells can be included as neighbours (follows the original frescalo workflow)
  include_unsampled_neighbours = TRUE,
  
  # whether to standardise environmental variables before cosine similarity
  normalise_features = TRUE,
  
  # Environmental variables used to define similarity between cells
    neighbourhood_features = c( # GLiTRS used the below land use categories, elevation and proximity
    "broadleaf_evergreen",
    "broadleaf_deciduous",
    "needleleaf_evergreen",
    "needleleaf_deciduous",
    "mixed_forest",
    "savanna_grassland",
    "shrubland",
    "cropland_mosaic",
    "wetland",
    "urban",
    "bare",
    "elev_cv"))
  
  # Frescalo scaling settings
  
  frescalo_scaling <- list(
    # Options:
    # auto_quantile: calculate Phi from the data
    # fixed: use phi_fixed
    phi_mode = "auto_quantile",
    
    # used only if phi_mode = "fixed"
    phi_fixed = 0.74, # default as outlined by Hill (2012)
    
    # used only if phi_mode = "auto_quantile"
    phi_quantile = 0.985, # used the 98.5th percentile of phi values across the data 
    
    # Benchmark species rank proportion (R*)
    # 0.1 means top 10% of ranked species are benchmarks
    R_star = 0.1, # the default from Hill (2012) is 0.27
    
    # Keep only focal cells that appear in occurrence data
    filter_wts = TRUE,
    
    # 1 = drop neighbourhoods with missing locations
    # 2 = treat missing neighbour locations as all zero
    missing_data = 2)
  
  # Frescalo trend settings
  
  frescalo_trends <- list(
    time_breaks = c(1969, 1988, 2001, 2019), # GLiTRS time periods (based on         balancing years and records)
    # analyses should be done to ensure time periods are appropriate given the       data (for details see Goury et al., 2026)
    time_labels = c("T1", "T2", "T3"),
    
    min_time_bins_per_species = 2, # how many time bins do species need to be        found in to be included 
    min_records_per_species = 10) # how many records does a species need to have     to be included 

  # Parallel settings
  
  frescalo_parallel <- list(
    in_parallel = FALSE,
    n_cores = max(1, parallel::detectCores(logical = FALSE) - 1),
    chunkSize = 250)
  
  # Frescalo mapping settings
  
  frescalo_mapping <- list(
    make_maps = TRUE,
    
    # Which columns from the S10 locs output should be mapped
    # Common useful options are:
    # alpha: recording-effort correction factor
    # phi_in: original neighbourhood phi
    # spnum_in: expected species richness before correction
    # spnum_out: expected species richness after correction
    variables_to_map = c("alpha", "spnum_out", "phi_in"),
    
    # Map style
    # polygons: map full grid cells
    # centroids: map grid-cell centroids as points
    map_geometry = "polygons",
    
    # Optional fixed alpha breaks
    # Set to NULL to let R choose breaks automatically
    alpha_breaks = seq(1, 10, by = 1),
    
    # whether to create extra diagnostic plots
    make_alpha_record_plot = TRUE,
    save_high_alpha_sites = TRUE,
    n_high_alpha_sites = 20)
  
# Frescalo tFactor plotting settings

frescalo_tfactor_plots <- list(make_tfactor_plots = TRUE,
  
  # Species to plot individually
  # Use exact species names as they appear in the frescalo trend outputs
  species_to_plot = c("Partamona nhambiquara"), # add to this 
  
  # Use filtered or unfiltered tFactor outputs
  # Options are "filtered" or "unfiltered"
  trend_output_type = "filtered",
  
  # Save each species plot as a PDF
  save_plots = TRUE,
  
  # plot in the R plotting pane
  plot_to_screen = TRUE,
  
  # PDF size
  plot_width = 6,
  plot_height = 5)

# Frescalo predicted occupancy settings

frescalo_predict_occ <- list(
  run_predict_occ = TRUE,
  
  # Use filtered or unfiltered tFactor outputs from the trend script
  # Options:"filtered" or "unfiltered"
  trend_output_type = "filtered",
  
  # Use species filter from S11?
  # Usually TRUE if trend_output_type = "filtered"
  use_species_filter = TRUE,
  
  # Save diagnostic summaries and plots
  make_diagnostics = TRUE,
  
  # Choose a time bin for site level zero diagnostics (where occupancy is predicted to be zero)
  diagnostic_time_bin = "T3")

