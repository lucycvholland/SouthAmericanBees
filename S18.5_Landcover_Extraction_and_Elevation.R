#------------------------------------------------------------------------------------------
# Title:     S18.5_Landcover_Extraction_and_Elevation
# Author:    Lucy Holland & Charlie Outhwaite
# Purpose:   Extract land-cover proportions and the coefficient of variation of elevation
##           per grid cell at multiple grid cell resolutions
##           This is done at three different grid sizes (10km, 15km, 20km)
# CRS:       ESRI:102033 (South America Albers) to match the ESACCI raster
#            projection and build grids
#------------------------------------------------------------------------------------------
# Load required libraries
library(terra)    
library(sf)           
library(rnaturalearth) # country boundaries
library(dplyr)

# SETUP
# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# input files
input_raster <- file.path(data_dir, "SA_land_use_raster.tif")
elev_dir <- data_dir

# output folders
out_dir <- file.path(root_dir, "Outputs", "S18.5_outputs")
inter_dir <- file.path(out_dir, "tables")
out_rasters <- file.path(out_dir, "rasters")
out_plots <- file.path(out_dir, "plots")

dir.create(inter_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_rasters, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# LAND-COVER CLASS DEFINITIONS -----------------------------------------------
# Define the grouping of original landcover codes into new categories
# see the legend provided by https://maps.elie.ucl.ac.be/CCI/viewer/download/ESACCI-LC-Ph2-PUGv2_2.0.pdf 
# Land‐cover codes grouped into categories
lc_classes <- list(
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
  bare                 = c(0, 200, 201, 202, 220)
)


# PREPARE BASE RASTER ------------------------------------------------
# Load and crop to South America
sa_poly   <- ne_countries(continent = 'South America', returnclass = 'sf') # load country outline
sa_vec    <- vect(st_transform(sa_poly, crs = 'ESRI:102033')) # reproject to target crs
lc_rast   <- rast(input_raster) # read the raw raster 
lc_crop   <- crop(lc_rast, sa_vec)

# Project and mask (use nearest neighbour)
lc_prj     <- project(lc_crop, 'ESRI:102033', method = 'near') # takes a while
lc_masked  <- mask(lc_prj, sa_vec) # mask so only land within SA remains

# save masked land-cover raster
masked_path <- file.path(out_rasters, "lc_sa_prj.tif")
writeRaster(lc_masked, masked_path, overwrite = TRUE)

# EXTRACT PROPORTIONS FOR MULTIPLE GRID SIZES ------------------------
# this code builds the grid (grid_polys)
# calculates and saves cell centroids (for S19)
# loops through each land-cover class
# creates a temporary binary raster (1 = that class, 0 = not that class)
# use terra::extract(..., fun = mean) to get the proportion of 1s in each grid cell
grid_sizes_km <- c(10, 15, 20) # loop over the three grid cell sizes we are testing (see S19)

for (gs in grid_sizes_km) {
  message('Processing ', gs, ' km grid')
  res_m      <- gs * 1000
  
  # Build grid template and convert to polygons
  template   <- rast(ext(lc_masked), resolution = res_m, crs = crs(lc_masked)) # Build a blank raster covering the same extent at that resolution
  values(template) <- 1:ncell(template)
  # Convert it to polygons, giving each cell a unique grid_id
  grid_polys <- as.polygons(template, dissolve = FALSE)
  names(grid_polys) <- 'grid_id'
  
  # Save grid polygons in intermediate
  saveRDS(grid_polys, file.path(inter_dir, paste0('grid_polys_', gs, 'km.rds')))
  
  # build and save centroids for all grid cells 
  
  grid_sf <- grid_polys %>%
    sf::st_as_sf() %>%                     # convert grid polygons to sf
    sf::st_transform(4326)                 # WGS84; st_distance will use geodesic metres by default
  
  centroids_sf <- grid_sf %>%
    sf::st_centroid()                      # one centroid point per grid cell
  
  centroid_tbl <- centroids_sf %>% # compute the centroid for each cell
    dplyr::mutate(
      site = as.character(grid_id),        # ensure we have a string ID for the cell
      lon  = sf::st_coordinates(.)[, 1],   # extract longitude from geometry
      lat  = sf::st_coordinates(.)[, 2]    # extract latitude from geometry
    ) %>%
    sf::st_drop_geometry()                 # drop the geometry, keep a plain table
  
  # Save an RDS we can load into S19
  saveRDS(
    centroid_tbl,
    file.path(inter_dir, paste0("grid_centroids_", gs, "km.rds"))
  )
  
  # create a proportions data frame with those grid ids
  prop_df <- data.frame(grid_id = grid_polys$grid_id)
  # temporary folder
  tmpdir  <- tempdir()
  # add a tolerance
  # after reprojection the raster cell values (which should be exact integers) can end up as eg 59.99997 or 60.00003, so by matching anything from code - tol to code + tol you still catch every pixel that belongs to that class
  tol     <- 0.4
  
  # Loop over each land-cover class
  for (cls in names(lc_classes)) {
    codes <- lc_classes[[cls]]
    # build classification matrix
    rcl <- do.call(rbind, lapply(codes, function(cd) c(cd - tol, cd + tol, 1)))
    tmp_tif <- file.path(tmpdir, paste0('bin_', cls, '_', gs, 'km.tif'))
    if (file.exists(tmp_tif)) file.remove(tmp_tif)
    # classify to binary presence/absence- create a binary raster (bin_r) where only that class = 1 and others = 0
    bin_r  <- classify(lc_masked, rcl = rcl, others = 0,
                       filename = tmp_tif, overwrite = TRUE)
    # extract the mean value of that binary raster over each grid cell to give the  proportion of cell covered by that class
    ext_df <- terra::extract(bin_r, grid_polys, fun = mean, na.rm = TRUE)
    # append it as a column in prop_df
    prop_df[[cls]] <- ext_df[, 2]
    rm(bin_r); gc()
    file.remove(tmp_tif)
  }
  
  # remove ocean-only cells
  # filter out cells that are all proportions zero or NA
  ocean_only <- apply(prop_df[-1], 1, function(x) all(is.na(x) | x == 0))
  prop_land   <- prop_df[!ocean_only, ]
  # Rename the first column to site
  names(prop_land)[1] <- 'site'
  
  # Save output proportions as proportions_land_Xkm.rds
  out_file <- file.path(inter_dir, paste0('proportions_land_', gs, 'km.rds'))
  saveRDS(prop_land, out_file)
  message('Saved proportions for ', gs, ' km grid: ', nrow(prop_land), ' cells')
}

# ELEVATION --------------------------------------------------------------------
# nb elevation is downloaded from Amatulli, G., Domisch, S., Tuanmu, M.-N., Parmentier, B., Ranipeta, A., Malczyk, J., and Jetz, W. (2018) A suite of global, cross-scale topographic variables for environmental and biodiversity modeling. Scientific Data volume 5, Article number: 180040. DOI: doi:10.1038/sdata.2018.40.

# Paths to downloaded rasters
elev_mean_file <- file.path(elev_dir, "elevation_1KMmn_SRTM.tif") 
elev_sd_file   <- file.path(elev_dir, "elevation_1KMsd_SRTM.tif")
elev_mean <- rast(elev_mean_file)
elev_sd <- rast(elev_sd_file)

# SOUTH AMERICA BOUNDARY -------------------------------------------------
sa_poly <- ne_countries(continent = 'South America', returnclass = 'sf')
#sa_vec  <- vect(st_transform(sa_poly, crs = 'ESRI:102033'))  # reproject to Albers Equal Area
sa_sf  <- st_transform(sa_poly, crs(elev_mean))   # match WGS84 of elevation- change for elev_sd when running elev_sd_sa below
sa_vec <- vect(sa_sf)

# CROP, PROJECT, MASK  ----------------------------------------------
# in source crs
elev_mean_sa <- mask(crop(elev_mean, sa_vec), sa_vec)
elev_sd_sa   <- mask(crop(elev_sd,   sa_vec), sa_vec)
# check
plot(elev_mean_sa) 
plot(elev_sd_sa)
elev_mean_prj <- project(elev_mean_sa, lc_masked, method = "bilinear") # project onto the land cover grid and use bilinear for continuous elevation surfaces
elev_sd_prj   <- project(elev_sd_sa,   lc_masked, method = "bilinear")
# checks
terra::hist(elev_mean_prj, main="Mean elevation (projected)", maxsamp=5e5)
terra::hist(elev_sd_prj,   main="Elevation SD (projected)",   maxsamp=5e5)

terra::global(elev_mean_prj, c("min","max","mean","sd"), na.rm = TRUE)
terra::global(elev_sd_prj,   c("min","max","mean","sd"), na.rm = TRUE)
# COEFFICIENT OF VARIATION  ----------------------------------------------
# calculate the coefficient of variation (sd/mean) 
floor_m <- 25 # replace very small means with a minimum
denom <- abs(elev_mean_prj) # positive mean
denom[denom < floor_m] <- floor_m          # create floor so not dividing by 0
elev_cv_prj <- elev_sd_prj / denom         # CV = sd / floored-mean
plot(elev_cv_prj)
plot(clamp(elev_cv_prj, 0, 0.5), main = "Elevation CV (capped at 0.5)")

# for now, we will use the sd

# EXTRACT SD FOR MULTIPLE GRID SIZES ------------------------
grid_sizes_km <- c(10)

for (gs in grid_sizes_km) {
  message("Processing elevation SD for ", gs, " km grid")
  res_m <- gs * 1000
  
  # existing grid polygons
  grid_path <- file.path(inter_dir, paste0("grid_polys_", gs, "km.rds"))
  grid_polys <- readRDS(grid_path)
  
  # Extract mean elevation sd within each polygon
  # ext_sd has columns: id and one value column
  ext_sd <- terra::extract(elev_sd_prj, grid_polys, fun = mean, na.rm = TRUE)
  
  # also extract mean of the mean elevation 
  ext_mean <- terra::extract(elev_mean_prj, grid_polys, fun = mean, na.rm = TRUE)
  
  # Build a table by grid_id
  elev_tbl <- data.frame(
    site     = as.character(grid_polys$grid_id[ext_sd$ID]),
    elev_sd  = ext_sd[[2]],
    elev_mean = ext_mean[[2]]
  )
  
  # drop cells with no elevation data
  elev_tbl <- elev_tbl[!is.na(elev_tbl$elev_sd), ]
  
  # save for S19 (to join into comp_param)
  out_file <- file.path(inter_dir, paste0("elevation_sd_", gs, "km.rds"))
  saveRDS(elev_tbl[, c("site","elev_sd")], out_file)
  
  # keep a version that includes mean too
  out_file2 <- file.path(inter_dir, paste0("elevation_sd_mean_", gs, "km.rds"))
  saveRDS(elev_tbl, out_file2)
  
  message("Saved elevation SD for ", gs, " km: ", nrow(elev_tbl), " cells")
}

#  EXTRACT CV FOR 10kM ------------------------
# we decided on 10km for downstream analyses, but other grid sizes could be calculated
# load the 10 km grid polygons
grid_path <- file.path(inter_dir, "grid_polys_10km.rds")
grid_polys <- readRDS(grid_path)

# extract mean CV per 10 km cell
cv_ext <- terra::extract(elev_cv_prj, grid_polys, fun = mean, na.rm = TRUE)

# Build dataframe- site ID + Ccvvalue
elev_cv_10km <- data.frame(
  site    = grid_polys$grid_id,
  elev_cv = cv_ext[[2]])

# Drop NA cells
elev_cv_10km <- elev_cv_10km[!is.na(elev_cv_10km$elev_cv), ]

# save
out_cv <- file.path(inter_dir, "elevation_cv_10km.rds")
saveRDS(elev_cv_10km, out_cv)
message("Saved elevation CV for 10 km: ", nrow(elev_cv_10km), " cells")
# save projected elevation rasters
writeRaster(elev_mean_prj, file.path(out_rasters, "elev_mean_sa_prj.tif"), overwrite = TRUE)
writeRaster(elev_sd_prj, file.path(out_rasters, "elev_sd_sa_prj.tif"), overwrite = TRUE)
writeRaster(elev_cv_prj, file.path(out_rasters, "elev_cv_sa_prj.tif"), overwrite = TRUE)
# CLEAN UP --------------------------------------------------------------------
# free up memory
gc()

# SESSION INFO -------------------------------------------------------------
sessionInfo()