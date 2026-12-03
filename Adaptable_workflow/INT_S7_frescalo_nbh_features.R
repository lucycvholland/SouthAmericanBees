##############################################################################
# INT_S7_frescalo_nbh_features.R
# create Frescalo grid cells and extract environmental covariates
# (Land cover proportions and elevation variables are used later to create
# Frescalo neighbourhood weights)
##############################################################################

source("INT_S6_frescalo_setup.R")

# Load packages

required_packages <- c(
  "terra",
  "sf",
  "dplyr",
  "rnaturalearth")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)}
  library(pkg, character.only = TRUE)}

# create output directory
dir.create(FrescaloInterPath, recursive = TRUE, showWarnings = FALSE)

# prepare regional boundary
# This loads the study region boundary and reprojects it to the target CRS used
# for building grids and extracting land cover proportions
#
# This is loaded for South America, but it is controlled by
# frescalo_environment$continent

region_poly <- rnaturalearth::ne_countries(
  continent = frescalo_environment$continent,
  returnclass = "sf")

region_sf_projected <- sf::st_transform(region_poly,
  crs = frescalo_environment$target_crs)

region_vec_projected <- terra::vect(region_sf_projected)

# Land-cover extraction

if (isTRUE(frescalo_environment$run_landcover)) {
  
  # load, crop, project, and mask land-cover raster

  # land-cover data are categorical so nearest-neighbour projection is used
  
  input_raster <- frescalo_environment$landcover_raster
  
  if (!file.exists(input_raster)) {
    stop("Land-cover raster not found: ", input_raster)}
  
  lc_rast <- terra::rast(input_raster)
  
  # Crop and mask in the original raster crs first
  region_sf_lc <- sf::st_transform(region_poly, terra::crs(lc_rast))
  region_vec_lc <- terra::vect(region_sf_lc)
  
  lc_crop <- terra::crop(lc_rast, region_vec_lc)
  lc_crop <- terra::mask(lc_crop, region_vec_lc)
  
  # Project categorical land-cover raster using nearest neighbour interpolation
  lc_prj <- terra::project(
    lc_crop,
    frescalo_environment$target_crs,
    method = "near")
  
  # Mask again using the projected regional boundary.
  lc_masked <- terra::mask(lc_prj, region_vec_projected)
  
  if (isTRUE(frescalo_environment$save_projected_rasters)) {
    terra::writeRaster(lc_masked,
      file.path(FrescaloInterPath, "lc_region_prj.tif"),
      overwrite = TRUE)}

  # build grids and extract land-cover proportions
  # for each grid size
  # build a raster template at that resolution
  # convert cells to polygons
  # save polygons and centroids
  # calculate the proportion of each land-cover class in each grid cell
  
  for (gs in frescalo_grid$grid_sizes_km) {
    
    message("Processing land-cover for ", gs, " km grid")
    
    res_m <- gs * 1000
    
    # build a blank raster over the same extent as the masked land-cover raster
    # each raster cell becomes one Frescalo grid cell
    
    template <- terra::rast(
      terra::ext(lc_masked),
      resolution = res_m,
      crs = terra::crs(lc_masked))
    
    terra::values(template) <- 1:terra::ncell(template)
    
    # convert template cells to polygons and give each cell a grid_id
    
    grid_polys <- terra::as.polygons(template, dissolve = FALSE)
    names(grid_polys) <- "grid_id"
    
    # save grid polygons
    # these are used later to assign occurrence records to grid cells
    # create neighbourhood weights
    # map Frescalo outputs
    
    saveRDS(grid_polys, file.path(FrescaloInterPath, paste0("grid_polys_", gs, "km.rds")))
    
    # save grid centroids
    
    grid_sf <- grid_polys %>%
      sf::st_as_sf() %>%
      sf::st_transform(frescalo_grid$crs_wgs84)
    
    centroids_sf <- grid_sf %>%
      sf::st_centroid()
    
    centroid_tbl <- centroids_sf %>%
      dplyr::mutate(
        site = as.character(grid_id),
        lon = sf::st_coordinates(.)[, 1],
        lat = sf::st_coordinates(.)[, 2]) %>%
      sf::st_drop_geometry()
    
    saveRDS(centroid_tbl,
      file.path(FrescaloInterPath, paste0("grid_centroids_", gs, "km.rds")))
    
    # create output table with one row per grid cell
    
    prop_df <- data.frame(grid_id = grid_polys$grid_id)
    
    tmpdir <- tempdir()
    tol <- frescalo_environment$landcover_code_tolerance # raster values can shift slightly after reprojection
    
    # Loop over grouped land-cover classes
    # for each class:
    # create a binary raster where pixels in that class = 1 and all other pixels =       0 and extract the mean binary value per grid cell
    # the mean of a 0/1 raster is the proportion of the grid cell covered by
    # that class
    
    for (cls in names(frescalo_landcover_classes)) {
      
      codes <- frescalo_landcover_classes[[cls]]
      
      rcl <- do.call(
        rbind,
        lapply(codes, function(cd) c(cd - tol, cd + tol, 1)))
      
      tmp_tif <- file.path(tmpdir,
        paste0("bin_", cls, "_", gs, "km.tif"))
      
      if (file.exists(tmp_tif)) {
        file.remove(tmp_tif)}
      
      bin_r <- terra::classify(
        lc_masked,
        rcl = rcl,
        others = 0,
        filename = tmp_tif,
        overwrite = TRUE)
      
      ext_df <- terra::extract(
        bin_r,
        grid_polys,
        fun = mean,
        na.rm = TRUE)
      
      prop_df[[cls]] <- ext_df[, 2]
      
      rm(bin_r)
      gc()
      
      if (file.exists(tmp_tif)) {
        file.remove(tmp_tif)}}
    
    # remove ocean only cells
    # these are cells where all land-cover class proportions are 0 or NA
    
    ocean_only <- apply(
      prop_df[-1],1, function(x) all(is.na(x) | x == 0))
    
    prop_land <- prop_df[!ocean_only, ]
    
    # rename grid_id to site because later Frescalo scripts expect site IDs
    
    names(prop_land)[1] <- "site"
    prop_land$site <- as.character(prop_land$site)
    
    
    saveRDS(prop_land,
      file.path(FrescaloInterPath, paste0("proportions_land_", gs, "km.rds")))
    
    message("Saved land-cover proportions for ", gs, " km grid: ",
            nrow(prop_land), " land cells")}}

# elevation extraction

if (isTRUE(frescalo_environment$run_elevation)) {

  # load elevation rasters
  # elevation rasters are continuous variables so bilinear projection is used
  
  elev_mean_file <- file.path(
    frescalo_environment$elevation_dir,
    frescalo_environment$elevation_mean_file)
  
  elev_sd_file <- file.path(
    frescalo_environment$elevation_dir,
    frescalo_environment$elevation_sd_file)
  
  if (!file.exists(elev_mean_file)) {
    stop("Elevation mean raster not found: ", elev_mean_file)}
  
  if (!file.exists(elev_sd_file)) {
    stop("Elevation SD raster not found: ", elev_sd_file)}
  
  elev_mean <- terra::rast(elev_mean_file)
  elev_sd <- terra::rast(elev_sd_file)
  
  # prepare boundary in the CRS of the elevation rasters
  
  region_sf_elev <- sf::st_transform(region_poly, terra::crs(elev_mean))
  region_vec_elev <- terra::vect(region_sf_elev)
  
  elev_mean_region <- terra::mask(
    terra::crop(elev_mean, region_vec_elev),
    region_vec_elev)
  
  elev_sd_region <- terra::mask(
    terra::crop(elev_sd, region_vec_elev),
    region_vec_elev)
  
  # Project elevation rasters to match the land-cover/grid CRS
  # If land cover was not run in this session then reload the saved projected
  # land-cover raster as the template
  
  if (!exists("lc_masked")) {
    lc_template_file <- file.path(FrescaloInterPath, "lc_region_prj.tif")
    
    if (!file.exists(lc_template_file)) {
      stop("Projected land-cover template not found: ", lc_template_file,
           "\nRun land-cover extraction first or set run_landcover = TRUE.")}
    
    lc_masked <- terra::rast(lc_template_file)}
  
  elev_mean_prj <- terra::project(
    elev_mean_region,
    lc_masked,
    method = "bilinear")
  
  elev_sd_prj <- terra::project(
    elev_sd_region,
    lc_masked,
    method = "bilinear")

  # calculate elevation coefficient of variation (cv)

  # elevation cv = elevation sd/absolute mean elevation
  # very small mean elevation values are floored to avoid unstable division
  # close to zero
  
  floor_m <- frescalo_environment$elevation_cv_floor_m
  
  denom <- abs(elev_mean_prj)
  denom[denom < floor_m] <- floor_m
  
  elev_cv_prj <- elev_sd_prj / denom
  
  if (isTRUE(frescalo_environment$save_projected_rasters)) {
    terra::writeRaster(
      elev_mean_prj,
      file.path(FrescaloInterPath, "elev_mean_region_prj.tif"),
      overwrite = TRUE)
    
    terra::writeRaster(elev_sd_prj,file.path(FrescaloInterPath, "elev_sd_region_prj.tif"),
      overwrite = TRUE)
    
    terra::writeRaster(
      elev_cv_prj,
      file.path(FrescaloInterPath, "elev_cv_region_prj.tif"),
      overwrite = TRUE)}
  
  # Extract elevation variables for each configured grid size
  
  for (gs in frescalo_grid$grid_sizes_km) {
    
    message("Processing elevation for ", gs, " km grid")
    
    grid_path <- file.path(
      FrescaloInterPath,
      paste0("grid_polys_", gs, "km.rds"))
    
    if (!file.exists(grid_path)) {
      stop("Grid polygon file not found: ", grid_path,
           "\nRun land-cover/grid creation first.")}
    
    grid_polys <- readRDS(grid_path)
    
    ext_sd <- terra::extract(
      elev_sd_prj,
      grid_polys,
      fun = mean,
      na.rm = TRUE)
    
    ext_mean <- terra::extract(
      elev_mean_prj,
      grid_polys,
      fun = mean,
      na.rm = TRUE)
    
    ext_cv <- terra::extract(
      elev_cv_prj,
      grid_polys,
      fun = mean,
      na.rm = TRUE)
    
    elev_tbl <- data.frame(
      site = as.character(grid_polys$grid_id[ext_sd$ID]),
      elev_sd = ext_sd[[2]],
      elev_mean = ext_mean[[2]],
      elev_cv = ext_cv[[2]])
    
    elev_tbl <- elev_tbl[!is.na(elev_tbl$elev_sd), ]
    
    saveRDS(elev_tbl[, c("site", "elev_sd")],
      file.path(FrescaloInterPath, paste0("elevation_sd_", gs, "km.rds")))
    
    saveRDS(elev_tbl[, c("site", "elev_cv")],
      file.path(FrescaloInterPath, paste0("elevation_cv_", gs, "km.rds")))
    
    saveRDS(elev_tbl,
      file.path(FrescaloInterPath, paste0("elevation_sd_mean_cv_", gs, "km.rds")))
    
    message("Saved elevation variables for ", gs, " km grid: ",
            nrow(elev_tbl), " cells")}}

gc()
sessionInfo()