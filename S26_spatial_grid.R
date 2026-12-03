#### S26: Prepare 10 km grid for climate variable and ecoregion creation
# this script: 
# loads the original 10 km grid polygons and keeps only locations in the final Frescalo occupancy estimates from S25
# This grid is used by S28-S32
# output is grid_sf_10km_frescalo_locations.rds

# packages
library(sf)
library(terra)
library(dplyr)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

out_dir <- file.path(root_dir, "Outputs", "S26_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# 10 km grid from S18.5
grid_polys <- readRDS(file.path(root_dir, "Outputs", "S18.5_outputs", "tables", "grid_polys_10km.rds"))

# Some saved terra objects need unpacking
grid_v <- if (inherits(grid_polys, "PackedSpatVector")) {
  terra::unwrap(grid_polys)
} else {grid_polys}

# Occupancy predictions from S25
p_occ <- readr::read_csv(file.path(root_dir, "Outputs", "S25_outputs", "tables", "p_occ_10km_k200_filtered.csv"),show_col_types = FALSE)

# identify the grid cells represented in Frescalo outputs
locations <- unique(as.character(p_occ$location))

grid_sf <- sf::st_as_sf(grid_v) %>%
  dplyr::mutate(location = as.character(grid_id))

# keep only grid cells represented in S25
grid_sf <- grid_sf %>%
  mutate(location = as.character(location)) %>%
  filter(location %in% locations)

# checks
stopifnot(inherits(grid_sf, "sf"),
          !anyDuplicated(grid_sf$location),
          !anyNA(locations),
          setequal(grid_sf$location, locations))

cat("Grid cells in final Frescalo output:", length(locations), "\n")
cat("Grid polygons retained:", nrow(grid_sf), "\n")

# save the 10km grid for use in S28-S32
saveRDS(grid_sf,file.path(out_tables, "grid_sf_10km_frescalo_locations.rds"))