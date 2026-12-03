################################################################################
## S11: Transition from BeeBDC cleaning to Frescalo
## Aim
##   Prepare cleaned South American bee occurrence records for Frescalo
##
## Input files
##   - Data/check_time_noDup.csv
##   - Data/grid_polys_10km.rds
##
## Output files
##   - Outputs/S11_outputs/tables/myData_10km_preApis.csv
##   - Outputs/S11_outputs/tables/myData_10km.csv
################################################################################

# packages
library(dplyr)
library(readr)
library(sf)
library(terra)
library(rnaturalearth)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

out_dir <- file.path(root_dir, "Outputs", "S11_outputs")
out_tables <- file.path(out_dir, "tables")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)

# input files
occ_file <- file.path(data_dir, "check_time_noDup.csv")
grid_file <- file.path(data_dir, "grid_polys_10km.rds")

# load S8 occurrences
occ <- readr::read_csv(occ_file, show_col_types = FALSE) # should have 293309 records

# restrict study period to 1970-2019
occ <- occ %>% dplyr::filter(year >= 1970, year <= 2019) # should have 190970 rows
n_year <- nrow(occ)

# Restrict to South America

occ_sf <- sf::st_as_sf(occ,coords = c("decimalLongitude", "decimalLatitude"),crs = 4326,remove = FALSE)

south_america <- rnaturalearth::ne_countries(continent = "South America",returnclass = "sf")

occ_sa <- suppressWarnings(sf::st_intersection(occ_sf, south_america)) # should be 184812

# remove missing species names and dates

occ_complete <- occ_sa %>%dplyr::filter(!is.na(species), !is.na(eventDate))
n_complete <- nrow(occ_complete) # sould be 138465

# Remove intoduced bombus species 
introduced_bombus <- c("Bombus ruderatus", "Bombus terrestris")

print(occ_complete %>%
        sf::st_drop_geometry() %>%
        dplyr::filter(species %in% introduced_bombus) %>%
        dplyr::count(species))

occ_ready <- occ_complete %>%
  dplyr::filter(!species %in% introduced_bombus) # should be 138220

# Load the 10km grid
# The grid was created in S18.5 using ESRI:102033

grid_polys <- readRDS(grid_file)
grid_sf <- sf::st_as_sf(grid_polys) # should have 735672

# assign records to 10km cells

# original projection
occ_5880 <- sf::st_transform(occ_ready,crs = 5880)

# transformation to the 10 km grid CRS
occ_grid <- sf::st_transform(occ_5880,sf::st_crs(grid_sf))

# original point-in-polygon spatial join
occ_joined <- sf::st_join(
  occ_grid,
  grid_sf["grid_id"],
  join = sf::st_within,
  left = FALSE)

# pre-apis filtering dataset
myData_preApis <- occ_joined %>%
  sf::st_drop_geometry() %>%
  dplyr::transmute(
    taxa = as.character(species),
    site = as.character(grid_id),
    year = as.integer(year))

cat("Records after grid assignment:", nrow(myData_preApis), "\n") # should be 138220

# remove Apis melifera (managed honey bees)
n_apis <- sum(myData_preApis$taxa == "Apis mellifera") # 6203 records

myData <- myData_preApis %>% dplyr::filter(taxa != "Apis mellifera")

nrow(myData) # 132017
dplyr::n_distinct(myData$taxa) # 1060
dplyr::n_distinct(myData$site) # 3463

# final checks!!
stopifnot(
  nrow(occ) == 190970,
  nrow(occ_sa) == 184812,
  n_complete == 138465,
  nrow(occ_ready) == 138220,
  nrow(myData_preApis) == 138220,
  n_apis == 6203,
  nrow(myData) == 132017,
  dplyr::n_distinct(myData$taxa) == 1060,
  dplyr::n_distinct(myData$site) == 3463,
  !anyNA(myData))

# save the validated inputs for frescalo

readr::write_csv(myData_preApis, file.path(out_tables, "myData_10km_preApis.csv"))

readr::write_csv(myData, file.path(out_tables, "myData_10km.csv"))
