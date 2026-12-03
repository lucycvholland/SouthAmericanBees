#### S32: spatial ecoregions
# This script uses the WWF terrestrial ecoregions layer to assign a predominant ecoregion to each grid cell for modelling (random effect)

# packages
library(sf)
library(terra)
library(dplyr)
library(rnaturalearth)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# output folders
out_dir <- file.path(root_dir, "Outputs", "S32_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")
dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# load the 10 km grid prepared in S26
grid_file <- file.path(root_dir, "Outputs", "S26_outputs", "tables","grid_sf_10km_frescalo_locations.rds")

grid_sf <- readRDS(grid_file) %>%
  dplyr::mutate(location = as.character(location))

# checks
stopifnot(inherits(grid_sf, "sf"),
          !anyDuplicated(grid_sf$location))

# read and clip ecoregions to south america
# WWF terrestrial ecoregions

eco_path <- file.path(data_dir, "wwf_terr_ecos.shp")

stopifnot(file.exists(eco_path))

ecoregions <- sf::st_read(eco_path) %>% sf::st_make_valid()

sa <- rnaturalearth::ne_countries(continent = "South America", returnclass = "sf") %>%
  st_union() %>%
  sf::st_make_valid()
if (st_crs(sa) != st_crs(ecoregions)) {
  sa <- st_transform(sa, st_crs(ecoregions))}

eco_sa <- ecoregions %>%
  st_crop(sa) %>%
  st_intersection(sa) %>%
  sf::st_make_valid()

# check crs
if (st_crs(eco_sa) != st_crs(grid_sf)) grid_sf <- st_transform(grid_sf, st_crs(eco_sa))

# Pick id & biome columns from WWF ecoregions
id_col    <- intersect(names(eco_sa), c("ECO_ID","ECO_ID_U","ECO_CODE","ECO_CODE_X"))[1]
biome_col <- intersect(names(eco_sa), c("BIOME","BIOME_NAME"))[1]

eco_sa <- eco_sa %>%
  dplyr::select(
    ECO_ID = dplyr::all_of(id_col),
    BIOME  = dplyr::all_of(biome_col)) %>%
  st_make_valid()

# transform and compute overlaps
crs_equal_area <- 8857
grid_8857 <- st_transform(grid_sf, crs_equal_area)
eco_8857  <- st_transform(eco_sa, crs_equal_area)

overlap_cells <- st_intersects(grid_8857, eco_8857)

# for each 10 km cell, intersect with all candidate ecoregions then compute intersection area int_area,
# and choose the ecoregion with the largest overlap (area-weighted assignment)
# return its ECO_ID and BIOME
pick <- lapply(seq_len(nrow(grid_8857)), function(i) {
  js <- overlap_cells[[i]]
  if (!length(js)) return(c(ECO_ID = NA, BIOME = NA))
  parts <- suppressWarnings(
    st_intersection(grid_8857[i, "location"], eco_8857[js, c("ECO_ID","BIOME")]))
  if (!nrow(parts)) return(c(ECO_ID = NA, BIOME = NA))
  parts$int_area <- st_area(parts)
  best <- parts[which.max(parts$int_area), c("ECO_ID","BIOME")] %>% #assign the grid cell to the ecoregion that covers the most area
    st_drop_geometry()
  unlist(best[1,], use.names = TRUE)})

eco_pick <- do.call(rbind, pick) %>% 
  as.data.frame() %>%
  mutate(location = as.character(grid_sf$location))
head(eco_pick)
unique(eco_pick$BIOME)

grid_sf_ec <- grid_sf %>%
  mutate(location = as.character(location)) %>%
  left_join(eco_pick, by = "location") %>%
  mutate(BIOME = factor(BIOME))

ecoregion_table <- grid_sf_ec %>%
  st_drop_geometry() %>%
  transmute(location = as.character(location),
            BIOME    = droplevels(BIOME))

# save the main dataframes in a standardised format for downstream modelling
ecoregions_by_cell_10km <- ecoregion_table %>%
  dplyr::mutate(location = as.character(location)) %>%
  dplyr::distinct(location, .keep_all = TRUE)
# save
saveRDS(grid_sf_ec, file.path(out_tables, "grid_sf_ecoregions_10km.rds"))

saveRDS(ecoregion_table, file.path(out_tables, "ecoregion_table_10km.rds"))

saveRDS(ecoregions_by_cell_10km, file.path(out_tables, "ecoregions_by_cell_10km.rds"))

