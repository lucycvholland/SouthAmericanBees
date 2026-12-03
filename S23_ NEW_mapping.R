## S23_NEW_fres_map.R
## Author: Lucy Holland
## Aim: Map frescalo scaling outputs (e.g. alpha, spnum_out) on the 10 km grid
##     using Colin Harrower’s fres_map() helper
## upstream inputs:
##  S18.5 / S19: grid_polys_10km.rds(dir: Data cleaning pipeline/Frescalo/intermediate)
##  S20: updated_locs_10km_k200_Phi_R.csv (dir: output/frescalo_scaling)
##############################################################################

# libraries
library(sf)
library(dplyr)
library(readr)

# directories
root_dir <- getwd()

# inputs
inter_dir <- file.path(root_dir, "Outputs", "S18.5_outputs", "tables")
scale_dir <- file.path(root_dir, "Outputs", "S20_outputs", "tables")

# outputs
out_dir <- file.path(root_dir, "Outputs", "S23_outputs")
out_plots <- file.path(out_dir, "plots")

dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# description of paramters and function from Colin harrower (adapted slightly to fix an error with refernece to sf_loc (we have fres_sf))

#' Map output from frescalo model
#'
#' @param fres_sf A frescalo results table as an `sf` object where the locations
#'   have been assigned with sf geometries (e.g. `POLYGON`, `POINT`). If the
#'   object passed to `fres_sf` has a single non-geometry column that is the
#'   column that will be used to colour the points/polygons, otherwise you will
#'   need to specify the name of the specific column to be used for this purpose
#'   in `zcol`
#' @param zcol The name of the column in `fres_sf` to be used for the plotting.
#'   The default `zcol = NULL` assumes that `fres_sf` will have a single
#'   non-geometry column that will be used, otherwise an error will be returned
#'   unless you specify a column name.
#' @param over_bd An `sf` geometry only object that you wish to overlay on top
#'   of the map (e.g. a country boundary). The default `over_bd = NULL` assumes
#'   no overlay.
#' @param over_args A list of additional arguments that will be passed to the
#'   `sf plot()` function used to add `over_bd` to the map (if `over_bd` is not
#'   `NULL`). The default `over_args = NULL` assumes no additional arguments
#' @param ... Additional arguments that will be passed to the `sf plot` function
#'   used to plot `fres_sf`. For instance `breaks = "quantile"` can be used to
#'   changes the breaks style to quantile based breaks.
#'
#' @return NULL
#' @export
#'
#' @description This plotting fun
#'
#' @seealso [sf][plot.sf()]
#'
#' @examples
fres_map <- function(fres_sf, zcol = NULL, over_bd = NULL, over_args = NULL, ...) {
  # If zcol not specified, require a single non-geometry column
  if (is.null(zcol)) {
    if (ncol(sf::st_drop_geometry(fres_sf)) != 1) {
      stop("fres_sf has multiple non-geometry columns; please specify zcol.")
    }
  } else {
    fres_sf <- fres_sf[, zcol, drop = FALSE]
  }
  
  # Base sf plot
  plot(fres_sf, reset = FALSE, ...)
  
  # Optional overlay
  if (!is.null(over_bd)) {
    do.call(plot, args = c(list(x = over_bd, add = TRUE), over_args))
  }
}

# load grid polygons (10 km) and make sf
grid_polys <- readRDS(file.path(inter_dir, "grid_polys_10km.rds"))
grid_sf    <- st_as_sf(grid_polys) %>%
  st_transform(4326) %>%
  mutate(location = as.character(grid_id))

# load locs (S20 scaling output)
scaling_table <- readRDS(file.path(scale_dir, "main_scaling.rds"))

locs <- readr::read_csv(file.path(scale_dir, scaling_table$locs_file),
  show_col_types = FALSE) %>%
  dplyr::mutate(location = as.character(location))

# join locs onto grid
grid_locs <- grid_sf %>%
  left_join(locs, by = "location")
# check
summary(grid_locs)

# filter to focal cells
grid_locs_focal <- grid_locs %>%
  filter(!is.na(alpha))

# map alpha (effort correction)
fres_map(
  fres_sf = grid_locs_focal,
  zcol    = "alpha",
  pch     = 25,   # solid circles
  cex     = 2     # 2x default size
)
# clearer map
fres_map(
  fres_sf = grid_locs_focal,
  zcol    = "alpha",
  border  = NA,   # no borders, solid tiles
  lwd     = 0.1   # border width if you keep borders
)

# centroids of focal grid cells
grid_locs_centroids <- grid_locs_focal %>%
  st_centroid()

# map alpha using points
fres_map(
  fres_sf = grid_locs_centroids,
  zcol    = "alpha",
  pch     = 16,
  cex     = 1.0  
)

# Map spnum_out (expected richness after scaling)
fres_map(
  fres_sf = grid_locs_centroids,
  zcol    = "spnum_out",
  pch     = 16,
  cex     = 1.0
)