##############################################################################
## S12_INT_frescalo_mapping.R
## Map frescalo scaling outputs (e.g. alpha, spnum_out) on the 10 km grid
##     using Colin Harrower’s fres_map() helper
##############################################################################
source("INT_S6_frescalo_setup.R")

# functions
# description of paramters and function from Colin harrower (adapted slightly to fix an error with reference to sf_loc (we have fres_sf))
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

# parameters
g <- frescalo_grid$main_grid_km
k <- frescalo_neighbourhood$k_main

if (frescalo_neighbourhood$n_sim_rule == "half_k") {
  n <- as.integer(floor(k / 2))} else {
  n <- frescalo_neighbourhood$n_sim_main}

R_star <- frescalo_scaling$R_star

# Load grid polygons

# These grid polygons should have been created by the environmental feature
# script and should use the same grid_id values used in myData and weights

grid_file <- file.path(FrescaloInterPath, sprintf("grid_polys_%dkm.rds", g))

if (!file.exists(grid_file)) {
  stop("Grid file not found: ", grid_file,
       "\nRun the Frescalo environmental-feature script first")}

grid_polys <- readRDS(grid_file)

grid_sf <- sf::st_as_sf(grid_polys) %>%
  sf::st_transform(frescalo_grid$crs_wgs84) %>%
  dplyr::mutate(location = as.character(grid_id))

# Load S10 location level scaling output

# The S10 output filename includes phi which may vary if phi is calculated
# automatically (so search for the matching grid size, k, and R_star)

locs_file <- list.files(FrescaloScalingPath,
  pattern = sprintf("^updated_locs_%dkm_k%d_.*R%.4f\\.csv$", g, k, R_star),
  full.names = TRUE)

if (length(locs_file) > 1) {
  warning("More than one matching locs file found. Using the first:\n", locs_file[1])}

locs <- readr::read_csv(locs_file[1], show_col_types = FALSE) %>%
  dplyr::mutate(location = as.character(location))

# Save the actual input file used

message("Using locs file: ", locs_file[1])

# Join Frescalo scaling outputs to grid

grid_locs <- grid_sf %>% dplyr::left_join(locs, by = "location")

# Keep only focal cells that have Frescalo scaling outputs
# (these are usually cells with non-NA alpha values)

grid_locs_focal <- grid_locs %>% dplyr::filter(!is.na(alpha))

# convert polygons to centroids for point mapping

if (frescalo_mapping$map_geometry == "centroids") {
  grid_locs_to_map <- grid_locs_focal %>%
    sf::st_centroid()} else {
  grid_locs_to_map <- grid_locs_focal}

# map selected frescalo variables

if (isTRUE(frescalo_mapping$make_maps)) {
  
  variables_to_map <- frescalo_mapping$variables_to_map
  
  missing_vars <- setdiff(variables_to_map, names(grid_locs_to_map))
  
  if (length(missing_vars) > 0) {
    warning(
      "These requested mapping variables are missing and will be skipped: ",
      paste(missing_vars, collapse = ", "))
    
    variables_to_map <- setdiff(variables_to_map, missing_vars)}
  
  for (z in variables_to_map) {
    
    message("Mapping Frescalo variable: ", z)
    
    out_pdf <- file.path(
      FrescaloFigurePath,
      sprintf("frescalo_map_%s_%dkm_k%d.pdf", z, g, k))
    
    grDevices::pdf(out_pdf, width = 8, height = 8)
    
    if (z == "alpha" && !is.null(frescalo_mapping$alpha_breaks)) {
      
      fres_map(
        fres_sf = grid_locs_to_map,
        zcol = z,
        border = NA,
        lwd = 0.1,
        breaks = frescalo_mapping$alpha_breaks,
        main = sprintf("Frescalo %s (%d km, k = %d)", z, g, k)) } else {
      
      fres_map(
        fres_sf = grid_locs_to_map,
        zcol = z,
        border = NA,
        lwd = 0.1,
        main = sprintf("Frescalo %s (%d km, k = %d)", z, g, k))}
    
    grDevices::dev.off()}}

# alpha summary table

# alpha is the site-level recording-effort correction factor estimated by
# frescalo scaling. High alpha values can indicate poorly sampled cells or cells
# requiring stronger correction

if ("alpha" %in% names(locs)) {
  
  alpha_summary <- locs %>%
    dplyr::summarise(
      min_alpha = min(alpha, na.rm = TRUE),
      q1_alpha  = stats::quantile(alpha, 0.25, na.rm = TRUE),
      med_alpha = stats::median(alpha, na.rm = TRUE),
      q3_alpha  = stats::quantile(alpha, 0.75, na.rm = TRUE),
      max_alpha = max(alpha, na.rm = TRUE),
      n_sites   = dplyr::n(),
      n_alpha_na = sum(is.na(alpha)))
  
  readr::write_csv(alpha_summary,
    file.path(FrescaloFigurePath, sprintf("alpha_summary_%dkm_k%d.csv", g, k)))}

# alpha vs record count diagnostic

# This checks whether alpha is related to the number of records per site
# you might expect sites with fewer records to require stronger correction

if (isTRUE(frescalo_mapping$make_alpha_record_plot)) {
  
  myData_file <- file.path(
    FrescaloInputPath,
    sprintf("myData_%dkm.csv", g))
  
  if (file.exists(myData_file) && "alpha" %in% names(locs)) {
    
    myData <- readr::read_csv(
      myData_file,
      show_col_types = FALSE) %>%
      dplyr::mutate(site = as.character(site))
    
    site_effort <- myData %>%
      dplyr::count(site, name = "n_records") %>%
      dplyr::rename(location = site)
    
    p_alpha_records <- locs %>%
      dplyr::left_join(site_effort, by = "location") %>%
      ggplot2::ggplot(ggplot2::aes(x = n_records, y = alpha)) +
      ggplot2::geom_point(alpha = 0.3) +
      ggplot2::scale_x_log10() +
      ggplot2::theme_classic() +
      ggplot2::labs(
        title = sprintf("Alpha vs number of records per site (%d km, k = %d)", g, k),
        x = "Number of records per site",
        y = "Frescalo alpha")
    
    ggplot2::ggsave(
      filename = file.path(FrescaloFigurePath, sprintf("alpha_vs_records_%dkm_k%d.pdf", g, k)),
      plot = p_alpha_records,
      width = 7,
      height = 5)}}

# high alpha sites table 

if (isTRUE(frescalo_mapping$save_high_alpha_sites) && "alpha" %in% names(locs)) {
  
  high_alpha_sites <- locs %>%
    dplyr::arrange(dplyr::desc(alpha)) %>%
    dplyr::slice_head(n = frescalo_mapping$n_high_alpha_sites)
  
  readr::write_csv(
    high_alpha_sites,
    file.path(
      FrescaloFigurePath,
      sprintf("high_alpha_sites_%dkm_k%d.csv", g, k)))}