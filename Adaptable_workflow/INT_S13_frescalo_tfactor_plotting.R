################################################################################
## INT_S13_frescalo_tfactor_plotting.R
## Provides a helper function plot_tfactor() to plot time-series of Frescalo tFactors (with error bars) for individual species across time bins, based on the trend outputs
## Uses code from Colin Harrower's github
################################################################################
source("INT_S6_frescalo_setup.R")

# Load packages

required_packages <- c(
  "dplyr",
  "readr")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)}
  library(pkg, character.only = TRUE)}

dir.create(FrescaloFigurePath, recursive = TRUE, showWarnings = FALSE)

# functions and description
#' Plot tFactors for a single species
#' @param sp_trend results from `trend` output of frescalo for a single species.
#' @param ylab The y axis label
#' @param xlab The x axis label
#' @param ylim The limits for the y axis. The default ylim = NULL will set these
#'   based on the range of the TFactors +- SD
#' @param ... Any other arguments to be passed to `plot()` and or `arrows()`
#'   functions used to create the plot or add the error bars
#'
#' @description Produces a time factor (tFactor) plot for a given species. The
#'   time factor plot shows the tFactor estimated for each time period. Error
#'   bars are used to indicate the Standard Deviation around each tFactor.
#'
#'   Note this function expects trend data for a single species and will produce
#'   a single plot for that species. If you want to plot tFactor plots for all
#'   species you need write code to open a plotting device and then loop or run
#'   through all species subsetting the data and fitting this function then
#'   closing the plotting device.

# define the function 
plot_tfactor = function(sp_trend, ylab = "Relative Frequency", xlab = "Time", ylim = NULL, ...){
  if(is.null(ylim)){
    ylim = range(c(sp_trend$tFactor-sp_trend$StDev,sp_trend$tFactor+sp_trend$StDev),  na.rm = TRUE)
  }
  plot(sp_trend[,c("time","tFactor")],ylim = ylim, main = sp_trend$species[1], ylab = ylab, xlab = xlab, xaxt = "n",...)
  axis(1, at = sort(unique(sp_trend$time)))
  arrows(x0=sp_trend$time, x1=sp_trend$time, y0=sp_trend$tFactor-sp_trend$StDev, y1=sp_trend$tFactor+sp_trend$StDev, code = 3, angle = 90,length = 0.05,...)
}

# Load tFactor outputs

# The trend script saves one tFactor file per time bin
# load either: tFactor_T1.csv etc or tFactor_T1_filtered.csv

time_labels <- frescalo_trends$time_labels

if (frescalo_tfactor_plots$trend_output_type == "filtered") {
  suffix <- "_filtered"} else {
  suffix <- ""}

trend_list <- list()

for (tb in time_labels) {
  
  trend_file <- file.path(FrescaloTrendPath,
    paste0("tFactor_", tb, suffix, ".csv"))
  
  if (!file.exists(trend_file)) {
    stop("Missing tFactor file: ", trend_file, "\nRun the Frescalo trend script first.")}
  
  trend_list[[tb]] <- readr::read_csv(
    trend_file,
    show_col_types = FALSE) %>%
    dplyr::mutate(time_bin = tb)}

trend_all <- dplyr::bind_rows(trend_list)


# prepare numeric time column for plot_tfactor()
# plot_tfactor() expects the x-axis time variable to be numeric

# The frescalo trend outputs may contain time labels such as T1, T2, T3
# convert those labels to numeric positions eg T1 -> 1

trend_all_num <- trend_all %>%
  dplyr::mutate(
    time_bin = as.character(time),
    time = as.numeric(factor(time, levels = time_labels)))

# plot selected species

if (isTRUE(frescalo_tfactor_plots$make_tfactor_plots)) {
  
  species_to_plot <- frescalo_tfactor_plots$species_to_plot
  
  missing_species <- setdiff(species_to_plot, unique(trend_all_num$species))
  
  if (length(missing_species) > 0) {
    warning("These requested species are not in the trend output and will be skipped: ",
      paste(missing_species, collapse = ", "))}
  
  species_to_plot <- intersect(species_to_plot, unique(trend_all_num$species))
  
  for (sp_name in species_to_plot) {message("Plotting tFactors for: ", sp_name)
    
    sp_trend <- trend_all_num %>%
      dplyr::filter(species == sp_name) %>%
      dplyr::arrange(time)
    
    if (nrow(sp_trend) == 0) {
      next}
    
    # Reset plotting parameters
    
    par(mfrow = c(1, 1))
    par(mar = c(5.1, 4.1, 4.1, 2.1))
    
    if (isTRUE(frescalo_tfactor_plots$plot_to_screen)) { # show the tFactor plot for the current species in the RStudio plot pane
      plot_tfactor(sp_trend)}
    
    if (isTRUE(frescalo_tfactor_plots$save_plots)) { # save as pdf
      # replace anything that is not a letter, number, or underscore with an underscore for species names 
      safe_sp_name <- gsub("[^A-Za-z0-9_]+", "_", sp_name)
      
      out_pdf <- file.path(
        FrescaloFigurePath,
        paste0("tfactor_", safe_sp_name, suffix, ".pdf")) # full file path for the pdf 
      
      grDevices::pdf( # starts the graphics device driver for producing PDF graphics
        out_pdf,
        width = frescalo_tfactor_plots$plot_width,
        height = frescalo_tfactor_plots$plot_height)
      
      plot_tfactor(sp_trend)
      
      grDevices::dev.off()}}}

# save combined trend table used for plotting
readr::write_csv(trend_all,
  file.path(FrescaloFigurePath, paste0("tfactor_plotting_input", suffix, ".csv")))
