#### S29: Temperature extremes (Tmax anomaly)
## Aim
##   Calculate a temperature-extremes index for each 10 km grid cell and
##   time bin (T1/T2/T3), following Outhwaite et al. (2022)
##     - For each year: take the mean of the 3 hottest months (from CRU tmx)
##     - For each bin: average that annual extreme metric across years in the bin
##     - Baseline (1901–1930): pool the top 3 hottest months per year and compute
##       mean and sd across pooled values
##     - Compute anomaly and standardised anomaly per bin
##   Also compute change between T3 and T1 for downstream modelling
##
## Inputs
##   - CRU monthly maximum temperature NetCDF (tmx), 1901–2019
##   - grid_sf_10km_frescalo_locations.rds (S32- 10 km polygons)
##
## Outputs
##   - grid_tmax_anoms.rds
##   - tmax_bins_10km.rds
##   - tmax_delta_T3minusT1_10km.rds

# packages
library(raster)
library(sf)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(exactextractr)
library(snow)
library(parallel)
library(rnaturalearth)
library(patchwork)
library(terra)

# Temperature extremes
# maximum temperature anomaly 

# output folders and directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# input from S26
grid_file <- file.path(root_dir, "Outputs", "S26_outputs", "tables",
  "grid_sf_10km_frescalo_locations.rds")

# original climate input
nc_tmx <- file.path(
  data_dir, "cru_ts4.04.1901.2019.tmx.dat.nc")

# outputs
out_dir <- file.path(root_dir, "Outputs", "S29_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# load the 10km grid prepared in S26
# select grid_sf_10km_frescalo_locations.rds from S26_outputs
grid_sf <- readRDS(grid_file) %>% dplyr::mutate(location = as.character(location))

# Function: Calculate extreme temperature anomaly (based on Outhwaite et al.,2022)

# This function calculates the maximum temperature anomaly for each polygon
# (10x10 km grid cell). For each year, it computes the mean of the 3 hottest
# months (based on polygon mean monthly tmx). It then averages across years
# within each time bin (T1/T2/T3).
#
# Baseline (1901–1930): compute distribution of hottest month values
# (3 hottest months per year pooled) -> mean_baseline_mx, sd_baseline_mx.
# Anomaly per bin: max_temp_bin - mean_baseline_mx
# standardised: anomaly/sd_baseline_mx

calculate_exttempanom_bins <- function(x, tmx, tmx1901_1930, time_bins, id_col = "location"){
  
  if(!inherits(x, "sf")) stop("x must be an sf object (polygons)")
  if(is.na(sf::st_crs(x))) stop("x has no CRS. Set st_crs(x) before running")
  # ensure polygons use the same CRS as the CRU Tmax raster
  r_crs <- sf::st_crs(terra::crs(tmx))
  
  if (!isTRUE(sf::st_crs(x) == r_crs)) {
    x <- sf::st_transform(x, r_crs)
  }
  
  
  nCores <- parallel::detectCores()
  st1 <- Sys.time()
  cl <- snow::makeCluster(max(1, nCores - 1)) # create a parallel cluster using all but one core
  
  snow::clusterExport(cl, list = c("x","tmx","tmx1901_1930","time_bins","id_col"), envir = environment())
  snow::clusterEvalQ(cl, { library(raster); library(sf); library(exactextractr) })
  
  top3_mean <- function(v){ 
    v <- v[!is.na(v)] # given 12 monthly values for a year
    if(length(v) < 3) return(NA_real_) #NA if less than 3
    mean(sort(v, decreasing = TRUE)[1:3]) # otherwise mean of the hottest 3 months 
  }
  # run the function for each polygon index i in parallel
  temperatureVars <- data.frame(t(snow::parSapply(
    cl = cl, X = 1:nrow(x),
    FUN = function(i){
      
      loc_id <- as.character(x[[id_col]][i]) # extract polygon ID (location) for joining later
      
      # for polygon i, for each baseline month layer compute area-weighted mean
      # we use area-weighted means because 10km grid polygons can overlap multiple CRU cells
      # and avoids sensitivity to edge effects especially near coasts
      base_df   <- exactextractr::exact_extract(tmx1901_1930, x[i,], "mean")
      base_vals <- as.numeric(base_df[1, ]) # convert to a numeric vector
      # if the baseline is completely missing for that polygon (eg polygon overlaps only NA raster cells) then return NAs for all bins
      if(all(is.na(base_vals))){
        out <- c(
          location = loc_id,
          mean_baseline_mx = NA_real_,
          sd_baseline_mx = NA_real_)
        for(bin in names(time_bins)){
          out <- c(out, setNames(c(NA,NA,NA),
                                 c(paste0("max_temp_", bin),
                                   paste0("tmax_anomaly_", bin),
                                   paste0("StdTmaxAnomaly_", bin))))
        }
        return(out)
      }
      
      base_names <- sub("^X([0-9]{4}\\.[0-9]{2}).*$", "\\1", names(tmx1901_1930)) # convert layer names like X1901.01.16 into 1901.01 and remove month
      base_years <- unique(sub("\\..*", "", base_names)) # vector of baseline years
      # For each baseline year: 12 monthly polygon means, take the top 3 hottest and append them to max_vals
      max_vals <- c()
      for(yr in base_years){
        idx <- which(sub("\\..*", "", base_names) == yr)
        v <- base_vals[idx]
        v <- v[!is.na(v)]
        if(length(v) >= 3) max_vals <- c(max_vals, sort(v, decreasing = TRUE)[1:3])
      }
      # baseline stats (mean and sd of pooled top 3 month values)
      mean_baseline_mx <- mean(max_vals, na.rm = TRUE)
      sd_baseline_mx   <- sd(max_vals, na.rm = TRUE)
      if(!is.finite(sd_baseline_mx) || sd_baseline_mx <= 0) sd_baseline_mx <- NA_real_ # if sd is invalid or zero, set to NA so not dividing by 0
      
      # polygon monthly means (1901–2019)
      # extract polygon mean for every month in the full period
      all_df   <- exactextractr::exact_extract(tmx, x[i,], "mean")
      all_vals <- as.numeric(all_df[1, ])
      all_names <- sub("^X([0-9]{4}\\.[0-9]{2}).*$", "\\1", names(tmx)) # YYYY.MM
      all_years <- sub("\\..*", "", all_names) # YYYY
      
      # keep baseline stats in output
      out <- c(location = loc_id,
               mean_baseline_mx = mean_baseline_mx,
               sd_baseline_mx = sd_baseline_mx)
      
      # for each time bin: compute bin extreme metric and anomalies
      for(bin in names(time_bins)){
        yrs <- as.character(time_bins[[bin]])
        
        keep <- all_years %in% yrs # all months belonging to yeras in the time bin
        if(!any(keep)){
          max_temp <- NA_real_ # if no months exist
        } else {
          vals <- all_vals[keep] # monthly polygon means in this bin
          nms  <- all_names[keep] # year.month labels
          yrs2 <- unique(sub("\\..*", "", nms)) # distinct years present
          # for each year in the bin (1) take the polygon mean tmx for the 12 months and
          # (2) compute the mean of the hottest 3 months (top3_mean),
          # then average that annual extreme metric across years in the bin
          yr_vals <- sapply(yrs2, function(yr){
            v <- vals[grepl(paste0("^", yr, "\\."), nms)]
            top3_mean(v)
          })
          max_temp <- if (all(is.na(yr_vals))) NA_real_ else mean(yr_vals, na.rm = TRUE)
        }
        # compute anomalies
        tmax_anomaly <- max_temp - mean_baseline_mx
        StdTmaxAnomaly <- ifelse(is.na(sd_baseline_mx), NA_real_, tmax_anomaly / sd_baseline_mx)
        # add to output with bin specific names
        out <- c(out,
                 setNames(c(max_temp, tmax_anomaly, StdTmaxAnomaly),
                          c(paste0("max_temp_", bin),
                            paste0("tmax_anomaly_", bin),
                            paste0("StdTmaxAnomaly_", bin))))
      }
      
      out
    }
  )))
  # end parallel
  snow::stopCluster(cl)
  print(Sys.time() - st1)
  
  # type coercion
  temperatureVars$location <- as.character(temperatureVars$location)
  num_cols <- setdiff(names(temperatureVars), "location")
  for(cc in num_cols) temperatureVars[[cc]] <- as.numeric(temperatureVars[[cc]])
  
  temperatureVars
}
# end of function

# read CRU monthly maximum temperature
tmx <- terra::rast(nc_tmx, subds = "tmx")

# confirm months
stopifnot(terra::nlyr(tmx) == 1428)

# use the actual netcdf time metadata for year/month labels
dates_tmx <- as.Date(terra::time(tmx))

stopifnot(length(dates_tmx) == terra::nlyr(tmx),!anyNA(dates_tmx))

# preserve layer naming required by the tmax function
names(tmx) <- paste0("X", format(dates_tmx, "%Y.%m"))

# baseline 1901–1930 = first 360 months
tmx1901_1930 <- tmx[[1:360]]

# define time bins
time_bins <- list(
  T1 = 1970:1988,
  T2 = 1989:2001,
  T3 = 2002:2019)

# run function to calculate anomaly per polygon per bin
# output is one row per polygon with columns for each bin
anom_res <- calculate_exttempanom_bins(
  x = grid_sf,
  tmx = tmx,
  tmx1901_1930 = tmx1901_1930,
  time_bins = time_bins,
  id_col = "location")

# join results back to grid_sf
grid_tmax <- st_drop_geometry(grid_sf) %>%
  left_join(anom_res, by="location")

# summaries
summary(grid_tmax$max_temp_T3)
summary(grid_tmax$StdTmaxAnomaly_T3)

# change in temp between T3 and T1
grid_tmax$Delta_StdTmaxAnomaly_T3_T1 <- grid_tmax$StdTmaxAnomaly_T3 - grid_tmax$StdTmaxAnomaly_T1
summary(grid_tmax$Delta_StdTmaxAnomaly_T3_T1)
# not standardised
grid_tmax$Delta_rawTmaxAnomaly_T3_T1 <- grid_tmax$tmax_anomaly_T3 - grid_tmax$tmax_anomaly_T1
summary(grid_tmax$Delta_rawTmaxAnomaly_T3_T1)


# mapping
# join anomalies to grid_sf
# also include the T3-T1 change for the delta map
grid_sf2 <- grid_sf %>%
  left_join(anom_res, by = "location") %>%
  mutate(Delta_StdTmaxAnomaly_T3_T1 =
           StdTmaxAnomaly_T3 - StdTmaxAnomaly_T1)

# plotting dataframe with xy
pts <- st_point_on_surface(grid_sf2) # one point per polygon for tile plots

plot_df <- grid_sf2 %>%
  mutate(geometry_pt = st_geometry(pts)) %>%
  mutate(x = st_coordinates(geometry_pt)[,1],
         y = st_coordinates(geometry_pt)[,2]) %>%
  st_drop_geometry()

# south america
ne <- ne_countries(scale = "medium", returnclass = "sf")

sa_outline <- ne %>%
  dplyr::filter(continent == "South America")

# South America bbox from natural earth outline
sa_bbox <- sf::st_bbox(sa_outline)

sa_xlim <- c(sa_bbox["xmin"], sa_bbox["xmax"])
sa_ylim <- c(sa_bbox["ymin"], sa_bbox["ymax"])

# standardised anomaly (T3)
# choose column
plot_data2 <- plot_df[, c("x","y","StdTmaxAnomaly_T3")]
names(plot_data2) <- c("x","y","StdAnom")

# breaks/colours/labels
brks2 <- c(-0.8,-0.2,-0.1,0,0.1,0.5,0.75,1,1.5,3,5)
cols2 <- c(rev(brewer.pal(n = 8, name = "Greens"))[5:8],
           (brewer.pal(n = 8, name = "Purples"))[4:6],
           (brewer.pal(n = 8, name = "Oranges"))[3:5])
labs2 <- c("-0.8 : -0.2","-0.2 : -0.1","-0.1 : 0",
           "0 : 0.1","0.1 : 0.5","0.5 : 0.75","0.75 : 1","1 : 1.5","1.5 : 3", "> 3")

plot_data2$bins <- cut(plot_data2$StdAnom,
                       breaks = brks2,
                       labels = labs2,
                       include.lowest = TRUE)

maxanom_map <- ggplot(plot_data2[!is.na(plot_data2$StdAnom),]) +
  geom_tile(aes(x = x, y = y, fill = bins),
            width = 0.6, height = 0.6, na.rm = TRUE) +
  # natural earth South America outline
  geom_sf(data = sa_outline,
          fill = "transparent",
          colour = "darkgrey",
          linewidth = 0.3,
          inherit.aes = FALSE) +
  
  scale_fill_manual(values = cols2, drop = FALSE) +
  coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
  labs(fill = "Standardised\nTemperature\nAnomaly") +
  ggtitle("Standardised Tmax anomaly (T3 vs 1901–1930 baseline)") +
  theme_bw() +
  theme(text = element_text(size = 10),
        legend.position = "right",
        legend.key.width = grid::unit(0.5, "cm"),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank())

maxanom_map
# save
ggsave(filename = file.path(out_plots, "MAP_StdTmaxAnomaly_T3.png"),plot = maxanom_map, width = 8.5, height = 4)

# T1
plot_data1 <- plot_df[, c("x","y","StdTmaxAnomaly_T1")]
names(plot_data1) <- c("x","y","StdAnom")

plot_data1$bins <- cut(plot_data1$StdAnom,
                       breaks = brks2,
                       labels = labs2,
                       include.lowest = TRUE)

maxanom_map_T1 <- ggplot(plot_data1[!is.na(plot_data1$StdAnom),]) +
  geom_tile(aes(x = x, y = y, fill = bins),
            width = 0.6, height = 0.6, na.rm = TRUE) +
  geom_sf(data = sa_outline,
          fill = "transparent",
          colour = "darkgrey",
          linewidth = 0.3,
          inherit.aes = FALSE) +
  scale_fill_manual(values = cols2, drop = FALSE) +
  coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
  labs(fill = "Standardised\nTemperature\nAnomaly") +
  ggtitle("Standardised Tmax anomaly (T1 vs 1901–1930 baseline)") +
  theme_bw() +
  theme(text = element_text(size = 10),
        legend.position = "right",
        legend.key.width = grid::unit(0.5, "cm"),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank())

maxanom_map_T1

# checks
summary(grid_tmax$StdTmaxAnomaly_T1)
summary(grid_tmax$StdTmaxAnomaly_T3)

summary(grid_tmax$tmax_anomaly_T1)
summary(grid_tmax$tmax_anomaly_T3)

# T1 histogram
p_hist_T1 <- ggplot(grid_tmax) +
  geom_histogram(aes(x = StdTmaxAnomaly_T1), bins = 50) +
  theme_bw() +
  ggtitle("Histogram of StdTmaxAnomaly values (T1)")

p_hist_T1
ggsave(filename = file.path(out_plots, "HIST_StdTmaxAnomaly_T1.png"),plot = p_hist_T1, width = 7, height = 4)

# T3 histogram
p_hist_T3 <- ggplot(grid_tmax) +
  geom_histogram(aes(x = StdTmaxAnomaly_T3), bins = 50) +
  theme_bw() +
  ggtitle("Histogram of StdTmaxAnomaly values (T3)")

p_hist_T3
ggsave(filename = file.path(out_plots, "HIST_StdTmaxAnomaly_T3.png"),plot = p_hist_T3,width = 7, height = 4)

#panes 

map_T1_anom <- maxanom_map_T1 +
  theme(legend.position = "none") +
  labs(title = NULL)

map_T3_anom <- maxanom_map +
  theme(legend.position = "none") +
  labs(title = NULL)

# new legend
legend_plot <- maxanom_map +
  theme(
    legend.position = "right",
    plot.title = element_blank(),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_blank())
panel_T1_T3 <- (map_T1_anom | map_T3_anom) | legend_plot +
  plot_layout(widths = c(1, 1, 0.35)) +
  plot_annotation(
    title = "Standardised Tmax anomaly (relative to 1901–1930 baseline)")

panel_T1_T3

# map the change in standardised temperature anomaly
# build plotting points
pts <- sf::st_point_on_surface(grid_sf2)

plot_df <- grid_sf2 %>%
  dplyr::mutate(geometry_pt = sf::st_geometry(pts)) %>%
  dplyr::mutate(x = sf::st_coordinates(geometry_pt)[,1],
                y = sf::st_coordinates(geometry_pt)[,2]) %>%
  sf::st_drop_geometry()

# symmetric breaks around 0
# data
plot_data_delta <- plot_df[, c("x","y","Delta_StdTmaxAnomaly_T3_T1")]
names(plot_data_delta) <- c("x","y","DeltaStd")

# breaks/labels
brksdelta <- c(-3,-2,-1.5,-1,-0.5,-0.25,0,0.25,0.5,1,1.5,2,3,5)
labsdelta <- c("-3 : -2",
               "-2 : -1.5",
               "-1.5 : -1",
               "-1 : -0.5",
               "-0.5 : -0.25",
               "-0.25 : 0",
               "0 : 0.25",
               "0.25 : 0.5",
               "0.5 : 1",
               "1 : 1.5",
               "1.5 : 2",
               "2 : 3",
               "3 : 5")

# bin
plot_data_delta$bins <- cut(plot_data_delta$DeltaStd,
                            breaks = brksdelta,
                            labels = labsdelta,
                            include.lowest = TRUE,
                            right = TRUE)

# 13 colours for the bins 
n_int <- length(brksdelta) - 1  # 13
colsdelta <- c(
  rev(colorRampPalette(brewer.pal(8,"Greens"))(ceiling(n_int/2))),
  colorRampPalette(brewer.pal(8,"Oranges"))(floor(n_int/2)))

# name colours to bin labels
colsdelta_named <- setNames(colsdelta, levels(plot_data_delta$bins))

# plot
delta_map <- ggplot(plot_data_delta[!is.na(plot_data_delta$DeltaStd),]) +
  geom_tile(aes(x = x, y = y, fill = bins),
            width = 0.6, height = 0.6, na.rm = TRUE) +
  geom_sf(data = sa_outline,
          fill = "transparent", colour = "darkgrey",
          linewidth = 0.3, inherit.aes = FALSE) +
  scale_fill_manual(values = colsdelta_named, drop = FALSE,
                    guide = guide_legend(reverse = TRUE, override.aes = list(alpha = 1))) +
  coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
  labs(fill = "Δ Standardised\nTmax anomaly\n(T3 − T1)") +
  ggtitle("Change in standardised Tmax anomaly (T3 − T1)") +
  theme_bw() +
  theme(text = element_text(size = 10),
        legend.position = "right",
        legend.key.width = grid::unit(0.5, "cm"),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank())

delta_map

summary(grid_tmax$Delta_StdTmaxAnomaly_T3_T1)
quantile(grid_tmax$Delta_StdTmaxAnomaly_T3_T1, c(0.01,0.05,0.5,0.95,0.99), na.rm=TRUE)

setdiff(levels(plot_data_delta$bins), names(colsdelta_named))

# mapping cells with high standardised temperature anomaly
subset_std_cells <- grid_tmax$StdTmaxAnomaly_T3 > 5
ggplot(plot_df) +
  geom_tile(aes(x = x, y = y, fill = subset_std_cells),
            width = 0.9, height = 0.9) +
  geom_sf(data = sa_outline, fill = NA, colour = "grey40") +
  scale_fill_manual(values = c("FALSE" = "transparent", "TRUE" = "red"),
                    labels = c("≤ 5 SD", "> 5 SD"),
                    name = "High \nStd anomaly") +
  coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
  theme_bw()


# save the main dataframes in a standardised format for downstream modelling
tmax_bins_10km <- grid_tmax %>%
  dplyr::mutate(location = as.character(location)) %>%
  dplyr::select(
    location,
    mean_baseline_mx, sd_baseline_mx,
    max_temp_T1, max_temp_T2, max_temp_T3,
    tmax_anomaly_T1, tmax_anomaly_T2, tmax_anomaly_T3,
    StdTmaxAnomaly_T1, StdTmaxAnomaly_T2, StdTmaxAnomaly_T3)

# delta file
tmax_delta_10km <- grid_tmax %>%
  dplyr::mutate(location = as.character(location)) %>%
  dplyr::transmute(
    location,
    delta_tmax_std  = StdTmaxAnomaly_T3 - StdTmaxAnomaly_T1,
    delta_tmax_anom = tmax_anomaly_T3 - tmax_anomaly_T1)

# save
saveRDS(grid_tmax, file.path(out_tables, "grid_tmax_anoms.rds"))

saveRDS(tmax_bins_10km, file.path(out_tables, "tmax_bins_10km.rds"))

saveRDS(tmax_delta_10km, file.path(out_tables, "tmax_delta_T3minusT1_10km.rds"))