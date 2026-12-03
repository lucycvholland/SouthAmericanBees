#### S31: Drought anomaly from SPEI-12 (drought months per 5-year block)
## Aim
##   For each 10 km grid cell and time bin (T1/T2/T3), compute a drought
##   frequency anomaly based on SPEI-12 (https://digital.csic.es/handle/10261/268088):
##     - Define a drought threshold per cell from baseline (1901–1930) (thresh = 
##     mean(baseline) - 1.645 * sd(baseline))
##     - count drought months (SPEI < thresh) within each bin in 5-year 
##       moving windows and average across windows
##     - compute anomaly vs baseline average drought months per 5 years
##     - compute change between T3 and T1 anomalies (Delta_drought_anom_T3_T1)
##
## Inputs
##   - spei12.nc (monthly SPEI-12)
##   - grid_sf_10km_frescalo_locations.rds (S32- 10 km polygons)
##
## Outputs
##   - drought_bins_10km.rds
##   - drought_delta_T3minusT1_10km.rds

# packages
library(sf)
library(terra)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(viridis)
library(rnaturalearth)
library(RColorBrewer)
library(ncdf4)

# output folders
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")
out_dir <- file.path(root_dir, "Outputs", "S31_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# load the 10km grid prepared in S26
# select grid_sf_10km_frescalo_locations.rds from S26_outputs
grid_sf <- readRDS(file.path(root_dir, "Outputs", "S26_outputs", "tables","grid_sf_10km_frescalo_locations.rds")) %>%
  dplyr::mutate(location = as.character(location))

# load data
nc_spei12 <- file.path(data_dir, "spei12.nc")
spei_all <- terra::rast(nc_spei12) #netCDF to SpatRaster object

# layer names out of the SpatRaster
#nms <- names(spei_all)
# names are "spei_1", "spei_2" not dates so need to build a time index 

### below doesnt work ###
#dates <- as.Date(terra::time(spei_all)) # read the netCDF time dimension and return a time vector aligned to layers nad force into date format
#years_vec <- as.integer(format(dates, "%Y")) # extract yr as string then to integer
# one yr per raster layer 

nc <- ncdf4::nc_open(nc_spei12) # open the netcdf
t <- ncdf4::ncvar_get(nc, "time") # read the time variable 
t_units <- ncdf4::ncatt_get(nc, "time", "units")$value # units for t eg days since XXXX
ncdf4::nc_close(nc) # close the file 
#?nc_open
t_units # works now
origin <- sub("days since ", "", t_units) # remove prefix to just get date string
origin <- as.Date(origin) # r date object
dates <- origin + t # vector of date values (one per layer)
years_vec <- as.integer(format(dates, "%Y")) # calendar year for each layer 

# indices for baseline and bins
ix_base <- which(years_vec >= 1901 & years_vec <= 1930) # all months in baseline 
ix_T1   <- which(years_vec >= 1970 & years_vec <= 1988)
ix_T2   <- which(years_vec >= 1989 & years_vec <= 2001)
ix_T3   <- which(years_vec >= 2002 & years_vec <= 2019)
# check 
length(ix_base) # should be 360

# subset the spatraster to just layers in years specified below and create a temporary file path
# and return a tiff (fix for issues with accessing the netcdf)
spei_base <- terra::writeRaster(spei_all[[ix_base]], tempfile(fileext=".tif"), overwrite=TRUE)
spei_T1   <- terra::writeRaster(spei_all[[ix_T1]],   tempfile(fileext=".tif"), overwrite=TRUE)
spei_T2   <- terra::writeRaster(spei_all[[ix_T2]],   tempfile(fileext=".tif"), overwrite=TRUE)
spei_T3   <- terra::writeRaster(spei_all[[ix_T3]],   tempfile(fileext=".tif"), overwrite=TRUE)

# crs
grid_sf_spei <- st_transform(grid_sf, crs(spei_all)) # reproject polygons so they are in the same crs as spei raster
grid_v <- terra::vect(grid_sf_spei) # convert sf object into a terra spatvector

# define the function to extract the polygon mean spei per month
# for each polygon and each raster layer, compute an area weighted mean of the raster values intersecting the polygon (similar to STA script)
extract_means_terra <- function(stk, polys_v) {
  df <- terra::extract(stk, polys_v, fun = mean, weights = TRUE, na.rm = TRUE)
  if ("ID" %in% names(df)) df <- df[, setdiff(names(df), "ID"), drop = FALSE]
  as.matrix(df)} # drop id column and convert to a numeric matrix
# should result in rows = polygons and columns = months

message("Extracting baseline SPEI monthly means per 10km cell")
base_mat <- extract_means_terra(spei_base, grid_v) #n polygons × 360 baseline months 

message("Extracting T1 SPEI monthly means per 10km cell")
T1_mat <- extract_means_terra(spei_T1, grid_v) # eg n polygons × 228 months (19 yrs x12)

message("Extracting T2 SPEI monthly means per 10km cell")
T2_mat <- extract_means_terra(spei_T2, grid_v)

message("Extracting T3 SPEI monthly means per 10km cell")
T3_mat <- extract_means_terra(spei_T3, grid_v)

# threshold per polygon from baseline
baseline_mu <- rowMeans(base_mat, na.rm = TRUE) # mean spei across 1901–1930 months
baseline_sd <- apply(base_mat, 1, sd, na.rm = TRUE) # compute the sd across baseline months
thresh <- baseline_mu - (1.645 * baseline_sd) # drought month means spei is below the baseline mean minus 1.645 baseline sd

# count drought months that are below thresh
# mat is a matrix of monthly spei values
# thresh_vec is a vector length n polygons with one threshold per polygon
count_drought_months <- function(mat, thresh_vec) {
  ok <- is.finite(thresh_vec) # make sure rows have a valid threshold eg if baseline sd missing
  out <- rep(NA_real_, nrow(mat)) # one entry per polygon2
  if (any(ok)) {
  drought_flag <- sweep(mat[ok, , drop = FALSE], 1, thresh_vec[ok], FUN = "<") # for each row compare every column value to that rows threshold and return TRUE where month is below threshold (drought) and FALSE otherwsie 
  out[ok] <- rowSums(drought_flag, na.rm = TRUE)} # count drought months per polygon in that time period
  out} # stored in out (count of months below threshold)

# baseline avg drought months per 5 yr block (6 blocks of 60 months)
#base_counts <- cbind(
#  base_1 = count_drought_months(base_mat[,   1:60, drop=FALSE], thresh), # split into blocks of 60 months 
#  base_2 = count_drought_months(base_mat[,  61:120, drop=FALSE], thresh),
#  base_3 = count_drought_months(base_mat[, 121:180, drop=FALSE], thresh),
#  base_4 = count_drought_months(base_mat[, 181:240, drop=FALSE], thresh),
#  base_5 = count_drought_months(base_mat[, 241:300, drop=FALSE], thresh),
#  base_6 = count_drought_months(base_mat[, 301:360, drop=FALSE], thresh))
#baseline_avg <- rowMeans(base_counts, na.rm = TRUE) # compute for each polygon the average drought month count over a 5 yr period in baseline

# bin mean drought months per 5 yr block
# Charlies approach defines 'present' as 60 months (5 yrs) preceding the sample end month, but here we
# split the bin into non overlapping 5 yrblocks (60 month chunks) and count drought months in each block, then take the average across blocks
# unit is drought months per 5 years
bin_avg_5yr <- function(mat, thresh_vec) {
  m <- ncol(mat) # no of months in the bin
  n_blocks <- floor(m / 60) # how many full 5 yr blocks fit in the time bin- caution this does ignore the other months 
  if (n_blocks < 1) return(rep(NA_real_, nrow(mat))) # NA if too short 
  counts <- sapply(seq_len(n_blocks), function(b) { # index 5 yr block
    j1 <- (b - 1) * 60 + 1 # eg block 1: months 1–60
    j2 <- b * 60 # ending column index for block b
    count_drought_months(mat[, j1:j2, drop=FALSE], thresh_vec) # count (for each polygon) how many of the 60 months in this block fall below the drought threshold
  })
  rowMeans(counts, na.rm = TRUE)} # avg number of drought months per 5 yr block for each polygon

# apply to time bins 
#nmonths_T1 <- bin_avg_5yr(T1_mat, thresh)
#nmonths_T2 <- bin_avg_5yr(T2_mat, thresh)
#nmonths_T3 <- bin_avg_5yr(T3_mat, thresh)

# MOVING WINDOW VERSION (per Charlie's suggestion)
# For each polygon slide a 60-month (5 yr) window across the time series,
# count drought months in each window, then average across windows.
# unit is still "drought months per 5 yrs"

# returns: average drought months per 5 yr moving window for each polygon
bin_avg_5yr_moving <- function(mat, thresh_vec, window = 60) {
  m <- ncol(mat) # number of months in the time bin
  if (m < window) return(rep(NA_real_, nrow(mat))) # if the bin has fewer than 60 months, can’t make a 5 yr window so return NA for every polygon
  
  n_windows <- m - window + 1 # how many 60 month windows fit if you slide 1 month each time
  counts <- sapply(seq_len(n_windows), function(w) {
    j1 <- w # start month column
    j2 <- w + window - 1 # end month column
    count_drought_months(mat[, j1:j2, drop = FALSE], thresh_vec) # count drought months in that slice for each polygon
  })
  rowMeans(counts, na.rm = TRUE)} # average drought months per 5 yr window

# baseline variability
# returns drought month counts for all 5 yr moving windows (for sd)
drought_counts_5yr_windows <- function(mat, thresh_vec, window = 60) {
  m <- ncol(mat) # number of months in the period
  if (m < window) return(matrix(NA_real_, nrow(mat), 0)) # return empty matrix if too short
  
  n_windows <- m - window + 1 # how many moving windows fit (slide 1 month at a time)
  #for each window, count drought months per polygon (months where spei < threshold)
  counts <- sapply(seq_len(n_windows), function(w) {
    j1 <- w # start month index for this window
    j2 <- w + window - 1 # end month index
    # # count drought months for each polygon in this 60 month slice
    count_drought_months(mat[, j1:j2, drop = FALSE], thresh_vec)
  })
  # ensure a matrix even if only one window
  if (is.vector(counts)) counts <- matrix(counts, ncol = 1)
  counts} # rows = polygons and cols = moving windows

# apply to time bins (moving windows)
baseline_avg <- bin_avg_5yr_moving(base_mat, thresh)
nmonths_T1   <- bin_avg_5yr_moving(T1_mat, thresh)
nmonths_T2   <- bin_avg_5yr_moving(T2_mat, thresh)
nmonths_T3   <- bin_avg_5yr_moving(T3_mat, thresh)

# baseline variability in drought counts across all 5 yr moving windows
base_win_counts <- drought_counts_5yr_windows(base_mat, thresh)
base_sd_drought <- apply(base_win_counts, 1, sd, na.rm = TRUE)
base_sd_drought[!is.finite(base_sd_drought)] <- NA_real_

# check polygons with insufficient baseline data (likely coastal)
base_valid_months <- rowSums(is.finite(base_mat))
n_no_sd <- sum(!is.finite(baseline_sd)) #3

# drought anomalies (bin minus baseline)
# positive value = more drought months per 5 years than baseline
drought_anom_T1 <- nmonths_T1 - baseline_avg
drought_anom_T2 <- nmonths_T2 - baseline_avg
drought_anom_T3 <- nmonths_T3 - baseline_avg

# drought table output
grid_drought <- tibble(
  location = as.character(grid_sf_spei$location),
  thresh = thresh,  # drought threshold
  baseline_avg = baseline_avg, # typical drought months per 5 yrs (baseline)
  base_sd_drought = base_sd_drought, # average drought months per 5 yrs in each bin
  nmonths_T1 = nmonths_T1,
  nmonths_T2 = nmonths_T2,
  nmonths_T3 = nmonths_T3,
  drought_anom_T1 = drought_anom_T1, # anomaly vs baseline
  drought_anom_T2 = drought_anom_T2,
  drought_anom_T3 = drought_anom_T3) %>%
  mutate(Delta_drought_anom_T3_T1 = drought_anom_T3 - drought_anom_T1) # change between T1 and T3

# check distributions
summary(grid_drought$drought_anom_T3)
summary(grid_drought$Delta_drought_anom_T3_T1)

# mapping
# join drought output to grid polygons
grid_sf_drought <- grid_sf_spei %>%
  mutate(location = as.character(location)) %>%
  left_join(grid_drought %>% mutate(location = as.character(location)), by="location")

# chnage format
drought_cov <- grid_drought %>%
  transmute(location = as.character(location), # table with location and the drought anomaly columns for each time bin
    drought_anom_T1, drought_anom_T2, drought_anom_T3) %>%
  pivot_longer(cols = starts_with("drought_anom_"), # change to three rows per location
               names_to = "bin",
               values_to = "drought_anom") %>%
  mutate(bin = recode(bin,
                      drought_anom_T1 = "T1_1970_1988",
                      drought_anom_T2 = "T2_1989_2001",
                      drought_anom_T3 = "T3_2002_2019"))
# join long format drought data to the polygons
grid_sf_drought_long <- grid_sf %>%
  mutate(location = as.character(location)) %>%
  left_join(drought_cov, by="location")

# below is for the non-moving window version
# baseline variability in drought counts across the 6 x 5-year baseline blocks
#base_sd_drought <- apply(base_counts, 1, sd, na.rm = TRUE)
#base_sd_drought[!is.finite(base_sd_drought)] <- NA_real_

# South America outline (don't need to reload if available from prior scripts)
sa_outline <- rnaturalearth::ne_countries(scale="medium", returnclass="sf") %>%
  filter(continent=="South America")
sa_bbox <- st_bbox(sa_outline)
sa_xlim <- as.numeric(c(sa_bbox["xmin"], sa_bbox["xmax"]))
sa_ylim <- as.numeric(c(sa_bbox["ymin"], sa_bbox["ymax"]))

ggplot(grid_sf_drought_long) +
  geom_sf(aes(fill = drought_anom), colour = NA) +
  facet_wrap(~ bin) + # one map per bin
  scale_fill_viridis_c(option = "magma", na.value = "grey90") +
  coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
  theme_minimal() +
  labs(title = "Drought anomaly (SPEI): drought months per 5 yr period vs baseline (1901–1930)",
    fill = "change in drought months\n(per 5 years)")
# too small to read

# more similar to charlies 
pts <- st_point_on_surface(grid_sf_drought) # point for each polygon
plot_df_drought <- grid_sf_drought %>%
  mutate(geometry_pt = st_geometry(pts)) %>% # new geometry column for the point
  mutate(x = st_coordinates(geometry_pt)[,1], # get long/lat
         y = st_coordinates(geometry_pt)[,2]) %>%
  st_drop_geometry() # drop polygon geometry

# breaks for drought month anomaly (per 5 years)
brks <- quantile(plot_df_drought$drought_anom_T3, probs = seq(0,1,0.1), na.rm=TRUE) # 10 bins 
brks <- unique(as.numeric(brks))# remove duplicates
labs <- paste(head(brks, -1), tail(brks, -1), sep=" : ") # labels for each interval eg Y:X

cols <- c(rev(brewer.pal(8,"Greens"))[3:7], brewer.pal(8,"Oranges")[3:7])[1:(length(brks)-1)]
cols_named <- setNames(cols, labs) # name the colours with the bin labels for ggplot.

# assign each polygon to a bin
plot_df_drought$bin_T3 <- cut(plot_df_drought$drought_anom_T3, breaks = brks, labels = labs, include.lowest = TRUE)

ggplot(plot_df_drought[!is.na(plot_df_drought$drought_anom_T3),]) +
  geom_tile(aes(x=x, y=y, fill=bin_T3), width=0.7, height=0.7) +
  geom_sf(data = sa_outline, fill="transparent", colour="darkgrey", linewidth=0.3, inherit.aes=FALSE) +
  scale_fill_manual(values = cols_named, drop = FALSE) +
  coord_sf(xlim=sa_xlim, ylim=sa_ylim, expand=FALSE) +
  theme_bw() +
  labs(title="Drought anomaly (T3 vs baseline)", fill="change in drought months\n(per 5 yrs)")

# delta map (T3-T1)
# where did drought conditions become more frequent vs less frequent from the first time period to the last time period, relative to the baseline?
# breaks for delta version based on ranks
brks_d <- quantile(plot_df_drought$Delta_drought_anom_T3_T1, probs = seq(0,1,0.1), na.rm=TRUE)
brks_d <- unique(as.numeric(brks_d)) # remove duplicates in breaks
labs_d <- paste(head(brks_d, -1), tail(brks_d, -1), sep=" : ")

cols_d <- c(rev(brewer.pal(8,"Greens"))[3:7], brewer.pal(8,"Oranges")[3:7])[1:(length(brks_d)-1)] # colours for number of bins 
cols_d_named <- setNames(cols_d, labs_d)
# assign the polygons to a delta bins (factors)
plot_df_drought$bin_delta <- cut(plot_df_drought$Delta_drought_anom_T3_T1, breaks = brks_d, labels = labs_d, include.lowest = TRUE)

ggplot(plot_df_drought[!is.na(plot_df_drought$Delta_drought_anom_T3_T1),]) +
  geom_tile(aes(x=x, y=y, fill=bin_delta), width=0.7, height=0.7) +
  geom_sf(data = sa_outline, fill="transparent", colour="darkgrey", linewidth=0.3, inherit.aes=FALSE) +
  scale_fill_manual(values = cols_d_named, drop = FALSE) +
  coord_sf(xlim=sa_xlim, ylim=sa_ylim, expand=FALSE) +
  theme_bw() +
  labs(title="Change in drought anomaly (T3 − T1)", fill="change in drought months\n(per 5 years)")
# large positive change means drought became more frequent in T3 vs T1 (so more months below threshold per 5 yrs)

# histogram
# T3
ggplot(grid_drought) + geom_histogram(aes(x = drought_anom_T3), bins = 50) + theme_bw() +
  labs(title="Distribution of drought anomaly (T3 vs baseline)",
       x="Change in drought months per 5 yr period", y="Count")

# T1
ggplot(grid_drought) + geom_histogram(aes(x = drought_anom_T1), bins = 50) + theme_bw() +
  labs(title="Distribution of drought anomaly (T1 vs baseline)",
       x="Change in drought months per 5 yr period", y="Count")

# delta
ggplot(grid_drought) + geom_histogram(aes(x = Delta_drought_anom_T3_T1), bins = 50) + theme_bw() +
  labs(title="Distribution of change in drought anomaly (T3-T1)",
       x="Change in drought months per 5 yr period", y="Count")

# diverging colour palette
# drought_anom_T3 = avg drought months per 5y in T3 − avg drought months per 5y in baseline
drought_limits <- c(-10, 10)

p_drought_T3 <- ggplot(plot_df_drought) +
  geom_tile(aes(x = x, y = y, fill = drought_anom_T3), width = 0.7, height = 0.7) +
  geom_sf(
    data = sa_outline,
    fill = "transparent",
    colour = "darkgrey",
    linewidth = 0.3,
    inherit.aes = FALSE) +
  coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
  scale_fill_gradient2(
    low = "#1a9850",# green = less drought
    mid = "white",
    high = "#d73027", # red = more drought
    midpoint = 0, # so values near 0 are white for no change 
    limits = drought_limits,
    oob = scales::squish, # added to handle extreme values 
    name = "change drought months\n(T3 − baseline)") +
  theme_minimal() + labs(title = "Change in drought months (SPEI)\nT3 vs 1901–1930 baseline")

p_drought_T3 # unit is drought months per 5-year period (60 months)

# delta
# delta_drought_anom_T3_T1 = drought_anom_T3 − drought_anom_T1
p_drought_delta <- ggplot(plot_df_drought) +
  geom_tile(aes(x = x, y = y, fill = Delta_drought_anom_T3_T1), width = 0.7, height = 0.7) +
  geom_sf(
    data = sa_outline,
    fill = "transparent",
    colour = "darkgrey",
    linewidth = 0.3,
    inherit.aes = FALSE) +
  coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
  scale_fill_gradient2(
    low = "#1a9850",
    mid = "white",
    high = "#d73027",
    midpoint = 0,
    limits = c(-10, 10),
    oob = scales::squish, # # added to handle extreme values
    name = "Change in drought months\n(T3 − T1)") +
  theme_minimal() + labs( title = "Change in drought months\n(T3 − T1)")

p_drought_delta
# red indicating an increase in drought months relative to the baseline and green indicating fewer drought months

# save the main dataframes in a standardised format for downstream modelling
drought_bins_10km <- grid_drought %>%
  dplyr::mutate(location = as.character(location)) %>%
  dplyr::select(
    location,
    thresh, baseline_avg,
    nmonths_T1, nmonths_T2, nmonths_T3,
    drought_anom_T1, drought_anom_T2, drought_anom_T3,
    Delta_drought_anom_T3_T1)

# delta
drought_delta_10km <- grid_drought %>%
  dplyr::mutate(location = as.character(location)) %>%
  dplyr::transmute(location, delta_drought = Delta_drought_anom_T3_T1)
# save
saveRDS(drought_bins_10km, file.path(out_tables, "drought_bins_10km.rds"))

saveRDS(drought_delta_10km, file.path(out_tables, "drought_delta_T3minusT1_10km.rds"))
