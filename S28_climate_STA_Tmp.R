#### S28: Standardised temperature anomaly (STA)
##   Calculate standardised temperature anomaly for each 10 km grid cell and time
##   bin (T1/T2/T3), relative to a 1901–1930 baseline and compute change between 
##   T3 and T1 for downstream modelling.
##
## Inputs
##   - CRU monthly mean temperature NetCDF (tmp), 1901–2019
##   - grid_sf_10km_frescalo_locations.rds (S32- 10 km polygons)
##   - p_occ_10km_k200_filtered.csv (S25)
##
## Outputs
##   - climate_cov_10km_T1T2T3.rds
##   - sta_bins_10km.rds    
##   - delta_clim_10km_T3minusT1.rds
##   - sta_delta_T3minusT1_10km.rds 

# packages
#library(raster)
library(terra)
library(sf)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(exactextractr)
library(viridis)
library(RColorBrewer)

# Standardised temperature anomaly (STA)

# output folders
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")
out_dir <- file.path(root_dir, "Outputs", "S28_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# load the 10km grid prepared in S26
grid_file <- file.path(root_dir, "Outputs", "S26_outputs", "tables", "grid_sf_10km_frescalo_locations.rds")

grid_sf <- readRDS(grid_file) %>%
  dplyr::mutate(location = as.character(location))

# read CRU monthly temp as a RasterStack
nc_file <- file.path(data_dir, "cru_ts4.04.1901.2019.tmp.dat.nc")
tmp <- terra::rast(nc_file, subds = "tmp")  # monthly layers (1901–2019)
terra::nlyr(tmp) # should be 1428

# build dates/years
dates <- seq.Date(as.Date("1901-01-01"), by = "1 month", length.out = terra::nlyr(tmp))
years <- as.integer(format(dates, "%Y"))

# baseline: 1901–1930
ix_base <- which(years >= 1901 & years <= 1930)# 360 layers

# frescalo bins
ix_T1 <- which(years >= 1970 & years <= 1988) # T1
ix_T2 <- which(years >= 1989 & years <= 2001) # T2
ix_T3 <- which(years >= 2002 & years <= 2019) # T3
# subset the rasterstack into four smaller stacks 
tmp_base <- tmp[[ix_base]]
tmp_T1  <- tmp[[ix_T1]]
tmp_T2  <- tmp[[ix_T2]]
tmp_T3  <- tmp[[ix_T3]]

# clean names (updated fix for problems with layer names downstream)
names(tmp_base) <- sprintf("base_%03d", seq_len(terra::nlyr(tmp_base))) # seq_len() creates a sequence that starts at 1 and with steps of 1
names(tmp_T1) <- sprintf("T1_%03d", seq_len(terra::nlyr(tmp_T1)))
names(tmp_T2) <- sprintf("T2_%03d", seq_len(terra::nlyr(tmp_T2)))
names(tmp_T3) <- sprintf("T3_%03d", seq_len(terra::nlyr(tmp_T3)))

# ensure grid CRS is WGS84 lon/lat (EPSG:4326)
if (sf::st_crs(grid_sf)$epsg != 4326) {
  grid_sf <- sf::st_transform(grid_sf, 4326)}

# addition for troubleshooting February 2026
# Make sf behave consistently for extraction
sf::sf_use_s2(FALSE)
grid_sf <- sf::st_make_valid(grid_sf)
#grid_sf <- sf::st_zm(grid_sf, drop = TRUE, what = "ZM")  # drop Z/M (altitude and measure)

# function to calculate the area-weighted mean temperature of raster cells intersecting the polygon
extract_means <- function(polys, stk) {
  # polys: sf polygons
  # stk: SpatRaster (terra)
  # returns a numeric matrix: rows = polygons and cols = layers (months) in stk
  # Each value is the area-weighted mean temperature within that polygon for that month
  df <- exactextractr::exact_extract(stk, sf::st_geometry(polys), "mean")
  as.matrix(as.data.frame(df))}

# mean is calculated per layer (month) and then we average across months later with rowMeans()

# extract monthly means for the baseline and the time bins 
message("Extracting baseline monthly means per 10km cell")
base_mat <- extract_means(grid_sf, tmp_base)

message("Extracting T1 monthly means per 10km cell")
T1_mat   <- extract_means(grid_sf, tmp_T1)

message("Extracting T2 monthly means per 10km cell")
T2_mat   <- extract_means(grid_sf, tmp_T2)

message("Extracting T3 monthly means per 10km cell")
T3_mat   <- extract_means(grid_sf, tmp_T3)

# baseline stats
# base_mean: mean monthly temperature across baseline months (1901–1930) for each cell
# base_sd: sd across baseline months (used to standardise anomalies)
base_mean <- rowMeans(base_mat, na.rm = TRUE) # mean across all baseline months
base_sd   <- apply(base_mat, 1, sd, na.rm = TRUE)

# bin means (mean across all months in the bin)
m_T1 <- rowMeans(T1_mat, na.rm = TRUE)
m_T2 <- rowMeans(T2_mat, na.rm = TRUE)
m_T3 <- rowMeans(T3_mat, na.rm = TRUE)
# check that the lengths match thew polygon count
stopifnot(
  length(base_mean) == nrow(grid_sf),
  length(base_sd)  == nrow(grid_sf),
  length(m_T1) == nrow(grid_sf),
  length(m_T2) == nrow(grid_sf),
  length(m_T3) == nrow(grid_sf))

# bin mid-years to match p_occ$time (for eg plots)
bin_mid <- c(
  T1_1970_1988 = 1979L,
  T2_1989_2001 = 1995L,
  T3_2002_2019 = 2010L)

# build a per-bin table with one row per grid cell per bin (T1/T2/T3),
# containing bin mean temp, anomaly vs baseline, and STA (standardised anomaly).
mk_bin_block <- function(bin_label, mid_year, m_bin) {
  # m_bin is the mean temperature for each grid cell across all months in the bin period
  anom <- m_bin - base_mean # difference between bin mean and baseline mean
  STA  <- ifelse(is.finite(base_sd) & base_sd > 0, anom / base_sd, NA_real_) # NA for cases where non-finite baseline sds or sd = 0
  tibble::tibble(
    location = as.character(grid_sf$location),
    time = as.integer(mid_year),
    bin = bin_label,
    temp_mean = m_bin,
    anom = anom,
    STA = STA,
    base_sd_tmp = base_sd)}

climate_cov <- dplyr::bind_rows(
  mk_bin_block("T1_1970_1988", bin_mid[["T1_1970_1988"]], m_T1),
  mk_bin_block("T2_1989_2001", bin_mid[["T2_1989_2001"]], m_T2),
  mk_bin_block("T3_2002_2019", bin_mid[["T3_2002_2019"]], m_T3))

# check
summary(climate_cov)
# save
#saveRDS(climate_cov, file.path(outdir, "climate_cov_10km_T1T2T3.rds"))

#climate_cov <- readRDS("/Users/lucyholland/Documents/UCL/GLiTRS/south american bees/output/STA/climate_cov_10km_T1T2T3.rds")

# delta_clim
# convert from long (one row per location-bin) to wide (one row per location) so 
# we can compute T3 - T1 deltas
delta_clim <- climate_cov %>%
  dplyr::select(location, bin, STA, anom, temp_mean) %>% # select columns 
  tidyr::pivot_wider( # change from long to wide 
    names_from  = bin,
    values_from = c(STA, anom, temp_mean),
    names_sep   = "_") %>%
  dplyr::transmute(location, # create a dataframe with location and the below deltas
                   delta_STA  = STA_T3_2002_2019 - STA_T1_1970_1988,
                   delta_anom = anom_T3_2002_2019 - anom_T1_1970_1988)
#    delta_temp = temp_mean_T3_2002_2019 - temp_mean_T1_1970_1988)
# currently delta_temp and delta_anom will be the same as the baseline mean is the same so one is redundant

# save
#saveRDS(delta_clim, "/Users/lucyholland/Documents/UCL/GLiTRS/south american bees/output/STA/delta_clim_10km_T3minusT1.rds")

# check NAs
colSums(is.na(delta_clim))
# 45 are NA (likely because base_sd is NA, base_sd is zero or base_sd is infinite- see above)
sum(is.na(base_sd) | base_sd == 0)

# checks 
summary(base_sd)
summary(climate_cov$STA)


# mapping and plotting 
# join climate_cov to my grid
clim_sf <- grid_sf %>%
  left_join(climate_cov, by = "location")
# nb has unnecessary columns: grid_id, site and location

# map STA by bin
# use nice colour scale 
# this mapping has been updated from what charlie did
ggplot(clim_sf) +
  geom_sf(aes(fill = STA), colour = NA) +
  facet_wrap(~ bin) +
  scale_fill_viridis_c(option = "magma", na.value = "grey90") +
  theme_minimal() +
  labs(title = "Standardised temperature anomaly (STA) by Frescalo bin",
       fill  = "STA")

# charlie style grid
# centroids and coords for each location
# compute a point inside each polygon and extract coordinates
grid_cent <- st_point_on_surface(grid_sf)  # one centroid per 10km cell
coords <- st_coordinates(grid_cent) %>%
  as.data.frame() %>%
  mutate(location = as.character(grid_sf$location)) # one row per location per selected bin, with columns including STA,X and Y

# drop geometry from climate and join coords by location
clim_cent <- clim_sf %>%
  st_drop_geometry() %>%
  left_join(coords, by = "location") %>%
  filter(bin %in% c("T1_1970_1988", "T3_2002_2019"))

# STA cut into bins
brks_std <- c(-0.6, -0.2, -0.1, 0, 0.1, 0.5, 0.75, 1, 1.5, 3, 5)
labs_std <- c("-0.6 : -0.2","-0.2 : -0.1","-0.1 : 0",
              "0 : 0.1","0.1 : 0.5","0.5 : 0.75","0.75 : 1","1 : 1.5","1.5 : 3", "> 3")
# colour palette
cols_std <- c(
  rev(brewer.pal(n = 8, name = "Greens"))[5:8],
  brewer.pal(n = 8, name = "Purples")[4:6],
  brewer.pal(n = 8, name = "Oranges")[3:5])

clim_cent <- clim_cent %>%
  mutate(
    STA_bin = cut(STA, breaks = brks_std, labels = labs_std, include.lowest = TRUE), # converts numeric STA into categorical bins
    STA_bin = factor(STA_bin, levels = labs_std))

ggplot(clim_cent) +
  geom_tile(
    aes(x = X, y = Y, fill = STA_bin),
    width = 0.8, height = 0.8, na.rm = TRUE) +
  facet_wrap(~ bin) +
  scale_fill_manual(values = cols_std, breaks = labs_std, drop = FALSE) +
  theme_bw() +
  labs(
    title = "STA vs 1901–1930 baseline by time bin",
    fill  = "STA bin")

# histogram
clim_hist <- climate_cov %>%
  filter(is.finite(STA))

ggplot(clim_hist, aes(x = STA, fill = bin)) +
  geom_histogram(alpha = 0.5, position = "identity", bins = 40) + # overlay rather than stacking 
  theme_classic() +
  labs(
    title    = "Distribution of standardised temperature anomaly (STA)",
    subtitle = "Across time bins (T1, T2, T3)",
    x        = "STA (standardised anomaly vs 1901–1930)",
    y        = "Count of 10 km cells",
    fill     = "Bin")

# save the main dataframes in a standardised format for downstream modelling
sta_bins_10km <- climate_cov %>%
  dplyr::select(location, bin, STA, anom, temp_mean, base_sd_tmp) %>%
  dplyr::mutate(location = as.character(location),
                bin = as.character(bin)) %>%
  tidyr::pivot_wider(
    names_from = bin,
    values_from = c(STA, anom, temp_mean),
    names_sep = "_") %>%
  dplyr::rename(
    sta_T1 = STA_T1_1970_1988,
    sta_T2 = STA_T2_1989_2001,
    sta_T3 = STA_T3_2002_2019,
    tmp_anom_T1 = anom_T1_1970_1988,
    tmp_anom_T2 = anom_T2_1989_2001,
    tmp_anom_T3 = anom_T3_2002_2019,
    tmp_mean_T1 = temp_mean_T1_1970_1988,
    tmp_mean_T2 = temp_mean_T2_1989_2001,
    tmp_mean_T3 = temp_mean_T3_2002_2019) %>%
  dplyr::distinct(location, .keep_all = TRUE)

# save the delta files
delta_sta_10km <- delta_clim %>%
  dplyr::mutate(location = as.character(location)) %>%
  dplyr::rename(delta_sta = delta_STA, delta_tmp_anom = delta_anom)
# save
#saveRDS(delta_sta_10km, file.path(outdir, "sta_delta_T3minusT1_10km.rds"))
# save
saveRDS(climate_cov, file.path(out_tables, "climate_cov_10km_T1T2T3.rds"))

saveRDS(delta_clim, file.path(out_tables, "delta_clim_10km_T3minusT1.rds"))

saveRDS(sta_bins_10km, file.path(out_tables, "sta_bins_10km.rds"))

saveRDS(delta_sta_10km, file.path(out_tables, "sta_delta_T3minusT1_10km.rds"))
