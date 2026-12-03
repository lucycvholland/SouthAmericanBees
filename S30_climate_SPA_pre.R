#### S30: Standardised precipitation anomaly (SPA)
## Aim: Calculate standardised precipitation anomaly for each 10 km grid cell and
##    time bin (T1/T2/T3), relative to a 1901–1930 baseline and compute change 
##    between T3 and T1 for downstream modelling
##
## Inputs
##   - CRU monthly precipitation NetCDF (pre), 1901–2019
##   - grid_sf_10km_frescalo_locations.rds (S32- 10 km polygons)
##
## Outputs
##   - grid_precip_SPA_monthly.rds
##   - spa_bins_10km.rds
##   - spa_delta_T3minusT1_10km.rds 

# packages
library(terra)
library(sf)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(scales)
library(RColorBrewer)
library(rnaturalearth)
library(patchwork)

### Precipitation
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")
# output folders
out_dir <- file.path(root_dir, "Outputs", "S30_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# load the 10km grid prepared in S26
# select grid_sf_10km_frescalo_locations.rds from S26_outputs
grid_sf <- readRDS(file.path(root_dir, "Outputs", "S26_outputs", "tables","grid_sf_10km_frescalo_locations.rds")) %>%
  dplyr::mutate(location = as.character(location))

# CRU precipitation data
nc_pre <- file.path(data_dir, "cru_ts4.04.1901.2019.pre.dat.nc")
# read precipitation as a SpatRaster (1 layer per month from 1901–2019)
pre_all <- terra::rast(nc_pre, subds = "pre")

# build year index for each monthly layer 
# creates a year label for each monthly layer based on position
dates <- seq.Date(as.Date("1901-01-01"), by = "1 month", length.out = terra::nlyr(pre_all))
years <- as.integer(format(dates, "%Y"))

# define baseline and time bins bgy year
ix_base <- which(years >= 1901 & years <= 1930)
ix_T1 <- which(years >= 1970 & years <= 1988)
ix_T2 <- which(years >= 1989 & years <= 2001)
ix_T3 <- which(years >= 2002 & years <= 2019)

# error fix (with terra) so write temporary GeoTIFFs
# (nb this fix was written by chatgpt to solve a continual error)
# this creates a temporary file path which reads the NetCDFdata, writes it to a .tif then returns a new SpatRaster object pointing to that .tif whioch works with terra::extract()
pre_base <- terra::writeRaster(pre_all[[ix_base]], tempfile(fileext = ".tif"), overwrite = TRUE)
pre_T1   <- terra::writeRaster(pre_all[[ix_T1]],   tempfile(fileext = ".tif"), overwrite = TRUE)
pre_T2   <- terra::writeRaster(pre_all[[ix_T2]],   tempfile(fileext = ".tif"), overwrite = TRUE)
pre_T3   <- terra::writeRaster(pre_all[[ix_T3]],   tempfile(fileext = ".tif"), overwrite = TRUE)

# CRS match
# dont overwrite grid_sf permanently so use a copy
grid_sf_pre <- sf::st_transform(grid_sf, terra::crs(pre_all))  # grid polygons in raster crs
grid_v <- terra::vect(grid_sf_pre) # convert sf to SpatVector for terra
# grid_v is the 10 km grid converted to a SpatVector for use with terra::extract().

# polygon extraction function (using area weighted mean)
# fun=mean returns the polygon mean for each layer.
extract_means_terra <- function(stk, polys_v) {
  df <- terra::extract(stk, polys_v, fun = mean, weights = TRUE, na.rm = TRUE) # fractional overlap of raster cells with polygons 
  as.matrix(df[, -1, drop = FALSE])  # drop polygon id column so matrix rows are polygons and columns are layers 
}

# extract monthly polygon means for baseline and bins
base_mat <- extract_means_terra(pre_base, grid_v)
T1_mat <- extract_means_terra(pre_T1, grid_v)
T2_mat <- extract_means_terra(pre_T2, grid_v)
T3_mat <- extract_means_terra(pre_T3, grid_v)

# baseline mean precipitation (mm/month) across all baseline months
base_mean <- rowMeans(base_mat, na.rm = TRUE)
# baseline SD across all baseline months (mm/month)
base_sd <- apply(base_mat, 1, sd, na.rm = TRUE)
# prevent dividing by zero
base_sd[!is.finite(base_sd) | base_sd <= 0] <- NA_real_

# bin monthly means (mm/month)
m_T1 <- rowMeans(T1_mat, na.rm = TRUE)
m_T2 <- rowMeans(T2_mat, na.rm = TRUE)
m_T3 <- rowMeans(T3_mat, na.rm = TRUE)

# raw anomalies (mm/month) relative to baseline
pre_anom_T1 <- m_T1 - base_mean
pre_anom_T2 <- m_T2 - base_mean
pre_anom_T3 <- m_T3 - base_mean

# standardised anomalies
# SPA = (bin_mean - baseline_mean)/baseline_sd
SPA_T1 <- ifelse(is.na(base_sd), NA_real_, pre_anom_T1 / base_sd)
SPA_T2 <- ifelse(is.na(base_sd), NA_real_, pre_anom_T2 / base_sd)
SPA_T3 <- ifelse(is.na(base_sd), NA_real_, pre_anom_T3 / base_sd)

# build output table
grid_precip <- tibble(
  location = as.character(grid_sf$location), # id for later 
  base_mean_pre = base_mean, #baseline mean (mm/month)
  base_sd_pre = base_sd, # baseline sd(mm/month)
  pre_mean_T1 = m_T1, pre_mean_T2 = m_T2, pre_mean_T3 = m_T3,
  pre_anom_T1 = pre_anom_T1, pre_anom_T2 = pre_anom_T2, pre_anom_T3 = pre_anom_T3,
  SPA_T1 = SPA_T1, SPA_T2 = SPA_T2, SPA_T3 = SPA_T3) %>%
  mutate(Delta_SPA_T3_T1 = SPA_T3 - SPA_T1,
         Delta_pre_anom_T3_T1 = pre_anom_T3 - pre_anom_T1)

# checks
summary(grid_precip$SPA_T1)
#Min.   1st Qu.    Median      Mean   3rd Qu.      Max.      NA's 
#-0.185145 -0.008649  0.037139  0.062757  0.112263  0.496885         5 
summary(grid_precip$SPA_T3)
#Min.  1st Qu.   Median     Mean  3rd Qu.     Max.     NA's 
#-0.43268 -0.07225  0.01842  0.03835  0.11827  0.89374        5 
summary(grid_precip$Delta_SPA_T3_T1)
# Min.  1st Qu.   Median     Mean  3rd Qu.     Max.     NA's 
#-0.57359 -0.10459 -0.02574 -0.02441  0.03812  0.68715        5 
summary(grid_precip$Delta_pre_anom_T3_T1)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
#-29.159  -6.022  -1.065  -1.609   3.398  37.491       1 

summary(pre_anom_T1)
summary(base_sd)

# save
#saveRDS(grid_precip, file.path(outdir, "grid_precip_SPA_monthly.rds"))
# directory for plots
#outdir_precip <- file.path(outdir, "plots")
#dir.create(outdir_precip, recursive = TRUE, showWarnings = FALSE)

# plots 
# join results back onto geometry
grid_sf_precip <- grid_sf_pre %>%
  mutate(location = as.character(location)) %>%
  left_join(grid_precip %>% mutate(location = as.character(location)), by = "location")

# coords for tile plotting
pts_pre <- st_point_on_surface(grid_sf_precip)

plot_df_precip <- grid_sf_precip %>%
  mutate(geometry_pt = st_geometry(pts_pre)) %>%
  mutate( x = st_coordinates(geometry_pt)[, 1],
          y = st_coordinates(geometry_pt)[, 2]) %>%
  st_drop_geometry()

# South America outline + bbox
ne <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
sa_outline <- ne %>% filter(continent == "South America")

sa_bbox <- st_bbox(sa_outline)
sa_xlim <- as.numeric(c(sa_bbox["xmin"], sa_bbox["xmax"]))
sa_ylim <- as.numeric(c(sa_bbox["ymin"], sa_bbox["ymax"]))

# SPA map
precip_cov_plot <- bind_rows(
  tibble(location = plot_df_precip$location, bin = "T1_1970_1988", SPA = plot_df_precip$SPA_T1),
  tibble(location = plot_df_precip$location, bin = "T2_1989_2001", SPA = plot_df_precip$SPA_T2),
  tibble(location = plot_df_precip$location, bin = "T3_2002_2019", SPA = plot_df_precip$SPA_T3))

clim_sf_SPA <- grid_sf_pre %>%
  mutate(location = as.character(location)) %>%
  left_join(precip_cov_plot, by = "location")

ggplot(clim_sf_SPA) +
  geom_sf(aes(fill = SPA), colour = NA) +
  facet_wrap(~ bin) +
  scale_fill_viridis_c(option = "magma", na.value = "grey90") +
  coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
  theme_minimal() +
  labs(
    title = "Standardised precipitation anomaly (SPA) by time bin",
    fill  = "SPA (sd)")

# fix scale 
SPA_limits <- c(-0.5, 1.0)

# T1 
p_T1 <- ggplot(plot_df_precip) +
  geom_tile(aes(x = x, y = y, fill = SPA_T1), width = 0.7, height = 0.7) +
  geom_sf(data = sa_outline, fill = "transparent", colour = "darkgrey", linewidth = 0.3, inherit.aes = FALSE) +
  coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
  scale_fill_viridis_c(option = "magma", limits = SPA_limits, oob = scales::squish, na.value = "grey90") +
  theme_minimal() +
  labs(fill = "SPA (SD)", title = "SPA (T1)")

# T3
p_T3 <- ggplot(plot_df_precip) +
  geom_tile(aes(x = x, y = y, fill = SPA_T3), width = 0.7, height = 0.7) +
  geom_sf(data = sa_outline, fill = "transparent", colour = "darkgrey", linewidth = 0.3, inherit.aes = FALSE) +
  coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
  scale_fill_viridis_c(option = "magma", limits = SPA_limits, oob = scales::squish, na.value = "grey90") +
  theme_minimal() +
  labs(fill = "SPA (SD)", title = "SPA (T3)")

# panel
p_T1 + p_T3 + patchwork::plot_layout(guides = "collect")

# Charlie style binned maps
# breaks for SPA range (-0.43 to 0.89)
brks_spa <- c(-1, -0.5, -0.25, 0, 0.25, 0.5, 1)
labs_spa <- c("-1 : -0.5", "-0.5 : -0.25", "-0.25 : 0",
              "0 : 0.25", "0.25 : 0.5", "0.5 : 1")

cols_spa <- c(
  rev(brewer.pal(8, "Greens"))[4:6],# 3 green
  brewer.pal(8, "Oranges")[3:5]) # 3 orange 

cols_spa_named <- setNames(cols_spa, labs_spa)

# function to turn numbers into discrete categories for plotting 
bin_spa <- function(x) {
  f <- cut(x, breaks = brks_spa, labels = labs_spa, include.lowest = TRUE)
  factor(f, levels = labs_spa)}

# takes a table with x/y coordinates and spa values and draws a binned tile map
plot_spa_tile <- function(df, value_col, title_text) {
  plot_data <- df[, c("x", "y", value_col)] # needed columns 
  names(plot_data) <- c("x", "y", "val") # rename 
  plot_data$bins <- bin_spa(plot_data$val) # convert numeric spa values into bins
  
  ggplot(plot_data[!is.na(plot_data$val), ]) + # drop NAs
    geom_tile(aes(x = x, y = y, fill = bins), width = 0.6, height = 0.6, na.rm = TRUE) +
    geom_sf(data = sa_outline, fill = "transparent", colour = "darkgrey", linewidth = 0.3, inherit.aes = FALSE) + # add outline 
    scale_fill_manual(values = cols_spa_named, breaks = labs_spa, drop = FALSE) + # colours
    coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
    labs(fill = "SPA (sd)") +
    ggtitle(title_text) +
    theme_bw() +
    theme(text = element_text(size = 10),
          legend.position = "right",
          legend.key.width = grid::unit(0.5, "cm"),
          axis.ticks = element_blank(),
          axis.text = element_blank(),
          axis.title = element_blank(),
          panel.grid = element_blank())}

map_SPA_T1 <- plot_spa_tile(plot_df_precip, "SPA_T1", "Standardised precipitation anomaly (T1 vs 1901–1930)")
map_SPA_T3 <- plot_spa_tile(plot_df_precip, "SPA_T3", "Standardised precipitation anomaly (T3 vs 1901–1930)")

map_SPA_T1
map_SPA_T3

# delta map (change in SPA (T3 − T1))

plot_delta <- plot_df_precip[, c("x", "y", "Delta_SPA_T3_T1")]
names(plot_delta) <- c("x", "y", "val")
plot_delta$bins <- bin_spa(plot_delta$val)

delta_map_SPA <- ggplot(plot_delta[!is.na(plot_delta$val), ]) +
  geom_tile(aes(x = x, y = y, fill = bins),
            width = 0.6, height = 0.6, na.rm = TRUE) +
  geom_sf(data = sa_outline,
          fill = "transparent", colour = "darkgrey",
          linewidth = 0.3, inherit.aes = FALSE) +
  scale_fill_manual(values = cols_spa_named, breaks = labs_spa, drop = FALSE) +
  coord_sf(xlim = sa_xlim, ylim = sa_ylim, expand = FALSE) +
  labs(fill = "Δ SPA (sd)\n(T3 − T1)") +
  ggtitle("Change in standardised precipitation anomaly (T3 − T1)") +
  theme_bw() +
  theme(text = element_text(size = 10),
        legend.position = "right",
        legend.key.width = grid::unit(0.5, "cm"),
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank())

delta_map_SPA
# save
ggsave(file.path(out_plots, "MAP_Delta_SPA_T3minusT1.png"),
       delta_map_SPA,
       width = 8,
       height = 4,
       dpi = 300)

# histograms (standardised and raw numbers)
p_hist_T1 <- ggplot(grid_precip) + geom_histogram(aes(x = SPA_T1), bins = 50) +
  theme_bw() + labs(title="Histogram of SPA values (T1)", x="SPA (sd)", y="Count")

p_hist_T3 <- ggplot(grid_precip) + geom_histogram(aes(x = SPA_T3), bins = 50) +
  theme_bw() + labs(title="Histogram of SPA values (T3)", x="SPA (sd)", y="Count")

p_hist_delta <- ggplot(grid_precip) + geom_histogram(aes(x = Delta_SPA_T3_T1), bins = 50) +
  theme_bw() + labs(title="Histogram of ΔSPA (T3 − T1)", x="ΔSPA (sd)", y="Count")

panel_hist_std <- (p_hist_T1 | p_hist_T3) / p_hist_delta
panel_hist_std

p_hist_raw_T1 <- ggplot(grid_precip) + geom_histogram(aes(x = pre_anom_T1), bins = 50, fill="grey40", colour="white") +
  theme_bw() + labs(title="Monthly precipitation anomaly (T1 vs 1901–1930)", x="Anomaly (mm/month)", y="Count")

p_hist_raw_T3 <- ggplot(grid_precip) + geom_histogram(aes(x = pre_anom_T3), bins = 50, fill="grey40", colour="white") +
  theme_bw() + labs(title="Monthly precipitation anomaly (T3 vs 1901–1930)", x="Anomaly (mm/month)", y="Count")

p_hist_raw_delta <- ggplot(grid_precip) + geom_histogram(aes(x = Delta_pre_anom_T3_T1), bins = 50, fill="grey40", colour="white") +
  theme_bw() + labs(title="Change in monthly precipitation anomaly (T3 − T1)", x="change in anomaly (mm/month)", y="Count")

panel_hist_raw <- (p_hist_raw_T1 | p_hist_raw_T3) / p_hist_raw_delta
panel_hist_raw

# save
ggsave(file.path(out_plots, "HIST_SPA_standardised.png"),
       panel_hist_std,
       width = 10,
       height = 7,
       dpi = 300)

ggsave(file.path(out_plots, "HIST_SPA_raw_mm_per_month.png"),
       panel_hist_raw,
       width = 10,
       height = 7,
       dpi = 300)


# make the colouring clearer 
p_palette_clear <- ggplot(plot_df_precip) +
  geom_tile(aes(x=x, y=y, fill=SPA_T3), width=0.7, height=0.7) +
  geom_sf(data=sa_outline, fill="transparent", colour="darkgrey", linewidth=0.3, inherit.aes=FALSE) +
  coord_sf(xlim=sa_xlim, ylim=sa_ylim, expand=FALSE) +
  scale_fill_gradient2(
    low = "#d73027",   # negative SPA- drying in red
    mid = "white",
    high = "#1a9850",  # positive SPA - wetting in green
    midpoint = 0,
    limits = SPA_limits,
    oob = scales::squish,
    name = "SPA (sd)") +
  theme_minimal()

p_palette_clear

# save the main dataframes in a standardised format for downstream modelling
spa_bins_10km <- grid_precip %>%
  dplyr::mutate(location = as.character(location)) %>%
  dplyr::select(
    location,
    base_mean_pre, base_sd_pre,
    pre_mean_T1, pre_mean_T2, pre_mean_T3,
    pre_anom_T1, pre_anom_T2, pre_anom_T3,
    SPA_T1, SPA_T2, SPA_T3)
# save
saveRDS(spa_bins_10km, file.path(outdir, "spa_bins_10km.rds"))

# delta
spa_delta_10km <- grid_precip %>%
  dplyr::mutate(location = as.character(location)) %>%
  dplyr::transmute(
    location,
    delta_spa      = SPA_T3 - SPA_T1,
    delta_pre_anom = pre_anom_T3 - pre_anom_T1)
# save
saveRDS(grid_precip,file.path(out_tables, "grid_precip_SPA_monthly.rds"))

saveRDS(spa_bins_10km,file.path(out_tables, "spa_bins_10km.rds"))

saveRDS(spa_delta_10km,file.path(out_tables, "spa_delta_T3minusT1_10km.rds"))


