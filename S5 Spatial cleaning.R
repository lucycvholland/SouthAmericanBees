################################################################################
## S5: BeeBDC spatial cleaning
## Aim:
##   Identify and flag spatial errors in South American bee occurrence data
##   using BeeBDC and CoordinateCleaner (Dorey et al., 2023).
##
## Inputs:
##   - Data/02_taxonomy_database.csv (original S4 taxonomy output)
##   - BeeBDC country checklist
##
## Outputs:
##   - Outputs/S5_outputs/tables/03_space_inter_database.csv
##   - Outputs/S5_outputs/tables/03_space_database.csv
##   - Outputs/S5_outputs/tables/03_space_griddedDatasets.csv
##   - Outputs/S5_outputs/tables/03_space_failedCountryChecklist.csv
##   - Spatial reports and figures
################################################################################
# packages
library(BeeBDC)
library(bdc)
library(dplyr)
library(readr)
library(CoordinateCleaner)
library(tidyr)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# output folders
out_dir <- file.path(root_dir, "Outputs", "S5_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")
out_reports <- file.path(out_dir, "reports")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)
dir.create(out_reports, recursive = TRUE, showWarnings = FALSE)

# paths used by the original BeeBDC workflow
InterPath <- out_tables

# shared flag report from S3 and S4
ReportPath <- file.path(root_dir, "Outputs", "S3_outputs", "reports")
dir.create(ReportPath, recursive = TRUE, showWarnings = FALSE)

# 1. LOAD THE LATEST DATASET
# load the original S4 taxonomy output
input_file <- file.path(data_dir, "02_taxonomy_database.csv")
stopifnot(file.exists(input_file))

database <- readr::read_csv(
  input_file,
  col_types = BeeBDC::ColTypeR())

print(table(database$dataSource, useNA = "ifany"))

# 2. FLAG IMPRECISE COORDINATES
# jbd_coordinates_precision flags coordinates that appear too rounded (based on a specified number of decimal places).
check_space <- BeeBDC::jbd_coordinates_precision(data = database, lon = "decimalLongitude",
                                                 lat = "decimalLatitude", ndec = 1)  # number of decimals to be tested

# Remove the large 'database' object from memory
rm(database)

# Save the flagged dataset
check_space %>%
  readr::write_excel_csv(., file.path(out_tables, "03_space_inter_database.csv"))

# 3. CHECK COMMON SPATIAL ISSUES
# We only apply CoordinateCleaner on records that were not flagged as missing coords or out-of-range coords. So we subset first (to only spatially 'valid' corrdinates):
tempSpace <- check_space %>%
  # Filter out records with coordinates flagged as empty or out of range
  dplyr::filter(!.coordinates_empty == FALSE) %>%
  dplyr::filter(!.coordinates_outOfRange == FALSE)

# Remove any duplicated column names
tempSpace <- tempSpace[, !duplicated(colnames(tempSpace))]

# Use CoordinateCleaner::clean_coordinates to flag common spatial issues in biodiversity datasets
# (e.g., capitals, centroids, zeros, GBIF HQ, etc.)
tempSpace <- CoordinateCleaner::clean_coordinates(
  x            = tempSpace,
  lon          = "decimalLongitude",
  lat          = "decimalLatitude",
  species      = "scientificName",
  countries    = NULL, 
  tests        = c(
    "capitals",     # within 0.5km of capital centroids
    "centroids",    # within 1km around country/province centroids
    "equal",        # identical lat/long
    "gbif",         # near GBIF headquarters
    "institutions", # near museums/herbaria
    "zeros"         # at 0,0
  ),
  capitals_rad    = 1000,
  centroids_rad   = 500,
  centroids_detail= "both",
  inst_rad        = 100,  
  range_rad       = 0,
  zeros_rad       = 0.5,
  value           = "spatialvalid"
)

# Make column names unique to avoid merges or binding issues
colnames(tempSpace) <- make.unique(colnames(tempSpace))

# Remove any duplicated columns again
tempSpace <- tempSpace[, !duplicated(colnames(tempSpace))]

# Remove the .summary column if duplicated, then convert to tibble
tempSpace <- tempSpace %>%
  dplyr::select(!tidyselect::starts_with(".summary")) %>%
  dplyr::tibble()

# Re-merge flagged data into the original check_space
check_space <- tempSpace %>%
  dplyr::bind_rows(
    check_space %>%
      dplyr::filter(.coordinates_empty == FALSE | .coordinates_outOfRange == FALSE)
  )

# Remove tempSpace from memory
rm(tempSpace)

# Save the intermediate dataset.
check_space %>%
  readr::write_excel_csv(file.path(out_tables, "03_space_inter_database.csv"))

# 4. DIAGONAL / SEQUENCE CHECK
# "diagonAlley" identifies suspicious coordinate sequences that might arise 
# from fill-down or systematic errors.
check_space <- BeeBDC::diagonAlley(
  data            = check_space,
  minRepeats      = 6,        # minimum number of repeats in a sequence
  ndec            = 3,        # number of decimals for lat/lon
  groupingColumns = c("eventDate", "recordedBy", "datasetName"),
  mc.cores        = 1
)

# 5. DETECT GRIDDED DATASETS
# Looking for suspicious gridding patterns within each dataset.
griddingDF <- check_space %>%
  tidyr::drop_na(c("decimalLatitude", "decimalLongitude")) %>%
  dplyr::group_by(datasetName) %>%
  # Keep only unique coordinate pairs for each dataset
  dplyr::distinct(decimalLongitude, decimalLatitude, .keep_all = TRUE) %>%
  # Filter to datasets with at least 4 records
  dplyr::filter(dplyr::n() >= 4) %>%
  dplyr::ungroup()

# Identify grid patterns using CoordinateCleaner::cd_round
gridded_datasets <- CoordinateCleaner::cd_round(
  x                = griddingDF, 
  lon              = "decimalLongitude",
  lat              = "decimalLatitude",
  ds               = "datasetName",
  T1               = 7,
  min_unique_ds_size = 4,
  test             = "both",
  value            = "dataset",
  graphs           = FALSE,
  verbose          = TRUE,
  reg_out_thresh   = 2,
  reg_dist_min     = 0.1,
  reg_dist_max     = 10
) %>%
  dplyr::tibble()

# The griddingDF is no longer needed. remove it.
rm(griddingDF)

# Integrate these results with the main dataset.
check_space <- check_space %>%
  # Join the datasets
  dplyr::left_join(
    # Select the columns of interest
    dplyr::select(gridded_datasets, dataset, lon.flag, lat.flag, summary),
    by = c("datasetName" = "dataset")) %>%
  # Make new columns with more-consistent naming and change the NA vlaues to = TRUE (not flagged)
  dplyr::mutate(.lonFlag = tidyr::replace_na(lon.flag, TRUE),
                .latFlag = tidyr::replace_na(lat.flag, TRUE),
                .gridSummary = tidyr::replace_na(summary, TRUE)) %>%
  # Remove old columns
  dplyr::select(!c(lon.flag, lat.flag, summary))

# Save gridded_datasets separately
gridded_datasets %>%
  readr::write_excel_csv(file.path(out_tables, "03_space_griddedDatasets.csv"))

# Now remove this file.
rm(gridded_datasets)

# 6. FLAG RECORDS WITH HIGH UNCERTAINTY
# coordUncerFlagR flags records exceeding a specified coordinateUncertaintyInMeters.
check_space <- BeeBDC::coordUncerFlagR(data = check_space, uncerColumn = "coordinateUncertaintyInMeters",
                                       threshold = 1000)


# 7. CHECK SPECIES AGAINST COUNTRY CHECKLISTS
# countryOutlieRs checks for species that should not appear in certain countries based on a curated checklist from Discover Life.

# Load the country-level checklist from BeeBDC
checklistFile <- BeeBDC::beesChecklist()

# Flag outliers at the country level
check_space <- BeeBDC::countryOutlieRs(
  checklist           = checklistFile,
  data                = check_space,
  keepAdjacentCountry = TRUE,
  pointBuffer         = 0.05,
  scale               = 50,  # Larger scale is faster, smaller is more detailed
  mc.cores            = 1
)

# A list of failed species-country combinations and their numbers can be output here
# Save details of flagged (FALSE) records for review
check_space %>%
  dplyr::filter(.countryOutlier == FALSE) %>%
  dplyr::select(database_id, scientificName, country) %>%
  dplyr::group_by(scientificName) %>%
  dplyr::mutate(count_scientificName = n()) %>%
  dplyr::distinct(scientificName, country, .keep_all = TRUE) %>%
  readr::write_excel_csv(file.path(out_tables, "03_space_failedCountryChecklist.csv"))

# 8. REBUILD .summary AND MAP FLAGS
# Assemble maps of potential spatial errors and outliers, either one flag at a time or using the .summary column. 

# Identify columns starting with '.' that hold flag info
flag_columns <- grep("^\\.", colnames(check_space), value = TRUE)

# Convert these columns to logical so summaryFun can sum them
check_space[flag_columns] <- lapply(check_space[flag_columns], function(col) {
  if (!is.logical(col)) {
    as.logical(col) # Convert strings "TRUE"/"FALSE" to NA if not logical
 } else {
    col
  }
})

# Rebuild the .summary column.
check_space <- BeeBDC::summaryFun(data = check_space, 
                                  dontFilterThese = ".gridSummary",
                                  removeFilterColumns = FALSE,
                                     filterClean = FALSE)

# Example quick map of flagged records
check_space %>%
  dplyr::filter(.summary == FALSE) %>%  # only flagged records
  bdc::bdc_quickmap(
    data = .,
    lon = "decimalLongitude",
    lat = "decimalLatitude",
    col_to_map = ".summary",
    size = 0.9
  )

# 9. REPORTS AND FIGURES
# Create the space report using bdc.
report <- bdc::bdc_create_report(
  data          = dplyr::tibble(check_space %>% dplyr::select(!.uncer_terms)),
  database_id   = "database_id",
  workflow_step = "space",
  save_report   = TRUE
)

# Space figures
# Create figures for the spatial data filtering results.
(figures <- BeeBDC::jbd_create_figures(data = dplyr::tibble(check_space %>%
                                                              dplyr::select(!.uncer_terms)), path = out_dir, database_id = "database_id",
                                       workflow_step = "space", save_figures = TRUE))

#For examining the figures, the options are:
  
#  .cap = Records around country capital centroid

#.cen = Records around country or province centroids

#.dbl = Duplicated coordinates per species

#.equ = Identical coordinates

#.otl = Geographical outliers

#.gbf = Records around the GBIF headquarters

#.inst = Records around biodiversity institutions

#.rou = Rounded (probably imprecise) coordinates

#.urb = Records within urban areas — (Likely not relevant for bees.)

#You can examine these figures, for example, by running:
figures$.rou

# 10. SAVE FINAL SPATIAL DATA
# Save the intermediate (or final) dataset
check_space %>%
  readr::write_excel_csv(file.path(out_tables, "03_space_inter_database.csv"))
# Append new flags to an ongoing flags file
BeeBDC::flagRecorder(
  data       = check_space,
  outPath    = ReportPath,
  fileName   = paste0("flagsRecorded_", Sys.Date(), ".csv"),
  idColumns  = c("database_id", "id", "catalogNumber", "occurrenceID", "dataSource"),
  append     = TRUE,
  printSummary = TRUE
)

# save the final spatially flagged occurrence database
readr::write_excel_csv(
  check_space,
  file.path(out_tables, "03_space_database.csv")
)