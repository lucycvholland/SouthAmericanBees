################################################################################
## S2: BeeBDC data preparation
## Aim:
##   Standardise the merged bee occurrence records, incorporate Ecdysis
##   records and match database identifiers using BeeBDC (Dorey et al., 2023).
##
## Inputs:
##   - Data/DataImp_merged.rds
##   - Data/jbd_Ecd_data.csv (original formatted Ecdysis data)
##   - Data/Ecdysis_occs.csv (original Ecdysis data, if you want to rebuild)
##   - Data/01_prefilter_database.csv (original ID-matching reference)
##   - Data/00_prefilter_database.csv (original S2 output for checks)
##
## Outputs:
##   - Outputs/S2_outputs/tables/jbd_Ecd_data.csv
##   - Outputs/S2_outputs/tables/00_prefilter_database.csv
################################################################################
# packages
library(BeeBDC)
library(dplyr)
library(readr)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# output folders
out_dir <- file.path(root_dir, "Outputs", "S2_outputs")
out_tables <- file.path(out_dir, "tables")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)

# check original inputs
stopifnot(
  file.exists(file.path(data_dir, "DataImp_merged.rds")),
  file.exists(file.path(data_dir, "jbd_Ecd_data.csv")),
  file.exists(file.path(data_dir, "01_prefilter_database.csv")),
  file.exists(file.path(data_dir, "00_prefilter_database.csv")))

# load original S1 merge
DataImp <- readRDS(file.path(data_dir, "DataImp_merged.rds"))

if (is.null(names(DataImp))) {
  names(DataImp) <- c("Data_WebDL", "eml_files")}

# 2. INSPECT MERGED DATA
# Look at the structure of the merged dataset and review first few rows
str(DataImp$Data_WebDL)  
head(DataImp$Data_WebDL)

# 3. STANDARDIZE OCCURRENCE DATA
db_standardized <- DataImp$Data_WebDL %>%
  # Create a unique ID for each record
  dplyr::mutate(
    database_id = paste("BeedData_", 1:nrow(.), sep = ""),
    # Clean up catalogNumber by removing any unwanted text 
    catalogNumber = stringr::str_replace(
      catalogNumber, 
      pattern = ".*\\| specimennumber:", 
      replacement = ""
    )
  )

# 4. IMPORT ADDITIONAL DATA
# Ecdysis: a portal for live-data arthropod collections, https://ecdysis.org/index.php (2024)

# FALSE uses the original formatted Ecdysis dataset
# TRUE reruns the original Ecdysis formatting from the raw data
rerun_ecdysis <- FALSE

if (!rerun_ecdysis) {
  
  # original formatted Ecdysis data
  ecd_file <- file.path(data_dir, "jbd_Ecd_data.csv")
  
} else {
  
  # place the raw file outside Data to avoid overwriting original inputs
  ecd_dir <- file.path(out_dir, "ecdysis_rebuild")
  dir.create(ecd_dir, recursive = TRUE, showWarnings = FALSE)
  
  stopifnot(file.exists(file.path(data_dir, "Ecdysis_occs.csv")))
  
  # original BeeBDC Ecdysis formatting method
  Ecd_Data <- BeeBDC::readr_BeeBDC(
    dataset     = "Ecd",
    path        = ecd_dir,
    inFile      = "Ecdysis_occs.csv",
    outFile     = "jbd_Ecd_data.csv",
    dataLicense = "https://creativecommons.org/licenses/by-nc-sa/4.0/")
  
  ecd_file <- file.path(ecd_dir, "jbd_Ecd_data.csv")}

stopifnot(file.exists(ecd_file))

# keep a copy in S2 outputs
stopifnot(file.copy(ecd_file,
  file.path(out_tables, "jbd_Ecd_data.csv"),
  overwrite = TRUE))

# 5. MERGE ALL DATASETS 
# First change the class of some of the columns in the dataset to match those of additional datasets
db_standardized <- db_standardized %>%
  mutate(
    decimalLatitude  = as.numeric(decimalLatitude),
    decimalLongitude = as.numeric(decimalLongitude),
    startDayOfYear = as.integer(startDayOfYear),
    endDayOfYear = as.integer(endDayOfYear),
    day = as.integer(day),
    month = as.integer(month),
    year = as.integer(year),
    individualCount = as.integer(individualCount),
    coordinateUncertaintyInMeters = as.double(coordinateUncertaintyInMeters),
  )

# Bind additional datasets with the standardised main database
db_standardized <- suppressWarnings(
  dplyr::bind_rows(
    db_standardized,
    readr::read_csv(
      ecd_file,
      col_types = BeeBDC::ColTypeR())))

# 6. MATCH DATABASE IDs (OPTIONAL)
# Read original reference used for matching database identifiers
priorRun <- readr::read_csv(
  file.path(data_dir, "01_prefilter_database.csv"),
  col_types = BeeBDC::ColTypeR())

# Attempt to match existing database IDs from prior runs
db_standardized <- BeeBDC::idMatchR(
  currentData = db_standardized,
  priorData   = priorRun,
  matchBy     = tibble::lst(
    c("gbifID", "dataSource"),
    c("catalogNumber", "institutionCode", "dataSource", "decimalLatitude", "decimalLongitude"),
    c("occurrenceID", "dataSource", "decimalLatitude", "decimalLongitude"),
    c("recordId", "dataSource", "decimalLatitude", "decimalLongitude"),
    c("id", "dataSource", "decimalLatitude", "decimalLongitude"),
    c("catalogNumber", "institutionCode", "dataSource", "decimalLatitude", "decimalLongitude")))

# 7. SAVE THE PRE-FILTER DATA
db_standardized %>%
  readr::write_excel_csv(
    file.path(out_tables, "00_prefilter_database.csv"))