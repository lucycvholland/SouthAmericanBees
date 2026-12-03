################################################################################
## S7: BeeBDC de-duplication
## Aim:
##   Identify and flag duplicate bee occurrence records using BeeBDC
##   (Dorey et al., 2023).
##
## Inputs:
##   - Data/04_time_database.csv (original S6 temporal output)
##
## Outputs:
##   - Outputs/S7_outputs/tables/04_2_dup_database.csv
##   - Duplicate reports and updated quality flags
##
##   nb duplicate records are flagged rather than removed at this stage
################################################################################
# packages
library(BeeBDC)
library(dplyr)
library(readr)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# output folders
out_dir <- file.path(root_dir, "Outputs", "S7_outputs")
out_tables <- file.path(out_dir, "tables")
out_reports <- file.path(out_dir, "reports")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_reports, recursive = TRUE, showWarnings = FALSE)

# paths used by the original workflow
InterPath <- out_tables

# shared flag reports from earlier cleaning stages
ReportPath <- file.path(root_dir, "Outputs", "S3_outputs", "reports")
dir.create(ReportPath, recursive = TRUE, showWarnings = FALSE)

# 1. LOAD PREVIOUS DATASET
input_file <- file.path(data_dir, "04_time_database.csv")
stopifnot(file.exists(input_file))

check_time <- readr::read_csv(
  input_file,
  col_types = BeeBDC::ColTypeR())

# temporary input checks
stopifnot(
  nrow(check_time) == 592026,
  !anyDuplicated(check_time$database_id),
  all(c("database_id", "scientificName", "eventDate",
        "decimalLatitude", "decimalLongitude",
        "dataSource") %in% names(check_time))
)

print(table(check_time$dataSource, useNA = "ifany"))
# 2. FLAG POTENTIAL DUPLICATES
# BeeBDC::dupeSummary() identifies/flags duplicates based on your chosen method
check_time <- BeeBDC::dupeSummary(
  data = check_time,
  path = paste0(ReportPath, "/"),
  
  # 'duplicatedBy = "collectionInfo"' checks duplicates using collection details 
  # (latitude, longitude, eventDate, recordedBy, catalogNumber, etc.) 
  duplicatedBy = "collectionInfo", 
  
  # Columns used to calculate completeness and sort which duplicate is "best" to keep
  completeness_cols = c("decimalLatitude", "decimalLongitude", "scientificName", "eventDate"),
  
  # Columns used by the 'collectionInfo' method to identify duplicates
  collectionCols = c("decimalLatitude", "decimalLongitude", "scientificName", "eventDate", "recordedBy"),
  
  # Additional columns combined one-by-one with collectionCols
  collectInfoColumns = c("catalogNumber", "otherCatalogNumbers"),
  
  # Custom comparisons that do not use thresholds
  CustomComparisonsRAW = dplyr::lst(c("catalogNumber", "institutionCode", "scientificName")),
  
  # Other custom comparisons that use character and numeric thresholds
  CustomComparisons = dplyr::lst(
    c("gbifID", "scientificName"),
    c("occurrenceID", "scientificName"),
    c("recordId", "scientificName"),
    c("id", "scientificName")
  ),
  
  # The order in which to prefer data sources if a duplicate is found
  sourceOrder = c("GBIF_Apidae","iDigBio_Apidae","SCAN_Apidae","Ecd_Anthophila"),
  
  # Character/number thresholds for matching or ignoring slight differences
  characterThreshold   = 2,
  numberThreshold      = 3,
  numberOnlyThreshold  = 5
) %>%
  # Convert to tibble if needed
  tibble::as_tibble()

# 3. SAVE DE-DUPLICATED DATA
# Save full occurrence dataset with duplicate flags for S8
readr::write_excel_csv(check_time, file.path(out_tables, "04_2_dup_database.csv"))

# 4. RECORD FLAG UPDATES
BeeBDC::flagRecorder(
  data      = check_time,
  outPath   = ReportPath,
  fileName  = paste0("flagsRecorded_", Sys.Date(), ".csv"),
  idColumns = c("database_id", "id", "catalogNumber", "occurrenceID", "dataSource"),
  append    = TRUE,
  printSummary = TRUE
)

#
