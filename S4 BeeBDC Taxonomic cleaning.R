################################################################################
## S4: BeeBDC taxonomic cleaning
## Aim:
##   Clean scientific names and harmonise bee taxonomy using BeeBDC
##   (Dorey et al., 2023).
##
## Inputs:
##   - Data/01_prefilter_output.csv (full S3 occurrence dataset)
##   - BeeBDC taxonomy reference
##
## Outputs:
##   - Outputs/S4_outputs/tables/02_taxonomy_database.csv
##   - Updated BeeBDC flag report
################################################################################

# packages
library(BeeBDC)
library(bdc)
library(dplyr)
library(readr)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# output folders
out_dir <- file.path(root_dir, "Outputs", "S4_outputs")
out_tables <- file.path(out_dir, "tables")
out_reports <- file.path(out_dir, "reports")
# report created by S3, to which S4 appends taxonomy flags
ReportPath <- file.path(root_dir, "Outputs", "S3_outputs", "reports")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_reports, recursive = TRUE, showWarnings = FALSE)
dir.create(ReportPath, recursive = TRUE, showWarnings = FALSE)

# original S3 input
s3_input <- file.path(data_dir, "01_prefilter_output.csv")

# stop if the complete S3 dataset has not yet been located
stopifnot(file.exists(s3_input))

database <- readr::read_csv(
  s3_input,
  col_types = BeeBDC::ColTypeR()
)

# temporary checks
stopifnot(
  nrow(database) == 592026,
  all(c("database_id", "scientificName", "country",
        "decimalLatitude", "decimalLongitude",
        ".GBIFflags") %in% names(database))
)

# 2. REMOVE EXISTING 'names_clean' COLUMN
# Remove names_clean if it already exists (i.e. you have run the following functions before on this dataset before).
database <- database %>%
  dplyr::select(!tidyselect::any_of("names_clean"))

# 3. CLEAN SCIENTIFIC NAMES WITH BDC FUNCTIONS
# This step cleans the database’s scientificName column.
# bdc_clean_names() standardizes the scientificName column:
#  - removes family names appended at the front
#  - removes uncertainty markers
#  - capitalises genus names correctly
parse_names <- bdc::bdc_clean_names(
  sci_names   = database$scientificName,
  save_outputs = FALSE
)

# Keep only '.uncer_terms' and 'names_clean' from the parse_names object
parse_names <- parse_names %>%
  dplyr::select(.uncer_terms, names_clean)

# Merge these cleaned names back into the main dataset
# add cleaned scientific names and uncertainty flags
database <- dplyr::bind_cols(database, parse_names)

# Remove parse_names from environment to save memory
rm(parse_names)

# 4. HARMONISE TAXONOMY AGAINST BEEBDC FILES
# Download the custom taxonomy file from the BeeBDC package and Discover Life website.
taxonomyFile <- BeeBDC::beesTaxonomy()

# Harmonise the names in the occurrence tibble. This flags the occurrences without a matched name and matches names to their correct name according to Discover Life.
database <- BeeBDC::harmoniseR(
  path     = out_dir,      # Where outputs will be stored (if any)
  taxonomy = taxonomyFile,  # The BeeBDC-provided taxonomy file
  data     = database,
  mc.cores = 1
)

# Remove this file
rm(taxonomyFile)

# 5. SAVE THE HARMONIZED DATASET
readr::write_excel_csv(database, file.path(out_tables, "02_taxonomy_database.csv"))

# 6. PREPARE A TAXONOMY-FLAGGED SUBSET
# Specify the columns to keep for the flag report
flag_report_taxonomy_columns <- c(
  "database_id", "id", "catalogNumber", "occurrenceID", "dataSource",
  ".scientificName_empty", ".coordinates_empty", ".coordinates_outOfRange",
  ".basisOfRecords_notStandard", ".coordinates_country_inconsistent",
  ".occurrenceAbsent", ".unLicensed", ".GBIFflags", ".summary", ".invalidName"
)

# Create a smaller dataframe containing only these flag columns
database_filtered <- database %>%
  dplyr::select(all_of(flag_report_taxonomy_columns))

# 7. SAVE / UPDATE FLAG FILE WITH NEW FIELDS
# The flagRecorder() function updates or appends to an existing flag file.
# 'append = TRUE' will add to the previous flagsRecorded file.
flagFile <- BeeBDC::flagRecorder(
  data         = database_filtered,
  outPath      = ReportPath,
  fileName     = paste0("flagsRecorded_", Sys.Date(), ".csv"),
  idColumns    = c("database_id", "id", "catalogNumber",
                   "occurrenceID", "dataSource"),
  append       = TRUE,
  printSummary = TRUE
)
