###############################################################################
## Script 3. Initial Flags
## Note: This script contains the methods to flag occurrences with common issues
# This script is based on the BeeBDC workflow created by Dorey et al., (2023)
###############################################################################
# packages
library(BeeBDC)
library(bdc)
library(dplyr)
library(readr)
library(stringfish)
library(rnaturalearthdata)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# output folders
out_dir <- file.path(root_dir, "Outputs", "S3_outputs")
out_tables <- file.path(out_dir, "tables")
out_reports <- file.path(out_dir, "reports")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_reports, recursive = TRUE, showWarnings = FALSE)

# paths used by the original BeeBDC functions
OutPath_Intermediate <- out_tables
InterPath <- out_tables
CheckPath <- out_reports
ReportPath <- out_reports

# check original S2 input
stopifnot(file.exists(file.path(data_dir, "00_prefilter_database.csv")))

# 2. LOAD PRE-FILTERED DATABASE
db_standardized <- readr::read_csv(file.path(data_dir, "00_prefilter_database.csv"),col_types = BeeBDC::ColTypeR())

# 3. FLAG MISSING SCIENTIFIC NAME
# Flag occurrences without a valid scientificName
check_pf <- bdc::bdc_scientificName_empty(
  data = db_standardized,
  sci_name = "scientificName")

# Remove the large dataset from memory to save space
rm(db_standardized)

# Remove duplicate flag column if present
if (".scientificName_empty.1" %in% names(check_pf)) {
  check_pf <- check_pf %>%
    dplyr::select(-.scientificName_empty) %>%
    dplyr::rename(.scientificName_empty = .scientificName_empty.1)
}

# Ensure the expected column exists
stopifnot(".scientificName_empty" %in% names(check_pf))

# Ensure `.scientificName_empty` is logical
check_pf <- check_pf %>%
  dplyr::mutate(.scientificName_empty = as.logical(.scientificName_empty))

# 4. FLAG MISSING COORDINATES
# Flag occurrences with missing decimalLatitude/decimalLongitude
check_pf <- bdc::bdc_coordinates_empty(data = check_pf, lat = "decimalLatitude",
                                       lon = "decimalLongitude")

# bdc_coordinates_empty adds `.coordinates_empty` columns. Consolidate them:
# Convert all .coordinates_empty columns to logical
check_pf <- check_pf %>%
  dplyr::mutate(across(starts_with(".coordinates_empty"), as.logical))

# Combine multiple .coordinates_empty columns into a single column
check_pf <- check_pf %>%
  dplyr::mutate(
    .coordinates_empty = coalesce(
      !!!dplyr::select(., starts_with(".coordinates_empty"))
    )
  ) %>%
  dplyr::select(-dplyr::starts_with(".coordinates_empty"), .coordinates_empty)

# 5. FLAG OUT-OF-RANGE COORDINATES
# Flag coordinates outside valid Earth bounds (-90 to 90 lat, -180 to 180 lon).
check_pf <- bdc::bdc_coordinates_outOfRange(data = check_pf, lat = "decimalLatitude",
                                            lon = "decimalLongitude")


# Consolidate new .coordinates_outOfRange columns into a single column
check_pf <- check_pf %>%
  dplyr::mutate(across(starts_with(".coordinates_outOfRange"), as.logical)) %>%
  dplyr::mutate(
    .coordinates_outOfRange = coalesce(
      !!!dplyr::select(., starts_with(".coordinates_outOfRange"))
    )
  ) %>%
  dplyr::select(-dplyr::starts_with(".coordinates_outOfRange"), .coordinates_outOfRange)

# 6. FLAG BASIS OF RECORD
# Flag occurrences that do NOT match the list of acceptable basisOfRecord values
check_pf <- bdc::bdc_basisOfRecords_notStandard(
  data           = check_pf,
  basisOfRecord  = "basisOfRecord",
  names_to_keep  = c(
    # Standard plus common variants
    "Event",
    "HUMAN_OBSERVATION", "HumanObservation",
    "LIVING_SPECIMEN", "LivingSpecimen",
    "MACHINE_OBSERVATION", "MachineObservation",
    "MATERIAL_SAMPLE", "MaterialSample",
    "OBSERVATION", "Occurrence", "Specimen", "Taxon",
    "Preserved Specimen", "PRESERVED_SPECIMEN", "PreservedSpecimen",
    "preservedspecimen Specimen", "preservedspecimen", "Preservedspecimen",
    "O", "S",
    "UNKNOWN", "", NA, "NA",
    "LITERATURE", "None", "Pinned Specimen", "Voucher reared", "Emerged specimen"
  )
)

# 7. COUNTRY NAME HARMONIZATION
# Attempt to fix up country names, especially for South America
check_pf_noNa <- BeeBDC::countryNameCleanR(
  data = check_pf,
  commonProblems = dplyr::tibble(
    problem = c('Arg.', 'Brasil', 'Braz.', 'Bol.', 'Chile.', 'Col.', 'Ecu.', 'Guy.',
                'Par.', 'Peru.', 'Sur.', 'Urug.', 'Ven.', 'Venezuela Rep.', 'Ven. Bolivar', "México", "MEXICO", 
                "Perú", "PERU", "Republic of Peru",
                "Panamá", "PANAMA", "PANAMa","Equador", "ECUADOR", "Republic of Ecuador", "Bolívia", "BOLIVIA",
                "Colômbia", "COLOMBIA","GUATEMALA", "COSTA RICA","BRASIL"),
    fix     = c('Argentina', 'Brazil', 'Brazil', 'Bolivia', 'Chile', 'Colombia', 'Ecuador',
                'Guyana', 'Paraguay', 'Peru', 'Suriname', 'Uruguay',
                'Venezuela', 'Venezuela', 'Venezuela', "Mexico", "Mexico","Peru", "Peru", "Peru","Panama", "Panama",     "Panama","Ecuador", "Ecuador", "Ecuador","Bolivia", "Bolivia","Colombia", "Colombia","Guatemala", "Costa Rica", "Brazil")
  )
)
# Define the list of South American countries you actually want to keep
southAmericanCountries <- c(
  "Argentina", 
  "Bolivia", 
  "Brazil", 
  "Chile", 
  "Colombia", 
  "Ecuador", 
  "French Guiana", 
  "Guyana", 
  "Paraguay", 
  "Peru", 
  "Suriname", 
  "Uruguay", 
  "Venezuela"
)

# Filter out all rows that are not in South America
check_pf_noNa <- check_pf_noNa %>%
  dplyr::filter(country %in% southAmericanCountries)

# Use chunker to check/fix country names & coordinates in larger datasets
suppressWarnings(
  countryOutput <- BeeBDC::jbd_CfC_chunker(
    data         = check_pf_noNa,
    lat          = "decimalLatitude",
    lon          = "decimalLongitude",
    country      = "country",
    stepSize     = 1000000,
    chunkStart   = 1,
    path         = OutPath_Intermediate,
    scale        = "large",
    mc.cores     = 1
  ),
  classes = "warning"
)

# Merge back the updated country names (if any) into your main dataset
check_pf <- dplyr::left_join(
  x       = check_pf,
  y       = countryOutput,
  by      = "database_id",
  suffix  = c("", "CO")
) %>%
  dplyr::mutate(
    country = dplyr::if_else(is.na(country), countryCO, country)
  ) %>%
  dplyr::distinct()

#Keep only rows that have a chunker-suggested countryCO and that is in South America
check_pf <- check_pf %>%
  dplyr::filter(
    !is.na(countryCO),
    countryCO %in% southAmericanCountries
  )

# Clean up intermediate objects from memory
rm(check_pf_noNa, countryOutput)

# 8. STANDARDISE COUNTRY NAMES
# Standardise the country names and add ISO2 codes
# Remove existing 'countryCode' or 'country_suggested' columns to avoid duplicates
check_pf <- check_pf %>%
  dplyr::select(!tidyselect::any_of(c("countryCode", "country_suggested"))) %>%
  bdc::bdc_country_standardized(
    country = "country"
  )

# 9. FLAG TRANSPOSED COORDINATES
# base directory for BeeBDC coordinate-checking outputs
CheckPath <- out_dir
# Identify coordinates that appear transposed (lat <-> lon)
check_pf <- BeeBDC::jbd_Ctrans_chunker(
  data            = check_pf,
  id              = "database_id",
  lat             = "decimalLatitude",
  lon             = "decimalLongitude",
  country         = "country",
  countryCode     = "countryCode",
  border_buffer   = 0.2,
  save_outputs    = TRUE,
  sci_names       = "scientificName",
  stepSize        = 1000000,
  chunkStart      = 1,
  append          = FALSE,
  progressiveSave = FALSE,
  scale           = "large",
  path            = CheckPath,
  mc.cores        = 1
)
# Quick count of how many were flagged as transposed
table(check_pf$coordinates_transposed, useNA = "always")

# Save the updated dataset
check_pf %>%
  readr::write_excel_csv(
    file.path(InterPath, "01_prefilter_database.csv")
  )

# 10. FLAG COORDS vs. COUNTRY

# Flag records where coordinates may be inconsistent with the country provided
check_pf <- BeeBDC::jbd_coordCountryInconsistent(
  data = check_pf,
  lon  = "decimalLongitude",
  lat  = "decimalLatitude",
  scale = 50,
  pointBuffer = 0.01
)

check_pf %>%
  readr::write_excel_csv(
    file.path(InterPath, "01_prefilter_database.csv")
  )

# 11. FLAG COORDS FROM LOCALITY
# Identify records whose coordinates might be extracted from locality info
xyFromLocality <- bdc::bdc_coordinates_from_locality(
  data      = check_pf,
  locality  = "locality",
  lon       = "decimalLongitude",
  lat       = "decimalLatitude",
  save_outputs = FALSE
)

# Save the coordinates from locality data
xyFromLocality %>%
  readr::write_excel_csv(
    file.path(InterPath, "01_coordinates_from_locality.csv")
  )

# Remove intermediate object
rm(xyFromLocality)

# 12. FLAG ABSENT RECORDS
# Mark records flagged as "absent" in occurrenceStatus
check_pf <- BeeBDC::flagAbsent(
  data    = check_pf,
  PresAbs = "occurrenceStatus"
)


# 13. FLAG LICENSE ISSUES
# Flag records that cannot be used due to license restrictions
check_pf <- BeeBDC::flagLicense(
  data              = check_pf,
  strings_to_restrict = "all",
  excludeDataSource   = NULL
)

# 14. FLAG GBIF ISSUES
# Flag occurrences that have specific GBIF issue flags (e.g., COORDINATE_INVALID)
check_pf <- BeeBDC::GBIFissues(
  data        = check_pf,
  issueColumn = "issue",
  GBIFflags   = c("COORDINATE_INVALID", "ZERO_COORDINATE")
)

# 15. CREATE FLAG REPORTS

# Limit the dataset to selected columns for the report
flag_report_columns <- c(
  "database_id", "id", "catalogNumber", "occurrenceID", "dataSource",
  ".scientificName_empty", ".coordinates_empty", ".coordinates_outOfRange",
  ".basisOfRecords_notStandard", ".coordinates_country_inconsistent",
  ".occurrenceAbsent", ".unLicensed", ".GBIFflags", ".summary"
)

check_pf_filtered <- check_pf %>%
  dplyr::select(all_of(flag_report_columns))

# Convert the character columns to nummeric where necessary
#check_pf_filtered <- check_pf_filtered %>%
#  dplyr::mutate(across(
#    c("database_id","id","catalogNumber","occurrenceID","dataSource",
#      ".scientificName_empty",".summary"),
#    as.numeric
#  ))

# Record flags in a CSV file for reference
flagFile <- BeeBDC::flagRecorder(
  data           = check_pf_filtered,
  outPath        = ReportPath,
  fileName       = paste0("flagsRecorded_", Sys.Date(), ".csv"),
  idColumns      = c("database_id", "id", "catalogNumber", "occurrenceID", "dataSource"),
  append         = FALSE
)

# Update the `.summary` column to reflect the new flags
check_pf_filtered <- BeeBDC::summaryFun(
  data               = check_pf_filtered,
  dontFilterThese    = NULL,
  removeFilterColumns = FALSE,
  filterClean        = FALSE
)

# Create a bdc report
report <- bdc::bdc_create_report(
  data          = check_pf_filtered,
  database_id   = "database_id",
  workflow_step = "prefilter",
  save_report   = TRUE
)
# 16. SAVE INTERMEDIATE DATA

# save the full flagged occurrence dataset for S4
readr::write_excel_csv(check_pf, file.path(out_tables, "01_prefilter_output.csv"))

# save the reduced flag table separately for reference
readr::write_excel_csv(check_pf_filtered, file.path(out_tables, "01_prefilter_flags.csv"))