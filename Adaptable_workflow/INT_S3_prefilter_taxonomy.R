###############################################################################
## INT_S3_prefilter_taxonomy.R
## Initial occurrence flags, country checks, and taxonomic cleaning
###############################################################################

source("INT_S1_configuration.R")

# 1. Install and load packages

required_packages <- c(
  "dplyr",
  "tidyr",
  "readr",
  "stringr",
  "tibble",
  "BeeBDC",
  "bdc",
  "rnaturalearthdata")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)}
  library(pkg, character.only = TRUE)}

# 2. Load prepared data

check_pf <- readr::read_csv(
  file.path(InterPath, "00_prefilter_database.csv"),
  col_types = BeeBDC::ColTypeR(), # ColTypeR provides a standardised set of column names and data types
  show_col_types = FALSE)

# 3. Basic prefilter flags

# These steps do not remove records but add TRUE/FALSE flag columns to the dataset
# TRUE means the check is passed
# the actual filtering/removal of failed records happens later
# Each check is controlled by a toggle in INT_S1_configuration.R

# Flag records with missing scientific names
if (isTRUE(cleaning_options$flag_missing_scientific_name)) {
  
  check_pf <- bdc::bdc_scientificName_empty(data = check_pf, sci_name = "scientificName")
  
  # If duplicate columns were created by rerunning, keep one clean version
  sci_name_cols <- grep("^\\.scientificName_empty", names(check_pf), value = TRUE)
  
  if (length(sci_name_cols) > 1) {
    check_pf <- check_pf %>%
      dplyr::mutate(
        dplyr::across(dplyr::all_of(sci_name_cols), as.logical),
        .scientificName_empty = dplyr::coalesce( # dplyr::coalesce() takes the first non-NA value across the duplicate columns
          !!!dplyr::select(., dplyr::all_of(sci_name_cols)))) %>%
      dplyr::select(-dplyr::all_of(setdiff(sci_name_cols, ".scientificName_empty")))}}

#  Flag records with missing coordinates
# bdc_coordinates_empty() checks whether decimalLatitude or decimalLongitude
# are missing
if (isTRUE(cleaning_options$flag_missing_coordinates)) {
  
  check_pf <- bdc::bdc_coordinates_empty(
    data = check_pf,
    lat = "decimalLatitude",
    lon = "decimalLongitude")
  
  coord_empty_cols <- grep("^\\.coordinates_empty", names(check_pf), value = TRUE)
  
  if (length(coord_empty_cols) > 1) {
    check_pf <- check_pf %>%
      dplyr::mutate(
        dplyr::across(dplyr::all_of(coord_empty_cols), as.logical),
        .coordinates_empty = dplyr::coalesce(
          !!!dplyr::select(., dplyr::all_of(coord_empty_cols)))) %>%
      dplyr::select(-dplyr::all_of(setdiff(coord_empty_cols, ".coordinates_empty")))}}

# Flag records with impossible coordinate values
# bdc_coordinates_outOfRange() checks whether coordinates fall outside valid
# global latitude/longitude ranges. Valid ranges are approximately
# latitude:  -90 to 90
# longitude: -180 to 180
if (isTRUE(cleaning_options$flag_out_of_range_coordinates)) {
  check_pf <- bdc::bdc_coordinates_outOfRange(
    data = check_pf,
    lat = "decimalLatitude",
    lon = "decimalLongitude")
  
  coord_range_cols <- grep("^\\.coordinates_outOfRange", names(check_pf), value = TRUE)
  
  if (length(coord_range_cols) > 1) {
    check_pf <- check_pf %>%
      dplyr::mutate(
        dplyr::across(dplyr::all_of(coord_range_cols), as.logical),
        .coordinates_outOfRange = dplyr::coalesce(
          !!!dplyr::select(., dplyr::all_of(coord_range_cols)))) %>%
      dplyr::select(-dplyr::all_of(setdiff(coord_range_cols, ".coordinates_outOfRange")))}}

# Flag non-standard basisOfRecord values
# bdc_basisOfRecords_notStandard() checks the basisOfRecord column against
# a list of accepted values which are written in INT_S1_configuration_config.R (as
# basis_of_record_keep)
if (isTRUE(cleaning_options$flag_basis_of_record)) {
  check_pf <- bdc::bdc_basisOfRecords_notStandard(
    data = check_pf,
    basisOfRecord = "basisOfRecord",
    names_to_keep = basis_of_record_keep)}

# 4. Country name cleaning and (optional) region filtering

# If clean_country_names = TRUE in INT_S1_configuration.R then run BeeBDC::countryNameCleanR() on the dataset to fix common country name problems
if (isTRUE(cleaning_options$clean_country_names)) {check_pf <- BeeBDC::countryNameCleanR(
    data = check_pf,
    commonProblems = common_country_fixes)}

# Use a region restricted copy for the country-coordinate chunker if requested in config script
if (isTRUE(cleaning_options$restrict_to_region) && !is.null(region_countries)) {
  check_pf_region <- check_pf %>%
    dplyr::filter(country %in% region_countries)} else {check_pf_region <- check_pf}

# Check and fix country names using coordinates
suppressWarnings(
  countryOutput <- BeeBDC::jbd_CfC_chunker(
    data = check_pf_region,
    lat = "decimalLatitude",
    lon = "decimalLongitude",
    country = "country",
    stepSize = 1000000,
    chunkStart = 1,
    path = InterPath,
    scale = "large",
    mc.cores = 1),
  classes = "warning")

check_pf <- check_pf %>%
  dplyr::left_join(countryOutput, by = "database_id", suffix = c("", "CO")) %>%
  dplyr::mutate(
    country = dplyr::if_else(is.na(country) & !is.na(countryCO), countryCO, country)) %>% dplyr::distinct()

# If the project is region specific, keep only countries in that region
if (isTRUE(cleaning_options$restrict_to_region) && !is.null(region_countries)) {
  check_pf <- check_pf %>%
    dplyr::filter(!is.na(countryCO), countryCO %in% region_countries)}

# Standardise country names and ISO country codes
check_pf <- check_pf %>%
  dplyr::select(!tidyselect::any_of(c("countryCode", "country_suggested"))) %>%
  bdc::bdc_country_standardized(country = "country")

rm(check_pf_region, countryOutput)

# 5. Further prefilter flags

# Flag potentially transposed coordinates
# BeeBDC::jbd_Ctrans_chunker() compares the original and transposed coordinate
# positions against the stated country/countryCode
if (isTRUE(cleaning_options$flag_transposed_coordinates)) {
  
  check_pf <- BeeBDC::jbd_Ctrans_chunker(
    data = check_pf,
    id = "database_id",
    lat = "decimalLatitude",
    lon = "decimalLongitude",
    country = "country",
    countryCode = "countryCode",
    border_buffer = thresholds$transposed_border_buffer,
    save_outputs = TRUE,
    sci_names = "scientificName",
    stepSize = 1000000,
    chunkStart = 1,
    append = FALSE,
    progressiveSave = FALSE,
    scale = "large",
    path = CheckPath,
    mc.cores = 1)
  table(check_pf$coordinates_transposed, useNA = "always")}

# Flag coordinates that do not match the stated country
# BeeBDC::jbd_coordCountryInconsistent() adds a flag column indicating whether
# the coordinates and stated country are consistent
if (isTRUE(cleaning_options$flag_coord_country_inconsistent)) {
  
  check_pf <- BeeBDC::jbd_coordCountryInconsistent(
    data = check_pf,
    lon = "decimalLongitude",
    lat = "decimalLatitude",
    scale = 50,
    pointBuffer = thresholds$coord_country_point_buffer)}

# Identify coordinates that may have been copied from locality text
# some occurrence records include coordinates in a text field such as locality
# In some cases coordinates may have been extracted from locality descriptions
# rather than being original georeferenced coordinates
# bdc::bdc_coordinates_from_locality() searches the locality column for
# coordinate-like values and returns records where the locality text may contain
# coordinates
# This does not directly modify check_pf but creates a separate output object called xyFromLocality that is saved for manual inspection
if (isTRUE(cleaning_options$flag_coords_from_locality)) {
  
  xyFromLocality <- bdc::bdc_coordinates_from_locality(
    data = check_pf,
    locality = "locality",
    lon = "decimalLongitude",
    lat = "decimalLatitude",
    save_outputs = FALSE)
  
  readr::write_excel_csv(
    xyFromLocality,
    file.path(InterPath, "01_coordinates_from_locality.csv"))
  
  rm(xyFromLocality)}

# Flag absence records
#  BeeBDC::flagAbsent() checks the occurrenceStatus column and flags records
# that indicate absence
if (isTRUE(cleaning_options$flag_absent_records)) {
  
  check_pf <- BeeBDC::flagAbsent(
    data = check_pf,
    PresAbs = "occurrenceStatus")}

# Flag records with restrictive or unsuitable licences
# BeeBDC::flagLicense() checks the licence information and flags records that
# should not be used under the chosen licence rules
# strings_to_restrict = "all" uses BeeBDC's built-in set of restrictive licence strings
if (isTRUE(cleaning_options$flag_license)) {
  
  check_pf <- BeeBDC::flagLicense(
    data = check_pf,
    strings_to_restrict = "all",
    excludeDataSource = NULL)}

# Flag selected GBIF issue codes
# GBIF records often include an issue column containing warnings identified by
# GBIF during data processing
# BeeBDC::GBIFissues() checks the issue column and flags records that contain
# selected GBIF issue codes
# COORDINATE_INVALID and ZERO_COORDINATE
if (isTRUE(cleaning_options$flag_gbif_issues)) {
  
  check_pf <- BeeBDC::GBIFissues(
    data = check_pf,
    issueColumn = "issue",
    GBIFflags = c("COORDINATE_INVALID", "ZERO_COORDINATE"))}

# 6. Rebuild .summary column after prefilter flags

flag_columns <- grep("^\\.", colnames(check_pf), value = TRUE)

# loop through every flag column and make sure each one is stored as logical values
check_pf[flag_columns] <- lapply(check_pf[flag_columns], function(x) {
  if (is.logical(x)) return(x)
  if (is.numeric(x)) return(as.logical(x))
  if (is.character(x)) {
    return(dplyr::case_when(
      x %in% c("TRUE", "T", "1") ~ TRUE,
      x %in% c("FALSE", "F", "0") ~ FALSE,
      TRUE ~ NA))}
  
  as.logical(x)})
# rebuilding .summary
check_pf <- BeeBDC::summaryFun(
  data = check_pf,
  dontFilterThese = NULL,
  removeFilterColumns = FALSE,
  filterClean = FALSE)

# Save prefilter database
readr::write_excel_csv(check_pf, file.path(InterPath, "01_prefilter_database.csv"))

# Create prefilter report and record flags.
if (isTRUE(cleaning_options$make_reports)) {
  
  bdc::bdc_create_report(
    data = check_pf,
    database_id = "database_id",
    workflow_step = "prefilter",
    save_report = TRUE)
  BeeBDC::flagRecorder(
    data = check_pf,
    outPath = ReportPath,
    fileName = paste0("flagsRecorded_", Sys.Date(), ".csv"),
    idColumns = c("database_id", "id", "catalogNumber", "occurrenceID", "dataSource"),
    append = FALSE,
    printSummary = TRUE)}

# 7. Taxonomic cleaning
# Name cleaning uses bdc::bdc_clean_names() which tidies the text in the scientificName column
# Taxonomic harmonisation uses BeeBDC::harmoniseR() and compares cleaned names against a taxonomy file
# The bdc name cleaning step is relatively general but the BeeBDC taxonomy file from BeeBDC::beesTaxonomy() is bee-specific
# For non-bee projects use_bee_taxonomy should be FALSE and a custom
# taxonomy file should be given in INT_S1_configuration

# remove the previous object name to save memory and avoid confusion
database <- check_pf %>% dplyr::select(!tidyselect::any_of("names_clean"))
rm(check_pf)

# Clean scientifc name strings
# this step runs only if clean_taxonomy = TRUE in INT_S!_configuration.R
# bdc::bdc_clean_names() takes the scientificName column and returns a cleaned
# version of each name
if (isTRUE(cleaning_options$clean_taxonomy)) {
  
  parse_names <- bdc::bdc_clean_names(
    sci_names = database$scientificName,
    save_outputs = FALSE)
  
  parse_names <- parse_names %>%
    dplyr::select(.uncer_terms, names_clean)
  
  database <- dplyr::bind_cols(database, parse_names)
  
  rm(parse_names)}
# Harmonise cleaned names against a taxonomy file
# only if harmonise_taxonomy = TRUE in INT_S1_configuration
# BeeBDC::harmoniseR() compares the occurrence names against a taxonomy file
if (isTRUE(cleaning_options$harmonise_taxonomy)) {
  
  if (isTRUE(use_bee_taxonomy)) {
    taxonomyFile <- BeeBDC::beesTaxonomy()
    } else {
    taxonomyFile <- custom_taxonomy_file}
  # run taxonomy harmonisation only if a taxonomy file is available
  if (!is.null(taxonomyFile)) {
    
    database <- BeeBDC::harmoniseR(
      path = DataPath,
      taxonomy = taxonomyFile,
      data = database,
      mc.cores = 1)} else {
    message("Taxonomy harmonisation skipped: no taxonomy file supplied.")}}

# Save taxonomy-cleaned database
readr::write_excel_csv(database, file.path(InterPath, "02_taxonomy_database.csv"))

# Record taxonomy flags
if (isTRUE(cleaning_options$make_reports)) {
  
  BeeBDC::flagRecorder(
    data = database,
    outPath = ReportPath,
    fileName = paste0("flagsRecorded_", Sys.Date(), ".csv"),
    idColumns = c("database_id", "id", "catalogNumber", "occurrenceID", "dataSource"),
    append = TRUE,
    printSummary = TRUE)}