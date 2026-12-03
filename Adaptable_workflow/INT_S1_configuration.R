###############################################################################
## INT_S1_configuration.R
## Project level settings for occurrence data cleaning
###############################################################################

# 1. Project paths
# Run scripts with the working directory set to Adaptable_workflow/
# The project root is the parent folder
RootPath <- normalizePath("..", winslash = "/", mustWork = TRUE)
WorkflowPath <- file.path(RootPath, "Data_acquisition_workflow")
DataPath <- file.path(RootPath, "BeeData")
AdditionalPath <- file.path(DataPath, "Additional_Datasets")

# These are created by BeeBDC::dirMaker() downstream in the pipeline
# but we can define them here to inspect outputs
OutPath <- file.path(WorkflowPath, "Output")
InterPath <- file.path(OutPath, "Intermediate")
ReportPath <- file.path(OutPath, "Report")
CheckPath <- file.path(OutPath, "Check")
FigurePath <- file.path(OutPath, "Figures")

# 2. Datasets

project_prefix <- "OccurrenceData"

# update these to your source names 
# below is the example for GliTRS
source_order <- c(
  "GBIF_Apidae",
  "iDigBio_Apidae",
  "SCAN_Apidae",
  "Ecd_Anthophila")

source_labels <- c(
  GBIF_Apidae = "GBIF",
  SCAN_Apidae = "SCAN",
  iDigBio_Apidae = "iDigBio",
  Ecd_Anthophila = "Ecdysis")

# 3. Taxon and region settings

# BeeBDC has many generic functions but these settings control the
# explicitly bee specific parts of the workflow
# adapt these for your group
use_bee_taxonomy <- TRUE
use_bee_country_checklist <- TRUE

# if you have your own taxonomy, add it here
custom_taxonomy_file <- NULL
custom_country_checklist <- NULL 

# use NULL to keep all countries
# Edit the below vector to restrict the workflow to a specific region
# example below is for the GLiTRS South America project
region_countries <- c("Argentina", "Bolivia", "Brazil", "Chile", "Colombia", "Ecuador", "French Guiana", "Guyana", "Paraguay", "Peru", "Suriname", "Uruguay",
  "Venezuela")

# Edit these country name fixes
common_country_fixes <- dplyr::tibble(
  problem = c("U.S.A.", "US", "USA", "usa", "UNITED STATES", "United States", "U.S.A",
    "MX", "CA", "Bras.", "Braz.", "Brasil", "CNMI", "USA TERRITORY: PUERTO RICO"),
  fix = c(
    "United States of America", "United States of America", "United States of America",
    "United States of America", "United States of America", "United States of America",
    "United States of America", "Mexico", "Canada", "Brazil", "Brazil", "Brazil",
    "Northern Mariana Islands", "Puerto Rico"))

# 4. Cleaning toggles
cleaning_options <- list(
  import_additional_datasets = TRUE,
  match_prior_ids = FALSE,
  restrict_to_region = TRUE,
  # dataset cleaning flags
  flag_missing_scientific_name = TRUE,
  flag_missing_coordinates = TRUE,
  flag_out_of_range_coordinates = TRUE,
  flag_basis_of_record = TRUE,
  clean_country_names = TRUE,
  flag_transposed_coordinates = TRUE,
  flag_coord_country_inconsistent = TRUE,
  flag_coords_from_locality = TRUE,
  flag_absent_records = TRUE,
  flag_license = TRUE,
  flag_gbif_issues = TRUE,
  # taxonomy 
  clean_taxonomy = TRUE,
  harmonise_taxonomy = TRUE,
  # spatial
  flag_coordinate_precision = TRUE,
  run_coordinatecleaner = TRUE,
  run_diagonal_check = TRUE,
  run_gridded_dataset_check = TRUE,
  flag_coordinate_uncertainty = TRUE,
  run_country_checklist = TRUE,
  # time and duplicates
  run_temporal_cleaning = TRUE,
  run_duplicate_flagging = TRUE,
  # outputs
  make_figures = TRUE,
  make_reports = TRUE,
  make_spotchecks = TRUE)

# 5. Thresholds and cleaning choices
thresholds <- list(
  coordinate_precision_ndec = 1, # decimal places for coordinate cleaning
  coordinate_uncertainty_strict_m = 1000, # coordinate uncertainty in m (strict)
  coordinate_uncertainty_relaxed_m = 10000, # coordinate uncertainty in m (relaxed)
  min_year = 1950,
  min_rescue_year = 1700, # minimum year for searching for dates in columns using dateFindR()
  max_year = lubridate::year(Sys.Date()),
  transposed_border_buffer = 0.2,  #tolerance around country borders when deciding whether the swapped or original coordinates make more sense using jbd_Ctrans_chunker() (in degrees)
  coord_country_point_buffer = 0.01, # buffer around a point when checking whether a point falls inside the stated country using jbd_coordCountryInconsistent() (in degrees)
  country_checklist_point_buffer = 0.05, # buffer for checking whether a species is expected in a country when using countryOutlieRs() (in degrees)
  diagonal_min_repeats = 6, # how many consecutive occurrences with coordinates at regular intervals to be flagged as suspicious by diagonAlley()
  diagonal_ndec = 3, # how many decimal places are used when grouping/checking coordinate sequences
  gridding_min_unique_dataset_size = 4) # how many unique coordinate pairs in a ndataste needed to run the gridding/rounding dataset-level check using cd_round()

# Basis of record is a Darwin Core term that refers to the specific nature of a biodiversity occurrence record
# choose which to keep 
basis_of_record_keep <- c(
  "Event", "HUMAN_OBSERVATION", "HumanObservation",
  "LIVING_SPECIMEN", "LivingSpecimen",
  "MACHINE_OBSERVATION", "MachineObservation",
  "MATERIAL_SAMPLE", "MaterialSample",
  "OBSERVATION", "Occurrence", "Specimen", "Taxon",
  "Preserved Specimen", "PRESERVED_SPECIMEN", "PreservedSpecimen",
  "preservedspecimen Specimen", "preservedspecimen", "Preservedspecimen")
# other options seen:
#"O", "S", "UNKNOWN", "", NA, "NA", "LITERATURE", "None",
# "Pinned Specimen", "Voucher reared", "Emerged specimen"

# Flags that should not automatically remove a record when rebuilding .summary.
# relaxed and strict version of cleaning/flagging
relaxed_dont_filter <- c(".gridSummary", ".lonFlag", ".latFlag", ".uncer_terms")

strict_dont_filter <- c(".gridSummary", ".lonFlag", ".latFlag", ".uncer_terms", ".uncertaintyThreshold")

# 6. Prior run ID matching
# if the workflow is rerun with updated raw data then this step tries to recognise records from the previous run and give them the same database_id again
prior_run_file <- file.path(InterPath, "01_prefilter_database.csv") # create the path to a previous cleaned/intermediate file

# different ways to recognise the same record
id_match_fields <- tibble::lst(c("gbifID", "dataSource"),
  c("catalogNumber", "institutionCode", "dataSource", "decimalLatitude", "decimalLongitude"), 
  c("occurrenceID", "dataSource", "decimalLatitude", "decimalLongitude"),
  c("recordId", "dataSource", "decimalLatitude", "decimalLongitude"),
  c("id", "dataSource", "decimalLatitude", "decimalLongitude"))