###############################################################################
## INT_S2_setup_import_prepare.R
## set up project folders, import occurrence data, and prepare the raw database
###############################################################################

# 1. make sure packages needed by INT_S1_configuration.R are available

if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")
if (!requireNamespace("tibble", quietly = TRUE)) install.packages("tibble")
if (!requireNamespace("lubridate", quietly = TRUE)) install.packages("lubridate")

source("INT_S1_configuration.R")

# 2. Create workflow folder and set working directory

dir.create(WorkflowPath, recursive = TRUE, showWarnings = FALSE)
setwd(WorkflowPath)

# 3. Set up renv for reproduceability
# make sure to use renv::init() only once per project then use renv::activate()
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
if (!file.exists(file.path(WorkflowPath, "renv.lock")) &&
    !dir.exists(file.path(WorkflowPath, "renv"))) {renv::init(project = WorkflowPath, bare = TRUE)} else {renv::activate(project = WorkflowPath)}

# 4. Install and load packages
required_packages <- c(
  "dplyr",
  "tidyr",
  "readr",
  "stringr",
  "tibble",
  "magrittr",
  "lubridate",
  "BeeBDC",
  "bdc",
  "CoordinateCleaner",
  "rnaturalearth",
  "rnaturalearthdata",
  "ggplot2")

for (pkg in required_packages) {if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)}
  library(pkg, character.only = TRUE)}
# ComplexHeatmap is used by some BeeBDC figure functions
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")}

if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
  BiocManager::install("ComplexHeatmap")}

library(ComplexHeatmap)

# 5. create directories used in BeeBDC directories

BeeBDC::dirMaker(RootPath = RootPath,
  RDoc = "vignettes/BeeBDC_main.Rmd") %>%
  list2env(envir = .GlobalEnv)

# make sure paths exist 
dir.create(InterPath, recursive = TRUE, showWarnings = FALSE)
dir.create(ReportPath, recursive = TRUE, showWarnings = FALSE)
dir.create(CheckPath, recursive = TRUE, showWarnings = FALSE)
dir.create(FigurePath, recursive = TRUE, showWarnings = FALSE)

# 6. Merge repository data

# Find occurrence files in the raw data folder
occ_paths <- BeeBDC::repoFinder(path = DataPath)

# Merge occurrence data from available repositories
DataImp <- BeeBDC::repoMerge(
  path = DataPath,
  save_type = "R_file",
  occ_paths = occ_paths)

# Inspect merged data
str(DataImp)

# 7. Standardise the merged darwin core database

db_standardized <- DataImp$Data_WebDL %>%
  dplyr::mutate(database_id = paste0(project_prefix, "_", dplyr::row_number()),
    
    # clean up catalogNumber by removing unwanted text
    catalogNumber = stringr::str_replace(
      catalogNumber,
      pattern = ".*\\| specimennumber:",
      replacement = ""),
    
    # standardise important column types
    decimalLatitude = as.numeric(decimalLatitude),
    decimalLongitude = as.numeric(decimalLongitude),
    startDayOfYear = as.integer(startDayOfYear),
    endDayOfYear = as.integer(endDayOfYear),
    day = as.integer(day),
    month = as.integer(month),
    year = as.integer(year),
    individualCount = as.integer(individualCount),
    coordinateUncertaintyInMeters = as.double(coordinateUncertaintyInMeters))

# 8. Optional extra datasets

if (isTRUE(cleaning_options$import_additional_datasets)) {
  
  # example from GLiTRS: Ecdysis input
  # If you do not have additional datasets then set import_additional_datasets = FALSE in INT_S1_configuration.R
  
  BeeBDC::readr_BeeBDC(
    dataset = "Ecd",
    path = AdditionalPath,
    inFile = "InputDatasets/SymbOutput_2025-01-16_035820_DwC-A/Ecdysis_occs.csv",
    outFile = "jbd_Ecd_data.csv",
    dataLicense = "https://creativecommons.org/licenses/by-nc-sa/4.0/")
  
  ecd_path <- file.path(AdditionalPath, "jbd_Ecd_data.csv")
  
  if (file.exists(ecd_path)) {
    ecd_data <- readr::read_csv(
      ecd_path,
      col_types = BeeBDC::ColTypeR(),
      show_col_types = FALSE)
    
    db_standardized <- dplyr::bind_rows(db_standardized, ecd_data)
    
    db_standardized <- db_standardized %>%
      dplyr::mutate(
        decimalLatitude = as.numeric(decimalLatitude),
        decimalLongitude = as.numeric(decimalLongitude),
        startDayOfYear = as.integer(startDayOfYear),
        endDayOfYear = as.integer(endDayOfYear),
        day = as.integer(day),
        month = as.integer(month),
        year = as.integer(year),
        individualCount = as.integer(individualCount),
        coordinateUncertaintyInMeters = as.double(coordinateUncertaintyInMeters))
    
    rm(ecd_data)}} # remove

# 9. Optional matching to prior database IDs (if the workflow has been run before)

if (isTRUE(cleaning_options$match_prior_ids) && file.exists(prior_run_file)) {
  
  priorRun <- readr::read_csv(
    prior_run_file,
    col_types = BeeBDC::ColTypeR(),
    show_col_types = FALSE)
  
  db_standardized <- BeeBDC::idMatchR(
    currentData = db_standardized,
    priorData = priorRun,
    matchBy = id_match_fields)
  
  rm(priorRun)}

# 10. Save prefilter database

readr::write_excel_csv(db_standardized,file.path(InterPath, "00_prefilter_database.csv"))

# lock package versions for reproducibility
renv::snapshot(project = WorkflowPath, prompt = FALSE)