###############################################################################
## 05_filter_reports_spotchecks.R
## Create strict and relaxed outputs, figures, tables, and spot-check files
###############################################################################

source("INT_S1_configuration.R")

# 1. Install and load packages

required_packages <- c(
  "dplyr",
  "tidyr",
  "readr",
  "lubridate",
  "ggplot2",
  "tibble",
  "BeeBDC",
  "bdc")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)}
  library(pkg, character.only = TRUE)}

# ComplexHeatmap is used by BeeBDC::chordDiagramR()
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")}

if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
  BiocManager::install("ComplexHeatmap")}

library(ComplexHeatmap)

# 2. Load duplicate-flagged data

check_time <- readr::read_csv(file.path(InterPath, "04_2_dup_database.csv"),
  col_types = BeeBDC::ColTypeR(),  # ColTypeR provides a standardised set of column names and data types
  show_col_types = FALSE)

# 3. Save full flagged (but not clean) dataset

flaggedData <- check_time

flag_columns <- grep("^\\.", colnames(flaggedData), value = TRUE)

# loop through every flag column and make sure each one is stored as logical values
flaggedData[flag_columns] <- lapply(flaggedData[flag_columns], function(x) {
  if (is.logical(x)) return(x)
  
  if (is.numeric(x)) return(as.logical(x))
  
  if (is.character(x)) {
    return(dplyr::case_when(
      x %in% c("TRUE", "T", "1") ~ TRUE,
      x %in% c("FALSE", "F", "0") ~ FALSE,
      TRUE ~ NA))}
  as.logical(x)
})

flaggedData <- BeeBDC::summaryFun(
  data = flaggedData,
  dontFilterThese = strict_dont_filter,
  removeFilterColumns = FALSE,
  filterClean = FALSE)

# save 
readr::write_excel_csv(flaggedData,
  file.path(InterPath, "05_unCleaned_database.csv"))

# 4. Create strict cleaned dataset

cleanData <- BeeBDC::summaryFun(
  data = flaggedData,
  dontFilterThese = relaxed_dont_filter,
  removeFilterColumns = TRUE,
  filterClean = TRUE)

readr::write_excel_csv(cleanData,
  file.path(InterPath, "05_cleaned_database.csv"))

# 5. Create relaxed cleaned dataset

relaxedData <- flaggedData

cat("Initial records:", nrow(relaxedData), "\n")

# Remove duplicates if a duplicate file exists
duplicate_file <- BeeBDC::fileFinder(
  path = ReportPath,
  fileName = "duplicateRun_")

if (length(duplicate_file) > 0 && file.exists(duplicate_file[1])) {
  
  duplicates <- readr::read_csv(
    duplicate_file[1],
    show_col_types = FALSE)
  
  relaxedData <- relaxedData %>%
    dplyr::filter(!database_id %in% duplicates$database_id)
  
  cat("After removing duplicates:", nrow(relaxedData), "\n")}

# Keep only records that pass selected important flags
# These are the relaxed filters from the GLiTRS script
if (".sea" %in% names(relaxedData)) { # identifies and flags spatial occurrence records that fall outside rnaturalearth land boundaries (specifically denoting records located in the ocean)
  relaxedData <- relaxedData %>%
    dplyr::filter(.sea == TRUE)
  
  cat("After filtering .sea:", nrow(relaxedData), "\n")}

if (".gridSummary" %in% names(relaxedData)) { # potential coordinate rounding or gridding issues
  relaxedData <- relaxedData %>%
    dplyr::filter(.gridSummary == TRUE)
  
  cat("After filtering .gridSummary:", nrow(relaxedData), "\n")}

if (".basisOfRecords_notStandard" %in% names(relaxedData)) { # acceptable basisofRecord set in configuration script
  relaxedData <- relaxedData %>%
    dplyr::filter(.basisOfRecords_notStandard == TRUE)
  
  cat("After filtering .basisOfRecords_notStandard:", nrow(relaxedData), "\n")}

if (".sequential" %in% names(relaxedData)) {
  relaxedData <- relaxedData %>%
    dplyr::filter(.sequential == TRUE)
  
  cat("After filtering .sequential:", nrow(relaxedData), "\n")} # remove records that are likely the result of spreadsheet fill-down errors

# Require a year for downstream temporal/sampling analyses
relaxedData <- relaxedData %>%
  dplyr::filter(!is.na(year))

cat("After removing records without year:", nrow(relaxedData), "\n")

# Relaxed uncertainty threshold
# keep records with missing uncertainty or uncertainty <= relaxed threshold
relaxedData <- relaxedData %>%
  dplyr::filter(is.na(coordinateUncertaintyInMeters) |
      coordinateUncertaintyInMeters <= thresholds$coordinate_uncertainty_relaxed_m
  )

cat("After relaxed coordinate uncertainty filter:", nrow(relaxedData), "\n")

# Remove very rounded coordinates
relaxedData <- relaxedData %>%
  dplyr::mutate(
    lat_times10 = decimalLatitude * 10,
    lon_times10 = decimalLongitude * 10)

zero_dp_count <- relaxedData %>%
  dplyr::filter(
    lat_times10 == floor(lat_times10) &
      lon_times10 == floor(lon_times10)) %>%
  nrow()

cat("Number of very rounded coordinate records:", zero_dp_count, "\n")

relaxedData <- relaxedData %>%
  dplyr::filter(
    !(lat_times10 == floor(lat_times10) &
        lon_times10 == floor(lon_times10))) %>%
  dplyr::select(-lat_times10, -lon_times10)

cat("After removing very rounded coordinates:", nrow(relaxedData), "\n")

readr::write_excel_csv(relaxedData,
  file.path(InterPath, "05_relaxed_cleaned_database.csv"))

# 6. Figures
# visual diagnostic outputs from the cleaning workflow
# controlled by the make_figures toggle in INT_S1_configuration.R

if (isTRUE(cleaning_options$make_figures)) {
  # Find the duplicate output file created by BeeBDC::dupeSummary()
  duplicate_file <- BeeBDC::fileFinder(
    path = ReportPath,
    fileName = "duplicateRun_")
  
  if (length(duplicate_file) > 0 && file.exists(duplicate_file[1])) {
    # create a duplicate source chord diagram
    duplicates <- readr::read_csv(
      duplicate_file[1],
      show_col_types = FALSE)
    BeeBDC::chordDiagramR(
      dupeData = duplicates,
      outPath = FigurePath,
      fileName = "ChordDiagram.pdf",
      width = 9,
      height = 7.5,
      bg = "white",
      smallGrpThreshold = 3, # data sources with very few duplicate links can be grouped into "other" which keeps the plot readable
      title = "Duplicated record sources",
      palettes = c(
        "cartography::blue.pal",
        "cartography::green.pal",
        "cartography::sand.pal",
        "cartography::orange.pal",
        "cartography::red.pal",
        "cartography::purple.pal",
        "cartography::brown.pal"),
      canvas.ylim = c(-1.0, 1.0),
      canvas.xlim = c(-0.6, 0.25),
      text.col = "black",
      legendX = grid::unit(6, "mm"),
      legendY = grid::unit(18, "mm"),
      legendJustify = c("left", "bottom"),
      niceFacing = TRUE)} # improves label orientation around the chord diagram
  
  # create duplicate summary plots
  # BeeBDC::dupePlotR() creates plots showing duplicate records by data source
  BeeBDC::dupePlotR(
    data = flaggedData, # full dataset after cleaning flags have been applied but before only-clean records are selected
    outPath = FigurePath,
    fileName = "duplicatePlot.pdf",
    dupeColours = c("#F2D2A2", "#B9D6BC", "#349B90"),
    base_height = 7,
    base_width = 7,
    legend.position = c(0.85, 0.8),
    returnPlot = TRUE)
  # Create a flag summary plot
  # BeeBDC::plotFlagSummary() creates a summary figure showing how many records
  # passed, failed, or were NA for different cleaning flags
  BeeBDC::plotFlagSummary(
    data = flaggedData, # based on flaggedData because we want to summarise all records
    flagColours = c("#127852", "#A7002D", "#BDBABB"),
    fileName = paste0("FlagsPlot_", Sys.Date(), ".pdf"),
    outPath = FigurePath,
    width = 15,
    height = 9,
    returnPlot = TRUE)
  # Create summary maps of cleaned data
  BeeBDC::summaryMaps(
    data = cleanData, # final cleaned records
    width = 10,
    height = 10,
    class_n = 3, # number of map classes
    class_Style = "fisher", # controls how the values are classified for mapping
    fileName = "CountryMaps_fisher.pdf",
    outPath = FigurePath,
    returnPlot = TRUE)}

# 7. Tables and reports
# If make_reports = TRUE then the tables are created

if (isTRUE(cleaning_options$make_reports)) {
  # BeeBDC::dataProvTables() summarises data providers in the cleaned dataset
  # eg which institutions/data providers contributed records
  BeeBDC::dataProvTables(
    data = cleanData, # final cleaned dataset
    runBeeDataChecks = TRUE, # keeps behaviour close to the BeeBDC workflow so make FALSE for other taxa/regions
    outPath = ReportPath,
    fileName = "dataProvTable.csv")
  # BeeBDC::flagSummaryTable() summarises cleaning flags grouped by a selected
  # column
  BeeBDC::flagSummaryTable(
    data = flaggedData,# summarise both passing and failing records 
    column = "scientificName", # table summarises flags by taxon name
    outPath = ReportPath,
    fileName = "flagTable.csv")}
  
# 8. Spot check outputs
# small diagnostic files for manual inspection (sense-checking)
if (isTRUE(cleaning_options$make_spotchecks)) {
  # controlled by cleaning_options$make_spotchecks in INT_S1_configuration
  flag_columns <- grep("^\\.", names(flaggedData), value = TRUE) # .columns are cleaning flag columns
  # count how many records are TRUE, FALSE, or NA for each dot column
  
  flag_summary <- lapply(flag_columns, function(fc) {
    table(flaggedData[[fc]], useNA = "ifany")})
  
  names(flag_summary) <- flag_columns
  
  saveRDS(flag_summary, file.path(ReportPath, "spotcheck_flag_summary.rds"))
  # Save records flagged as country-coordinate inconsistent
  # records where the coordinates do not appear to fall within the stated country
  if (".coordinates_country_inconsistent" %in% names(flaggedData)) {
    
    flagged_country_inconsistent <- flaggedData %>%
      dplyr::filter(.coordinates_country_inconsistent == FALSE) %>%
      dplyr::select(
        database_id,
        scientificName,
        decimalLatitude,
        decimalLongitude,
        country)
    
    readr::write_excel_csv(flagged_country_inconsistent,
      file.path(ReportPath, "spotcheck_country_inconsistent.csv"))}
  # Save records flagged for high coordinate uncertainty
  # these are records where coordinateUncertaintyInMeters was above the chosen
  # threshold used earlier in spatial cleaning
  if (".uncertaintyThreshold" %in% names(flaggedData)) {
    
    flagged_uncertainty <- flaggedData %>%
      dplyr::filter(.uncertaintyThreshold == FALSE) %>%
      dplyr::select(
        database_id,
        scientificName,
        coordinateUncertaintyInMeters,
        decimalLatitude,
        decimalLongitude)
    
    readr::write_excel_csv(flagged_uncertainty,
      file.path(ReportPath, "spotcheck_uncertainty.csv"))}
  
  # Save a random sample of cleaned records
  # draws a random sample of up to 50 records from the cleaned dataset
  # manually inspect records that passed cleaning and check that they look plausible
  clean_sample <- cleanData %>% dplyr::slice_sample(n = min(50, nrow(cleanData)))
  
  readr::write_excel_csv(clean_sample,
    file.path(ReportPath, "spotcheck_clean_sample.csv"))
  
  # Save a sample of rounded-coordinate records
  # .rou is a CoordinateCleaner flag relating to rounded coordinates
  # sample to check whether the coordinate precision filter is behaving sensibly
  if (".rou" %in% names(flaggedData)) {
    
    flagged_rounded_sample <- flaggedData %>%
      dplyr::filter(.rou == FALSE) %>%
      dplyr::slice_sample(n = min(50, nrow(.)))
    
    readr::write_excel_csv(flagged_rounded_sample,
      file.path(ReportPath, "spotcheck_rounded_sample.csv"))}
  # Save a row count summary of the main outputs (full/strict/relaxed)
  data_summary <- tibble::tibble(
    Dataset = c(
      "Flagged but uncleaned",
      "Strict cleaned",
      "Relaxed cleaned"),
    Rows = c(
      nrow(flaggedData),
      nrow(cleanData),
      nrow(relaxedData)))
  
  readr::write_excel_csv(data_summary,
    file.path(ReportPath, "spotcheck_data_summary.csv"))}
