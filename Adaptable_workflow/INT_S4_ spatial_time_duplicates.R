###############################################################################
## INT_S4_spatial_time_duplicates.R
## Spatial cleaning, temporal cleaning, and duplicate flagging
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
  "bdc",
  "CoordinateCleaner")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)}
  library(pkg, character.only = TRUE)}

# 2. Load taxonomy cleaned data

check_space <- readr::read_csv(
  file.path(InterPath, "02_taxonomy_database.csv"),
  col_types = BeeBDC::ColTypeR(), # ColTypeR provides a standardised set of column names and data types
  show_col_types = FALSE)

# 3. Spatial cleaning: coordinate precision

if (isTRUE(cleaning_options$flag_coordinate_precision)) {
  
  check_space <- BeeBDC::jbd_coordinates_precision( # This function flags occurrences where both latitude and longitude values are rounded
    data = check_space,
    lon = "decimalLongitude",
    lat = "decimalLatitude",
    ndec = thresholds$coordinate_precision_ndec)} # decimal place threshold set in INT_S1_configuration

# save
readr::write_excel_csv(check_space,
  file.path(InterPath, "03_space_inter_database.csv"))

# 4. Spatial cleaning: common coordinate issues with CoordinateCleaner

if (isTRUE(cleaning_options$run_coordinatecleaner)) {
  
  tempSpace <- check_space %>%
    dplyr::filter(.coordinates_empty != FALSE) %>% # exclude records that have empty coordinates
    dplyr::filter(.coordinates_outOfRange != FALSE) # exclude records that have impossible coordinates
  
  # Remove duplicated column names before CoordinateCleaner
  tempSpace <- tempSpace[, !duplicated(colnames(tempSpace))]
  
  tempSpace <- CoordinateCleaner::clean_coordinates(
    x = tempSpace, # dataset to check 
    lon = "decimalLongitude",
    lat = "decimalLatitude",
    species = "scientificName",
    countries = NULL,
    tests = c(
      "capitals", # flags records close to country capitals
      "centroids", # flags records close to country or province centroids
      "equal", # flags records where latitude and longitude are identical
      "gbif", # flags records near the GBIF headquarters
      "institutions", # flags records close to biodiversity institutions, museums, or herbaria
      "zeros"), # flags records at or near 0,0
    capitals_rad = 1000, # flag records within 1000 m of a country capital
    centroids_rad = 500, # flag records within 500 m of country/province centroids
    centroids_detail = "both", # check both country and province/state centroids
    inst_rad = 100, # flag records within 100 m of known institutions
    range_rad = 0,
    zeros_rad = 0.5, # flag records close to 0,0
    value = "spatialvalid") 
  # return the original data with new TRUE/FALSE spatial flag columns
  
  # Make column names unique and remove duplicated columns
  colnames(tempSpace) <- make.unique(colnames(tempSpace))
  tempSpace <- tempSpace[, !duplicated(colnames(tempSpace))]
  
  tempSpace <- tempSpace %>% # recombine the CoordinateCleaner-checked records with the records that could not be checked
    dplyr::select(!tidyselect::starts_with(".summary")) %>%
    tibble::as_tibble()
  
  # Recombine records that could not be checked by CoordinateCleaner
  check_space <- tempSpace %>%
    dplyr::bind_rows(
      check_space %>%
        dplyr::filter(.coordinates_empty == FALSE | .coordinates_outOfRange == FALSE))
  
  rm(tempSpace)
}

# save 
readr::write_excel_csv(check_space,
  file.path(InterPath, "03_space_inter_database.csv"))

# 5. Spatial cleaning: diagonal/sequential coordinate patterns

if (isTRUE(cleaning_options$run_diagonal_check)) {
  # diagonAlley is a function that looks for potential latitude and longitude fill-down errors by identifying consecutive occurrences with coordinates at regular intervals (using a sliding window with the length determined by minRepeats)
  check_space <- BeeBDC::diagonAlley( 
    data = check_space,
    minRepeats = thresholds$diagonal_min_repeats,
    ndec = thresholds$diagonal_ndec,
    groupingColumns = c("eventDate", "recordedBy", "datasetName"),
    mc.cores = 1)}

# 6. Spatial cleaning: gridded or rounded datasets

if (isTRUE(cleaning_options$run_gridded_dataset_check)) {
  
  griddingDF <- check_space %>%
    tidyr::drop_na(c("decimalLatitude", "decimalLongitude")) %>%
    dplyr::group_by(datasetName) %>% # test each dataset seperately
    dplyr::distinct(decimalLongitude, decimalLatitude, .keep_all = TRUE) %>% # distinct pairs
    dplyr::filter(dplyr::n() >= thresholds$gridding_min_unique_dataset_size) %>% # keep only datasets with enough unique coordinate pairs (set in S1_INT_configuration)
    dplyr::ungroup()
  gridded_datasets <- CoordinateCleaner::cd_round(
    x = griddingDF,
    lon = "decimalLongitude",
    lat = "decimalLatitude",
    ds = "datasetName",
    T1 = 7, # threshold used by CoordinateCleaner for detecting rounding/gridding
    min_unique_ds_size = thresholds$gridding_min_unique_dataset_size, # minimum number of unique coordinate pairs needed to test a dataset
    test = "both", # test both longitude and latitude rounding/gridding patterns
    value = "dataset", # return one result per dataset rather than one result per record
    graphs = FALSE, # do not automatically create plots here
    verbose = TRUE, # print progress to console 
    reg_out_thresh = 2,
    reg_dist_min = 0.1,
    reg_dist_max = 10) %>%
    tibble::as_tibble()
  
  # join the dataset-level gridding results back onto every record
  check_space <- check_space %>%
    dplyr::left_join(
      dplyr::select(gridded_datasets, dataset, lon.flag, lat.flag, summary),
      by = c("datasetName" = "dataset")) %>% # each record a dataset level gridding flag
    dplyr::mutate(
      .lonFlag = tidyr::replace_na(lon.flag, TRUE),
      .latFlag = tidyr::replace_na(lat.flag, TRUE),
      .gridSummary = tidyr::replace_na(summary, TRUE)) %>% # Remove the original CoordinateCleaner output columns now that they have been renamed into the workflows dot flag format
    dplyr::select(!c(lon.flag, lat.flag, summary))
  # save
  readr::write_excel_csv(gridded_datasets,
    file.path(InterPath, "03_space_griddedDatasets.csv"))
  
  rm(griddingDF, gridded_datasets)
}

# 7. Spatial cleaning: coordinate uncertainty

if (isTRUE(cleaning_options$flag_coordinate_uncertainty)) {
  # occurrences in the column “coordinateUncertaintyInMeters” will be flagged if they are above the chosen threshold set in INT_S1_configuration
  check_space <- BeeBDC::coordUncerFlagR(
    data = check_space,
    uncerColumn = "coordinateUncertaintyInMeters",
    threshold = thresholds$coordinate_uncertainty_strict_m)}

# 8. Spatial cleaning: country checklist outliers
# checks whether each species is expected to occur in the stated
# country, based on a country-level checklist
# This check depends heavily on the quality and taxonomic coverage of the checklist
if (isTRUE(cleaning_options$run_country_checklist)) {
  
  if (isTRUE(use_bee_country_checklist)) {
    checklistFile <- BeeBDC::beesChecklist()
  } else {
    checklistFile <- custom_country_checklist # use the custom checklist supplied in INT_S1_configuration.R if use_bee_country_checklist = FALSE
  }
  if (!is.null(checklistFile)) {
    
    check_space <- BeeBDC::countryOutlieRs(
      checklist = checklistFile,
      data = check_space,
      keepAdjacentCountry = TRUE, # be more forgiving if a species occurs in neighbouring countries
      pointBuffer = thresholds$country_checklist_point_buffer,# small spatial tolerance around borders set in NT_S1_configuration.R
      scale = 50, # map boundary resolution used for spatial checks
      mc.cores = 1) # parallel processing
    
    check_space %>%
      dplyr::filter(.countryOutlier == FALSE) %>%
      dplyr::select(database_id, scientificName, country) %>%
      dplyr::group_by(scientificName) %>%
      dplyr::mutate(count_scientificName = dplyr::n()) %>%
      dplyr::distinct(scientificName, country, .keep_all = TRUE) %>%
      readr::write_excel_csv(
        file.path(InterPath, "03_space_failedCountryChecklist.csv"))
    
  } else {
    message("Country checklist skipped: no checklist supplied.")}}

# 9. Rebuild .summary after spatial cleaning

flag_columns <- grep("^\\.", colnames(check_space), value = TRUE)
# loop through every flag column and make sure each one is stored as logical values
check_space[flag_columns] <- lapply(check_space[flag_columns], function(x) {
  if (is.logical(x)) return(x)
  if (is.numeric(x)) return(as.logical(x))
  if (is.character(x)) {
    return(dplyr::case_when(
      x %in% c("TRUE", "T", "1") ~ TRUE,
      x %in% c("FALSE", "F", "0") ~ FALSE,
      TRUE ~ NA))}
  as.logical(x)})
# rebuilding .summary
  check_space <- BeeBDC::summaryFun(
    data = check_space,
    dontFilterThese = relaxed_dont_filter,
    removeFilterColumns = FALSE,
    filterClean = FALSE)
  
  readr::write_excel_csv(check_space,
    file.path(InterPath, "03_space_database.csv"))
  
  # 10. Spatial reports and figures
  
  if (isTRUE(cleaning_options$make_reports)) {
    
    bdc::bdc_create_report(
      data = check_space %>%
        dplyr::select(!tidyselect::any_of(".uncer_terms")), # remove .uncer_terms before plotting because it is a taxonomy/name-cleaning uncertainty column rather than a spatial flag
      database_id = "database_id",
      workflow_step = "space", # tells BeeBDC that these are figures for the spatial-cleaning stage
      save_report = TRUE)
    
    BeeBDC::flagRecorder(
      data = check_space,
      outPath = ReportPath,
      fileName = paste0("flagsRecorded_", Sys.Date(), ".csv"),
      idColumns = c("database_id", "id", "catalogNumber", "occurrenceID", "dataSource"),
      append = TRUE,
      printSummary = TRUE)}
  
  if (isTRUE(cleaning_options$make_figures)) {
    # jbd_create_figures creates figures reporting the results of data quality tests implemented
    BeeBDC::jbd_create_figures(
      data = check_space %>%
        dplyr::select(!tidyselect::any_of(".uncer_terms")),
      path = DataPath,
      database_id = "database_id",
      workflow_step = "space",
      save_figures = TRUE)}
  
  # 11. Temporal cleaning
  check_time <- check_space
  rm(check_space)
  
  if (isTRUE(cleaning_options$run_temporal_cleaning)) {
    # This step checks the separate year, month, and day columns for impossible
    # values and replaces those impossible values with NA
    check_time <- check_time %>%
      dplyr::mutate(
        year = dplyr::if_else(
          year > thresholds$max_year | year < 1600, # If year is later than the current maximum year allowed in the config file or earlier than 1600, replace it with NA
          NA_integer_,
          as.integer(year)),
        month = dplyr::if_else(
          month > 12 | month < 1, # months must be between 1 and 12 otherwise replace with NA
          NA_integer_,
          as.integer(month)),
        day = dplyr::if_else(
          day > 31 | day < 1, # Days must be between 1 and 31 otherwise replace with NA
          NA_integer_,
          as.integer(day)))
    
    # Recover dates from other text/date columns where possible
    check_time <- BeeBDC::dateFindR(
      data = check_time,
      maxYear = thresholds$max_year,
      minYear = thresholds$min_rescue_year)
    
    # Flag missing event dates
    check_time <- bdc::bdc_eventDate_empty(
      data = check_time,
      eventDate = "eventDate")
    
    # Flag records before the minimum analysis year
    check_time <- bdc::bdc_year_outOfRange(
      data = check_time,
      eventDate = "year",
      year_threshold = thresholds$min_year)
    
    # Remove duplicated column names
    duplicate_columns <- colnames(check_time)[duplicated(colnames(check_time))]
    print(duplicate_columns)
    
    check_time <- check_time[, !duplicated(colnames(check_time))]
    
    # Rebuild .summary after temporal flags
    flag_columns <- grep("^\\.", colnames(check_time), value = TRUE)
    
    check_time[flag_columns] <- lapply(check_time[flag_columns], function(x) {
      if (is.logical(x)) return(x)
      
      if (is.numeric(x)) return(as.logical(x))
      
      if (is.character(x)) {
        return(dplyr::case_when(
          x %in% c("TRUE", "T", "1") ~ TRUE,
          x %in% c("FALSE", "F", "0") ~ FALSE,
          TRUE ~ NA))}
      as.logical(x)
    })
    
    check_time <- BeeBDC::summaryFun(
      data = check_time,
      dontFilterThese = c(relaxed_dont_filter, ".uncertaintyThreshold"), # tells summaryFun which flag columns should NOT be used to fail/remove a record when calculating .summary
      removeFilterColumns = FALSE, # keep all the individual flag columns
      filterClean = FALSE) # do not filter the dataset now
    
    if (isTRUE(cleaning_options$make_reports)) {
      
      bdc::bdc_create_report(
        data = check_time,
        database_id = "database_id",
        workflow_step = "time",
        save_report = TRUE)
  
      BeeBDC::flagRecorder(
        data = check_time,
        outPath = ReportPath,
        fileName = paste0("flagsRecorded_", Sys.Date(), ".csv"),
        idColumns = c("database_id", "id", "catalogNumber", "occurrenceID", "dataSource"),
        append = TRUE,
        printSummary = TRUE)}
    # make figures 
    if (isTRUE(cleaning_options$make_figures)) {
      
      BeeBDC::jbd_create_figures(
        data = check_time,
        path = DataPath,
        database_id = "database_id",
        workflow_step = "time",
        save_figures = TRUE)}}
  # save 
  readr::write_excel_csv(check_time,
    file.path(InterPath, "04_time_database.csv"))
  
# 12. Duplicate flagging
  
  if (isTRUE(cleaning_options$run_duplicate_flagging)) {
    # dupeSummary identifies duplicates iteratively and then tallies them up, d clusters duplicate pairs, and sorts them
    check_time <- BeeBDC::dupeSummary(
      data = check_time,
      path = ReportPath,
      duplicatedBy = "collectionInfo",
       # A set of columns that are used to order and select duplicates by
      # Within duplicate clusters occurrences with a greater number of the completeness_cols filled in will be kept over those with fewer
      completeness_cols = c(
        "decimalLatitude",
        "decimalLongitude",
        "scientificName",
        "eventDate"),
      # The columns to be checked in combination with each of the completeness_cols
      collectionCols = c(
        "decimalLatitude",
        "decimalLongitude",
        "scientificName",
        "eventDate",
        "recordedBy"),
      # The columns to be checked in combinatino with all of the collectionCols columns
      collectInfoColumns = c(
        "catalogNumber",
        "otherCatalogNumbers"),
      # Custom comparisons - as a list of columns to iteratively compare for duplicates
      # These differ from the CustomComparisons in that they ignore the minimum number and character thresholds for IDs
      CustomComparisonsRAW = dplyr::lst(
        c("catalogNumber", "institutionCode", "scientificName")),
      # custom comparisons - as a list of columns to iteratively compare for duplicates
      # These comparisons are made after character and number thresholds are accounted for in ID columns
      CustomComparisons = dplyr::lst(
        c("gbifID", "scientificName"),
        c("occurrenceID", "scientificName"),
        c("recordId", "scientificName"),
        c("id", "scientificName")),
      # The order in which you want to keep duplicated based on the dataSource column
      sourceOrder = source_order,
      characterThreshold = 2, # the minimum number of characters that need to be present in ADDITION TO the numberThreshold for an ID number to be tested for duplicates
      numberThreshold = 3, # the minimum number of numeric characters that need to be present in ADDITION TO the characterThreshold for an ID number to be tested for duplicates
      numberOnlyThreshold = 5) %>% # same as numberThreshold except the characterThreshold is ignored
      tibble::as_tibble()
    
    BeeBDC::flagRecorder(
      data = check_time,
      outPath = ReportPath,
      fileName = paste0("flagsRecorded_", Sys.Date(), ".csv"),
      idColumns = c("database_id", "id", "catalogNumber", "occurrenceID", "dataSource"),
      append = TRUE,
      printSummary = TRUE)}
  # save 
  readr::write_excel_csv(check_time,
    file.path(InterPath, "04_2_dup_database.csv"))