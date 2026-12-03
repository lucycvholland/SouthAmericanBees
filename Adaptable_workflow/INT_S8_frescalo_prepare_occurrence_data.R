###############################################################################
##  INT_S8_frescalo_prepare_occurrence_data.R
## Prepare cleaned occurrence records for Frescalo
###############################################################################

source("INT_S6_frescalo_setup.R")

# load packages 
required_packages <- c(
  "BeeBDC",
  "dplyr",
  "readr",
  "sf",
  "stringr",
  "tidyr",
  "tibble")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)}
  library(pkg, character.only = TRUE)}
# if (isTRUE(frescalo_options$run_sparta_diagnostics)) {
#  if (!requireNamespace("sparta", quietly = TRUE)) {
#    message("sparta is not installed. Install it if you want sparta diagnostics.")}}

# create output directories
dir.create(FrescaloPath, recursive = TRUE, showWarnings = FALSE)
dir.create(FrescaloInterPath, recursive = TRUE, showWarnings = FALSE)
dir.create(FrescaloInputPath, recursive = TRUE, showWarnings = FALSE)
dir.create(FrescaloFigurePath, recursive = TRUE, showWarnings = FALSE)

# choose cleaned occurrence input

if (frescalo_cleaning_level == "strict") {
  cleaned_file <- file.path(InterPath, "05_cleaned_database.csv")}

if (frescalo_cleaning_level == "relaxed") {
  cleaned_file <- file.path(InterPath, "05_relaxed_cleaned_database.csv")}

if (!file.exists(cleaned_file)) {
  stop("Cleaned occurrence file not found: ", cleaned_file)}

message("Reading cleaned occurrence data from: ", cleaned_file)

occ <- readr::read_csv(
  cleaned_file,
  col_types = BeeBDC::ColTypeR(),
  show_col_types = FALSE)

# Save a copy of the full occurrence input used for Frescalo preparation
readr::write_csv(occ, file.path(FrescaloInputPath, paste0("frescalo_occ_input_", frescalo_cleaning_level, ".csv")))

# standardise columns needed by frescalo

# The cleaned BeeBDC dataset may have many columns
# Frescalo only needs:
# taxon/species name
# longitude
# latitude
# year

# Create a simpler occurrence table with consistent names

occ_simple <- occ %>%
  dplyr::transmute(
    database_id = database_id,
    taxa = .data[[frescalo_occurrence$species_column]],
    decimalLongitude = as.numeric(.data[[frescalo_occurrence$lon_column]]),
    decimalLatitude = as.numeric(.data[[frescalo_occurrence$lat_column]]),
    year = as.integer(.data[[frescalo_occurrence$year_column]]),
    eventDate = .data[[frescalo_occurrence$event_date_column]]) %>%
  dplyr::filter( # remove na values 
    !is.na(taxa),
    !is.na(decimalLongitude),
    !is.na(decimalLatitude),
    !is.na(year)) %>%
  dplyr::filter(
    year >= frescalo_occurrence$min_year,
    year <= frescalo_occurrence$max_year)

message("Records after basic Frescalo field/year filtering: ", nrow(occ_simple))

# optional species removal
# Here you can remove introduced, managed, invasive, or otherwise unsuitable species before Frescalo

# The removed species are saved to a file

if (isTRUE(frescalo_species_filters$remove_species)) {
  
  occ_simple <- occ_simple %>%
    dplyr::mutate(taxa_clean = trimws(tolower(taxa)))
  
  species_remove_clean <- trimws(tolower(frescalo_species_filters$species_to_remove))
  
  removed_by_name <- occ_simple %>%
    dplyr::filter(taxa_clean %in% species_remove_clean)
  
  removed_by_pattern <- occ_simple[0, ]
  
  if (length(frescalo_species_filters$species_patterns_to_remove) > 0) {
    pattern_combined <- paste(frescalo_species_filters$species_patterns_to_remove, collapse = "|")
    
    removed_by_pattern <- occ_simple %>%
      dplyr::filter(grepl(pattern_combined, taxa_clean))}
  
  removed_species_records <- dplyr::bind_rows(
    removed_by_name,
    removed_by_pattern) %>%
    dplyr::distinct()
  
  if (nrow(removed_species_records) > 0) {
    readr::write_csv(
      removed_species_records,
      file.path(FrescaloInputPath, "frescalo_removed_species_records.csv"))
    
    removed_summary <- removed_species_records %>%
      dplyr::count(taxa, sort = TRUE)
    
    readr::write_csv(
      removed_summary,
      file.path(FrescaloInputPath, "frescalo_removed_species_summary.csv"))}
  
  occ_simple <- occ_simple %>%
    dplyr::filter(!taxa_clean %in% species_remove_clean)
  
  if (length(frescalo_species_filters$species_patterns_to_remove) > 0) {
    pattern_combined <- paste(frescalo_species_filters$species_patterns_to_remove, collapse = "|")
    occ_simple <- occ_simple %>%
      dplyr::filter(!grepl(pattern_combined, taxa_clean))}
  
  occ_simple <- occ_simple %>%
    dplyr::select(-taxa_clean)
  
  message("Records after optional species removal: ", nrow(occ_simple))}

# optional taxonomic diagnostics

# These are checks only (ie no record removal)
# If you want taxa removed, add to frescalo_species_filters$species_to_remove

if (isTRUE(frescalo_species_filters$run_taxon_diagnostics)) {
  
  cryptic_summary <- occ_simple %>%
    dplyr::filter(taxa %in% frescalo_species_filters$cryptic_species_to_check) %>%
    dplyr::group_by(taxa) %>%
    dplyr::summarise(
      n_records = dplyr::n(),
      first_year = min(year, na.rm = TRUE),
      last_year = max(year, na.rm = TRUE),
      .groups = "drop")
  
  readr::write_csv(
    cryptic_summary,
    file.path(FrescaloInputPath, "frescalo_taxon_diagnostic_cryptic_species.csv"))
  
  genus_summary <- occ_simple %>%
    dplyr::mutate(genus = stringr::word(taxa, 1)) %>%
    dplyr::filter(genus %in% frescalo_species_filters$genera_to_check) %>%
    dplyr::group_by(genus, taxa) %>%
    dplyr::summarise(
      n_records = dplyr::n(),
      first_year = min(year, na.rm = TRUE),
      last_year = max(year, na.rm = TRUE),
      .groups = "drop") %>%
    dplyr::arrange(genus, dplyr::desc(n_records))
  
  readr::write_csv(
    genus_summary,
    file.path(FrescaloInputPath, "frescalo_taxon_diagnostic_genera.csv"))}

# convert occurrence records to sf points

occ_sf <- sf::st_as_sf(
  occ_simple,
  coords = c("decimalLongitude", "decimalLatitude"),
  crs = frescalo_grid$crs_wgs84,
  remove = FALSE)

# assign records to Frescalo grid cells
# join occurrence points to the existing grid polygons created in S7

for (g in frescalo_grid$grid_sizes_km) {
  
  message("Assigning occurrences to ", g, " km grid")
  
  grid_file <- file.path(FrescaloInterPath, sprintf("grid_polys_%dkm.rds", g))
  
  if (!file.exists(grid_file)) {
    stop("Missing grid file: ", grid_file,
         "\nRun 05_frescalo_environmental_features.R first.")}
  
  grid_polys <- readRDS(grid_file)
  
  grid_sf <- sf::st_as_sf(grid_polys) %>%
    sf::st_transform(frescalo_grid$crs_wgs84) %>%
    dplyr::mutate(site = as.character(grid_id)) %>%
    dplyr::select(site, geometry)
  
  occ_joined <- sf::st_join(
    occ_sf,
    grid_sf,
    join = sf::st_within,
    left = FALSE)
  
  # check that all records were assigned to a grid cell 
  message("Records assigned to ", g, " km grid: ", nrow(occ_joined), " of ", nrow(occ_sf))
  
  myData <- occ_joined %>%
    sf::st_drop_geometry() %>%
    dplyr::transmute(
      site = as.character(site),
      taxa = as.character(taxa),
      year = as.integer(year)) %>%
    dplyr::distinct()
  
  if (isTRUE(frescalo_occurrence$drop_missing_frescalo_fields)) {
    myData <- myData %>%
      dplyr::filter(!is.na(site), !is.na(taxa), !is.na(year))}
  
  out_file <- file.path(FrescaloInputPath, sprintf("myData_%dkm.csv", g))
  
  readr::write_csv(myData, out_file)
  
  message("Saved ", nrow(myData), " Frescalo records to: ", out_file)
  
  # summary
  summary_table <- tibble::tibble(
    grid_km = g,
    n_records = nrow(myData),
    n_sites = dplyr::n_distinct(myData$site),
    n_taxa = dplyr::n_distinct(myData$taxa),
    min_year = min(myData$year, na.rm = TRUE),
    max_year = max(myData$year, na.rm = TRUE))
  
  readr::write_csv(summary_table,
    file.path(FrescaloInputPath, sprintf("myData_%dkm_summary.csv", g)))
  
  # sparta diagnostics 
  if (isTRUE(frescalo_options$run_sparta_diagnostics) &&
     requireNamespace("sparta", quietly = TRUE)) {
    
    diag_res <- sparta::dataDiagnostics(
      taxa = myData$taxa,
      site = myData$site,
      time_period = myData$year,
      progress_bar = FALSE)
    
    saveRDS(diag_res, file.path(FrescaloInputPath, sprintf("diagnostics_%dkm.rds", g)))}}

sessionInfo()
