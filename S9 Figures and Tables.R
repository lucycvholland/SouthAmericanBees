################################################################################
## S9: BeeBDC cleaning figures and tables
## Aim:
##   Produce diagnostic figures and summary tables documenting the
##   South American bee occurrence cleaning workflow
##   (Dorey et al., 2023).
##
## Inputs:
##   - Data/duplicateRun_collectionInfo_S7.csv
##   - Data/04_2_dup_database.csv
##   - Data/05_unCleaned_database.csv
##   - Data/05_cleaned_database.csv
##
## Outputs:
##   - Outputs/S9_outputs/plots (figures and maps)
##   - Outputs/S9_outputs/tables (summary tables)
################################################################################
# packages
library(BeeBDC)
library(bdc)
library(dplyr)
library(readr)
library(ComplexHeatmap)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# output folders
out_dir <- file.path(root_dir, "Outputs", "S9_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")
out_reports <- file.path(out_dir, "reports")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)
dir.create(out_reports, recursive = TRUE, showWarnings = FALSE)

# original output variable used throughout the script
OutPath_Figures <- out_plots

# 1. INSTALL/LOAD NEEDED PACKAGES
# ComplexHeatmap may be used internally by BeeBDC::chordDiagramR
#if (!requireNamespace("BiocManager", quietly = TRUE)) {
#  install.packages("BiocManager", repos = "http://cran.us.r-project.org")
#}
#BiocManager::install("ComplexHeatmap")

# 2. DUPLICATE CHORD DIAGRAM
# Load the original duplicate report from S7
duplicates <- readr::read_csv(
  file.path(data_dir, "duplicateRun_collectionInfo_S7.csv"),
  show_col_types = FALSE)

# temporary checks
stopifnot(
  nrow(duplicates) == 241425,
  !anyDuplicated(duplicates$database_id)
)

# Set global figure parameters (optional)
par(mar = c(2, 2, 2, 2)/2, mfrow = c(1, 1))
# Create and save the chord diagram of duplicate sources
BeeBDC::chordDiagramR(
  # Data from dupeSummary() output
  dupeData = duplicates,
  outPath  = OutPath_Figures,
  fileName = "ChordDiagram.pdf",
  width  = 9,
  height = 7.5,
  bg     = "white",
  
  # Group small dataSources as "other" if they have fewer than this threshold
  smallGrpThreshold = 3,
  
  title = "Duplicated record sources",
  
  # Color palettes
  palettes = c("cartography::blue.pal", "cartography::green.pal",
               "cartography::sand.pal", "cartography::orange.pal", 
               "cartography::red.pal","cartography::purple.pal", 
               "cartography::brown.pal"),
  
  # Canvas extents
  canvas.ylim = c(-1.0, 1.0),
  canvas.xlim = c(-0.6, 0.25),
  text.col    = "black",
  
  legendX = grid::unit(6, "mm"),
  legendY = grid::unit(18, "mm"),
  legendJustify = c("left", "bottom"),
  
  # If TRUE, rotates labels for better readability
  niceFacing = TRUE
)

# 3. DUPLICATE HISTOGRAM PLOTS
# Original S8 uncleaned dataset for flag summaries
beeData <- readr::read_csv(
  file.path(data_dir, "05_unCleaned_database.csv"),
  col_types = BeeBDC::ColTypeR())

# s7 dataset
dupeData <- readr::read_csv(
  file.path(data_dir, "04_2_dup_database.csv"),
  col_types = BeeBDC::ColTypeR())

# Plot absolute & proportional duplicates per data source
BeeBDC::dupePlotR(
  data = dupeData,
  outPath    = OutPath_Figures,
  fileName   = "duplicatePlot.pdf",
  
  # Colors for duplicate, kept duplicate, unique
  dupeColours = c("#F2D2A2", "#B9D6BC", "#349B90"),
  
  # Figure size and legend position
  base_height    = 7,
  base_width     = 7,
  legend.position = c(0.85, 0.8),
  
  # Recode some dataSource names in the plot if needed
  GBIF_Apidae   = "GBIF",
  SCAN_Apidae   = "SCAN",
  iDigBio_Apidae = "iDigBio",
  Ecd_Anthophila = "Ecd",
  
  returnPlot     = TRUE
)

# 4. FLAG SUMMARY BAR PLOT BY SOURCE
# Create a compound bar plot of pass/fail/NA flags for each data source
BeeBDC::plotFlagSummary(
  data = beeData,
  
  # Colors for pass (TRUE), fail (FALSE), and NA
  flagColours = c("#127852", "#A7002D", "#BDBABB"),
  fileName    = paste0("FlagsPlot_", Sys.Date(), ".pdf"),
  outPath     = OutPath_Figures,
  width       = 15,
  height      = 9,
  
  # Recode dataSource names as needed
  GBIF_Apidae   = "GBIF",
  SCAN_Apidae   = "SCAN",
  iDigBio_Apidae = "iDigBio",
  Ecd_Anthophila = "Ecd",
  
  # If you'd like to return the plot object for further manipulation
  returnPlot  = TRUE
  
  # OPTIONAL parameters for focusing on a single species or saving a table can be added
  # speciesName     = "Holcopasites heliopsis",
  # nameColumn      = "species",
  # saveFiltered    = TRUE,
  # filterColumn    = ".summary",
  # plotMap         = TRUE,
  # jitterValue     = NULL,
  # mapAlpha        = 1,
  # saveTable       = FALSE,
)

# 5. CREATE SUMMARY MAPS
cleanData <- readr::read_csv(
  file.path(data_dir, "05_cleaned_database.csv"),
  col_types = BeeBDC::ColTypeR())

# Generate global summary maps for occurrences and species number by country
BeeBDC::summaryMaps(
  data       = cleanData,
  width      = 10,
  height     = 10,
  class_n    = 3,
  class_Style= "fisher",
  fileName   = "CountryMaps_fisher.pdf",
  outPath    = OutPath_Figures,
  returnPlot = TRUE
)

# 6. CREATE INTERACTIVE HTML MAPS- this is not working yet- issue with directory creation.
#This maps pass/fail records (.summary == TRUE/FALSE) and highlights outliers if present.
#BeeBDC::interactiveMapR(
#  data       = beeData,
#  outPath    = file.path(OutPath_Figures, "interactiveMaps"),
#  lon        = "decimalLongitude",
#  lat        = "decimalLatitude",
#  speciesColumn = "scientificName",
  
  # "ALL" maps every species after filtering by countryList
#  speciesList = "ALL",
#  countryList = NULL,     # or specify if focusing on a region
  
  # Add a small jitter in decimal degrees so stacked points separate
 # jitterValue = 0.01
#)

# 7. CREATE DATA PROVIDERS & FLAG SUMMARY
# Build a table of data providers (institutionCode, etc.)
dataProvTable <- BeeBDC::dataProvTables(
  data           = cleanData,
  runBeeDataChecks = TRUE,
  outPath = out_tables,         # Set a path if you want a CSV saved
  fileName       = "dataProvTable.csv"
)

# Generate a summary table of flags grouped by a certain column
summaryTable <- BeeBDC::flagSummaryTable(
  data       = beeData,
  column     = "scientificName",
  outPath = out_tables,             # Or specify path if you want to save
  fileName   = "flagTable.csv"
)
# At this point, you have:
# - Chord diagram of duplicates
# - Duplicate bar charts
# - Flag summaries by data source
# - Static summary maps
# - Interactive HTML maps
# - Data provider and flag summary tables

#