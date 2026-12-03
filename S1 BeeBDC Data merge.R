################################################################################
## S1: BeeBDC occurrence data merge
## Aim:
##   Import and merge bee occurrence records from GBIF, SCAN and iDigBio
##   using the BeeBDC workflow (Dorey et al., 2023)
##
## Inputs:
##   - Data/DataImp_merged.rds (original merged dataset)
##   - Data/BeeData.zip (original GBIF, SCAN and iDigBio downloads)
##
## Outputs:
##   - Merged occurrence records and metadata (DataImp in Data)
##   - DataImp_merged.rds (S1_outputs/tables)
##   Set rerun_merge = FALSE to load the original merge
##   Set rerun_merge = TRUE to rebuild from the original downloads
################################################################################
# packages
library(BeeBDC)
library(dplyr)
library(readr)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# output folders
out_dir <- file.path(root_dir, "Outputs", "S1_outputs")
out_tables <- file.path(out_dir, "tables")
out_reports <- file.path(out_dir, "reports")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_reports, recursive = TRUE, showWarnings = FALSE)

# choose whether to rerun the original merge
# FALSE loads the  original dataset
# TRUE reruns the original BeeBDC merge from the raw downloads
rerun_merge <- FALSE

# load the merged dataset (or reproduce the original merge)
if (!rerun_merge) {
  
  # load the original S1 output
  DataImp <- readRDS(file.path(data_dir, "DataImp_merged.rds"))
  
  # the original BeeBDC merge was saved with two unnamed list components
  names(DataImp) <- c("Data_WebDL", "eml_files")
  
} else {
  
  # original GBIF, SCAN and iDigBio downloads (stored as a zip in Data)
  raw_zip <- file.path(data_dir, "BeeData.zip")
  stopifnot(file.exists(raw_zip))
  
  # extract original downloads into S1 outputs
  raw_dir <- file.path(out_dir, "raw_rebuild")
  dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

  # check the extraction directory exists
  stopifnot(dir.exists(raw_dir))
  
  # unzip only if the folder is empty
  if (length(list.files(raw_dir)) == 0) {zip_files <- unzip(raw_zip, list = TRUE)$Name
    zip_files <- zip_files[zip_files != "/"]
    utils::unzip(raw_zip, files = zip_files, exdir = raw_dir)}
  
  # check extracted files
  stopifnot(length(list.files(raw_dir)) > 0)
  # check extracted files
  print(list.files(raw_dir))
  
  # identify original repository downloads
  occ_paths <- BeeBDC::repoFinder(path = raw_dir)
  print(occ_paths)
  # check all three original repositories were identified
  stopifnot(length(occ_paths$GBIF_data) == 1,
    length(occ_paths$iDigBio_data) == 1,
    length(occ_paths$SCAN_data) == 1)
  
  # original S1 merge
  DataImp <- BeeBDC::repoMerge(
    path = raw_dir,
    save_type = "R_file",
    occ_paths = occ_paths)
  
  # name components for S2
  names(DataImp) <- c("Data_WebDL", "eml_files")}

# checks
stopifnot(is.list(DataImp),
          is.data.frame(DataImp$Data_WebDL),
          nrow(DataImp$Data_WebDL) == 952673,
          ncol(DataImp$Data_WebDL) == 84)

# check against the original merge
original_merge <- readRDS(file.path(data_dir, "DataImp_merged.rds"))
names(original_merge) <- c("Data_WebDL", "eml_files")

print(all.equal(DataImp$Data_WebDL,
  original_merge$Data_WebDL,
  check.attributes = FALSE))

# check original data sources
print(table(DataImp$Data_WebDL$dataSource))

# save the S1 output
# (do not overwrite the original version in Data)
saveRDS(DataImp, file.path(out_tables, "DataImp_merged.rds"))

# session information
writeLines(capture.output(sessionInfo()),file.path(out_reports, "S1_session_info.txt"))