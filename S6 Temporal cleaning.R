################################################################################
## S6: BeeBDC temporal cleaning
## Aim:
##   Identify impossible, missing and out of range collection dates,
##   recover dates where possible, and update temporal quality flags
##   using BeeBDC (Dorey et al., 2023).
##
## Inputs:
##   - Data/03_space_database.csv (original S5 spatial output)
##
## Outputs:
##   - Outputs/S6_outputs/tables/04_time_database.csv
##   - Temporal reports and figures
##   - Updated BeeBDC flag report
################################################################################
# packages
library(BeeBDC)
library(bdc)
library(dplyr)
library(readr)
library(lubridate)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# output folders
out_dir <- file.path(root_dir, "Outputs", "S6_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")
out_reports <- file.path(out_dir, "reports")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)
dir.create(out_reports, recursive = TRUE, showWarnings = FALSE)

# original BeeBDC output paths
InterPath <- out_tables

# shared flag report from earlier cleaning stages
ReportPath <- file.path(root_dir, "Outputs", "S3_outputs", "reports")
dir.create(ReportPath, recursive = TRUE, showWarnings = FALSE)

# 1. LOAD THE LATEST DATA
input_file <- file.path(data_dir, "03_space_database.csv")
stopifnot(file.exists(input_file))

check_time <- readr::read_csv(
  input_file,
  col_types = BeeBDC::ColTypeR()
)

print(table(check_time$dataSource, useNA = "ifany"))
# 2. PLOT A HISTOGRAM OF DATES
# Extract the year from eventDate
year_vec <- lubridate::year(lubridate::ymd_hms(check_time$eventDate, truncated = 5))

# Remove NA years or years outside 1950–2025
year_vec <- year_vec[!is.na(year_vec) & year_vec >= 1950 & year_vec <= 2025]

hist(
  x      = year_vec,
  breaks = 1950:2025,      # One break per year in the specified range
  main   = "Histogram of eventDates (1950-2025)",
  xlab   = "Year"
)

# 3. FILTER OUT IMPOSSIBLE DATES
# E.g some dates that don’t make sense (eg 1600 to the current year or a calendar month (1-12))
check_time$year <- ifelse(check_time$year > lubridate::year(Sys.Date()) | check_time$year <
                            1600, NA, check_time$year)
check_time$month <- ifelse(check_time$month > 12 | check_time$month < 1, NA, check_time$month)
check_time$day <- ifelse(check_time$day > 31 | check_time$day < 1, NA, check_time$day)

# 4. RESCUE DATES FROM OTHER COLUMNS (dateFindR)
# Recover dates
# This function looks for date info in columns like fieldNotes, locationRemarks, etc.
# It populates eventDate/year/month/day where they are missing but found elsewhere.
check_time <- BeeBDC::dateFindR(data = check_time,
                                # Years above this are removed (from the recovered dates only)
                                maxYear = lubridate::year(Sys.Date()),
                                # Years below this are removed (from the recovered dates only)
                                minYear = 1700)


# 5. FLAG MISSING DATES
# Records with an empty eventDate are flagged by bdc_eventDate_empty()
check_time <- bdc::bdc_eventDate_empty(data = check_time, eventDate = "eventDate")


# 6. FLAG RECORDS OUTSIDE A YEAR THRESHOLD
# For example, records before 1950 can be flagged as "old"
check_time <- bdc::bdc_year_outOfRange(
  data           = check_time, 
  eventDate      = "year",
  year_threshold = 1950
)

# 7. REMOVE DUPLICATED COLUMN NAMES

duplicate_columns <- colnames(check_time)[duplicated(colnames(check_time))]
print(duplicate_columns)  # Check which columns appear multiple times

# Keep only the first occurrence of each duplicate column
check_time <- check_time[, !duplicated(colnames(check_time))]

# 8. REBUILD .SUMMARY AND REPORT TIME
# Rebuild the .summary column, excluding certain columns from flagging
check_time <- BeeBDC::summaryFun(
  data = check_time,
  # Don't filter these columns (or NULL)
  dontFilterThese = c(".gridSummary", ".lonFlag", ".latFlag", ".uncer_terms"),
  # Remove the filtering columns?
  removeFilterColumns = FALSE,
  # Filter to ONLY cleaned data?
  filterClean = FALSE)

# Create a bdc report summarising 'time' step
report <- bdc::bdc_create_report(
  data          = check_time,
  database_id   = "database_id",
  workflow_step = "time",
  save_report   = TRUE  # Adjust to TRUE if you want to save it automatically
)

# 9. CREATE FIGURES FOR DATES
# Create time results figures.
figures <- BeeBDC::jbd_create_figures(data = check_time, path = out_dir , database_id = "database_id",
                                      workflow_step = "time", save_figures = TRUE)

# 10. SAVE UPDATED TIME DATASET
readr::write_excel_csv(
  check_time,
  file.path(out_tables, "04_time_database.csv"))

# 11. APPEND TO MASTER FLAGS
# Save flags
BeeBDC::flagRecorder(
  data       = check_time,
  outPath    = ReportPath,
  fileName   = paste0("flagsRecorded_", Sys.Date(), ".csv"),
  idColumns  = c("database_id", "id", "catalogNumber", "occurrenceID", "dataSource"),
  append     = TRUE,
  printSummary = TRUE
)
