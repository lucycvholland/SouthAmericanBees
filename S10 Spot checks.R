################################################################################
## S10: BeeBDC cleaning spot-checks
## Aim:
##   Inspect and validate the outcomes of the bee occurrence cleaning
##   workflow (S1-S9), including quality flags, coordinates and
##   randomly sampled records for manual review
##
## Inputs:
##   - Data/05_cleaned_database.csv (historical strict cleaned dataset)
##   - Data/05_unCleaned_database.csv (historical flagged dataset)
##
## Outputs:
##   - Outputs/S10_outputs/tables
##   - Outputs/S10_outputs/plots
################################################################################
# packages
library(BeeBDC)
library(dplyr)
library(tidyr)
library(readr)
library(lubridate)
library(ggplot2)

# directories
root_dir <- getwd()
data_dir <- file.path(root_dir, "Data")

# output folders
out_dir <- file.path(root_dir, "Outputs", "S10_outputs")
out_tables <- file.path(out_dir, "tables")
out_plots <- file.path(out_dir, "plots")

dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(out_plots, recursive = TRUE, showWarnings = FALSE)

# load original S8 datasets
cleanedPath <- file.path(data_dir, "05_cleaned_database.csv")
flaggedPath <- file.path(data_dir, "05_unCleaned_database.csv")

cleanData <- readr::read_csv(
  cleanedPath,
  col_types = BeeBDC::ColTypeR())

flaggedData <- readr::read_csv(
  flaggedPath,
  col_types = BeeBDC::ColTypeR())

# 1. CHECKED FLAGGED DATA
# Summary of flagged columns
flag_columns <- grep("^\\.", names(flaggedData), value = TRUE)
flag_summary <- lapply(flag_columns, function(fc) table(flaggedData[[fc]], useNA = "ifany"))
names(flag_summary) <- flag_columns

# View summaries of flagged columns
flag_summary

# Check records flagged as .coordinates_country_inconsistent
flaggedCO_inconsistent <- flaggedData %>%
  filter(.coordinates_country_inconsistent == 0) %>%
  select(database_id, scientificName, decimalLatitude, decimalLongitude, country)

unique(flaggedCO_inconsistent$country)

# Check records flagged as .uncertaintyThreshold
flagged_uncertainty <- flaggedData %>%
  filter(.uncertaintyThreshold == 0) %>%
  select(database_id, scientificName, coordinateUncertaintyInMeters, decimalLatitude, decimalLongitude)
range(flagged_uncertainty$coordinateUncertaintyInMeters)

# Output flagged rows for manual inspection
write_csv(flaggedCO_inconsistent, file.path(out_tables, "flagged_country_inconsistent_sample.csv"))
write_csv(flagged_uncertainty, file.path(out_tables, "flagged_uncertainty_sample.csv"))

# 2. SPOT-CHECK IMPORTANT COLUMNS
# Review latitude and longitude for cleaned data
summary(cleanData$decimalLatitude)
summary(cleanData$decimalLongitude)

# Check if any records have missing coordinates
missing_coords <- cleanData %>% filter(is.na(decimalLatitude) | is.na(decimalLongitude))

# 3. VALIDATE CLEANING STEPS
# Check records removed for outliers
removed_outliers <- flaggedData %>%
  filter(.otl == 0) %>%
  select(database_id, scientificName, decimalLatitude, decimalLongitude)

# reproducible sampling for manual spot checks
set.seed(123)

# 4. RANDOM SAMPLING FOR SPOT-CHECKS
# Sample 50 records from the clean dataset
clean_sample <- cleanData %>%
  sample_n(50)

# Sample flagged records for review (e.g., flagged as .eventDate_empty)
flagged_rounded_sample <- flaggedData %>%
  filter(.rou == FALSE) %>%
  sample_n(min(50, nrow(.)))

# Save samples for manual inspection
write_csv(clean_sample,file.path(out_tables, "clean_sample.csv"))

write_csv(flagged_rounded_sample, file.path(out_tables, "flagged_rounded_sample.csv"))

# 5. GENERATE REPORTS
# Compare cleaned and flagged dataset sizes
data_summ <- tibble(
  Dataset = c("Cleaned", "Flagged"),
  Rows = c(nrow(cleanData), nrow(flaggedData)))

write_csv(data_summ, file.path(out_tables, "data_summary.csv"))

# OPTIONAL
# TIME-BIN REVIEW
# Plot the data into 5- and 10-year time bins to assess the availability of records across time for occupancy modelling
# Load necessary libraries
library(lubridate)
library(ggplot2)

# Extract the year from eventDate in the cleanData dataframe
year_vec <- year(ymd_hms(cleanData$eventDate, truncated = 5))

# Filter years between 1950 and 2025 and remove NA values
year_vec <- year_vec[!is.na(year_vec) & year_vec >= 1950 & year_vec <= 2025]

# Create a data frame for plotting
year_df <- data.frame(Year = year_vec)

# Function to create custom x-axis labels for bins
create_bin_labels <- function(breaks) {
  paste0(breaks[-length(breaks)], "-", breaks[-1] - 1)
}

# 5-Year Bins
breaks_5 <- seq(1950, 2025, by = 5)
labels_5 <- create_bin_labels(breaks_5)

ggplot(year_df, aes(x = Year)) +
  geom_histogram(
    breaks = breaks_5,  # Define bin edges
    color = "black", fill = "lightblue"
  ) +
  scale_x_continuous(
    breaks = breaks_5[-length(breaks_5)],  # Tick marks at the start of bins
    labels = labels_5,                     # Custom labels for bins
    limits = c(1950, 2025)                 # Ensure full range
  ) +
  labs(
    title = "Distribution of Event Dates (1950-2025, 5-Year Bins)",
    x = "Year Bins",
    y = "Number of Records"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # Rotate x-axis labels

# 10-Year Bins
breaks_10 <- seq(1950, 2025, by = 10)
labels_10 <- create_bin_labels(breaks_10)

ggplot(year_df, aes(x = Year)) +
  geom_histogram(
    breaks = breaks_10,  # Define bin edges
    color = "black", fill = "lightgreen"
  ) +
  scale_x_continuous(
    breaks = breaks_10[-length(breaks_10)],  # Tick marks at the start of bins
    labels = labels_10,                      # Custom labels for bins
    limits = c(1950, 2025)                   # Ensure full range
  ) +
  labs(
    title = "Distribution of Event Dates (1950-2025, 10-Year Bins)",
    x = "Year Bins",
    y = "Number of Records"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # Rotate x-axis labels