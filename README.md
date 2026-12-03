# South American Bees: Occurrence cleaning, frescalo and climate Analysis

## Project overview

This repository contains the R scripts used to investigate changes in bee occupancy across South America in relation to climate change

The analysis combines bee occurrence records from GBIF, SCAN, iDigBio and Ecdysis, processes these records using the BeeBDC workflow, estimates occupancy using frescalo, and examines relationships between occupancy change and climatic variables using bayesian models.

The main study period is 1970–2019.

## Project organisation

The project is organised into three main components:

- **R scripts:** The numbered scripts documenting each stage of the analysis
- **Data/**: original downloaded datasets and archived intermediate datasets used to reproduce the analysis
- **Outputs/**: generated results, organised into script specific folders, including tables, figures and fitted models.

Each script uses the project working directory as its root, with input data accessed through `Data/` and outputs stored under `Outputs/`.

## GitHub repository contents

Note that this GitHub repository contains the R scripts and documentation for the South American bee occupancy and climate analysis.

The original datasets and outputs are not included in this repository because of their size.

The complete project, including original and archived datasets in `Data/`, generated results in `Outputs/`, and fitted Bayesian models, is stored separately.

The R scripts retain their original names and numbering. They should be run in the order described in the Analysis workflow section.

To reproduce the analysis, the required input datasets must be placed in a `Data/` folder within the project working directory. The scripts then save results to their corresponding `Outputs/` folders.

## Script numbering

The original script names and numbering have been kept to preserve the sequence of the historical analysis. Some script numbers are therefore absent. S18.5 retains its original numbering, while S22 contains a frescalo wrapper retained for reference only and is not required to run the analysis.

Scripts should be run in the order described below.

## Analysis workflow

### 1. Bee occurrence data preparation and cleaning (S1–S10)

Bee occurrence records are merged, standardised and cleaned using the BeeBDC workflow. This includes taxonomic, spatial and temporal checks, duplicate identification and filtering.

The relaxed cleaned dataset used for the occupancy analysis contains 293,309 records before subsequent study-period, spatial and species restrictions.

### 2. Spatial grid and frescalo input preparation (S18.5 and S11)

S18.5 prepares the South American spatial grid and extracts land-cover and elevation information.

S11 assigns cleaned occurrences to the 10 km grid and prepares the final occurrence table for frescalo.

The final frescalo input contains 132,017 occurrence records, representing 1,060 taxa across 3,463 sampled grid cells.

### 3. Frescalo occupancy analysis (S19–S25)

S19 constructs neighbourhood weights using environmental similarity and geographic distance.

The main analysis uses a 10 km grid, k = 200 candidate neighbours and n = 100 environmentally similar neighbours. Alternative neighbourhood sizes are examined in sensitivity analyses.

S20 estimates the frescalo frequency-scaling parameter using the 98.5th percentile of neighbourhood frequency statistics and sets the benchmark rank proportion to R* = 0.1.

S21 estimates species-specific time factors for three periods:

- T1: 1970–1988
- T2: 1989–2001
- T3: 2002–2019

Species are retained for the filtered analysis if they occur in at least two time periods and have more than 10 occurrence records in total.

S23 and S24 provide diagnostic maps and plots, while S25 generates the predicted occupancy probabilities used in the subsequent models.

S22 is retained as a reference and is not run separately.

### 4. Climate and ecoregion covariates (S26 and S28–S32)

S26 prepares the grid cells used in the frescalo occupancy results.

Climate covariates are extracted for the same grid cells using historical climate data:

- S28: Standardised temperature anomaly (STA)
- S29: Maximum temperature anomaly (Tmax)
- S30: Standardised precipitation anomaly (SPA)
- S31: Dry-month anomaly using SPEI-12
- S32: Terrestrial ecoregion and biome classifications

Climate anomaly calculations use the 1901–1930 reference period, with climate changes assessed between T1 and T3.

### 5. Bayesian modelling (S33–S36)

S33 combines occupancy changes, climate covariates, biome classifications and recording-effort information into the final modelling datasets.

The main site-level dataset contains 2,214 grid cells.

S34 fits the main and comparison Bayesian models using brms, with a Student-t response distribution for the main models.

S35 provides model diagnostics and comparisons, and S36 generates the principal figures and tables.

### 6. Sensitivity analyses and supplementary outputs (S37–S42)

The sensitivity analyses examine the robustness of the main results to frescalo filtering, recording effort, response definitions, extreme climate values, spatial structure and climate station coverage.

S42 generates supplementary descriptive figures and tables.

## Input data

The `Data/` folder contains the original or archived inputs required by the scripts, including:

- Bee occurrence downloads and historical BeeBDC intermediate datasets
- South American grid, land-cover and elevation datasets
- CRU TS 4.04 temperature and precipitation NetCDF files
- SPEI-12 dry month data
- WWF terrestrial ecoregion data

Some scripts read archived intermediate datasets from `Data/` to preserve consistency with the original analysis. These are distinguished from regenerated outputs in `Outputs/`.

## Reproducibility

The scripts are written to use relative project paths rather than specific file locations.

To run the project, the working directory should be set to the folder containing `Data/`, `Outputs/` and the R scripts.

The workflow supports reuse of archived intermediate results and previously fitted bayesian models (avoiding unnecessary repetition of computationally expensive analyses).

The scripts document the original analytical workflow and support reproduction using the archived inputs in Data/. Rebuilding the entire analysis from original downloads may require regenerating intermediate datasets and computationally expensive model fits.

## Software

The analysis was conducted in R. Details of the documented computing environment are provided in session_info.txt and package_versions.csv.

## Data availability

Bee occurrence records were obtained from the following biodiversity databases: the Global Biological Information Facility (GBIF)  (https://doi.org/10.15468/dl.qkvxsr ), Integrated Digitized Biocollections (iDigBio) (subsequently integrated into GBIF Integrated Digitized Biocollections (iDigBio) ), Symbiota2 Collections of Arthropods Network (SCAN) (SCAN Support Site – Symbiota2 Collections of Arthropods Network (SCAN)) and Ecydsis (https://ecdysis.org/ ). The GBIF download was obtained on 9 January 2025. The original occurrence downloads and archived BeeBDC datasets are retained in the project's Data/ folder. Cleaning procedures and subsequent filtering decisions are documented in scripts S1–S11.

Climate data include CRU TS 4.04 monthly mean temperature, maximum temperature and precipitation for 1901–2019, and SPEI-12 drought data. Spatial data include land-cover, elevation and WWF terrestrial ecoregion datasets.

Derived datasets, including cleaned occurrence records, frescalo outputs, climate covariates and modelling datasets, are organised in the corresponding `Outputs/` folders.

## Citation

(The manuscript citation and DOI will be added once the manuscript is complete)

## Adaptable occurrence-cleaning and Frescalo workflow

An additional set of scripts is provided in `Adaptable_workflow/`.

These scripts represent a more flexible version of the occurrence-cleaning and frescalo workflow, developed to allow users to modify data cleaning options, filtering thresholds, study regions and frescalo parameters through configuration files.

The adaptable scripts are not required to reproduce the results reported in the accompanying manuscript.

Further info is provided in `Adaptable_workflow/README.md`.
