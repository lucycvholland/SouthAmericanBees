# Adaptable BeeBDC Cleaning and Frescalo Workflow

## Overview

This folder contains a configurable version of the occurrence-data cleaning and frescalo occupancy workflow developed alongside the South American bee analysis.

It is intended to make the workflow easier to adapt to alternative datasets, taxonomic groups, study regions and analytical settings.

## Configuration

The main configuration files are:

- `INT_S1_configuration.R`: Controls input paths, data sources, geographic restrictions, taxonomic cleaning, spatial and temporal flags, duplicate detection, cleaning thresholds and diagnostic outputs.
- `INT_S6_frescalo_setup.R`: Controls spatial grid sizes, environmental covariates, species exclusions, neighbourhood weights, frescalo scaling, trend estimation and occupancy predictions.

Users should review these settings and adapt them to their dataset before running the scripts.

## Workflow

Scripts INT_S2–INT_S5 perform occurrence-data preparation, cleaning and filtering.

Scripts INT_S7–INT_S14 cover spatial grid preparation, neighbourhood weighting, frescalo scaling, species trends, mapping and predicted occupancy.

`INT_helper_functions.R` is kept as a supporting file.

## Relationship to the publication

These scripts are a separate, adaptable implementation developed from the original analysis.