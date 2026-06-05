# MSc Thesis – Biostatistics

This repository contains all R scripts and R Markdown files used in the thesis analyses:

## Data preparation
- `Create_Datasets.Rmd`: Restructuring raw data into long format suitable for longitudinal analysis. The output files will be used in Methods.RMd. Additional code to generate Table one is also included.
- `Descriptive_statistics`: Initial investigation into hormone distributions and correlations.

## Exploratory analysis
- `Karisma_exploration.Rmd`: Initial data exploration and generation of descriptive statistics and figures.

## Methodological development and analysis
- `Methods.Rmd`: Main analysis file used to implement and compare statistical methods used in the thesis.
- `Methods_mixed.Rmd`: Sensitivity analysis comparing mixed-effects models with simpler linear regression models. Results indicate minimal between-subject variability due to a small number of repeated measurements per subject (maximum of two observations) and that the after variable selection only fixed effects are retained.

## Simulation study
- `simulation.Rmd`: Simulation study investigating the impact of different limit-of-detection (LOD) imputation strategies for E1 in a linear regression setting.

## Additional methodological code
- `Confidence_ellipsoids.R` and `splineseg.R`: Supporting scripts illustrating methodological choices and example situations used in the thesis.

## Utilities
- `functions`: Custom helper functions used across R Markdown files.

## Notes
- The dataset is not included due to privacy and confidentiality restrictions.
- Analyses were conducted in R
