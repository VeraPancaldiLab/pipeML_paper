# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This repository contains the analysis code for the pipeML paper — an R machine learning pipeline for classification and survival analysis tasks applied to melanoma immunotherapy response prediction.

The companion R package (`pipeML`) lives at https://github.com/VeraPancaldiLab/pipeML and is sourced directly in scripts via `source("~/Documents/pipeML/R/machine_learning.R")`.

## Environment Setup

All scripts must be run from within the `scripts/pipeML_paper.Rproj` RStudio project with the renv environment active:

```r
renv::activate()
renv::restore()   # first time only
```

Deactivate when done: `renv::deactivate()`

## Running Scripts

Scripts are R Markdown files, run via RStudio's Knit button or:

```r
rmarkdown::render("scripts/Use_example.Rmd")
```

Key scripts and their purpose:
- `Use_example.Rmd` — demonstrates pipeML on standard datasets (BreastCancer classification, survival)
- `Benchmark.Rmd` — compares pipeML against autoML frameworks (h2o, mljar, AutoSklearn) for classification and survival tasks
- `CV_standard_vs_custom.Rmd` — compares standard CV vs. custom fold (Leave-One-Dataset-Out) with sample-dependent features
- `Hyperparameter_custom_fold.Rmd` — hyperparameter sensitivity in custom fold setting
- `Use_case_analysis.Rmd` — main melanoma use case: LODO CV with GSVA/KMedoids/WGCNA feature extraction

## Architecture

### Core dependency
All ML functionality comes from `source("~/Documents/pipeML/R/machine_learning.R")`. The key function is `compute_features.training.ML()` which handles training, cross-validation, and evaluation.

### Feature extraction (use case)
Three feature extraction methods are defined in `scripts/src/utils.R` and used in `Use_case_analysis.Rmd`:
- `compute_gsva_features()` — gene set variation analysis
- `compute_kmedoids_features(counts, k)` — k-medoids clustering
- `compute_wgcna_features()` — weighted gene co-expression network analysis

`utils.R` also contains `evaluate_sample_dependency()` (tests whether a feature function is sample-dependent), `select_top_variable_genes()`, and `pca_from_counts()`.

### Data flow (use case)
1. Load `input/dataInput_Melanoma.RData` (contains `counts` matrix and `traitData` with `Cohort` and response columns)
2. Select top 5000 variable genes
3. Leave-One-Dataset-Out (LODO) CV: loop over cohorts, train on all others, test on held-out cohort
4. For each fold: extract features (GSVA/KMedoids/WGCNA) from training data only, then apply to test
5. Run `compute_features.training.ML()` with standard or custom fold CV
6. Outputs saved to `output/`

### Outputs
- `output/` — `.RData` files with model results and performance metrics, plus `.xlsx` supplementary tables
- `Results/` — PDF figures
