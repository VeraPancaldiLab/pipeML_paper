# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Analysis code of the pipeML paper (data leakage in omics machine learning; melanoma immunotherapy response as the
main use case). The R package `pipeML` 0.0.3 is at https://github.com/VeraPancaldiLab/pipeML (local clone
`~/Documents/pipeML`); multideconv 0.2.0 at https://github.com/VeraPancaldiLab/multideconv. Both are installed in renv
from GitHub: after pushing changes, `renv::install("VeraPancaldiLab/pipeML")` and `renv::snapshot()` from `scripts/`
(add `force = TRUE`: renv wrongly reports BiocParallel 1.36.0 as from another Bioconductor release).

## Code style

Simple code as in the user's other projects: `=` for assignment, short plain-text descriptions above chunks, short
comments, no `tryCatch`, no helper scripts, no bash files. Only `.Rmd` files plus one `scripts/functions.R`.

## Environment

The renv project is `scripts/` (`renv.lock`, `.Rprofile`, implicit snapshot). Run everything from `scripts/` (paths
`../input`, `../output`, `../Results`, `../Supplementary_material`). Packages used only through pipeML are listed in
an `if (FALSE) {}` block at the top of `functions.R` so that renv records them.

```r
rmarkdown::render("melanoma_omics_features.Rmd")   # from scripts/; the HTML goes to tempdir() (knit: field of each script)
```

## Scripts (one per Result of the paper, in order: Results 1 to 7; folders in output/, Results/ and Supplementary_material/ have the same names)

- `published_papers_analysis.Rmd` — published predictors vs leakage-free re-analysis (van 't Veer 2002: nested CV, outer 5-fold, inner 5-fold,
  limma 70 genes; Wang 2020: Wang's gene selection as a fold function, RF on Riaz, tested on Hugo; Chen 2024: 5 merged
  cohorts, 5 random 8:2 splits, ComBat inside the folds, naive Bayes). Figure 1, `output/published_papers_analysis/Table1.csv`.
- `shuffle_leakage_bladder.Rmd` — shuffled labels, bladder cohort (CR vs PD), limma-voom DEG; Leakage = genes selected on all samples
  (training + held-out); outer 5-fold, inner 5-fold; one file per shuffle (`n_shuffles`).
- `tidymodels_fold_construction.Rmd` — DEG and WGCNA as tidymodels recipe steps (`Supplementary_material/tidymodels_fold_construction/Supplementary_File_1_...R`, sourced
  by this script only; it defines its own `step_wgcna`, do not source it with `functions.R`). Lines of code -> `output/tidymodels_fold_construction/Code_per_step.csv` (used by R5).
- `benchmark_pipeML.Rmd` — pipeML vs tidymodels, H2O and scikit-learn/scikit-survival (Python chunk via reticulate, conda env
  `pipeml_benchmark`); Sonar and lung, 70/30 split, 5x10 CV. Supp. Table 4.
- `pipeML_tidymodels_melanoma.Rmd` — pipeML vs tidymodels on the melanoma LODO (GSVA, K-medoids, WGCNA built in the folds; GLMNET, LASSO,
  XGBoost), model scan, joint tuning WGCNA x GLMNET on Hugo; code lines from tidymodels_fold_construction. Supp. Table 5.
  Note: in the cached LODO runs, pipeML's WGCNA used mergeCutHeight 0.15 (WGCNA default) and the tidymodels step 0.25.
- `melanoma_omics_features.Rmd` — 8 prebuilt fold functions (PCA, NMF, WGCNA, ssGSEA, multideconv, easier, ComBat + PCA, DEG) on the
  melanoma LODO (outer and inner leave-one-cohort-out, 16 default models) and PCA/WGCNA/multideconv within Hugo, Riaz,
  Liu (outer 5-fold, inner 5-fold). Figures: within-model |CV difference|. Supp. Table 6 (selected models).
  DEG and ComBat + PCA were run with pipeML bc6e9bf (per-fit seeds); the other six methods before (not rerun, stated
  in the paper).
- `hyperparam_tuning.Rmd` — WGCNA power x minimum module size (16 configurations) tuned with and without leakage, melanoma LODO
  (outer and inner leave-one-cohort-out, 16 default models). Sequential (one WGCNA run on ~300 patients takes
  2-2.6 GB). Supp. Table 7.
- `Supplementary.Rmd` — Supp. Tables 1 (datasets), 2 (pipeML models and grids), 3 (feature methods and parameters).

Arms: Leakage-free = features learned inside each inner fold; Leakage = learned once on all training samples before
the inner CV (Result 2: on all samples incl. the held-out ones). Figures show only these two arms. Inner CV is
leave-one-cohort-out whenever there are two or more training cohorts (`n_rep` is not used then).

Long runs save one file per unit in `output/<script name>/` and skip existing files (delete a file to recompute it).

## pipeML usage

`train_models()` (call `set.seed()` first), then `compute_prediction()` (or `compute_prediction_models()` for every
model). `batch_var` is the per-sample cohort vector. Fold-dependent features go in `custom_features` (a
`prepare_*_folds()` prebuilt function or `fold_features(fit, project)`). `learn_features()` in `functions.R` learns
the features of a fold function on all given samples (Leakage arm).

## Data (`input/`, flat)

`dataInput_Melanoma.RData` (`counts` log2(TPM + 1) genes x samples, `traitData` Response/Cohort; six cohorts),
`Deconvolution_Melanoma.csv` (multideconv 0.2.0), `raw_counts_Mariathasan.csv` + `ClinicalData_Mariathasan.csv`
(192 CR/PD patients; `binaryResponse` "CR/PR" is CR), `published_studies.csv`, and the Result 1 files built by `published_papers_analysis.Rmd`
(`vantVeer2002.rds`, `LM_SIG_genes.txt`, `Braun2020.rds`, `Mariathasan2018.rds`).
