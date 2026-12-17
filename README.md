# Hidden data leakage from omics feature construction inflates the performance of clinical outcome predictors

This repository contains the code to reproduce the analyses of the paper. The R package is
[pipeML](https://github.com/VeraPancaldiLab/pipeML) (version 0.0.3). A previous version of the paper is available on
[bioRxiv](https://doi.org/10.64898/2026.03.12.711429).

Many omics features, such as selected genes, pathway scores, principal components, co-expression modules,
batch-corrected profiles or cell-type groups, are learned from the whole dataset (global dataset features). When they
are computed before the data are split, information from the validation samples leaks into the model and the
performance estimates are too optimistic. pipeML learns these features inside every cross-validation fold and
applies them to the held-out samples. The analyses compare two arms throughout:

- **Leakage-free**: features learned inside each inner fold, on its training samples only.
- **Leakage**: features learned once on all training samples before the inner cross-validation (Result 2: on all
  samples, including the held-out ones).

### Install from source
```
git clone https://github.com/VeraPancaldiLab/pipeML_paper
```

## Project organization
- **scripts/**: one R Markdown script per result (table below), `Supplementary.Rmd` (general supplementary tables)
  and `functions.R` (functions shared by the scripts).
- **input/**: input data.
- **output/\<script name\>/**: results saved by each script (one file per run unit, reused when the file exists;
  delete a file to recompute it).
- **Results/\<script name\>/**: figures (`.png`) of each result.
- **Supplementary_material/\<script name\>/**: supplementary tables (`.xlsx`) and files of the paper
  (`General/` for Supplementary Tables 1-3).

## Results

| Result | Script | Content | Figures | Supplementary material |
|---|---|---|---|---|
| 1 | `published_papers_analysis.Rmd` | Published omics predictors lose much of their reported performance once data leakage is removed (van 't Veer 2002, Wang 2020, Chen 2024) | Figure 1 | |
| 2 | `shuffle_leakage_bladder.Rmd` | Data leakage creates predictive signals from random labels in a bladder cancer immunotherapy cohort (DEG selection) | Figure 2 | |
| 3 | `tidymodels_fold_construction.Rmd` | Current machine learning frameworks make it hard to learn omics features inside the folds (DEG and WGCNA as tidymodels recipe steps) | | Supplementary File 1 |
| 4 | `benchmark_pipeML.Rmd` | pipeML performs the same as tidymodels, H2O and scikit-learn / scikit-survival (Sonar, lung) | Supplementary Figure 1 | Supplementary Table 4 |
| 5 | `pipeML_tidymodels_melanoma.Rmd` | pipeML reduces the code and runtime needed to learn omics features inside the folds compared with tidymodels (melanoma LODO) | Figure 4 | Supplementary Table 5 |
| 6 | `melanoma_omics_features.Rmd` | Learning omics features before splitting changes the CV AUROC and the selected model (eight methods, melanoma LODO and cohort size) | Figure 5, Supplementary Figure 2 | Supplementary Table 6 |
| 7 | `hyperparam_tuning.Rmd` | Data leakage changes the WGCNA parameters selected during tuning (melanoma LODO) | Figure 6 | Supplementary Table 7 |
| | `Supplementary.Rmd` | Datasets, pipeML models and grids, feature methods and parameters | | Supplementary Tables 1-3 |

Run `published_papers_analysis.Rmd` before `Supplementary.Rmd` (it downloads the Result 1 input files) and
`tidymodels_fold_construction.Rmd` before `pipeML_tidymodels_melanoma.Rmd`.

## Data (`input/`)
- `dataInput_Melanoma.RData`: `counts` (log2(TPM + 1), genes x samples) and `traitData` (`Response`, `Cohort`) of
  the Gide, Hugo, Liu, MGH, Riaz and Van Allen melanoma cohorts (336 patients).
- `Deconvolution_Melanoma.csv`: deconvolution of the same samples with multideconv 0.2.0 (quanTIseq, EpiDISH,
  DeconRNASeq, DWLS and CIBERSORTx).
- `raw_counts_Mariathasan.csv`, `ClinicalData_Mariathasan.csv`: Mariathasan et al. 2018 (bladder cancer,
  atezolizumab), raw counts of the 192 patients with complete response or progressive disease (Result 2).
- `published_studies.csv`: the studies re-analysed in Result 1 and their published values.
- `vantVeer2002.rds` (Bioconductor `cancerdata`), `LM_SIG_genes.txt` (Chen 2024, Table S12), `Braun2020.rds`
  (Braun et al. 2020, supplementary tables) and `Mariathasan2018.rds` (348 patients, IMvigor210CoreBiologies
  1.0.1): built by `published_papers_analysis.Rmd` when missing.

All datasets are public; sources are listed in Supplementary Table 1.

## Environment

The R environment is managed with [renv](https://rstudio.github.io/renv/articles/renv.html) (R 4.3.3, Bioconductor
3.18). Open `scripts/pipeML_paper.Rproj` and run once:

```r
renv::restore()
```

Then knit the scripts from `scripts/` (Knit button, or `rmarkdown::render("melanoma_omics_features.Rmd")`). The HTML
reports go to a temporary folder. The scikit-learn part of `benchmark_pipeML.Rmd` runs in Python (conda environment
`pipeml_benchmark` with scikit-learn 1.9.1, scikit-survival 0.28.0 and xgboost 3.4.2) through reticulate.

## Contributing

If you have questions about the analyses, open an issue in https://github.com/VeraPancaldiLab/pipeML_paper/issues
or contact Marcelo Hurtado (marcelo.hurtado@inserm.fr).

## Acknowledgements

This repository was created by [Marcelo Hurtado](https://github.com/mhurtado13) in the
[Network Biology for Immuno-oncology (NetB(IO)²)](https://www.crct-inserm.fr/en/netbio2_en/) group at the Cancer
Research Center of Toulouse under the supervision of [Vera Pancaldi](https://github.com/VeraPancaldi).
