# A new pipeline for cross-validation fold-aware machine learning prediction of clinical outcomes addresses hidden data-leakage in omics based 'predictors'.

This repository contains the code to reproduce the analysis of the paper

### Install from source
Clone the repository:
```
git clone https://github.com/VeraPancaldiLab/pipeML_paper
```

## Project organization
- **input/**: Input files used during analysis (e.g. raw counts, metadata).
- **output/**: Output files generated.
- **scripts/**: Codes used for analysis.
- **Results/**: Figures and other results used for the paper. 

## Environment

If you would like to reproduce the analysis done here, we invite you to use our provided r-environment. Setting it up will install all the neccessary packages, along with their specific versions in an isolated environment.

For this, open the project `pipeML_paper.Rproj` inside the scripts/ folder and in the R console run:

```r
# To activate the R environment (if you are using it for the first time)
renv::activate()
# To download and install all the require libraries and packages (if you are using it for the first time)
renv::restore() 
```

Once all packages have been installed, you can start testing the scripts but be sure to still be inside the .Rproj!

Note that this is an **once-step** only when running `pipeML_paper` for the **first time**. For the following times, you will only need to open the `pipeML_paper.Rproj` and you are ready to go!

Once all packages have been installed, you can start reproducing the analysis using the scripts inside the `scripts/` folder.

Make sure to run `renv::deactivate()` when finishing, to avoid conflicts whenever you start a different R project.

For more information about how R-environments work, visit the main page of the tool [renv](https://rstudio.github.io/renv/articles/renv.html).

## R package

The pipeML R package and tutorials can be found at: https://github.com/VeraPancaldiLab/pipeML

## Contributing

If you are interested or have questions about the analysis done in this project, we invite you to open an issue in https://github.com/VeraPancaldiLab/pipeML_paper/issues or contact Marcelo Hurtado (marcelo.hurtado@inserm.fr) for more information.

## Acknowledgements

This repository was created by [Marcelo Hurtado](https://github.com/mhurtado13) in the [Network Biology for Immuno-oncology (NetB(IO)²)](https://www.crct-inserm.fr/en/netbio2_en/) group at the Cancer Research Center of Toulouse in supervision of [Vera Pancaldi](https://github.com/VeraPancaldi).
