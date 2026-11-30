# Borehole depth and groundwater salinity in Somalia: Assessing variation across survey campaigns and predictive reliability

Data and analysis code for the article **"Borehole depth and groundwater salinity in Somalia: Assessing variation across survey campaigns and predictive reliability"**.

The study analyses 1,754 boreholes from the Somalia Water Sources Information Management System (SWIMS), inspected between 2004 and 2022. It estimates how electrical conductivity (EC) changes with borehole depth, whether this association differs among survey campaigns, and whether depth improves the prediction of EC for locations, districts and surveys not used to fit the models.

## Repository layout

| Path | Contents |
|---|---|
| `RQ1_data_package_v2/rq1_analytic_dataset.csv` | Analytic dataset, one row per borehole (1,754 rows), with outcome, exposure, covariates, design variables and review flags |
| `RQ1_data_package_v2/rq1_data_dictionary.csv` | Definition, unit and source of every column |
| `RQ1_data_package_v2/rq1_sample_derivation.csv` | Numbers at each step from the SWIMS export to the analytic sample |
| `RQ1_data_package_v2/layers/` | Africa Groundwater Atlas hydrogeology of Somalia (BGS, Open Government Licence) and Natural Earth country boundaries |
| `RQ1_data_package_v2/documentation/` | Licence of the hydrogeological map, notes on the SWIMS field manual, design parameters, district spelling variants that were not merged |
| `rq1_v2/work/analytic_v2.csv`, `design.json` | Model input prepared from the analytic dataset (`code/rq1v2/11_prepare_v2.py`) |
| `rq1_v2/work/`, `round3/`, `revision/`, `reviewer_round/` | Result tables written by the scripts (model estimates, cross-validation scores, sensitivity analyses, Bayesian summaries, checks added during peer review) |
| `code/rq1v2/` | Analysis scripts, numbered in run order |
| `code/cleaning/` | Cleaning scripts applied to the SWIMS export (for transparency; they need the raw export, which is not redistributed here) |
| `code/rq1/style.py` | Plot style shared by the figure scripts |

## Main scripts

| Script | Purpose |
|---|---|
| `12_models_v2.R` | Primary additive model (mgcv, Student-t, Matérn spatial smooth, survey and district random effects), repeated spatial block cross-validation, sensitivity refits |
| `13_postprocess_v2.py` | Score comparison, calibration and recalibration |
| `18_round3_models.R` | Random depth slope by survey, leave-one-survey-out and district-grouped cross-validation |
| `19_round3_other.py`, `20_round3_cv_compare.py` | Survey-stratified meta-analysis, cluster bootstrap, quantile regression, gradient boosting |
| `21_round3_bayes.py`, `21b`–`21e` | Bayesian hierarchical model in PyMC and prior sensitivity |
| `38_revision_analyses.py`, `39_within_district_test.py` | Within-unit and within-district heterogeneity, coverage, inverse-probability weighting, 10-survey meta-analysis |
| `52_reviewer_prep.py` to `57_coverage_check.py` | Checks added during peer review: analyses without the Banadir and Strategic Boreholes surveys, adjustment for static water level, survey-balanced weights, missing data, ratio of total dissolved solids to EC, Bayesian diagnostics, predictive coverage |
| `14_build_items_v2.py`, `23_round3_items.py`, `50_`, `51_`, `56_` | Figures and tables |

## Reproducing the results

Software used: R 4.6.1 with mgcv 1.9-4, jsonlite and parallel; Python 3.11 with pandas, numpy, scipy, statsmodels 0.15, scikit-learn 1.9, PyMC 5.28, ArviZ 0.23, geopandas and matplotlib.

Run the scripts from the repository root, for example:

```
Rscript code/rq1v2/12_models_v2.R
python code/rq1v2/13_postprocess_v2.py
Rscript code/rq1v2/18_round3_models.R
python code/rq1v2/19_round3_other.py
python code/rq1v2/52_reviewer_prep.py
Rscript code/rq1v2/53_reviewer_gam.R
python code/rq1v2/54_reviewer_checks.py
```

R scripts read the repository root from the environment variable `RQ1_ROOT` and default to the working directory. Cross-validation and Bayesian runs use fixed seeds but take from minutes to hours.

Not included: the raw SWIMS export, which contains names and telephone numbers of water-point operators; the digital elevation model, whose original provider was not recorded; daily CHIRPS rainfall files; and the national prediction grid, which depends on the elevation model. The national prediction maps (Figure S4) therefore cannot be rebuilt from this repository alone. These inputs are available from the original providers listed below, and the prepared grid is available from the author on request.

## Data sources

- Borehole records: Somalia Water Sources Information Management System, FAO Somalia Water and Land Information Management (SWALIM), https://www.faoswalim.org/
- Hydrogeology: British Geological Survey, Africa Groundwater Atlas, https://www.bgs.ac.uk/africagroundwateratlas/ (Open Government Licence, see `RQ1_data_package_v2/documentation/BGS_Atlas_licence_V1.2.txt`)
- Rainfall: Climate Hazards Group InfraRed Precipitation with Station data, version 2.0, https://www.chc.ucsb.edu/data/chirps
- Rivers: HydroRIVERS version 1.0, https://www.hydrosheds.org/products/hydrorivers
- Country boundaries: Natural Earth, https://www.naturalearthdata.com/ (public domain)

## Licence

Code is released under the MIT licence (`LICENSE`). The derived analytic dataset and result tables are released under the Creative Commons Attribution 4.0 licence (`DATA_LICENCE.md`), and users should also credit the original data providers listed above.

## Contact

Hamza Omar Ali, Department of Civil Engineering, SIMAD University, Mogadishu, Somalia.
