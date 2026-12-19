# Running the study analyses

[Study overview](README.md) · [Source index](SOURCE_INDEX.csv)

## Prepare a working directory

Use Python 3.9 or later with the standard library. Run the commands below from the repository root. The first command checks the study files without writing anything. The second creates a separate directory and verifies each copy. Choose a new destination. On Windows, use a short path such as `D:/LC-work` for tools that limit path lengths.

```sh
python prepare_workspace.py
python prepare_workspace.py --output ../LEACH-LC-work
```

The numbered folders are for reading. Work in the restored tree because several scripts locate companion files by their original names, extract named notebook chunks or compare file hashes. The index records both paths. File verification checks the shared source files. It does not execute statistical analyses.

## Inputs and environment

- **Study records.** The analysis uses linked health records, existing input snapshots such as `data_final.rds` and `data7.rds`, JPHC predictions and fitted model objects including `sysdata.rda`. Access to these resources is required. Keep all individual records and generated outputs outside the public repository.
- **Local paths.** In the working copy, map `D:/STUDY/` and `C:/Users/USER/` to the study directories and local profile. The folder name `external_stage_parameters` denotes an external parameter source. Check local package and software paths. Cached analyses that check pre-publication notebook hashes require matching local originals.
- **Software.** The study used R 4.5.1, R Markdown, a C++ toolchain with OpenMP, Rcpp and RcppArmadillo. Packages include survival, pec, rms, data.table, dplyr, rsample, foreach, doSNOW and openxlsx. Model scoring uses local XGBoost and mexhaz resources. Some plots use separate StatsVisual graphics helpers. The economic model requires Windows, PowerShell and licensed TreeAge Pro Healthcare 2022.
- **Execution.** Use an isolated R library. Some scripts install or remove packages, overwrite results or start parallel workers. Review these calls and set worker counts for your machine. No individual-level data, model objects, simulation inputs or checkpoint files are supplied.

## Computational sequence

1. [Cohort](01_cohort/) → [base models and split](02_base_models/). Use the primary analytical cohort and the random split. For missing data, work from `data_preparation/missingness_20261216` and run the analysis before the plot.
2. [Reference cross-fitting](03_model_fusion/01_reference_cross_fitting.R) → [peer fraction](06_peer_fraction/01_table_s5.Rmd) → [validation scoring](03_model_fusion/02_validation_prediction.R) → [comparator recalibration](03_model_fusion/03_recalibrate_comparators.R). Use `leach/0924_risk_fusion_train` and `leach/0924_risk_fusion` as the two fusion working directories. The recalibration script reads both.
3. [Overall validation](04_overall_validation/) → [subgroups](05_subgroup_validation/). For a fresh calculation, set `recalculate` to `true` in the overall, subgroup and peer-fraction notebooks. Review resume settings and existing caches. The original bootstrap extension scripts require earlier draws and intermediate objects. They document how the stored results were obtained.
4. [Screening](07_screening/) uses both recalibrated cohorts. Save the screening results before drawing the overlap curves or preparing the trials. The Kaplan–Meier script takes four arguments in order, the project directory, data file, results file and figure name.
5. [Target trials](08_target_trials/) → [Yinzhou projection](09_yinzhou_projection/). See the input details below.
6. [Economic evaluation](10_cost_effectiveness/) uses the validation predictions, external stage parameters and TreeAge model files. The 2025 analysis reads previously estimated strategy means. The file map describes the full local dependency set, including inputs outside this repository.

## Trial and census inputs

With the restored working directory as the R working directory and authorised inputs in place, prepare the trial records as follows.

```r
library(data.table)
source("TTE_two_trials_no_lookback_20261113/prepare_data.R")
prepare_data("TTE_short_followup_common_20261113", ".")
```

Run `run_analysis.R` and `validate_analysis.R` in the common trial workflow before `run_full_target.R`. The full-target driver sources `prepare_target.R`. Run `prepare_figure.R` to export the absolute counts and linked bootstrap draws.

For district estimates, place `census_2020.csv` beside `project_tte.R`. The required columns are `age`, `men`, `women` and `total`, one row for each age from 18 through 90. The [source citation](09_yinzhou_projection/01_standardise_to_census.R#L1-L8) refers to the 2020 Yinzhou census yearbook, volume 1, table 1-04, pages 18–21. Run the point estimates, bootstrap and interval summary in that order.
