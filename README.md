# LEACH-LC

**Five-year lung cancer risk prediction and screening in Yinzhou, China**

LEACH-LC combines six risk models using outcomes among similar members of a local reference cohort. LEACH-LCS uses the resulting risk to select people for screening at a threshold matched to the guideline’s number needed to screen (NNS).

The PRECISELY study population was divided equally into a reference cohort and a validation cohort of 388,858 participants each. The primary peer fraction was 0.125.

## Find an analysis

Open a stage for a guide to the code, or follow a link in the last column directly to a script.

| Stage | Study section | First scripts to read |
|:--|:--|:--|
| [01 Cohort definition and missing data](01_cohort/) | Method A · Figures 2, S1–S3 | [Cohort criteria](01_cohort/02_define_cohort.R) · [Missing data](01_cohort/03_analyse_missingness.R) |
| [02 Base models and cohort split](02_base_models/) | Table 1 · Tables S1–S2 | [Scores](02_base_models/02_base_model_scores.R) · [Split](02_base_models/03_five_year_risk_and_split.R) · [Table 1](02_base_models/04_table_1.R) |
| [03 LEACH-LC and comparator recalibration](03_model_fusion/) | Method B · Table B · Figure 1 | [Cross-fitting](03_model_fusion/01_reference_cross_fitting.R) · [Prediction](03_model_fusion/02_validation_prediction.R) · [Recalibration](03_model_fusion/03_recalibrate_comparators.R) |
| [04 Overall predictive performance](04_overall_validation/) | Table 2 · Figures 3–4 | [Table 2](04_overall_validation/01_table_2.Rmd) · [ROC](04_overall_validation/02_figure_3_roc.Rmd) · [Calibration](04_overall_validation/04_figure_4_calibration.Rmd) |
| [05 Subgroup performance and paired comparisons](05_subgroup_validation/) | Tables S3–S4 | [Sex and smoking](05_subgroup_validation/01_sex_and_smoking.Rmd) · [Age](05_subgroup_validation/02_age_subgroups.R) |
| [06 Sensitivity to the peer fraction](06_peer_fraction/) | Table S5 | [Reference analysis](06_peer_fraction/01_table_s5.Rmd) |
| [07 Screening eligibility and reclassification](07_screening/) | Tables S6–S7 · Figures 5–6 and S4 | [Thresholds](07_screening/01_thresholds_and_screening.Rmd) · [Screening](07_screening/02_figure_5_screening.R) · [Overlap](07_screening/03_figure_6_overlap.R) |
| [08 Target trial emulation](08_target_trials/) | Method C · Table S8 · Figure 7 | [Policy effects](08_target_trials/05_estimate_policy_effects.R) · [Case counts](08_target_trials/06_prepare_figure_7.R) · [Figure 7](08_target_trials/07_plot_figure_7.R) |
| [09 Population impact in Yinzhou](09_yinzhou_projection/) | Method C · Population projections in Results | [Census weights](09_yinzhou_projection/01_standardise_to_census.R) · [Bootstrap](09_yinzhou_projection/02_paired_bootstrap.R) · [Intervals](09_yinzhou_projection/03_summarise_intervals.R) |
| [10 Exploratory cost-effectiveness analysis](10_cost_effectiveness/) | Method D · Table S9 · Figure S5 | [Simulation](10_cost_effectiveness/01_run_treeage.ps1) · [Table S9](10_cost_effectiveness/04_table_s9.py) · [Figure S5](10_cost_effectiveness/05_figure_s5.R) |

## Reading and running the code

The folders follow the manuscript. The peer fraction is examined in Stage 06 using the **reference cohort**. For the computational sequence, see the [run guide](RUNNING.md). Figures 1, 2 and S1 are diagrams. The linked scripts describe the underlying methods and cohort selection.

The [source index](SOURCE_INDEX.csv) maps each file to its original working path and SHA-256 checksum. The [workspace utility](prepare_workspace.py) verifies all 87 study scripts and the TreeAge file map, and can copy them into the directory structure expected by the scripts.

```sh
python prepare_workspace.py
python prepare_workspace.py --output ../LEACH-LC-work
```

## Data availability

The repository contains analytical code and documentation. Participant records, identifiers, individual predictions, fitted model objects and bootstrap caches are excluded. Reproducing the analyses requires access to the study inputs and software described in the [run guide](RUNNING.md).
