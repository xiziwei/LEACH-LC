# 10  Exploratory cost-effectiveness analysis

[Overview](../README.md) · [Previous · 09](../09_yinzhou_projection/) · [Run guide](../RUNNING.md)

**Method D · Table S9 · Figure S5**

**Method D.** [The TreeAge runner](01_run_treeage.ps1#L1-L26) coordinates the numbered model steps. Its baseline cohort contains 387,931 validation participants aged 18 to under 85 years. The full candidate catalogue and the 135 strategies retained for reporting have different scopes.

**Table S9.** [Revalue costs](02_revalue_costs.py#L14-L24) using the previously estimated strategy means. The input named `TableS12_all135_strategies.csv` reflects earlier table numbering. The [reporting script](04_table_s9.py) compares each strategy with no screening. The [screening metrics](03_screening_metrics.R#L13-L30) describe selected thresholds.

**Figure S5.** Use the [2025 frontier and net benefit plot](05_figure_s5.R). The historical source name includes “Figure7”. The earlier frontier under `treeage/` belongs to the simulation workflow.

## Analysis scripts

| Source | Purpose |
|:--|:--|
| [01_run_treeage.ps1](01_run_treeage.ps1) | Coordinate the TreeAge preparation, simulation and verification steps. |
| [02_revalue_costs.py](02_revalue_costs.py) | Revalue the existing mean costs in 2025 US dollars and rank strategies. |
| [03_screening_metrics.R](03_screening_metrics.R) | Summarise eligibility and case coverage for the economic comparisons. |
| [04_table_s9.py](04_table_s9.py) | Build the economic table from the stored strategy results. |
| [05_figure_s5.R](05_figure_s5.R) | Plot the efficiency frontier and net monetary benefit. |

## TreeAge model steps

| Source | Purpose |
|:--|:--|
| [01_prepare_fullage_inputs.R](treeage/01_prepare_fullage_inputs.R) | Prepare profiles and calibration inputs. |
| [02_define_strategy_catalog.R](treeage/02_define_strategy_catalog.R) | Define the candidate screening strategies. |
| [03_derive_occult_exit.R](treeage/03_derive_occult_exit.R) | Estimate exit from the preclinical state. |
| [04_build_stage_model.R](treeage/04_build_stage_model.R) | Build the stage model and input tables. |
| [05a_calibrate_model.R](treeage/05a_calibrate_model.R) | Calibrate the model with the native engine. |
| [05b_refine_cif_calibration.R](treeage/05b_refine_cif_calibration.R) | Refine calibration of cumulative incidence. |
| [06a_stop_at_age_85.R](treeage/06a_stop_at_age_85.R) | Implement the simulation stopping age. |
| [06b_profile_entry.R](treeage/06b_profile_entry.R) | Set the entry profile for the simulation. |
| [06c_native_bank.R](treeage/06c_native_bank.R) | Prepare the native profile bank. |
| [07_run_first_order.ps1](treeage/07_run_first_order.ps1) | Run first-order microsimulation in TreeAge. |
| [08a_summarise_results.R](treeage/08a_summarise_results.R) | Summarise the simulation outputs. |
| [08b_plot_frontier.R](treeage/08b_plot_frontier.R) | Draw the earlier frontier used for model checks. |

## Technical support and provenance

| Source | Purpose |
|:--|:--|
| [audit_native_stage_outputs.R](support/audit_native_stage_outputs.R) | Check native stage reports. |
| [audit_native_vectors.R](support/audit_native_vectors.R) | Compare first-order output vectors. |
| [audit_stage_model.R](support/audit_stage_model.R) | Check the stage model and one-cycle results. |
| [legacy_build_treeage_model.R](support/legacy_build_treeage_model.R) | Retain the earlier model builder for provenance. |
| [legacy_treeage_cohort_batch.ps1](support/legacy_treeage_cohort_batch.ps1) | Retain the earlier batch runner for provenance. |
| [reference_filter.R](support/reference_filter.R) | Retain the cohort filter used by the economic workflow. |
| [treeage_stage_cohort_batch.ps1](support/treeage_stage_cohort_batch.ps1) | Run the native cohort batch. |
| [treeage_stage_verified_cohort_batch.ps1](support/treeage_stage_verified_cohort_batch.ps1) | Run the verified native cohort batch. |
| [treeage_verified_io.ps1](support/treeage_verified_io.ps1) | Verify model inputs and output paths. |
| [file_map.csv](support/file_map.csv) | Map study inputs and scripts to paths used by the original TreeAge runner. |
