# 03  LEACH-LC and comparator recalibration

[Overview](../README.md) · [Previous · 02](../02_base_models/) · [Next · 04](../04_overall_validation/) · [Run guide](../RUNNING.md)

**Method B · Table B · Figure 1**

**Reference predictions.** [Create ten folds](01_reference_cross_fitting.R#L52-L73) and score each held-out fold using the other nine. Within smoking strata, the algorithm [selects peers](01_reference_cross_fitting.R#L74-L125) and [combines local predictions using inverse error weights](01_reference_cross_fitting.R#L168-L201). The output field `ELWF` contains the LEACH-LC prediction. [Stage 06](../06_peer_fraction/01_table_s5.Rmd) evaluates the peer fraction in this cohort.

**Validation predictions.** For each validation participant, [find peers](02_validation_prediction.R#L93-L145) in the full reference cohort and [combine model predictions](02_validation_prediction.R#L172-L220). The primary analysis uses a peer fraction of 0.125.

**Comparators.** [Fit the six recalibrations](03_recalibrate_comparators.R#L22-L42) using reference-cohort risk groups and a complementary log-log transformation. [Apply the fitted coefficients](03_recalibrate_comparators.R#L44-L55) to both cohorts. The fusion prediction stays unchanged.

## Analysis scripts

| Source | Purpose |
|:--|:--|
| [01_reference_cross_fitting.R](01_reference_cross_fitting.R) | Generate out-of-fold predictions in the reference cohort. |
| [02_validation_prediction.R](02_validation_prediction.R) | Predict risk for validation participants using the full reference cohort. |
| [03_recalibrate_comparators.R](03_recalibrate_comparators.R) | Fit six comparator recalibrations in the reference cohort and apply them to both cohorts. |
