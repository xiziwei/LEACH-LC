# LEACH-LC

Core code for five-year lung cancer risk prediction in the PRECISELY cohort in Yinzhou, China.

The analysis starts with two independent cohorts and six previously calculated risk scores. It generates individual LEACH-LC predictions and compares them with six models recalibrated in the reference cohort.

## Three components

| Component | Code | What to look for |
|:--|:--|:--|
| **01 · Personalised model fusion** | [Reference cross-fitting](01_personalised_fusion/01_reference_cross_fitting.R) · [Validation predictions](01_personalised_fusion/02_validation_prediction.R) | Ten-fold cross-fitting, smoking strata, peer selection and individual model weights. |
| **02 · Model recalibration** | [Recalibrate the six comparators](02_model_recalibration/recalibrate_comparators.R) | Fit each comparator in the reference cohort and apply the fitted coefficients to both cohorts. |
| **03 · Model validation** | [Overall performance and paired comparisons](03_model_validation/main_analysis_R0p125.Rmd) | Reproduce the main analysis for Table 2 using fixed predictions and 1,000 paired bootstrap samples. |

### How the models differ

LEACH-LC selects peers within smoking strata and adjusts the base predictions to local risk. The [weighting step](01_personalised_fusion/02_validation_prediction.R#L172-L220) combines the adjusted predictions. The combined score is stored in `ELWF`. The primary peer fraction is 0.125.

For each comparator, the [recalibration step](02_model_recalibration/recalibrate_comparators.R#L22-L55) estimates a single relationship between predicted and observed risk on the complementary log-log scale. It leaves the LEACH-LC score unchanged.

The [validation notebook](03_model_validation/main_analysis_R0p125.Rmd#L95-L226) evaluates five-year AUC, Harrell’s C-index, the expected-to-observed ratio, calibration slope and integrated calibration index. It compares discrimination using paired differences and Holm-adjusted P values.

## Getting started

See the [run guide](RUNNING.md) for inputs, software and execution order. The [source index](SOURCE_INDEX.csv) gives the SHA-256 checksum of each analysis file.

The public code starts from prepared scores. Participant records and individual predictions are excluded.
