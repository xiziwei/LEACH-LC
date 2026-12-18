# 04  Overall predictive performance

[Overview](../README.md) · [Previous · 03](../03_model_fusion/) · [Next · 05](../05_subgroup_validation/) · [Run guide](../RUNNING.md)

**Table 2 · Figures 3–4**

**Table 2.** Follow the [input checks](01_table_2.Rmd#L52-L94), [metric definitions](01_table_2.Rmd#L95-L152), [paired bootstrap](01_table_2.Rmd#L153-L226) and [table export](01_table_2.Rmd#L227-L279). The analysis compares LEACH-LC with six recalibrated models using fixed validation predictions and 1,000 paired replicates.

**Figures 3–4.** Calculate [ROC coordinates](02_figure_3_roc.Rmd#L59-L111) before applying the [Holm-adjusted export](03_figure_3_holm.R). The calibration figure uses [ten groups of predicted risk](04_figure_4_calibration.Rmd#L67-L116).

**Stored results.** The bootstrap helpers document the original extension from 500 to 1,000 draws. They depend on saved draws and the age-analysis kernels in [Stage 05](../05_subgroup_validation/02_age_subgroups.R). A fresh notebook calculation follows the first script below.

## Analysis scripts

| Source | Purpose |
|:--|:--|
| [01_table_2.Rmd](01_table_2.Rmd) | Evaluate discrimination and calibration with fixed validation predictions. |
| [02_figure_3_roc.Rmd](02_figure_3_roc.Rmd) | Compute ROC coordinates and plot the five-year curves. |
| [03_figure_3_holm.R](03_figure_3_holm.R) | Export the ROC comparison using Holm-adjusted P values. |
| [04_figure_4_calibration.Rmd](04_figure_4_calibration.Rmd) | Compare mean predictions with observed five-year risk in ten groups. |

## Bootstrap routines and checks

| Source | Purpose |
|:--|:--|
| [check_results.R](bootstrap/check_results.R) | Check the stored main results and bootstrap dimensions. |
| [extend_draws.R](bootstrap/extend_draws.R) | Extend the initial paired resamples using the same validation predictions. |
| [expected_observed.cpp](bootstrap/expected_observed.cpp) | Compute expected-to-observed ratios for the extra draws. |
| [assemble_draws.R](bootstrap/assemble_draws.R) | Check overlapping results and combine the two batches. |
