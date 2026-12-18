# 06  Sensitivity to the peer fraction

[Overview](../README.md) · [Previous · 05](../05_subgroup_validation/) · [Next · 07](../07_screening/) · [Run guide](../RUNNING.md)

**Table S5**

**Table S5.** Follow the [alignment of reference predictions](01_table_s5.Rmd#L27-L57), [risk grouping](01_table_s5.Rmd#L58-L75), [paired resampling](01_table_s5.Rmd#L122-L161) and [formatting of the estimates](01_table_s5.Rmd#L168-L191). The analysis compares 13 peer fractions. The table presents seven from 0.05 to 0.20. ICI is reported in units of 10⁻⁵.

This step uses out-of-fold predictions from [Stage 03](../03_model_fusion/01_reference_cross_fitting.R). The same resampled participants contribute to every fraction. Risk-group cut points are re-estimated within each draw.

The historical extension runs the reference checks, rank and Cox calculations, then assembles the two sets of draws. It also uses the age-analysis routines and previously saved results.

## Analysis scripts

| Source | Purpose |
|:--|:--|
| [01_table_s5.Rmd](01_table_s5.Rmd) | Compare peer fractions using out-of-fold predictions in the reference cohort. |

## Bootstrap routines and checks

| Source | Purpose |
|:--|:--|
| [01_check_reference.R](bootstrap/01_check_reference.R) | Check reference predictions and save the point estimates and first draw. |
| [02_rank_statistics.R](bootstrap/02_rank_statistics.R) | Calculate rank statistics and checkpoint repeated samples. |
| [03_cox_models.R](bootstrap/03_cox_models.R) | Calculate the Cox components for the same draws. |
| [04_assemble_draws.R](bootstrap/04_assemble_draws.R) | Join the rank and Cox results and export the extended estimates. |
| [rank_kernel.cpp](bootstrap/rank_kernel.cpp) | Compute rank-based statistics across fractions and risk groups. |
| [cox_kernel.cpp](bootstrap/cox_kernel.cpp) | Fit the Cox components using the shared age-analysis routines. |
