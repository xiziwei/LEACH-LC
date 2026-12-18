# 05  Subgroup performance and paired comparisons

[Overview](../README.md) · [Previous · 04](../04_overall_validation/) · [Next · 06](../06_peer_fraction/) · [Run guide](../RUNNING.md)

**Tables S3–S4**

**Tables S3–S4.** Start from the [overall results](../04_overall_validation/01_table_2.Rmd). The subgroup notebook defines the [sex and smoking groups](01_sex_and_smoking.Rmd#L50-L101), [calculates paired comparisons](01_sex_and_smoking.Rmd#L290-L361) and [exports the estimates](01_sex_and_smoking.Rmd#L497-L555). Table S3 summarises predictive performance. Table S4 reports differences in AUC and concordance, with Holm-adjusted P values.

**Age restrictions.** The analyses of people aged at least 40 and at least 50 years overlap. The [age driver](02_age_subgroups.R#L9-L14) runs discrimination, Cox fitting, calibration, verification and table assembly in sequence.

The files under `provenance/` document cache checks. Use the first notebook below for the reported subgroup analysis.

## Analysis scripts

| Source | Purpose |
|:--|:--|
| [01_sex_and_smoking.Rmd](01_sex_and_smoking.Rmd) | Evaluate performance by sex and smoking status and compare models within subgroups. |
| [02_age_subgroups.R](02_age_subgroups.R) | Run the five age-analysis steps in order. |

## Age analyses

| Source | Purpose |
|:--|:--|
| [01_discrimination.R](age/01_discrimination.R) | Calculate AUC and concordance for each age restriction. |
| [02_cox.R](age/02_cox.R) | Fit calibration models for the age analyses. |
| [03_calibration.R](age/03_calibration.R) | Estimate expected-to-observed ratios and calibration error. |
| [04_check_estimates.R](age/04_check_estimates.R) | Check the estimates against the reference implementations. |
| [05_assemble_tables.R](age/05_assemble_tables.R) | Combine age-specific draws and comparisons for Tables S3 and S4. |

## Age analysis kernels

| Source | Purpose |
|:--|:--|
| [discrimination.cpp](age/kernels/discrimination.cpp) | Compute discrimination statistics for repeated samples. |
| [cox.cpp](age/kernels/cox.cpp) | Fit weighted Cox models for repeated samples. |
| [expected_observed.cpp](age/kernels/expected_observed.cpp) | Compute expected-to-observed ratios for repeated samples. |

## Historical cache checks

| Source | Purpose |
|:--|:--|
| [check_subgroup_cache.R](provenance/check_subgroup_cache.R) | Inspect cached subgroup results using the original notebook metadata. |
| [earlier_subgroup_notebook.Rmd](provenance/earlier_subgroup_notebook.Rmd) | Supply the earlier 500-draw notebook for cache verification only. |
