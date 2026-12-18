# 01  Cohort definition and missing data

[Overview](../README.md) · [Next · 02](../02_base_models/) · [Run guide](../RUNNING.md)

**Method A · Figures 2, S1–S3**

Start with the [diagnosis extraction](01_assemble_baseline.R#L278-L311). The source builds `baseline.rds` and `ct_final.rds`. It orders character dates before date conversion. Changing the sort order of unpadded dates can change which record is selected.

[Apply entry and eligibility rules](02_define_cohort.R#L97-L156), then [encode predictors](02_define_cohort.R#L158-L244). The primary cohort is saved as [data7_new.rds](02_define_cohort.R#L315). The later calendar split is a separate analysis. The random split used for this study is in [Stage 02](../02_base_models/03_five_year_risk_and_split.R#L37-L48).

**Figures S2–S3.** The [missing-data analysis](03_analyse_missingness.R#L19-L39) reconstructs the filters from baseline records. Run it before the plotting script. The study flow and design diagrams were prepared separately.

## Analysis scripts

| Source | Purpose |
|:--|:--|
| [01_assemble_baseline.R](01_assemble_baseline.R) | Link clinical records, extract diagnoses and assemble baseline and CT records. |
| [02_define_cohort.R](02_define_cohort.R) | Apply entry, follow-up and exclusion rules and code predictors. |
| [03_analyse_missingness.R](03_analyse_missingness.R) | Reconstruct exclusions and summarise missing values and baseline differences. |
| [04_plot_missingness.R](04_plot_missingness.R) | Plot missingness and standardised differences at cohort entry. |
