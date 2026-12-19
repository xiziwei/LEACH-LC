# 09  Population impact in Yinzhou

[Overview](../README.md) · [Previous · 08](../08_target_trials/) · [Next · 10](../10_cost_effectiveness/) · [Run guide](../RUNNING.md)

**Method C · Population projections in Results**

**Target population.** The [census checks](01_standardise_to_census.R#L17-L20) cover 1,337,049 permanent residents aged 18–90 years in Yinzhou in 2020. The primary standardisation uses 14 age bands for each sex, from 18–24 to 85–90 years.

**Point estimates.** [Build policy-specific risks](01_standardise_to_census.R#L38-L52) from the main two-year trial model. [Apply the census counts](01_standardise_to_census.R#L54-L87) to each stratum’s eligibility proportion and mean policy risk. The projections assume full adherence in the first year and transportability within each stratum.

**Intervals.** The [paired bootstrap](02_paired_bootstrap.R#L89-L139) uses the trial seeds for both policies. [Check all 1,000 pairs and summarise the draws](03_summarise_intervals.R#L47-L95). Read `standardised_estimates_1000.csv` for district estimates and 95% intervals. These estimates describe first-year CT recipients and two-year diagnoses.

## Analysis scripts

| Source | Purpose |
|:--|:--|
| [01_standardise_to_census.R](01_standardise_to_census.R) | Apply age- and sex-specific eligibility and policy risks to census counts. |
| [02_paired_bootstrap.R](02_paired_bootstrap.R) | Repeat the standardisation for each of 1,000 paired draws. |
| [03_summarise_intervals.R](03_summarise_intervals.R) | Check trial totals and export the district estimates and percentile intervals. |
