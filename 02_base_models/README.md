# 02  Base models and cohort split

[Overview](../README.md) · [Previous · 01](../01_cohort/) · [Next · 03](../03_model_fusion/) · [Run guide](../RUNNING.md)

**Table 1 · Tables S1–S2**

**Tables S1–S2.** [JPHC](01_jphc.R) uses an earlier input. The other models are [PLCOall2014](02_base_model_scores.R#L10), [LLPi](02_base_model_scores.R#L199), [LLPv3](02_base_model_scores.R#L217), [OWL](02_base_model_scores.R#L320) and [LCRS](02_base_model_scores.R#L369). The [final join](02_base_model_scores.R#L795-L820) links their predictions to the analytical cohort by participant key.

**LCRS predictor definition.** The study used recorded COPD as the proxy for a history of emphysema or chronic bronchitis. The [extraction rule](../01_cohort/01_assemble_baseline.R#L278-L300) uses COPD text or ICD-10 prefix J44. The [cohort script](../01_cohort/02_define_cohort.R) checks the selected date against baseline. Both the [ever-smoker equation](02_base_model_scores.R#L394) and [never-smoker equation](02_base_model_scores.R#L429) use `data$copd`. OWL uses separate indicators.

**Table 1.** The [horizon conversion](03_five_year_risk_and_split.R#L11-L23) expresses the JPHC, PLCOall2014 and LLPi risks on a five-year scale. The [random split](03_five_year_risk_and_split.R#L37-L48) uses seed 20260608. The [table script](04_table_1.R) reads the two saved cohorts.

## Analysis scripts

| Source | Purpose |
|:--|:--|
| [01_jphc.R](01_jphc.R) | Calculate the JPHC score from the earlier model input. |
| [02_base_model_scores.R](02_base_model_scores.R) | Score five models and join all six predictions to the final cohort. |
| [03_five_year_risk_and_split.R](03_five_year_risk_and_split.R) | Harmonise prediction horizons and split the cohort at random. |
| [04_table_1.R](04_table_1.R) | Summarise the reference and validation cohorts and check the source records. |
