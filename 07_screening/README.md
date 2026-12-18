# 07  Screening eligibility and reclassification

[Overview](../README.md) · [Previous · 06](../06_peer_fraction/) · [Next · 08](../08_target_trials/) · [Run guide](../RUNNING.md)

**Tables S6–S7 · Figures 5–6 and S4**

**Tables S6–S7.** [Define guideline eligibility](01_thresholds_and_screening.Rmd#L55-L71) using the available variables. The respiratory diagnosis criterion accepts emphysema, chronic bronchitis or COPD. [Select the threshold](01_thresholds_and_screening.Rmd#L274-L310) in the reference cohort, carry it forward unchanged and [bootstrap the validation comparisons](01_thresholds_and_screening.Rmd#L386-L456).

LEACH-LCS uses the NNS-matched threshold. The notebook also calculates a capacity-matched threshold. [Stage 08](../08_target_trials/01_prepare_trials.R#L14) reads the NNS-matched result for the target trials.

**Figures.** [Figure 5](02_figure_5_screening.R) shows screening performance and eligibility. [Figure 6](03_figure_6_overlap.R) compares the four groups defined by the overlap of the two policies. [Figure S4](01_thresholds_and_screening.Rmd#L754) shows predicted risk by guideline eligibility.

## Analysis scripts

| Source | Purpose |
|:--|:--|
| [01_thresholds_and_screening.Rmd](01_thresholds_and_screening.Rmd) | Derive reference thresholds, evaluate eligibility and plot risk distributions. |
| [02_figure_5_screening.R](02_figure_5_screening.R) | Plot screening performance and eligibility at the selected threshold. |
| [03_figure_6_overlap.R](03_figure_6_overlap.R) | Compare time to diagnosis in the four eligibility groups. |
