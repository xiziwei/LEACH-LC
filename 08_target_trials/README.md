# 08  Target trial emulation

[Overview](../README.md) · [Previous · 07](../07_screening/) · [Next · 09](../09_yinzhou_projection/) · [Run guide](../RUNNING.md)

**Method C · Table S8 · Figure 7**

**Method C.** [Read eligibility and CT records](01_prepare_trials.R#L1-L22) from validation inputs. Fit the common models and check them against the reference calculations. The fitting sample contains 388,742 participants. The [full target](04_prepare_target.R) includes another 116 participants with zero eligible trial follow-up, giving 388,858 people.

**Table S8 and Figure 7.** Compare first-year CT with no first-year CT. [Predict outcomes under each policy](05_estimate_policy_effects.R#L31-L66) and [resample participants](05_estimate_policy_effects.R#L76-L105) in paired draws. The primary endpoint is lung cancer diagnosis within two years. The three-year and time-varying analyses use the same pairing. The five-year control provides point estimates only.

[Prepare the counts](06_prepare_figure_7.R#L22-L48) before [plotting the contrasts](07_plot_figure_7.R#L26-L33) or running [Stage 09](../09_yinzhou_projection/01_standardise_to_census.R). Use `--v0.9` for the manuscript display. The two sets of helper files preserve the paths expected by the fitting and target scripts.

## Analysis scripts

| Source | Purpose |
|:--|:--|
| [01_prepare_trials.R](01_prepare_trials.R) | Define treatment, outcomes and eligibility using validation records. |
| [02_fit_trials.R](02_fit_trials.R) | Fit the common short-term models and save the fitting sample. |
| [03_validate_fits.R](03_validate_fits.R) | Compare the fast fitting routines with independent calculations. |
| [04_prepare_target.R](04_prepare_target.R) | Assemble the full validation target population for standardisation. |
| [05_estimate_policy_effects.R](05_estimate_policy_effects.R) | Project risks under each strategy and generate paired uncertainty estimates. |
| [06_prepare_figure_7.R](06_prepare_figure_7.R) | Calculate absolute case counts, intervals and paired draws. |
| [07_plot_figure_7.R](07_plot_figure_7.R) | Plot trial estimates and policy contrasts with paired tests. |

## Diagnostics

| Source | Purpose |
|:--|:--|
| [audit_warnings.R](diagnostics/audit_warnings.R) | Review warnings from resampled model fits. |
| [export_support.R](diagnostics/export_support.R) | Summarise weights and observed follow-up. |

## Fitting routines

| Source | Purpose |
|:--|:--|
| [ccw_weights.R](fitting/ccw_weights.R) | Construct clone–censor–weight analysis weights. |
| [shared_methods.R](fitting/shared_methods.R) | Define common model and prediction functions. |
| [fast_methods.R](fitting/fast_methods.R) | Call fast fitting and prediction routines from R. |
| [fast_cox.cpp](fitting/fast_cox.cpp) | Fit weighted cause-specific models in C++. |

## Full-target routines

| Source | Purpose |
|:--|:--|
| [ccw_weights.R](target/ccw_weights.R) | Supply the same weights for the full-target analysis. |
| [shared_methods.R](target/shared_methods.R) | Supply the common methods to the full-target analysis. |
| [fast_methods.R](target/fast_methods.R) | Supply the R interface to the full-target analysis. |
| [fast_cox.cpp](target/fast_cox.cpp) | Supply the same C++ implementation to the full-target analysis. |
