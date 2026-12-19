# Running the core analyses

[Overview](README.md) · [Source checksums](SOURCE_INDEX.csv)

## Inputs

Use a private working directory. The original analysis used R 4.5.1. Each cohort had 388,858 participants. Prepare two R data frames saved as `leach/train_data_new.rds` (reference) and `leach/test_data_new.rds` (validation) under the working directory.

| Fields | Expected content |
|:--|:--|
| `idcard`, `split_group` | A unique study key and the label `train` or `test`. The two cohorts must have disjoint keys. A pseudonymous key is sufficient. |
| `llpv3_5y`, `llpi_5y`, `plcoall2014_5y`, `owl_5y`, `jphc_5y`, `lcrs_5y` | Six five-year probabilities on the 0–1 scale. |
| `smoking_status` | Zero denotes never smoking. Nonzero values denote ever smoking. |
| `setup_time`, `fup_end` | Entry and end of follow-up as dates. |
| `follow_up_years`, `event` | Observed follow-up in years and a binary lung cancer indicator. |
| `follow_up_5y`, `lung_cancer_5y` | Follow-up truncated at five years and a binary indicator of diagnosis by that time. |

Install the packages imported by the scripts in an isolated R library. The fusion scripts load survival, foreach, doSNOW, progress, caret, dplyr, rsample, boot, metamisc and parallel. The validation notebook also uses pec, rms, openxlsx, knitr, rmarkdown and Pandoc.

## Set up local copies

The four files retain their study code and masked study paths. Start R in the repository root. The following optional setup creates a new working directory alongside the repository. It sets the paths and worker limits in local copies. It leaves the public sources and the model calculations unchanged.

```r
work <- file.path(normalizePath("..", winslash = "/"), "LEACH-LC-work")
stopifnot(!file.exists(work))
dir.create(work)
work <- normalizePath(work, winslash = "/", mustWork = TRUE)
ref <- file.path(work, "leach/0924_risk_fusion_train")
val <- file.path(work, "leach/0924_risk_fusion")
out <- file.path(work, "evaluation/main_analysis_R0p125")
for (d in c(ref, val, out)) dir.create(d, recursive = TRUE)

src <- c("01_personalised_fusion/01_reference_cross_fitting.R",
         "01_personalised_fusion/02_validation_prediction.R",
         "02_model_recalibration/recalibrate_comparators.R",
         "03_model_validation/main_analysis_R0p125.Rmd")
dest <- file.path(c(ref, val, work, out), basename(src))
for (i in seq_along(src)) {
  x <- readLines(src[i], encoding = "UTF-8", warn = FALSE)
  x <- gsub("D:/STUDY/LEACH_LC/validation/code", work, x, fixed = TRUE)
  x <- sub("^n_cores <- .*", "n_cores <- 2L", x)
  writeLines(enc2utf8(x), dest[i], useBytes = TRUE)
}
```

Place the two authorised input files in the new `leach/` directory. The original fusion scripts request up to 64 workers. The setup above limits them to two. Each worker can hold a copy of the input data.

## Execution order

Run the following commands from the same R session after setup. Each fusion script starts in its own output directory in a fresh R process. The scripts calculate 13 peer fractions, including the primary value of 0.125.

```r
run_script <- function(script) {
  old <- setwd(dirname(script))
  on.exit(setwd(old))
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c("--vanilla", shQuote(basename(script))))
  stopifnot(status == 0L)
}
run_script(dest[1])  # Out-of-fold reference predictions
run_script(dest[2])  # Held-out validation predictions
run_script(dest[3])  # Fit and apply comparator recalibrations
rmarkdown::render(dest[4], params = list(recalculate = TRUE,
                                        bootstrap_repeats = 1000L,
                                        workers = 2L))
```

## Outputs

The fusion scripts write participant-level predictions to the two fusion directories. Recalibration writes both cohorts under `evaluation/`. Keep these files private.

The notebook writes `main_analysis_R0p125_results.rds` and `main_analysis_R0p125_tables.xlsx` in `evaluation/main_analysis_R0p125/`. The paired bootstrap resamples validation participants with their predictions fixed. Each draw uses the same sampled participants for all seven models. The workbook contains point estimates, percentile intervals and paired discrimination comparisons.
