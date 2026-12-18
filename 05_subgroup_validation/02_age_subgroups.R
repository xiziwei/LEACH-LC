# Reproduce the numeric results for the two age extensions of Tables S3 and S4.
# Run from any directory: Rscript path/to/run_age_subgroups.R
# Requires the original R=0.125 data and analysis files, Rcpp with a working
# C++ compiler, survival, pec, rms, and jsonlite. The workbook uses the JSON
# produced by the assembly step. All exports contain aggregate results only.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", file_arg)))
runner <- file.path(R.home("bin"), "Rscript")
steps <- c("age_auc.R", "run_age_cox.R", "age_calibration.R",
           "check_age_points.R", "assemble_age_results.R")
for (script in steps) {
  status <- system2(runner, c("--vanilla", shQuote(file.path(here, script))))
  if (status != 0L) stop("Age subgroup analysis failed at ", script, call. = FALSE)
}
