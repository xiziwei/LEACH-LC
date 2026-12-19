# Independent reference calculations using the existing supplementary-table method.
# Rscript evaluation/subgroup_age_20261203/check_age_points.R
library(survival)

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
output_dir <- dirname(normalizePath(sub("^--file=", "", file_arg)))
evaluation_dir <- dirname(output_dir)
main_dir <- file.path(evaluation_dir, "main_analysis_R0p125")
source_rmd <- file.path(main_dir, "subgroup_analysis_R0p125.Rmd")
main <- readRDS(file.path(main_dir, "main_analysis_R0p125_results.rds"))
data_file <- file.path(evaluation_dir, "0924_risk_fusion_recal", "0.125risk_fusion_recal.rds")
d <- as.data.frame(readRDS(data_file))
model_labels <- c("LEACH-LC", "LLPv3", "JPHC", "LLPincidence", "PLCOall2014", "OWL", "LCRS")
models <- unname(main$metadata$model_fields[model_labels])
metrics <- c("AUC_5y", "C_index_5y", "E_O", "Calibration_slope", "ICI")
horizon <- 5
outcomes <- c("follow_up_years", "event", "follow_up_5y", "lung_cancer_5y")
stopifnot(main$metadata$fraction == 0.125, main$metadata$horizon == horizon,
          nrow(d) == 388858L, all(d$split_group == "test"), !anyNA(d$idcard),
          !anyDuplicated(d$idcard), !anyNA(d$age), !anyNA(models))
d <- d[c("age", outcomes, models)]
stopifnot(all(is.finite(as.matrix(d))), all(d$follow_up_5y == pmin(d$follow_up_years, horizon)),
          all(d$lung_cancer_5y == (d$event == 1 & d$follow_up_years <= horizon)))

lines <- readLines(source_rmd, encoding = "UTF-8", warn = FALSE)
start <- which(lines == "```{r metric-functions}")
stopifnot(length(start) == 1L)
end <- which(seq_along(lines) > start & lines == "```")[1]
stopifnot(!is.na(end))
eval(parse(text = lines[(start + 1L):(end - 1L)], encoding = "UTF-8"))

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
seed <- 20261203L
set.seed(seed)
seeds <- matrix(sample.int(.Machine$integer.max, 2000L), nrow = 1000L)
ages <- c(ge50 = 50, ge40 = 40)
results <- list()
for (s in seq_along(ages)) {
  group <- names(ages)[s]
  z <- d[d$age >= ages[s], c(outcomes, models)]
  n <- nrow(z)
  for (sample_name in c("point", "bootstrap_1")) {
    is_point <- sample_name == "point"
    set.seed(if (is_point) seed + 1000L + s else seeds[1L, s])
    index <- if (is_point) seq_len(n) else sample.int(n, n, replace = TRUE)
    tie_key <- sample.int(n)
    message(sprintf("Reference evaluation: %s, %s", group, sample_name))
    ref <- evaluate_all(z[index, ], tie_key)
    if (nzchar(ref$error) || any(!is.finite(ref$metrics))) stop(ref$error)
    if (length(ref$warnings)) message(paste(ref$warnings, collapse = "\n"))
    tab <- as.data.frame(as.table(ref$metrics), stringsAsFactors = FALSE)
    names(tab) <- c("field", "metric", "value")
    tab$model <- model_labels[match(tab$field, models)]
    tab$group <- group
    tab$sample <- sample_name
    tab$n <- n
    tab$events_5y <- sum(z$lung_cancer_5y[index])
    results[[length(results) + 1L]] <- tab[c("group", "sample", "model", "field", "metric",
                                             "value", "n", "events_5y")]
  }
}
out <- do.call(rbind, results)
stopifnot(nrow(out) == 140L, !anyDuplicated(out[c("group", "sample", "model", "metric")]))
write.csv(out, file.path(output_dir, "age_points_reference_QA.csv"), row.names = FALSE)
