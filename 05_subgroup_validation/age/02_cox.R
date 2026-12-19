# Run with Rscript from any working directory. Uses frequency-compressed
# participant resampling and Efron ties, including copies of each tied event.
args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE))))
source_data <- file.path(dirname(here), "0924_risk_fusion_recal", "0.125risk_fusion_recal.rds")
main_file <- file.path(dirname(here), "main_analysis_R0p125", "main_analysis_R0p125_results.rds")
main <- readRDS(main_file)
subgroup <- readRDS(file.path(dirname(main_file), "subgroup_analysis_R0p125_results.rds"))
fingerprint <- subgroup$metadata$config$input_md5
stopifnot(unname(tools::md5sum(source_data)) ==
            unname(fingerprint[basename(names(fingerprint)) == basename(source_data)]))
d <- as.data.frame(readRDS(source_data))
fields <- main$metadata$model_fields
stopifnot(nrow(d) == main$data_summary$N, all(d$split_group == "test"),
          !anyNA(d$idcard), !anyDuplicated(d$idcard), !anyNA(d$age),
          all(d$follow_up_5y == pmin(d$follow_up_years, 5)),
          all(d$lung_cancer_5y == (d$event == 1 & d$follow_up_years <= 5)))
d <- d[c("age", "follow_up_5y", "lung_cancer_5y", fields)]
Rcpp::sourceCpp(file.path(here, "age_cox.cpp"))
threads <- as.integer(Sys.getenv("AGE_COX_THREADS", "12"))
stopifnot(is.finite(threads), threads >= 1)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261203)
seeds <- matrix(sample.int(.Machine$integer.max, 2000L), nrow = 1000L)
groups <- c(ge50 = 50, ge40 = 40)
draw_list <- point_list <- list()

for (s in seq_along(groups)) {
  group <- names(groups)[s]
  z <- d[d$age >= groups[s], ]
  risk <- as.matrix(z[unname(fields)])
  lp <- matrix(log(-log1p(-pmin(pmax(as.numeric(risk), 1e-8), 1-1e-8))), ncol = length(fields))
  ord <- apply(lp, 2L, order)
  event <- as.integer(z$lung_cancer_5y)
  time <- findInterval(z$follow_up_5y, sort(unique(z$follow_up_5y[event == 1L])))
  n <- nrow(z)
  start <- cbind(rep(1, length(fields)), rep(1, length(fields)), rep(0, length(fields)))
  run <- function(freq) age_cox_batch(risk, lp, ord, time, event, freq, start, threads)
  point <- run(matrix(1L, n, 1L))
  stopifnot(all(is.finite(point)))
  start <- point[, 3:5, drop = FALSE]
  raw <- array(NA_real_, c(length(fields), 2L, nrow(seeds)),
               dimnames = list(names(fields), c("Calibration_slope", "ICI"), NULL))
  point_list[[group]] <- point[, 1:2, drop = FALSE]
  dimnames(point_list[[group]]) <- dimnames(raw)[1:2]
  message(group, ": full-data point estimates ", paste(signif(point[1L, 1:2], 7L), collapse = ", "))
  block <- 16L
  for (first in seq.int(1L, nrow(seeds), by = block)) {
    batch <- first:min(nrow(seeds), first + block - 1L)
    freq <- vapply(batch, function(b) {
      set.seed(seeds[b, s])
      tabulate(sample.int(n, n, replace = TRUE), nbins = n)
    }, integer(n))
    estimates <- run(freq)
    stopifnot(all(is.finite(estimates[, 1:2])))
    for (metric in 1:2) raw[, metric, batch] <- estimates[, metric]
    if (first == 1L || max(batch) %% 160L == 0L || max(batch) == nrow(seeds))
      message(group, ": ", max(batch), "/", nrow(seeds), " ", format(Sys.time(), "%H:%M:%S"))
  }
  draw_list[[group]] <- raw
}
saveRDS(list(point = point_list, draws = draw_list, seeds = seeds),
        file.path(here, "age_cox_draws.rds"))
out <- do.call(rbind, lapply(names(groups), function(group) {
  do.call(rbind, lapply(dimnames(draw_list[[group]])[[2]], function(metric) {
    boot <- draw_list[[group]][, metric, ]
    ci <- t(apply(boot, 1, quantile, probs = c(.025, .975), names = FALSE))
    data.frame(Group = group, Model = names(fields), Metric = metric,
               Estimate = point_list[[group]][, metric], Lower_95 = ci[, 1],
               Upper_95 = ci[, 2], Valid_bootstrap = rowSums(is.finite(boot)), row.names = NULL)
  }))
}))
write.csv(out, file.path(here, "age_cox.csv"), row.names = FALSE)
