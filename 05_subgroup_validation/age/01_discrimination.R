# Run from any directory: Rscript path/to/age_auc.R
# Set-level AUC and five-year Harrell C for the fixed R = 0.125 validation scores.

prepare_age_discrimination <- function(dat, model_fields, horizon = 5) {
  time <- dat$follow_up_years
  event <- as.integer(time <= horizon & dat$event == 1L)
  followup <- ifelse(time > horizon, Inf, time)
  idx <- order(-followup, event)
  ordered_time <- followup[idx]
  lengths <- rle(ordered_time)$lengths
  ends <- cumsum(lengths)
  first <- ends - lengths
  group <- rep.int(seq_along(lengths), lengths)
  n_cases <- tabulate(group[event[idx] == 1L], length(lengths))
  stopifnot(is.infinite(ordered_time[1]), n_cases[1] == 0L, sum(n_cases) > 1L)
  bins <- vapply(model_fields, function(field) {
    score <- dat[[field]][idx]
    cases <- sort(unique(score[event[idx] == 1L]))
    2L * findInterval(score, cases) - as.integer(match(score, cases, nomatch = 0L) > 0L)
  }, integer(nrow(dat)))
  list(order = idx, bins = bins, n_bins = as.integer(apply(bins, 2, max) + 1L),
       first = first, first_event = ends - n_cases, end = ends,
       models = names(model_fields))
}

age_discrimination_draw <- function(prepared, counts) {
  out <- age_discrimination_cpp(prepared$bins, prepared$n_bins, prepared$first,
    prepared$first_event, prepared$end, as.integer(counts[prepared$order]))
  dimnames(out) <- list(prepared$models, c("AUC_5y", "C_index_5y"))
  out
}

# Direct original subgroup calculations for comparison, also used on one
# independently expanded individual resample to check frequency weighting.
age_discrimination_reference <- function(dat, model_fields, horizon = 5) {
  dat <- dat[order(dat$follow_up_years), ]
  t <- dat$follow_up_years
  o <- dat$event
  Surv <- survival::Surv
  weights <- pec::ipcw(Surv(t, o) ~ 1, data = data.frame(t, o),
    method = "marginal", times = horizon, subjectTimes = t, subjectTimesLag = 1)
  cases <- ifelse(t <= horizon & o == 1, 1 / weights$IPCW.subjectTimes, 0)
  controls <- ifelse(t > horizon, 1 / as.numeric(weights$IPCW.times), 0)
  y <- Surv(dat$follow_up_5y, dat$lung_cancer_5y)
  t(vapply(model_fields, function(field) {
    risks <- dat[[field]]
    i <- order(-risks)
    ends <- !duplicated(risks[i], fromLast = TRUE)
    tp <- c(0, cumsum(cases[i])[ends] / sum(cases))
    fp <- c(0, cumsum(controls[i])[ends] / sum(controls))
    c(AUC_5y = sum(diff(fp) * (head(tp, -1) + tail(tp, -1)) / 2),
      C_index_5y = unname(survival::concordancefit(y, risks, reverse = TRUE,
        timewt = "n", std.err = FALSE)$concordance))
  }, c(AUC_5y = 0, C_index_5y = 0)))
}

run_age_discrimination <- function(folder) {
  Rcpp::sourceCpp(file.path(folder, "age_discrimination.cpp"))
  evaluation <- dirname(folder)
  main <- readRDS(file.path(evaluation, "main_analysis_R0p125", "main_analysis_R0p125_results.rds"))
  data_file <- file.path(evaluation, "0924_risk_fusion_recal", "0.125risk_fusion_recal.rds")
  archive <- readRDS(file.path(evaluation, "main_analysis_R0p125", "subgroup_analysis_R0p125_results.rds"))
  hashes <- archive$metadata$config$input_md5
  expected_md5 <- hashes[basename(names(hashes)) == basename(data_file)]
  stopifnot(length(expected_md5) == 1L, unname(tools::md5sum(data_file)) == unname(expected_md5))
  dat <- as.data.frame(readRDS(data_file))
  model_fields <- main$metadata$model_fields[c("LEACH-LC", "LLPv3", "JPHC", "LLPincidence", "PLCOall2014", "OWL", "LCRS")]
  stopifnot(main$metadata$fraction == .125, main$metadata$horizon == 5,
    all(dat$split_group == "test"), !anyNA(dat$idcard), !anyDuplicated(dat$idcard))
  dat <- dat[c("age", "follow_up_years", "event", "follow_up_5y", "lung_cancer_5y", model_fields)]
  stopifnot(all(vapply(dat, function(x) all(is.finite(x)), logical(1))),
    all(dat$follow_up_years > 0), all(dat$event %in% c(0L, 1L)),
    all(dat$follow_up_5y == pmin(dat$follow_up_years, 5)),
    all(dat$lung_cancer_5y == (dat$event == 1L & dat$follow_up_years <= 5)))
  models <- names(model_fields)
  metrics <- c("AUC_5y", "C_index_5y")
  stratifiers <- list(ge50 = dat$age >= 50, ge40 = dat$age >= 40)
  n_boot <- 1000L
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(20261203L)
  seeds <- matrix(sample.int(.Machine$integer.max, length(stratifiers) * n_boot), nrow = n_boot,
    dimnames = list(NULL, names(stratifiers)))

  # Keep the whole-cohort row and its interval exactly as stored in the main RDS.
  overall <- main$results[main$results$Metric %in% metrics,
    c("Model", "Metric", "Estimate", "Lower_95", "Upper_95", "N", "Events_5y")]
  overall$Group <- "overall"
  overall$Valid_bootstrap <- main$metadata$bootstrap_repeats
  check <- age_discrimination_draw(prepare_age_discrimination(dat, model_fields), rep.int(1L, nrow(dat)))
  stopifnot(max(abs(check - main$point[unname(model_fields), metrics])) < 1e-10)

  summary_rows <- list(overall)
  pair_rows <- list()
  all_draws <- list()
  for (s in names(stratifiers)) {
    message("Discrimination: ", s)
    z <- dat[stratifiers[[s]], , drop = FALSE]
    n <- nrow(z)
    prepared <- prepare_age_discrimination(z, model_fields)
    point <- age_discrimination_draw(prepared, rep.int(1L, n))
    stopifnot(max(abs(point - age_discrimination_reference(z, model_fields))) < 1e-10)
    draws <- array(NA_real_, c(length(models), length(metrics), n_boot),
      dimnames = list(models, metrics, NULL))
    for (i in seq_len(n_boot)) {
      set.seed(seeds[i, s])
      index <- sample.int(n, n, replace = TRUE)
      draws[, , i] <- age_discrimination_draw(prepared, tabulate(index, n))
      if (i == 1L) {
        ref <- age_discrimination_reference(z[index, , drop = FALSE], model_fields)
        stopifnot(max(abs(ref - draws[, , i])) < 1e-10)
      }
    }
    stopifnot(all(is.finite(draws)))
    all_draws[[s]] <- draws
    for (metric in metrics) {
      a <- draws[, metric, ]
      ci <- t(apply(a, 1L, quantile, c(.025, .975), names = FALSE))
      summary_rows[[length(summary_rows) + 1L]] <- data.frame(Model = models, Metric = metric,
        Estimate = point[, metric], Lower_95 = ci[, 1], Upper_95 = ci[, 2],
        N = n, Events_5y = sum(z$lung_cancer_5y), Group = s, Valid_bootstrap = n_boot)
      diff_draws <- sweep(-a[-1L, , drop = FALSE], 2L, a[1L, ], "+")
      diff <- point[1L, metric] - point[-1L, metric]
      diff_ci <- t(apply(diff_draws, 1L, quantile, c(.025, .975), names = FALSE))
      se <- apply(diff_draws, 1L, sd)
      p <- 2 * pnorm(-abs(diff / se))
      pair_rows[[length(pair_rows) + 1L]] <- data.frame(Group = s, Metric = metric,
        Comparator = models[-1L], Difference = diff, Lower_95 = diff_ci[, 1],
        Upper_95 = diff_ci[, 2], Bootstrap_SE = se, P_Wald = p,
        P_Holm = p.adjust(p, method = "holm"), Valid_bootstrap = n_boot)
    }
  }
  cols <- c("Group", "Model", "Metric", "Estimate", "Lower_95", "Upper_95", "Valid_bootstrap", "N", "Events_5y")
  write.csv(do.call(rbind, summary_rows)[cols], file.path(folder, "age_discrimination.csv"), row.names = FALSE)
  write.csv(do.call(rbind, pair_rows), file.path(folder, "age_paired_discrimination.csv"), row.names = FALSE)
  saveRDS(list(seeds = seeds, draws = all_draws), file.path(folder, "age_discrimination_draws.rds"))
}

if (sys.nframe() == 0L) {
  path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  run_age_discrimination(dirname(normalizePath(path)))
}
