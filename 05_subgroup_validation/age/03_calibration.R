# Five-year expected-to-observed ratios and calibration by risk quintile.
# Run directly for both age groups, or source and call age_calibration().

calibration_quintiles <- function(dat, model_fields, tie_key) {
  n <- nrow(dat)
  sizes <- rep(n %/% 5L, 5L) + as.integer(seq_len(5L) <= n %% 5L)
  details <- lapply(seq_along(model_fields), function(j) {
    risk <- dat[[model_fields[j]]]
    group <- integer(n)
    group[order(risk, tie_key, method = "radix")] <- rep(seq_len(5L), sizes)
    z <- data.frame(time = dat$follow_up_5y, event = dat$lung_cancer_5y,
                    group = factor(group, levels = seq_len(5L)))
    km <- summary(survival::survfit(survival::Surv(time, event) ~ group,
                  data = z, conf.type = "log-log", conf.int = 0.95), times = 5)
    stopifnot(length(km$n.risk) == 5L, all(km$n.risk > 0))
    data.frame(Model = names(model_fields)[j], Field = unname(model_fields[j]),
               Group = seq_len(5L), N = sizes,
               Events_5y = as.numeric(tapply(z$event, group, sum)),
               At_risk_5y = km$n.risk,
               Mean_predicted = as.numeric(tapply(risk, group, mean)),
               KM_risk_5y = 1 - km$surv, KM_lower = 1 - km$upper,
               KM_upper = 1 - km$lower,
               Minimum_risk = as.numeric(tapply(risk, group, min)),
               Maximum_risk = as.numeric(tapply(risk, group, max)))
  })
  do.call(rbind, details)
}

age_calibration <- function(dat, model_fields, point_seed, bootstrap_seeds, kernel_path) {
  stopifnot(is.data.frame(dat), length(model_fields) > 0L,
            length(names(model_fields)) == length(model_fields),
            all(c("follow_up_5y", "lung_cancer_5y", model_fields) %in% names(dat)),
            length(bootstrap_seeds) > 0L, all(dat$follow_up_5y > 0),
            max(dat$follow_up_5y) == 5, all(dat$lung_cancer_5y %in% 0:1))
  Rcpp::sourceCpp(kernel_path, env = environment())
  n <- nrow(dat)
  risks <- as.matrix(dat[unname(model_fields)])
  stopifnot(all(is.finite(risks)), all(risks > 0 & risks < 1))
  risk_levels <- lapply(seq_along(model_fields), function(j) sort(unique(risks[, j])))
  ranks <- vapply(seq_along(model_fields),
                  function(j) match(risks[, j], risk_levels[[j]]) - 1L, integer(n))
  rank_counts <- lengths(risk_levels)
  time_values <- sort(unique(dat$follow_up_5y))
  time_code <- match(dat$follow_up_5y, time_values) - 1L
  event <- as.integer(dat$lung_cancer_5y)
  replicate_ratio <- function(index, tie_key) {
    age_eo_replicate(ranks, risks, rank_counts, time_code, event, length(time_values),
                     index, tie_key)
  }
  weighted_risk <- function(groups, column) {
    vapply(names(model_fields), function(label) {
      z <- groups[groups$Model == label, ]
      weighted.mean(z[[column]], z$N)
    }, numeric(1))
  }

  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(point_seed)
  tie_key <- sample.int(n)
  quintiles <- calibration_quintiles(dat, model_fields, tie_key)
  expected <- weighted_risk(quintiles, "Mean_predicted")
  observed <- weighted_risk(quintiles, "KM_risk_5y")
  check <- replicate_ratio(seq_len(n), tie_key)
  stopifnot(max(abs(expected / observed - check)) < 1e-10)

  draws <- matrix(NA_real_, nrow = length(bootstrap_seeds), ncol = length(model_fields),
                  dimnames = list(NULL, names(model_fields)))
  for (b in seq_along(bootstrap_seeds)) {
    set.seed(bootstrap_seeds[b])
    index <- sample.int(n, n, replace = TRUE)
    tie_key <- sample.int(n)
    draws[b, ] <- replicate_ratio(index, tie_key)
    if (b == 1L) {
      # Check the fast kernel against the stock survival package after a real
      # resample, including tied risks, duplicate individuals and censoring.
      z <- calibration_quintiles(dat[index, , drop = FALSE], model_fields, tie_key)
      reference <- weighted_risk(z, "Mean_predicted") / weighted_risk(z, "KM_risk_5y")
      stopifnot(max(abs(reference - draws[b, ])) < 1e-10)
    }
  }
  stopifnot(all(is.finite(draws)))
  intervals <- apply(draws, 2L, quantile, probs = c(0.025, 0.975), names = FALSE)
  summary <- data.frame(Model = names(model_fields), Field = unname(model_fields),
                        Mean_predicted = unname(expected),
                        Observed_weighted_KM = unname(observed),
                        E_O = unname(expected / observed), E_O_lower = intervals[1L, ],
                        E_O_upper = intervals[2L, ],
                        Valid_bootstrap = colSums(is.finite(draws)), row.names = NULL)
  list(summary = summary, quintiles = quintiles, draws = draws)
}

if (sys.nframe() == 0L) {
  script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  output_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
  eval_dir <- dirname(output_dir)
  reference <- readRDS(file.path(eval_dir, "main_analysis_R0p125",
                                "main_analysis_R0p125_results.rds"))
  source_data <- as.data.frame(readRDS(file.path(eval_dir, "0924_risk_fusion_recal",
                                                "0.125risk_fusion_recal.rds")))
  labels <- c("LEACH-LC", "LLPv3", "JPHC", "LLPincidence", "PLCOall2014", "OWL", "LCRS")
  fields <- reference$metadata$model_fields[labels]
  stopifnot(all(source_data$split_group == "test"), !anyDuplicated(source_data$idcard),
            !anyNA(source_data$age), identical(reference$metadata$fraction, .125))
  source_data <- source_data[c("age", "follow_up_5y", "lung_cancer_5y", fields)]
  seed <- 20261203L
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  seeds <- matrix(sample.int(.Machine$integer.max, 2000L), nrow = 1000L)
  strata <- c(ge50 = 50, ge40 = 40)
  runs <- lapply(seq_along(strata), function(s) {
    message("Calibrating ", names(strata)[s], " ...")
    result <- age_calibration(source_data[source_data$age >= strata[s], , drop = FALSE],
                              fields, seed + 1000L + s, seeds[, s],
                              file.path(output_dir, "age_eo.cpp"))
    result$summary <- data.frame(Stratum = names(strata)[s], result$summary)
    result$quintiles <- data.frame(Stratum = names(strata)[s], result$quintiles)
    result
  })
  names(runs) <- names(strata)
  write.csv(do.call(rbind, lapply(runs, "[[", "summary")),
            file.path(output_dir, "age_eo_summary.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(runs, "[[", "quintiles")),
            file.path(output_dir, "age_eo_quintiles.csv"), row.names = FALSE)
  saveRDS(lapply(runs, "[[", "draws"), file.path(output_dir, "age_eo_draws.rds"))
}
