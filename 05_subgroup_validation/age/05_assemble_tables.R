# Assemble the age extensions of Tables S3 and S4 and verify them against
# the stock subgroup analysis. Run after the three metric scripts and QA.
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", arg)))
read_result <- function(name) read.csv(file.path(here, name), check.names = FALSE)
disc <- subset(read_result("age_discrimination.csv"), Group != "overall")
cox <- read_result("age_cox.csv")
eo <- read_result("age_eo_summary.csv")
pairs <- read_result("age_paired_discrimination.csv")
quintiles <- read_result("age_eo_quintiles.csv")
reference <- read_result("age_points_reference_QA.csv")
disc_draw <- readRDS(file.path(here, "age_discrimination_draws.rds"))
cox_draw <- readRDS(file.path(here, "age_cox_draws.rds"))
eo_draw <- readRDS(file.path(here, "age_eo_draws.rds"))
stopifnot(identical(unname(cox_draw$seeds), unname(disc_draw$seeds)))
cols <- c("Group", "Model", "Metric", "Estimate", "Lower_95", "Upper_95", "Valid_bootstrap")
eo_rows <- data.frame(Group = eo$Stratum, Model = eo$Model, Metric = "E_O", Estimate = eo$E_O,
                      Lower_95 = eo$E_O_lower, Upper_95 = eo$E_O_upper, Valid_bootstrap = eo$Valid_bootstrap)
all_results <- rbind(disc[cols], cox[cols], eo_rows[cols])
models <- c("LEACH-LC", "LLPv3", "JPHC", "LLPincidence", "PLCOall2014", "OWL", "LCRS")
metrics <- c("AUC_5y", "C_index_5y", "E_O", "Calibration_slope", "ICI")
labels <- c(ge50 = "\u226550 years", ge40 = "\u226540 years")
counts <- unique(disc[c("Group", "N", "Events_5y")])
all_results <- merge(all_results, counts, by = "Group", sort = FALSE)
all_results <- all_results[order(match(all_results$Group, names(labels)), match(all_results$Model, models),
                                 match(all_results$Metric, metrics)), ]
stopifnot(nrow(all_results) == 70L, !anyDuplicated(all_results[c("Group", "Model", "Metric")]),
          all(all_results$Valid_bootstrap == 1000L), all(pairs$Valid_bootstrap == 1000L),
          nrow(pairs) == 24L, nrow(quintiles) == 70L,
          all(is.finite(as.matrix(all_results[c("Estimate", "Lower_95", "Upper_95")]))))

# Both unsampled estimates and the same independently expanded bootstrap
# sample in each age group must agree for every estimator and all seven models.
delta <- numeric(nrow(reference))
for (i in seq_len(nrow(reference))) {
  r <- reference[i, ]
  g <- r$group; m <- r$model; k <- r$metric
  if (r$sample == "point") {
    test <- subset(all_results, Group == g & Model == m & Metric == k)$Estimate
  } else if (k == "E_O") {
    test <- eo_draw[[g]][1L, m]
  } else if (k %in% c("AUC_5y", "C_index_5y")) {
    test <- disc_draw$draws[[g]][m, k, 1L]
  } else {
    test <- cox_draw$draws[[g]][m, k, 1L]
  }
  stopifnot(length(test) == 1L)
  delta[i] <- test - r$value
}
stopifnot(length(delta) == 140L, max(abs(delta)) < 1e-7)
message("Maximum absolute discrepancy against the 140 stock reference estimates: ", signif(max(abs(delta)), 3))

display_model <- function(m) ifelse(m == "LLPincidence", "LLPi", m)
format_ci <- function(point, lower, upper, digits) {
  z <- formatC(c(point, lower, upper), format = "f", digits = digits)
  paste0(z[1], " (", z[2], "\u2013", z[3], ")")
}
format_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
performance <- list(c("Baseline age", "Model", "Participants", "5-year cases", "5-year AUC (95% CI)",
                      "5-year C-index (95% CI)", "E/O (95% CI)", "Calibration slope (95% CI)",
                      "ICI, \u00d710\u207b\u2075 (95% CI)"))
paired <- list(c("Baseline age", "Comparator", "AUC difference (95% CI)", "Holm-adjusted P (AUC)",
                 "C-index difference (95% CI)", "Holm-adjusted P (C-index)"))
by_quintile <- list(c("Baseline age", "Model", "Risk quintile", "Participants", "5-year cases", "At risk at 5 years",
                      "Mean predicted risk (%)", "Observed KM risk (%)", "Observed lower 95% (%)",
                      "Observed upper 95% (%)"))
for (g in names(labels)) {
  for (m in models) {
    z <- subset(all_results, Group == g & Model == m)
    stopifnot(identical(z$Metric, metrics))
    fields <- vapply(seq_along(metrics), function(j) {
      scale <- if (metrics[j] == "ICI") 1e5 else 1
      format_ci(scale*z$Estimate[j], scale*z$Lower_95[j], scale*z$Upper_95[j], c(4, 4, 3, 3, 1)[j])
    }, character(1))
    performance[[length(performance)+1L]] <- c(list(unname(labels[g]), display_model(m), z$N[1], z$Events_5y[1]),
                                                  as.list(fields))
    q <- subset(quintiles, Stratum == g & Model == m)
    q <- q[order(q$Group), ]
    stopifnot(identical(q$Group, 1:5), sum(q$N) == z$N[1], sum(q$Events_5y) == z$Events_5y[1],
              all(q$At_risk_5y > 0L),
              abs(weighted.mean(q$Mean_predicted, q$N) / weighted.mean(q$KM_risk_5y, q$N) -
                    z$Estimate[z$Metric == "E_O"]) < 1e-8)
    for (i in seq_len(nrow(q))) by_quintile[[length(by_quintile)+1L]] <- list(
      unname(labels[g]), display_model(m), q$Group[i], q$N[i], q$Events_5y[i], q$At_risk_5y[i],
      100*q$Mean_predicted[i], 100*q$KM_risk_5y[i], 100*q$KM_lower[i], 100*q$KM_upper[i])
    if (m != "LEACH-LC") {
      p <- subset(pairs, Group == g & Comparator == m)
      p <- p[match(metrics[1:2], p$Metric), ]
      stopifnot(nrow(p) == 2L, all(is.finite(p$P_Holm)))
      paired[[length(paired)+1L]] <- list(unname(labels[g]), display_model(m),
        format_ci(p$Difference[1], p$Lower_95[1], p$Upper_95[1], 4L), format_p(p$P_Holm[1]),
        format_ci(p$Difference[2], p$Lower_95[2], p$Upper_95[2], 4L), format_p(p$P_Holm[2]))
    }
  }
}
write.csv(all_results, file.path(here, "age_subgroup_performance.csv"), row.names = FALSE)
jsonlite::write_json(list(performance = performance, paired = paired, quintiles = by_quintile),
                    file.path(here, "age_workbook_input.json"), digits = NA, auto_unbox = TRUE, pretty = FALSE)
