library(survival)

project_dir <- "D:/STUDY/LEACH_LC/validation/code"
input_dirs <- c(reference = file.path(project_dir, "leach/0924_risk_fusion_train"),
                validation = file.path(project_dir, "leach/0924_risk_fusion"))
output_dirs <- c(reference = file.path(project_dir, "evaluation/0924_risk_fusion_train_recal"),
                 validation = file.path(project_dir, "evaluation/0924_risk_fusion_recal"))
input_files <- lapply(input_dirs, function(path) list.files(path,
  pattern = "^risk_fusion_(train_10fold_)?smoking_stratified_fraction_[0-9]+p[0-9]+_min2000\\.RData$",
  full.names = TRUE))

read_fusion <- function(path) {
  fusion_env <- new.env()
  load(path, envir = fusion_env)
  fusion_env$risk_fusion
}

reference <- read_fusion(input_files$reference[1])
models <- c("llpv3_5y", "llpi_5y", "plcoall2014_5y", "owl_5y", "jphc_5y", "lcrs_5y")
recalibration_fits <- setNames(vector("list", length(models)), models)

clip_risk <- function(risk) pmin(pmax(risk, 1e-6), 1 - 1e-6)

for (model in models) {
  data <- na.omit(data.frame(time = reference$follow_up_5y,
                            event = reference$lung_cancer_5y,
                            risk = reference[[model]]))
  data$risk <- clip_risk(data$risk)
  cuts <- unique(quantile(data$risk, probs = seq(0, 1, 0.2), na.rm = TRUE))
  groups <- do.call(rbind, lapply(seq_len(length(cuts) - 1L), function(group) {
    selected <- if (group < length(cuts) - 1L)
      data$risk >= cuts[group] & data$risk < cuts[group + 1L] else
      data$risk >= cuts[group] & data$risk <= cuts[group + 1L]
    if (!any(selected)) return(NULL)
    fit <- survfit(Surv(time, event) ~ 1, data = data[selected, , drop = FALSE])
    data.frame(r = mean(data$risk[selected], na.rm = TRUE), o = max(1 - fit$surv))
  }))
  groups <- subset(na.omit(groups), r > 0 & r < 1 & o > 0 & o < 1)
  groups$r_lp <- log(-log(1 - groups$r))
  groups$o_lp <- log(-log(1 - groups$o))
  recalibration_fits[[model]] <- lm(o_lp ~ r_lp, data = groups)
}

for (cohort in names(input_dirs)) {
  dir.create(output_dirs[[cohort]], showWarnings = FALSE)
  for (input_file in input_files[[cohort]]) {
    risk_fusion <- read_fusion(input_file)
    for (model in models) {
      risk_lp <- log(-log(1 - clip_risk(risk_fusion[[model]])))
      calibrated_lp <- predict(recalibration_fits[[model]], newdata = data.frame(r_lp = risk_lp))
      risk_fusion[[paste0(model, "_recalibrated")]] <- 1 - exp(-exp(calibrated_lp))
    }
    fraction_label <- sub("^.*_fraction_(.+)_min2000\\.RData$", "\\1", basename(input_file))
    fraction <- gsub("p", ".", fraction_label, fixed = TRUE)
    saveRDS(risk_fusion, file.path(output_dirs[[cohort]], paste0(fraction, "risk_fusion_recal.rds")))
  }
}

