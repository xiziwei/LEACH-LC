# Smoking-stratified LEACH distance version
# Main change from LEACH_distance.R:
#   1. 先按 smoking_status 分层：0 为不吸烟，非 0 合并为吸烟/曾吸烟。
#   2.再在对应吸烟层内按马氏距离选对等点集。
#   3. 对等点集数量按固定比例分配到各层。
#   
#   4.如果选出的对等点集中 5 年内无肺癌病例，不再把局部重校准发病率压成 0，而是回退为该个体各基模型风险均值，避免 ELWF=0 的问题。

library(survival)
library(progress)
library(caret)
library(dplyr)
library(rsample)
library(boot)
library(metamisc)
library(parallel)
library(doSNOW)
library(foreach)

base_models <- c(
  "llpv3_5y",
  "llpi_5y",
  "plcoall2014_5y",
  "owl_5y",
  "jphc_5y",
  "lcrs_5y"
)

all_cols <- c(
  paste0(base_models, "_adjust_lookup"),
  "dddj1",
  "ELWF"
)

na_list <- setNames(rep(list(NA), length(all_cols)), all_cols)

n_cores <- 64
cl <- makeCluster(n_cores, type = "SOCK")
registerDoSNOW(cl)

set.seed(2025)

train_data <- readRDS("D:/STUDY/LEACH_LC/validation/code/leach/train_data_new.rds")
test_data <- readRDS("D:/STUDY/LEACH_LC/validation/code/leach/test_data_new.rds")

# Preset peer-set fractions for sensitivity analysis.
peer_fractions <- c(
  0.05, 0.075,
  0.10, 0.125, 0.15, 0.175, 0.20,
  0.25, 0.30, 0.40,
  0.50, 0.75, 1.00
)

# For smoker peers, keep the observed incidence more stable.
min_smoker_peers <- 2000

model_matrix_cols <- base_models

train <- select(train_data, all_of(model_matrix_cols))
test <- select(test_data, all_of(model_matrix_cols))

train <- as.matrix(train)
test <- as.matrix(test)

train_mean <- colMeans(train)
cov_inv <- solve(cov(train))

train_centered <- t(t(train) - train_mean)
train_precomputed <- train_centered %*% cov_inv
train_norms <- rowSums(train_precomputed * train_centered)
test_centered <- t(t(test) - train_mean)

get_smoking_group <- function(smoking_status) {
  ifelse(is.na(smoking_status), NA_integer_, ifelse(smoking_status == 0, 0L, 1L))
}

train_data$leach_smoking_group <- get_smoking_group(train_data$smoking_status)
test_data$leach_smoking_group <- get_smoking_group(test_data$smoking_status)

non_smoker_indices <- which(train_data$leach_smoking_group == 0L)
smoker_indices <- which(train_data$leach_smoking_group == 1L)

clusterExport(
  cl,
  c(
    "train_data", "test_data", "train_precomputed", "train_norms",
    "cov_inv", "test_centered", "base_models", "non_smoker_indices",
    "smoker_indices"
  ),
  envir = environment()
)

for (peer_fraction in peer_fractions) {
  non_smoker_knn <- min(
    length(non_smoker_indices),
    max(1L, ceiling(length(non_smoker_indices) * peer_fraction))
  )
  smoker_knn <- min(
    length(smoker_indices),
    max(min_smoker_peers, ceiling(length(smoker_indices) * peer_fraction))
  )

  cat("Peer fraction:", peer_fraction, "\n")
  cat("Non-smoker references:", length(non_smoker_indices), "; selected peers:", non_smoker_knn, "\n")
  cat("Smoker references:", length(smoker_indices), "; selected peers:", smoker_knn, "\n")

  pb <- txtProgressBar(max = nrow(test_data), style = 3)
  progress <- function(n) setTxtProgressBar(pb, n)
  opts <- list(progress = progress)

  test_results_combined <- foreach(
    j = 1:nrow(test_data),
    .combine = "rbind",
    .packages = c("survival", "dplyr"),
    .export = c(
      "train_data", "test_data", "train_precomputed", "train_norms",
      "cov_inv", "test_centered", "base_models", "non_smoker_indices",
      "smoker_indices", "non_smoker_knn", "smoker_knn"
    ),
    .options.snow = opts
  ) %dopar% {
    test_chunk <- test_centered[j, , drop = FALSE]

    if (is.na(test_data$leach_smoking_group[j])) {
      candidate_indices <- seq_len(nrow(train_data))
      candidate_knn <- min(length(candidate_indices), non_smoker_knn + smoker_knn)
    } else if (test_data$leach_smoking_group[j] == 0L) {
      candidate_indices <- non_smoker_indices
      candidate_knn <- non_smoker_knn
    } else {
      candidate_indices <- smoker_indices
      candidate_knn <- smoker_knn
    }

    adjust_lookup_vals <- rep(NA, length(base_models))
    model_vals <- sapply(base_models, function(model) test_data[[model]][j])

    if (length(candidate_indices) == 0L || candidate_knn == 0L) {
      c(dddj1 = 0, adjust_lookup = adjust_lookup_vals, ELWF = mean(model_vals, na.rm = TRUE))
    } else {
      cross_terms <- test_chunk %*% t(train_precomputed[candidate_indices, , drop = FALSE])
      test_norms <- rowSums((test_chunk %*% cov_inv) * test_chunk)
      dist_sq <- outer(test_norms, train_norms[candidate_indices], "+") - 2 * cross_terms

      selected_positions <- order(dist_sq[1, ])[seq_len(candidate_knn)]
      knn_indices <- candidate_indices[selected_positions]
      select_data <- train_data[knn_indices, ]

      dddj1_val <- nrow(select_data)
      event_n <- sum(select_data$lung_cancer_5y == 1 & select_data$follow_up_5y <= 5, na.rm = TRUE)

      if (is.na(dddj1_val) || dddj1_val == 0L || event_n == 0L) {
        ELWF_val <- mean(model_vals, na.rm = TRUE)
      } else {
        fit <- survfit(Surv(follow_up_5y, lung_cancer_5y) ~ 1, data = select_data)
        cumhaz <- 1 - tail(fit$surv, 1)

        for (k in seq_along(base_models)) {
          model <- base_models[k]
          model_mean <- mean(select_data[[model]], na.rm = TRUE)

          if (is.na(model_mean) || model_mean == 0) {
            adjust_lookup_vals[k] <- NA
          } else {
            adjust_lookup_vals[k] <- test_data[[model]][j] / model_mean * cumhaz
          }
        }

        tau <- 5
        censoring_model <- survfit(Surv(follow_up_5y, 1 - lung_cancer_5y) ~ 1, data = select_data)

        get_censoring_weight <- function(time) {
          stepfun(censoring_model$time, c(1, censoring_model$surv))(time)
        }

        select_data$G <- get_censoring_weight(pmin(select_data$follow_up_5y, tau))
        select_data$ipcw <- ifelse(
          select_data$follow_up_5y >= tau,
          1 / get_censoring_weight(tau - 1e-9),
          ifelse(select_data$lung_cancer_5y == 1, 1 / select_data$G, 0)
        )

        event_indicator <- ifelse(
          select_data$follow_up_5y <= tau & select_data$lung_cancer_5y == 1,
          1,
          0
        )

        mae_values <- setNames(rep(NA, length(base_models)), base_models)

        for (model in base_models) {
          model_mean <- mean(select_data[[model]], na.rm = TRUE)

          if (!is.na(model_mean) && model_mean != 0) {
            mae_values[model] <- mean(
              abs((select_data[[model]] / model_mean * cumhaz - event_indicator)) * select_data$ipcw,
              na.rm = TRUE
            )
          }
        }

        valid_mae <- mae_values[!is.na(mae_values)]
        zero_mae_models <- names(valid_mae)[valid_mae == 0]

        if (length(valid_mae) == 0L) {
          ELWF_val <- mean(model_vals, na.rm = TRUE)
        } else if (length(zero_mae_models) > 0L) {
          ELWF_val <- mean(adjust_lookup_vals[base_models %in% zero_mae_models], na.rm = TRUE)
        } else {
          weight <- (1 / valid_mae) / sum(1 / valid_mae)
          ELWF_val <- sum(weight * adjust_lookup_vals[match(names(valid_mae), base_models)], na.rm = TRUE)
        }
      }

      c(dddj1 = dddj1_val, adjust_lookup = adjust_lookup_vals, ELWF = ELWF_val)
    }
  }

  close(pb)

  dddj1_values <- test_results_combined[, "dddj1"]
  adjust_lookup_values <- as.data.frame(test_results_combined[, 2:(1 + length(base_models))])
  colnames(adjust_lookup_values) <- paste0(base_models, "_adjust_lookup")
  ELWF_values <- test_results_combined[, ncol(test_results_combined)]

  risk_fusion <- test_data
  risk_fusion$dddj1 <- dddj1_values
  risk_fusion$ELWF <- ELWF_values

  for (model in base_models) {
    lookup_col <- paste0(model, "_adjust_lookup")
    risk_fusion[[lookup_col]] <- adjust_lookup_values[, lookup_col]
  }

  fraction_label <- gsub("\\.", "p", format(peer_fraction, nsmall = 2, trim = TRUE))
  save(
    risk_fusion,
    file = paste0("risk_fusion_smoking_stratified_fraction_", fraction_label, "_min", min_smoker_peers, ".RData")
  )

  cat("Finished peer fraction:", peer_fraction, "\n")
}

current_time <- Sys.time()
cat(paste("All processing finished\n", current_time, "\n"))

stopCluster(cl)
