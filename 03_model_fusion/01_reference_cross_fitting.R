# 把原来“用 train_data 作为参考库，给 test_data 计算融合风险”的流程，
# 改成“给 train_data 本身计算融合风险”。为了避免训练集个体参与自己的风险估计，采用 10 折 out-of-fold 方式：
# 每次取 1 折作为目标人群，需要计算融合风险；另外 9 折作为参考库。这样每个训练集个体的融合风险都是由“不包含自己”的参考库算出来的。

suppressPackageStartupMessages({
  library(survival)
  library(foreach)
  library(doSNOW)
  library(parallel)
})

base_models <- c(
  "llpv3_5y",
  "llpi_5y",
  "plcoall2014_5y",
  "owl_5y",
  "jphc_5y",
  "lcrs_5y"
)

n_folds <- 10
seed <- 2025

# Same sensitivity settings as LEACH_distance_smoking_stratified.R.
peer_fractions <- peer_fractions <- c(
  0.05, 0.075,
  0.10, 0.125, 0.15, 0.175, 0.20,
  0.25, 0.30, 0.40,
  0.50, 0.75, 1.00
)
min_smoker_peers <- 2000

detected_cores <- parallel::detectCores(logical = TRUE)
if (is.na(detected_cores)) {
  detected_cores <- 1L
}
n_cores <- min(64L, max(1L, detected_cores))
cl <- makeCluster(n_cores, type = "SOCK")
registerDoSNOW(cl)
on.exit(stopCluster(cl), add = TRUE)

set.seed(seed)

train_data <- readRDS(
  "D:/STUDY/LEACH_LC/validation/code/leach/train_data_new.rds"
)

get_smoking_group <- function(smoking_status) {
  ifelse(is.na(smoking_status), NA_integer_, ifelse(smoking_status == 0, 0L, 1L))
}

make_stratified_fold_id <- function(smoking_group, outcome, k) {
  smoking_stratum <- ifelse(
    is.na(smoking_group),
    "smoking_missing",
    paste0("smoking_", smoking_group)
  )
  outcome_stratum <- ifelse(
    is.na(outcome),
    "outcome_missing",
    paste0("outcome_", outcome)
  )
  strata <- paste(smoking_stratum, outcome_stratum, sep = "__")

  fold_id <- integer(length(strata))
  for (stratum in unique(strata)) {
    idx <- which(strata == stratum)
    fold_id[idx] <- sample(rep(seq_len(k), length.out = length(idx)))#每个折里会尽量保持吸烟状态和 5 年肺癌结局的分布。
  }

  fold_id
}

calculate_fusion_for_subject <- function(
  j,
  reference_data,
  target_data,
  reference_precomputed,
  reference_norms,
  cov_inv,
  target_centered,
  base_models,
  non_smoker_indices,
  smoker_indices,
  non_smoker_knn,
  smoker_knn
) {
  target_chunk <- target_centered[j, , drop = FALSE]

  if (is.na(target_data$leach_smoking_group[j])) {
    candidate_indices <- seq_len(nrow(reference_data))
    candidate_knn <- min(length(candidate_indices), non_smoker_knn + smoker_knn)
  } else if (target_data$leach_smoking_group[j] == 0L) {
    candidate_indices <- non_smoker_indices
    candidate_knn <- non_smoker_knn
  } else {
    candidate_indices <- smoker_indices
    candidate_knn <- smoker_knn
  }

  adjust_lookup_vals <- rep(NA_real_, length(base_models))
  model_vals <- sapply(base_models, function(model) target_data[[model]][j])

  if (length(candidate_indices) == 0L || candidate_knn == 0L) {
    return(c(
      dddj1 = 0,
      adjust_lookup = adjust_lookup_vals,
      ELWF = mean(model_vals, na.rm = TRUE)
    ))
  }

  cross_terms <- target_chunk %*%
    t(reference_precomputed[candidate_indices, , drop = FALSE])
  target_norms <- rowSums((target_chunk %*% cov_inv) * target_chunk)
  dist_sq <- outer(target_norms, reference_norms[candidate_indices], "+") -
    2 * cross_terms

  selected_positions <- order(dist_sq[1, ])[seq_len(candidate_knn)]
  knn_indices <- candidate_indices[selected_positions]
  select_data <- reference_data[knn_indices, , drop = FALSE]

  dddj1_val <- nrow(select_data)
  event_n <- sum(
    select_data$lung_cancer_5y == 1 & select_data$follow_up_5y <= 5,
    na.rm = TRUE
  )

  if (is.na(dddj1_val) || dddj1_val == 0L || event_n == 0L) {
    ELWF_val <- mean(model_vals, na.rm = TRUE)
  } else {
    fit <- survfit(Surv(follow_up_5y, lung_cancer_5y) ~ 1, data = select_data)
    cumhaz <- 1 - tail(fit$surv, 1)

    for (k in seq_along(base_models)) {
      model <- base_models[k]
      model_mean <- mean(select_data[[model]], na.rm = TRUE)

      if (is.na(model_mean) || model_mean == 0) {
        adjust_lookup_vals[k] <- NA_real_
      } else {
        adjust_lookup_vals[k] <- target_data[[model]][j] / model_mean * cumhaz
      }
    }

    tau <- 5
    censoring_model <- survfit(
      Surv(follow_up_5y, 1 - lung_cancer_5y) ~ 1,
      data = select_data
    )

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

    mae_values <- setNames(rep(NA_real_, length(base_models)), base_models)

    for (model in base_models) {
      model_mean <- mean(select_data[[model]], na.rm = TRUE)

      if (!is.na(model_mean) && model_mean != 0) {
        mae_values[model] <- mean(
          abs((select_data[[model]] / model_mean * cumhaz - event_indicator)) *
            select_data$ipcw,
          na.rm = TRUE
        )
      }
    }

    valid_mae <- mae_values[!is.na(mae_values) & is.finite(mae_values)]
    zero_mae_models <- names(valid_mae)[valid_mae == 0]

    if (length(valid_mae) == 0L) {
      ELWF_val <- mean(model_vals, na.rm = TRUE)
    } else if (length(zero_mae_models) > 0L) {
      ELWF_val <- mean(
        adjust_lookup_vals[base_models %in% zero_mae_models],
        na.rm = TRUE
      )
    } else {
      weight <- (1 / valid_mae) / sum(1 / valid_mae)
      ELWF_val <- sum(
        weight * adjust_lookup_vals[match(names(valid_mae), base_models)],
        na.rm = TRUE
      )
    }
  }

  c(dddj1 = dddj1_val, adjust_lookup = adjust_lookup_vals, ELWF = ELWF_val)
}

train_data$leach_smoking_group <- get_smoking_group(train_data$smoking_status)
train_data$leach_fold_id <- make_stratified_fold_id(
  train_data$leach_smoking_group,
  train_data$lung_cancer_5y,
  n_folds
)

for (peer_fraction in peer_fractions) {
  cat("Peer fraction:", peer_fraction, "\n")

  fold_results <- vector("list", n_folds)

  for (fold in seq_len(n_folds)) {
    target_indices <- which(train_data$leach_fold_id == fold)
    reference_indices <- which(train_data$leach_fold_id != fold)

    reference_data <- train_data[reference_indices, , drop = FALSE]
    target_data <- train_data[target_indices, , drop = FALSE]

    reference_matrix <- as.matrix(reference_data[, base_models, drop = FALSE])
    target_matrix <- as.matrix(target_data[, base_models, drop = FALSE])

    reference_mean <- colMeans(reference_matrix)
    cov_inv <- solve(cov(reference_matrix))

    reference_centered <- sweep(reference_matrix, 2, reference_mean, "-")
    reference_precomputed <- reference_centered %*% cov_inv
    reference_norms <- rowSums(reference_precomputed * reference_centered)
    target_centered <- sweep(target_matrix, 2, reference_mean, "-")

    non_smoker_indices <- which(reference_data$leach_smoking_group == 0L)
    smoker_indices <- which(reference_data$leach_smoking_group == 1L)

    non_smoker_knn <- min(
      length(non_smoker_indices),
      max(1L, ceiling(length(non_smoker_indices) * peer_fraction))
    )
    smoker_knn <- min(
      length(smoker_indices),
      max(min_smoker_peers, ceiling(length(smoker_indices) * peer_fraction))
    )

    cat(
      "Fold:", fold,
      "; targets:", length(target_indices),
      "; references:", length(reference_indices),
      "; non-smoker peers:", non_smoker_knn,
      "; smoker peers:", smoker_knn,
      "\n"
    )

    clusterExport(
      cl,
      c(
        "calculate_fusion_for_subject", "reference_data", "target_data",
        "reference_precomputed", "reference_norms", "cov_inv",
        "target_centered", "base_models", "non_smoker_indices",
        "smoker_indices", "non_smoker_knn", "smoker_knn"
      ),
      envir = environment()
    )

    pb <- txtProgressBar(max = nrow(target_data), style = 3)
    progress <- function(n) setTxtProgressBar(pb, n)
    opts <- list(progress = progress)

    target_results_combined <- foreach(
      j = seq_len(nrow(target_data)),
      .combine = "rbind",
      .packages = c("survival"),
      .export = c(
        "calculate_fusion_for_subject", "reference_data", "target_data",
        "reference_precomputed", "reference_norms", "cov_inv",
        "target_centered", "base_models", "non_smoker_indices",
        "smoker_indices", "non_smoker_knn", "smoker_knn"
      ),
      .options.snow = opts
    ) %dopar% {
      calculate_fusion_for_subject(
        j = j,
        reference_data = reference_data,
        target_data = target_data,
        reference_precomputed = reference_precomputed,
        reference_norms = reference_norms,
        cov_inv = cov_inv,
        target_centered = target_centered,
        base_models = base_models,
        non_smoker_indices = non_smoker_indices,
        smoker_indices = smoker_indices,
        non_smoker_knn = non_smoker_knn,
        smoker_knn = smoker_knn
      )
    }

    close(pb)

    fold_results[[fold]] <- list(
      row_index = target_indices,
      values = target_results_combined
    )
  }

  result_matrix <- matrix(
    NA_real_,
    nrow = nrow(train_data),
    ncol = 2 + length(base_models)
  )
  colnames(result_matrix) <- c(
    "dddj1",
    paste0(base_models, "_adjust_lookup"),
    "ELWF"
  )

  for (fold in seq_len(n_folds)) {
    fold_values <- fold_results[[fold]]$values
    colnames(fold_values) <- colnames(result_matrix)
    result_matrix[fold_results[[fold]]$row_index, ] <- fold_values
  }

  risk_fusion <- train_data
  risk_fusion$dddj1 <- result_matrix[, "dddj1"]
  risk_fusion$ELWF <- result_matrix[, "ELWF"]

  for (model in base_models) {
    lookup_col <- paste0(model, "_adjust_lookup")
    risk_fusion[[lookup_col]] <- result_matrix[, lookup_col]
  }

  fraction_label <- gsub("\\.", "p", format(peer_fraction, nsmall = 2, trim = TRUE))
  save(
    risk_fusion,
    file = paste0(
      "risk_fusion_train_10fold_smoking_stratified_fraction_",
      fraction_label,
      "_min",
      min_smoker_peers,
      ".RData"
    )
  )

  cat("Finished peer fraction:", peer_fraction, "\n")
}

current_time <- Sys.time()
cat(paste("All processing finished\n", current_time, "\n"))
