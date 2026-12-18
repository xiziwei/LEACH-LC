reference_rank_bootstrap <- function(dat, seeds, threads, source_dir, checkpoint = NULL) {
  preprocessing <- new.env(parent = globalenv())
  sys.source(file.path(dirname(source_dir), "subgroup_age_20261203", "age_auc.R"), preprocessing)
  Rcpp::sourceCpp(file.path(source_dir, "reference_rank.cpp"))
  fields <- grep("^R_", names(dat), value = TRUE)
  stopifnot(length(fields) > 0, threads >= 1L, !anyDuplicated(seeds),
            all(is.finite(as.matrix(dat))), all(dat$time5 == pmin(dat$time, 5)),
            all(dat$event5 == (dat$time <= 5 & dat$event == 1L)))
  dat$follow_up_years <- dat$time
  n <- nrow(dat)
  prep <- preprocessing$prepare_age_discrimination(dat, fields)
  scores <- as.matrix(dat[prep$order, fields])
  order_by_score <- vapply(seq_along(fields), function(m) order(scores[,m], method = "radix") - 1L,
                           integer(n))
  levels <- list(population = c("Overall", "Low", "Middle", "High"),
                 fraction = sub("^R_", "", fields),
                 metric = c("AUC_5y", "C_index_5y", "E_O"))
  calculate <- function(freq) {
    ans <- reference_rank_batch(scores, order_by_score, prep$bins, prep$n_bins, prep$first,
                                prep$first_event, prep$end, freq, threads)
    stopifnot(all(is.finite(ans)))
    ans
  }
  point <- calculate(matrix(1L, n, 1L))[,,,1]
  dimnames(point) <- levels
  draws <- array(NA_real_, c(dim(point), length(seeds)), c(levels, list(replicate=NULL)))
  completed <- 0L
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  if (!is.null(checkpoint) && file.exists(checkpoint)) {
    saved <- readRDS(checkpoint)
    stopifnot(identical(saved$seeds, seeds), identical(saved$point, point),
              identical(dim(saved$draws), dim(draws)))
    draws <- saved$draws
    completed <- saved$completed
  }
  if (completed < length(seeds)) {
    for (start in seq.int(completed + 1L, length(seeds), by=8L)) {
      idx <- start:min(start+7L, length(seeds))
      freq <- vapply(seeds[idx], function(s) {
        set.seed(s)
        tabulate(sample.int(n, n, replace=TRUE), nbins=n)[prep$order]
      }, integer(n))
      draws[,,,idx] <- calculate(freq)
      completed <- max(idx)
      if (start == 1L || completed %% 40L == 0L || completed == length(seeds)) {
        if (!is.null(checkpoint)) {
          next_file <- paste0(checkpoint, ".next")
          saveRDS(list(point=point, draws=draws, seeds=seeds, completed=completed), next_file)
          stopifnot(file.rename(next_file, checkpoint))
        }
        message("Reference AUC/C-index/E/O: ", completed, "/", length(seeds), " ",
                format(Sys.time(), "%H:%M:%S"))
      }
    }
  }
  list(point=point, draws=draws, seeds=seeds)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (length(args) < 1L) stop("Supply the reference data/checkpoint directory.")
  work <- normalizePath(args[1])
  threads <- if (length(args)>1L) as.integer(args[2]) else 5L
  repeats <- if (length(args)>2L) as.integer(args[3]) else 1000L
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
  folder <- dirname(normalizePath(script))
  dat <- readRDS(file.path(work, "data.rds"))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(20260925L)
  seeds <- sample.int(.Machine$integer.max, 2000L)[seq_len(repeats)]
  target <- if (repeats == 1000L) "rank" else paste0("rank_check_", repeats)
  out <- reference_rank_bootstrap(dat, seeds, threads, folder,
                                  file.path(work, paste0(target, "_checkpoint.rds")))
  verify <- function(index, reference_file) {
    ref <- readRDS(file.path(work, reference_file))
    native <- if (index) out$draws[,,,index] else out$point
    per_metric <- vapply(dimnames(native)$metric, function(metric) {
      max(abs(as.numeric(native[,,metric]) - ref[[metric]]))
    }, numeric(1))
    print(per_metric)
    stopifnot(max(per_metric) < 1e-9)
  }
  if (file.exists(file.path(work, "point.rds"))) verify(0L, "point.rds")
  if (file.exists(file.path(work, "first_draw.rds"))) verify(1L, "first_draw.rds")
  saveRDS(out, file.path(work, paste0(target, ".rds")))
}
