args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
suppressPackageStartupMessages(library(survival))
d <- readRDS(args[1])
stopifnot(nrow(d) == 388858L)
d <- d[!is.na(d$age) & d$age >= 18 & d$age < 85, ]
stopifnot(nrow(d) == 387931L)
stopifnot(!anyNA(d[, c('ELWF', 'follow_up_5y', 'lung_cancer_5y')]))
km_risk <- function(x) {
  fit <- survfit(Surv(follow_up_5y, lung_cancer_5y) ~ 1, data = x)
  as.numeric(1 - summary(fit, times = 5)$surv)
}
out <- do.call(rbind, lapply(c(.003, .004, .005), function(threshold) {
  selected <- d$ELWF >= threshold
  n1 <- sum(selected)
  n0 <- sum(!selected)
  r1 <- km_risk(d[selected, ])
  r0 <- km_risk(d[!selected, ])
  tp <- n1 * r1
  fn <- n0 * r0
  tn <- n0 * (1-r0)
  fp <- n1 * (1-r1)
  data.frame(risk_threshold = threshold, cohort_n = nrow(d),
    observed_events_5y = sum(d$lung_cancer_5y), selected_n = n1,
    selected_proportion = n1/nrow(d), selected_km_risk = r1,
    unselected_km_risk = r0, sensitivity_5y = tp/(tp+fn),
    specificity_5y = tn/(tn+fp))
}))
stopifnot(identical(out$selected_n, c(142484L, 124749L, 110402L)))
write.csv(out, args[2], row.names = FALSE)
print(out, digits = 12, row.names = FALSE)
