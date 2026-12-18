args <- commandArgs(trailingOnly=TRUE)
folder <- "evaluation/0924_R_sensitivity_train"
work <- "tmp/reference_fraction_1000_20261206"
dir.create(work, showWarnings=FALSE, recursive=TRUE)
source_chunks <- readLines(file.path(folder,"evaluate_R_sensitivity_train.Rmd"),encoding="UTF-8",warn=FALSE)
chunk <- function(label) {
  a <- grep(paste0("^\x60\x60\x60\\{r ",label,"[,}]"), source_chunks)[1]
  b <- which(seq_along(source_chunks)>a & source_chunks=="\x60\x60\x60")[1]
  eval(parse(text=source_chunks[(a+1):(b-1)]),envir=.GlobalEnv)
}
chunk("setup")
chunk("data-and-metrics")
library(survival)
t0 <- Sys.time()
reference_data <- load_reference()
stopifnot(nrow(reference_data)==388858, sum(reference_data$event5)==1381)
saveRDS(reference_data,file.path(work,"data.rds"),compress=FALSE)
cat("Reference data ready",as.character(Sys.time()),"\n")
qa <- evaluate_all(reference_data)
saveRDS(qa,file.path(work,"point.rds"))
print(head(qa))
set.seed(20260925)
first_seed <- sample.int(.Machine$integer.max,2000L)[1]
set.seed(first_seed)
ind <- sample.int(nrow(reference_data),nrow(reference_data),replace=TRUE)
qa1 <- evaluate_all(reference_data[ind, ])
saveRDS(qa1,file.path(work,"first_draw.rds"))
print(difftime(Sys.time(),t0))
