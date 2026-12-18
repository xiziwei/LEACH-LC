work <- "tmp/overall_1000_20261206"
original <- "evaluation/main_analysis_R0p125/archive_bootstrap_500_20261206/main_analysis_R0p125_results.rds"
out <- "evaluation/main_analysis_R0p125"
source_lines <- readLines(file.path(out,"main_analysis_R0p125.Rmd"),encoding="UTF-8")
chunk <- function(name) {
  mark <- strrep(intToUtf8(96),3)
  first <- match(paste0(mark,"{r ",name,"}"),source_lines)
  last <- which(seq_along(source_lines)>first & source_lines==mark)[1]
  parse(text=source_lines[(first+1):(last-1)],encoding="UTF-8")
}
params <- list(bootstrap_repeats=1000L,workers=8L,recalculate=FALSE)
eval(chunk("setup, include=FALSE"))
eval(chunk("read-data"))
prior <- readRDS(original)
ref <- readRDS(file.path(work,"reference.rds"))
new <- readRDS(file.path(work,"complete.rds"))
draws <- new$draws
seeds <- new$seeds
point <- ref[["0"]]
stopifnot(identical(seeds[1:500],prior$seeds),identical(point,prior$point),
          identical(dim(draws),c(7L,5L,1000L)),identical(data_summary,prior$data_summary),
          identical(new$hash,unname(input_md5[data_file])),
          all(as.character(c(0,1,250,500,501,1000)) %in% names(ref)))
tolerances <- c(AUC_5y=1e-10,C_index_5y=1e-10,E_O=1e-9,Calibration_slope=1e-6,ICI=1e-9)
spot <- vapply(names(ref)[-1L],function(label) {
  i <- as.integer(label)
  apply(abs(ref[[label]]-draws[,,i]),2,max)
},tolerances)
stopifnot(all(spot < tolerances),all(new$prefix_deviation < tolerances))
# Retain all original double-precision values in the first 500 draws.
draws[,,1:500] <- prior$bootstrap
# Keep stock-R results wherever we also evaluated an extension seed directly.
for (i in c(501L,1000L)) draws[,,i] <- ref[[as.character(i)]]
started <- file.info(file.path(work,"extend.R"))$mtime
body <- as.list(chunk("bootstrap")[[2L]][[3L]])[-1L]
assignments <- vapply(body,function(expr) {
  if (is.call(expr) && identical(expr[[1]],as.name("<-"))) as.character(expr[[2]]) else ""
},character(1))
for (key in c("results","comparisons","analysis")) {
  index <- which(assignments==key)
  stopifnot(length(index)==1L)
  eval(body[[index]])
}
analysis$metadata$extension_verification <- list(
  previous_replicates=500L,previous_result_md5=unname(tools::md5sum(original)),
  prefix_kept_identical=identical(analysis$bootstrap[,,1:500],prior$bootstrap),
  max_absolute_difference_recomputed_prefix=new$prefix_deviation,
  stock_R_validation_indices=as.integer(colnames(spot)),
  max_absolute_difference_from_stock_R=spot,
  method="Identical participant seeds. Frequency-compressed C++ implementation checked against the original R functions and all 500 archived draws. Canonical Rmd reproduces the metric definitions using survival, pec and rms.")
stopifnot(analysis$metadata$extension_verification$prefix_kept_identical,nrow(results)==35,
  nrow(comparisons)==12,all(comparisons$P_Holm>0),all(comparisons$P_Holm<.001),
  identical(point,prior$point))
table_file <- file.path(work,"main_analysis_R0p125_tables.xlsx")
eval(chunk("export-table"))
table_p <- read.xlsx(table_file,sheet="Paired discrimination")
stopifnot(isTRUE(all.equal(comparisons,table_p,tolerance=1e-12,check.attributes=FALSE)))
saveRDS(analysis,file.path(work,"main_analysis_R0p125_results.rds"))
print(spot)
print(format(comparisons,digits=8))
