work <- normalizePath("tmp/overall_1000_20261206",winslash="/")
base <- normalizePath("evaluation/main_analysis_R0p125",winslash="/")
archive <- file.path(base,"archive_bootstrap_500_20261206")
params <- list(bootstrap_repeats=1000L,workers=8L,recalculate=FALSE,resume=TRUE)
source_path <- file.path(base,"subgroup_analysis_R0p125.Rmd")
source_lines <- readLines(source_path,encoding="UTF-8")
read_chunk <- function(name,source=source_lines) {
  mark <- strrep(intToUtf8(96),3)
  i <- match(paste0(mark,"{r ",name,"}"),source)
  j <- which(seq_along(source)>i & source==mark)[1]
  parse(text=source[(i+1):(j-1)],encoding="UTF-8")
}
eval(read_chunk("setup, include=FALSE"))
eval(read_chunk("read-data"))
eval(read_chunk("metric-functions"))
eval(read_chunk("bootstrap-functions"))
src0 <- file.path(archive,basename(source_path))
legacy_lines <- readLines(src0,encoding="UTF-8")
stopifnot(identical(read_chunk("metric-functions"),read_chunk("metric-functions",legacy_lines)))

old_main_path <- file.path(archive,basename(main_file))
old_main <- readRDS(old_main_path)
for (field in c("fraction","horizon","model_fields")) {
  stopifnot(identical(main$metadata[[field]],old_main$metadata[[field]]))
}
old_result <- readRDS(file.path(archive,basename(result_file)))
old_diagnostic <- readRDS(file.path(archive,basename(diagnostic_file)))
prior <- old_result$metadata$config
stopifnot(identical(prior,old_diagnostic$config),identical(prior$input_md5[data_file],config$input_md5),
          identical(unname(prior$input_md5[main_file]),unname(tools::md5sum(old_main_path))),
          identical(prior$analysis_md5,unname(tools::md5sum(src0))),
          identical(prior$analysis_md5,"bfe07ed574f4fa9f0419f0c041ff49ae"),
          identical(old_result$bootstrap,old_diagnostic$bootstrap),all(is.finite(old_result$bootstrap)))
settings <- setdiff(names(config),c("input_md5","analysis_md5"))
stopifnot(identical(prior[settings],config[settings]),identical(names(prior),names(config)),
          identical(subgroup_summary,old_result$subgroup_summary))
if (identical(commandArgs(trailingOnly=TRUE), "verify")) {
  eval(read_chunk("run-analysis"))
  restored <- read_checkpoint(analysis$seeds)
  stopifnot(identical(restored$bootstrap,old_diagnostic$bootstrap),
            identical(analysis[names(analysis)!="metadata"],old_result[names(old_result)!="metadata"]),
            identical(analysis$metadata$prior_config,prior),identical(restored$prior_config,prior),
            identical(analysis$metadata$config,config),identical(restored$config,config))
  cat("Cached run-analysis and checkpoint path verified; all 4,000 original subgroup draws identical.\n")
} else {
  migrated <- old_result
  migrated$metadata$prior_config <- prior
  migrated$metadata$config <- config
  # Retain the main file used by the historical calculation, including its actual checksum.
  migrated$metadata$main_source_md5 <- prior$input_md5[main_file]
  migrated$metadata$cache_migration <- list(
    verified_current_main_md5=tools::md5sum(main_file),
    verified_prior_main_file=old_main_path,verified_fields=c("fraction","horizon","model_fields"),
    reason="Only model mapping, R, and prediction horizon are read from the overall analysis. These inputs are identical; participant data, inference settings, and saved subgroup draws are unchanged.")
  migration <- old_diagnostic
  migration$prior_config <- prior
  migration$config <- config
  migration$cache_migration <- migrated$metadata$cache_migration
  saveRDS(migrated,file.path(work,basename(result_file)))
  saveRDS(migration,file.path(work,basename(diagnostic_file)))
  stopifnot(identical(migrated[names(migrated)!="metadata"],old_result[names(old_result)!="metadata"]),
    identical(migration[names(old_diagnostic)[names(old_diagnostic)!="config"]],
              old_diagnostic[names(old_diagnostic)!="config"]))
  cat("Staged subgroup cache metadata, preserving original config and all numerical arrays.\n")
}
