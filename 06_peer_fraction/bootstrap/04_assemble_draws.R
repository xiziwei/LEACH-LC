work <- "tmp/reference_fraction_1000_20261206"
folder <- "evaluation/0924_R_sensitivity_train"
rank <- readRDS(file.path(work,"rank.rds"))
cox <- readRDS(file.path(work,"cox.rds"))
point <- readRDS(file.path(work,"point.rds"))
group_names <- c("Overall","Low","Middle","High")
metrics <- c("AUC_5y","C_index_5y","E_O","Calibration_slope","ICI")
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(20260925L)
seeds <- sample.int(.Machine$integer.max,2000L)[1:1000]
stopifnot(identical(rank$seeds, seeds), identical(cox$seeds,seeds),nrow(point)==52L,
          identical(as.character(point$Risk_group),rep(group_names,13)),
          identical(dim(rank$draws),c(4L,13L,3L,1000L)),identical(dim(cox$draws),c(4L,13L,2L,1000L)),
          identical(dimnames(cox$draws)[[3]],metrics[4:5]),identical(dimnames(rank$draws)[[3]],metrics[1:3]),
          identical(as.numeric(dimnames(rank$draws)[[2]]),unique(point$R)),
          identical(as.numeric(dimnames(cox$draws)[[2]]),unique(point$R)),
          identical(dimnames(rank$draws)[[1]],group_names),identical(dimnames(cox$draws)[[1]],group_names))
draws <- array(NA_real_,c(52L,5L,1000L),dimnames=list(NULL,metrics,NULL))
draws[,1:3,] <- rank$draws
draws[,4:5,] <- cox$draws
stopifnot(all(is.finite(draws)))
make_table <- function(count) do.call(rbind,lapply(metrics,function(m) {
    z <- draws[,m,seq_len(count)]
    ci <- t(apply(z,1L,quantile,c(.025,.975),names=FALSE))
    data.frame(point[c("Risk_group","R","N","Events_5y")],Metric=m,Estimate=point[[m]],
               Bootstrap_SE=apply(z,1L,sd), Lower_95=ci[,1],Upper_95=ci[,2],Bootstrap_repeats=count)
}))
old <- read.csv(file.path(folder,"r_sensitivity_extended_500_results.csv"))
first_half <- make_table(500L)
stopifnot(identical(old$Metric,first_half$Metric),identical(as.character(old$Risk_group),as.character(first_half$Risk_group)),all(old$R==first_half$R))
fields <- c("Estimate","Bootstrap_SE","Lower_95","Upper_95")
diff <- abs(as.matrix(first_half[fields])-as.matrix(old[fields]))
print(aggregate(diff,list(metric=old$Metric),max))
stopifnot(max(diff)<0.000001)
result <- make_table(1000L)
stopifnot(nrow(result)==260,all(result$Lower_95 <= result$Upper_95))
analysis <- list(point=point,draws=draws,seeds=seeds,results=result)
analysis$metadata <- list(bootstrap_repeats=1000L, seed=20260925L, horizon=5, N=388858L, events=1381L,
 input_md5=tools::md5sum(list.files("leach/0924_risk_fusion_train",pattern="RData$",full.names=TRUE)),
 original_R=R.version.string, percentile_type=7L, max_delta_against_500=apply(diff,2,max))
stopifnot(length(analysis$metadata$input_md5)==13)
saveRDS(analysis,file.path(folder,"r_sensitivity_extended_1000_draws.rds"))
write.csv(result,file.path(folder,"r_sensitivity_extended_1000_results.csv"),row.names=FALSE)
xlsx <- file.path(folder,"r_sensitivity_tables.xlsx")
archive_xlsx <- file.path(folder,"r_sensitivity_tables_500.xlsx")
if (!file.exists(archive_xlsx)) stopifnot(file.copy(xlsx,archive_xlsx))
results <- result
output_dir <- folder
fractions <- dimnames(cox$draws)[[2]]
groups <- group_names
lines <- readLines(file.path(folder,"evaluate_R_sensitivity_train.Rmd"),encoding="UTF-8",warn=FALSE)
start <- grep("^\x60\x60\x60\\{r format-table,",lines)
end <- which(seq_along(lines)>start & lines=="\x60\x60\x60")[1]
eval(parse(text=lines[(start+1):(end-1)]))
output <- read.csv(file.path(folder,"r_sensitivity_extended_1000_results.csv"))
stopifnot(nrow(output)==260L, all(output$Bootstrap_repeats==1000L),
          max(abs(output$Upper_95-result$Upper_95))<1e-12,
          identical(openxlsx::getSheetNames(xlsx),panel_names))
print(subset(output, R==0.125 & Risk_group=="Overall"))

