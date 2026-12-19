# Run with Rscript --vanilla summarise_bootstrap.R after all 1000 paired draws.
# --audit reads the progress files without writing tables or releasing partial CIs.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
path <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
dest <- dirname(normalizePath(path,winslash="/"))
orig <- file.path(dirname(dirname(dest)),"TTE_target388858_20261117")
audit <- "--audit" %in% commandArgs(TRUE)
set.seed(2026111302)
seeds <- sample.int(.Machine$integer.max,1000L)
ff <- file.path(dest,"draws",sprintf("%04d_%d.rds",seq_along(seeds),seeds))
ids <- which(file.exists(ff))
if(!audit) stopifnot(identical(ids,seq_len(1000L)))
stopifnot(length(ids)>0L)
r <- lapply(ff[ids],readRDS)
stopifnot(identical(vapply(r,function(a)a$seed,1L),seeds[ids]),
          identical(vapply(r,function(a)as.integer(a$index),1L),ids),
          length(unique(vapply(r,function(a)a$version,"")))==1L)
draws <- rbindlist(lapply(r,function(a){
  row <- as.data.table(as.list(a$values))
  cbind(data.table(index=a$index,seed=a$seed),row,
        data.table(max_unstandardised_error=a$check,warnings=length(a$warnings)))
}))
stopifnot(all(is.finite(as.matrix(draws))),min(draws$min_cell)>0L,!anyDuplicated(draws$seed))
b <- fread(file.path(orig,"tables","bootstrap_absolute_counts_1000.csv"))
stopifnot(nrow(b)==1000L,!anyDuplicated(b$seed))
bc <- b[match(draws$seed,b$seed)]
stopifnot(all(bc$seed==draws$seed),all(bc$N==388858))
check <- max(abs(draws$unstd_G-bc$guideline_per10000*bc$N/1e4),
             abs(draws$unstd_L-bc$LEACH_per10000*bc$N/1e4),
             abs(draws$unstd_0-bc$noCT_per10000*bc$N/1e4),
             abs(draws$unstd_L-draws$unstd_G-(bc$delta_L_per10000-bc$delta_G_per10000)*bc$N/1e4))
stopifnot(check<1e-6)
pop <- fread(file.path(dirname(dest),"census_2020.csv"))
allcells <- fread(file.path(dirname(dest),"age_sex_projection.csv"))
N <- sum(pop$total)
stopifnot(N==1337049,nrow(allcells)==28L,sum(allcells$validation)==388858L)
for(s in c("Men","Women")){
  agecut <- cut(pop$age,c(18,seq(25,85,5),91),right=FALSE)
  expected <- as.numeric(tapply(pop[[tolower(s)]],agecut,sum))
  stopifnot(all(allcells[sex==s,census]==expected))
}
point <- fread(file.path(dirname(dest),"projection_summary.csv"))[scenario=="District, age and sex, 18-24 to 85-90"]
stopifnot(nrow(point)==1L,point$N==N,abs(sum(allcells$net_CT_people)-point$net_CT_people)<1e-6,
          abs(sum(allcells$net_diagnoses)-point$net_diagnoses)<1e-6)
measures <- setdiff(names(point),c("scenario","N"))
check_pairs <- function(x){
  stopifnot(max(abs(x$net_diagnoses-(x$cases_LEACH-x$cases_guideline)))<1e-7,
            max(abs(x$net_CT_people-(x$CT_LEACH-x$CT_guideline)))<1e-6,
            max(abs(x$percent_over_guideline-100*x$net_diagnoses/x$cases_guideline))<1e-7,
            max(abs(x$net_per_10000-x$net_diagnoses*10000/N))<1e-7,
            max(abs(x$net_CT_people_per_net_diagnosis*x$net_diagnoses-x$net_CT_people))<1e-6)
}
check_pairs(draws);check_pairs(point)
warn <- rbindlist(lapply(r,function(a) {
 if(!length(a$warnings))return(NULL)
 stopifnot(!is.null(a$strict),a$strict$seed==a$seed)
 change <- abs(a$values-a$strict$values)
 data.table(index=a$index,seed=a$seed,warning=paste(a$warnings,collapse=" | "),
            stricter_fit_warning=paste(a$strict$warnings,collapse=" | "),
            absolute_change_net_diagnoses=unname(change["net_diagnoses"]),
            max_change_over_10_metrics=max(change[measures]),strict_validation_error=a$strict$check)
}))
origwarnings <- fread(file.path(orig,"tables/bootstrap_warnings.csv"))
stopifnot(setequal(warn$seed,intersect(draws$seed,origwarnings$seed)))
cat("Checked draws:",nrow(draws)," Unique matched seeds:",uniqueN(draws$seed),
    "\nMaximum error vs original validation bootstrap, in cases:",check,
    "\nSmallest resampled cell:",min(draws$min_cell),
    "\nNonpositive differences:",sum(draws$net_diagnoses<=0),
    "\nWarnings reviewed:",nrow(warn),"\n")
if(nrow(warn)){
  cat("Maximum shift in extra diagnoses after stricter refitting:",max(warn$absolute_change_net_diagnoses),"\n")
  stopifnot(max(warn$max_change_over_10_metrics)<0.001)
}
if(audit)quit(save="no")
estimates <- rbindlist(lapply(measures,function(m){
  x <- draws[[m]]
  bnds <- quantile(x,probs=c(.025,.975),names=FALSE,type=7)
  data.table(metric=m,estimate=point[[m]],lower95=bnds[1],upper95=bnds[2],
             bootstrap_n=length(x),bootstrap_se=sd(x),bootstrap_mean=mean(x))
}))
# Never discard a nonpositive denominator in a resampled ratio. Flag for review.
if(any(draws$net_diagnoses<=0)) message("Check support and ratio interpretation before reporting.")
unstd <- (draws$unstd_L-draws$unstd_G)*1e4/388858
old <- fread(file.path(orig,"tables","comparison_estimates_1000.csv"))[
       analysis=="main_2y"&year==2&metric=="population_RD_per10000"]
stopifnot(max(abs(quantile(unstd,c(.025,.975),names=FALSE)-c(old$lower95,old$upper95)))<1e-7)
qa <- data.table(unique_seeds=uniqueN(draws$seed),N_census=N,age_sex_cells=nrow(allcells),
                 min_resampled_cell=min(draws$min_cell),max_error_vs_original=check,
                 nonpositive_net_diagnoses=sum(draws$net_diagnoses<=0),warning_draws=nrow(warn),
                 max_change_net_diagnoses_strict=if(nrow(warn))max(warn$absolute_change_net_diagnoses)else 0)
fwrite(draws,file.path(dest,"paired_draws_1000.csv"))
fwrite(estimates,file.path(dest,"standardised_estimates_1000.csv"))
fwrite(qa,file.path(dest,"validation_checks.csv"))
fwrite(warn,file.path(dest,"warning_audit.csv"))
print(estimates,digits=9)
