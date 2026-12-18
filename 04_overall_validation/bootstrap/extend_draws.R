# Evaluate the same fixed predictions and participant draws as main_analysis_R0p125.Rmd.
work <- 'tmp/overall_1000_20261206'
base <- 'evaluation/main_analysis_R0p125'
age <- 'evaluation/subgroup_age_20261203'
old <- readRDS(file.path(base,'archive_bootstrap_500_20261206/main_analysis_R0p125_results.rds'))
source(file.path(age,'age_auc.R'))
cache_dir <- file.path(work,'cpp_cache')
dir.create(cache_dir,showWarnings=FALSE)
for (kernel in c(file.path(age,'age_discrimination.cpp'),file.path(age,'age_cox.cpp'),file.path(work,'overall_eo.cpp')))
  Rcpp::sourceCpp(kernel, cacheDir=cache_dir)
data_file <- 'evaluation/0924_risk_fusion_recal/0.125risk_fusion_recal.rds'
hash <- unname(tools::md5sum(data_file))
fields <- old$metadata$model_fields
outcomes <- c('follow_up_years','event','follow_up_5y','lung_cancer_5y')
d <- as.data.frame(readRDS(data_file))[c(outcomes,unname(fields))]
n <- nrow(d)
stopifnot(n==old$data_summary$N)
risk <- as.matrix(d[unname(fields)])
lp <- matrix(log(-log1p(-pmin(pmax(as.numeric(risk),1e-8),1-1e-8))),ncol=length(fields))
ord <- apply(lp,2L,order)
risk_ord <- apply(risk,2L,order)
event <- as.integer(d$lung_cancer_5y)
fulltime <- sort(unique(d$follow_up_5y))
eo_time <- match(d$follow_up_5y,fulltime)-1L
cox_time <- findInterval(d$follow_up_5y,sort(unique(d$follow_up_5y[event==1L])))
disc <- prepare_age_discrimination(d,fields)
RNGkind('Mersenne-Twister','Inversion','Rejection')
set.seed(old$metadata$seed)
seeds <- sample.int(.Machine$integer.max,1000L)
stopifnot(identical(head(seeds,500L),old$seeds))
all_one <- rep.int(1L,n)
threads <- 8L
start <- cbind(rep(1,length(fields)),rep(1,length(fields)),rep(0,length(fields)))
run_cox <- function(f) age_cox_batch(risk,lp,ord,cox_time,event,f,start,threads)
run_eo <- function(f) overall_eo(risk,risk_ord,eo_time,length(fulltime),event,f)
point_cox <- run_cox(matrix(all_one,n,1L))
start <- point_cox[,3:5,drop=FALSE]
point <- cbind(age_discrimination_draw(disc,all_one),run_eo(all_one),point_cox[,1:2])
dimnames(point) <- dimnames(old$point)
print(apply(abs(point-old$point),2,max))
stopifnot(all(is.finite(point)), max(abs(point-old$point))<1e-6)
draws <- array(NA_real_,c(7,5,1000),dimnames=dimnames(old$bootstrap))
checkpoint <- file.path(work,'progress.rds')
if (file.exists(checkpoint)) {
  saved <- readRDS(checkpoint)
  stopifnot(identical(saved$seeds,seeds),identical(saved$hash,hash))
  draws <- saved$draws
}
missing <- which(!is.finite(draws[1,1,]))
# Evaluate the extension first so its paired comparisons can be inspected immediately.
missing <- c(missing[missing>500L],missing[missing<=500L])
for (batch in split(missing,ceiling(seq_along(missing)/10L))) {
  freq <- vapply(batch,function(b) {
    set.seed(seeds[b]);tabulate(sample.int(n,n,replace=TRUE),nbins=n)
  },integer(n))
  cox <- run_cox(freq)
  for (col in seq_along(batch)) {
    f <- freq[,col]
    cox_rows <- (col-1L)*length(fields)+seq_along(fields)
    draws[,,batch[col]] <- cbind(age_discrimination_draw(disc,f),run_eo(f),cox[cox_rows,1:2])
  }
  stopifnot(all(is.finite(draws[,,batch])))
  # Safely replace a disposable checkpoint using an RDS written to completion.
  tmp <- paste0(checkpoint,'.tmp')
  saveRDS(list(draws=draws,seeds=seeds,hash=hash),tmp,compress=FALSE)
  stopifnot(file.rename(tmp,checkpoint))
  message('Computed ',sum(is.finite(draws[1,1,])),'/1000, latest seed index ',tail(batch,1),
          ' at ',format(Sys.time(),'%H:%M:%S'))
}
differences <- apply(abs(draws[,,1:500]-old$bootstrap),2,max)
print(differences)
stopifnot(all(is.finite(draws)),all(differences < c(1e-10,1e-10,1e-9,1e-6,1e-9)))
saveRDS(list(draws=draws,seeds=seeds,hash=hash,prefix_deviation=differences),file.path(work,'complete.rds'))
