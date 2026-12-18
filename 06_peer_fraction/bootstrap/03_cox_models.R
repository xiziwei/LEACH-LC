# Run from the project code directory. Reuses the frequency-weighted Cox engine
# validated in the age subgroup analysis. Checkpoints keep completed draws on restart.
work <- "tmp/reference_fraction_1000_20261206"
folder <- "evaluation/0924_R_sensitivity_train"
engine <- "evaluation/subgroup_age_20261203/age_cox.cpp"
files <- c(engine,file.path(folder,"reference_cox.cpp"))
source_code <- unlist(lapply(files,readLines,warn=FALSE),use.names=FALSE)
Rcpp::sourceCpp(code=paste(source_code,collapse="\n"), cacheDir=file.path(normalizePath(work),"rcpp"))
d <- readRDS(file.path(work,"data.rds"))
fields <- grep("^R_",names(d),value=TRUE)
risk <- as.matrix(d[fields])
lp <- matrix(log(-log1p(-pmin(pmax(as.numeric(risk),1e-8),1-1e-8))),nrow=nrow(d))
ord <- apply(lp,2,order)
time <- findInterval(d$time5,sort(unique(d$time5[d$event5==1])))
event <- as.integer(d$event5)
groups <- c("Overall","Low","Middle","High")
n <- nrow(d)
fractions <- sub("^R_","",fields)
init <- array(rep(c(1,1,0),4*length(fields)),c(3,4,length(fields)))
threads <- as.integer(Sys.getenv("LEACH_REFERENCE_THREADS","8"))
stock_check <- function(fit,stock,tolerance=2e-7) {
  ref <- t(as.matrix(stock[c("Calibration_slope","ICI")]))
  dim(ref) <- c(2,4,length(fields))
  stopifnot(all(is.finite(fit)),max(abs(as.vector(fit)-as.vector(ref)))<tolerance)
}
run <- function(freq) reference_cox_batch(risk,lp,ord,time,event,freq,init,threads)
point <- run(matrix(1L,n,1L))
init <- point[3:5,,,1,drop=FALSE]
stopifnot(all(is.finite(init)))
if (file.exists(file.path(work,"point.rds"))) stock_check(point[1:2,,,1],readRDS(file.path(work,"point.rds")))
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(20260925L)
seeds <- sample.int(.Machine$integer.max,2000L)[1:1000]
dimnames(point) <- list(c("Calibration_slope","ICI","slope","b1","b2"),groups,fractions,NULL)
slot <- tempfile(tmpdir=work)
blocks <- split(seq_along(seeds),ceiling(seq_along(seeds)/10))
source_hash <- unname(tools::md5sum(c(file.path(work,"data.rds"),files,
                                      file.path(folder,"run_reference_cox_1000.R"))))
block_dir <- file.path(work,"cox_checkpoints",digest::digest(source_hash,algo="md5"))
dir.create(block_dir,showWarnings=FALSE,recursive=TRUE)
for (indices in blocks) {
    ck <- file.path(block_dir,sprintf("cox_%04d.rds",indices[1]))
    if (file.exists(ck)) next
    freq <- vapply(indices,function(i) {
        set.seed(seeds[i])
        tabulate(sample.int(n,n,replace=TRUE),n)
    },integer(n))
    vals <- run(freq)
    if (indices[1]==1L && file.exists(file.path(work,"first_draw.rds")))
        stock_check(vals[1:2,,,1],readRDS(file.path(work,"first_draw.rds")))
    result <- vals[1:2,,,,drop=FALSE]
    stopifnot(all(is.finite(result)))
    saveRDS(result,slot)
    stopifnot(file.rename(slot,ck))
    if (indices[1]==1L || max(indices)%%50L==0L) message("Reference Cox ",max(indices),"/1000  ",Sys.time())
}
draws <- array(NA_real_,c(2,4,length(fields),length(seeds)),dimnames=list(c("Calibration_slope","ICI"),groups,fractions,NULL))
for(indices in blocks) draws[,,,indices] <- readRDS(file.path(block_dir,sprintf("cox_%04d.rds",indices[1])))
stock_check(point[1:2,,,1],readRDS(file.path(work,"point.rds")))
stock_check(draws[,,,1],readRDS(file.path(work,"first_draw.rds")))
saveRDS(list(point=point[1:2,,,1],draws=aperm(draws,c(2,3,1,4)),seeds=seeds),file.path(work,"cox.rds"))
