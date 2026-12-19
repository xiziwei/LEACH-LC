# Rscript --vanilla run_bootstrap.R [workers=3] [first=1] [last=1000]
# Use exactly the main two-year TTE and its paired participant bootstrap.
# Aggregate results only. No changes to the original TTE or census files.
if(.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
Sys.setenv(TZ="Asia/Shanghai",OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
suppressPackageStartupMessages({library(data.table);library(survival);library(splines);library(Rcpp)})
setDTthreads(1L)
cfg <- as.integer(commandArgs(TRUE))
workers <- if(length(cfg)>=1)cfg[1] else 3L
first <- if(length(cfg)>=2)cfg[2] else 1L
last <- if(length(cfg)>=3)cfg[3] else 1000L
stopifnot(workers>=1,first>=1,last<=1000,first<=last)
path <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
dest <- dirname(normalizePath(path,winslash="/"))
out <- dirname(dest)
root <- dirname(out)
project <- file.path(root,"TTE_target388858_20261117")
origin <- file.path(root,"TTE_short_followup_common_20261113")
src <- file.path(project,"R")
bdir <- file.path(dest,"draws")
dir.create(bdir,showWarnings=FALSE)
logfile <- file.path(dest,sprintf("progress_%04d_%04d.log",first,last))
logmsg <- function(...) {
  txt <- paste(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),paste0(...,collapse=""),"\n")
  cat(txt,file=logfile,append=TRUE);cat(txt);flush.console()
}
cp <- readRDS(file.path(project,"data/bootstrap_checkpoint.rds"))
set.seed(cp$config$seed)
seeds <- sample.int(.Machine$integer.max,1000L)
stopifnot(length(cp$draws)==1000,all(as.character(seeds)%in%names(cp$draws)))
ref <- rbindlist(lapply(seeds,function(s) {
  b <- cp$draws[[as.character(s)]]
  stopifnot(b$ok,b$seed==s)
  q <- b$result$main_2y$absolute[year==2]
  a <- b$result$main_2y$trials[year==2]
  data.table(seed=s,ref_g=q[policy=="Guideline",expected_cases],
             ref_l=q[policy=="LEACH-LCS",expected_cases],ref_0=q[policy=="No CT in year 1",expected_cases],
             ng=a[trial=="Guideline",N],nl=a[trial=="LEACH",N])
}))
rm(cp)
manifest <- fread(file.path(project,"input_manifest.csv"))
stopifnot(all(unname(tools::md5sum(manifest$file))==manifest$md5))
census <- fread(file.path(out,"census_2020.csv"))
stopifnot(all(census$age==18:90),all(census$total==census$men+census$women),
          sum(census$men)==675049,sum(census$women)==662000)
cell_id <- function(age,sex) as.integer(findInterval(age,c(18,seq(25,85,5))) + 14L*sex)
sums <- function(x,h) as.numeric(rowsum(x,h,reorder=TRUE))
pop <- sums(c(census$men,census$women),cell_id(rep(census$age,2),rep(0:1,each=nrow(census))))
stopifnot(length(pop)==28,sum(pop)==1337049)
version <- paste(c("paired_v1",manifest$md5,tools::md5sum(file.path(out,"census_2020.csv")),
                   tools::md5sum(file.path(src,"prepare_target.R"))),collapse="_")
read_draw <- function(k) file.path(bdir,sprintf("%04d_%d.rds",k,seeds[k]))
pending <- Filter(function(k) {
  f <- read_draw(k)
  if(!file.exists(f)) return(TRUE)
  x <- readRDS(f)
  stopifnot(x$seed==seeds[k],x$version==version)
  FALSE
},seq.int(first,last))
if(!length(pending)) {logmsg("All requested draws are complete");quit(save="no")}
logmsg("Starting ",length(pending)," paired replicates, workers=",workers)
scratch <- tempfile("district_B_")
dir.create(file.path(scratch,"tables"),recursive=TRUE)
dir.create(file.path(scratch,"R"))
for(f in c("ccw_weights.R","shared_methods.R","fast_methods.R","fast_cox.cpp","prepare_target.R")){
  stopifnot(file.copy(file.path(src,f),file.path(scratch,"R",f)))
  if(endsWith(f,".R"))source(file.path(src,f))
}
loader <- list.files(file.path(project,"cpp_cache"),pattern="^fast_cox[.]cpp[.]R$",recursive=TRUE,full.names=TRUE)
if(length(loader)!=1L || !file.exists(file.path(dirname(loader),"sourceCpp_2.dll"))) {
  Rcpp::sourceCpp(file.path(scratch,"R","fast_cox.cpp"),cacheDir=scratch)
  loader <- list.files(scratch,pattern="^fast_cox[.]cpp[.]R$",recursive=TRUE,full.names=TRUE)
}
stopifnot(length(loader)==1)
source(loader)
RcppArmadillo::armadillo_set_number_of_omp_threads(1L)
z <- prepare_full_target(scratch,origin,root)
dat <- z$fit$d[,.(ct_day,end,status,group)]
X <- z$fit$X
Z <- z$Ztarget
ix <- z$fit_index
initial <- lapply(z$point_models$main_2y,function(m)drop(m$coefficients))
target <- z$target[,.(L,G,group,cell=cell_id(age,gender))]
stopifnot(nrow(target)==388858L,length(ix)==388742L,max(abs(Z[ix,]-z$fit$Z))<1e-12,
          all(tabulate(target$cell)==fread(file.path(out,"age_sex_projection.csv"))$validation))
# Keep the original matrix values, including their floating point rounding.
Z[ix,] <- z$fit$Z
rm(z);invisible(gc())
metrics <- function(dt,ft,pp){
  stopifnot(length(ft)==nrow(dt),sum(ft)==388858L,identical(pp$index,seq_along(ft)))
  h <- dt$cell
  denom <- sums(ft,h)
  stopifnot(length(denom)==28L,min(denom)>0)
  weights <- ft*(pop/denom)[h]
  stopifnot(max(abs(sums(weights,h)-pop))<1e-6)
  p0 <- pp$p0[,1]
  increment <- pp$p1[,1]-p0
  g <- p0+dt$G*increment
  l <- p0+dt$L*increment
  ng <- sum(weights*dt$G); nl <- sum(weights*dt$L)
  yg <- sum(weights*g); yl <- sum(weights*l); y0 <- sum(weights*p0)
  stopifnot(abs(sum(weights*(dt$L-dt$G)*increment)-(yl-yg))<1e-7)
  c(CT_guideline=ng,CT_LEACH=nl,net_CT_people=nl-ng,cases_no_first_year_CT=y0,
    cases_guideline=yg,cases_LEACH=yl,net_diagnoses=yl-yg,
    net_per_10000=(yl-yg)*1e4/sum(pop),percent_over_guideline=100*(yl/yg-1),
    net_CT_people_per_net_diagnosis=(nl-ng)/(yl-yg),
    unstd_G=sum(ft*g),unstd_L=sum(ft*l),unstd_0=sum(ft*p0),
    sample_G=sum(ft*dt$G),sample_L=sum(ft*dt$L),min_cell=min(denom))
}
one <- function(k,strict=FALSE) {
  start <- proc.time()[3]; s <- seeds[k]; warnings <- character()
  set.seed(s)
  freq <- tabulate(sample.int(nrow(target),nrow(target),replace=TRUE),nbins=nrow(target))
  jf <- which(freq[ix]>0); jt <- which(freq>0)
  ff <- freq[ix[jf]]; ft <- freq[jt]
  d <- dat[jf]; dt <- target[jt]
  vals <- withCallingHandlers({
    fitfun <- fit_ipcw
    if(strict){
      body(fitfun) <- parse(text=gsub("iter.max = 50","iter.max = 80, eps = 1e-11",
                              paste(deparse(body(fit_ipcw)),collapse="\n"),fixed=TRUE))[[1]]
    }
    w <- fitfun(d,X[jf,,drop=FALSE],ff);w$X <- NULL
    zf <- Z[ix[jf],,drop=FALSE]
    w0 <- sapply(c(seq(0,365,length.out=13)[1:12],365),function(t)pmin(noct_weights(w,t),Inf))
    w1 <- pmin(1/w$p,Inf)
    mm <- lapply(1:2,function(cause) ccw_cox_cpp(zf,d$end,as.integer(d$status),d$ct_day,
      as.integer(d$group),w0,w1,ff,cause,2*365.25,initial[[cause]],FALSE))
    rm(w0,w1,zf,w)
    route <- list(L=rep(TRUE,length(ft)),G=dt$G,group=dt$group)
    pp <- predict_fast(mm[[1]],mm[[2]],Z[jt,,drop=FALSE],route,ft,2*365.25,FALSE)
    metrics(dt,ft,pp)
  },warning=function(e){warnings<<-unique(c(warnings,conditionMessage(e)));invokeRestart("muffleWarning")})
  err <- max(abs(vals[c("unstd_G","unstd_L","unstd_0")]-c(ref$ref_g[k],ref$ref_l[k],ref$ref_0[k])))
  stopifnot(all(is.finite(vals)),err<if(strict)1e-4 else 1e-6,
            vals["sample_G"]==ref$ng[k],vals["sample_L"]==ref$nl[k])
  list(index=k,seed=s,version=version,values=vals,check=err,warnings=warnings,
       seconds=unname(proc.time()[3]-start))
}
work <- function(k) {
  invisible(gc())
  if(file.exists(read_draw(k))) {
    existing <- readRDS(read_draw(k))
    stopifnot(existing$version==version,existing$seed==seeds[k])
    return(c(k,existing$seconds,existing$check,length(existing$warnings)))
  }
  a <- one(k)
  if(length(a$warnings)) {invisible(gc());a$strict <- one(k,TRUE)}
  f <- read_draw(k)
  tmp <- paste0(f,".",Sys.getpid(),".tmp")
  saveRDS(a,tmp)
  stopifnot(file.rename(tmp,f))
  c(k,a$seconds,a$check,length(a$warnings))
}
cl <- NULL
workers <- min(workers,length(pending))
if(workers>1L){
  cl <- parallel::makePSOCKcluster(workers,master="127.0.0.1",setup_timeout=25)
  parallel::clusterExport(cl,c("src","loader","dat","X","Z","ix","initial","target","pop","seeds","ref",
                                "sums","metrics","one","read_draw","work","version","bdir"),envir=.GlobalEnv)
  invisible(parallel::clusterEvalQ(cl,{
    Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
    suppressPackageStartupMessages({library(data.table);library(survival);library(splines);library(Rcpp)})
    setDTthreads(1L);RcppArmadillo::armadillo_set_number_of_omp_threads(1L)
    source(file.path(src,"ccw_weights.R"));source(file.path(src,"fast_methods.R"));source(loader)
    NULL
  }))
  rm(dat,X,Z,target);invisible(gc())
}
logmsg("Prepared inputs, starting refits")
tryCatch({
  for(chunk in split(pending,ceiling(seq_along(pending)/(workers*2)))){
    a <- if(is.null(cl))lapply(chunk,work) else parallel::parLapplyLB(cl,chunk,work)
    m <- do.call(rbind,a)
    logmsg("Up to index ",max(chunk),", median seconds ",round(median(m[,2]),1),
           ", maximum check error ",signif(max(m[,3]),3),", warnings ",sum(m[,4]))
  }
},finally=if(!is.null(cl))parallel::stopCluster(cl))
logmsg("Completed requested draws")
