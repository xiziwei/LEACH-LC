#!/usr/bin/env Rscript
if(.Platform$OS.type=='windows')invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
suppressPackageStartupMessages({library(data.table);library(survival);library(splines);library(Rcpp)})
setDTthreads(1L)
argv<-commandArgs(FALSE);script<-normalizePath(sub('^--file=','',argv[startsWith(argv,'--file=')][1]),winslash='/')
project<-dirname(dirname(script));workspace<-dirname(project);origin<-file.path(workspace,'TTE_short_followup_common_20261113')
for(f in c('ccw_weights.R','shared_methods.R','fast_methods.R','prepare_target.R'))source(file.path(project,'R',f))
Rcpp::sourceCpp(file.path(project,'R/fast_cox.cpp'),cacheDir=file.path(project,'cpp_cache'))
RcppArmadillo::armadillo_set_number_of_omp_threads(1L)
capture_warnings<-function(expr){ws<-character();v<-withCallingHandlers(expr,warning=function(w){ws<<-c(ws,conditionMessage(w));invokeRestart('muffleWarning')});list(value=v,warnings=unique(ws))}
strict<-fit_ipcw
body(strict)<-parse(text=gsub('iter.max = 50','iter.max = 80, eps = 1e-11',paste(deparse(body(fit_ipcw)),collapse='\n'),fixed=TRUE))[[1]]
z<-prepare_full_target(project,origin,workspace)
cp<-readRDS(file.path(project,'data/bootstrap_checkpoint.rds'))
seeds<-vapply(Filter(function(v)isTRUE(v$ok)&&length(v$warnings)>0,cp$draws),`[[`,1L,'seed')
audit_path<-file.path(project,'tables/warning_stability.csv')
prior<-if(file.exists(audit_path))fread(audit_path)else NULL
if(!is.null(prior))stopifnot(all(prior$stable),all(prior$seed%in%seeds))
seeds<-setdiff(seeds,if(is.null(prior))integer()else prior$seed)
out<-if(is.null(prior))list()else list(prior)
for(seed in seeds){
  set.seed(seed);freq<-tabulate(sample.int(nrow(z$target),nrow(z$target),replace=TRUE),nbins=nrow(z$target))
  jf<-which(freq[z$fit_index]>0);jt<-which(freq>0)
  d<-z$fit$d[jf];xx<-z$fit$X[jf,,drop=FALSE];zz<-z$fit$Z[jf,,drop=FALSE];ff<-freq[z$fit_index[jf]]
  dt<-z$target[jt];zt<-z$Ztarget[jt,,drop=FALSE];ft<-freq[jt]
  ww<-capture_warnings(strict(d,xx,ff));max_count_change<-0
  for(s in names(cp$config$specs)){
    sp<-cp$config$specs[[s]]
    mm<-lapply(1:2,function(cause)fit_fast(d,zz,ww$value,ff,cause,sp$horizon,
      drop(z$point_models[[s]][[cause]]$coefficients),sp$tv))
    routing<-copy(dt);if(sp$full)routing[,L:=TRUE]
    pp<-predict_fast(mm[[1]],mm[[2]],zt,routing,ft,(1:sp$horizon)*365.25,sp$tv)
    ans<-summarize_predictions(pp,dt,ft,sp$horizon)
    old<-cp$draws[[as.character(seed)]]$result[[s]]
    max_count_change<-max(max_count_change,abs(ans$trials$expected_CT-old$trials$expected_CT),
      abs(ans$trials$expected_NoCT-old$trials$expected_NoCT),
      abs(ans$comparison$additional_difference-old$comparison$additional_difference))
    if(sp$full){
      for(y in 1:sp$horizon){
        base<-sum(ft*pp$p0[,y]);co<-ans$comparison[year==y]
        actual<-c(base,base+co$additional_Guideline,base+co$additional_LEACH)
        prior<-old$absolute[year==y][match(c('No CT in year 1','Guideline','LEACH-LCS'),policy)]$expected_cases
        max_count_change<-max(max_count_change,abs(actual-prior))
      }
    }
  }
  out[[as.character(seed)]]<-data.table(seed=seed,max_count_change=max_count_change,
    strict_warning=paste(ww$warnings,collapse=' | '),stable=max_count_change<.01&&length(ww$warnings)==0L)
  fwrite(rbindlist(out),audit_path)
  cat('Seed',seed,'max count change',max_count_change,'\n');flush.console()
  rm(d,xx,zz,dt,zt,ww,mm,pp);invisible(gc())
}
ans<-if(length(out))rbindlist(out)else data.table(seed=integer(),max_count_change=numeric(),strict_warning=character(),stable=logical())
stopifnot(all(ans$stable))
fwrite(ans,audit_path)
cat('Audited warning samples:',nrow(ans),'\n')
