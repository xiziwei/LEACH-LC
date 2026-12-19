#!/usr/bin/env Rscript
if(.Platform$OS.type=='windows')invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
Sys.setenv(TZ='Asia/Shanghai',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
argv<-commandArgs(FALSE)
script<-normalizePath(sub('^--file=','',argv[startsWith(argv,'--file=')][1]),winslash='/')
project<-dirname(dirname(script));workspace<-dirname(project)
origin<-file.path(workspace,'TTE_short_followup_common_20261113')
code_dir<-file.path(project,'R')
arg<-function(k,d){a<-commandArgs(TRUE);v<-a[startsWith(a,paste0('--',k,'='))];if(length(v))sub(paste0('^--',k,'='),'',v[1])else d}
B<-as.integer(arg('bootstrap','1000'));workers<-as.integer(arg('workers','8'))
stopifnot(B>=1L,B<=1000L,workers>=1L)
suppressPackageStartupMessages({library(data.table);library(survival);library(splines);library(Rcpp)})
setDTthreads(1L)
for(f in c('ccw_weights.R','shared_methods.R','fast_methods.R','prepare_target.R'))source(file.path(code_dir,f))
Rcpp::sourceCpp(file.path(code_dir,'fast_cox.cpp'),cacheDir=file.path(project,'cpp_cache'))
RcppArmadillo::armadillo_set_number_of_omp_threads(1L)
cpp_loader<-list.files(file.path(project,'cpp_cache'),pattern='^fast_cox\\.cpp\\.R$',recursive=TRUE,full.names=TRUE)
stopifnot(length(cpp_loader)==1L)
logmsg<-function(...){v<-paste(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),paste0(...,collapse=''));cat(v,'\n');flush.console();cat(v,'\n',file=file.path(project,'run_log.txt'),append=TRUE)}
atomic<-function(x,path){tmp<-paste0(path,'.tmp');saveRDS(x,tmp);stopifnot(file.copy(tmp,path,overwrite=TRUE));unlink(tmp)}
capture_warnings<-function(expr){ws<-character();v<-withCallingHandlers(expr,warning=function(w){ws<<-c(ws,conditionMessage(w));invokeRestart('muffleWarning')});list(value=v,warnings=unique(ws))}
z<-prepare_full_target(project,origin,workspace)
dat<-z$fit$d;X<-z$fit$X;Z<-z$fit$Z;target<-z$target;ZT<-z$Ztarget;fit_index<-z$fit_index
initials<-z$point_models
specs<-list(main_2y=list(horizon=2,tv=FALSE,full=TRUE),main_3y=list(horizon=3,tv=FALSE,full=FALSE),time_varying_2y=list(horizon=2,tv=TRUE,full=FALSE))
config<-list(target_N=388858L,fit_N=388742L,zero_followup_N=116L,grace=365,admin='2024-12-31',lookback=0,
 competing_death=TRUE,threshold=z$fit$metadata$cutoff,seed=2026111302L,specs=specs,
 source_md5=z$manifest$md5,outcome_covariates=z$source_point$config$outcome_covariates,
 standardization='All validation participants including zero follow-up; models fitted using positive observed follow-up only')

predict_summary<-function(mm,zt,dt,ft,spec,keep=FALSE){
  routing<-copy(dt)
  if(spec$full)routing[,L:=TRUE]
  pp<-predict_fast(mm[[1]],mm[[2]],zt,routing,ft,(1:spec$horizon)*365.25,spec$tv)
  ans<-summarize_predictions(pp,dt,ft,spec$horizon)
  if(spec$full){
    stopifnot(identical(pp$index,seq_len(nrow(dt))))
    ans$absolute<-rbindlist(lapply(1:spec$horizon,function(y){
      c0<-sum(ft*pp$p0[,y]);dl<-ans$comparison[year==y]$additional_LEACH;dg<-ans$comparison[year==y]$additional_Guideline
      v<-c(c0,c0+dg,c0+dl)
      data.table(horizon=spec$horizon,year=y,policy=c('No CT in year 1','Guideline','LEACH-LCS'),
        expected_cases=v,per10000=v/sum(ft)*10000)
    }))
  }
  if(keep)ans$predictions<-pp
  ans
}
pointfile<-file.path(project,'data/point_results.rds')
if(file.exists(pointfile)){
  point<-readRDS(pointfile);stopifnot(identical(point$config,config))
}else{
  allspecs<-c(specs,list(main_5y_control=list(horizon=5,tv=FALSE,full=FALSE)))
  point<-list(config=config,results=list())
  for(s in names(allspecs)){
    point$results[[s]]<-predict_summary(initials[[s]],ZT,target,rep(1,nrow(target)),allspecs[[s]],keep=s=='main_2y')
  }
  oldpred<-z$source_point$results$main_2y$predictions
  pp<-point$results$main_2y$predictions
  agreement<-max(abs(pp$p0[fit_index[oldpred$index],]-oldpred$p0),abs(pp$p1[fit_index[oldpred$index],]-oldpred$p1))
  stopifnot(agreement<1e-12)
  point$checks<-list(design_error=z$design_error,existing_prediction_error=agreement,
    target_N=nrow(target),fit_N=nrow(dat),selected_LEACH=sum(target$L),selected_Guideline=sum(target$G))
  point$results$main_2y$predictions<-NULL
  atomic(point,pointfile)
  fwrite(data.table(check=names(point$checks),value=unlist(point$checks)),file.path(project,'tables/point_validation.csv'))
}
for(component in c('trials','comparison','absolute')){
  tab<-rbindlist(lapply(names(point$results),function(s){v<-copy(point$results[[s]][[component]]);if(is.null(v))return(NULL);v[,analysis:=s];v}),fill=TRUE)
  fwrite(tab,file.path(project,'tables',paste0('point_',component,'.csv')))
}
logmsg('Target N=',nrow(target),'; fitting N=',nrow(dat),'; LEACH=',sum(target$L),'; guideline=',sum(target$G))
print(point$results$main_2y$comparison[year==2])
print(point$results$main_2y$absolute[year==2])
rm(z);invisible(gc())

boot_one<-function(seed){
  started<-proc.time()[3]
  tryCatch({
    invisible(gc());set.seed(seed)
    freq<-tabulate(sample.int(nrow(target),nrow(target),replace=TRUE),nbins=nrow(target))
    jf<-which(freq[fit_index]>0);jt<-which(freq>0)
    d<-dat[jf];x<-X[jf,,drop=FALSE];zf<-Z[jf,,drop=FALSE];ff<-freq[fit_index[jf]]
    dt<-target[jt];zt<-ZT[jt,,drop=FALSE];ft<-freq[jt]
    zz<-capture_warnings({
      w<-fit_ipcw(d,x,ff);w$X<-NULL;rm(x);invisible(gc())
      ans<-lapply(names(specs),function(s){
        sp<-specs[[s]]
        mm<-lapply(1:2,function(cause)fit_fast(d,zf,w,ff,cause,sp$horizon,
          initial=drop(initials[[s]][[cause]]$coefficients),time_varying=sp$tv))
        predict_summary(mm,zt,dt,ft,sp)
      })
      names(ans)<-names(specs);ans
    })
    list(ok=TRUE,seed=seed,result=zz$value,warnings=zz$warnings,fit_weight_sum=sum(ff),
      zero_followup_sample_weight=sum(freq)-sum(ff),elapsed=unname(proc.time()[3]-started))
  },error=function(e)list(ok=FALSE,seed=seed,error=conditionMessage(e),elapsed=unname(proc.time()[3]-started)))
}
checkpoint<-file.path(project,'data/bootstrap_checkpoint.rds');draws<-list()
if(file.exists(checkpoint)){old<-readRDS(checkpoint);stopifnot(identical(old$config,config));draws<-old$draws;rm(old)}
set.seed(config$seed);seeds<-sample.int(.Machine$integer.max,1000)
ok<-names(draws)[vapply(draws,function(x)isTRUE(x$ok),TRUE)]
pending<-seeds[seq_len(B)][!as.character(seeds[seq_len(B)])%in%ok]
logmsg('Bootstrap requested=',B,'; saved=',length(ok),'; workers=',workers)
cl<-NULL
if(length(pending)&&workers>1){
  cl<-parallel::makePSOCKcluster(min(workers,length(pending)))
  parallel::clusterExport(cl,c('dat','X','Z','target','ZT','fit_index','code_dir','cpp_loader','initials','specs','capture_warnings','predict_summary','boot_one'),envir=.GlobalEnv)
  invisible(parallel::clusterEvalQ(cl,{
    Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    suppressPackageStartupMessages({library(data.table);library(survival);library(splines);library(Rcpp)});setDTthreads(1L)
    source(file.path(code_dir,'ccw_weights.R'));source(file.path(code_dir,'shared_methods.R'));source(file.path(code_dir,'fast_methods.R'));source(cpp_loader);NULL
  }))
}
tryCatch(for(chunk in split(pending,ceiling(seq_along(pending)/workers))){
  ans<-if(is.null(cl))lapply(chunk,boot_one)else parallel::parLapply(cl,chunk,boot_one)
  for(j in seq_along(chunk))draws[[as.character(chunk[j])]]<-ans[[j]]
  atomic(list(config=config,draws=draws),checkpoint)
  logmsg('Completed ',sum(vapply(draws,function(x)isTRUE(x$ok),TRUE)),'/',B,
    '; failed=',sum(!vapply(draws,function(x)isTRUE(x$ok),TRUE)),
    '; median seconds=',round(median(vapply(ans,`[[`,1,'elapsed')),1))
  if(any(!vapply(ans,function(x)isTRUE(x$ok),TRUE)))stop('Failed sample retained; resume the same seed after resolving the error')
},finally=if(!is.null(cl))parallel::stopCluster(cl))
if(B<1000L){logmsg('Pilot checkpoint saved');quit(save='no')}
stopifnot(length(draws)==1000L,all(vapply(draws,`[[`,TRUE,'ok')))
estimates<-list()
for(component in c('trials','comparison','absolute')){
  idcols<-c('analysis','horizon','year',switch(component,trials='trial',absolute='policy',NULL))
  p<-rbindlist(lapply(names(specs),function(s){v<-copy(point$results[[s]][[component]]);if(is.null(v))return(NULL);v[,analysis:=s];v}),fill=TRUE)
  bs<-rbindlist(lapply(draws,function(dr)rbindlist(lapply(names(specs),function(s){v<-copy(dr$result[[s]][[component]]);if(is.null(v))return(NULL);v[,`:=`(analysis=s,seed=dr$seed)];v}),fill=TRUE)))
  measures<-setdiff(names(p),idcols)
  long<-melt(bs,id.vars=c(idcols,'seed'),measure.vars=measures,variable.name='metric')
  stopifnot(all(is.finite(long$value)))
  ci<-long[,.(lower95=quantile(value,.025),upper95=quantile(value,.975),bootstrap_n=.N),by=c(idcols,'metric')]
  est<-merge(melt(p,id.vars=idcols,measure.vars=measures,variable.name='metric',value.name='estimate'),ci,by=c(idcols,'metric'))
  estimates[[component]]<-est;fwrite(est,file.path(project,'tables',paste0(component,'_estimates_1000.csv')))
}
warnings<-rbindlist(lapply(draws,function(x)data.table(seed=x$seed,warning=x$warnings)),fill=TRUE)
fwrite(warnings,file.path(project,'tables/bootstrap_warnings.csv'))
atomic(list(config=config,point=point$results,estimates=estimates,bootstrap_n=1000L,warnings=warnings),file.path(project,'data/final_results.rds'))
logmsg('Completed all 1000 paired target-population samples; warning records=',nrow(warnings))
