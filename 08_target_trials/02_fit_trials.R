# Two-year primary and three-year secondary refits; 1000 paired person bootstraps.
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
suppressPackageStartupMessages({library(data.table);library(survival);library(splines);library(Rcpp)})
setDTthreads(1L)
args<-commandArgs(FALSE);folder<-dirname(normalizePath(sub('^--file=','',args[startsWith(args,'--file=')][1]),winslash='/'))
arg<-function(key,default){a<-commandArgs(TRUE);z<-a[startsWith(a,paste0('--',key,'='))];if(length(z))sub(paste0('^--',key,'='),'',z[1])else default}
B<-as.integer(arg('bootstrap','1000'));workers<-as.integer(arg('workers','6'))
stopifnot(B>0,B<=1000,workers>0)
source(file.path(folder,'ccw_weights.R'));source(file.path(folder,'shared_methods.R'));source(file.path(folder,'fast_methods.R'))
Rcpp::sourceCpp(file.path(folder,'fast_cox.cpp'),cacheDir=file.path(folder,'cpp_cache'))
RcppArmadillo::armadillo_set_number_of_omp_threads(1L)
cpp_loader<-list.files(file.path(folder,'cpp_cache'),pattern='^fast_cox\\.cpp\\.R$',recursive=TRUE,full.names=TRUE)
stopifnot(length(cpp_loader)==1L)
logmsg<-function(...){s<-paste(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),paste0(...,collapse=''));cat(s,'\n');flush.console();cat(s,'\n',file=file.path(folder,'run_log.txt'),append=TRUE)}
atomic<-function(x,path){tmp<-paste0(path,'.tmp');saveRDS(x,tmp);stopifnot(file.copy(tmp,path,overwrite=TRUE));unlink(tmp)}
capture_warnings<-function(expr){ws<-character();x<-withCallingHandlers(expr,warning=function(w){ws<<-c(ws,conditionMessage(w));invokeRestart('muffleWarning')});list(value=x,warnings=unique(ws))}
z<-prepare_shared(folder);dat<-z$d;X<-z$X;Z<-z$Z
specs<-list(main_2y=list(horizon=2,tv=FALSE),main_3y=list(horizon=3,tv=FALSE),time_varying_2y=list(horizon=2,tv=TRUE))
code_files<-c('ccw_weights.R','shared_methods.R','fast_methods.R','fast_cox.cpp')
config<-list(data_md5=unname(tools::md5sum(file.path(folder,'analysis_data.rds'))),
 code_md5=unname(tools::md5sum(file.path(folder,code_files))),specs=specs,cutoff=z$metadata$cutoff,
 N=nrow(dat),grace=365,admin='2024-12-31',lookback=0,competing_death=TRUE,
 outcome_covariates='age, sex, smoking status, log(1+pack-years), BMI, numeric education, COPD, calendar natural spline (3 df)',
 outcome_model='IPCW cause-specific Cox; four eligibility strata, common CT coefficient; sensitivity CT coefficient changes after day 365',
 integration='Exponential hazard jumps, cause allocation proportional to cause-specific jumps',seed=2026111302)

run_spec<-function(d,x,z,freq,w,spec,initial=NULL,keep=FALSE){
  mm<-lapply(1:2,function(cause)fit_fast(d,z,w,freq,cause,spec$horizon,
    initial=if(is.null(initial))numeric()else drop(initial[[cause]]$coefficients),time_varying=spec$tv))
  pred<-predict_fast(mm[[1]],mm[[2]],z,d,freq,(1:spec$horizon)*365.25,time_varying=spec$tv)
  ans<-summarize_predictions(pred,d,freq,spec$horizon)
  if(keep){ans$models<-mm;ans$predictions<-pred}
  ans
}
pointfile<-file.path(folder,'point_results.rds')
if(file.exists(pointfile)){
  point<-readRDS(pointfile);stopifnot(isTRUE(all.equal(config,point$config)))
}else{
  logmsg('Fitting common weights, N=',nrow(dat),'; LEACH=',sum(dat$L),'; guideline=',sum(dat$G))
  ww<-capture_warnings(fit_ipcw(dat,X,rep(1,nrow(dat))));w<-ww$value
  point<-list(config=config,results=list(),warnings=ww$warnings)
  allspecs<-c(specs,list(main_5y_control=list(horizon=5,tv=FALSE)))
  for(s in names(allspecs)){
    t<-proc.time()[3];zz<-capture_warnings(run_spec(dat,X,Z,rep(1,nrow(dat)),w,allspecs[[s]],keep=TRUE))
    point$results[[s]]<-zz$value;point$warnings<-unique(c(point$warnings,zz$warnings))
    logmsg(s,': ',round(proc.time()[3]-t,1),' seconds; additional difference=',round(tail(zz$value$comparison$additional_difference,1),3))
  }
  support<-list();decomp<-list();coefs<-list();diag<-list()
  for(y in c(1,2,3,5))for(a in 0:1)for(s in c('Guideline','LEACH')){
    flag<-if(s=='Guideline')dat$G else dat$L
    at<-flag&dat$end>=365.25*y&if(a==0)is.na(dat$ct_day)else !is.na(dat$ct_day)
    wt<-if(a==0)noct_weights(w,365)else 1/w$p
    v<-wt[at];support[[length(support)+1L]]<-data.table(trial=s,year=y,action=a,N=sum(at),ESS=sum(v)^2/sum(v*v),max_weight=max(v))
  }
  for(s in names(point$results)){
    p<-point$results[[s]]$predictions;i<-p$index;k<-ncol(p$p0)
    dd<-data.table(group=dat$group[i],p0=p$p0[,k],p1=p$p1[,k],L=dat$L[i],G=dat$G[i])
    decomp[[s]]<-dd[,.(N=.N,mean_p0=mean(p0),mean_p1=mean(p1),LEACH_extra=sum(L*(p1-p0)),Guideline_extra=sum(G*(p1-p0)),difference=sum((L-G)*(p1-p0))),by=group][,analysis:=s]
    for(cause in 1:2){b<-drop(point$results[[s]]$models[[cause]]$coefficients);na<-length(b)-ncol(Z)
      coefs[[paste(s,cause)]]<-data.table(analysis=s,cause=cause,term=c(if(na==1)'CT'else c('CT_first_year','CT_after_year_one'),colnames(Z)),coefficient=b,HR=exp(b))}
  }
  for(g in levels(dat$group)){
    at<-dat$group==g&dat$end>365&!is.na(dat$ct_day);v<-1/w$p[at]
    diag[[g]]<-data.table(group=g,N=sum(at),mean=mean(v),p50=quantile(v,.5),p95=quantile(v,.95),p99=quantile(v,.99),max=max(v),ESS=sum(v)^2/sum(v*v))
  }
  fwrite(rbindlist(support),file.path(folder,'followup_support.csv'))
  fwrite(rbindlist(decomp),file.path(folder,'group_decomposition.csv'))
  fwrite(rbindlist(coefs),file.path(folder,'outcome_coefficients.csv'))
  fwrite(rbindlist(diag),file.path(folder,'weight_diagnostics.csv'))
  point$session<-capture.output(sessionInfo());atomic(point,pointfile)
  rm(w,ww,zz);invisible(gc())
}
for(component in c('trials','comparison')){
  zz<-rbindlist(lapply(names(point$results),function(s){a<-copy(point$results[[s]][[component]]);a[,analysis:=s];a}))
  fwrite(zz,file.path(folder,paste0('point_',component,'.csv')))
}
initials<-lapply(point$results[names(specs)],`[[`,'models')
set.seed(config$seed);seeds<-sample.int(.Machine$integer.max,1000)
boot_one<-function(seed){
  tryCatch({
    invisible(gc())
    set.seed(seed);freq<-tabulate(sample.int(nrow(dat),nrow(dat),replace=TRUE),nbins=nrow(dat));i<-which(freq>0)
    d<-dat[i];x<-X[i,,drop=FALSE];z<-Z[i,,drop=FALSE];ff<-freq[i]
    zz<-capture_warnings({w<-fit_ipcw(d,x,ff);w$X<-NULL;rm(x);invisible(gc());lapply(names(specs),function(s)run_spec(d,NULL,z,ff,w,specs[[s]],initials[[s]]))})
    names(zz$value)<-names(specs)
    list(ok=TRUE,seed=seed,result=zz$value,warnings=zz$warnings)
  },error=function(e)list(ok=FALSE,seed=seed,error=conditionMessage(e)))
}
checkpoint<-file.path(folder,'bootstrap_checkpoint.rds');draws<-list()
if(file.exists(checkpoint)){old<-readRDS(checkpoint);stopifnot(isTRUE(all.equal(old$config,config)));draws<-old$draws}
draws<-draws[intersect(names(draws),as.character(seeds[seq_len(B)]))]
ok_names<-names(draws)[vapply(draws,function(x)isTRUE(x$ok),TRUE)]
failed<-Filter(function(x)!isTRUE(x$ok),draws)
if(length(failed))fwrite(rbindlist(lapply(failed,function(x)data.table(seed=x$seed,error=x$error))),file.path(folder,'retried_execution_errors.csv'))
pending<-seeds[seq_len(B)][!as.character(seeds[seq_len(B)])%in%ok_names]
logmsg('Bootstrap requested=',B,'; saved=',length(ok_names),'; retry=',length(failed),'; workers=',workers)
cl<-NULL
if(length(pending)&&workers>1){
  cl<-parallel::makePSOCKcluster(min(workers,length(pending)))
  parallel::clusterExport(cl,c('dat','X','Z','folder','cpp_loader','specs','initials','run_spec','capture_warnings','boot_one'),envir=.GlobalEnv)
  invisible(parallel::clusterEvalQ(cl,{
    suppressPackageStartupMessages({library(data.table);library(survival);library(splines);library(Rcpp)});setDTthreads(1L)
    source(file.path(folder,'ccw_weights.R'));source(file.path(folder,'shared_methods.R'));source(file.path(folder,'fast_methods.R'))
    source(cpp_loader);NULL
  }))
}
tryCatch(for(chunk in split(pending,ceiling(seq_along(pending)/max(workers,1)))){
  zz<-if(is.null(cl))lapply(chunk,boot_one)else parallel::parLapply(cl,chunk,boot_one)
  for(j in seq_along(chunk))draws[[as.character(chunk[j])]]<-zz[[j]]
  atomic(list(config=config,draws=draws),checkpoint)
  logmsg('Bootstrap ',length(draws),'/',B,'; failures=',sum(!vapply(draws,`[[`,TRUE,'ok')))
  if(any(!vapply(zz,`[[`,TRUE,'ok')))stop('Bootstrap failure retained in checkpoint; no failed draw discarded')
},finally=if(!is.null(cl))parallel::stopCluster(cl))
if(B<1000){logmsg('Pilot completed; resume with --bootstrap=1000');quit(save='no')}
stopifnot(length(draws)==1000,all(vapply(draws,`[[`,TRUE,'ok')))
tables<-list()
for(component in c('trials','comparison')){
  idcols<-c('analysis','horizon','year',if(component=='trials')'trial')
  p<-rbindlist(lapply(names(specs),function(s){a<-copy(point$results[[s]][[component]]);a[,analysis:=s];a}))
  b<-rbindlist(lapply(draws,function(dr)rbindlist(lapply(names(specs),function(s){a<-copy(dr$result[[s]][[component]]);a[,`:=`(analysis=s,seed=dr$seed)];a}))))
  measures<-setdiff(names(p),idcols)
  long<-melt(b,id.vars=c(idcols,'seed'),measure.vars=measures,variable.name='metric')
  stopifnot(all(is.finite(long$value)))
  ci<-long[,.(lower95=quantile(value,.025),upper95=quantile(value,.975),bootstrap_n=.N),by=c(idcols,'metric')]
  est<-merge(melt(p,id.vars=idcols,measure.vars=measures,variable.name='metric',value.name='estimate'),ci,by=c(idcols,'metric'))
  tables[[component]]<-est;fwrite(est,file.path(folder,paste0(component,'_estimates_1000.csv')))
}
warnings<-rbindlist(lapply(draws,function(x)data.table(seed=x$seed,warning=x$warnings)),fill=TRUE)
fwrite(warnings,file.path(folder,'bootstrap_warnings.csv'))
atomic(list(config=config,point=point$results,estimates=tables,bootstrap_n=1000,warnings=warnings,session=capture.output(sessionInfo())),file.path(folder,'final_results.rds'))
logmsg('Completed 1000 paired bootstraps; warning records=',nrow(warnings))
