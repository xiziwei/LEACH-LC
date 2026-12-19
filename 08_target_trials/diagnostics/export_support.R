#!/usr/bin/env Rscript
if(.Platform$OS.type=='windows')invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
suppressPackageStartupMessages({library(data.table);library(survival);library(splines)})
setDTthreads(1L)
args<-commandArgs(FALSE);script<-normalizePath(sub('^--file=','',args[startsWith(args,'--file=')][1]),winslash='/')
project<-dirname(dirname(script));origin<-file.path(dirname(project),'TTE_short_followup_common_20261113')
source(file.path(project,'R/ccw_weights.R'));source(file.path(project,'R/shared_methods.R'))
z<-prepare_shared(origin);d<-z$d
w<-fit_ipcw(d,z$X,rep(1,nrow(d)))
rows<-list()
for(t in c(365,730.5))for(s in c('All','LEACH','Guideline')){
  flag<-switch(s,All=rep(TRUE,nrow(d)),LEACH=d$L,Guideline=d$G)
  ii<-which(flag & d$end>=t & !is.na(d$ct_day))
  ww<-1/w$p[ii]
  rows[[length(rows)+1L]]<-data.table(population=s,time_days=t,observed_CT_adherent_riskset_N=length(ii),
    weight_mean=mean(ww),weight_p50=unname(quantile(ww,.5)),weight_p95=unname(quantile(ww,.95)),
    weight_p99=unname(quantile(ww,.99)),weight_max=max(ww),ESS=sum(ww)^2/sum(ww^2))
}
out<-rbindlist(rows)
fwrite(out,file.path(project,'tables/weight_support.csv'))
fit_summary<-d[,.(N=.N,lung_cancer_events=sum(status==1 & end<=730.5),death_events=sum(status==2 & end<=730.5),
  CT_within_grace=sum(!is.na(ct_day)),observed_beyond_2y=sum(end>730.5)),by=group]
fwrite(fit_summary,file.path(project,'tables/observed_followup_summary.csv'))
copy_ok<-file.copy(file.path(origin,'validation_checks.csv'),file.path(project,'tables/original_model_validation.csv'),overwrite=TRUE)
stopifnot(copy_ok)
cat('Support at two years:\n');print(out[time_days==730.5])
