#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
argv<-commandArgs(FALSE)
script<-normalizePath(sub('^--file=','',argv[startsWith(argv,'--file=')][1]),winslash='/')
project<-dirname(dirname(script))
fin<-readRDS(file.path(project,'data/final_results.rds'))
cp<-readRDS(file.path(project,'data/bootstrap_checkpoint.rds'))
stopifnot(fin$bootstrap_n==1000L,fin$config$target_N==388858L,
 length(cp$draws)==1000L,all(vapply(cp$draws,`[[`,TRUE,'ok')),identical(fin$config,cp$config))
stopifnot(all(vapply(cp$draws,function(dr)dr$fit_weight_sum+dr$zero_followup_sample_weight==388858L,TRUE)))
tr<-copy(fin$estimates$trials[analysis=='main_2y']);co<-copy(fin$estimates$comparison[analysis=='main_2y'])
a<-tr[metric%in%c('risk_CT','risk_NoCT')]
a[,`:=`(estimate=100*estimate,lower95=100*lower95,upper95=100*upper95,
 action=ifelse(metric=='risk_CT','CT within year 1','No CT in year 1'),selected_N=ifelse(trial=='LEACH',54520L,29667L))]
b<-copy(fin$estimates$absolute[analysis=='main_2y' & year==2 & metric=='per10000'])
setnames(b,'estimate','expected_cases_per10000')
b[,expected_cases:=expected_cases_per10000*388858/10000]
base<-b[policy=='No CT in year 1']$expected_cases_per10000
b[,`:=`(baseline_per10000=base,baseline_cases=base*388858/10000)]
b[,`:=`(additional_per10000=expected_cases_per10000-base,additional_cases=expected_cases-baseline_cases,
 additional_lower95=NA_real_,additional_upper95=NA_real_)]
for(pol in c('Guideline','LEACH-LCS')){
 m<-if(pol=='Guideline')'additional_Guideline'else'additional_LEACH'
 r<-co[year==2 & metric==m]
 stopifnot(abs(b[policy==pol]$additional_cases-r$estimate)<1e-8)
 b[policy==pol,`:=`(additional_lower95=r$lower95/388858*10000,additional_upper95=r$upper95/388858*10000)]
}
bt<-rbindlist(lapply(cp$draws,function(dr){
 ab<-dr$result$main_2y$absolute[year==2];cmp<-dr$result$main_2y$comparison[year==2]
 data.table(seed=dr$seed,N=388858L,noCT_per10000=ab[policy=='No CT in year 1']$per10000,
  guideline_per10000=ab[policy=='Guideline']$per10000,LEACH_per10000=ab[policy=='LEACH-LCS']$per10000,
  delta_G_per10000=cmp$additional_Guideline/388858*10000,delta_L_per10000=cmp$additional_LEACH/388858*10000)
}))
identity_error<-max(abs(bt$guideline_per10000-bt$noCT_per10000-bt$delta_G_per10000),
 abs(bt$LEACH_per10000-bt$noCT_per10000-bt$delta_L_per10000))
stopifnot(identity_error<1e-10)
ci_error<-0
for(pol in b$policy){
 col<-switch(pol,'No CT in year 1'='noCT_per10000','Guideline'='guideline_per10000','LEACH-LCS'='LEACH_per10000')
 ci_error<-max(ci_error,abs(quantile(bt[[col]],c(.025,.975),names=FALSE)-c(b[policy==pol]$lower95,b[policy==pol]$upper95)))
}
stopifnot(ci_error<1e-10,nrow(a)==8L,nrow(b)==3L,!anyDuplicated(bt$seed))
snapshot<-list(A=a,B=b,comparison=co,N=388858L,fit_N=388742L,bootstrap_n=1000L,bootstrap_counts=bt,
 paired_identity_error=identity_error,interval_check_error=ci_error,config=fin$config)
saveRDS(snapshot,file.path(project,'data/figure_points_boot1000.rds'))
fwrite(a[,.(year,trial,selected_N,action,estimate,lower95,upper95)],file.path(project,'tables/panel_A_cumulative_incidence.csv'))
fwrite(b,file.path(project,'tables/panel_B_absolute_cases_with_CI.csv'))
fwrite(bt,file.path(project,'tables/bootstrap_absolute_counts_1000.csv'))
cat('All target-population figure data verified.\n')
print(b[,.(policy,expected_cases_per10000,lower95,upper95,additional_per10000,additional_lower95,additional_upper95)])
