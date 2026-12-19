# Statistical orchestration only: all Markov probabilities and CIF predictions
# are evaluated by the installed TreeAge engine, never propagated in R.
suppressPackageStartupMessages({library(data.table);library(xml2);library(jsonlite)})
args<-commandArgs(trailingOnly=TRUE)
root<-normalizePath('leach_econ_stage_input_treeage_20261025',winslash='/',mustWork=TRUE)
tag<-if(length(args))args[1] else format(Sys.time(),'%Y%m%d_%H%M%S')
work<-file.path(root,'results',paste0('calibration_',tag));dir.create(work,recursive=TRUE,showWarnings=FALSE)
master<-file.path(root,'models/LEACH_stage_input_calibration_uncalibrated_v1.trex')
runner<-file.path(root,'scripts/treeage_stage_cohort_batch.ps1')
pwsh<-file.path(Sys.getenv('WINDIR'),'System32/WindowsPowerShell/v1.0/powershell.exe')
profiles<-fread(file.path(root,'data/individual_profiles.csv'))
targets<-fread(file.path(root,'data/CIF_targets.csv'))
labels<-c('<30','30-39',sprintf('%d-%d',seq(40,80,5),seq(44,84,5)))
starts<-c(18,30,seq(40,80,5))
profiles[,age_group:=as.character(cut(age0,breaks=c(18,30,40,seq(45,85,5)),right=FALSE,labels=labels))]
stopifnot(!anyNA(profiles$age_group),all(file.exists(c(master,runner))))
scale_names<-c(paste0('onset_',starts),paste0('other_',starts))
scales<-setNames(rep(1,length(scale_names)),scale_names)
iteration<-0L

# Deterministic empirical-quantile integration selects actual people. No age or
# risk value is replaced by a stratum mean. Production uses all source profiles.
# These points are numerical integration only; a doubled-point check follows.
integration_profiles<-function(nnodes=16L){
  z<-copy(profiles);setorder(z,age_group,sex,risk5,age0,row_index)
  z[,within_sex_n:=.N,by=.(age_group,sex)]
  z[,cell_index:=pmin(nnodes,ceiling(seq_len(.N)*nnodes/.N)),by=.(age_group,sex)]
  p<-z[,{
    chosen<-.SD[ceiling(.N/2)]
    chosen[,weight_n:=.N] # overwritten below with the full integration-cell count
    chosen$weight_n<-nrow(.SD)
    chosen
  },by=.(age_group,sex,cell_index)]
  p[,weight:=weight_n/sum(weight_n),by=age_group]
  p[,case_id:=sprintf('G%02d_S%d_Q%03d',match(age_group,labels),sex,cell_index)]
  stopifnot(max(abs(p[,sum(weight),by=age_group]$V1-1))<1e-12)
  p
}

native<-function(cases,label,sets='5,7',save=FALSE){
  iteration<<-iteration+1L
  prefix<-file.path(work,sprintf('%03d_%s',iteration,label))
  input<-paste0(prefix,'.inputs.csv');fwrite(cases,input)
  cmd<-c('-NoProfile','-STA','-ExecutionPolicy','Bypass','-File',shQuote(runner),
         '-MasterModelPath',shQuote(master),'-CasesCsv',shQuote(input),'-OutPrefix',shQuote(prefix),'-PayoffSets',sets)
  if(save)cmd<-c(cmd,'-SaveLastRptx')
  rc<-system2(pwsh,cmd,stdout=paste0(prefix,'.console.log'),stderr=paste0(prefix,'.stderr.log'))
  if(rc!=0)stop('Native TreeAge calibration failed: ',prefix)
  m<-read_json(paste0(prefix,'.manifest.json'),simplifyVector=TRUE)
  stopifnot(isTRUE(m$success),m$completed_cases==nrow(cases))
  cat('TreeAge batch ',iteration,': ',label,' [',nrow(cases),' native cohort cases]\n',sep='');flush.console()
  list(trace=fread(paste0(prefix,'.compact.csv')),end=fread(paste0(prefix,'.csv')),prefix=prefix)
}
cases_from_profiles<-function(p,scale){
  c<-p[,.(case_id,calibration_mode=1,mortality_calibration_mode=0,cal_age=age0,
           cal_sex=sex,cal_risk=risk5,cal_smoke=ever_smoker,cal_guide=guide0,
           strategy_type=0,screen_enabled=0,n_cycles=40)]
  for(n in names(scale))set(c,j=n,value=scale[[n]])
  c
}
score_incidence<-function(run,p){
  q<-run$trace[stage %in% c(4,12,20,40),.(case_id,time_years=stage/4,model_lc=payoff5_at_entry,model_other=payoff7_at_entry)]
  q<-merge(q,p[,.(case_id,age_group,weight)],by='case_id')
  q<-q[,.(model_lc=sum(weight*model_lc),model_other=sum(weight*model_other)),by=.(age_group,time_years)]
  d<-merge(targets[age_group!='all'],q,by=c('age_group','time_years'))
  d[,`:=`(lc_error=model_lc-cif_lc,other_error=model_other-cif_competing,
           lc_z=(model_lc-cif_lc)/cif_lc_se,other_z=(model_other-cif_competing)/cif_competing_se)]
  d[,age_index:=match(age_group,labels)];setorder(d,age_index,time_years)
  fwrite(d,paste0(run$prefix,'.comparison.csv'));d
}
p<-integration_profiles(16L);fwrite(p,file.path(work,'empirical_integration_points16.csv'))
history<-list();comparison<-NULL
for(step in 0:5){
  run<-native(cases_from_profiles(p,scales),paste0('incidence_step',step))
  comparison<-score_incidence(run,p)
  d<-comparison[time_years==5 & calibration_usable==TRUE][order(age_index)]
  stopifnot(nrow(d)==length(starts),all(is.finite(d$model_lc)),all(d$model_lc>0),all(d$model_other>0))
  delta<-c(log(d$cif_lc/d$model_lc),log(d$cif_competing/d$model_other))
  history[[length(history)+1L]]<-data.table(step=step,max_abs_log_ratio=max(abs(delta)),
    weighted_lc_z2=sum(d$lc_z^2),weighted_other_z2=sum(d$other_z^2),prefix=run$prefix)
  fwrite(rbindlist(history),file.path(work,'incidence_iteration_history.csv'))
  cat('Max target/prediction log ratio=',max(abs(delta)),'\n');flush.console()
  if(max(abs(delta))<.005)break
  if(step==5)break
  scales<-setNames(pmin(20,pmax(.05,scales*exp(.85*delta))),scale_names)
}
# Independent denser integration uses different actual people selected from the
# same full joint input table. Refine once if integration affects target matching.
p32<-integration_profiles(32L);fwrite(p32,file.path(work,'empirical_integration_points32.csv'))
run32<-native(cases_from_profiles(p32,scales),'incidence_validation32',save=TRUE)
c32<-score_incidence(run32,p32)
conv<-merge(comparison[,.(age_group,time_years,lc16=model_lc,other16=model_other)],
  c32[,.(age_group,time_years,lc32=model_lc,other32=model_other)],by=c('age_group','time_years'))
conv[,`:=`(lc_abs_difference=abs(lc32-lc16),other_abs_difference=abs(other32-other16),
           lc_relative_difference=abs(lc32-lc16)/pmax(lc32,1e-12),other_relative_difference=abs(other32-other16)/pmax(other32,1e-12))]
fwrite(conv,file.path(work,'integration_convergence.csv'))
d<-c32[time_years==5 & calibration_usable==TRUE][order(age_index)]
if(max(abs(c(log(d$cif_lc/d$model_lc),log(d$cif_competing/d$model_other))))>.02){
  scales<-setNames(pmin(20,pmax(.05,scales*exp(.9*c(log(d$cif_lc/d$model_lc),log(d$cif_competing/d$model_other))))),scale_names)
  run32<-native(cases_from_profiles(p32,scales),'incidence_refined32',save=TRUE)
  c32<-score_incidence(run32,p32)
}
fwrite(c32,file.path(root,'results/calibration_age_CIF.csv'))
scale_table<-data.table(parameter=names(scales),value=unname(scales),origin='TreeAge native age-specific five-year AJ calibration')
fwrite(scale_table,file.path(root,'data/calibrated_age_scales.csv'))

# Approximate the manuscript's reported overall case age/sex composition for
# postdiagnosis calibration. Source: supplement eTable3 PDF p11.
# Joint age-by-sex-by-stage data are unavailable: assume independence, use
# bin representative ages, and match the reported overall mean age61.8 exactly.
age_n<-c(3127,5121,4294,1273)
ref_age<-c((61.8*13815-sum(age_n[-1]*c(59.5,69.5,79.5)))/age_n[1],59.5,69.5,79.5)
ref<-CJ(age_i=1:4,cal_sex=0:1)
ref[,`:=`(cal_age=ref_age[age_i],weight=age_n[age_i]/13815*ifelse(cal_sex==0,8980,4835)/13815)]
stopifnot(abs(sum(ref$weight)-1)<1e-12,abs(sum(ref$weight*ref$cal_age)-61.8)<1e-10)
fwrite(ref,file.path(work,'postdiagnosis_reference_composition.csv'))
cif<-fread(file.path(dirname(root),'parameter_sources/external_stage_parameters/lung_postdiagnosis_5y_death_cif.csv'))[set_id=='cif_overall']
stage_names<-c('I','II','III','IV');target_cif<-setNames(cif$lung_cancer_death_cif_5y,cif$stage)[stage_names]
lambda<-setNames(-log1p(-target_cif)/5,paste0('lambda_lc_',stage_names)) # starting guesses only
mort_cases<-function(lambda){
  c<-rbindlist(lapply(1:4,function(j){x<-copy(ref);x[,cal_diag_stage:=j];x}))
  c[,case_id:=sprintf('D%d_A%d_S%d',cal_diag_stage,age_i,cal_sex)]
  map<-c[,.(case_id,cal_diag_stage,weight)]
  c<-c[,.(case_id,calibration_mode=1,mortality_calibration_mode=1,cal_diag_stage,cal_age,cal_sex,
           cal_risk=.01,cal_smoke=0,cal_guide=0,strategy_type=0,screen_enabled=0,n_cycles=20)]
  for(n in names(scales))set(c,j=n,value=scales[[n]])
  for(n in names(lambda))set(c,j=n,value=lambda[[n]])
  list(cases=c,map=map)
}
mhist<-list()
for(step in 0:9){
  m<-mort_cases(lambda);r<-native(m$cases,paste0('postdiagnosis_step',step),sets='6',save=TRUE)
  pred<-merge(r$trace[stage==20,.(case_id,model=payoff6_at_entry)],m$map,by='case_id')[,.(model=sum(weight*model)),by=cal_diag_stage][order(cal_diag_stage)]
  pred[,`:=`(stage=stage_names,target=unname(target_cif),lambda=unname(lambda))]
  pred[,`:=`(absolute_error=model-target,step=step)]
  mhist[[length(mhist)+1L]]<-pred
  if(max(abs(pred$absolute_error))<1e-5)break
  if(step==9)break # Keep the reported native prediction and saved hazards paired.
  lambda<-lambda*(-log1p(-pred$target))/(-log1p(-pred$model))
}
fwrite(rbindlist(mhist),file.path(work,'postdiagnosis_iteration_history.csv'))
stopifnot(max(abs(pred$absolute_error))<1e-4,max(abs(pred$lambda-unname(lambda)))<1e-12)
fwrite(pred,file.path(root,'results/calibration_postdiagnosis_CIF.csv'))
fwrite(data.table(parameter=names(lambda),value=unname(lambda),origin='TreeAge joint LC and other-death calibration to manuscript five-year LC death CIF'),
       file.path(root,'data/calibrated_postdiagnosis_hazards.csv'))

values<-c(scales,lambda)
for(kind in c('calibration_','')){
  input<-file.path(root,'models',paste0('LEACH_stage_input_',kind,'uncalibrated_v1.trex'))
  doc<-read_xml(input)
  for(n in names(values)){
    d<-xml_find_first(doc,paste0('//*[local-name()="Tree"]/Node/Definition[@Variable="',n,'"]'))
    stopifnot(!inherits(d,'xml_missing'));xml_set_attr(d,'Value',format(values[[n]],digits=16,scientific=FALSE,trim=TRUE))
  }
  for(n in c('mortality_calibration_mode','screen_enabled'))xml_set_attr(xml_find_first(doc,paste0('//*[local-name()="Tree"]/Node/Definition[@Variable="',n,'"]')),'Value','0')
  output<-file.path(root,'models',paste0('LEACH_stage_input_',kind,'calibrated_v1.trex'))
  write_xml(doc,output)
}
write_json(list(success=TRUE,engine='TreeAge Healthcare native Markov cohort',admin_cutoff='2024-12-31',
  age_fit_horizon_years=5,diagnostic_horizons_years=c(1,3,10),
  age85='Third absorbing exit in empirical AJ; model cumulative events stop at85',
  integration='Actual-person empirical quantile integration,16 then32 nodes per sex and baseline age group; production draws full original joint profiles',
  calibration_points16=nrow(p),calibration_points32=nrow(p32),
  max_integration_abs_lc=max(conv$lc_abs_difference),max_integration_abs_other=max(conv$other_abs_difference),
  age_scales=as.list(scales),postdiagnosis_hazards=as.list(lambda),
  postdiagnosis_max_abs_error=max(abs(pred$absolute_error)),
  prognosis_reference='eTable3 overall age counts and sex counts, representative ages matching mean61.8, age/sex/stage independence assumption',
  prognosis_tail='Constant cause-specific LC hazard continues after year5; structural assumption',
  source_master=master,work=work,completed_at=as.character(Sys.time())),file.path(root,'results/calibration_manifest.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
cat('Native TreeAge calibration completed.\n')
