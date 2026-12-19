prepare_full_target <- function(project,origin,workspace) {
  source_snapshot<-readRDS(file.path(origin,'point_results.rds'))
  helpers<-file.path(project,'R',c('ccw_weights.R','shared_methods.R','fast_methods.R','fast_cox.cpp'))
  stopifnot(identical(source_snapshot$config$code_md5,unname(tools::md5sum(helpers))),
    identical(source_snapshot$config$data_md5,unname(tools::md5sum(file.path(origin,'analysis_data.rds')))))
  fit<-prepare_shared(origin)
  input<-file.path(workspace,'evaluation/0924_risk_fusion_recal/0.125risk_fusion_recal.rds')
  raw<-as.data.table(readRDS(input))
  stopifnot(nrow(raw)==388858L,!anyDuplicated(raw$idcard))
  raw[,`:=`(setup=as.IDate(setup_time),fup=as.IDate(fup_end),
    pack_years=fifelse(is.na(cpd*year_smoked/20),0,cpd*year_smoked/20),
    copd_history=as.integer(fqz==1|mz==1|copd==1))]
  raw[,`:=`(L=ELWF>=fit$metadata$cutoff,
    G=age>=50 & ((pack_years>=20 & (smoking_status==2 | (smoking_status==1 & !is.na(years_quit) & years_quit<=15))) | copd_history==1))]
  target<-raw[,.(age,gender,smoking_status,pack_years,bmi,edu,copd_history,setup,L,G)]
  target[,calendar:=as.numeric(setup-as.IDate('2010-01-01'))/365.25]
  target[,group:=factor(ifelse(L&G,'Both',ifelse(L,'LEACH_only',ifelse(G,'Guideline_only','Neither'))),
    levels=levels(fit$d$group))]
  end<-pmin(as.numeric(raw$fup-raw$setup),as.numeric(as.IDate('2024-12-31')-raw$setup),1826.25)
  fit_index<-which(is.finite(end)&end>0)
  zero_index<-setdiff(seq_len(nrow(target)),fit_index)
  stopifnot(length(fit_index)==388742L,length(zero_index)==116L,
    all(raw$setup[zero_index]==as.IDate('2024-12-31')),all(raw$fup[zero_index]>raw$setup[zero_index]),
    sum(target$L)==54520L,sum(target$G)==29667L)
  for(v in c('age','gender','smoking_status','pack_years','bmi','edu','copd_history','calendar','L','G')){
    stopifnot(isTRUE(all.equal(target[[v]][fit_index],fit$d[[v]],check.attributes=FALSE)))
  }
  # Evaluate the original outcome spline basis at every target baseline,
  # including the 116 participants with administrative censoring at time zero.
  calendar_basis<-predict(splines::ns(fit$d$calendar,df=3),newx=target$calendar)
  rawZ<-model.matrix(~age+factor(gender)+factor(smoking_status)+log1p(pack_years)+bmi+edu+copd_history+calendar_basis,target)[,-1,drop=FALSE]
  Ztarget<-scale(rawZ,center=attr(fit$Z,'scaled:center'),scale=attr(fit$Z,'scaled:scale'))
  colnames(Ztarget)<-colnames(fit$Z)
  design_error<-max(abs(Ztarget[fit_index,,drop=FALSE]-fit$Z))
  stopifnot(design_error<1e-12,!anyNA(Ztarget),all(is.finite(Ztarget)))
  flow<-data.table(role=c('Full standardization population','Positive follow-up available for model fitting','Administrative censoring at time zero; retained in standardization'),
    N=c(388858L,388742L,116L))
  fwrite(flow,file.path(project,'tables/cohort_roles.csv'))
  fwrite(target[,.(N=.N),by=.(L,G)],file.path(project,'tables/eligibility_overlap.csv'))
  baseline<-rbindlist(lapply(c('All','LEACH-LCS','Guideline'),function(label){
    flag<-switch(label,'All'=rep(TRUE,nrow(target)),'LEACH-LCS'=target$L,'Guideline'=target$G)
    data.table(population=label,target_N=sum(flag),positive_followup_N=sum(flag[fit_index]),zero_followup_N=sum(flag[zero_index]))
  }))
  fwrite(baseline,file.path(project,'tables/population_counts.csv'))
  inputs<-c(input,file.path(origin,c('analysis_data.rds','point_results.rds')),helpers)
  manifest<-data.table(file=inputs,md5=unname(tools::md5sum(inputs)))
  fwrite(manifest,file.path(project,'input_manifest.csv'))
  rm(raw,rawZ,calendar_basis);invisible(gc())
  list(fit=fit,target=target,Ztarget=unclass(Ztarget),fit_index=fit_index,zero_index=zero_index,
    point_models=lapply(source_snapshot$results,`[[`,'models'),source_point=source_snapshot,
    manifest=manifest,design_error=design_error)
}
