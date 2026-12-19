# No lookback restriction. Only validation RDS CT columns are used.
prepare_data <- function(folder,root,ct_scope='validation_CT_columns') {
  input<-file.path(root,'evaluation/0924_risk_fusion_recal/0.125risk_fusion_recal.rds')
  ct_input<-file.path(root,'leach/test_data_new.rds')
  threshold_input<-file.path(root,'evaluation/main_analysis_R0p125/screening_R0p125_results.rds')
  raw<-as.data.table(readRDS(input));ct<-as.data.table(readRDS(ct_input))
  stopifnot(nrow(raw)==388858L,!anyDuplicated(raw$idcard),!anyDuplicated(ct$idcard))
  ii<-match(raw$idcard,ct$idcard);stopifnot(!anyNA(ii))
  cols<-grep('^ct_time_[0-9]+$',names(ct),value=TRUE);stopifnot(length(cols)==10L)
  same<-vapply(cols,function(k)identical(as.character(raw[[k]]),as.character(ct[[k]][ii])),TRUE)
  stopifnot(all(same))
  fwrite(data.table(column=cols,identical_in_validation=unname(same)),file.path(folder,'ct_source_verification.csv'))
  threshold<-readRDS(threshold_input)$thresholds
  cutoff<-subset(threshold,Scenario=='NNS matched' & Model=='LEACH-LC')$Threshold
  stopifnot(length(cutoff)==1L)
  raw[,`:=`(setup=as.IDate(setup_time),medical=as.IDate(medical_time),fup=as.IDate(fup_end),death=as.IDate(death_date))]
  first<-rep(Inf,nrow(raw));prior<-rep(FALSE,nrow(raw))
  for(k in cols){
    dt<-as.IDate(ct[[k]][ii]);days<-as.numeric(dt-raw$setup)
    prior<-prior|(!is.na(days)&days<0)
    valid<-!is.na(days)&days>=0&days<=365&dt<=raw$fup
    first[valid]<-pmin(first[valid],days[valid])
  }
  first[!is.finite(first)]<-NA_real_
  raw[,ct_day:=first]
  raw[,`:=`(pack_years=fifelse(is.na(cpd*year_smoked/20),0,cpd*year_smoked/20),copd_history=as.integer(fqz==1|mz==1|copd==1))]
  raw[,G:=age>=50 & ((pack_years>=20 & (smoking_status==2 | (smoking_status==1 & !is.na(years_quit) & years_quit<=15))) | copd_history==1)]
  raw[,L:=ELWF>=cutoff]
  stopifnot(sum(raw$G)==29667L,sum(raw$L)==54520L,!anyNA(raw$G),!anyNA(raw$L))
  admin<-as.IDate('2024-12-31')
  raw[,end:=pmin(as.numeric(fup-setup),as.numeric(admin-setup),1826.25)]
  keep<-is.finite(raw$end)&raw$end>0
  flow<-data.table(step=c('Original validation cohort','No positive follow-up by 2024-12-31'),excluded=c(0L,sum(!keep)),remaining=c(nrow(raw),sum(keep)))
  stopifnot(all(is.na(raw$lung_ca_date[keep])|as.IDate(raw$lung_ca_date[keep])>raw$setup[keep]))
  d<-raw[keep,.(age,gender,smoking_status,pack_years,bmi,edu,copd_history,setup,medical,L,G,ct_day,end,
     cancer=as.integer(event==1 & as.numeric(fup-setup)<=end),death_day=as.numeric(death-setup))]
  d[,status:=fifelse(cancer==1L,1L,fifelse(!is.na(death_day)&death_day==end,2L,0L))]
  d[,ct_day:=fifelse(!is.na(ct_day)&ct_day<=end,ct_day,NA_real_)]
  d[,`:=`(other_L=as.numeric(L),other_G=as.numeric(G),calendar=as.numeric(setup-as.IDate('2010-01-01'))/365.25)]
  pack_knots<-unique(as.numeric(quantile(log1p(d$pack_years[d$pack_years>0]),c(1/3,2/3))));pack_range<-range(log1p(d$pack_years))
  X<-model.matrix(~splines::ns(age,df=3)+factor(gender)+factor(smoking_status)+splines::ns(log1p(pack_years),knots=pack_knots,Boundary.knots=pack_range)+
    splines::ns(bmi,df=3)+edu+copd_history+splines::ns(calendar,df=3)+other_L+other_G,data=d)[,-1,drop=FALSE]
  stopifnot(!anyNA(X),all(is.finite(X)))
  d[,rid:=seq_len(.N)]
  baseline<-rbindlist(lapply(c('Source','Guideline','LEACH'),function(s){
    q<-d[if(s=='Source')rep(TRUE,.N)else if(s=='Guideline')G else L]
    data.table(population=s,N=nrow(q),LC_5y=sum(q$status==1),death_before_LC_5y=sum(q$status==2),CT_year1=sum(!is.na(q$ct_day)),
      CT_day0=sum(q$ct_day==0,na.rm=TRUE),CT_same_day_LC=sum(q$status==1&!is.na(q$ct_day)&q$ct_day==q$end),
      observed_after_year1=sum(q$end>365),observed_to_5y=sum(q$end>=1826.25))
  }))
  manifest<-data.table(file=c(input,ct_input,threshold_input));manifest[,md5:=unname(tools::md5sum(file))]
  fwrite(flow,file.path(folder,'cohort_flow.csv'));fwrite(baseline,file.path(folder,'baseline.csv'))
  fwrite(d[,.(N=.N,events=sum(status==1),deaths=sum(status==2)),by=.(LEACH=L,Guideline=G)],file.path(folder,'eligibility_overlap.csv'))
  fwrite(manifest,file.path(folder,'input_manifest.csv'))
  fwrite(data.table(item=c('All validation participants with a recorded pre-baseline CT','Retained participants with a recorded pre-baseline CT','Lookback exclusions'),value=c(sum(prior),sum(prior[keep]),0)),file.path(folder,'no_lookback_verification.csv'))
  out<-list(data=d,X=X,flow=flow,baseline=baseline,manifest=manifest,cutoff=cutoff,ct_scope='validation_CT_columns',
    admin_end=as.character(admin),lookback_days=0,grace_days=365,horizon_days=1826.25)
  saveRDS(out,file.path(folder,'analysis_data.rds'));out
}
