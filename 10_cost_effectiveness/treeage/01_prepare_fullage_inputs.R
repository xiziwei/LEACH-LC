# Full baseline profiles and empirical calibration inputs only. No state simulation.
options(stringsAsFactors = FALSE, width = 180)
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8")))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(survival))
suppressPackageStartupMessages(library(splines))
suppressPackageStartupMessages(library(digest))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(k, default) { i <- match(k,args); if(is.na(i)) default else {stopifnot(i<length(args));args[i+1L]} }
fa <- grep("^--file=",commandArgs(FALSE),value=TRUE)
script <- normalizePath(sub("^--file=","",fa),winslash="/",mustWork=TRUE)
project <- normalizePath(file.path(dirname(script),".."),winslash="/",mustWork=TRUE)
evaluation <- normalizePath(file.path(project,"../.."),winslash="/",mustWork=TRUE)
out <- file.path(project,"data");dir.create(out,showWarnings=FALSE,recursive=TRUE)
source_path <- normalizePath(get_arg("--source",file.path(evaluation,"0924_risk_fusion_recal/0.125risk_fusion_recal.rds")),winslash="/",mustWork=TRUE)
nns_path <- normalizePath(file.path(evaluation,"main_analysis_R0p125/screening_R0p125_results.rds"),winslash="/",mustWork=TRUE)
pipeline_path <- normalizePath(file.path(evaluation,"../data_preparation/filter.R"),winslash="/",mustWork=TRUE)
sha <- function(p) digest::digest(file=p,algo="sha256",serialize=FALSE)
source_sha <- sha(source_path)
cutoff <- as.Date("2024-12-31"); horizon <- 10; max_age <- 85; days_per_year <- 365.25
cat("Reading source and preserving full baseline joint profiles...\n")
raw <- readRDS(source_path)
required <- c("age","gender","smoking_status","ELWF","setup_time","lung_ca_date","death_date",
  "lung_ca_source","cpd","year_smoked","years_quit","fqz","mz","copd")
stopifnot(all(required %in% names(raw)))
keep <- !is.na(raw$age) & raw$age < max_age
x <- as.data.table(raw[keep,required,drop=FALSE]); x[,row_index:=which(keep)]
source_n <- nrow(raw);rm(raw)
x[,`:=`(age0=as.numeric(age),sex=as.integer(gender),ever_smoker=as.integer(smoking_status!=0),
  risk5=as.numeric(ELWF),baseline_date=as.Date(setup_time),diagnosis_date=as.Date(lung_ca_date),
  recorded_death_date=as.Date(death_date))]
stopifnot(nrow(x)>0,all(x$age0>=18 & x$age0<85),all(is.finite(x$risk5)),
  all(x$risk5>0 & x$risk5<1),!anyNA(x$sex),all(x$sex %in% 0:1),
  !anyNA(x$baseline_date),all(x$baseline_date<=cutoff),
  all(is.na(x$diagnosis_date)|x$diagnosis_date>x$baseline_date),
  all(is.na(x$recorded_death_date)|x$recorded_death_date>x$baseline_date))
# Original gender encoding verified against filter.R: gender0=Men, gender1=Women.
pipeline_lines <- readLines(pipeline_path,warn=FALSE,encoding="UTF-8")
male_line <- grep('gender == 0 ~ "Men"',pipeline_lines,fixed=TRUE)
female_line <- grep('gender == 1 ~ "Women"',pipeline_lines,fixed=TRUE)
stopifnot(length(male_line)==1L,length(female_line)==1L)
features <- with(x,(cpd*year_smoked/20>=20 &
  (smoking_status==2 | (smoking_status==1 & years_quit<=15))) | fqz==1 | mz==1 | copd==1)
stopifnot(!anyNA(features))
x[,`:=`(guide_features=as.integer(features),guide0=as.integer(age0>=50 & age0<75 & features),
  risk_hazard_proxy=-log1p(-risk5)/5)]
nns <- readRDS(nns_path)
nns_row <- as.data.table(nns$thresholds)[Scenario=="NNS matched" & Model=="LEACH-LC"]
stopifnot(nrow(nns_row)==1L,nns_row$Field=="ELWF")
nns_cutoff <- as.numeric(nns_row$Threshold);rm(nns)

written <- character()
write_csv <- function(z,name) {
  z<-copy(as.data.table(z))
  for(nm in names(z)[vapply(z,is.double,logical(1))]) if(!inherits(z[[nm]],"Date"))
    set(z,j=nm,value=ifelse(is.na(z[[nm]]),NA_character_,sprintf("%.17g",z[[nm]])))
  fwrite(z,file.path(out,name),na="");written<<-c(written,name)
}
profiles <- x[,.(row_index,age0,sex,ever_smoker,risk5,guide0,guide_features)]
write_csv(profiles,"individual_profiles.csv")
write_csv(data.table(name="locked_NNS",probability=nns_cutoff,percent=100*nns_cutoff,
  field="ELWF",scope="Risk threshold only; no additional age threshold in this common-baseline comparison"),"locked_thresholds.csv")
rm(profiles)

age_breaks <- c(18,30,40,seq(45,85,5))
age_labels <- c("<30","30-39",sprintf("%d-%d",seq(40,80,5),seq(44,84,5)))
x[,age_group:=as.character(cut(age0,breaks=age_breaks,labels=age_labels,right=FALSE))]
stopifnot(!anyNA(x$age_group))
x[,`:=`(lc_time=as.numeric(diagnosis_date-baseline_date)/days_per_year,
  death_time=as.numeric(recorded_death_date-baseline_date)/days_per_year,
  admin_time=as.numeric(cutoff-baseline_date)/days_per_year,age85_time=max_age-age0)]
x[is.na(lc_time),lc_time:=Inf];x[is.na(death_time),death_time:=Inf]
make_events <- function(stop85=TRUE,age85_as_exit=TRUE) {
  cap<-pmin(x$admin_time,horizon,if(stop85)x$age85_time else Inf)
  time<-pmin(cap,x$lc_time,x$death_time);event<-integer(nrow(x))
  # Age85 exits precede disease events exactly at age85: production stops at age<85.
  before_age<-if(stop85)x$lc_time<x$age85_time else rep(TRUE,nrow(x))
  event[x$lc_time<=cap & x$lc_time<=x$death_time & before_age]<-1L
  before_age_death<-if(stop85)x$death_time<x$age85_time else rep(TRUE,nrow(x))
  event[x$death_time<=cap & x$death_time<x$lc_time & before_age_death]<-2L
  if(stop85 && age85_as_exit) event[event==0L & x$age85_time<=x$admin_time &
    x$age85_time<=horizon & x$age85_time<=x$lc_time & x$age85_time<=x$death_time]<-3L
  stopifnot(all(time>=0),all(time<=horizon))
  list(time=time,event=event)
}
primary <- make_events(TRUE,TRUE)
x[,`:=`(time_years=primary$time,event_type=primary$event)]
aj_errors<-numeric()
aj_targets <- function(time,event,group,estimand) {
  ii<-if(group=="all")seq_len(nrow(x)) else which(x$age_group==group)
  tt<-time[ii];ee<-event[ii];n<-length(ii);times<-c(1,3,5,10)
  dd<-data.frame(time=tt,event=factor(ee,levels=0:3,
    labels=c("censor","lung_cancer","competing_death","age85_exit")),id=seq_len(n))
  # Preserve exact fractional-age exit times; do not collapse near-equal times.
  fit<-survfit(Surv(time,event)~1,data=dd,id=id,se.fit=TRUE,conf.type="plain",conf.int=.95,timefix=FALSE)
  ss<-summary(fit,times=times,extend=TRUE)
  tab<-data.table(time=tt,event=ee)[,.(removed=.N,lc=sum(event==1L),death=sum(event==2L),exit85=sum(event==3L)),by=time][order(time)]
  tab[,nrisk:=n-shift(cumsum(removed),fill=0L)]
  tab[,surv:=cumprod(1-(lc+death+exit85)/nrisk)]
  tab[,prev:=shift(surv,fill=1)]
  tab[,`:=`(Flc=cumsum(prev*lc/nrisk),Fdeath=cumsum(prev*death/nrisk),F85=cumsum(prev*exit85/nrisk))]
  index<-findInterval(times,tab$time)
  manual<-cbind(c(1,tab$surv)[index+1L],c(0,tab$Flc)[index+1L],
    c(0,tab$Fdeath)[index+1L],c(0,tab$F85)[index+1L])
  err<-max(abs(manual-ss$pstate));aj_errors<<-c(aj_errors,err)
  if(err>=1e-10)stop("AJ recursion mismatch: ",group," / ",estimand," max=",format(err,digits=17))
  ans<-data.table(age_group=group,time_years=times,N=n,estimand=estimand,
    max_observed_years=max(tt),n_risk_before=vapply(times,function(t)sum(tt>=t),integer(1)),
    observed_lc_through_time=vapply(times,function(t)sum(ee==1L & tt<=t),integer(1)),
    observed_death_through_time=vapply(times,function(t)sum(ee==2L & tt<=t),integer(1)),
    observed_age85_exits_through_time=vapply(times,function(t)sum(ee==3L & tt<=t),integer(1)),
    event_free=ss$pstate[,1L],total_person_years=sum(tt))
  for(cause in c("lung_cancer","competing_death","age85_exit")) {
    j<-match(cause,fit$states);prefix<-switch(cause,lung_cancer="cif_lc",competing_death="cif_competing",age85_exit="cif_age85_exit")
    ans[,(prefix):=ss$pstate[,j]]
    # IJ variance of absent events degenerates; do not imply a zero-width uncertainty interval.
    present<-any(ee==match(cause,c("lung_cancer","competing_death","age85_exit")))
    ans[,(paste0(prefix,"_se")):=if(present)ss$std.err[,j] else NA_real_]
    ans[,(paste0(prefix,"_lower95")):=if(present)ss$lower[,j] else NA_real_]
    ans[,(paste0(prefix,"_upper95")):=if(present)ss$upper[,j] else NA_real_]
  }
  ans[,`:=`(complete_absorption=event_free<1e-12,
    support_at_time=time_years<=max_observed_years | event_free<1e-12,
    sparse_riskset=n_risk_before<pmax(100,.1*N))]
  # Once all remaining probability is absorbed (including age85 exit), later CIF is defined.
  ans[,calibration_usable:=support_at_time]
  ans[support_at_time==FALSE,(grep("^cif_|^event_free$",names(ans),value=TRUE)):=NA_real_]
  ans
}
cat("Estimating age-specific Aalen-Johansen curves...\n")
cif<-rbindlist(lapply(c("all",age_labels),function(g)aj_targets(primary$time,primary$event,g,
  "first_LC_or_death_before_age85;age85_is_absorbing_exit")))
write_csv(cif,"CIF_targets.csv")
no85<-make_events(FALSE,FALSE)
cif_no85<-rbindlist(lapply(c("all",age_labels),function(g)aj_targets(no85$time,no85$event,g,
  "audit_only_no_age85_stop")))
write_csv(cif_no85,"CIF_audit_without_age85_stop.csv")
age85censor<-make_events(TRUE,FALSE)
cif_censor<-rbindlist(lapply(c("all",age_labels),function(g)aj_targets(age85censor$time,age85censor$event,g,
  "diagnostic_only_age85_treated_as_censor_not_primary_model_estimand")))
write_csv(cif_censor,"CIF_audit_age85_as_censor.csv")
group_summary<-x[,.(N=.N,mean_age=mean(age0),min_age=min(age0),max_age=max(age0),
  LC=sum(event_type==1),competing_deaths=sum(event_type==2),age85_exits=sum(event_type==3),
  administrative_or_horizon_censor=sum(event_type==0),person_years=sum(time_years),
  DCO=sum(event_type==1 & lung_ca_source=="death",na.rm=TRUE),
  guide_n=sum(guide0),nns_n=sum(risk5>=nns_cutoff),mean_risk5=mean(risk5),
  min_followup=min(time_years),median_followup=median(time_years),max_followup=max(time_years)),by=age_group]
group_summary<-group_summary[match(age_labels,age_group)]
write_csv(group_summary,"baseline_age_observation_summary.csv")

cat("Splitting observed person-time at integer attained ages...\n")
end_age<-x$age0+x$time_years
seg_summaries<-list();segments<-0L
for(offset in 0:10) {
  lo<-floor(x$age0)+offset;start<-pmax(x$age0,lo);end<-pmin(end_age,lo+1)
  k<-which(end>start & lo<85)
  if(!length(k))next
  z<-data.table(age_lower=lo[k],sex=x$sex[k],person_years=end[k]-start[k],
    lc=as.integer(x$event_type[k]==1L & end_age[k]>lo[k] & end_age[k]<=lo[k]+1),
    death=as.integer(x$event_type[k]==2L & end_age[k]>lo[k] & end_age[k]<=lo[k]+1),
    midpoint=(start[k]+end[k])/2)
  segments<-segments+nrow(z)
  seg_summaries[[length(seg_summaries)+1L]]<-z[,.(person_years=sum(person_years),
    lung_cancer_events=sum(lc),competing_death_events=sum(death),
    exposure_age_sum=sum(person_years*midpoint),observed_segments=.N),by=.(age_lower,sex)]
}
pt<-rbindlist(seg_summaries)[,.(person_years=sum(person_years),lung_cancer_events=sum(lung_cancer_events),
  competing_death_events=sum(competing_death_events),exposure_age_sum=sum(exposure_age_sum),
  observed_segments=sum(observed_segments)),by=.(age_lower,sex)][order(age_lower,sex)]
pt[,`:=`(age=age_lower+.5,exposure_weighted_mean_age=exposure_age_sum/person_years,
  lc_density_per100000PY=1e5*lung_cancer_events/person_years,
  death_density_per100000PY=1e5*competing_death_events/person_years,
  lc_events_below10=lung_cancer_events<10,death_events_below10=competing_death_events<10)]
stopifnot(abs(sum(pt$person_years)-sum(x$time_years))<1e-7,
  sum(pt$lung_cancer_events)==sum(x$event_type==1),sum(pt$competing_death_events)==sum(x$event_type==2))
write_csv(pt,"attained_age_sex_person_time.csv")
lcpt<-pt[,.(person_years=sum(person_years),lung_cancer_events=sum(lung_cancer_events)),by=age]
cat("Fitting descriptive continuous-age rates and baseline risk mean...\n")
lcfit<-glm(lung_cancer_events~ns(age,knots=c(35,50,65),Boundary.knots=c(18,85)),
  family=poisson(),offset=log(person_years),data=lcpt)
deathfit<-glm(competing_death_events~ns(age,knots=c(35,50,65),Boundary.knots=c(18,85))+sex,
  family=poisson(),offset=log(person_years),data=pt)
# Gamma log link models the conditional arithmetic mean of the positive baseline risk proxy.
riskfit<-glm(risk_hazard_proxy~ns(age0,knots=c(35,50,65),Boundary.knots=c(18,85)),
  family=Gamma(link="log"),data=x,control=glm.control(maxit=100))
stopifnot(lcfit$converged,deathfit$converged,riskfit$converged)
grid<-seq(18,85,.25)
lookup<-data.table(age=grid,
  diagnosis_hazard=as.numeric(predict(lcfit,newdata=data.frame(age=grid,person_years=1),type="response")),
  other_hazard_female=as.numeric(predict(deathfit,newdata=data.frame(age=grid,sex=1,person_years=1),type="response")),
  other_hazard_male=as.numeric(predict(deathfit,newdata=data.frame(age=grid,sex=0,person_years=1),type="response")),
  mean_baseline_risk_hazard=as.numeric(predict(riskfit,newdata=data.frame(age0=grid),type="response")))
stopifnot(nrow(lookup)==269L,all(vapply(lookup,function(v)all(is.finite(v)),logical(1))),
  all(as.matrix(lookup[,-1])>0))
write_csv(lookup,"age_rate_lookup.csv")
lcpt[,`:=`(expected_events=as.numeric(fitted(lcfit)),pearson_residual=as.numeric(residuals(lcfit,type="pearson")))]
pt[,`:=`(expected_death_events=as.numeric(fitted(deathfit)),death_pearson_residual=as.numeric(residuals(deathfit,type="pearson")))]
write_csv(lcpt,"diagnosis_age_fit_diagnostic.csv")
write_csv(pt,"competing_death_age_sex_fit_diagnostic.csv")
x[,smoothed_risk_hazard:=as.numeric(predict(riskfit,type="response"))]
x[,individual_relative_risk:=risk_hazard_proxy/smoothed_risk_hazard]
riskdiag<-x[,.(N=.N,observed_mean_proxy=mean(risk_hazard_proxy),
  fitted_mean_proxy=mean(smoothed_risk_hazard),mean_relative_risk=mean(individual_relative_risk),
  min_relative_risk=min(individual_relative_risk),max_relative_risk=max(individual_relative_risk)),by=age_group]
write_csv(riskdiag[match(age_labels,age_group)],"baseline_risk_mean_diagnostic.csv")
fits<-list(diagnosis=lcfit,competing_death=deathfit,baseline_risk_mean=riskfit)
coefs<-rbindlist(lapply(names(fits),function(nm){s<-coef(summary(fits[[nm]]));data.table(model=nm,term=rownames(s),estimate=s[,1],se=s[,2],statistic=s[,3],pvalue=s[,4])}))
covs<-rbindlist(lapply(names(fits),function(nm){v<-vcov(fits[[nm]]);z<-as.data.table(as.table(v));setnames(z,c("term1","term2","covariance"));z[,model:=nm];z}))
write_csv(coefs,"age_model_coefficients.csv");write_csv(covs,"age_model_covariance.csv")
fitstats<-rbindlist(lapply(names(fits),function(nm){f<-fits[[nm]];data.table(model=nm,converged=f$converged,
  n_observations=nobs(f),df_residual=df.residual(f),deviance=deviance(f),AIC=AIC(f),
  pearson_dispersion=sum(residuals(f,type="pearson")^2)/df.residual(f),
  formula=paste(deparse(formula(f)),collapse=" "))}))
write_csv(fitstats,"age_model_fit_summary.csv")
extremes<-rbindlist(lapply(names(lookup)[-1],function(nm)data.table(parameter=nm,min=min(lookup[[nm]]),
  age_at_min=lookup$age[which.min(lookup[[nm]])],max=max(lookup[[nm]]),age_at_max=lookup$age[which.max(lookup[[nm]])],
  nonpositive_n=sum(lookup[[nm]]<=0),nonfinite_n=sum(!is.finite(lookup[[nm]])))))
write_csv(extremes,"age_rate_extremes.csv")
stopifnot(identical(source_sha,sha(source_path)))
manifest<-list(status="PASS_fullage_profiles_and_statistical_inputs_only",created_at=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),
  script=list(path=script,sha256=sha(script)),source=list(path=source_path,sha256=source_sha,md5=unname(tools::md5sum(source_path)),N=source_n),
  locked_NNS=list(path=nns_path,sha256=sha(nns_path),probability=nns_cutoff,field="ELWF",scenario="NNS matched"),
  config=list(administrative_cutoff=as.character(cutoff),cutoff_authority="User explicitly chose2024-12-31 common cancer/death cutoff on2026-10-25",max_observation_years=10,
    baseline_age_min=18,baseline_age_upper_exclusive=85,age85_stop=TRUE,risk_horizon_years=5,
    risk_or_eligibility_updated_after_baseline=FALSE,no_fixed_risk_strata=TRUE),
  cohort=list(N=nrow(x),under50=sum(x$age0<50),at_least50=sum(x$age0>=50),guide0_n=sum(x$guide0),
    nns_n=sum(x$risk5>=nns_cutoff),lc_events=sum(x$event_type==1),competing_deaths=sum(x$event_type==2),
    age85_exits=sum(x$event_type==3),person_years=sum(x$time_years),
    DCO=sum(x$event_type==1 & x$lung_ca_source=="death",na.rm=TRUE),
    same_day_lc_death=sum(x$event_type==1 & x$lc_time==x$death_time),
    events_exactly_at_age85_excluded=sum((x$lc_time==x$age85_time|x$death_time==x$age85_time)&x$age85_time<=pmin(x$admin_time,horizon))),
  profile_schema=list(row_index="Original source row position only, not patient ID",age0="Exact original baseline age",sex="Original gender:0=male,1=female",ever_smoker="smoking_status!=0",risk5="Original ELWF five-year risk, unchanged",guide0="50<=age0<75 and guide_features",guide_features="Binary OR of prior guideline risk features"),
  sex_encoding=list(source=pipeline_path,sha256=sha(pipeline_path),male_line=male_line,female_line=female_line,male=0,female=1),
  guideline_rule="(cpd*year_smoked/20>=20 AND (smoking_status==2 OR (smoking_status==1 AND years_quit<=15))) OR fqz==1 OR mz==1 OR copd==1; no future values",
  CIF=list(primary="CIF_targets.csv:AJ for first registered LC and pre-LC death, with age85 an additional absorbing exit so estimates match cumulative events before the model stops",
    groups=age_labels,times=c(1,3,5,10),codes=list(censor=0,LC=1,death_before_LC=2,age85_exit=3),
    LC_same_day_death="LC first",age85_tie="Age85 exit first; no model events at attained age>=85",
    SE="survival::survfit infinitesimal jackknife; plain pointwise95pct intervals clipped0..1; absent-event SE/CI setNA instead of implying certainty",
    late_support="Carry beyond last observed time only if estimated event-free mass is zero; otherwise mark unsupported and CIF NA",
    administrative_censoring="Assume independent administrative censoring within the baseline age group; age85 is not ordinary censoring in the primary estimand",
    audits=c("CIF_audit_without_age85_stop.csv","CIF_audit_age85_as_censor.csv"),
    event_semantics="First registered LC includes death-source first ascertainment; not occult onset. Mortality here is recorded death strictly before LC, not postdiagnosis other-cause mortality"),
  statistical_models=list(person_time="Observed first10years split at integer attained-age cuts, stopped at85; fit annual interval midpoint18.5..84.5. Only aggregate age/sex person-time exported",
    segments=segments,natural_spline=list(df=4,internal_knots=c(35,50,65),boundary_knots=c(18,85)),
    diagnosis="Poisson observed first-LC counts ~ natural spline attained age, offset log personyears",
    other_death="Poisson pre-LC death counts ~ natural spline attained age + original sex, offset log personyears",
    baseline_mean_proxy="Gamma(log) individual -log1p(-ELWF)/5 ~ natural spline baseline age; predicts conditional arithmetic mean, not geometric mean",
    individual_relative_risk="(-log1p(-risk5)/5)/mean_baseline_risk_hazard(age0); hold this baseline ratio fixed over attained age; TreeAge onset_scale must be recalibrated",
    support="Lookup18..85 by0.25; continuous interpolation. Preheat below18 may useage18 by explicit model assumption; no baseline entrants below18",
    uncertainty="Coefficient covariance is conditional GLM covariance; no cross-model covariance or calibration uncertainty estimated",
    interpretation="Descriptive rate shape, not a validated occult-onset hazard. Time beyond observed followup and preservation of individual relative risk are model transport assumptions"),
  checks=list(original_source_unchanged=TRUE,individual_identifiers_or_dates_exported=FALSE,profile_fields_exact=TRUE,
    person_time_events_conserved=TRUE,AJ_max_absolute_error=max(aj_errors),lookup_positive_finite=TRUE,
    health_state_simulation_run=FALSE,economic_simulation_run=FALSE),
  output_files=lapply(written,function(nm)list(file=nm,sha256=sha(file.path(out,nm)))),
  packages=lapply(c("data.table","jsonlite","survival","splines","digest"),function(nm)list(package=nm,version=as.character(packageVersion(nm)))))
write_json(manifest,file.path(out,"input_manifest.json"),pretty=TRUE,auto_unbox=TRUE,null="null",digits=NA)
readme<-c("# 全龄基线输入与统计校准资料", "",
  sprintf("采用用户确认的共同截止2024-12-31，纳入基线年龄18至<85岁%d人；risk5保持原始ELWF五年风险。",nrow(x)),
  "individual_profiles.csv仅7列，保留真实基线年龄、性别、吸烟、风险和指南条件的联合分布；无姓名、原始患者ID和日期。row_index只是在原始RDS中的行位置。",
  "sex=0男性，sex=1女性，已按原filter.R的Men/Women标签核实。guide_features是既有危险因素规则的0/1结果；guide0再要求50<=age0<75。资格与风险以后冻结。", "",
  "CIF_targets.csv使用基线年龄组<30、30–39、40–44至80–84及总体，列出1/3/5/10年AJ-CIF。事件包括肺癌、肺癌前死亡和85岁退出；行政截止与10年结束才作为普通删失。这样目标是全基线队列在85岁之前的累计事件比例，与模型85岁停止计数一致。",
  "将85岁退出当普通删失会把仍较年轻者的后续风险外推到退出者；CIF_audit_age85_as_censor.csv仅作区别诊断。CIF_audit_without_age85_stop.csv没有85岁停止，也不能混作主目标。",
  "同日肺癌/死亡先记肺癌；到85岁的时点先退出。死亡来源首次肺癌保留。无事件原因的朴素AJ区间退化，已将该原因SE/CI记NA。超出观察支持且仍有未吸收概率的时点记NA；已完全吸收后才延用平坦CIF。", "",
  sprintf("观察10年且85岁停止后：肺癌%d，肺癌前死亡%d，85岁退出%d，人年%.8f。",sum(x$event_type==1),sum(x$event_type==2),sum(x$event_type==3),sum(x$time_years)),
  "按1岁达龄区间切分无癌在险人年，Poisson年龄自然样条4自由度拟合首次登记肺癌确认率；竞争死亡加入sex。年龄区间中点用于拟合，固定内部结点35/50/65，外部结点18/85。统计年龄区间不构成经济学风险分层。",
  "mean_baseline_risk_hazard用Gamma-log年龄样条预测原始risk proxy的条件算术均值。TreeAge可使用个人proxy/基线平滑均值作为固定相对风险，再随达到年龄查发生率形状；该映射是待校准的模型假设。",
  "登记确认率不等于隐匿发生率；需要TreeAge按相同目标重新校准onset_scale。肺癌前死亡拟合不自动验证诊后其他死亡。现有资料没有直接验证固定个体相对风险的长期保持。", "",
  "age_rate_lookup.csv共269行，年龄18至85、步长0.25。四率列均为正有限值；age_rate_extremes.csv列出极值，attained_age_sex_person_time.csv列出稀疏事件及观察人年，拟合诊断和系数协方差另存。",
  "该脚本只读原始RDS，只进行数据准备、AJ估计和统计率拟合，不递推健康状态、不进行经济学模拟。", "",
  "复现：", "```powershell", "& 'D:/ProgramFiles/R-4.5.1/bin/Rscript.exe' --vanilla 'leach_econ_stage_input_treeage_20261025/R/prepare_fullage_inputs.R'", "```")
writeLines(enc2utf8(readme),file.path(out,"README_inputs.md"),useBytes=TRUE)
cat("PASS full-age inputs ready:",out,"\n");print(group_summary);print(extremes);print(fitstats)
