# Catalog preparation and exact baseline eligibility counts only; no simulation.
options(stringsAsFactors=FALSE,width=180)
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(digest))
fa<-grep("^--file=",commandArgs(FALSE),value=TRUE)
stopifnot(length(fa)==1L)
script<-normalizePath(sub("^--file=","",fa),winslash="/",mustWork=TRUE)
project<-normalizePath(file.path(dirname(script),".."),winslash="/",mustWork=TRUE)
out<-file.path(project,"data")
profile_path<-file.path(out,"individual_profiles.csv")
input_manifest_path<-file.path(out,"input_manifest.json")
builder_path<-file.path(project,"R/build_stage_model.R")
sha<-function(p)digest::digest(file=p,algo="sha256",serialize=FALSE)
inputs<-read_json(input_manifest_path,simplifyVector=TRUE)
x<-fread(profile_path)
stopifnot(nrow(x)==inputs$cohort$N,all(x$age0>=18 & x$age0<85),!anyNA(x),
  !anyDuplicated(x$row_index),all(x$guide0 %in% 0:1),all(x$risk5>=0 & x$risk5<1))
profile_sha<-sha(profile_path)
source_nns_path<-inputs$locked_NNS$path
source_nns<-readRDS(source_nns_path)
nns_row<-as.data.table(source_nns$thresholds)[Scenario=="NNS matched" & Model=="LEACH-LC"]
stopifnot(nrow(nns_row)==1L,nns_row$Field=="ELWF")
nns_cutoff<-as.numeric(nns_row$Threshold);rm(source_nns)

# Model-variable contract confirmed with the native model/runner author.
root_columns<-c("screen_enabled","strategy_type","risk_threshold","screen_min_age","screen_stop_age",
  "screen_rounds","n_cycles","economic_end_age","calibration_mode","mortality_calibration_mode","psa_on")
builder_text<-readLines(builder_path,warn=FALSE,encoding="UTF-8")
root_names_present<-vapply(root_columns,function(nm)any(grepl(paste0("\\b",nm,"\\s*="),builder_text)),logical(1))
if(!all(root_names_present)) stop("Model root variables not yet available: ",paste(root_columns[!root_names_present],collapse=", "))

make_row<-function(id,type,threshold=0,min_age=18,stop_age=85,family,role,label) {
  data.table(strategy_id=id,screen_enabled=as.integer(type!=0),strategy_type=as.integer(type),
    risk_threshold=threshold,screen_min_age=min_age,screen_stop_age=stop_age,screen_rounds=10L,n_cycles=268L,
    economic_end_age=85,calibration_mode=0L,mortality_calibration_mode=0L,psa_on=0L,
    meta_policy_family=family,meta_role=role,meta_threshold5_percent=100*threshold,meta_label_zh=label,
    meta_eligibility_timing="baseline_once_no_later_entry",
    meta_threshold_horizon="five_year_risk",
    meta_schedule="t=0..9 annually while age<screen_stop_age; stop screening at diagnosis/death; economic followup to85",
    meta_stage_parameters="shared_across_all_strategies")
}
rows<-list(
  make_row("NoScreen",0,family="NoScreen",role="reference",label="无筛查"),
  make_row("Guide_common10y_85",2,family="Guideline",role="primary_guideline_reference",label="指南基线资格＋共同10轮/85岁日程"),
  make_row("Guide_stop75",2,stop_age=75,family="Guideline",role="guideline_schedule_scenario",label="指南基线资格＋75岁停止筛查情景"),
  make_row("NNS_all",3,nns_cutoff,family="NNS",role="primary_NNS_reference",label="原NNS精确五年风险阈值；不加年龄门槛"),
  make_row("NNS40",3,nns_cutoff,min_age=40,family="NNS",role="historical_reference",label="原NNS精确五年风险阈值＋基线≥40岁（历史参考）"),
  make_row("NNS55",3,nns_cutoff,min_age=55,family="NNS",role="historical_reference",label="原NNS精确五年风险阈值＋基线≥55岁（历史参考）"),
  make_row("AllScreen",1,0,family="LEACH",role="grid_zero_threshold",label="LEACH五年风险≥0%：全部入选")
)
grid<-sort(unique(c((1:4)/10000,(1:100)/2000,(21:48)/400)))
stopifnot(length(grid)==132L,min(grid)==.0001,max(grid)==.12,!(nns_cutoff %in% grid))
for(threshold in grid) {
  id<-sprintf("LEACH_T%06d",as.integer(round(threshold*1e6)))
  rows[[length(rows)+1L]]<-make_row(id,1,threshold,family="LEACH",role="primary_threshold_grid",
    label=sprintf("LEACH五年风险≥%.4f%%；不加年龄门槛",100*threshold))
}
rows[[length(rows)+1L]]<-make_row("LEACH_NNS_exact",1,nns_cutoff,family="LEACH",role="exact_NNS_threshold_on_LEACH_rule",
  label=sprintf("LEACH五年风险≥%.14g%%（原NNS精确点）",100*nns_cutoff))
catalog<-rbindlist(rows)
stopifnot(nrow(catalog)==140L,!anyDuplicated(catalog$strategy_id),all(catalog$screen_rounds==10L),
  all(catalog$n_cycles==268L),all(catalog$economic_end_age==85))
guide<-x$guide0==1L;nnsall<-x$risk5>=nns_cutoff
counts<-vector("list",nrow(catalog))
elig_hash<-policy_hash<-character(nrow(catalog))
for(i in seq_len(nrow(catalog))) {
  s<-catalog[i]
  eligible<-switch(as.character(s$strategy_type),"0"=rep(FALSE,nrow(x)),"2"=guide,
    "1"=x$risk5>=s$risk_threshold,"3"=x$risk5>=s$risk_threshold)
  eligible<-eligible & x$age0>=s$screen_min_age & x$age0<s$screen_stop_age & s$screen_enabled==1L
  # This vector is for equality checking only, not projected actual examinations.
  planned_rounds<-ifelse(eligible,pmin(s$screen_rounds,pmax(0,ceiling(s$screen_stop_age-x$age0))),0L)
  elig_hash[i]<-digest::digest(eligible,algo="sha256")
  policy_hash[i]<-digest::digest(as.integer(planned_rounds),algo="sha256")
  counts[[i]]<-data.table(strategy_id=s$strategy_id,policy_family=s$meta_policy_family,
    risk_threshold5=s$risk_threshold,threshold5_percent=100*s$risk_threshold,
    baseline_min_age=s$screen_min_age,screen_stop_age=s$screen_stop_age,
    cohort_n=nrow(x),baseline_eligible_n=sum(eligible),eligible_fraction=sum(eligible)/nrow(x),
    eligible_under50_n=sum(eligible & x$age0<50),eligible_at_least50_n=sum(eligible & x$age0>=50),
    eligible_male_n=sum(eligible & x$sex==0),eligible_female_n=sum(eligible & x$sex==1),
    eligible_ever_smoker_n=sum(eligible & x$ever_smoker==1),
    guide0_n=sum(guide),guide_intersection_n=sum(eligible & guide),
    strategy_only_vs_guide_n=sum(eligible & !guide),guide_only_n=sum(!eligible & guide),
    neither_strategy_nor_guide_n=sum(!eligible & !guide),
    nns_all_intersection_n=sum(eligible & nnsall),
    selected_age_min=if(any(eligible))min(x$age0[eligible])else NA_real_,
    selected_age_mean=if(any(eligible))mean(x$age0[eligible])else NA_real_,
    selected_age_max=if(any(eligible))max(x$age0[eligible])else NA_real_,
    selected_risk5_min=if(any(eligible))min(x$risk5[eligible])else NA_real_,
    selected_risk5_mean=if(any(eligible))mean(x$risk5[eligible])else NA_real_,
    selected_risk5_max=if(any(eligible))max(x$risk5[eligible])else NA_real_,
    zero_eligible=sum(eligible)==0L,all_eligible=all(eligible),
    interpretation="Exact baseline eligibility in actual source profiles; not a Monte Carlo result or lifetime LDCT count")
}
counts<-rbindlist(counts)
catalog[,`:=`(meta_eligibility_sha256=elig_hash,meta_schedule_policy_sha256=policy_hash)]
catalog[,`:=`(meta_same_eligibility_strategy_ids=paste(strategy_id,collapse=";"),
  meta_eligibility_equivalent_strategy_count=.N),by=meta_eligibility_sha256]
catalog[,`:=`(meta_equivalent_policy_strategy_ids=paste(strategy_id,collapse=";"),
  meta_equivalent_policy_strategy_count=.N),by=meta_schedule_policy_sha256]
catalog[,meta_zero_eligible:=counts$zero_eligible]
catalog[,meta_all_eligible:=counts$all_eligible]
catalog[,meta_representative_policy_id:=strategy_id[1L],by=meta_schedule_policy_sha256]
counts<-merge(counts,catalog[,.(strategy_id,eligibility_sha256=meta_eligibility_sha256,
  schedule_policy_sha256=meta_schedule_policy_sha256,same_eligibility_strategy_ids=meta_same_eligibility_strategy_ids,
  equivalent_policy_strategy_ids=meta_equivalent_policy_strategy_ids)],by="strategy_id",sort=FALSE)
counts<-counts[match(catalog$strategy_id,strategy_id)]
stopifnot(all(counts$eligible_under50_n+counts$eligible_at_least50_n==counts$baseline_eligible_n),
  all(counts$eligible_male_n+counts$eligible_female_n==counts$baseline_eligible_n),
  all(counts$guide_intersection_n+counts$strategy_only_vs_guide_n==counts$baseline_eligible_n),
  all(counts$guide_intersection_n+counts$guide_only_n==sum(guide)),
  all(counts$guide_intersection_n+counts$strategy_only_vs_guide_n+counts$guide_only_n+counts$neither_strategy_nor_guide_n==nrow(x)))
leach_grid_counts<-counts[policy_family=="LEACH"][order(risk_threshold5)]
stopifnot(all(diff(leach_grid_counts$baseline_eligible_n)<=0L),
  counts[strategy_id=="AllScreen",baseline_eligible_n]==nrow(x),
  counts[strategy_id=="NoScreen",baseline_eligible_n]==0L,
  identical(catalog[strategy_id=="NNS_all",meta_schedule_policy_sha256],
    catalog[strategy_id=="LEACH_NNS_exact",meta_schedule_policy_sha256]),
  counts[strategy_id=="LEACH_T120000",baseline_eligible_n]==0L,
  identical(catalog[strategy_id=="NoScreen",meta_schedule_policy_sha256],
    catalog[strategy_id=="LEACH_T120000",meta_schedule_policy_sha256]))

write_csv<-function(z,name){z<-copy(z);for(nm in names(z)[vapply(z,is.double,logical(1))])
  set(z,j=nm,value=ifelse(is.na(z[[nm]]),NA_character_,sprintf("%.17g",z[[nm]])))
  fwrite(z,file.path(out,name),na="")}
write_csv(catalog,"strategy_catalog.csv")
write_csv(counts,"strategy_eligibility_counts.csv")
# Verify that CSV serialization did not round the locked cutoff.
roundtrip<-fread(file.path(out,"strategy_catalog.csv"))
stopifnot(all(roundtrip[strategy_id %in% c("NNS_all","NNS40","NNS55","LEACH_NNS_exact"),risk_threshold]==nns_cutoff),
  identical(profile_sha,sha(profile_path)))
duplicates<-catalog[meta_equivalent_policy_strategy_count>1,
  .(strategy_ids=meta_equivalent_policy_strategy_ids[1L],count=.N),by=meta_schedule_policy_sha256]
manifest<-list(status="PASS_strategy_catalog_and_observed_baseline_counts_only",created_at=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),
  script=list(path=script,sha256=sha(script)),
  inputs=list(profiles=list(path=profile_path,sha256=profile_sha),
    profile_manifest=list(path=input_manifest_path,sha256=sha(input_manifest_path)),
    original_NNS_results=list(path=source_nns_path,sha256=sha(source_nns_path)),
    model_builder_contract=list(path=builder_path,sha256_at_catalog_creation=sha(builder_path))),
  model_root_contract=as.list(setNames(rep(TRUE,length(root_columns)),root_columns)),
  type_definition=list(NoScreen=0,LEACH_and_AllScreen=1,Guideline=2,NNS=3),
  thresholds=list(unit="five-year absolute risk probability",grid_probability="0;0.0001,0.0002,0.0003,0.0004;0.0005..0.05 by0.0005;0.0525..0.12 by0.0025;locked_NNS_exact",
    locked_NNS_probability=nns_cutoff,locked_NNS_probability_17digits=sprintf("%.17g",nns_cutoff),
    actual_risk5_min=min(x$risk5),actual_risk5_max=max(x$risk5),
    highest_nonzero_LEACH_threshold_probability=max(leach_grid_counts[baseline_eligible_n>0,risk_threshold5]),
    highest_nonzero_LEACH_threshold_eligible_n=leach_grid_counts[baseline_eligible_n>0][which.max(risk_threshold5),baseline_eligible_n],
    range_interpretation="The grid spans0..12%, covering the full observed risk range.12% selects nobody and provides a NoScreen equivalence check. Discrete grid maxima still require local threshold refinement."),
  policy_definition=list(population="All387931 real baseline profiles age18..<85; original joint age/sex/smoking/risk/guide distribution",
    LEACH="risk5>=threshold at baseline; screen_min_age18 reflects cohort support only, no extra age gate",
    Guide_common10y_85="Original guide0:50<=age0<75 plus qualifying features; common10 planned rounds stopping before85",
    Guide_stop75="Same baseline guide0; annual screening stops before75; economic followup still ends85",
    NNS_all="Exact historical NNS threshold applied to all baseline profiles without added age restriction",
    NNS40_and_NNS55="Historical references: exact cutoff and baseline age>=40 or>=55; no later age entry",
    schedule="At t0..9 annually while alive, undiagnosed and attained age<screen_stop_age; each person's eligibility frozen",
    economic_followup="268 quarterly cycles ensure youngest age18 reaches85; economic_end_age85 shared",
    stage_parameters="Shared; not varied by strategy table",
    counts="Observed exact baseline eligibility, not simulated first-round scans, future scans or outcomes",
    equality="Eligibility SHA hashes the full logical membership vector. Policy SHA hashes each person's available0..10 screening rounds before stop age, assuming alive/undiagnosed only for equality; these are not predicted examinations."),
  summary=list(strategies=nrow(catalog),LEACH_strategies=sum(catalog$meta_policy_family=="LEACH"),
    reference_strategies=sum(catalog$meta_policy_family!="LEACH"),unique_baseline_eligibility_sets=uniqueN(elig_hash),
    unique_policy_schedules=uniqueN(policy_hash),cohort_n=nrow(x),cohort_under50=sum(x$age0<50),
    cohort_at_least50=sum(x$age0>=50),guide0_n=sum(guide),NNS_all_n=sum(nnsall),
    zero_eligible_strategies=catalog[meta_zero_eligible==TRUE,strategy_id],
    all_eligible_strategies=catalog[meta_all_eligible==TRUE,strategy_id]),
  duplicate_policy_sets=duplicates,
  validation=list(root_variable_names_present=all(root_names_present),strategy_names_unique=TRUE,
    exact_NNS_cutoff_roundtrip=TRUE,eligibility_counts_conserved=TRUE,LEACH_counts_monotone_with_threshold=TRUE,
    NNS_all_equals_LEACH_exact_on_actual_profiles=TRUE,threshold12percent_equals_NoScreen=TRUE,source_profiles_unchanged=TRUE,
    individual_outcomes_or_dates_used=FALSE,TreeAge_executed=FALSE,plot_created=FALSE),
  outputs=list(strategy_catalog=list(path=file.path(out,"strategy_catalog.csv"),sha256=sha(file.path(out,"strategy_catalog.csv"))),
    eligibility_counts=list(path=file.path(out,"strategy_eligibility_counts.csv"),sha256=sha(file.path(out,"strategy_eligibility_counts.csv")))))
write_json(manifest,file.path(out,"strategy_catalog_manifest.json"),pretty=TRUE,auto_unbox=TRUE,null="null",digits=NA)
cat("PASS catalog:",nrow(catalog),"strategies;",uniqueN(elig_hash),"eligibility sets;",uniqueN(policy_hash),"policy schedules\n")
print(counts[strategy_id %in% c("NoScreen","Guide_common10y_85","Guide_stop75","NNS_all","NNS40","NNS55","AllScreen","LEACH_T000100","LEACH_T050000","LEACH_NNS_exact"),
  .(strategy_id,risk_threshold5,baseline_eligible_n,eligible_under50_n,eligible_at_least50_n,guide_intersection_n,equivalent_policy_strategy_ids)])
print(leach_grid_counts[baseline_eligible_n>0][which.max(risk_threshold5),.(strategy_id,risk_threshold5,baseline_eligible_n)])
