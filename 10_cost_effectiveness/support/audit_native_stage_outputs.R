# Read-only audit of genuine TreeAge reports. No COM calls or disease simulation.
# Args: project_directory [cohort_output_prefix] [production_output_directory]
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(xml2);library(digest)})
args<-commandArgs(trailingOnly=TRUE)
root<-normalizePath(if(length(args))args[1] else 'leach_econ_stage_input_treeage_20261025',winslash='/',mustWork=TRUE)
prefix<-if(length(args)>=2)args[2] else file.path(root,'results/native_qa/native')
production_dir<-if(length(args)>=3)args[3] else file.path(root,'results/native_firstorder_10000')
out<-file.path(root,'results/native_output_audit.json')
checks<-list();notes<-character();cohort_complete<-FALSE;production_complete<-FALSE
hash<-function(p)digest(file=p,algo='sha256',serialize=FALSE)
check<-function(name,passed,detail=NULL,scope='cohort'){
 checks[[length(checks)+1L]]<<-list(scope=scope,name=name,passed=isTRUE(passed),detail=detail)
 invisible(passed)
}
close<-function(x,y,tol=1e-9){if(!length(x)&&!length(y))return(TRUE);all(is.finite(x))&&all(is.finite(y))&&max(abs(x-y))<=tol*max(1,abs(x),abs(y))}
payoff_names<-c('Cost','QALY','LDCT','Screen detected','LC confirmed','LC deaths','Competing deaths before LC','First LDCT','Life years')
if(file.exists(paste0(prefix,'.manifest.json'))){
 m<-read_json(paste0(prefix,'.manifest.json'),simplifyVector=TRUE)
 check('native_cohort_completed_successfully',isTRUE(m$success),list(completed=m$completed_cases,error=m$error))
 if(isTRUE(m$success)){
  check('cohort_model_hash_matches',file.exists(m$model_path)&&hash(m$model_path)==m$model_sha256)
  check('cohort_input_hash_matches',file.exists(m$cases_csv)&&hash(m$cases_csv)==m$cases_sha256)
  check('cohort_output_hashes_match',hash(paste0(prefix,'.csv'))==m$output_sha256&&hash(paste0(prefix,'.compact.csv'))==m$compact_sha256)
  cases<-fread(m$cases_csv);end<-fread(paste0(prefix,'.csv'));trace<-fread(paste0(prefix,'.compact.csv'))
  check('all_thirteen_requested_cases_present',nrow(end)==13L&&setequal(end$case_id,cases$case_id))
  required<-paste0('payoff',1:9);check('all_nine_payoffs_exported',all(required%in%names(end)))
  stopifnot(all(required%in%names(end)))
  state_cols<-grep('^state_',names(trace),value=TRUE)
  check('native_trace_probability_sums',max(abs(rowSums(as.matrix(trace[,..state_cols]))-1))<1e-8)
  check('native_trace_probabilities_nonnegative',min(as.matrix(trace[,..state_cols]))>=-1e-12)
  check('finite_nonnegative_cohort_rewards',all(is.finite(as.matrix(end[,..required])))&&min(as.matrix(end[,..required]))>=-1e-10)
  final<-trace[stage==n_cycles]
  final_timing_error<-max(vapply(1:9,function(k)max(abs(final[[paste0('payoff',k,'_at_entry')]]-final[[paste0('payoff',k,'_through_cycle')]])),0))
  check('final_stage_has_no_extra_quarter',final_timing_error<1e-10,list(max_abs_difference=final_timing_error))
  q<-function(id,k){z<-end[case_id==id][[paste0('payoff',k)]];stopifnot(length(z)==1);z}
  no_cancer<-c('NoCancer_NoScreen','NoCancer_TenScans','NoCancer_Age84p9','GuideAge74p9_CommonSchedule','GuideAge74p9_Stop75')
  check('no_onset_no_initial_U_has_no_lung_cancer',all(vapply(no_cancer,function(id)max(abs(vapply(c(4,5,6),function(k)q(id,k),0)))<1e-12,TRUE)))
  check('no_cancer_no_screen_has_zero_cost_and_CT',all(vapply(c(1,3,8),function(k)abs(q('NoCancer_NoScreen',k))<1e-12,TRUE)))
  check('ten_scans_only_during_twenty_year_followup',close(q('NoCancer_TenScans',3),10)&&close(q('NoCancer_TenScans',8),1)&&close(q('NoCancer_TenScans',9),20))
  check('age84p9_has_exactly_one_scan_and_point1_life_year',close(q('NoCancer_Age84p9',3),1)&&close(q('NoCancer_Age84p9',8),1)&&close(q('NoCancer_Age84p9',9),.1))
  check('sensitivity_zero_has_no_screen_detected_cancer',abs(q('Occult_Se0',4))<1e-12&&q('Occult_Se0',5)>0)
  health<-c(2,5,6,7,9)
  check('sensitivity_zero_preserves_no_screen_health_paths',all(vapply(health,function(k)close(q('Occult_Se0',k),q('Occult_NoScreen',k)),TRUE)))
  check('sensitivity_one_detects_all_initial_occult_cases_once',close(q('Occult_Se1',4),1)&&close(q('Occult_Se1',5),1)&&close(q('Occult_Se1',3),1)&&close(q('Occult_Se1',8),1))
  check('all_cost_parameters_zero_gives_zero_cost',abs(q('AllCostsZero',1))<1e-12&&q('AllCostsZero',2)>0&&q('AllCostsZero',4)>0)
  check('screen_disabled_matches_no_screen_all_payoffs',all(vapply(1:9,function(k)close(q('ScreenDisabled',k),q('Natural_NoScreen',k)),TRUE)))
  check('baseline_ineligible_guideline_never_enters_after_age50',q('GuideBaselineIneligible',3)==0&&all(vapply(1:9,function(k)close(q('GuideBaselineIneligible',k),q('GuideBaselineIneligible_NoScreen',k)),TRUE)))
  check('guideline_schedule_distinction_is_preserved',close(q('GuideAge74p9_CommonSchedule',3),10)&&close(q('GuideAge74p9_Stop75',3),1))
  model<-read_xml(m$model_path);dn<-xml_find_all(model,'/*[local-name()="XMI"]/*[local-name()="Tree"]/Node[1]/Definition')
  defs<-setNames(xml_attr(dn,'Value'),xml_attr(dn,'Variable'))
  c_ct<-as.numeric(defs[['c_ldct']]);referral<-as.numeric(defs[['p_annual_referral_never']])*as.numeric(defs[['c_biopsy_diagnosis']])
  disc<-as.numeric(defs[['discount_cost_annual']]);dq<-as.numeric(defs[['discount_qaly_annual']]);u<-as.numeric(defs[['u_no_clinical_lc']])
  cost10<-c_ct*sum((1+disc)^-(0:9))+referral*sum((1+disc)^-(1:9))
  check('ten_scan_cost_equals_CT_plus_nine_referral_bundles',close(q('NoCancer_TenScans',1),cost10),list(expected=cost10,actual=q('NoCancer_TenScans',1)))
  check('first_scan_has_no_referral_bundle',close(q('NoCancer_Age84p9',1),c_ct),list(expected=c_ct,actual=q('NoCancer_Age84p9',1)))
  q20<-u*sum(.25*(1+dq)^-((0:79)*.25+.125))
  check('quarterly_utility_and_discount_match_analytic_no_disease_case',close(q('NoCancer_TenScans',2),q20)&&close(q('NoCancer_NoScreen',2),q20),list(expected=q20,actual=q('NoCancer_TenScans',2)))
  check('fractional_final_quarter_QALY_matches_point1_year',close(q('NoCancer_Age84p9',2),u*.1*(1+dq)^-.05))
  check('cohort_counts_obey_case_and_death_bounds',all(end$payoff4<=end$payoff5+1e-10)&&all(end$payoff6<=end$payoff5+1e-10)&&all(end$payoff5+end$payoff7<=1+1e-10)&&all(end$payoff8<=1+1e-10)&&all(end$payoff3<=10+1e-10))
  cohort_complete<-all(vapply(Filter(function(x)x$scope=='cohort',checks),`[[`,TRUE,'passed'))
 }
}else notes<-c(notes,'Native cohort QA output is not yet available; this audit has not executed TreeAge.')

batch_path<-file.path(production_dir,'batch.manifest.json')
if(file.exists(batch_path)){
 b<-read_json(batch_path,simplifyVector=TRUE)
 files<-list.files(production_dir,pattern='\\.all_data\\.csv$',full.names=TRUE)
 profiles<-fread(file.path(root,'data/individual_profiles.csv'))
 catalog<-fread(file.path(root,'data/strategy_catalog.csv'))
 profile_cols<-c('dist_person','profile_position','profile_row','profile_age0','profile_risk5','profile_guide0','profile_sex','profile_ever_smoker','profile_under50','profile_guide_features')
 # Native CSV exports stage tracker suffixes in lowercase.
 counts<-c('n_clinical','n_dco','n_false_positive',paste0('n_screen_',c('i','ii','iii','iv')),paste0('n_clinical_',c('i','ii','iii','iv')))
 cost_cols<-c('cost_ldct','cost_referral','cost_prediagnosis','cost_biopsy','cost_treatment','cost_terminal')
 event_cols<-c('dx_route','dx_stage','dx_time','dx_age','dx_round','first_screen_round')
 first_profile_hash<-NULL;policy_files<-list();equivalence<-list();summary<-list()
 for(file in files){
  id<-sub('\\.all_data\\.csv$','',basename(file));mp<-sub('\\.all_data\\.csv$','.manifest.json',file)
  if(!file.exists(mp)){notes<-c(notes,paste('Pending strategy manifest:',id));next}
  sm<-read_json(mp,simplifyVector=TRUE)
  if(!isTRUE(sm$success)){notes<-c(notes,paste('Incomplete strategy:',id));next}
  check(paste0(id,': file hash'),hash(file)==sm$all_data_sha256,scope='production')
  d<-fread(file,check.names=FALSE)
  needed<-c(payoff_names,profile_cols,counts,cost_cols,event_cols)
  check(paste0(id,': columns'),all(needed%in%names(d)),scope='production');stopifnot(all(needed%in%names(d)))
  check(paste0(id,': exactly10000 native trials'),nrow(d)==10000L&&sm$trials==10000L&&sm$samples==0&&sm$mode=='trials',scope='production')
  numeric<-as.matrix(d[,..needed]);check(paste0(id,': finite outputs'),all(is.finite(numeric)),scope='production')
  pos<-as.integer(round(d$profile_position));source<-profiles[pos]
  joint_error<-max(abs(d$profile_age0-source$age0),abs(d$profile_risk5-source$risk5),abs(d$profile_guide0-source$guide0),abs(d$profile_sex-source$sex),abs(d$profile_ever_smoker-source$ever_smoker),abs(d$profile_guide_features-source$guide_features),abs(d$profile_row-source$row_index))
  check(paste0(id,': actual source joint profiles'),all(pos>=1&pos<=nrow(profiles))&&joint_error<1e-10&&all(d$profile_under50==as.integer(source$age0<50)),list(max_abs_error=joint_error),scope='production')
  uposition<-d$dist_person*nrow(profiles)
  check(paste0(id,': uniform draw maps to profile row'),all(uposition>=pos-1-1e-6 & uposition<=pos+1e-6),scope='production')
  ph<-digest(as.matrix(d[,..profile_cols]),algo='sha256')
  if(is.null(first_profile_hash))first_profile_hash<-ph
  check(paste0(id,': paired initial individuals'),ph==first_profile_hash,scope='production')
  vv<-sm$root_variable_overrides
  val<-function(name,fallback){if(!is.null(vv[[name]]))as.numeric(vv[[name]]) else fallback}
  st<-val('strategy_type',0);threshold<-val('risk_threshold',0);minimum<-val('screen_min_age',18);stop_age<-val('screen_stop_age',85);rounds<-val('screen_rounds',10)
  eligible<-if(st==0||val('screen_enabled',0)==0)rep(FALSE,nrow(d)) else if(st==2)source$guide0==1 & source$age0>=minimum else source$risk5>=threshold & source$age0>=minimum
  eligible<-eligible & source$age0<stop_age
  check(paste0(id,': first LDCT exactly matches frozen eligibility'),all(d[['First LDCT']]==as.numeric(eligible)),scope='production')
  max_scans<-ifelse(eligible,pmax(0,pmin(rounds,ceiling(stop_age-d$profile_age0-1e-12))),0)
  check(paste0(id,': LDCT schedule bounds'),all(d$LDCT>=0&d$LDCT<=max_scans+1e-10),scope='production')
  discrete<-c('LDCT','Screen detected','LC confirmed','LC deaths','Competing deaths before LC','First LDCT',counts)
  dm<-as.matrix(d[,..discrete]);check(paste0(id,': integer event counts'),min(dm)>=0&&max(abs(dm-round(dm)))<1e-10,scope='production')
  sc<-rowSums(as.matrix(d[,paste0('n_screen_',c('i','ii','iii','iv')),with=FALSE]));cl<-rowSums(as.matrix(d[,paste0('n_clinical_',c('i','ii','iii','iv')),with=FALSE]))
  check(paste0(id,': unique diagnosis and death'),all(d[['LC confirmed']]<=1 & d[['LC deaths']]<=d[['LC confirmed']] & d[['LC confirmed']]+d[['Competing deaths before LC']]<=1 & d[['Screen detected']]==sc & d$n_clinical==cl & sc+cl+d$n_dco==d[['LC confirmed']]),scope='production')
  check(paste0(id,': FP and cost components'),all(d$n_false_positive<=d$LDCT)&&close(d$Cost,rowSums(as.matrix(d[,..cost_cols]))),scope='production')
  check(paste0(id,': life years and QALY bounds'),all(d[['Life years']]>=0 & d[['Life years']]<=85-d$profile_age0+1e-9 & d$QALY>=0 & d$QALY<=d[['Life years']]+1e-9),scope='production')
  diagnosed<-d[['LC confirmed']]==1
  check(paste0(id,': diagnosis timing'),all(d$dx_age[diagnosed]<85+1e-9 & d$dx_time[diagnosed]>=0)&&close(d$dx_age[diagnosed],d$profile_age0[diagnosed]+d$dx_time[diagnosed]),scope='production')
  screen_dx<-d$dx_route==1
  check(paste0(id,': screening diagnosis only during scheduled rounds'),all(eligible[screen_dx])&&all(d$dx_time[screen_dx]<rounds & abs(d$dx_time[screen_dx]-round(d$dx_time[screen_dx]))<1e-10 & d$dx_age[screen_dx]<stop_age),scope='production')
  policy<-catalog[strategy_id==id,meta_schedule_policy_sha256]
  if(length(policy)==1L){
   if(is.null(policy_files[[policy]]))policy_files[[policy]]<-file else{
    ref<-fread(policy_files[[policy]],check.names=FALSE,select=c(payoff_names,counts,cost_cols,event_cols))
    actual<-as.matrix(d[,c(payoff_names,counts,cost_cols,event_cols),with=FALSE]);reference<-as.matrix(ref)
    rel<-max(abs(actual-reference)/pmax(1,abs(reference)))
    check(paste0(id,': equivalent policy paired outputs'),rel<1e-10,list(reference=basename(policy_files[[policy]]),max_scaled_difference=rel),scope='production')
    equivalence[[length(equivalence)+1L]]<-data.table(strategy=id,reference=basename(policy_files[[policy]]),max_scaled_difference=rel)
   }
  }
  summary[[length(summary)+1L]]<-data.table(strategy_id=id,N=nrow(d),first_LDCT=sum(d[['First LDCT']]),total_LDCT=sum(d$LDCT),LC=sum(d[['LC confirmed']]),screen_LC=sum(d[['Screen detected']]),mean_cost=mean(d$Cost),mean_QALY=mean(d$QALY))
 }
 if(length(summary))fwrite(rbindlist(summary),file.path(root,'results/native_output_audit_strategy_counts.csv'))
 if(length(equivalence))fwrite(rbindlist(equivalence),file.path(root,'results/native_output_audit_equivalent_pairs.csv'))
 production_complete<-isTRUE(b$success)&&length(summary)==b$requested_strategies&&b$trials==10000L&&all(vapply(Filter(function(x)x$scope=='production',checks),`[[`,TRUE,'passed'))
 if(!isTRUE(b$success))notes<-c(notes,'Production batch is still incomplete; verified completed strategies are reported separately.')
}else notes<-c(notes,'The10000-trial production batch is not yet available.')
failed<-any(!vapply(checks,`[[`,TRUE,'passed'))
status<-if(failed)'FAIL' else if(cohort_complete&&production_complete)'PASS' else 'PARTIAL_OR_PENDING'
result<-list(status=status,success=identical(status,'PASS'),cohort_QA_complete=cohort_complete,production10000_complete=production_complete,
 audit_type='Independent read-only audit of actual native TreeAge outputs; no COM and no disease propagation in R',
 cohort_prefix=prefix,production_directory=production_dir,checks=checks,notes=notes,generated_at=as.character(Sys.time()))
write_json(result,out,pretty=TRUE,auto_unbox=TRUE,digits=NA)
cat('Native output audit ',status,'; cohort=',cohort_complete,'; production10000=',production_complete,'; ',length(checks),' checks.\n',sep='')
if(failed)stop('Native output checks failed; inspect ',out)
