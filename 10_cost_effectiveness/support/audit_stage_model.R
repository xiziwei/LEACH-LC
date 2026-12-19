# Independent static and one-cycle numeric QA. This does not run COM, simulate
# individual histories, fit parameters, or alter any model or engine script.
suppressPackageStartupMessages({library(xml2);library(data.table);library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
project <- normalizePath(if(length(args)) args[1] else 'leach_econ_stage_input_treeage_20261025',winslash='/',mustWork=TRUE)
cal_path <- file.path(project,'models/LEACH_stage_input_calibration_uncalibrated_v1.trex')
prod_path <- file.path(project,'models/LEACH_stage_input_uncalibrated_v1.trex')
out <- file.path(project,'results/model_static_audit.json')
checks <- list()
check <- function(name,passed,detail=NULL) {
 checks[[length(checks)+1L]] <<- list(name=name,passed=isTRUE(passed),detail=detail)
 invisible(passed)
}
root_path <- '/*[local-name()="XMI"]/*[local-name()="Tree"]/*[local-name()="Node"][1]'
cal_doc <- read_xml(cal_path); prod_doc <- read_xml(prod_path)
cr <- xml_find_first(cal_doc,root_path); pr <- xml_find_first(prod_doc,root_path)
getdefs <- function(r){d<-xml_find_all(r,'./Definition');setNames(xml_attr(d,'Value'),xml_attr(d,'Variable'))}
cd<-getdefs(cr);pd<-getdefs(pr)
compare_names<-setdiff(names(cd),c('profile_n','calibration_mode'))
check('production_and_calibration_equations_identical',identical(cd[compare_names],pd[compare_names]))
# Generated XML IDs differ; compare scientific content rather than raw XML.
sig<-function(r){q<-xml_find_all(r,'./Node');vapply(q,function(s){paste(c(xml_attr(s,'NameID'),xml_attr(s,'Label'),xml_attr(s,'NodeType'),xml_attr(xml_find_all(s,'.//Prob'),'Value'),xml_attr(xml_find_all(s,'.//MarkovData'),'MarkovJumpState'),xml_attr(xml_find_all(s,'.//TransitionReward'),'Value'),xml_attr(xml_find_all(s,'.//Modification'),'Tracker'),xml_attr(xml_find_all(s,'.//Modification'),'Value')),collapse='|')},'')}
check('production_and_calibration_branch_structure_identical',identical(sig(cr),sig(pr)))
states<-xml_find_all(pr,'./Node');state_names<-xml_attr(states,'Label')
check('exact_eight_states',identical(state_names,c('N0','U','D_I','D_II','D_III','D_IV','DEAD_LC','DEAD_OTHER')))
check('zero_state_rewards',all(xml_attr(xml_find_all(pr,'.//StateReward/*'),'Value')=='0'))
jumps<-xml_attr(xml_find_all(pr,'.//MarkovData[@MarkovJumpState]'),'MarkovJumpState')
check('all_jump_targets_exist',all(jumps%in%state_names))
check('production_person_distribution_sampled_once_per_trial',xml_attr(xml_find_first(prod_doc,'//*[local-name()="Tree"]/Distribution[@NameID="dist_person"]'),'SamplingRate')=='Sample1stOrderTrials')
track_nodes<-xml_find_all(prod_doc,'//*[local-name()="Tree"]/Tracker')
track_names<-xml_attr(track_nodes,'NameID')
check('all_trackers_start_zero',all(xml_attr(track_nodes,'DefaultValue')=='0'))
mod_nodes<-xml_find_all(pr,'.//Modification')
check('all_modification_targets_defined',all(xml_attr(mod_nodes,'Tracker')%in%track_names))
profile_trackers<-c('profile_position','profile_row','profile_age0','profile_risk5','profile_guide0','profile_sex','profile_ever_smoker','profile_under50','profile_guide_features')
profmods<-mod_nodes[xml_attr(mod_nodes,'Tracker')%in%profile_trackers]
freeze_ok<-mapply(function(n,v)grepl('if(_stage=0;',v,fixed=TRUE)&&endsWith(v,paste0(';',n,')')),xml_attr(profmods,'Tracker'),xml_attr(profmods,'Value'))
check('profile_trackers_modified_only_at_stage_zero',all(freeze_ok))
check('frozen_risk_and_guideline_after_stage_zero',grepl(';profile_risk5)',pd[['risk5']],fixed=TRUE)&&grepl(';profile_guide0)',pd[['guide0']],fixed=TRUE)&&grepl('age0',pd[['eligible0']],fixed=TRUE)&&!grepl('tRate',pd[['eligible0']],fixed=TRUE))
profiles<-fread(file.path(project,'data/individual_profiles.csv'))
rates<-fread(file.path(project,'data/age_rate_lookup.csv'))
rate_cols<-c('diagnosis_hazard','other_hazard_female','other_hazard_male','mean_baseline_risk_hazard')
profile_cols<-c('age0','sex','ever_smoker','risk5','guide0','guide_features','row_index')
pt<-xml_find_first(prod_doc,'//*[local-name()="Tree"]/Table[@NameID="tProfile"]')
profile_rows<-xml_find_all(pt,'./Row')
check('production_table_includes_all_actual_profiles',length(profile_rows)==nrow(profiles)&&as.numeric(pd[['profile_n']])==nrow(profiles),list(N=nrow(profiles)))
set.seed(20261025);tested_rows<-sort(unique(c(1L,nrow(profiles),sample.int(nrow(profiles),50L))))
table_error<-max(vapply(tested_rows,function(i){x<-scan(text=xml_attr(profile_rows[[i]],'Values'),quiet=TRUE);max(abs(x-as.numeric(profiles[i,..profile_cols])))},0))
check('sampled_joint_profile_rows_match_input',table_error<1e-12,list(rows=length(tested_rows),max_abs_error=table_error))
rt<-xml_find_all(prod_doc,'//*[local-name()="Tree"]/Table[@NameID="tRate"]/Row')
rate_error<-max(vapply(seq_along(rt),function(i){x<-scan(text=xml_attr(rt[[i]],'Values'),quiet=TRUE);max(abs(x-as.numeric(rates[i,..rate_cols])))},0))
check('all_rate_rows_match_input',length(rt)==nrow(rates)&&rate_error<1e-12,list(max_abs_error=rate_error))

# Translate only the scalar arithmetic used by this particular tree for a
# static single-cycle probability/reward check. TreeAge remains the production
# disease engine. There is no state propagation in this audit.
translate<-function(s){
 s<-gsub('tRate\\[([^]]+)\\]','rate_lookup(\\1)',s,perl=TRUE)
 s<-gsub('tProfile\\[([^]]+)\\]','profile_lookup(\\1)',s,perl=TRUE)
 s<-gsub('(?<![A-Za-z0-9_])_stage(?![A-Za-z0-9_])','stage_index',s,perl=TRUE)
 s<-gsub('\\bif\\(','ifelse(',s,perl=TRUE)
 s<-gsub('\\bln\\(','log(',s,perl=TRUE)
 s<-gsub(';',',',s,fixed=TRUE)
 gsub('(?<![<>=!])=(?!=)','==',s,perl=TRUE)
}
expr_cache<-new.env(parent=emptyenv())
parsed<-function(s){if(!exists(s,expr_cache,inherits=FALSE))assign(s,parse(text=translate(s))[[1]],expr_cache);get(s,expr_cache,inherits=FALSE)}
new_eval<-function(overrides){
 e<-new.env(parent=baseenv())
 e$rate_lookup<-function(a,c)approx(rates$age,rates[[rate_cols[c]]],xout=a,rule=2)$y
 e$profile_lookup<-function(i,c)profiles[[profile_cols[c]]][as.integer(i)]
 e$mod<-function(a,b)a%%b
 for(n in track_names)assign(n,0,e)
 for(n in names(overrides))assign(n,overrides[[n]],e)
 resolve<-function(n){
  if(exists(n,e,inherits=FALSE))return(get(n,e,inherits=FALSE))
  if(!n%in%names(pd))stop('Undefined scalar in static evaluator: ',n)
  p<-parsed(pd[[n]])
  for(v in all.vars(p))resolve(v)
  ans<-eval(p,e);assign(n,ans,e);ans
 }
 function(s){p<-parsed(s);for(v in all.vars(p))resolve(v);eval(p,e)}
}
event_rows<-list()
for(s in states){
 for(n in xml_find_all(s,'./Node')){
  rew<-xml_find_all(n,'./MarkovData/TransitionReward')
  ev<-list(origin=xml_attr(s,'Label'),label=xml_attr(n,'Label'),probability=xml_attr(xml_find_first(n,'./Prob'),'Value'),
   destination=xml_attr(xml_find_first(n,'./MarkovData'),'MarkovJumpState'),rewards=setNames(xml_attr(rew,'Value'),xml_attr(rew,'Set')),
   tracker_targets=xml_attr(xml_find_all(n,'./MarkovData/Modification'),'Tracker'),tracker_values=xml_attr(xml_find_all(n,'./MarkovData/Modification'),'Value'))
  event_rows[[length(event_rows)+1L]]<-ev
 }
}
active_origins<-state_names[!startsWith(state_names,'DEAD_')]
contexts<-list()
set.seed(20261025)
for(i in sample.int(nrow(profiles),100L)){
 p<-profiles[i]
 for(stage in c(0,4,36,40,ceiling((85-p$age0)*4))){
  contexts[[length(contexts)+1L]]<-list(stage_index=stage,dist_person=(i-.5)/nrow(profiles),profile_position=i,profile_row=p$row_index,
   profile_age0=p$age0,profile_risk5=p$risk5,profile_guide0=p$guide0,profile_sex=p$sex,profile_ever_smoker=p$ever_smoker,
   profile_guide_features=p$guide_features,strategy_type=1,risk_threshold=.001,calibration_mode=0)
 }
}
for(a in c(18,49.999,50,74.999,84.9,85))for(st in 0:2){
 contexts[[length(contexts)+1L]]<-list(stage_index=0,dist_person=.5,calibration_mode=1,cal_age=a,cal_sex=0,cal_smoke=0,cal_risk=.01,cal_guide=1,strategy_type=st)
}
contexts[[length(contexts)+1L]]<-list(stage_index=0,dist_person=.5,calibration_mode=1,cal_age=60,cal_sex=0,cal_risk=.01,mortality_calibration_mode=1,cal_diag_stage=4)
contexts[[length(contexts)+1L]]<-list(stage_index=0,dist_person=.5,calibration_mode=1,cal_age=60,cal_risk=0,strategy_type=1,risk_threshold=0,p_ldct_sensitivity=0,p_ldct_specificity=1,overall_onset_scale=0,other_scale=0)
for(sensitivity in c(0,1))for(specificity in c(0,1)){
 contexts[[length(contexts)+1L]]<-list(stage_index=0,dist_person=.5,calibration_mode=1,cal_age=60,cal_risk=.01,strategy_type=1,risk_threshold=0,p_ldct_sensitivity=sensitivity,p_ldct_specificity=specificity)
}
contexts[[length(contexts)+1L]]<-list(stage_index=0,dist_person=.5,calibration_mode=1,cal_age=60,cal_risk=.01,strategy_type=1,risk_threshold=0,
 p_inc0=as.numeric(pd[['p_u_clinical']])+as.numeric(pd[['p_u_lcdeath']]))
contexts[[length(contexts)+1L]]<-list(stage_index=0,dist_person=.5,calibration_mode=1,cal_age=60,cal_risk=.01,strategy_type=1,risk_threshold=0,p_u_clinical=0,p_u_lcdeath=0)
max_rowsum_error<-0;min_probability<-1;max_probability<-0;max_initial_error<-0;initial_range<-c(1,0);min_reward<-Inf
for(ct in contexts){
 f<-new_eval(ct)
 initial<-vapply(c('initial_N0','initial_U',paste0('initial_D_',c('I','II','III','IV'))),f,0)
 max_initial_error<-max(max_initial_error,abs(sum(initial)-1));initial_range<-range(initial_range,initial)
 pv<-vapply(event_rows,function(x)f(x$probability),0)
 sums<-tapply(pv,vapply(event_rows,'[[','','origin'),sum)
 max_rowsum_error<-max(max_rowsum_error,abs(sums-1));min_probability<-min(min_probability,pv);max_probability<-max(max_probability,pv)
 used<-which(pv>1e-14)
 for(j in used)min_reward<-min(min_reward,vapply(event_rows[[j]]$rewards,f,0))
}
check('single_cycle_branch_probabilities_nonnegative_and_sum_one',max_rowsum_error<1e-12&&min_probability>=-1e-12&&max_probability<=1+1e-12,
 list(contexts=length(contexts),max_rowsum_error=max_rowsum_error,min_probability=min_probability,max_probability=max_probability))
check('initial_state_probabilities_valid',max_initial_error<1e-12&&initial_range[1]>=0&&initial_range[2]<=1,list(max_rowsum_error=max_initial_error,range=initial_range))
check('nonnegative_event_rewards',min_reward>=0,list(min_reward=min_reward))
check('incident_N0_only_enters_U_or_stays_or_other_death',all(vapply(Filter(function(x)x$origin=='N0',event_rows),function(x)x$destination%in%c('N0','U','DEAD_OTHER'),TRUE)))
check('all_actual_start_of_cycle_scans_charge_once',all(vapply(Filter(function(x)x$origin%in%c('N0','U')&&!grepl('inactive',x$label,fixed=TRUE),event_rows),function(x){k<-match('cost_ldct',x$tracker_targets);x$tracker_values[k]=='cost_ldct+(is_screen*c_ldct*discount_start)'&&x$rewards[['3']]=='is_screen'},TRUE)))
check('false_positive_branches_only_count_FP_without_extra_duplicate_fee',all(vapply(Filter(function(x)endsWith(x$label,' / FP'),event_rows),function(x){k<-match('n_false_positive',x$tracker_targets);!is.na(k)&&x$tracker_values[k]=='n_false_positive+1'&&!any(grepl('false_positive',x$rewards,fixed=TRUE))},TRUE)))
inactive<-Filter(function(x)grepl('inactive',x$label,fixed=TRUE),event_rows)
check('after85_has_only_zero_reward_self_loops',all(vapply(inactive,function(x)x$origin==x$destination&&all(x$rewards=='0')&&length(x$tracker_values)==0,TRUE)))
f<-new_eval(list(stage_index=0,dist_person=.5,calibration_mode=1,cal_age=84.9,cal_risk=.01,strategy_type=1,risk_threshold=0))
check('fractional_last_quarter_uses_actual_remaining_time',abs(f('dt')-.1)<1e-12,list(dt=f('dt')))
for(k in c(0,4,36,40)){
 f<-new_eval(list(stage_index=k,dist_person=.5,calibration_mode=1,cal_age=50,cal_risk=.01,strategy_type=1,risk_threshold=0))
 check(paste0('screen_schedule_stage',k),f('is_screen')==as.numeric(k<40),list(t=f('t'),screen=f('is_screen')))
}
f0<-new_eval(list(stage_index=0,dist_person=.5,calibration_mode=1,cal_age=50,cal_risk=.01,strategy_type=1,risk_threshold=0))
f1<-new_eval(list(stage_index=4,dist_person=.5,calibration_mode=1,cal_age=50,cal_risk=.01,strategy_type=1,risk_threshold=0))
check('baseline_referral_bundle_zero_followup_positive',f0('referral_cost')==0&&f1('referral_cost')>0)

# Repeat the exact integration-point construction without running disease paths.
labels<-c('<30','30-39',sprintf('%d-%d',seq(40,80,5),seq(44,84,5)))
z<-copy(profiles);z[,age_group:=as.character(cut(age0,breaks=c(18,30,40,seq(45,85,5)),right=FALSE,labels=labels))]
for(nn in c(16L,32L)){
 setorder(z,age_group,sex,risk5,age0,row_index)
 z[,within_sex_n:=.N,by=.(age_group,sex)]
 z[,cell_index:=pmin(nn,ceiling(seq_len(.N)*nn/.N)),by=.(age_group,sex)]
 p<-z[,{chosen<-.SD[ceiling(.N/2)];chosen[,weight_n:=.N];chosen$weight_n<-nrow(.SD);chosen},by=.(age_group,sex,cell_index)]
 p[,weight:=weight_n/sum(weight_n),by=age_group]
 totals<-merge(p[,.(weight_n=sum(weight_n),weight=sum(weight)),by=age_group],z[,.N,by=age_group],by='age_group')
 check(paste0('actual_person_integration_weights_',nn),all(totals$weight_n==totals$N)&&max(abs(totals$weight-1))<1e-12&&all(p$row_index%in%profiles$row_index),list(points=nrow(p),weighted_N=sum(p$weight_n)))
}
targets<-fread(file.path(project,'data/CIF_targets.csv'))
check('calibration_targets_use_age85_absorbing_exit',all(grepl('age85_is_absorbing_exit',targets$estimand,fixed=TRUE)))
check('all_primary_five_year_age_cells_are_usable',nrow(targets[age_group!='all'&time_years==5&calibration_usable==TRUE])==length(labels))
warnings<-c(
 'This is static/equation QA only; native execution, tracker lifetime, Monte Carlo pairing, and calibrated model outcomes require separate TreeAge checks.',
 'Age85 is implemented as zero-event self-loops rather than a ninth exit state. LC/death cumulative counts are comparable to three-event AJ; N0+U occupancy is not the AJ event-free risk set after exits.',
 'One-U moment matching preserves mean occult residence and exit shares, not the full Zhang sojourn distribution.',
 'Other-death risk after diagnosis is borrowed from prediagnosis local estimates. Prognosis reference assumes age/sex/stage independence and representative ages.',
 'Age calibration completion must be distinguished from acceptable fit and quadrature precision; inspect final per-age residuals and the 16/32 integration comparison.',
 'The postdiagnosis solver should verify that final written lambda equals the lambda attached to its last native prediction; an update after the last permitted iteration must not be accepted without a native re-evaluation.',
 'Formal PSA is not configured in this model; psa_on is currently a reserved variable.'
)
result<-list(success=all(vapply(checks,`[[`,TRUE,'passed')),audit_type='read_only_static_and_single_cycle_equation_checks_no_COM_no_history_simulation',
 generated_at=as.character(Sys.time()),inputs=lapply(c(cal_path,prod_path,file.path(project,'R/build_stage_model.R'),file.path(project,'R/calibrate_stage_model.R')),function(x)list(path=x,md5=unname(tools::md5sum(x)))),checks=checks,warnings=warnings)
write_json(result,out,pretty=TRUE,auto_unbox=TRUE,digits=16,na='null')
cat('Static audit ',if(result$success)'PASS' else 'FAIL',': ',length(checks),' checks. ',out,'\n',sep='')
if(!result$success)stop('Some static checks failed; see audit JSON.')
