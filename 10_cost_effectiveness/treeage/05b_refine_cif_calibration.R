# Run only after the initial TreeAge calibration finishes. All disease paths
# and CIF predictions are calculated by TreeAge. R selects actual input people,
# proposes statistical calibration multipliers, and checks numerical agreement.
suppressPackageStartupMessages({library(data.table);library(xml2);library(jsonlite);library(digest)})
args<-commandArgs(trailingOnly=TRUE)
root<-normalizePath(if(length(args)&&!startsWith(args[1],'--'))args[1] else 'leach_econ_stage_input_treeage_20261025',winslash='/',mustWork=TRUE)
dry<-any(args=='--dry-run')
work_arg<-sub('^--work=','',args[grepl('^--work=',args)])
work<-if(length(work_arg))work_arg[1] else file.path(root,'results/integration_refinement_v1')
manifest_path<-file.path(root,'results/calibration_manifest.json')
stopifnot(file.exists(manifest_path))
original<-read_json(manifest_path,simplifyVector=TRUE);stopifnot(isTRUE(original$success))
master<-file.path(root,'models/LEACH_stage_input_calibration_calibrated_v1.trex')
production<-file.path(root,'models/LEACH_stage_input_calibrated_v1.trex')
runner<-file.path(root,'scripts/treeage_stage_cohort_batch.ps1')
pwsh<-file.path(Sys.getenv('WINDIR'),'System32/WindowsPowerShell/v1.0/powershell.exe')
hash<-function(p)digest(file=p,algo='sha256',serialize=FALSE)
profiles<-fread(file.path(root,'data/individual_profiles.csv'))
targets<-fread(file.path(root,'data/CIF_targets.csv'))
baseline<-fread(file.path(root,'results/calibration_age_CIF.csv'))
oldconv<-fread(file.path(original$work,'integration_convergence.csv'))
oldsc<-fread(file.path(root,'data/calibrated_age_scales.csv'))
oldhaz<-fread(file.path(root,'data/calibrated_postdiagnosis_hazards.csv'))
scales0<-setNames(oldsc$value,oldsc$parameter);scales<-scales0
lambda0<-setNames(oldhaz$value,oldhaz$parameter)
labels<-c('<30','30-39',sprintf('%d-%d',seq(40,80,5),seq(44,84,5)))
starts<-c(18,30,seq(40,80,5))
profiles[,age_group:=as.character(cut(age0,breaks=c(18,30,40,seq(45,85,5)),right=FALSE,labels=labels))]
diag<-merge(oldconv,targets[,.(age_group,time_years,cif_lc_se,cif_competing_se)],by=c('age_group','time_years'))
diag[,`:=`(lc_diff_SE=lc_abs_difference/cif_lc_se,other_diff_SE=other_abs_difference/cif_competing_se)]
priority<-unique(c('30-39','60-64','75-79','80-84',diag[time_years==5 & (lc_relative_difference>=.03|other_relative_difference>=.03|lc_diff_SE>=.5|other_diff_SE>=.5),age_group]))
priority<-labels[labels%in%priority]
plan<-list(priority_groups=priority,all_age_groups_rechecked=labels,
 priority_comparison='Final-parameter 32 vs64 actual-person nodes per sex; increase to128/256 as needed.',
 remaining_comparison='Recompute16 at final parameters and compare with the saved final32; increase if needed.',
 precision_criteria='At5y BOTH causes: relative low/high difference <3% AND difference <0.5 observed AJ SE.',
 fit_criteria='At5y BOTH causes: relative high-node prediction error <3%.',
 prognosis='Re-fit all32 native postdiagnosis reference cases after final age-scale decisions.',
 master=master,model_sha256=hash(master),admin_cutoff=original$admin_cutoff)
if(dry){cat(toJSON(plan,pretty=TRUE,auto_unbox=TRUE));quit(status=0)}
if(dir.exists(work))stop('Refinement directory already exists; preserve it and select a new version explicitly.')
dir.create(work,recursive=TRUE);backup<-file.path(work,'before_refinement');dir.create(backup)
files_before<-c(master,production,manifest_path,file.path(root,'results/calibration_age_CIF.csv'),file.path(root,'results/calibration_postdiagnosis_CIF.csv'),file.path(root,'data/calibrated_age_scales.csv'),file.path(root,'data/calibrated_postdiagnosis_hazards.csv'))
backups<-rbindlist(lapply(files_before,function(p){dst<-file.path(backup,basename(p));stopifnot(!file.exists(dst),file.copy(p,dst,overwrite=FALSE),hash(p)==hash(dst));data.table(original=p,backup=dst,sha256=hash(p))}))
fwrite(backups,file.path(backup,'file_hashes.csv'));write_json(plan,file.path(work,'plan.json'),auto_unbox=TRUE,pretty=TRUE)
fwrite(diag,file.path(work,'initial_16_32_precision_with_SE.csv'))

# Verify saved final32 predictions correspond to the parameter vector now in
# the frozen calibrated tree. All new comparison pairs use exactly the same
# complete input vector, not a prediction from an earlier calibration step.
cmp_files<-sort(list.files(original$work,pattern='incidence_.*\\.comparison\\.csv$',full.names=TRUE))
last_comparison<-tail(cmp_files,1)
stopifnot(length(last_comparison)==1L)
last_inputs<-fread(sub('\\.comparison\\.csv$','.inputs.csv',last_comparison))
for(n in names(scales0))stopifnot(n%in%names(last_inputs),max(abs(last_inputs[[n]]-scales0[[n]]))<1e-12)
lastc<-fread(last_comparison)
verify<-merge(baseline[,.(age_group,time_years,a=model_lc,b=model_other)],lastc[,.(age_group,time_years,c=model_lc,d=model_other)],by=c('age_group','time_years'))
stopifnot(nrow(verify)==nrow(baseline),max(abs(verify$a-verify$c))<1e-12,max(abs(verify$b-verify$d))<1e-12)
doc0<-read_xml(master)
for(n in names(scales0))stopifnot(abs(as.numeric(xml_attr(xml_find_first(doc0,paste0('//*[local-name()="Tree"]/Node/Definition[@Variable="',n,'"]')),'Value'))-scales0[[n]])<1e-12)
stopifnot(grepl('age0',xml_attr(xml_find_first(doc0,'//*[local-name()="Tree"]/Node/Definition[@Variable="onset_age_multiplier"]'),'Value'),fixed=TRUE))

points<-function(group,nn){
 z<-copy(profiles[age_group==group]);setorder(z,sex,risk5,age0,row_index)
 z[,cell_index:=pmin(nn,ceiling(seq_len(.N)*nn/.N)),by=sex]
 p<-z[,{q<-.SD[ceiling(.N/2)];q$weight_n<-nrow(.SD);q},by=.(sex,cell_index)]
 p[,weight:=weight_n/sum(weight_n)];p[,case_id:=sprintf('G%02d_S%d_Q%03d',match(group,labels),sex,cell_index)]
 stopifnot(sum(p$weight_n)==nrow(z),abs(sum(p$weight)-1)<1e-12)
 p
}
batch_number<-0L;ledger<-list()
native<-function(cases,label,sets='5,7'){
 batch_number<<-batch_number+1L;prefix<-file.path(work,sprintf('%03d_%s',batch_number,label))
 input<-paste0(prefix,'.inputs.csv');fwrite(cases,input)
 rc<-system2(pwsh,c('-NoProfile','-STA','-ExecutionPolicy','Bypass','-File',shQuote(runner),'-MasterModelPath',shQuote(master),'-CasesCsv',shQuote(input),'-OutPrefix',shQuote(prefix),'-PayoffSets',sets),stdout=paste0(prefix,'.console.log'),stderr=paste0(prefix,'.stderr.log'))
 if(rc!=0)stop('Native refinement batch failed: ',prefix)
 m<-read_json(paste0(prefix,'.manifest.json'),simplifyVector=TRUE)
 stopifnot(isTRUE(m$success),m$completed_cases==nrow(cases),m$model_sha256==hash(master),m$cases_sha256==hash(input))
 ledger[[length(ledger)+1L]]<<-data.table(batch=batch_number,label=label,prefix=prefix,cases=nrow(cases),model_sha256=m$model_sha256,inputs_sha256=m$cases_sha256,manifest_sha256=hash(paste0(prefix,'.manifest.json')))
 fwrite(rbindlist(ledger),file.path(work,'native_batches.csv'))
 cat('Native refinement ',label,': ',nrow(cases),' cases complete\n',sep='');flush.console()
 list(trace=fread(paste0(prefix,'.compact.csv')),prefix=prefix)
}
cache<-new.env(parent=emptyenv())
make_key<-function(group,nn,sv)paste(group,nn,digest(sv,algo='sha256'),sep='|')
for(group in labels)assign(make_key(group,32L,scales0),list(pred=baseline[age_group==group,.(age_group,time_years,model_lc,model_other)],prefix=sub('\\.comparison\\.csv$','',last_comparison),parameter_sha256=digest(scales0,algo='sha256'),nodes=32L),cache)
evaluate_group<-function(group,nn,sv){
 key<-make_key(group,nn,sv)
 if(exists(key,cache,inherits=FALSE))return(get(key,cache,inherits=FALSE))
 p<-points(group,nn);gid<-sprintf('G%02d',match(group,labels));fwrite(p,file.path(work,paste0(gid,'_points',nn,'.csv')))
 cc<-p[,.(case_id,calibration_mode=1,mortality_calibration_mode=0,cal_age=age0,cal_sex=sex,cal_risk=risk5,cal_smoke=ever_smoker,cal_guide=guide0,strategy_type=0,screen_enabled=0,n_cycles=40)]
 for(n in names(sv))set(cc,j=n,value=sv[[n]])
 r<-native(cc,paste0(gid,'_n',nn,'_p',substr(digest(sv,algo='sha256'),1,8)))
 q<-r$trace[stage%in%c(4,12,20,40),.(case_id,time_years=stage/4,model_lc=payoff5_at_entry,model_other=payoff7_at_entry)]
 q<-merge(q,p[,.(case_id,weight)],by='case_id')[,.(model_lc=sum(weight*model_lc),model_other=sum(weight*model_other)),by=time_years]
 q[,age_group:=group]
 ans<-list(pred=q,prefix=r$prefix,parameter_sha256=digest(sv,algo='sha256'),nodes=nn);assign(key,ans,cache);ans
}
comparison_rows<-list();decisions<-list();final_predictions<-copy(baseline);final_convergence<-list()
for(group in c(priority,setdiff(labels,priority))){
 nlow<-if(group%in%priority)32L else 16L;nhigh<-2L*nlow
 # Other baseline-age group multipliers cannot enter this group's equations.
 # Keep them at the original vector for both sides of each exact matched pair.
 sv<-scales0;own<-c(paste0('onset_',starts[match(group,labels)]),paste0('other_',starts[match(group,labels)]))
 updates<-0L;accepted<-FALSE
 for(round in 1:14){
  lo<-evaluate_group(group,nlow,sv);hi<-evaluate_group(group,nhigh,sv)
  stopifnot(lo$parameter_sha256==hi$parameter_sha256)
  x<-merge(lo$pred[,.(age_group,time_years,lc_low=model_lc,other_low=model_other)],hi$pred[,.(age_group,time_years,lc_high=model_lc,other_high=model_other)],by=c('age_group','time_years'))
  x<-merge(x,targets[,.(age_group,time_years,cif_lc,cif_competing,cif_lc_se,cif_competing_se)],by=c('age_group','time_years'))
  x[,`:=`(lc_abs_difference=abs(lc_high-lc_low),other_abs_difference=abs(other_high-other_low),low_nodes=nlow,high_nodes=nhigh,refinement_round=round,parameter_sha256=hi$parameter_sha256,low_prefix=lo$prefix,high_prefix=hi$prefix)]
  x[,`:=`(lc_relative_difference=lc_abs_difference/pmax(lc_high,1e-12),other_relative_difference=other_abs_difference/pmax(other_high,1e-12),lc_diff_SE=lc_abs_difference/cif_lc_se,other_diff_SE=other_abs_difference/cif_competing_se,
    lc_fit_relative=abs(lc_high-cif_lc)/cif_lc,other_fit_relative=abs(other_high-cif_competing)/cif_competing)]
  five<-x[time_years==5];stopifnot(nrow(five)==1L,all(is.finite(unlist(five[,.(lc_relative_difference,other_relative_difference,lc_diff_SE,other_diff_SE,lc_fit_relative,other_fit_relative)]))))
  precision<-max(five$lc_relative_difference,five$other_relative_difference)<.03 && max(five$lc_diff_SE,five$other_diff_SE)<.5
  fit<-max(five$lc_fit_relative,five$other_fit_relative)<.03
  x[,`:=`(precision_pass=precision,fit_pass=fit)]
  comparison_rows[[length(comparison_rows)+1L]]<-x;fwrite(rbindlist(comparison_rows),file.path(work,'all_same_parameter_comparisons.csv'))
  fwrite(data.table(parameter=names(sv),value=unname(sv)),file.path(work,sprintf('G%02d_round%02d_parameters.csv',match(group,labels),round)))
  if(precision&&fit){accepted<-TRUE;break}
  if(!precision){if(nhigh>=256L)stop('Integration precision failed at256 nodes for ',group);nlow<-nhigh;nhigh<-2L*nhigh;next}
  updates<-updates+1L;if(updates>6L)stop('Calibration fit failed after6 updates for ',group)
  ratios<-c(five$cif_lc/five$lc_high,five$cif_competing/five$other_high)
  sv[own]<-pmin(20,pmax(.05,sv[own]*exp(.9*log(ratios))))
 }
 if(!accepted)stop('No accepted quadrature/fit for ',group)
 scales[own]<-sv[own];final_convergence[[group]]<-x
 q<-merge(targets[age_group==group],hi$pred,by=c('age_group','time_years'))
 q[,`:=`(lc_error=model_lc-cif_lc,other_error=model_other-cif_competing,lc_z=(model_lc-cif_lc)/cif_lc_se,other_z=(model_other-cif_competing)/cif_competing_se,age_index=match(group,labels))]
 final_predictions<-rbindlist(list(final_predictions[age_group!=group],q),fill=TRUE)
 decisions[[group]]<-data.table(age_group=group,low_nodes=nlow,accepted_nodes=nhigh,parameter_updates=updates,onset_scale=sv[own[1]],other_scale=sv[own[2]],precision_pass=precision,fit_pass=fit)
 fwrite(rbindlist(decisions),file.path(work,'age_group_decisions.csv'))
}
setorder(final_predictions,age_index,time_years)
conv<-rbindlist(final_convergence);setorder(conv,age_group,time_years)
fwrite(conv,file.path(work,'integration_convergence.csv'));fwrite(final_predictions,file.path(work,'final_age_CIF.csv'))

# Joint diagnosis mortality re-fit, including any changed other-death multiplier.
ref<-fread(file.path(original$work,'postdiagnosis_reference_composition.csv'))
stage_names<-c('I','II','III','IV')
cif<-fread(file.path(dirname(root),'parameter_sources/external_stage_parameters/lung_postdiagnosis_5y_death_cif.csv'))[set_id=='cif_overall']
target_cif<-setNames(cif$lung_cancer_death_cif_5y,cif$stage)[stage_names]
lambda<-lambda0;mhist<-list()
for(step in 0:14){
 cc<-rbindlist(lapply(1:4,function(j){x<-copy(ref);x[,cal_diag_stage:=j];x}))
 cc[,case_id:=sprintf('D%d_A%d_S%d',cal_diag_stage,age_i,cal_sex)];map<-cc[,.(case_id,cal_diag_stage,weight)]
 cc<-cc[,.(case_id,calibration_mode=1,mortality_calibration_mode=1,cal_diag_stage,cal_age,cal_sex,cal_risk=.01,cal_smoke=0,cal_guide=0,strategy_type=0,screen_enabled=0,n_cycles=20)]
 for(n in names(scales))set(cc,j=n,value=scales[[n]])
 for(n in names(lambda))set(cc,j=n,value=lambda[[n]])
 r<-native(cc,paste0('postdiagnosis_step',step),sets='6')
 end<-r$trace[stage==20,.(case_id,model=payoff6_at_entry,through=payoff6_through_cycle)]
 stopifnot(max(abs(end$model-end$through))<1e-12)
 pred<-merge(end,map,by='case_id')[,.(model=sum(weight*model)),by=cal_diag_stage][order(cal_diag_stage)]
 pred[,`:=`(stage=stage_names,target=unname(target_cif),lambda=unname(lambda),step=step)]
 pred[,absolute_error:=model-target];mhist[[length(mhist)+1L]]<-copy(pred)
 fwrite(rbindlist(mhist),file.path(work,'postdiagnosis_iteration_history.csv'))
 if(max(abs(pred$absolute_error))<1e-5)break
 if(step==14)stop('Postdiagnosis calibration did not converge; no core files were updated.')
 lambda<-lambda*(-log1p(-pred$target))/(-log1p(-pred$model))
}
stopifnot(max(abs(pred$absolute_error))<1e-5,max(abs(pred$lambda-unname(lambda)))<1e-14)
fwrite(ref,file.path(work,'postdiagnosis_reference_composition.csv'))
fwrite(pred,file.path(work,'final_postdiagnosis_CIF.csv'))
sc_table<-data.table(parameter=names(scales),value=unname(scales),origin='TreeAge same-parameter adaptive actual-person integration and age-specific five-year AJ calibration')
hz_table<-data.table(parameter=names(lambda),value=unname(lambda),origin='TreeAge joint LC and final-refined other-death calibration to manuscript five-year LC death CIF')
fwrite(sc_table,file.path(work,'final_age_scales.csv'));fwrite(hz_table,file.path(work,'final_postdiagnosis_hazards.csv'))
five<-conv[time_years==5]
stopifnot(all(five$precision_pass),all(five$fit_pass),nrow(five)==length(labels))
v<-c(scales,lambda);new_models<-character()
for(p in c(master,production)){
 doc<-read_xml(p)
 for(n in names(v)){
  d<-xml_find_first(doc,paste0('//*[local-name()="Tree"]/Node/Definition[@Variable="',n,'"]'));stopifnot(!inherits(d,'xml_missing'))
  xml_set_attr(d,'Value',format(v[[n]],digits=17,scientific=FALSE,trim=TRUE))
 }
 temp<-file.path(work,basename(p));write_xml(doc,temp)
 actual<-vapply(names(v),function(n)as.numeric(xml_attr(xml_find_first(doc,paste0('//*[local-name()="Tree"]/Node/Definition[@Variable="',n,'"]')),'Value')),0)
 stopifnot(max(abs(actual-v))<1e-12);new_models<-c(new_models,temp)
}
final<-original
final$work<-work;final$previous_work<-original$work
final$age_scales<-as.list(scales);final$postdiagnosis_hazards<-as.list(lambda)
final$max_integration_abs_lc<-max(conv$lc_abs_difference);final$max_integration_abs_other<-max(conv$other_abs_difference)
final$postdiagnosis_max_abs_error<-max(abs(pred$absolute_error));final$completed_at<-as.character(Sys.time())
final$integration<-'Actual-person deterministic risk-quantile integration within sex and baseline-age groups. All11 groups rechecked at final within-group parameters; accepted resolution recorded per group; production retains every original joint profile.'
final$integration_refinement<-list(success=TRUE,work=work,backup=backup,criteria=plan$precision_criteria,fit_criteria=plan$fit_criteria,
 priority_groups=priority,decisions=rbindlist(decisions),same_parameter_comparisons=file.path(work,'all_same_parameter_comparisons.csv'),
 convergence_csv=file.path(work,'integration_convergence.csv'),native_ledger=file.path(work,'native_batches.csv'),postdiagnosis_refit=TRUE,
 previous_manifest_sha256=hash(file.path(backup,'calibration_manifest.json')),model_paths=c(master,production),model_sha256=vapply(new_models,hash,''))
write_json(final,file.path(work,'final_calibration_manifest.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
# Publish only after every age group, mortality target and model-value check passes.
copy_pairs<-list(c(new_models[1],master),c(new_models[2],production),
 c(file.path(work,'final_age_CIF.csv'),file.path(root,'results/calibration_age_CIF.csv')),
 c(file.path(work,'final_postdiagnosis_CIF.csv'),file.path(root,'results/calibration_postdiagnosis_CIF.csv')),
 c(file.path(work,'final_age_scales.csv'),file.path(root,'data/calibrated_age_scales.csv')),
 c(file.path(work,'final_postdiagnosis_hazards.csv'),file.path(root,'data/calibrated_postdiagnosis_hazards.csv')),
 c(file.path(work,'final_calibration_manifest.json'),manifest_path))
for(pair in copy_pairs)stopifnot(file.copy(pair[1],pair[2],overwrite=TRUE),hash(pair[1])==hash(pair[2]))
cat('Refinement PASS; all11 groups meet five-year numerical and fit criteria; all4 diagnosis-death targets re-fitted.\n')
