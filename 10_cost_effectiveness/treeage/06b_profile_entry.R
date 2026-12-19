# Prepare an independently validated-before-use native model optimization.
# R changes XML only. It neither selects patients nor computes health outcomes.
# Rscript make_profile_entry_model.R [--project=PATH] [--source=PATH] [--output=PATH]
suppressPackageStartupMessages({library(xml2);library(data.table);library(jsonlite);library(digest)})
args<-commandArgs(trailingOnly=TRUE)
arg<-function(n,d){x<-args[startsWith(args,paste0('--',n,'='))];if(length(x)>1L)stop('Repeated argument: ',n);if(length(x))substring(x,nchar(n)+4L)else d}
project<-normalizePath(arg('project','leach_econ_stage_input_treeage_20261025'),winslash='/',mustWork=TRUE)
source<-normalizePath(arg('source',file.path(project,'models/LEACH_stage_input_calibrated_age85stop_v1.trex')),winslash='/',mustWork=TRUE)
output<-arg('output',file.path(project,'models/LEACH_stage_input_calibrated_profile_entry_v1.trex'))
stopifnot(!file.exists(output),dir.exists(dirname(output)))
sha<-function(p)digest(p,file=TRUE,algo='sha256',serialize=FALSE)
sha_text<-function(x)digest(paste(x,collapse='\n'),algo='sha256',serialize=FALSE)
source_sha<-sha(source);doc<-read_xml(source)
ns<-c(xmi='http://www.omg.org/XMI',xsi='http://www.w3.org/2001/XMLSchema-instance')
tree<-xml_find_first(doc,'//*[local-name()="Tree"]')
original<-xml_find_first(tree,'./Node')
stopifnot(xml_attr(original,'NodeType')=='MarkovNode',length(xml_find_all(original,'./Node'))==8L,
          xml_attr(original,'NameID')=='StageModelRoot')
term_original<-as.character(xml_find_all(original,'./Termination'))
stopifnot(all(grepl('calibration_mode = 0',xml_attr(xml_find_all(original,'./Termination'),'Value'),fixed=TRUE)),
          all(grepl('age >= economic_end_age',xml_attr(xml_find_all(original,'./Termination'),'Value'),fixed=TRUE)))
original_defs<-setNames(xml_attr(xml_find_all(original,'./Definition'),'Value'),xml_attr(xml_find_all(original,'./Definition'),'Variable'))
stopifnot(original_defs['calibration_mode']=='0',!anyDuplicated(names(original_defs)))
profiles<-c('profile_position','profile_row','profile_age0','profile_risk5','profile_guide0','profile_sex',
            'profile_ever_smoker','profile_under50','profile_guide_features')
trackers<-xml_find_all(tree,'./Tracker');stopifnot(all(profiles%in%xml_attr(trackers,'NameID')))
all_mods<-xml_find_all(original,'.//Modification')
remove_mods<-all_mods[xml_attr(all_mods,'Tracker')%in%profiles]
removed<-data.table(tracker=xml_attr(remove_mods,'Tracker'),value=xml_attr(remove_mods,'Value'),
  node=xml_attr(xml_parent(xml_parent(remove_mods)),'NameID'))
stopifnot(nrow(removed)>0L,all(grepl('^if\\(_stage=0;',removed$value)),
          uniqueN(removed[,.(tracker,node)])==nrow(removed),uniqueN(removed[, .N,by=tracker]$N)==1L)
states_before<-xml_find_all(original,'./Node')
prob_before<-as.character(xml_find_all(original,'.//Prob'))
rewards_before<-as.character(xml_find_all(original,'.//*[local-name()="StateReward" or local-name()="TransitionReward"]'))
other_mods_before<-as.character(all_mods[!xml_attr(all_mods,'Tracker')%in%profiles])
tables_before_sha<-sha_text(as.character(xml_find_all(tree,'./Table')))
distributions_before<-as.character(xml_find_all(tree,'./Distribution'))
preferences_before<-as.character(xml_find_first(tree,'./PreferenceSet'))
state_attrs_before<-lapply(states_before,xml_attrs)

serial<-0L
new_child<-function(parent,name,attributes=list()){
 serial<<-serial+1L;x<-xml_add_child(parent,name)
 xml_set_attr(x,'xmi:id',paste0('_stage_entry_v1_',serial),ns=ns)
 for(k in names(attributes))xml_set_attr(x,k,as.character(attributes[[k]]),ns=ns)
 x
}
# Trackers cannot be modified at the model root (manual44.4.5). A one-child
# Logic root selects the Markov child deterministically, without a new random
# chance event. The official bootstrap example modifies trackers at a nonroot
# Markov node before initial state allocation.
wrapper<-new_child(tree,'Node',list(NameID='ProfileEntryRoot',Label='Freeze one complete empirical profile, then native health process',NodeType='LogicNode'))
for(d in xml_find_all(original,'./Definition'))xml_add_child(wrapper,d)
markov<-xml_add_child(wrapper,original)
xml_remove(xml_find_all(markov,'./Definition'))
xml_remove(original)
new_child(markov,'Prob',list(Value='1'))
md<-new_child(markov,'MarkovData')
entry_index<-'if(calibration_mode=1;1;min(profile_n;floor(dist_person*profile_n)+1))'
new_child(wrapper,'Definition',list(Variable='entry_profile_index',Value=entry_index))
new_child(tree,'Variable',list(NameID='entry_profile_index',Label='Internal contiguous empirical-table row index at entry'))
# Each assignment is independent of every other tracker assignment. Therefore
# forward/reverse/priority tracker evaluation order cannot change these values.
entry_values<-c(
 profile_position='entry_profile_index',
 profile_row='if(calibration_mode=1;0;tProfile[entry_profile_index;7])',
 profile_age0='if(calibration_mode=1;cal_age;tProfile[entry_profile_index;1])',
 profile_risk5='if(calibration_mode=1;cal_risk;tProfile[entry_profile_index;4])',
 profile_guide0='if(calibration_mode=1;cal_guide;tProfile[entry_profile_index;5])',
 profile_sex='if(calibration_mode=1;cal_sex;tProfile[entry_profile_index;2])',
 profile_ever_smoker='if(calibration_mode=1;cal_smoke;tProfile[entry_profile_index;3])',
 profile_under50='if(if(calibration_mode=1;cal_age;tProfile[entry_profile_index;1])<50;1;0)',
 profile_guide_features='if(calibration_mode=1;cal_guide;tProfile[entry_profile_index;6])')
stopifnot(setequal(names(entry_values),profiles),all(!grepl('_stage',entry_values,fixed=TRUE)))
for(n in names(entry_values))new_child(md,'Modification',list(Tracker=n,Value=entry_values[n]))
mods<-xml_find_all(markov,'./Node//Modification')
xml_remove(mods[xml_attr(mods,'Tracker')%in%profiles])
new_defs<-c(profile_index='if(calibration_mode=1;1;profile_position)',
 age0='if(calibration_mode=1;cal_age;profile_age0)',sex='if(calibration_mode=1;cal_sex;profile_sex)',
 smoke='if(calibration_mode=1;cal_smoke;profile_ever_smoker)',risk5='if(calibration_mode=1;cal_risk;profile_risk5)',
 guide0='if(calibration_mode=1;cal_guide;profile_guide0)',guide_features='if(calibration_mode=1;cal_guide;profile_guide_features)')
for(n in names(new_defs)){
 d<-xml_find_first(wrapper,paste0('./Definition[@Variable="',n,'"]'))
 stopifnot(!inherits(d,'xml_missing'));xml_set_attr(d,'Value',new_defs[n])
}
diagram<-xml_find_first(doc,'//*[local-name()="Diagram"]')
shape<-xml_find_first(diagram,'./children[@type="TreeDocument_Tree"]/children[@type="MarkovNode"]')
stopifnot(!inherits(shape,'xml_missing'))
xml_set_attr(shape,'type','LogicNode')
xml_set_attr(shape,'element',paste0('#',xml_attr(wrapper,'xmi:id',ns)))

# Clinical equations and rewards remain exactly unchanged; only references to
# already-fixed baseline attributes are served from the entry tracker cache.
stopifnot(identical(prob_before,as.character(xml_find_all(markov,'./Node//Prob'))),
 identical(rewards_before,as.character(xml_find_all(markov,'.//*[local-name()="StateReward" or local-name()="TransitionReward"]'))),
 identical(other_mods_before,as.character(xml_find_all(markov,'./Node//Modification'))),
 identical(term_original,as.character(xml_find_all(markov,'./Termination'))),
 identical(state_attrs_before,lapply(xml_find_all(markov,'./Node'),xml_attrs)),
 identical(tables_before_sha,sha_text(as.character(xml_find_all(tree,'./Table')))),
 identical(distributions_before,as.character(xml_find_all(tree,'./Distribution'))),
 identical(preferences_before,as.character(xml_find_first(tree,'./PreferenceSet'))),
 length(xml_find_all(markov,'./MarkovData/Modification'))==9L,
 !any(xml_attr(xml_find_all(markov,'./Node//Modification'),'Tracker')%in%profiles),
 length(xml_find_all(tree,'./Node'))==1L,length(xml_find_all(wrapper,'./Node'))==1L)
defs_now<-setNames(xml_attr(xml_find_all(wrapper,'./Definition'),'Value'),xml_attr(xml_find_all(wrapper,'./Definition'),'Variable'))
unchanged_defs<-setdiff(names(original_defs),names(new_defs))
stopifnot(identical(original_defs[unchanged_defs],defs_now[unchanged_defs]))
ids<-xml_attr(xml_find_all(doc,'//*[@xmi:id]',ns),'xmi:id',ns);stopifnot(!anyNA(ids),!anyDuplicated(ids))
write_xml(doc,output,options='format');stopifnot(sha(source)==source_sha)
fwrite(data.table(variable=names(new_defs),before=unname(original_defs[names(new_defs)]),after=unname(new_defs)),paste0(output,'.definition_changes.csv'))
fwrite(removed,paste0(output,'.removed_repeated_profile_assignments.csv'))
fwrite(data.table(tracker=names(entry_values),entry_expression=unname(entry_values)),paste0(output,'.entry_assignments.csv'))
manifest<-list(status='PROFILE_ENTRY_CACHE_COPY_NATIVE_EQUIVALENCE_AND_SPEED_PENDING',source_model=source,source_sha256=source_sha,
 output_model=normalizePath(output,winslash='/'),output_sha256=sha(output),source_unchanged=TRUE,
 native_model_structure=list(root='ProfileEntryRoot: LogicNode; exactly one branch with probability1',
   clinical_markov_name_id='StageModelRoot',state_count=8,profile_table_row_count=length(xml_find_all(tree,'./Table[@NameID="tProfile"]/Row'))),
 new_variable=list(entry_profile_index=entry_index),changed_definitions=as.list(new_defs),
 profile_entry_assignments=as.list(entry_values),removed_profile_modification_count=nrow(removed),
 removed_per_tracker=as.list(setNames(removed[,.N,by=tracker]$N,removed[,.N,by=tracker]$tracker)),
 unchanged=list(health_state_probabilities=TRUE,cost_and_qaly_and_other_rewards=TRUE,all_nonprofile_trackers=TRUE,
   termination_conditions=TRUE,entire_profile_and_rate_tables=TRUE,person_distribution=TRUE,all_preferences=TRUE,
   input_table_xml_sha256=tables_before_sha),
 scope='Full empirical joint profile table retained. One original row per native trial; no binning, grouping, synthetic profiles, fixed sample or R health computation.',
 cohort_target='Use Tree.getNodeById("StageModelRoot") for runAnalysis("markov",params,node); root is now LogicNode. Keep defineRootVariable at ProfileEntryRoot.',
 microsimulation_target='Use tree.getRoot() for native monteCarlo as before. All strategies must run this same copy after validation.',
 official_evidence=list(manual='TreeAge Healthcare2022 44.4.5: bootstrap patient characteristics at nonroot strategy/Markov node; root modifications are reset',
   installed_example='C:/Users/USER/treeage/workspace/Example Models/Healthcare/MicrosimulationCancerModel - Bootstrap with Trackers.trex:29-32',
   deterministic_wrapper='Manual44.11.2: Logic node chooses first true branch, not random chance',
   node_selection='Bundled API/com/treeage/treeagepro/oi/Tree.html: getNodeById(String nameId)'),
 required_native_validation=c('Source versus copy1000/10000 individuals for NoScreen/Guide/AllScreen; exact sampled profiles and all native vectors',
   'At least13 fixed-profile native cohort cases, with calibration_mode=1, compare all nine rewards and terminal state probabilities',
   'Verify tracker modification executes once before initial N0/U allocation; test baseline age/risk near thresholds and85',
   'Benchmark1 and4 threads separately; retain identical settings across strategies; do not adopt before validation'),
 native_run=FALSE,created_at=as.character(Sys.time()))
write_json(manifest,paste0(output,'.manifest.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
cat('Prepared independent profile-entry cache: ',output,'\nRemoved ',nrow(removed),' repeated tracker assignments; native validation remains required.\n',sep='')
