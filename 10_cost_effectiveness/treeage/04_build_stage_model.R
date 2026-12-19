# Generate native TreeAge XML and input tables. R does not evaluate health paths.
suppressPackageStartupMessages({library(xml2);library(data.table);library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
project <- normalizePath(if(length(args)) args[1] else 'leach_econ_stage_input_treeage_20261025',winslash='/',mustWork=TRUE)
old_project <- file.path(dirname(project),'leach_econ_birthcohort_treeage_20261023')
source_dir <- file.path(dirname(project),'parameter_sources/external_stage_parameters')
dir.create(file.path(project,'models'),showWarnings=FALSE)
profiles <- fread(file.path(project,'data/individual_profiles.csv'))
rates <- fread(file.path(project,'data/age_rate_lookup.csv'))
occult <- fread(file.path(project,'data/occult_exit_parameters.csv'))
zhang <- fread(file.path(old_project,'methods/zhang_base_parameters.csv'))
stage_input <- fread(file.path(source_dir,'lung_stage_distribution.csv'))
zvalue <- setNames(zhang$value,zhang$name)
ovalue <- setNames(occult$value,occult$parameter)
profile_cols <- c('age0','sex','ever_smoker','risk5','guide0','guide_features','row_index')
rate_cols <- c('diagnosis_hazard','other_hazard_female','other_hazard_male','mean_baseline_risk_hazard')
stopifnot(all(profile_cols%in%names(profiles)),!anyDuplicated(profiles$row_index),all(diff(profiles$row_index)>0),
 all(profiles$age0>=18 & profiles$age0<85),all(profiles$risk5>=0 & profiles$risk5<1),
 all(profiles$sex%in%c(0,1)),all(profiles$ever_smoker%in%c(0,1)),all(profiles$guide0%in%c(0,1)),
 all(c('age',rate_cols)%in%names(rates)),all(diff(rates$age)>0),min(rates$age)<=18,max(rates$age)>=85,
 all(rates$mean_baseline_risk_hazard>0),ovalue['p_u_clinical']+ovalue['p_u_lcdeath']<1)
for(n in c(profile_cols,rate_cols)){
 x <- if(n%in%profile_cols) profiles[[n]] else rates[[n]]
 stopifnot(is.numeric(x),all(is.finite(x)))
}
num <- function(x) format(x,digits=17,scientific=FALSE,trim=TRUE)
esc <- function(x){x<-gsub('&','&amp;',as.character(x),fixed=TRUE);x<-gsub('<','&lt;',x,fixed=TRUE);x<-gsub('>','&gt;',x,fixed=TRUE);gsub('"','&quot;',x,fixed=TRUE)}
counter <- 0L
uid <- function(){counter<<-counter+1L;paste0('_leach_stage_',counter)}
tag <- function(name,attrs=list(),content=NULL){
 attrs<-c(list('xmi:id'=uid()),attrs)
 a<-paste0(names(attrs),'="',vapply(attrs,esc,''),'"',collapse=' ')
 if(is.null(content))paste0('<',name,' ',a,'/>') else paste0('<',name,' ',a,'>',paste0(content,collapse=''),'</',name,'>')
}
make_table <- function(name,index,values){
 values<-as.data.frame(values);count<-length(index);ids<-counter+seq_len(count);counter<<-counter+count
 vv<-do.call(paste,c(lapply(values,num),sep=' '))
 rows<-paste0('<Row xmi:id="_leach_stage_',ids,'" Index="',num(index),'" Values="',vv,'"/>')
 tag('Table',list(NameID=name,LookupMethod='RowColInterpolate',ColumnsCount=ncol(values)),rows)
}
states <- c('N0','U','D_I','D_II','D_III','D_IV','DEAD_LC','DEAD_OTHER')
stages <- c('I','II','III','IV')
payoffs <- c('Cost','QALY','LDCT','Screen detected','LC confirmed','LC deaths','Competing deaths before LC','First LDCT','Life years')
profile_trackers <- c('profile_position','profile_row','profile_age0','profile_risk5','profile_guide0','profile_sex','profile_ever_smoker','profile_under50','profile_guide_features')
count_trackers <- c('n_clinical','n_dco','n_false_positive',paste0('n_screen_',stages),paste0('n_clinical_',stages))
cost_trackers <- c('cost_ldct','cost_referral','cost_prediagnosis','cost_biopsy','cost_treatment','cost_terminal')
event_trackers <- c('dx_route','dx_stage','dx_time','dx_age','dx_round','first_screen_round')
trackers <- c(profile_trackers,count_trackers,cost_trackers,event_trackers)
util <- function(s) if(s%in%c('N0','U'))'u_no_clinical_lc' else if(startsWith(s,'D_'))paste0('u_',s) else '0'
treat <- function(s) if(startsWith(s,'D_'))paste0('c_treat_',substring(s,3)) else '0'
scalar_names <- c('p_ldct_sensitivity','p_ldct_specificity','c_ldct','c_biopsy_diagnosis','c_prediagnosis','c_terminal_lc',
 'p_annual_referral_ever','p_annual_referral_never','u_no_clinical_lc','c_treat_I','c_treat_II','c_treat_IV','u_D_I','u_D_II','u_D_IV',
 'discount_cost_annual','discount_qaly_annual')
stopifnot(all(scalar_names%in%names(zvalue)))
base_defs <- as.list(setNames(num(zvalue[scalar_names]),scalar_names))
base_defs$c_treat_III<-num(zvalue['c_treat_IIIA']);base_defs$u_D_III<-num(zvalue['u_D_IIIA'])
base_defs<-c(base_defs,list(
 calibration_mode='0',mortality_calibration_mode='0',cal_diag_stage='1',cal_age='60',cal_sex='0',cal_smoke='0',cal_risk='0.01',cal_guide='0',
 n_cycles='268',economic_end_age='85',screen_min_age='18',screen_stop_age='85',screen_rounds='10',screen_enabled='1',strategy_type='0',risk_threshold='0.0130636',psa_on='0',
 overall_onset_scale='1',other_scale='1',p_u_clinical=num(ovalue['p_u_clinical']),p_u_lcdeath=num(ovalue['p_u_lcdeath']),
 # These four annual LC death hazards are placeholders; root calibration replaces them.
 lambda_lc_I='0.02',lambda_lc_II='0.07',lambda_lc_III='0.18',lambda_lc_IV='0.26',
 init_cycles='20',
 profile_index='if(calibration_mode=1;1;if(_stage=0;min(profile_n;floor(dist_person*profile_n)+1);profile_position))',
 age0='if(calibration_mode=1;cal_age;if(_stage=0;tProfile[profile_index;1];profile_age0))',
 sex='if(calibration_mode=1;cal_sex;if(_stage=0;tProfile[profile_index;2];profile_sex))',
 smoke='if(calibration_mode=1;cal_smoke;if(_stage=0;tProfile[profile_index;3];profile_ever_smoker))',
 risk5='if(calibration_mode=1;cal_risk;if(_stage=0;tProfile[profile_index;4];profile_risk5))',
 guide0='if(calibration_mode=1;cal_guide;if(_stage=0;tProfile[profile_index;5];profile_guide0))',
 guide_features='if(calibration_mode=1;cal_guide;if(_stage=0;tProfile[profile_index;6];profile_guide_features))',
 relative_risk='(-ln(1-risk5)/5)/tRate[age0;4]',
 t='0.25*_stage',age='age0+t',active='if(age<economic_end_age;1;0)',dt='max(0;min(0.25;economic_end_age-age))',
 eligible0='if(strategy_type=0 | age0<screen_min_age;0;if(strategy_type=2;guide0;if(risk5>=risk_threshold;1;0)))',
 is_screen='if(active=1 & mortality_calibration_mode=0 & screen_enabled=1 & eligible0=1 & _stage<4*screen_rounds & mod(_stage;4)=0 & age<screen_stop_age;1;0)',
 is_first='if(_stage=0;1;0)',screen_round='floor(_stage/4)+1',
 h_inc='tRate[min(85;age);1]*relative_risk*onset_age_multiplier*overall_onset_scale',
 h_inc0='tRate[age0;1]*relative_risk*onset_age_multiplier*overall_onset_scale',
 h_other='if(sex=1;tRate[min(85;age);2];tRate[min(85;age);3])*other_scale*other_age_multiplier',
 p_inc='1-exp(-dt*h_inc)',p_inc0='1-exp(-0.25*h_inc0)',p_other='1-exp(-dt*h_other)',
 u_exit_total='p_u_clinical+p_u_lcdeath',
 p_u_exit_dt='if(dt=0;0;if(u_exit_total>=1;1;1-exp(ln(1-u_exit_total)*dt/0.25)))',
 p_u_clin_dt='if(u_exit_total>0;p_u_exit_dt*p_u_clinical/u_exit_total;0)',
 p_u_lc_dt='if(u_exit_total>0;p_u_exit_dt*p_u_lcdeath/u_exit_total;0)',
 init_a='1-p_inc0',init_b='1-u_exit_total',init_Nraw='init_a^init_cycles',
 init_Uraw='if(init_cycles=0;0;if(abs(init_a-init_b)<0.000000000001;init_cycles*p_inc0*init_a^(init_cycles-1);p_inc0*(init_a^init_cycles-init_b^init_cycles)/(init_a-init_b)))',
 initial_U='if(mortality_calibration_mode=1;0;init_Uraw/(init_Nraw+init_Uraw))',
 initial_N0='if(mortality_calibration_mode=1;0;1-initial_U)',
 discount_mid='1/((1+discount_cost_annual)^(t+dt/2))',discount_qaly_mid='1/((1+discount_qaly_annual)^(t+dt/2))',
 discount_start='1/((1+discount_cost_annual)^t)',
 referral_cost='if(is_first=1;0;if(smoke=1;p_annual_referral_ever;p_annual_referral_never)*c_biopsy_diagnosis)'))
onset_groups<-c(18,30,seq(40,80,5))
for(a in onset_groups){base_defs[[paste0('onset_',a)]]<-'1';base_defs[[paste0('other_',a)]]<-'1'}
age_expr<-'onset_80'
for(j in rev(seq_len(length(onset_groups)-1L)))age_expr<-paste0('if(age0<',onset_groups[j+1L],';onset_',onset_groups[j],';',age_expr,')')
base_defs$onset_age_multiplier<-age_expr
base_defs$other_age_multiplier<-gsub('onset_','other_',age_expr,fixed=TRUE)
for(j in seq_along(stages)){
 s<-stages[j]
 base_defs[[paste0('initial_D_',s)]]<-paste0('if(mortality_calibration_mode=1 & cal_diag_stage=',j,';1;0)')
 base_defs[[paste0('pi_screen_',s)]]<-num(stage_input[set_id=='screen_china_corrected' & stage==s,probability])
 base_defs[[paste0('pi_clinical_',s)]]<-num(stage_input[set_id=='ns_overall' & stage==s,probability])
 base_defs[[paste0('p_D_',s,'_exit')]]<-paste0('1-exp(-dt*(lambda_lc_',s,'+h_other))')
 base_defs[[paste0('p_D_',s,'_lc')]]<-paste0('if(lambda_lc_',s,'+h_other>0;p_D_',s,'_exit*lambda_lc_',s,'/(lambda_lc_',s,'+h_other);0)')
 base_defs[[paste0('p_D_',s,'_other')]]<-paste0('if(lambda_lc_',s,'+h_other>0;p_D_',s,'_exit*h_other/(lambda_lc_',s,'+h_other);0)')
}
stopifnot(!anyDuplicated(names(base_defs)))

make_model<-function(out,profile_data,calibration=FALSE){
 defs<-base_defs;defs$profile_n<-as.character(nrow(profile_data));defs$calibration_mode<-if(calibration)'1' else '0'
 tables<-c(make_table('tProfile',seq_len(nrow(profile_data)),profile_data[,..profile_cols]),make_table('tRate',rates$age,rates[,..rate_cols]))
 event_map<-list()
 leaf<-function(origin,dest,prob,route='natural',diag_stage=NA_character_,fp=FALSE,inactive=FALSE){
  screened<-route=='screen';clinical<-route=='clinical';dco<-route=='dco';diagnosis<-screened||clinical||dco
  undx<-origin%in%c('N0','U');dead<-dest%in%c('DEAD_LC','DEAD_OTHER');lcdeath<-dest=='DEAD_LC';otherdeath<-dest=='DEAD_OTHER'
  # A start-of-cycle screen changes the effective initial state for this quarter.
  effective<-if(screened)paste0('D_',diag_stage) else origin
  exam<-if(undx&&!inactive)'is_screen' else '0'
  cc_treat<-paste0('0.5*(',treat(effective),'+',treat(dest),')*(dt/0.25)*discount_mid')
  cc_pred<-if(screened)'c_prediagnosis*discount_start' else if(clinical)'c_prediagnosis*discount_mid' else '0'
  cc_biopsy<-if(screened)'c_biopsy_diagnosis*is_first*discount_start' else if(clinical)'c_biopsy_diagnosis*discount_mid' else '0'
  cc_term<-if(lcdeath)'c_terminal_lc*discount_mid' else '0'
  costs<-c(cost_ldct=paste0(exam,'*c_ldct*discount_start'),cost_referral=paste0(exam,'*referral_cost*discount_start'),
   cost_prediagnosis=cc_pred,cost_biopsy=cc_biopsy,cost_treatment=cc_treat,cost_terminal=cc_term)
  qaly<-paste0('0.5*(',util(effective),'+',util(dest),')*dt*discount_qaly_mid')
  rewards<-c(paste(costs,collapse='+'),qaly,exam,as.character(as.integer(screened)),as.character(as.integer(diagnosis)),
   as.character(as.integer(lcdeath)),as.character(as.integer(otherdeath&&undx&&!screened)),paste0(exam,'*is_first'),paste0(if(dead)'0.5' else '1','*dt'))
  if(inactive){rewards[]<-'0';costs[]<-'0'}
  mods<-character()
  addmod<-function(name,value)tag('Modification',list(Tracker=name,Value=value))
  if(!inactive){
   profile_values<-c(profile_position='profile_index',profile_row='if(calibration_mode=1;0;tProfile[profile_index;7])',profile_age0='age0',profile_risk5='risk5',profile_guide0='guide0',profile_sex='sex',
    profile_ever_smoker='smoke',profile_under50='if(age0<50;1;0)',profile_guide_features='guide_features')
   mods<-c(mods,vapply(names(profile_values),function(n)addmod(n,paste0('if(_stage=0;',profile_values[n],';',n,')')),''))
   if(undx)mods<-c(mods,addmod('first_screen_round','if(is_screen=1 & first_screen_round=0;screen_round;first_screen_round)'))
   if(clinical)mods<-c(mods,addmod('n_clinical','n_clinical+1'))
   if(dco)mods<-c(mods,addmod('n_dco','n_dco+1'))
   if(fp)mods<-c(mods,addmod('n_false_positive','n_false_positive+1'))
   if(screened||clinical){cn<-paste0(if(screened)'n_screen_' else 'n_clinical_',diag_stage);mods<-c(mods,addmod(cn,paste0(cn,'+1')))}
   if(diagnosis){
    dd<-c(dx_route=as.character(if(screened)1 else if(clinical)2 else 3),dx_stage=as.character(if(dco)0 else match(diag_stage,stages)),
     dx_time=if(screened)'t' else 't+dt/2',dx_age=if(screened)'age' else 'age+dt/2',dx_round=if(screened)'screen_round' else '0')
    mods<-c(mods,vapply(names(dd),function(n)addmod(n,dd[n]),''))
   }
   mods<-c(mods,vapply(names(costs),function(n)addmod(n,paste0(n,'+(',costs[n],')')),''))
  }
  label<-paste(origin,route,if(is.na(diag_stage))'' else diag_stage,dest,if(fp)'FP' else '',sep=' / ')
  event_map[[length(event_map)+1L]]<<-data.table(origin=origin,destination=dest,route=route,diagnosed_stage=diag_stage,false_positive=fp,inactive=inactive,probability=prob,label=label)
  md<-tag('MarkovData',list('xsi:type'='tree:MarkovJumpTransitionData',MarkovJumpState=dest),
   c(vapply(seq_along(rewards),function(k)tag('TransitionReward',list(Set=k,Value=rewards[k])),''),mods))
  tag('Node',list(NameID=paste0('Event_',counter+1L),Label=label,NodeType='TerminalNode'),c(tag('Prob',list(Value=prob)),md))
 }
 state_nodes<-vapply(states,function(s){
  dead<-startsWith(s,'DEAD_');initial<-if(dead)'0' else paste0('initial_',s)
  md<-tag('MarkovData',list('xsi:type'=if(dead)'tree:MarkovStateData' else 'tree:MarkovNonAbsorbingStateData'),
   vapply(1:9,function(k)tag('StateReward',list(Set=k),c(tag('Init',list(Value='0')),tag('Incr',list(Value='0')),tag('Final',list(Value='0')))),''))
  b<-character()
  if(!dead){
   b<-c(b,leaf(s,s,'1-active','inactive',inactive=TRUE))
   if(s=='N0'){
    # FP is determined from the cancer-free state at the scan, before any new onset.
    for(fp in c(FALSE,TRUE)){
     f<-if(fp)'is_screen*(1-p_ldct_specificity)' else '1-is_screen*(1-p_ldct_specificity)'
     b<-c(b,leaf(s,'DEAD_OTHER',paste0('active*(',f,')*p_other'),fp=fp),
      leaf(s,'U',paste0('active*(',f,')*(1-p_other)*p_inc'),'onset',fp=fp),
      leaf(s,s,paste0('active*(',f,')*(1-p_other)*(1-p_inc)'),'remain',fp=fp))
    }
   }else if(s=='U'){
    for(j in stages){
     pp<-paste0('active*is_screen*p_ldct_sensitivity*pi_screen_',j)
     b<-c(b,leaf(s,paste0('D_',j),paste0(pp,'*(1-p_D_',j,'_exit)'),'screen',j),
      leaf(s,'DEAD_LC',paste0(pp,'*p_D_',j,'_lc'),'screen',j),leaf(s,'DEAD_OTHER',paste0(pp,'*p_D_',j,'_other'),'screen',j))
    }
    remain_screen<-'active*(1-is_screen*p_ldct_sensitivity)'
    b<-c(b,leaf(s,'DEAD_OTHER',paste0(remain_screen,'*p_other')))
    for(j in stages)b<-c(b,leaf(s,paste0('D_',j),paste0(remain_screen,'*(1-p_other)*p_u_clin_dt*pi_clinical_',j),'clinical',j))
    b<-c(b,leaf(s,'DEAD_LC',paste0(remain_screen,'*(1-p_other)*p_u_lc_dt'),'dco'),
     leaf(s,s,paste0(remain_screen,'*(1-p_other)*(1-p_u_exit_dt)'),'remain'))
   }else{
    j<-substring(s,3)
    b<-c(b,leaf(s,'DEAD_OTHER',paste0('active*p_D_',j,'_other')),
     leaf(s,'DEAD_LC',paste0('active*p_D_',j,'_lc')),leaf(s,s,paste0('active*(1-p_D_',j,'_exit)'),'remain'))
   }
  }
  tag('Node',list(NameID=paste0('State_',s),Label=s,NodeType=if(dead)'TerminalNode' else 'ChanceNode'),c(tag('Prob',list(Value=initial)),md,b))
 },'')
 root<-tag('Node',list(NameID='StageModelRoot',Label='LEACH individual baseline external-stage model',NodeType='MarkovNode'),
  c(vapply(names(defs),function(n)tag('Definition',list(Variable=n,Value=defs[[n]])),''),state_nodes,
    tag('Termination',list(Value='_stage = n_cycles')),tag('Termination',list(Set='1',Value='_stage = n_cycles')),tag('Termination',list(Set='2',Value='_stage = n_cycles'))))
 dist<-tag('Distribution',list(NameID='dist_person',Index='1001',SamplingRate='Sample1stOrderTrials',Type='Uniform'),
  c(tag('Parameter',list(Name='subtype',Value='2')),tag('Parameter',list(Name='low',Value='0')),tag('Parameter',list(Name='high',Value='1'))))
 template<-read_xml(file.path(old_project,'models/LEACH_birthcohort_native_calibrated_display_v2.trex'))
 prefs<-xml_find_first(template,'//*[local-name()="PreferenceSet"]')
 setpref<-function(n,v){q<-xml_find_first(prefs,paste0('./Preference[@Name="',n,'"]'));if(inherits(q,'xml_missing'))xml_add_child(prefs,'Preference',Name=n,Value=v) else xml_set_attr(q,'Value',v)}
 for(p in c('wccEnabled','wccEnabled2'))setpref(p,'false')
 setpref('numberOfEnabledPayoffs','9');setpref('calculateExtraPayoffs','true');setpref('calcType','ct_costEff');setpref('ceCostPayoff','1');setpref('ceEffPayoff','2')
 setpref('useCustomPayoffNames','true');setpref('monteNumTrials','10000');setpref('monteNumSamples','0');setpref('monteRunTrials','true')
 setpref('seedRandomNumberGenerator','true');setpref('generatorSeed','20253');setpref('seedStabilizeStrategies','true');setpref('seedStabilize1stOrder','true')
 for(k in 1:9)setpref(paste0('customPayoffName',k),payoffs[k])
 tree<-tag('tree:Tree',list(),c(root,vapply(names(defs),function(n)tag('Variable',list(NameID=n,Label=n)),''),
  vapply(trackers,function(n)tag('Tracker',list(NameID=n,DefaultValue='0')),''),dist,tables,as.character(prefs)))
 doc<-read_xml(paste0('<?xml version="1.0" encoding="UTF-8"?><xmi:XMI xmi:version="2.0" xmlns:xmi="http://www.omg.org/XMI" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xmlns:notation="http://www.eclipse.org/gmf/runtime/1.0.2/notation" xmlns:tree="http://www.treeage.com/modeldefs/tree">',tree,'</xmi:XMI>'))
 diagram<-xml_find_first(template,'//*[local-name()="Diagram"]');xml_remove(xml_find_all(diagram,'.//verticalGuides'))
 ns<-c(xmi='http://www.omg.org/XMI');tree_id<-xml_attr(xml_find_first(doc,'//*[local-name()="Tree"]'),'xmi:id',ns)
 root_id<-xml_attr(xml_find_first(doc,'//*[local-name()="Tree"]/Node'),'xmi:id',ns)
 xml_set_attr(diagram,'element',paste0('#',tree_id))
 shape<-xml_find_first(diagram,'./children[@type="TreeDocument_Tree"]/children[@type="MarkovNode"]')
 xml_set_attr(shape,'element',paste0('#',root_id));xml_add_child(xml_root(doc),diagram)
 ids<-xml_attr(xml_find_all(doc,'//*[@xmi:id]',ns),'xmi:id',ns);stopifnot(!anyDuplicated(ids))
 stopifnot(length(xml_find_all(doc,'//*[local-name()="Tree"]/Node/Node'))==8L)
 write_xml(doc,out,options='format')
 fmap<-sub('\\.trex$','.event_map.csv',out);fwrite(rbindlist(event_map),fmap)
 list(path=out,profile_rows=nrow(profile_data),calibration_default=calibration,state_count=8,event_count=length(event_map),
      bytes=unname(file.info(out)$size),md5=unname(tools::md5sum(out)))
}
outputs<-list()
# Small calibration tree uses the same equations and transitions, with explicit cal_* inputs.
outputs$calibration<-make_model(file.path(project,'models/LEACH_stage_input_calibration_uncalibrated_v1.trex'),profiles[1],TRUE)
outputs$production<-make_model(file.path(project,'models/LEACH_stage_input_uncalibrated_v1.trex'),profiles,FALSE)
input_files<-c(file.path(project,'data',c('individual_profiles.csv','age_rate_lookup.csv','occult_exit_parameters.csv')),
 file.path(source_dir,'lung_stage_distribution.csv'),file.path(old_project,'methods/zhang_base_parameters.csv'))
manifest<-list(status='XML_GENERATED_NATIVE_VALIDATION_AND_CALIBRATION_REQUIRED',engine='TreeAge native transitions and rewards only',
 outputs=outputs,inputs=lapply(input_files,function(f)list(path=f,md5=unname(tools::md5sum(f)))),
 states=states,payoffs=payoffs,profile_table_columns=profile_cols,rate_table_columns=rate_cols,trackers=trackers,
 onset_groups=onset_groups,initialization='20-quarter fixed-current-onset conditional N0/U geometric warm-up evaluated by native expressions; constant past current hazard is an approximation',
 occult_exit='Zhang S9 native mean-sojourn and exit-proportion match; conditional on no background death',
 diagnosis_mortality='lambda_lc_I/II/III/IV defaults are placeholders, not calibrated estimates',
 psa='No second-order clinical distributions have been configured; psa_on is a reserved root variable only',
 timing='Scan at cycle start; U positive immediately receives external D stage, then joint diagnosed mortality within this quarter. N0 onset cannot diagnose in same quarter. Clinical diagnosis at midpoint. After age85 zero rewards and self-loops.',
 created_at=as.character(Sys.time()))
write_json(manifest,file.path(project,'models/stage_model_build_manifest.json'),pretty=TRUE,auto_unbox=TRUE)
cat('Wrote native eight-state calibration and production models. Native validation and calibration remain required.\n')
