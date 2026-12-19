# Build a native TreeAge XML model. No patient pathways are evaluated in R.
suppressPackageStartupMessages({library(xml2);library(data.table);library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
project <- normalizePath(if(length(args)) args[1] else 'leach_econ_birthcohort_treeage_20261023', winslash='/', mustWork=TRUE)
dir.create(file.path(project,'models'),showWarnings=FALSE)
par <- fread(file.path(project,'methods/zhang_base_parameters.csv'))
val <- setNames(par$value,par$name)
num <- function(x) format(x,digits=16,scientific=FALSE,trim=TRUE)
esc <- function(x) {x<-gsub('&','&amp;',as.character(x),fixed=TRUE);x<-gsub('<','&lt;',x,fixed=TRUE);x<-gsub('>','&gt;',x,fixed=TRUE);gsub('"','&quot;',x,fixed=TRUE)}
counter <- 0L
uid <- function(){counter<<-counter+1L;paste0('_leachbc_',counter)}
tag <- function(name, attrs=list(), content=NULL) {
  attrs <- c(list('xmi:id'=uid()),attrs)
  a <- paste0(names(attrs),'="',vapply(attrs,esc,''),'"',collapse=' ')
  if(is.null(content)) paste0('<',name,' ',a,'/>') else paste0('<',name,' ',a,'>',paste0(content,collapse=''),'</',name,'>')
}
states <- c('N0',paste0('U_',c('I','II','IIIA','IIIB','IV')),paste0('D_',c('I','II','IIIA','IIIB','IV')),'DEAD_LC','DEAD_OTHER')
utility <- function(s) if(s=='N0'||startsWith(s,'U_')) 'u_no_clinical_lc' else if(startsWith(s,'D_')) paste0('u_',s) else '0'
treatment <- function(s) if(startsWith(s,'D_')) paste0('c_treat_',sub('D_','',s)) else '0'
make_table <- function(name,index,values,method='RowColInterpolate') {
  values<-as.matrix(values)
  rows<-vapply(seq_along(index),function(i)tag('Row',list(Index=num(index[i]),Values=paste(num(values[i,]),collapse=' '))), '')
  tag('Table',list(NameID=name,LookupMethod=method,ColumnsCount=ncol(values)),rows)
}
make_uniform <- function(name,index) tag('Distribution',list(NameID=name,Index=index,SamplingRate='Sample1stOrderTrials',Type='Uniform'),
 c(tag('Parameter',list(Name='subtype',Value='2')),tag('Parameter',list(Name='low',Value='0')),tag('Parameter',list(Name='high',Value='1'))))

make_model <- function(mode='warmup',out,overrides=list(),tables=character(),psa=FALSE) {
  # Tables may have been assembled before this call; never recycle their IDs.
  counter<<-counter+10000L
  warm<-identical(mode,'warmup')
  defs<-as.list(setNames(num(val),names(val)))
  defs<-c(defs,list(age_start=if(warm)'35' else '40', n_cycles=if(warm)'20' else '180',
    screen_start='50',screen_enabled='0',strategy_type='1',qcut_never='0.8',qcut_ever='0.8',
    p_smoke=num(4202/38502),calibration_mode=if(warm)'1' else '0',cal_rank='0.5',cal_smoke='0',
    uRank='if(calibration_mode=1;cal_rank;dist_rank)',uGuide='if(calibration_mode=1;0.5;dist_guide)',
    smoke='if(calibration_mode=1;cal_smoke;if(dist_smoke<p_smoke;1;0))',
    age='age_start + 0.25*_stage',age_group_lower='5*floor(age/5)',
    guide_probability='if(smoke=1;tGuideEver[uRank];tGuideNever[uRank])',
    eligible='if(strategy_type=2;if(uGuide<guide_probability;1;0);if(uRank>=if(smoke=1;qcut_ever;qcut_never);1;0))',
    is_screen='if(screen_enabled=1 & eligible=1 & age>=screen_start & age<75 & mod(_stage;4)=0;1;0)',
    is_first='if(age=screen_start;1;0)',
    onset_scale='1',other_scale='1',beta_rank='0',beta_smoke='0',beta_death_rank='0',beta_death_smoke='0',
    onset_relative='exp(beta_rank*(uRank-0.5)+beta_smoke*smoke)',
    other_relative='exp(beta_death_rank*(uRank-0.5)+beta_death_smoke*smoke)',
    p_inc='1-exp(ln(1-tAge[age_group_lower;1])*onset_scale*onset_relative)',
    p_other='1-exp(ln(1-tAge[age_group_lower;2])*other_scale*other_relative)',
    discount_mid='1/((1+discount_cost_annual)^((_stage+0.5)*0.25))',
    discount_qaly_mid='1/((1+discount_qaly_annual)^((_stage+0.5)*0.25))',
    discount_start='1/((1+discount_cost_annual)^(_stage*0.25))',
    referral_cost='if(is_first=1;0;if(smoke=1;p_annual_referral_ever;p_annual_referral_never)*c_biopsy_diagnosis)',
    initial_N0='1',initial_U_I='0',initial_U_II='0',initial_U_IIIA='0',initial_U_IIIB='0',initial_U_IV='0'))
  stopifnot(all(c('discount_cost_annual','discount_qaly_annual') %in% names(defs)))
  psaNodes<-character()
  if(psa){
    ps<-fread(file.path(project,'methods/psa_distribution_spec.csv'))[enabled_main_psa==TRUE]
    defs$psa_on<-'0'
    for(j in seq_len(nrow(ps))){
      z<-ps[j]
      targets<-strsplit(z$target_names,';',fixed=TRUE)[[1]]
      for(target in targets)defs[[target]]<-paste0('if(psa_on=1;',z$native_distribution_name,';',num(val[target]),')')
      pp<-list(subtype=z$treeage_subtype,alpha=z$treeage_alpha)
      if(z$treeage_type=='Beta')pp$beta<-z$treeage_beta else pp$lambda<-z$treeage_lambda_rate
      psaNodes<-c(psaNodes,tag('Distribution',list(NameID=z$native_distribution_name,Index=2000+j,SamplingRate='Sample2ndOrderPSA',Type=z$treeage_type),
        vapply(names(pp),function(k)tag('Parameter',list(Name=k,Value=num(pp[[k]]))),'')))
    }
  }
  defs[names(overrides)]<-lapply(overrides,as.character)
  nodeDefs<-vapply(names(defs),function(n)tag('Definition',list(Variable=n,Value=defs[[n]])), '')
  # Each event branch is simulated natively by TreeAge. Transition rewards
  # integrate adjacent-state utilities and treatment at a half-cycle midpoint.
  branch <- function(origin,dest,prob,event='natural') {
    undiag<-origin=='N0'||startsWith(origin,'U_')
    screenRoute<-event=='screen'; clinical<-event=='clinical'
    dco<-startsWith(origin,'U_')&&dest=='DEAD_LC'
    other<-dest=='DEAD_OTHER'
    exam<-if(undiag&&!other)'is_screen' else '0'
    diagn<-screenRoute||clinical
    cc<-paste0('0.5*(',treatment(origin),'+',treatment(dest),')')
    if(diagn)cc<-paste0(cc,'+c_prediagnosis+c_biopsy_diagnosis*',if(screenRoute)'is_first' else '1')
    if(dest=='DEAD_LC')cc<-paste0(cc,'+c_terminal_lc')
    cost<-if(warm)'0' else paste0('(',cc,')*discount_mid+',exam,'*(c_ldct+referral_cost)*discount_start')
    qaly<-if(warm)'0' else paste0('0.125*(',utility(origin),'+',utility(dest),')*discount_qaly_mid')
    rewards<-c(cost,qaly,exam,as.character(as.integer(screenRoute)),as.character(as.integer(diagn||dco)),
       as.character(as.integer(dest=='DEAD_LC')),as.character(as.integer(other&&undiag)),
       if(undiag&&!other)'is_screen*is_first' else '0',if(warm)'0' else paste0('0.125*(',as.integer(origin %in% states[1:11]),'+',as.integer(dest %in% states[1:11]),')'))
    md<-tag('MarkovData',list('xsi:type'='tree:MarkovJumpTransitionData',MarkovJumpState=dest),
       vapply(seq_along(rewards),function(k)tag('TransitionReward',list(Set=k,Value=rewards[k])),''))
    tag('Node',list(NameID=paste0('Node',counter+1L),Label=paste(origin,event,dest,sep=' / '),NodeType='TerminalNode'),c(tag('Prob',list(Value=prob)),md))
  }
  stateNodes<-vapply(states,function(s){
    initial<-if(s %in% states[1:6])paste0('initial_',s) else '0'
    dead<-startsWith(s,'DEAD_')
    md<-tag('MarkovData',list('xsi:type'=if(dead)'tree:MarkovStateData' else 'tree:MarkovNonAbsorbingStateData'),
      vapply(1:9,function(k)tag('StateReward',list(Set=k),c(tag('Init',list(Value='0')),tag('Incr',list(Value='0')),tag('Final',list(Value='0')))),''))
    b<-character()
    if(!dead){
      b<-c(b,branch(s,'DEAD_OTHER','p_other','other_death'))
      if(s=='N0'){
        b<-c(b,branch(s,'U_I','(1-p_other)*p_inc','onset'),branch(s,'N0','(1-p_other)*(1-p_inc)','remain'))
      }else if(startsWith(s,'U_')){
        stage<-sub('U_','',s)
        b<-c(b,branch(s,paste0('D_',stage),'(1-p_other)*is_screen*p_ldct_sensitivity','screen'))
        prefix<-paste0('p_',s,'_to_')
        namesOut<-names(val)[startsWith(names(val),prefix)]
        namesOut<-namesOut[!grepl('_stay$',namesOut)]
        for(n in namesOut){
          dest<-substring(n,nchar(prefix)+1L)
          if(!(dest %in% states)) next
          b<-c(b,branch(s,dest,paste0('(1-p_other)*(1-is_screen*p_ldct_sensitivity)*',n),if(startsWith(dest,'D_'))'clinical' else 'natural'))
        }
        stay<-paste0('1-(',paste(namesOut,collapse='+'),')')
        b<-c(b,branch(s,s,paste0('(1-p_other)*(1-is_screen*p_ldct_sensitivity)*(',stay,')'),'remain'))
      }else{
        p<-paste0('p_',s,'_to_DEAD_LC')
        b<-c(b,branch(s,'DEAD_LC',paste0('(1-p_other)*',p),'lc_death'),branch(s,s,paste0('(1-p_other)*(1-',p,')'),'remain'))
      }
    }
    tag('Node',list(NameID=paste0('State_',s),Label=s,NodeType=if(dead)'TerminalNode' else 'ChanceNode'),c(tag('Prob',list(Value=initial)),md,b))
  },'')
  root<-tag('Node',list(NameID='NodeRoot',Label=paste('LEACH birth cohort',mode),NodeType='MarkovNode'),
      c(nodeDefs,stateNodes,tag('Termination',list(Value='_stage = n_cycles')),tag('Termination',list(Set='1',Value='_stage = n_cycles')),tag('Termination',list(Set='2',Value='_stage = n_cycles'))))
  variableNodes<-vapply(names(defs),function(n)tag('Variable',list(NameID=n,Label=n)),'')
  ages<-seq(35,80,5)
  incNames<-paste0('p_onset_anchor_age_',ages,'_',ages+4)
  otherNames<-paste0('p_other_death_age_',ages,'_',ages+4)
  if(!all(c(incNames,otherNames)%in%names(val))){
     stop('Age parameter names do not match; inspect source register before building.')
  }
  ageTable<-make_table('tAge',ages,cbind(val[incNames],val[otherNames]))
  defaultGuide<-c(make_table('tGuideNever',c(0,1),c(0,0)),make_table('tGuideEver',c(0,1),c(0,0)))
  if(length(tables))defaultGuide<-character()
  prefsSource<-read_xml(file.path(dirname(project),'leach_econ_refined_20261020/treeage/leach_13state_verification_template.trex'))
  prefs<-xml_find_first(prefsSource,'//*[local-name()="PreferenceSet"]')
  setpref<-function(n,v){x<-xml_find_first(prefs,paste0('./Preference[@Name="',n,'"]'));if(inherits(x,'xml_missing')){xml_add_child(prefs,'Preference',Name=n,Value=v)}else xml_set_attr(x,'Value',v)}
  setpref('numberOfEnabledPayoffs','9');setpref('calculateExtraPayoffs','true');setpref('wccEnabled','false');setpref('wccEnabled2','false')
  setpref('calcType','ct_costEff');setpref('ceCostPayoff','1');setpref('ceEffPayoff','2');setpref('useCustomPayoffNames','true')
  setpref('monteNumTrials','10000');setpref('monteNumSamples','10000');setpref('monteRunTrials','true')
  setpref('monteSampleFlag','vSampleAll');setpref('willingnessToPay','25482')
  setpref('seedStabilizeStrategies','true');setpref('seedStabilize1stOrder','true');setpref('seedStabilizeSensitivity','true')
  setpref('seedRandomNumberGenerator','true');setpref('generatorSeed','20253')
  for(k in 1:9){setpref(paste0('customPayoffName',k),c('Cost','QALY','LDCT','Screen detected','LC confirmed','LC deaths','Competing deaths before LC','First LDCT','Life years')[k]);setpref(paste0('forPayoff',k,'evDecPlaces'),'8')}
  content<-c(root,variableNodes,make_uniform('dist_rank',1001),make_uniform('dist_guide',1002),make_uniform('dist_smoke',1003),psaNodes,ageTable,defaultGuide,tables,as.character(prefs))
  tree<-tag('tree:Tree',list(),content)
  doc<-read_xml(paste0('<?xml version="1.0" encoding="UTF-8"?><xmi:XMI xmi:version="2.0" xmlns:xmi="http://www.omg.org/XMI" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" xmlns:notation="http://www.eclipse.org/gmf/runtime/1.0.2/notation" xmlns:tree="http://www.treeage.com/modeldefs/tree">',tree,'</xmi:XMI>'))
  # TreeAge's editor/runtime requires a GMF diagram context even when COM runs
  # analyses without displaying the model. Reuse only its empty layout shell.
  diagram<-xml_find_first(prefsSource,'//*[local-name()="Diagram"]')
  xml_remove(xml_find_all(diagram,'.//verticalGuides'))
  ns<-c(xmi='http://www.omg.org/XMI')
  treeId<-xml_attr(xml_find_first(doc,'//*[local-name()="Tree"]'),'xmi:id',ns)
  rootId<-xml_attr(xml_find_first(doc,'//*[local-name()="Tree"]/Node'),'xmi:id',ns)
  xml_set_attr(diagram,'element',paste0('#',treeId))
  shape<-xml_find_first(diagram,'./children[@type="TreeDocument_Tree"]/children[@type="MarkovNode"]')
  xml_set_attr(shape,'element',paste0('#',rootId))
  xml_add_child(xml_root(doc),diagram)
  write_xml(doc,out,options='format')
  invisible(out)
}
if(sys.nframe()==0L){
  out<-file.path(project,'models/LEACH_warmup35_40_v5.trex')
  make_model('warmup',out)
  cat('Native TreeAge model written: ',out,'\n')
}
