# Derive a single-U approximation from the Zhang S9 transient process in TreeAge.
# R reads the native cohort trace and computes occupancy sums; it does not
# propagate disease states. Conditional on no other-cause mortality.
suppressPackageStartupMessages({library(xml2);library(data.table);library(jsonlite)})
newroot <- normalizePath('leach_econ_stage_input_treeage_20261025',winslash='/',mustWork=TRUE)
oldroot <- normalizePath('leach_econ_birthcohort_treeage_20261023',winslash='/',mustWork=TRUE)
dir.create(file.path(newroot,'models'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(newroot,'data'),recursive=TRUE,showWarnings=FALSE)
out <- file.path(newroot,'results/occult_exit_derivation')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source(file.path(oldroot,'R/build_treeage_model.R'),local=TRUE)
model <- file.path(newroot,'models/S9_exit_derivation.trex')
make_model('warmup',model,overrides=list(p_inc='0',p_other='0',initial_N0='0',initial_U_I='1',
  initial_U_II='0',initial_U_IIIA='0',initial_U_IIIB='0',initial_U_IV='0',
  n_cycles='240',screen_enabled='0'))
doc <- read_xml(model)
for(node in xml_find_all(doc,'//*[local-name()="Node"][@NodeType="TerminalNode"]')) {
  label <- xml_attr(node,'Label')
  if(is.na(label))next
  p <- strsplit(label,' / ',fixed=TRUE)[[1]]
  if(length(p)!=3)next
  # Payoff 4 = clinical diagnosis; payoff 6 = death while still occult.
  r4<-xml_find_first(node,'.//*[local-name()="TransitionReward"][@Set="4"]')
  r6<-xml_find_first(node,'.//*[local-name()="TransitionReward"][@Set="6"]')
  if(!inherits(r4,'xml_missing'))xml_set_attr(r4,'Value',as.character(as.integer(startsWith(p[1],'U_')&&startsWith(p[3],'D_'))))
  if(!inherits(r6,'xml_missing'))xml_set_attr(r6,'Value',as.character(as.integer(startsWith(p[1],'U_')&&p[3]=='DEAD_LC')))
}
write_xml(doc,model)
casefile<-file.path(out,'case.csv');fwrite(data.table(case_id='S9_exit',n_cycles=240),casefile)
prefix<-file.path(out,'native')
if(!file.exists(paste0(prefix,'.manifest.json'))) {
  pwsh<-file.path(Sys.getenv('WINDIR'),'System32/WindowsPowerShell/v1.0/powershell.exe')
  runner<-file.path(oldroot,'scripts/treeage_cohort_batch.ps1')
  status<-system2(pwsh,c('-NoProfile','-STA','-ExecutionPolicy','Bypass','-File',shQuote(runner),
    '-MasterModelPath',shQuote(model),'-CasesCsv',shQuote(casefile),'-OutPrefix',shQuote(prefix),
    '-PayoffSets','4,5,6','-SaveLastRptx'),stdout=file.path(out,'console.log'),stderr=file.path(out,'stderr.log'))
  if(status!=0)stop('TreeAge S9 derivation failed; see native log.')
}
manifest<-read_json(paste0(prefix,'.manifest.json'),simplifyVector=TRUE)
stopifnot(isTRUE(manifest$success))
trace<-fread(paste0(prefix,'.compact.csv'))
trace[,p_U:=rowSums(.SD),.SDcols=paste0('state_U_',c('I','II','IIIA','IIIB','IV'))]
eq<-sum(trace[stage<240,p_U])
clinical<-tail(trace$payoff4_at_entry,1)
death<-tail(trace$payoff6_at_entry,1)
stopifnot(abs(clinical+death-1)<1e-9,tail(trace$p_U,1)<1e-10,eq>1)
params<-data.table(parameter=c('mean_occult_quarters','mean_occult_years','prob_clinical_exit','prob_occult_death_exit','p_u_clinical','p_u_lcdeath'),
  value=c(eq,.25*eq,clinical,death,clinical/eq,death/eq),
  origin='Zhang S9 native TreeAge transient-cohort occupancy and exit probabilities',
  model_role='single_U_moment_matched_structural_approximation')
fwrite(params,file.path(newroot,'data/occult_exit_parameters.csv'))
write_json(list(success=TRUE,engine='TreeAge native Markov cohort',
  mean_quarters=eq,clinical_exit=clinical,occult_death_exit=death,
  p_u_clinical=clinical/eq,p_u_lcdeath=death/eq,
  remaining_probability=1-(clinical+death)/eq,
  residual_U_at_60_years=tail(trace$p_U,1),
  source='Zhang S9 calibrated column; initial U_I=1, no onset or other mortality',
  interpretation='Moment matching preserves mean occult residence and competing exit proportions, not the original full sojourn distribution or TNM progression.',
  native_trace=paste0(prefix,'.compact.csv'),native_report=paste0(prefix,'.last.rptx')),
  file.path(out,'derivation.json'),pretty=TRUE,auto_unbox=TRUE)
print(params)
