# Exact-text, termination-only native TreeAge copy. No health calculations or COM.
# Rscript make_age85_stop_model.R [--project=PATH] [--source=PATH] [--output=PATH]
suppressPackageStartupMessages({library(xml2);library(jsonlite);library(digest)})
args<-commandArgs(trailingOnly=TRUE)
arg<-function(n,d){x<-args[startsWith(args,paste0('--',n,'='))];if(length(x)>1L)stop('Repeated argument');if(length(x))substring(x,nchar(n)+4L)else d}
project<-normalizePath(arg('project','leach_econ_stage_input_treeage_20261025'),winslash='/',mustWork=TRUE)
source<-normalizePath(arg('source',file.path(project,'models/LEACH_stage_input_calibrated_v1.trex')),winslash='/',mustWork=TRUE)
output<-arg('output',file.path(project,'models/LEACH_stage_input_calibrated_age85stop_v1.trex'))
stopifnot(!file.exists(output),normalizePath(dirname(output),winslash='/',mustWork=TRUE)!=normalizePath(output,winslash='/',mustWork=FALSE))
sha<-function(p)digest(p,file=TRUE,algo='sha256',serialize=FALSE)
source_sha<-sha(source)
raw_original<-readBin(source,'raw',n=file.info(source)$size)
original<-rawToChar(raw_original)
doc<-read_xml(original)
root<-xml_find_first(doc,'//*[local-name()="Tree"]/Node')
stopifnot(xml_attr(root,'NodeType')=='MarkovNode',length(xml_find_all(root,'./Node'))==8L,
          xml_attr(xml_find_first(root,'./Definition[@Variable="calibration_mode"]'),'Value')=='0')
terms<-xml_find_all(root,'./Termination')
stopifnot(length(terms)==3L,all(gsub(' ','',xml_attr(terms,'Value'),fixed=TRUE)=='_stage=n_cycles'))
death_pref<-xml_find_first(doc,'//*[local-name()="Preference"][@Name="markovMonteFastTermination"]')
stopifnot(xml_attr(death_pref,'Value')=='true')
state_final<-xml_find_all(root,'./Node/MarkovData/StateReward/Final')
stopifnot(all(xml_attr(state_final,'Value')=='0'))
expression<-'_stage = n_cycles | (calibration_mode = 0 & age >= economic_end_age)'
escaped<-gsub('&','&amp;',expression,fixed=TRUE)
escaped<-gsub('>','&gt;',escaped,fixed=TRUE)
matches<-regmatches(original,gregexpr('<Termination\\b[^>]*>',original,perl=TRUE))[[1]]
stopifnot(length(matches)==length(terms))
replacements<-vapply(matches,function(x)sub('Value="[^"]*"',paste0('Value="',escaped,'"'),x,perl=TRUE),'')
changed<-original
for(i in seq_along(matches))changed<-sub(matches[i],replacements[i],changed,fixed=TRUE)
# A strict inverse edit must restore every original byte, not just equivalent XML.
restored<-changed
for(i in rev(seq_along(matches)))restored<-sub(replacements[i],matches[i],restored,fixed=TRUE)
stopifnot(identical(charToRaw(restored),raw_original))
newdoc<-read_xml(changed)
stopifnot(all(xml_attr(xml_find_all(newdoc,'//*[local-name()="Tree"]/Node/Termination'),'Value')==expression))
writeBin(charToRaw(changed),output)
stopifnot(identical(sha(source),source_sha))
lines<-strsplit(original,'\n',fixed=TRUE)[[1]]
line_numbers<-grep('<Termination\\b',lines,perl=TRUE)
stopifnot(length(line_numbers)==length(matches))
diff_path<-paste0(output,'.exact_xml.diff')
diff<-c(paste0('--- ',source),paste0('+++ ',normalizePath(output,winslash='/')))
for(i in seq_along(matches))diff<-c(diff,paste0('@@ line ',line_numbers[i],' @@'),paste0('-',matches[i]),paste0('+',replacements[i]))
writeLines(diff,diff_path,useBytes=TRUE)
manifest<-list(status='TERMINATION_ONLY_COPY_NATIVE_COMPARISON_PENDING',source_model=source,source_sha256=source_sha,
  output_model=normalizePath(output,winslash='/'),output_sha256=sha(output),exact_diff=diff_path,exact_diff_sha256=sha(diff_path),
  changed_tag_count=length(matches),old_expressions=xml_attr(terms,'Value'),new_expression=expression,
  inverse_edit_restores_original_bytes=TRUE,source_unchanged=TRUE,
  calibration_mode_behavior='calibration_mode=1 retains original fixed n_cycles termination and age85 zero-reward continuation',
  death_behavior='Existing markovMonteFastTermination=true and two absorbing death states retained; no new death tracker',
  reward_behavior='No probability, reward, tracker, table, parameter or preference edited; final state rewards are all zero',
  official_evidence=c('TreeAge Healthcare2022 manual37.3.5: termination checked at beginning of each cycle; variables and &,| operators supported',
    'Manual44.11.1: microsimulation terminates upon absorbing-state entry when fast termination enabled'),
  required_tests=c('Same seed/threads: exact person input stream and all native per-person outcome vectors',
    'Compare1 versus4 threads separately; changing thread count need not retain the same exact random stream',
    'All policies in production must share the selected new model, seed and threads and pass profile hashes',
    'If person streams differ, separately compare native cohort economic values for representative exact profiles; do not substitute distribution-level agreement for these checks'),
  native_run=FALSE,created_at=as.character(Sys.time()))
write_json(manifest,paste0(output,'.manifest.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
cat('Prepared termination-only copy: ',output,'\nExact inverse edit restores all source bytes. No native run.\n',sep='')
