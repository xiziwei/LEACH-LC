# Cache only the empirical rows already drawn by the native TreeAge reference run.
# R reads and verifies inputs and edits XML; no health process is evaluated in R.
suppressPackageStartupMessages({library(xml2);library(data.table);library(jsonlite);library(digest)})
args <- commandArgs(trailingOnly=TRUE)
arg <- function(n,d){x<-args[startsWith(args,paste0('--',n,'='))];if(length(x)>1L)stop('Repeated argument: ',n);if(length(x))substring(x,nchar(n)+4L)else d}
project <- normalizePath(arg('project','leach_econ_stage_input_treeage_20261025'),winslash='/',mustWork=TRUE)
source <- normalizePath(arg('source',file.path(project,'models/LEACH_stage_input_calibrated_profile_entry_v1.trex')),winslash='/',mustWork=TRUE)
reference <- normalizePath(arg('reference',file.path(project,'results/native_firstorder_10000')),winslash='/',mustWork=TRUE)
output <- arg('output',file.path(project,'models/LEACH_stage_input_native_bank10000_v1.trex'))
stopifnot(!file.exists(output),dir.exists(dirname(output)))
sha <- function(p)digest(p,file=TRUE,algo='sha256',serialize=FALSE)
hash_text <- function(x)digest(paste(x,collapse='\n'),algo='sha256',serialize=FALSE)
source_sha <- sha(source)
manifest_path <- file.path(reference,'NoScreen.manifest.json')
manifest <- fromJSON(manifest_path,simplifyVector=FALSE)
stopifnot(isTRUE(manifest$success),identical(manifest$mode,'trials'),manifest$trials==10000L,
          manifest$samples==0L,manifest$seed==20253L,manifest$threads==4L,
          manifest$model_sha256==source_sha)
native_path <- file.path(reference,'NoScreen.all_data.csv')
stopifnot(sha(native_path)==manifest$all_data_sha256)
native <- fread(native_path,colClasses='character')
required <- c('Iteration','dist_person','profile_position','profile_row','profile_age0','profile_risk5',
              'profile_guide0','profile_sex','profile_ever_smoker','profile_under50','profile_guide_features')
stopifnot(all(required%in%names(native)),nrow(native)==10000L,
          identical(as.integer(native$Iteration),seq_len(nrow(native))))
u <- as.numeric(native$dist_person)
stopifnot(all(is.finite(u)&u>=0&u<1),!anyDuplicated(u))
profile_path <- file.path(project,'data/individual_profiles.csv')
profiles <- fread(profile_path)
profile_n <- nrow(profiles)
pos <- pmin(profile_n,floor(u*profile_n)+1L)
stopifnot(all(pos==as.numeric(native$profile_position)))
columns <- c('age0','sex','ever_smoker','risk5','guide0','guide_features','row_index')
native_columns <- c('profile_age0','profile_sex','profile_ever_smoker','profile_risk5','profile_guide0',
                    'profile_guide_features','profile_row')
input_checks <- rbindlist(lapply(seq_along(columns),function(j){
  expected<-profiles[[columns[j]]][pos];observed<-as.numeric(native[[native_columns[j]]])
  delta<-abs(expected-observed)
  data.table(field=columns[j],maximum_absolute_difference=max(delta),
             exact=all(expected==observed),within_roundtrip_tolerance=all(delta<=1e-14*pmax(1,abs(expected))))
}))
stopifnot(all(input_checks$within_roundtrip_tolerance),
          all((profiles$age0[pos]<50)==as.numeric(native$profile_under50)))
# Verify all previously successful strategies used exactly this same ordered bank.
prior_files <- list.files(reference,pattern='\\.manifest\\.json$',full.names=TRUE)
prior_checks <- rbindlist(lapply(prior_files,function(p){
  m<-fromJSON(p,simplifyVector=FALSE)
  if(is.null(m$strategy_id)||!isTRUE(m$success))return(NULL)
  f<-file.path(reference,paste0(m$strategy_id,'.all_data.csv'))
  stopifnot(sha(f)==m$all_data_sha256,m$model_sha256==source_sha,
            m$seed==20253L,m$threads==4L,m$trials==10000L,m$samples==0L)
  d<-fread(f,colClasses='character',select=required)
  stopifnot(identical(d,native[,..required]))
  data.table(strategy_id=m$strategy_id,manifest_sha256=sha(p),all_data_sha256=sha(f),
             ordered_native_person_bank_identical=TRUE)
}))
doc <- read_xml(source)
ns <- c(xmi='http://www.omg.org/XMI')
tree <- xml_find_first(doc,'//*[local-name()="Tree"]')
root <- xml_find_first(tree,'./Node[@NameID="ProfileEntryRoot"]')
markov <- xml_find_first(root,'./Node[@NameID="StageModelRoot"]')
stopifnot(!inherits(root,'xml_missing'),!inherits(markov,'xml_missing'))
table <- xml_find_first(tree,'./Table[@NameID="tProfile"]')
rows <- xml_find_all(table,'./Row')
stopifnot(length(rows)==profile_n,xml_attr(table,'ColumnsCount')=='7')
root_defs <- xml_find_all(root,'./Definition')
defs_before <- setNames(xml_attr(root_defs,'Value'),xml_attr(root_defs,'Variable'))
stopifnot(as.numeric(defs_before['profile_n'])==profile_n,defs_before['calibration_mode']=='0',
          defs_before['entry_profile_index']=='if(calibration_mode=1;1;min(profile_n;floor(dist_person*profile_n)+1))')
position_mod <- xml_find_first(markov,'./MarkovData/Modification[@Tracker="profile_position"]')
stopifnot(xml_attr(position_mod,'Value')=='entry_profile_index')
clinical_before <- hash_text(as.character(xml_find_all(markov,'./Node')))
termination_before <- as.character(xml_find_all(markov,'./Termination'))
other_entry_before <- as.character(xml_find_all(markov,'./MarkovData/Modification[@Tracker!="profile_position"]'))
rate_before <- as.character(xml_find_first(tree,'./Table[@NameID="tRate"]'))
distributions_before <- as.character(xml_find_all(tree,'./Distribution'))
preferences_before <- as.character(xml_find_first(tree,'./PreferenceSet'))
all_trackers_before <- as.character(xml_find_all(tree,'./Tracker'))
table_attributes_before <- as.list(xml_attrs(table))
# Preserve the actual source XML value tokens, including all significant digits.
# xml_nodeset indexing de-duplicates repeated nodes; index the attribute vectors
# so repeated sampled source persons retain separate native U keys.
selected_value_tokens <- xml_attr(rows,'Values')[pos]
source_row_indices <- as.numeric(xml_attr(rows,'Index')[pos])
stopifnot(all(source_row_indices==pos))
selected_values <- t(vapply(strsplit(trimws(selected_value_tokens),' +'),as.numeric,numeric(7)))
for(j in seq_along(columns))stopifnot(all(selected_values[,j]==profiles[[columns[j]]][pos]))
# Replace one table subtree in one operation. Removing387931 individual XML
# children is quadratic in this xml2/libxml build and changes no model content.
ii <- order(u)
row_xml <- paste0('<Row xmi:id="_native_person_bank_v1_',ii,'" Index="',native$dist_person[ii],
                  '" Values="',selected_value_tokens[ii],'"/>')
table_xml <- paste0('<Table xmlns:xmi="http://www.omg.org/XMI" xmi:id="',xml_attr(table,'xmi:id',ns),
                    '" NameID="tProfile" LookupMethod="RowColExact" ColumnsCount="7">',
                    paste0(row_xml,collapse=''),'</Table>')
replacement <- read_xml(table_xml)
xml_replace(table,xml_root(replacement))
new_entry <- 'if(calibration_mode=1;1;dist_person)'
new_position <- unname(defs_before['entry_profile_index'])
xml_set_attr(xml_find_first(root,'./Definition[@Variable="entry_profile_index"]'),'Value',new_entry)
xml_set_attr(position_mod,'Value',new_position)
defs_after <- setNames(xml_attr(xml_find_all(root,'./Definition'),'Value'),xml_attr(xml_find_all(root,'./Definition'),'Variable'))
stopifnot(identical(defs_before[names(defs_before)!='entry_profile_index'],defs_after[names(defs_before)!='entry_profile_index']),
          identical(clinical_before,hash_text(as.character(xml_find_all(markov,'./Node')))),
          identical(termination_before,as.character(xml_find_all(markov,'./Termination'))),
          identical(other_entry_before,as.character(xml_find_all(markov,'./MarkovData/Modification[@Tracker!="profile_position"]'))),
          identical(rate_before,as.character(xml_find_first(tree,'./Table[@NameID="tRate"]'))),
          identical(distributions_before,as.character(xml_find_all(tree,'./Distribution'))),
          identical(preferences_before,as.character(xml_find_first(tree,'./PreferenceSet'))),
          identical(all_trackers_before,as.character(xml_find_all(tree,'./Tracker'))))
ids <- xml_attr(xml_find_all(doc,'//*[@xmi:id]',ns),'xmi:id',ns)
stopifnot(!anyNA(ids),!anyDuplicated(ids))
write_xml(doc,output,options='format')
stopifnot(sha(source)==source_sha)
bank <- data.table(native_trial=seq_len(nrow(native)),dist_person_token=native$dist_person,
                   source_position=pos,source_row_index=profiles$row_index[pos])
bank <- cbind(bank,profiles[pos,.(age0,sex,ever_smoker,risk5,guide0,guide_features)])
fwrite(bank,paste0(output,'.native_bank.csv'))
fwrite(input_checks,paste0(output,'.input_checks.csv'))
fwrite(prior_checks,paste0(output,'.prior_strategy_bank_checks.csv'))
changes <- data.table(location=c('tProfile LookupMethod','tProfile rows','entry_profile_index','profile_position entry modification'),
                      before=c(table_attributes_before$LookupMethod,as.character(profile_n),unname(defs_before['entry_profile_index']),'entry_profile_index'),
                      after=c('RowColExact','10000',new_entry,new_position))
fwrite(changes,paste0(output,'.xml_changes.csv'))
result <- list(status='NATIVE_FIXED_DRAW_CACHE_PREPARED_EQUIVALENCE_PENDING',native_run=FALSE,
 source_model=source,source_sha256=source_sha,source_unchanged=TRUE,
 output_model=normalizePath(output,winslash='/'),output_sha256=sha(output),output_bytes=file.info(output)$size,
 reference_native_manifest=manifest_path,reference_manifest_sha256=sha(manifest_path),
 reference_native_data=native_path,reference_data_sha256=sha(native_path),
 source_profiles=normalizePath(profile_path,winslash='/'),source_profiles_sha256=sha(profile_path),
 reference_runner_sha256=manifest$runner_sha256,
 permitted_run=list(mode='trials',trials=10000,samples=0,seed=20253,threads=4,psa_on=0,
   treeage_version=manifest$treeage_version,profile_n=profile_n,unique_cached_u=length(u)),
 changes=changes,existing_successful_strategies=nrow(prior_checks),
 unchanged=list(all_clinical_state_branches_and_rewards=TRUE,all_other_root_definitions=TRUE,
   all_nonposition_entry_trackers=TRUE,all_tracker_declarations=TRUE,rate_table=TRUE,
   all_distributions=TRUE,all_preferences=TRUE,termination=TRUE,profile_values_original_xml_tokens=TRUE),
 cache_semantics='Exactly the native 10000 first-order draws already used by NoScreen, including repeated source persons. This is a lookup cache for this specific random stream, not a replacement population or risk stratum.',
 unknown_u_guard='tProfile LookupMethod=RowColExact: missing keys produce native table-lookup errors; no interpolation or extrapolation.',
 native_validation_required=c('All seven completed strategies: same native dist_person/profile columns and every outcome column for all10000 trials',
   'Verify every exported dist_person belongs to native_bank and profile_position=floor(U*387931)+1',
   'Reject any different seed/thread/trial count/PSA use before execution; PSA requires a separately verified bank or full source model'),
 official_reference=list(manual='Installed Healthcare2022 manual23.2.2 table lookup: exact existing row; Error mode rejects missing row',
   xml_example='Installed Example Models/Business/Pharma Purchase Model.trex:67 uses RowColExact'),
 created_at=as.character(Sys.time()))
write_json(result,paste0(output,'.manifest.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
cat('Prepared native fixed-draw cache: ',output,'\nSource profiles: ',profile_n,'; cached native U keys: ',length(u),
    '; previously successful strategies with identical ordered profiles: ',nrow(prior_checks),'\nNative equivalence pending.\n',sep='')
