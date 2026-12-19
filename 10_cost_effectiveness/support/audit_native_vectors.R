# Read-only comparison of two native first-order result sets. No health simulation.
# Rscript audit_native_vectors.R --left=DIR --right=DIR --output=NEW_DIR
# Optional --ids=NoScreen,Guide_common10y_85 and --report-only (exit0 even if unequal).
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(digest)})
args<-commandArgs(trailingOnly=TRUE)
arg<-function(n,d=NULL){x<-args[startsWith(args,paste0('--',n,'='))];if(length(x)>1L)stop('Repeated argument');if(length(x))substring(x,nchar(n)+4L)else d}
left<-normalizePath(arg('left'),winslash='/',mustWork=TRUE)
right<-normalizePath(arg('right'),winslash='/',mustWork=TRUE)
out<-arg('output');stopifnot(!is.null(out),!dir.exists(out),!file.exists(out))
sha<-function(p)digest(p,file=TRUE,algo='sha256',serialize=FALSE)
readj<-function(p){s<-paste(readLines(p,warn=FALSE,encoding='UTF-8'),collapse='\n');fromJSON(sub('^\ufeff','',s))}
lm<-readj(file.path(left,'batch.manifest.json'));rm<-readj(file.path(right,'batch.manifest.json'))
stopifnot(isTRUE(lm$success),isTRUE(rm$success),lm$mode=='trials',rm$mode=='trials',lm$trials==rm$trials)
ids<-arg('ids')
if(is.null(ids)){
 stopifnot(setequal(lm$completed_strategy_ids,rm$completed_strategy_ids));ids<-unlist(lm$completed_strategy_ids)
}else ids<-strsplit(ids,',',fixed=TRUE)[[1]]
stopifnot(length(ids)>0L,!anyDuplicated(ids),all(ids%in%lm$completed_strategy_ids),all(ids%in%rm$completed_strategy_ids))
profile<-tolower(c('dist_person','profile_position','profile_row','profile_age0','profile_risk5','profile_guide0','profile_sex','profile_ever_smoker','profile_under50','profile_guide_features'))
all_rows<-list();strategy_rows<-list();source_rows<-list()
for(id in ids){
 a_meta_path<-file.path(left,paste0(id,'.manifest.json'));b_meta_path<-file.path(right,paste0(id,'.manifest.json'))
 am<-readj(a_meta_path);bm<-readj(b_meta_path)
 stopifnot(isTRUE(am$success),isTRUE(bm$success),am$mode=='trials',bm$mode=='trials',am$trials==bm$trials,
   tolower(sha(am$all_data_path))==tolower(am$all_data_sha256),tolower(sha(bm$all_data_path))==tolower(bm$all_data_sha256))
 a<-fread(am$all_data_path);b<-fread(bm$all_data_path)
 setnames(a,tolower(names(a)));setnames(b,tolower(names(b)))
 stopifnot(!anyDuplicated(names(a)),!anyDuplicated(names(b)),setequal(names(a),names(b)),
           nrow(a)==am$trials,nrow(b)==bm$trials,identical(a$iteration,b$iteration),
           identical(as.integer(a$iteration),seq_len(nrow(a))),all(profile%in%names(a)),all(c('cost','qaly')%in%names(a)))
 rows<-rbindlist(lapply(setdiff(names(a),'iteration'),function(n){
  x<-a[[n]];y<-b[[n]];numeric<-is.numeric(x)&&is.numeric(y)
  if(numeric){
   stopifnot(all(is.finite(x)),all(is.finite(y)))
   absolute<-abs(x-y);scaled<-absolute/pmax(1,abs(x),abs(y))
   data.table(strategy_id=id,column=n,type='numeric',profile_input=n%in%profile,
     n_exactly_unequal=sum(x!=y),max_abs_difference=max(absolute),max_scaled_difference=max(scaled),
     within_numerical_tolerance=all(scaled<=1e-10),mean_left=mean(x),mean_right=mean(y))
  }else{
   same<-(is.na(x)&is.na(y))|(!is.na(x)&!is.na(y)&as.character(x)==as.character(y))
   data.table(strategy_id=id,column=n,type='text',profile_input=n%in%profile,
     n_exactly_unequal=sum(!same),max_abs_difference=NA_real_,max_scaled_difference=NA_real_,
     within_numerical_tolerance=all(same),mean_left=NA_real_,mean_right=NA_real_)
  }
 }))
 all_rows[[id]]<-rows
 strategy_rows[[id]]<-data.table(strategy_id=id,trials=nrow(a),left_threads=am$threads,right_threads=bm$threads,
   left_seed=am$seed,right_seed=bm$seed,profile_inputs_exact=all(rows[profile_input==TRUE,n_exactly_unequal]==0L),
   profile_inputs_within_tolerance=all(rows[profile_input==TRUE,within_numerical_tolerance]),
   all_native_vectors_exact=all(rows$n_exactly_unequal==0L),all_native_vectors_within_tolerance=all(rows$within_numerical_tolerance),
   cost_max_abs_difference=rows[column=='cost',max_abs_difference],qaly_max_abs_difference=rows[column=='qaly',max_abs_difference])
 source_rows[[id]]<-list(strategy_id=id,left_manifest=a_meta_path,left_manifest_sha256=sha(a_meta_path),
   right_manifest=b_meta_path,right_manifest_sha256=sha(b_meta_path),left_data_sha256=am$all_data_sha256,right_data_sha256=bm$all_data_sha256)
}
details<-rbindlist(all_rows);strategies<-rbindlist(strategy_rows)
pass<-all(strategies$profile_inputs_exact)&all(strategies$all_native_vectors_within_tolerance)
dir.create(out,recursive=TRUE)
fwrite(details,file.path(out,'per_column_vector_comparison.csv'));fwrite(strategies,file.path(out,'strategy_vector_comparison.csv'))
report<-list(status=if(pass)'PROFILE_EXACT_AND_NATIVE_VECTOR_EQUALITY_PASS'else'VECTOR_EQUALITY_NOT_ESTABLISHED',
  equivalence_pass=pass,left=left,right=right,trials=lm$trials,strategy_ids=ids,
  same_seed=identical(lm$seed,rm$seed),same_threads=identical(lm$threads,rm$threads),
  left_model_sha256=lm$model_sha256,right_model_sha256=rm$model_sha256,
  profiles_exact=all(strategies$profile_inputs_exact),all_vectors_exact=all(strategies$all_native_vectors_exact),
  all_vectors_within_tolerance=all(strategies$all_native_vectors_within_tolerance),scaled_tolerance=1e-10,
  interpretation='Failure is a diagnostic result, not proof of a mathematical error. Different native streams can change per-person outcomes. If exact matching fails, perform separate fixed-profile native cohort equivalence tests and reverify cross-policy person pairing under the selected production configuration.',
  sources=source_rows,native_execution=FALSE,created_at=as.character(Sys.time()))
write_json(report,file.path(out,'vector_comparison_manifest.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
print(strategies)
if(!pass&&!('--report-only'%in%args))quit(save='no',status=2L)
