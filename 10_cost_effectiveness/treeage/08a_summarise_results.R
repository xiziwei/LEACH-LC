# Summarize completed native TreeAge individual trials. No state simulation.
# Run only after native results exist; --allow-partial writes diagnostic output.
options(stringsAsFactors=FALSE,width=180)
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(digest))
args<-commandArgs(TRUE)
arg_value<-function(k,default){i<-match(k,args);if(is.na(i))return(default);if(i==length(args)||startsWith(args[i+1L],"--"))stop("Missing value for ",k);args[i+1L]}
fa<-grep("^--file=",commandArgs(FALSE),value=TRUE)
script<-normalizePath(sub("^--file=","",fa),winslash="/",mustWork=TRUE)
project<-normalizePath(file.path(dirname(script),".."),winslash="/",mustWork=TRUE)
input_dir<-normalizePath(arg_value("--input-dir",file.path(project,"results/native_firstorder_10000")),winslash="/",mustWork=TRUE)
partial<-"--allow-partial" %in% args
formal_out<-file.path(project,"results/stage_firstorder_summary")
output_dir<-normalizePath(arg_value("--output-dir",if(partial)file.path(project,"results/stage_diagnostic_summary",basename(input_dir))else formal_out),winslash="/",mustWork=FALSE)
if(partial && identical(output_dir,normalizePath(formal_out,winslash="/",mustWork=FALSE)))stop("Partial data cannot overwrite formal summary directory")
lambda<-as.numeric(arg_value("--lambda","25482"));expected_trials<-as.integer(arg_value("--expected-trials","10000"))
stopifnot(is.finite(lambda),lambda>0,expected_trials>1L)
sha<-function(p)digest::digest(file=p,algo="sha256",serialize=FALSE)
read_json_utf8<-function(p){b<-readBin(p,"raw",n=file.info(p)$size);if(length(b)>=3L&&identical(b[1:3],as.raw(c(239,187,191))))b<-b[-(1:3)];fromJSON(rawToChar(b),simplifyVector=TRUE)}
catalog_path<-arg_value("--catalog",file.path(project,"data/strategy_catalog.csv"))
counts_path<-arg_value("--eligibility-counts",file.path(project,"data/strategy_eligibility_counts.csv"))
catalog_manifest_path<-arg_value("--catalog-manifest",file.path(project,"data/strategy_catalog_manifest.json"))
runner_path<-arg_value("--runner-path",file.path(project,"scripts/treeage_stage_simulation_batch.ps1"))
profiles_path<-file.path(project,"data/individual_profiles.csv")
input_manifest_path<-file.path(project,"data/input_manifest.json")
batch_path<-file.path(input_dir,"batch.manifest.json");means_path<-file.path(input_dir,"batch.means.csv")
batch_initial_sha<-sha(batch_path);means_initial_sha<-sha(means_path)
batch<-read_json_utf8(batch_path);means<-fread(means_path)
native_loaded_verification<-NULL
if(!is.null(batch$verification_helper_path)){
  stopifnot(identical(tolower(sha(batch$verification_helper_path)),tolower(batch$verification_helper_sha256)))
  v<-batch$native_loaded_model_verification
  stopifnot(isTRUE(v$success),identical(tolower(sha(v$path)),tolower(v$sha256)),
    identical(tolower(sha(v$root_path)),tolower(v$root_sha256)))
  vd<-read_json_utf8(v$path);vr<-read_json_utf8(v$root_path)
  stopifnot(isTRUE(vd$success),isTRUE(vr$success),identical(tolower(vd$execution_sha256),tolower(batch$model_sha256)))
  native_loaded_verification<-list(helper_path=batch$verification_helper_path,helper_sha256=batch$verification_helper_sha256,
    loaded_model=v,loaded_model_success=TRUE,root_definitions_success=TRUE)
}
executed_model_verification_path<-arg_value("--model-file",batch$model_path)
executed_catalog_path<-batch$strategies_csv;executed_catalog<-fread(executed_catalog_path)
catalog<-fread(catalog_path);counts<-fread(counts_path);profiles<-fread(profiles_path)
input_manifest<-read_json_utf8(input_manifest_path)
catalog_manifest<-read_json_utf8(catalog_manifest_path)
stopifnot(identical(tolower(sha(catalog_path)),tolower(catalog_manifest$outputs$strategy_catalog$sha256)),
  identical(tolower(sha(counts_path)),tolower(catalog_manifest$outputs$eligibility_counts$sha256)),
  identical(tolower(sha(profiles_path)),tolower(catalog_manifest$inputs$profiles$sha256)),
  identical(tolower(sha(runner_path)),tolower(batch$runner_sha256)))
stopifnot(!anyDuplicated(catalog$strategy_id),!anyDuplicated(means$strategy_id),!anyDuplicated(counts$strategy_id),
  batch$mode=="trials",batch$samples==0L,batch$trials==expected_trials,
  all(means$mode=="trials"),all(means$samples==0L),all(means$trials==expected_trials),
  all(means$strategy_id %in% catalog$strategy_id),identical(tolower(sha(executed_catalog_path)),tolower(batch$strategies_sha256)),
  all(executed_catalog$strategy_id %in% catalog$strategy_id),!anyDuplicated(executed_catalog$strategy_id),
  nrow(profiles)==input_manifest$cohort$N,identical(tolower(sha(executed_model_verification_path)),tolower(batch$model_sha256)))
if(!partial)stopifnot(identical(tolower(sha(catalog_path)),tolower(batch$strategies_sha256)))
profile_record<-input_manifest$output_files[input_manifest$output_files$file=="individual_profiles.csv",]
stopifnot(nrow(profile_record)==1L,identical(tolower(sha(profiles_path)),tolower(profile_record$sha256)))
complete<-isTRUE(batch$success)&&nrow(means)==nrow(catalog)&&setequal(means$strategy_id,catalog$strategy_id)&&
  setequal(unlist(batch$completed_strategy_ids),catalog$strategy_id)
if(!partial && !complete)stop("Formal summary requires successful complete native batch and every catalog strategy")
if(!partial && expected_trials!=10000L)stop("Formal first-order summary requires exactly10000 trials; use diagnostic mode for another size")
ids<-catalog[strategy_id %in% intersect(means$strategy_id,unlist(batch$completed_strategy_ids)),strategy_id]
stopifnot("NoScreen" %in% ids,length(ids)>1L,all(ids %in% counts$strategy_id))
if(!partial && !any(catalog[strategy_id %in% ids,meta_policy_family]=="LEACH"))stop("Formal summary requires LEACH policies")
root_cols<-setdiff(names(catalog),c("strategy_id",grep("^meta_",names(catalog),value=TRUE)))
payoff_map<-c("Cost"="cost_discounted","QALY"="qalys_discounted","LDCT"="ldct",
  "Screen detected"="screen_detected_lc","LC confirmed"="lc_confirmed","LC deaths"="lc_deaths",
  "Competing deaths before LC"="competing_deaths_before_lc","First LDCT"="first_ldct","Life years"="life_years_undiscounted")
raw_names<-names(payoff_map)
# n_dco is the native model's occult-cancer death tracker, not registry DCO status.
derived_names<-c("n_dco","lc_deaths_postdiagnosis")
analysis_names<-c(raw_names,derived_names);metric_names<-c(unname(payoff_map),derived_names)
profile_fields<-c("dist_person","profile_position","profile_row","profile_age0","profile_risk5","profile_guide0",
  "profile_sex","profile_ever_smoker","profile_under50","profile_guide_features")
normal_name<-function(z)tolower(trimws(z))
means_payoff_columns<-match(normal_name(raw_names),normal_name(names(means)))
stopifnot(!anyNA(means_payoff_columns))
setnames(means,names(means)[means_payoff_columns],raw_names)
mcse<-function(z)if(length(z)>1L)sd(z)/sqrt(length(z))else NA_real_
sources<-list();native_means_error<-setNames(rep(0,length(raw_names)),raw_names)
read_strategy<-function(sid){
  mp<-file.path(input_dir,paste0(sid,".manifest.json"));m<-read_json_utf8(mp)
  stopifnot(isTRUE(m$success),m$analysis_status_code==0,m$strategy_id==sid,m$mode=="trials",m$samples==0L,
    m$trials==expected_trials,m$all_data_rows==expected_trials,m$seed==batch$seed,m$threads==batch$threads,
    m$model_sha256==batch$model_sha256,m$runner_sha256==batch$runner_sha256)
  for(pair in list(c("all_data_path","all_data_sha256"),c("summary_path","summary_sha256"),c("rptx_path","rptx_sha256"))){
    stopifnot(file.exists(m[[pair[1]]]),identical(tolower(sha(m[[pair[1]]])),tolower(m[[pair[2]]])))
  }
  if(!is.null(native_loaded_verification)){
    stopifnot(m$verification_helper_sha256==batch$verification_helper_sha256,
      identical(tolower(sha(m$applied_root_definition_audit_path)),tolower(m$applied_root_definition_audit_sha256)),
      isTRUE(read_json_utf8(m$applied_root_definition_audit_path)$success))
  }
  s<-catalog[strategy_id==sid]
  for(nm in root_cols){used<-as.numeric(m$root_variable_overrides[[nm]]);want<-as.numeric(s[[nm]])
    stopifnot(length(used)==1L,is.finite(used),abs(used-want)<=1e-12*max(1,abs(want)))}
  d<-fread(m$all_data_path);needed<-c("Iteration",raw_names,"n_dco",profile_fields)
  j<-match(normal_name(needed),normal_name(names(d)))
  if(anyNA(j))stop("Missing native columns in ",sid,": ",paste(needed[is.na(j)],collapse=", "))
  d<-d[,j,with=FALSE];setnames(d,needed)
  stopifnot(nrow(d)==expected_trials,!anyNA(d),all(vapply(d,is.numeric,logical(1))),all(is.finite(as.matrix(d))),
    uniqueN(d$Iteration)==expected_trials,all(d$Iteration==as.integer(d$Iteration)),identical(as.integer(sort(d$Iteration)),seq_len(expected_trials)),
    all(as.matrix(d[,..raw_names])>=-1e-9))
  setorder(d,Iteration)
  stopifnot(all(abs(d$n_dco-round(d$n_dco))<1e-9),all(d$n_dco>=0 & d$n_dco<=1),
    all(abs(d[["LC deaths"]]-round(d[["LC deaths"]]))<1e-9),all(d[["LC deaths"]]<=1),
    all(d$n_dco<=d[["LC deaths"]]+1e-9))
  d[,lc_deaths_postdiagnosis:=get("LC deaths")-n_dco]
  stopifnot(all(d$lc_deaths_postdiagnosis>=-1e-9),
    max(abs(d[["LC deaths"]]-d$n_dco-d$lc_deaths_postdiagnosis))<1e-9)
  pos<-as.integer(d$profile_position)
  stopifnot(all(d$profile_position==pos),all(pos>=1 & pos<=nrow(profiles)),
    all(d$dist_person>=0 & d$dist_person<=1),all(pos==pmin(nrow(profiles),floor(d$dist_person*nrow(profiles))+1)),
    all(d$profile_row==profiles$row_index[pos]),max(abs(d$profile_age0-profiles$age0[pos]))<1e-9,
    max(abs(d$profile_risk5-profiles$risk5[pos]))<1e-11,
    all(d$profile_guide0==profiles$guide0[pos]),all(d$profile_sex==profiles$sex[pos]),
    all(d$profile_ever_smoker==profiles$ever_smoker[pos]),all(d$profile_guide_features==profiles$guide_features[pos]),
    all(d$profile_under50==as.integer(profiles$age0[pos]<50)))
  eligible<-if(s$strategy_type==0L)rep(FALSE,nrow(d))else if(s$strategy_type==2L)profiles$guide0[pos]==1L else profiles$risk5[pos]>=s$risk_threshold
  eligible<-eligible & profiles$age0[pos]>=s$screen_min_age & profiles$age0[pos]<s$screen_stop_age & s$screen_enabled==1L
  max_rounds<-ifelse(eligible,pmin(s$screen_rounds,pmax(0,ceiling(s$screen_stop_age-profiles$age0[pos]))),0)
  # Current model has complete adherence and starts all sampled profiles alive and undiagnosed.
  stopifnot(all(abs(d[["First LDCT"]]-as.integer(eligible))<1e-9),
    all(abs(d$LDCT-round(d$LDCT))<1e-9),all(d$LDCT<=max_rounds+1e-9))
  avg<-colMeans(as.matrix(d[,..raw_names]));native<-as.numeric(unlist(means[strategy_id==sid,..raw_names],use.names=FALSE))
  error<-abs(avg-native);stopifnot(all(error<=pmax(1e-8,abs(native)*1e-10)))
  native_means_error<<-pmax(native_means_error,error)
  sources[[sid]]<<-list(strategy_id=sid,manifest_path=mp,manifest_sha256=sha(mp),data_path=m$all_data_path,
    data_sha256=m$all_data_sha256,patient_distribution_sha256=m$patient_distribution_sha256,
    outcome_vector_sha256=digest::digest(as.matrix(d[,..analysis_names]),algo="sha256"))
  d
}
reference<-read_strategy("NoScreen");reference_y<-as.matrix(reference[,..analysis_names])
reference_profiles<-as.matrix(reference[,..profile_fields]);n<-nrow(reference);k<-length(ids)
groups<-list(under50=reference$profile_under50==1,at_least50=reference$profile_under50==0)
cost<-qaly<-matrix(NA_real_,n,k,dimnames=list(NULL,ids))
summary_rows<-vector("list",k);group_rows<-list()
for(j in seq_along(ids)){
  sid<-ids[j];d<-if(sid=="NoScreen")reference else read_strategy(sid)
  stopifnot(identical(as.matrix(d[,..profile_fields]),reference_profiles))
  y<-as.matrix(d[,..analysis_names]);dy<-y-reference_y;avg<-colMeans(y);delta<-colMeans(dy)
  row<-data.table(strategy_id=sid,individual_trials=n,wtp=lambda,currency="2023 USD",denominator="all_initial_simulated_individuals")
  row[,sample_baseline_eligible_n:=sum(d[["First LDCT"]])]
  for(a in seq_along(metric_names)){
    nm<-metric_names[a];set(row,j=nm,value=avg[a]);set(row,j=paste0(nm,"_mcse"),value=mcse(y[,a]))
    set(row,j=paste0("delta_",nm),value=delta[a]);set(row,j=paste0("delta_",nm,"_mcse"),value=mcse(dy[,a]))
    set(row,j=paste0(nm,"_per10000"),value=10000*avg[a])
  }
  nb<-lambda*d$QALY-d$Cost;dnb<-lambda*dy[,"QALY"]-dy[,"Cost"]
  row[,`:=`(delta_cost=delta["Cost"],delta_qaly=delta["QALY"],delta_cost_mcse=mcse(dy[,"Cost"]),
    delta_qaly_mcse=mcse(dy[,"QALY"]),nmb=mean(nb),nmb_mcse=mcse(nb),delta_nmb=mean(dnb),delta_nmb_mcse=mcse(dnb),
    delta_cost_qaly_covariance_of_mean=cov(dy[,"Cost"],dy[,"QALY"])/n)]
  for(nm in c("cost","qaly","nmb")){
    set(row,j=paste0("delta_",nm,"_mc95_lower"),value=row[[paste0("delta_",nm)]]-qnorm(.975)*row[[paste0("delta_",nm,"_mcse")]])
    set(row,j=paste0("delta_",nm,"_mc95_upper"),value=row[[paste0("delta_",nm)]]+qnorm(.975)*row[[paste0("delta_",nm,"_mcse")]])
  }
  row[,icer_vs_NoScreen:=ifelse(abs(delta_qaly)>1e-12,delta_cost/delta_qaly,NA_real_)]
  row[,incremental_quadrant_vs_NoScreen:=fifelse(delta_qaly>0,fifelse(delta_cost>0,"more_QALY_more_cost","more_QALY_lower_cost"),
    fifelse(delta_qaly<0,fifelse(delta_cost>0,"less_QALY_more_cost","less_QALY_lower_cost"),"zero_QALY_difference"))]
  all_y<-cbind(y,NMB=nb);all_d<-cbind(dy,NMB=dnb);outcomes<-c(metric_names,"nmb")
  for(g in names(groups)){
    member<-groups[[g]];ng<-sum(member)
    for(a in seq_along(outcomes))for(basis in c("contribution_per_initial_cohort_person","within_baseline_age_group")){
      val<-if(basis=="contribution_per_initial_cohort_person")all_y[,a]*member else all_y[member,a]
      dv<-if(basis=="contribution_per_initial_cohort_person")all_d[,a]*member else all_d[member,a]
      group_rows[[length(group_rows)+1L]]<-data.table(strategy_id=sid,baseline_age_group=g,outcome=outcomes[a],
        denominator_basis=basis,denominator_n=length(val),sample_group_n=ng,total_simulated_n=n,
        actual_source_group_n=if(g=="under50")sum(profiles$age0<50)else sum(profiles$age0>=50),
        mean=if(length(val))mean(val)else NA_real_,mean_mcse=mcse(val),
        delta_vs_NoScreen=if(length(dv))mean(dv)else NA_real_,paired_delta_mcse=mcse(dv),
        scaled_per10000_denominator_people=if(length(val))10000*mean(val)else NA_real_,
        delta_scaled_per10000_denominator_people=if(length(dv))10000*mean(dv)else NA_real_)
    }
  }
  cost[,j]<-d$Cost;qaly[,j]<-d$QALY;summary_rows[[j]]<-row
}
summary<-merge(catalog[strategy_id %in% ids],rbindlist(summary_rows),by="strategy_id",sort=FALSE)[match(ids,strategy_id)]
summary<-merge(summary,counts[,.(strategy_id,actual_cohort_n=cohort_n,actual_baseline_eligible_n=baseline_eligible_n,
  actual_eligible_under50_n=eligible_under50_n,actual_eligible_at_least50_n=eligible_at_least50_n,
  actual_guide_intersection_n=guide_intersection_n)],by="strategy_id",sort=FALSE)[match(ids,strategy_id)]
summary[,risk_threshold5:=risk_threshold]
summary[,actual_nonzero_eligibility_unrepresented_in_sample:=actual_baseline_eligible_n>0 & sample_baseline_eligible_n==0]
group_summary<-rbindlist(group_rows)
stopifnot(max(abs(summary$delta_nmb-(lambda*summary$delta_qaly-summary$delta_cost)))<1e-7)
decomp<-group_summary[denominator_basis=="contribution_per_initial_cohort_person",.(reconstructed=sum(mean),delta_reconstructed=sum(delta_vs_NoScreen)),by=.(strategy_id,outcome)]
group_decomposition_error<-0
for(nm in c(metric_names,"nmb")){
  dd<-decomp[outcome==nm][match(ids,strategy_id)]
  delta_col<-if(nm=="nmb")"delta_nmb"else paste0("delta_",nm)
  group_decomposition_error<-max(group_decomposition_error,max(abs(dd$reconstructed-summary[[nm]])),max(abs(dd$delta_reconstructed-summary[[delta_col]])))
}
stopifnot(group_decomposition_error<1e-7)
death_decomposition_error<-max(abs(summary$lc_deaths-summary$n_dco-summary$lc_deaths_postdiagnosis),
  abs(summary$delta_lc_deaths-summary$delta_n_dco-summary$delta_lc_deaths_postdiagnosis))
death_group_check<-dcast(group_summary[outcome %in% c("lc_deaths",derived_names)],
  strategy_id+baseline_age_group+denominator_basis~outcome,value.var=c("mean","delta_vs_NoScreen"))
for(prefix in c("mean","delta_vs_NoScreen"))death_decomposition_error<-max(death_decomposition_error,
  abs(death_group_check[[paste0(prefix,"_lc_deaths")]]-death_group_check[[paste0(prefix,"_n_dco")]]-
    death_group_check[[paste0(prefix,"_lc_deaths_postdiagnosis")]]),na.rm=TRUE)
stopifnot(death_decomposition_error<1e-9)

cost_tol<-1e-7;qaly_tol<-1e-10;nmb_tol<-cost_tol+lambda*qaly_tol
nmb<-lambda*qaly-cost;max_nmb<-max(summary$nmb)
best_ids<-summary[nmb>=max_nmb-nmb_tol,strategy_id];best_id<-ids[ids %in% best_ids][1L]
leach_max<-if(any(summary$meta_policy_family=="LEACH"))max(summary[meta_policy_family=="LEACH",nmb])else NA_real_
best_leach_ids<-if(is.finite(leach_max))summary[meta_policy_family=="LEACH" & nmb>=leach_max-nmb_tol,strategy_id]else character()
best_leach_id<-if(length(best_leach_ids))ids[ids %in% best_leach_ids][1L]else character()
z_bonf<-qnorm(1-.05/(2*max(1,k*(k-1)/2)))
near<-rbindlist(lapply(ids,function(id){v<-nmb[,best_id]-nmb[,id];data.table(strategy_id=id,
  sample_mean_nmb_maximum=id %in% best_ids,sample_mean_LEACH_nmb_maximum=id %in% best_leach_ids,
  sample_best_representative=best_id,mean_nmb_loss_vs_sample_best=mean(v),paired_mcse_loss_vs_sample_best=mcse(v),
  pointwise_mc95_lower_loss=mean(v)-qnorm(.975)*mcse(v),pointwise_mc95_upper_loss=mean(v)+qnorm(.975)*mcse(v),
  near_best_pointwise95_MC=mean(v)<=qnorm(.975)*mcse(v)+nmb_tol,
  near_best_all_pairs_bonferroni95_MC=mean(v)<=z_bonf*mcse(v)+nmb_tol)}))
summary<-merge(summary,near,by="strategy_id",sort=FALSE)[match(ids,strategy_id)]
summary[,nmb_rank:=frank(-nmb,ties.method="min")]

# Lower convex cost envelope; identical coordinates are retained as equivalent IDs.
coordinate_group<-integer(k);representatives<-integer()
for(i in seq_len(k)){
  match_i<-representatives[abs(summary$cost_discounted[representatives]-summary$cost_discounted[i])<=cost_tol &
    abs(summary$qalys_discounted[representatives]-summary$qalys_discounted[i])<=qaly_tol]
  if(length(match_i))coordinate_group[i]<-coordinate_group[match_i[1L]]else{
    representatives<-c(representatives,i);coordinate_group[i]<-length(representatives)}
}
summary[,coordinate_group:=coordinate_group]
points<-copy(summary[representatives]);points[,`:=`(strictly_dominated=FALSE,dominated_by_strategy_id="")]
for(i in seq_len(nrow(points))){
  dom<-which(points$cost_discounted<=points$cost_discounted[i]+cost_tol & points$qalys_discounted>=points$qalys_discounted[i]-qaly_tol &
    (points$cost_discounted<points$cost_discounted[i]-cost_tol | points$qalys_discounted>points$qalys_discounted[i]+qaly_tol))
  if(length(dom))points[i,`:=`(strictly_dominated=TRUE,dominated_by_strategy_id=points$strategy_id[dom[which.max(points$nmb[dom])]])]
}
nd<-points[strictly_dominated==FALSE][order(qalys_discounted,cost_discounted)];hull<-integer()
for(i in seq_len(nrow(nd))){
  while(length(hull)>=2L){a<-hull[length(hull)-1L];b<-hull[length(hull)]
    dx1<-nd$qalys_discounted[b]-nd$qalys_discounted[a];dx2<-nd$qalys_discounted[i]-nd$qalys_discounted[b]
    dc1<-nd$cost_discounted[b]-nd$cost_discounted[a];dc2<-nd$cost_discounted[i]-nd$cost_discounted[b]
    cross<-dx1*dc2-dc1*dx2;tol<-cost_tol*(abs(dx1)+abs(dx2))+qaly_tol*(abs(dc1)+abs(dc2))
    if(cross>tol)break;hull<-head(hull,-1L)}
  hull<-c(hull,i)
}
frontier<-copy(nd[hull]);points[,dominance_status:=fifelse(strictly_dominated,"strictly_dominated","extended_dominated")]
points[coordinate_group %in% frontier$coordinate_group,dominance_status:="efficient_vertex"]
if(nrow(frontier)>1L)for(i in which(!points$strictly_dominated & !points$coordinate_group %in% frontier$coordinate_group)){
  boundary<-approx(frontier$qalys_discounted,frontier$cost_discounted,xout=points$qalys_discounted[i],ties="ordered")$y
  if(is.finite(boundary)&&abs(points$cost_discounted[i]-boundary)<=cost_tol)points[i,dominance_status:="efficient_collinear"]
}
eq<-summary[,.(equivalent_coordinate_strategy_ids=paste(strategy_id,collapse=";"),equivalent_coordinate_count=.N),by=coordinate_group]
summary<-merge(summary,points[,.(coordinate_group,dominance_status,dominated_by_strategy_id)],by="coordinate_group",sort=FALSE)
summary<-merge(summary,eq,by="coordinate_group",sort=FALSE)[match(ids,strategy_id)]
frontier<-merge(frontier,eq,by="coordinate_group",sort=FALSE)[order(qalys_discounted)]
frontier[,`:=`(frontier_order=seq_len(.N),previous_strategy_id=c(NA_character_,head(strategy_id,-1L)),
  incremental_cost=c(NA_real_,diff(cost_discounted)),incremental_qaly=c(NA_real_,diff(qalys_discounted)))]
frontier[,`:=`(incremental_ICER=incremental_cost/incremental_qaly,incremental_cost_paired_mcse=NA_real_,incremental_qaly_paired_mcse=NA_real_)]
if(nrow(frontier)>1L)for(i in 2:nrow(frontier)){
  a<-frontier$strategy_id[i];b<-frontier$strategy_id[i-1L]
  frontier[i,`:=`(incremental_cost_paired_mcse=mcse(cost[,a]-cost[,b]),incremental_qaly_paired_mcse=mcse(qaly[,a]-qaly[,b]))]
}
stopifnot(any(frontier$nmb>=max_nmb-nmb_tol))
if(nrow(frontier)>1L)stopifnot(all(diff(frontier$qalys_discounted)>qaly_tol),all(diff(frontier$cost_discounted)>-cost_tol),
  all(diff(frontier$incremental_ICER[-1L])>=-1e-5))

reference_ids<-intersect(c("NoScreen","Guide_common10y_85","Guide_stop75","NNS_all","NNS40","NNS55","AllScreen","LEACH_T120000"),ids)
primary_ids<-unique(c(reference_ids,best_ids,best_leach_ids))
primary<-copy(summary[strategy_id %in% primary_ids])
primary[,role:=vapply(strategy_id,function(id)paste(c(if(id %in% reference_ids)"prespecified_reference",if(id %in% best_ids)"sample_best_overall",if(id %in% best_leach_ids)"sample_best_LEACH"),collapse=";"),character(1))]
pairs<-unique(rbindlist(list(CJ(candidate=unique(c(best_id,best_leach_id)),comparator=reference_ids),
  data.table(candidate="Guide_common10y_85",comparator="Guide_stop75"))))
pairs<-pairs[candidate!=comparator & candidate %in% ids & comparator %in% ids]
paired<-rbindlist(lapply(seq_len(nrow(pairs)),function(i){a<-pairs$candidate[i];b<-pairs$comparator[i]
  dc<-cost[,a]-cost[,b];dq<-qaly[,a]-qaly[,b];dn<-lambda*dq-dc
  data.table(candidate=a,comparator=b,wtp=lambda,paired_trials=n,delta_cost=mean(dc),delta_cost_mcse=mcse(dc),
    delta_qaly=mean(dq),delta_qaly_mcse=mcse(dq),delta_nmb=mean(dn),delta_nmb_mcse=mcse(dn),
    delta_nmb_mc95_lower=mean(dn)-qnorm(.975)*mcse(dn),delta_nmb_mc95_upper=mean(dn)+qnorm(.975)*mcse(dn),
    interval_type="First-order paired Monte Carlo precision only; fixed model parameters")
}))
equivalence<-summary[,.(strategy_ids=paste(strategy_id,collapse=";"),strategies=.N,
  distinct_native_outcome_vectors=uniqueN(vapply(strategy_id,function(id)sources[[id]]$outcome_vector_sha256,character(1))),
  max_cost_mean_difference=max(cost_discounted)-min(cost_discounted),max_qaly_mean_difference=max(qalys_discounted)-min(qalys_discounted),
  all_pathwise_outcomes_equal=uniqueN(vapply(strategy_id,function(id)sources[[id]]$outcome_vector_sha256,character(1)))==1L),by=meta_schedule_policy_sha256][strategies>1L]
# Groups use full-source policy schedules. This checks the nine payoffs and two
# death-decomposition measures; the separate native audit checks all trackers.
stopifnot(all(equivalence$all_pathwise_outcomes_equal))
if(!partial)stopifnot(identical(batch_initial_sha,sha(batch_path)),identical(means_initial_sha,sha(means_path)))
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
written<-character()
write_csv<-function(z,name){fwrite(z,file.path(output_dir,name),na="");written<<-c(written,name)}
write_csv(summary,"stage_strategy_summary.csv");write_csv(group_summary,"stage_agegroup_contributions.csv")
write_csv(frontier,"stage_efficiency_frontier.csv");write_csv(primary,"stage_primary_comparison.csv")
write_csv(paired,"stage_pairwise_comparison.csv");write_csv(near,"stage_nmb_precision.csv")
write_csv(equivalence,"stage_equivalent_policy_checks.csv")
status<-if(complete && expected_trials==10000L && !partial)"formal_complete"else"diagnostic_partial_or_nonstandard_trials"
manifest<-list(status=status,formal_complete=status=="formal_complete",generated_at=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),
  script=list(path=script,sha256=sha(script)),input_directory=input_dir,output_directory=output_dir,
  inputs=list(batch_manifest=list(path=batch_path,sha256_at_read=batch_initial_sha),batch_means=list(path=means_path,sha256_at_read=means_initial_sha),
    native_loaded_verification=native_loaded_verification,
    executed_model=list(path=batch$model_path,verification_path=executed_model_verification_path,sha256=batch$model_sha256),executed_runner=list(path=runner_path,sha256=batch$runner_sha256),
    executed_catalog=list(path=executed_catalog_path,sha256=sha(executed_catalog_path)),
    catalog_manifest=list(path=catalog_manifest_path,sha256=sha(catalog_manifest_path)),
    catalog=list(path=catalog_path,sha256=sha(catalog_path)),eligibility_counts=list(path=counts_path,sha256=sha(counts_path)),
    profiles=list(path=profiles_path,sha256=sha(profiles_path))),
  simulation=list(engine=batch$engine,mode=batch$mode,individual_trials=n,samples=0,seed=batch$seed,strategies_summarized=length(ids),
    strategies_in_catalog=nrow(catalog),catalog_complete=complete,wtp=lambda,currency="2023 USD",parameters="fixed; no PSA summarized"),
  sample_age_groups=list(under50=sum(groups$under50),at_least50=sum(groups$at_least50)),
  source_cohort=list(N=nrow(profiles),under50=sum(profiles$age0<50),at_least50=sum(profiles$age0>=50)),
  interpretation=list(denominator="Strategy means use all initial simulated individuals. Actual eligibility counts come independently from all source profiles.",
    group_contributions="contribution_per_initial_cohort_person uses mean(Y*I_group) over the full simulated N and sums to the overall mean. within_baseline_age_group uses only sampled group members; its denominator is shown explicitly.",
    paired_precision="Match Iteration and verify all baseline profile trackers, then sd(Ystrategy-YNoScreen)/sqrt(N). Disease paths may diverge after strategy branches; no claim of identical state paths is made.",
    lung_cancer_death_decomposition="lc_deaths is the existing native total. n_dco is the native occult-state lung-cancer death tracker; lc_deaths_postdiagnosis=lc_deaths-n_dco is derived per person before averaging or paired MCSE. The model n_dco definition is not the observed registry DCO classification.",
    intervals="Normal95% Monte Carlo precision intervals conditional on fixed model parameters, not parameter uncertainty intervals or clinical confidence intervals.",
    selection="Sample-mean NMB maximizers are data-selected. Pointwise near-best flags are descriptive; the all-pairs Bonferroni flag is also provided.",
    frontier="Strong dominance and extended dominance from sampled mean cost/QALY; equivalent numerical coordinates retained. NoScreen is not forced onto the frontier if empirically dominated.",
    ICER="Frontier ICER compares consecutive efficient vertices. ICER vsNoScreen is a raw ratio and must be read with the reported incremental quadrant.",
    equivalence="Equal baseline policy schedules should be economically equivalent. Pathwise equality of native outputs is reported separately; unequal paths are not silently collapsed.",
    sparse_selection="High thresholds can select real cohort members but none of the sampled10000. actual_nonzero_eligibility_unrepresented_in_sample flags this; equal sampled coordinates do not imply equal population policies."),
  optima=list(sample_best_representative=best_id,sample_best_ids=best_ids,sample_best_LEACH_representative=best_leach_id,
    sample_best_LEACH_ids=best_leach_ids,frontier_vertices=nrow(frontier)),
  QA=list(native_profile_columns_verified=TRUE,source_profile_attributes_matched=TRUE,paired_profiles_identical=TRUE,
    uniform_draw_to_profile_position_verified=TRUE,native_loaded_model_and_applied_roots_verified=if(is.null(native_loaded_verification))NA else TRUE,
    first_round_scan_matches_sampled_eligibility=TRUE,maximum_ten_rounds_and_age_stop_verified=TRUE,
    all_source_hashes_verified=TRUE,group_contribution_max_reconstruction_error=group_decomposition_error,
    native_n_dco_integer_and_within_total_verified=TRUE,lung_cancer_death_decomposition_max_error=death_decomposition_error,
    equivalent_policy_selected_outcomes_verified=all(equivalence$all_pathwise_outcomes_equal),
    native_vs_R_mean_max_error=as.list(native_means_error),cost_tolerance=cost_tol,qaly_tolerance=qaly_tol,
    disease_or_economic_simulation_executed_by_this_script=FALSE),
  strategy_sources=sources,outputs=lapply(written,function(nm)list(file=nm,sha256=sha(file.path(output_dir,nm)))))
write_json(manifest,file.path(output_dir,"stage_summary_manifest.json"),pretty=TRUE,auto_unbox=TRUE,null="null",digits=NA)
cat(status,"; strategies=",length(ids),"; N=",n,"; sample best=",best_id,"; outputs=",output_dir,"\n",sep="")
