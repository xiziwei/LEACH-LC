#!/usr/bin/env Rscript
# Native TreeAge first-order mean cost-effectiveness plane; no simulation.
# Adapted from StatsVisual-Skill scatter template; explicit user choice: single/general.
# Run only after summarize_stage_results.R has produced formal_complete output.
options(stringsAsFactors=FALSE,width=160)
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
args<-commandArgs(TRUE)
arg_value<-function(k,default){i<-match(k,args);if(is.na(i))return(default);if(i==length(args)||startsWith(args[i+1L],"--"))stop("Missing value: ",k);args[i+1L]}
fa<-grep("^--file=",commandArgs(FALSE),value=TRUE)
script<-normalizePath(sub("^--file=","",fa),winslash="/",mustWork=TRUE)
project_dir<-normalizePath(arg_value("--project",file.path(dirname(script),"..")),winslash="/",mustWork=TRUE)
summary_dir<-normalizePath(arg_value("--summary-dir",file.path(project_dir,"results/stage_firstorder_summary")),winslash="/",mustWork=TRUE)
figure_name<-arg_value("--figure-name","stage_individual_efficiency_frontier")
stopifnot(grepl("^[A-Za-z0-9_-]+$",figure_name))
figures_dir<-file.path(project_dir,"figures")
files<-file.path(summary_dir,c("stage_summary_manifest.json","stage_strategy_summary.csv","stage_efficiency_frontier.csv"))
stopifnot(all(file.exists(files)))
skill_dir<-normalizePath(Sys.getenv("R_MEDICAL_GRAPHICS_SKILL",unset="C:/Users/USER/.codex/skills/StatsVisual-Skill"),winslash="/",mustWork=TRUE)
source(file.path(skill_dir,"scripts/setup_r_library.R"),local=TRUE)
rmg_prepare_library(project_dir,skill_dir)
rmg_ensure_packages(c("data.table","jsonlite","digest","ggplot2","ggpubr","ggrepel","scales","ragg","svglite","magick"),project_dir=project_dir,skill_dir=skill_dir)
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ggplot2))
source(file.path(skill_dir,"assets/styles/theme_registry.R"),local=TRUE)
sha<-function(p)digest::digest(file=p,algo="sha256",serialize=FALSE)
manifest<-jsonlite::fromJSON(files[1],simplifyVector=TRUE)
if(!isTRUE(manifest$formal_complete)||manifest$simulation$individual_trials!=10000||manifest$simulation$samples!=0)stop("Only a complete10000-person first-order summary can produce this formal figure")
for(p in files[-1]){
  rec<-manifest$outputs[manifest$outputs$file==basename(p),]
  stopifnot(nrow(rec)==1L,identical(tolower(sha(p)),tolower(rec$sha256)))
}
d<-fread(files[2]);frontier<-fread(files[3]);lambda<-manifest$simulation$wtp
required<-c("strategy_id","meta_policy_family","risk_threshold5","delta_cost","delta_qaly","delta_nmb","coordinate_group",
  "sample_mean_nmb_maximum","sample_mean_LEACH_nmb_maximum","dominance_status","actual_baseline_eligible_n","sample_baseline_eligible_n")
stopifnot(all(required %in% names(d)),!anyNA(d[,..required]),!anyDuplicated(d$strategy_id),
  all(is.finite(as.matrix(d[,.(delta_cost,delta_qaly,delta_nmb)]))),
  all(frontier$strategy_id %in% d$strategy_id),all(diff(frontier$frontier_order)==1),
  max(abs(d$delta_nmb-(lambda*d$delta_qaly-d$delta_cost)))<1e-7,
  nrow(d)==manifest$simulation$strategies_in_catalog)
ref<-d[strategy_id=="NoScreen"]
stopifnot(nrow(ref)==1L,abs(ref$delta_cost)<1e-10,abs(ref$delta_qaly)<1e-12)
frontier_source<-d[match(frontier$strategy_id,strategy_id)]
stopifnot(max(abs(frontier$delta_cost-frontier_source$delta_cost))<1e-10,
  max(abs(frontier$delta_qaly-frontier_source$delta_qaly))<1e-12)

# User revision 2026-10-26: omit NNS (including the exact-threshold alias)
# and retain only the common ten-round guideline. Rebuild the displayed frontier
# from this subset without modifying the formal full-catalog summary or simulation.
all_strategy_rows<-nrow(d);frontier_all<-copy(frontier)
excluded_ids<-d[meta_policy_family=="NNS" | grepl("NNS",strategy_id) | strategy_id=="Guide_stop75",strategy_id]
stopifnot(setequal(excluded_ids,c("NNS_all","NNS40","NNS55","LEACH_NNS_exact","Guide_stop75")))
d<-d[!strategy_id %in% excluded_ids]
cost_tol<-manifest$QA$cost_tolerance;qaly_tol<-manifest$QA$qaly_tolerance
points<-unique(d[,.(coordinate_group,strategy_id,delta_cost,delta_qaly,delta_nmb)],by="coordinate_group")
points[,strictly_dominated:=FALSE]
for(i in seq_len(nrow(points))) {
  dominated<-points$delta_cost<=points$delta_cost[i]+cost_tol & points$delta_qaly>=points$delta_qaly[i]-qaly_tol &
    (points$delta_cost<points$delta_cost[i]-cost_tol | points$delta_qaly>points$delta_qaly[i]+qaly_tol)
  points[i,strictly_dominated:=any(dominated)]
}
nd<-points[strictly_dominated==FALSE][order(delta_qaly,delta_cost)];hull<-integer()
for(i in seq_len(nrow(nd))) {
  while(length(hull)>=2L) {
    a<-hull[length(hull)-1L];b<-hull[length(hull)]
    dx1<-nd$delta_qaly[b]-nd$delta_qaly[a];dx2<-nd$delta_qaly[i]-nd$delta_qaly[b]
    dc1<-nd$delta_cost[b]-nd$delta_cost[a];dc2<-nd$delta_cost[i]-nd$delta_cost[b]
    cross<-dx1*dc2-dc1*dx2;tol<-cost_tol*(abs(dx1)+abs(dx2))+qaly_tol*(abs(dc1)+abs(dc2))
    if(cross>tol)break
    hull<-head(hull,-1L)
  }
  hull<-c(hull,i)
}
frontier<-copy(nd[hull])
frontier[,`:=`(frontier_order=seq_len(.N),previous_strategy_id=c(NA_character_,head(strategy_id,-1L)),
  incremental_cost=c(NA_real_,diff(delta_cost)),incremental_qaly=c(NA_real_,diff(delta_qaly)))]
frontier[,incremental_ICER:=incremental_cost/incremental_qaly]
frontier_unchanged<-identical(frontier$strategy_id,frontier_all$strategy_id)&&
  max(abs(frontier$delta_cost-frontier_all$delta_cost))<cost_tol&&max(abs(frontier$delta_qaly-frontier_all$delta_qaly))<qaly_tol
stopifnot(all(frontier$strategy_id %in% d$strategy_id),all(diff(frontier$delta_qaly)>qaly_tol),
  all(diff(frontier$incremental_ICER[-1])>=-1e-5),!any(grepl("NNS",d$strategy_id)),
  identical(d[meta_policy_family=="Guideline",strategy_id],"Guide_common10y_85"),
  max(d$delta_nmb)==max(d[sample_mean_nmb_maximum==TRUE,delta_nmb]))
fwrite(frontier,file.path(figures_dir,paste0(figure_name,"_frontier.csv")),bom=TRUE)
fwrite(d[,.(strategy_id,meta_policy_family,risk_threshold5,delta_cost,delta_qaly,delta_nmb)],
  file.path(figures_dir,paste0(figure_name,"_plotted_strategies.csv")),bom=TRUE)
# Each retained strategy stays at its observed coordinate, including coincidences.
d[,visual_group:=fcase(meta_policy_family=="LEACH","LEACH thresholds",
  strategy_id=="Guide_common10y_85","Guideline: 10 rounds",
  strategy_id=="NoScreen","No screening",default=NA_character_)]
stopifnot(!anyNA(d$visual_group))
levels_group<-c("LEACH thresholds","Guideline: 10 rounds","No screening")
d[,visual_group:=factor(visual_group,levels=levels_group)]
palette<-rmg_palette(6,"general")
colors<-setNames(c(palette[1],"#42949E","#272727"),levels_group)
shapes<-setNames(c(16,15,4),levels_group)
colors<-c(colors,"Sample-best NMB"="#B8860B")
shapes<-c(shapes,"Sample-best NMB"=21)
legend_order<-names(colors)
label_for<-function(id){
  j<-match(id,d$strategy_id)
  if(id=="NoScreen")return("No screening")
  if(id=="Guide_common10y_85")return("Guideline: 10 rounds")
  if(id=="AllScreen")return("All screened")
  paste0("LEACH ",formatC(100*d$risk_threshold5[j],format="f",digits=2L),"%")
}
reference_ids<-c("NoScreen","Guide_common10y_85")
label_ids<-unique(c(reference_ids,frontier$strategy_id,manifest$optima$sample_best_representative,manifest$optima$sample_best_LEACH_representative))
label_source<-d[strategy_id %in% label_ids]
label_source[,short_label:=vapply(strategy_id,label_for,character(1))]
labels<-label_source[,.(delta_cost=delta_cost[1],delta_qaly=delta_qaly[1],
  label=paste(unique(short_label),collapse="\n"),strategy_ids=paste(strategy_id,collapse=";")),by=coordinate_group]
# Move annotation anchors only. Every point and frontier vertex stays unchanged.
labels[,`:=`(nudge_x=.0003,nudge_y=-35)]
labels[grepl("LEACH_T00[1234]",strategy_ids),`:=`(nudge_x=-.0007,nudge_y=38)]
labels[grepl("LEACH_T001500",strategy_ids),`:=`(nudge_x=-.0018,nudge_y=48)]
labels[grepl("LEACH_T023000",strategy_ids),`:=`(nudge_x=.0011,nudge_y=-20)]
labels[grepl("LEACH_T039000",strategy_ids),`:=`(nudge_x=.0006,nudge_y=-39)]
labels[grepl("Guide_common10y_85",strategy_ids),`:=`(nudge_x=-.0026,nudge_y=55)]
labels[grepl("NoScreen",strategy_ids),`:=`(nudge_x=-.0002,nudge_y=-35)]
best<-unique(d[sample_mean_nmb_maximum==TRUE,.(delta_cost,delta_qaly)])
best_leach<-unique(d[sample_mean_LEACH_nmb_maximum==TRUE & sample_mean_nmb_maximum==FALSE,.(delta_cost,delta_qaly)])

p<-ggplot(d,aes(x=delta_qaly,y=delta_cost))+
  geom_hline(yintercept=0,color="#BEBEBE",linewidth=.3)+
  geom_vline(xintercept=0,color="#BEBEBE",linewidth=.3)+
  geom_path(data=frontier,aes(x=delta_qaly,y=delta_cost,linetype="Efficiency frontier"),inherit.aes=FALSE,
    color="#272727",linewidth=.65)+
  geom_point(data=d[meta_policy_family=="LEACH"],aes(color=visual_group,shape=visual_group),size=2,alpha=.75)+
  geom_point(data=d[meta_policy_family!="LEACH"],aes(color=visual_group,shape=visual_group),size=3.1,stroke=.8)+
  geom_point(data=best,aes(x=delta_qaly,y=delta_cost,color="Sample-best NMB",shape="Sample-best NMB"),inherit.aes=FALSE,size=5.1,stroke=1.1,fill=NA)+
  ggrepel::geom_text_repel(data=labels,aes(x=delta_qaly,y=delta_cost,label=label),inherit.aes=FALSE,
    family="Arial",size=3.25,color="#272727",seed=20261025,max.overlaps=Inf,
    min.segment.length=0,segment.color="#777777",segment.size=.25,
    nudge_x=labels$nudge_x,nudge_y=labels$nudge_y,
    box.padding=.38,point.padding=.4,force=3,force_pull=.2,max.time=12,max.iter=20000)+
  scale_color_manual(values=colors,limits=legend_order,drop=FALSE,name=NULL)+
  scale_shape_manual(values=shapes,limits=legend_order,drop=FALSE,name=NULL)+
  scale_linetype_manual(values=c("Efficiency frontier"="solid"),name=NULL)+
  scale_x_continuous(labels=scales::label_number(),expand=expansion(mult=c(.10,.14)))+
  scale_y_continuous(labels=scales::label_number(big.mark=","),expand=expansion(mult=c(.12,.16)))+
  labs(x="Incremental QALYs per person",y="Incremental cost (2023 USD per person)")+
  rmg_theme("general",base_size=11,base_family="")+
  theme(text=element_text(family="Arial"),panel.grid=element_blank(),legend.position="top",legend.box="vertical",
    legend.text=element_text(size=9),legend.key.width=grid::unit(.65,"cm"),legend.key.height=grid::unit(.4,"cm"),
    legend.margin=margin(0,0,0,0),legend.box.margin=margin(0,0,0,0),
    legend.spacing=grid::unit(2,"pt"),legend.box.spacing=grid::unit(3,"pt"),
    axis.title=element_text(size=12,face="bold"),axis.text=element_text(size=10),
    plot.background=element_rect(fill="white",color=NA),plot.margin=margin(12,16,12,12))+
  guides(color=guide_legend(nrow=1,byrow=TRUE,order=1),shape=guide_legend(nrow=1,byrow=TRUE,order=1),linetype=guide_legend(order=2))
if(nrow(best_leach))p<-p+geom_point(data=best_leach,aes(x=delta_qaly,y=delta_cost),inherit.aes=FALSE,
  shape=21,size=4.6,stroke=.9,fill=NA,color="#0F4D92")
# English text stays text in SVG/PDF rather than showtext polygon outlines.
if(requireNamespace("showtext",quietly=TRUE))showtext::showtext_auto(FALSE)

# Include the full coordinate range on linear axes; no jitter, broken axes or zoom.
built<-ggplot_build(p);panel<-built$layout$panel_params[[1]]
stopifnot(length(built$layout$panel_params)==1L,
  min(d$delta_qaly)>=panel$x.range[1],max(d$delta_qaly)<=panel$x.range[2],
  min(d$delta_cost)>=panel$y.range[1],max(d$delta_cost)<=panel$y.range[2])
width<-8;height<-6;dpi<-700
source(file.path(skill_dir,"scripts/export_publication_figures.R"),local=TRUE)
export_publication_figures(p,figures_dir,figure_name,width,height,dpi,project_dir,skill_dir)
out<-file.path(figures_dir,paste0(figure_name,c(".pdf",".svg","_700dpi.tiff","_web.png")))
stopifnot(all(file.exists(out)),all(file.info(out)$size>0),file.info(out[4])$size<1024^2)
svg<-paste(readLines(out[2],warn=FALSE,encoding="UTF-8"),collapse="\n")
stopifnot(grepl("<text",svg,fixed=TRUE),!grepl("<image",svg,fixed=TRUE),
  !grepl("NNS|stop at 75",svg),grepl("Guideline: 10 rounds",svg,fixed=TRUE))
ti<-magick::image_info(magick::image_read(out[3]));wi<-magick::image_info(magick::image_read(out[4]))
stopifnot(nrow(ti)==1L,ti$width==width*dpi,ti$height==height*dpi,wi$width>=1200,wi$height>=900)
profile<-list(strategy_rows=nrow(d),full_catalog_rows=all_strategy_rows,excluded_strategy_ids=excluded_ids,
  columns=ncol(d),missing_required_cells=sum(is.na(d[,..required])),
  all_retained_candidate_coordinates_shown=TRUE,coordinate_groups=uniqueN(d$coordinate_group),
  delta_cost_range=range(d$delta_cost),delta_qaly_range=range(d$delta_qaly),
  LEACH_threshold_range=range(d[meta_policy_family=="LEACH",risk_threshold5]),
  frontier_vertices=nrow(frontier),frontier_unchanged_from_full_catalog=frontier_unchanged,
  source_trials=manifest$simulation$individual_trials,
  wtp=lambda,PSA_used=FALSE,field_roles=list(x="discounted QALYs per person relative to NoScreen",y="discounted2023USD per person relative to NoScreen"))
notes<-c("Single efficiency-frontier scatter plot; general style.",
  paste0("Each point is a policy's mean over ",manifest$simulation$individual_trials," native TreeAge first-order individuals."),
  "Blue dots: LEACH threshold grid, including AllScreen; teal square: baseline guideline eligibility with the common10-round/85-year schedule; cross: NoScreen.",
  "NNS policies, the LEACH_NNS_exact alias and the stop-at75 guideline are excluded from both plotted points and the displayed frontier candidate set.",
  "Black line: lower convex mean-cost envelope recomputed among the displayed strategies after removing strict and extended dominance. Coincident policy coordinates remain coincident.",
  paste0("Displayed strategies: ",nrow(d)," of ",all_strategy_rows,". The recomputed frontier is ",if(frontier_unchanged)"unchanged from"else"different from"," the full-catalog frontier."),
  "Labels use the saved representative of tied maxima; complete equivalent and tied strategy IDs remain in the summary tables and manifest.",
  paste0("Gold outline: sample-mean NMB maximum at ",lambda," USD/QALY. Blue outline, when present: best LEACH if it differs from the overall maximum."),
  "The plot displays fixed-parameter sample means. Paired Monte Carlo precision and near-best sets are in the summary tables; these are not PSA uncertainty intervals.",
  "Linear axes include every retained candidate. NoScreen is shown at(0,0), but enters the frontier only if efficient.",
  "Visual review of exported labels, overlapping markers and margins is required before final delivery.")
writeLines(notes,file.path(figures_dir,paste0(figure_name,"_caption.txt")),useBytes=TRUE)
qa<-list(status="scripted_checks_passed_visual_review_pending",style="general",generated_at=format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z"),
  script=list(path=script,sha256=sha(script)),source_summary_manifest=list(path=files[1],sha256=sha(files[1])),
  data_profile=profile,checks=list(complete_native_summary=TRUE,source_hashes_verified=TRUE,single_panel=TRUE,
    full_linear_axes=TRUE,no_point_jitter=TRUE,frontier_coordinates_verified=TRUE,
    frontier_recomputed_for_displayed_set=TRUE,no_NNS_or_stop75_in_svg=TRUE,all_formats_nonempty=TRUE,
    svg_editable_text=TRUE,svg_without_embedded_bitmap=TRUE,tiff_pixels=c(ti$width,ti$height),tiff_requested_dpi=dpi,
    web_under1MB=TRUE,web_pixels=c(wi$width,wi$height),minimum_axis_font_pt=10,visual_review_completed=FALSE),
  outputs=lapply(out,function(z)list(path=z,bytes=file.info(z)$size,sha256=sha(z))))
jsonlite::write_json(qa,file.path(figures_dir,paste0(figure_name,"_QA.json")),pretty=TRUE,auto_unbox=TRUE,digits=NA)
cat("Four figure formats exported; scripted checks passed. Visual review required: ",out[4],"\n",sep="")
