#!/usr/bin/env Rscript
if(.Platform$OS.type=='windows')invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
args<-commandArgs(FALSE)
script<-normalizePath(sub('^--file=','',args[startsWith(args,'--file=')][1]),winslash='/')
project<-dirname(dirname(script));origin<-dirname(project)
skill<-'C:/Users/USER/.codex/skills/StatsVisual-Skill'
source(file.path(skill,'scripts/setup_r_library.R'))
invisible(rmg_prepare_library(project,skill))
rmg_ensure_packages(c('ggplot2','ragg'),project_dir=project,skill_dir=skill)
suppressPackageStartupMessages(library(ggplot2))
input<-file.path(origin,'screening_R0p125_results.rds')
analysis<-readRDS(input)
nns<-subset(analysis$validation_metrics,Scenario=='NNS matched')
curve<-analysis$nns_sensitivity_curve
stopifnot(nrow(nns)==8L,all(nns$N_total==388858L),analysis$metadata$horizon==5,
  analysis$metadata$bootstrap_repeats==1000L,
  all(is.finite(nns$NNS)),all(is.finite(nns$KM_sensitivity)),
  all(is.finite(nns$KM_sensitivity_Bootstrap_Lower_95)),
  all(is.finite(nns$KM_sensitivity_Bootstrap_Upper_95)))
order<-c('LEACH-LC','LLPv3','JPHC','LLPi','PLCOall2014','OWL','LCRS','Guideline')
nns$Model[nns$Model=='Criteria']<-'Guideline'
curve$Model[curve$Model=='Criteria']<-'Guideline'
colours<-setNames(c('#AD002A','#00468B','#42B540','#925E9F','#0099B4','#FDAF91','#1B1919','#555555'),order)
nns$Model<-factor(nns$Model,levels=order)
curve$Model<-factor(curve$Model,levels=order)
nns$Label<-sprintf('%s (%.1f%%)',nns$Model,100*nns$KM_sensitivity)
nns$Shape<-ifelse(nns$Model=='Guideline','Guideline','Model')
nns$Label_hjust<-ifelse(nns$Model%in%c('LLPi','PLCOall2014','OWL'),1,0)
nns$Label_x<-100*nns$Selected_rate+ifelse(nns$Label_hjust==1,-.75,.45)-ifelse(nns$Model=='LLPi',.8,0)
guide<-nns[nns$Model=='Guideline',]
leach<-nns[nns$Model=='LEACH-LC',]
stopifnot(leach$N_selected==54520L,guide$N_selected==29667L)

inset_order<-c('LEACH-LC','LLPv3','JPHC','LCRS','LLPi','PLCOall2014','OWL','Guideline')
inset<-nns[match(inset_order,nns$Model),]
inset$y<-seq(25.8,4.1,length.out=8)
inset$Value<-sprintf('%.1f',inset$NNS)

theme_screen<-theme_classic(base_size=10,base_family='Arial')+
  theme(axis.text=element_text(colour='#222222',size=9),
    axis.title=element_text(size=10.5,face='bold'),
    axis.title.x=element_text(margin=margin(t=7)),axis.title.y=element_text(margin=margin(r=7)),
    axis.line=element_line(linewidth=.4),axis.ticks=element_line(linewidth=.35),
    panel.grid=element_blank(),legend.position='none',
    plot.title=element_blank(),plot.margin=margin(6,9,6,6))

main<-ggplot(nns,aes(100*Selected_rate,100*KM_sensitivity,colour=Model))+
  geom_vline(xintercept=100*guide$Selected_rate,colour='#AAAAAA',linetype='dashed',linewidth=.3)+
  annotate('segment',x=0,xend=100*guide$Selected_rate,y=100*guide$KM_sensitivity,yend=100*guide$KM_sensitivity,
    colour='#AAAAAA',linetype='dashed',linewidth=.3)+
  geom_errorbar(aes(ymin=100*KM_sensitivity_Bootstrap_Lower_95,ymax=100*KM_sensitivity_Bootstrap_Upper_95),
    width=.18,linewidth=.4)+
  geom_point(aes(shape=Shape),size=2.5)+
  geom_point(data=leach,size=3.1)+
  geom_text(aes(x=Label_x,label=Label,hjust=Label_hjust),family='Arial',size=3.1,show.legend=FALSE)+
  annotate('text', x=.3, y=58.2, hjust=0, vjust=1, family='Arial', size=3.05,
    lineheight=1.1, colour='#333333',
    label='Percentages in parentheses indicate\n5-year sensitivity.')+
  annotate('text',x=11.75,y=29.4,label='Model / guideline',hjust=0,family='Arial',fontface='bold',size=3.05)+
  annotate('text',x=17.45,y=29.4,label='NNS in the\nvalidation cohort',hjust=1,family='Arial',fontface='bold',size=3.05,lineheight=1.05)+
  geom_text(data=inset,aes(x=11.75,y=y,label=Model,colour=Model),inherit.aes=FALSE,
    hjust=0,family='Arial',size=3.05)+
  geom_text(data=inset,aes(x=17.45,y=y,label=Value),inherit.aes=FALSE,
    hjust=1,family='Arial',size=3.05,colour='#222222')+
  scale_colour_manual(values=colours)+scale_shape_manual(values=c(Model=16,Guideline=18))+
  scale_x_continuous(limits=c(0,18),breaks=seq(0,15,5),expand=expansion(mult=c(.02,.02)))+
  scale_y_continuous(limits=c(0,60),breaks=seq(0,60,10),expand=expansion(mult=c(.02,.02)))+
  labs(x='Eligible population (%)',y='KM-estimated five-year sensitivity (%)')+theme_screen

xlim<-c(floor(min(curve$NNS,guide$NNS)/10)*10,ceiling(max(curve$NNS,guide$NNS)/10)*10+10)
ymax<-ceiling(max(100*curve$KM_sensitivity,100*nns$KM_sensitivity_Bootstrap_Upper_95)/10)*10
supp<-ggplot(curve,aes(NNS,100*KM_sensitivity,colour=Model,group=Model))+
  annotate('segment',x=guide$NNS,xend=guide$NNS,y=0,yend=100*guide$KM_sensitivity,
    colour='#AAAAAA',linetype='dashed',linewidth=.3)+
  annotate('segment',x=xlim[1],xend=guide$NNS,y=100*guide$KM_sensitivity,yend=100*guide$KM_sensitivity,
    colour='#AAAAAA',linetype='dashed',linewidth=.3)+
  geom_path(data=curve[curve$Model!='LEACH-LC',],linewidth=.6)+
  geom_path(data=curve[curve$Model=='LEACH-LC',],linewidth=.95)+
  geom_point(data=nns[nns$Model!='Guideline',],size=2.2,show.legend=FALSE)+
  geom_point(data=leach,colour=colours[['LEACH-LC']],size=3.1,show.legend=FALSE)+
  geom_text(data=leach,aes(label=sprintf('LEACH-LC\n%.1f%% eligible',100*Selected_rate)),
    hjust=1,vjust=0,nudge_x=-1.3,nudge_y=2.8,family='Arial',size=3.05,
    colour=colours[['LEACH-LC']],show.legend=FALSE)+
  geom_point(data=guide,shape=18,size=2.5,colour=colours[['Guideline']],show.legend=FALSE)+
  geom_text(data=guide,aes(label=sprintf('Guideline\n%.1f%% eligible',100*Selected_rate)),
    hjust=0,nudge_x=1.3,nudge_y=-19,family='Arial',size=3.05,
    colour=colours[['Guideline']],show.legend=FALSE)+
  scale_colour_manual(values=colours,breaks=order[order!='Guideline'])+
  scale_x_continuous(limits=xlim,breaks=scales::breaks_pretty(n=6),expand=expansion(mult=c(.02,.02)))+
  scale_y_continuous(limits=c(0,ymax),breaks=seq(0,ymax,20),expand=expansion(mult=c(.02,.02)))+
  labs(x='Five-year NNS',y='KM-estimated five-year sensitivity (%)')+theme_screen+
  guides(colour=guide_legend(nrow=2,byrow=TRUE))+
  theme(legend.position='bottom',legend.title=element_blank(),legend.text=element_text(size=8.5),
    legend.key.width=grid::unit(8,'mm'),legend.key.height=grid::unit(3.5,'mm'))

stopifnot(is.null(main$labels$title),is.null(supp$labels$title),
  all(100*nns$KM_sensitivity_Bootstrap_Upper_95<60),
  length(unique(inset$Model))==8L)
if(requireNamespace('showtext',quietly=TRUE))showtext::showtext_auto(FALSE)
paths<-file.path(project,'figures',c('Figure5_sensitivity_NNS_inset_700dpi.tiff','Supplement_sensitivity_NNS_curve_700dpi.tiff'))
for(j in seq_along(paths)){
  ragg::agg_tiff(paths[j],width=183,height=145,units='mm',res=700,compression='lzw',background='white')
  print(if(j==1)main else supp);invisible(dev.off())
}
write.csv(nns[,c('Model','N_total','N_selected','Selected_rate','KM_sensitivity',
  'KM_sensitivity_Bootstrap_Lower_95','KM_sensitivity_Bootstrap_Upper_95','NNS')],
  file.path(project,'data/figure5_points_and_NNS.csv'),row.names=FALSE)
write.csv(curve,file.path(project,'data/supplement_curve.csv'),row.names=FALSE)
saveRDS(list(points=nns,curve=curve,inset=inset,source_md5=unname(tools::md5sum(input))),file.path(project,'data/plot_data.rds'))
abbreviations<-'Abbreviations: CI, confidence interval; KM, Kaplan-Meier; NNS, number needed to screen; LEACH-LC, lung cancer risk model based on the locally weighted fusion algorithm with reference cohort; LLPv3, Liverpool Lung Project model, version 3; JPHC, Japan Public Health Center-based prospective study; LCRS, lung cancer risk score; LLPi, Liverpool Lung Project incidence model; PLCOall2014, Prostate, Lung, Colorectal and Ovarian Cancer Screening Trial risk model for ever- and never-smokers (2014); OWL, optimized early warning model for lung cancer risk.'
writeLines(c(
  'Figure 5. Five-year sensitivity and eligible population at reference-derived NNS-matched thresholds.',
  'Points show the eligible proportion and Kaplan-Meier-estimated five-year sensitivity in the validation cohort (N = 388,858); vertical bars indicate 95% confidence intervals from 1,000 paired participant-level bootstrap samples. Labels beside the points give sensitivity estimates. Dashed lines mark the guideline values. The lower-right table gives each model\'s and the guideline\'s validation-cohort number needed to screen (NNS), defined as the reciprocal of the five-year Kaplan-Meier risk among selected participants. Thresholds were selected to match the guideline NNS in the local reference cohort and applied unchanged to validation. Sensitivity was calculated from estimated case counts in selected and unselected participants. Death was treated as censoring.'
),file.path(project,'figure5_caption.txt'))
writeLines(c(
  'Supplementary figure. Five-year sensitivity-NNS relationships in the validation cohort.',
  'Curves show the relationship between Kaplan-Meier-estimated five-year sensitivity and NNS across model thresholds in 388,858 validation participants. Coloured points indicate thresholds selected to match the guideline NNS in the local reference cohort and applied unchanged to validation. The grey diamond marks the guideline, and labels show the proportions selected by LEACH-LC and the guideline. NNS is the reciprocal of the five-year Kaplan-Meier risk among selected participants. Curves are point estimates; death was treated as censoring.'
),file.path(project,'supplement_caption.txt'))
for(caption_file in c('figure5_caption.txt','supplement_caption.txt')){
  path<-file.path(project,caption_file)
  writeLines(c(readLines(path,warn=FALSE),'',abbreviations),path)
}
writeLines(c(
  'Figure plan: main Figure 5 retains former panel A as a standalone dot-whisker plot, with all eight NNS estimates in the lower-right corner. Former panel B is a standalone supplementary figure. No plotted titles or A/B tags.',
  'Original seven-model palette and Arial styling retained; Criteria relabelled Guideline. The main y-axis covers 0-60%; the supplemental curve retains its full 0-90% range.',
  'Data: five-year KM screening eligibility estimates in N=388858, from the completed 1000-sample analysis. Fixed reference-derived thresholds. No analysis or bootstrap was rerun.',
  'Delivery: two 183 x 145 mm, 700 dpi LZW TIFFs. Caption text is supplied separately. Temporary PNGs are used only for visual QA.',
  'Manuscript: cite the standalone main plot as Figure 5. Place the former B panel in the supplementary figures and assign the next available supplement number when assembling the manuscript.',
  paste('Source:',input),paste('Source MD5:',unname(tools::md5sum(input))),
  'Reproduce: Rscript R/plot_screening_single.R'
),file.path(project,'README.txt'))
manifest_files<-c(input,script,paths,file.path(project,c('figure5_caption.txt','supplement_caption.txt')))
write.csv(data.frame(file=manifest_files,md5=unname(tools::md5sum(manifest_files))),
  file.path(project,'manifest.csv'),row.names=FALSE)
cat('Created:\n',paste(paths,collapse='\n'),'\n')
print(inset[,c('Model','Value')],row.names=FALSE)
