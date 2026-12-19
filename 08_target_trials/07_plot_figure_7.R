#!/usr/bin/env Rscript
if(.Platform$OS.type=='windows')invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
argv<-commandArgs(FALSE)
script<-normalizePath(sub('^--file=','',argv[startsWith(argv,'--file=')][1]),winslash='/')
project<-dirname(dirname(script))
skill<-'C:/Users/USER/.codex/skills/StatsVisual-Skill'
source(file.path(skill,'scripts/setup_r_library.R'))
invisible(rmg_prepare_library(project,skill))
rmg_ensure_packages(c('data.table','ggplot2','patchwork','ragg'),project_dir=project,skill_dir=skill)
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source(file.path(skill,'assets/styles/theme_registry.R'))
z<-readRDS(file.path(project,'data/figure_points_boot1000.rds'))
stopifnot(z$bootstrap_n==1000L,z$N==388858L,nrow(z$bootstrap_counts)==1000L)
a<-copy(z$A);b<-copy(z$B)
roles<-c('CT: LEACH-LCS','CT: Guideline','No CT in year 1')
colors<-setNames(c('#E64B35','#3C5488','#7F7F7F'),roles)
shapes<-setNames(c(16,17,15),roles)
a[,series:=factor(ifelse(action=='No CT in year 1',roles[3],ifelse(trial=='LEACH',roles[1],roles[2])),levels=roles)]
a[,population:=factor(ifelse(trial=='LEACH','LEACH-LCS\n(n = 54,520)','Guideline\n(n = 29,667)'),
 levels=c('LEACH-LCS\n(n = 54,520)','Guideline\n(n = 29,667)'))]
a[,plot_time:=year+ifelse(action=='No CT in year 1',-.065,.065)]
b[,row:=ifelse(policy=='LEACH-LCS',3.05,ifelse(policy=='Guideline',1.80,.55))]
b[,series:=factor(ifelse(policy=='LEACH-LCS',roles[1],ifelse(policy=='Guideline',roles[2],roles[3])),levels=roles)]
inc<-copy(b[policy!='No CT in year 1'])
draw_columns<-c('Guideline'='delta_G_per10000','LEACH-LCS'='delta_L_per10000')
stopifnot(setequal(inc$policy,names(draw_columns)),!anyDuplicated(z$bootstrap_counts$seed))
inc[,bootstrap_se:=vapply(draw_columns[policy],function(column) sd(z$bootstrap_counts[[column]]),numeric(1))]
stopifnot(all(is.finite(inc$bootstrap_se)),all(inc$bootstrap_se>0))
inc[,p_holm:=p.adjust(2*pnorm(-abs(additional_per10000/bootstrap_se)),method='holm')]
inc[,p_label:=ifelse(p_holm<.001,'italic(P) < "0.001"',sprintf('italic(P) == "%.3f"',p_holm))]
v09 <- "--v0.9" %in% commandArgs(trailingOnly = TRUE)
increment_format <- if (v09) '"+%.1f (%.1f to %.1f)," ~ %s' else '"+%.2f (%.2f to %.2f)," ~ %s'
inc[,increment_label:=sprintf(increment_format,additional_per10000,additional_lower95,additional_upper95,p_label)]
brace_offset<-.26
braces<-inc[,{
 position<-seq(0,1,length.out=201)
 end_curve<-function(distance) 1-sqrt(1-pmax(0,1-distance/.13)^2)
 height<-1-end_curve(pmin(position,1-position))+end_curve(abs(position-.5))
 list(x=baseline_per10000+position*(expected_cases_per10000-baseline_per10000),
      y=row+brace_offset+.08*height)
},by=series]
baseline<-unique(b$baseline_per10000)
xmax<-max(40,ceiling((max(b$upper95)+2)/5)*5)
common<-rmg_theme('nature',base_size=8.5)+theme(
 text=element_text(family='Arial',color='#1A1A1A'),panel.grid=element_blank(),panel.border=element_blank(),
 axis.line=element_line(color='#222222',linewidth=.35),axis.ticks=element_line(color='#222222',linewidth=.30),
 axis.text=element_text(size=8,color='#1A1A1A'),axis.title=element_text(size=8.5,face='bold'),
 axis.title.x=element_text(margin=margin(t=7),lineheight=1.15),axis.title.y=element_text(margin=margin(r=7)),
 plot.title=element_text(size=9,face='bold',hjust=0,margin=margin(b=8)),plot.title.position='panel',
 plot.margin=margin(5,5,5,5),legend.title=element_blank(),legend.text=element_text(size=8),
 legend.background=element_blank(),legend.box.background=element_blank(),legend.key=element_blank(),
 legend.key.width=grid::unit(4,'mm'),legend.key.height=grid::unit(4,'mm'),
 legend.spacing.x=grid::unit(2,'mm'),legend.margin=margin(0,0,0,0))
pa<-ggplot(a,aes(plot_time,estimate,color=series,shape=series))+
 geom_errorbar(aes(ymin=lower95,ymax=upper95),width=.07,linewidth=.45,show.legend=FALSE)+
 geom_point(size=1.9,stroke=.35)+facet_wrap(~population,nrow=1)+
 scale_color_manual(values=colors,breaks=roles,drop=FALSE)+scale_shape_manual(values=shapes,breaks=roles,drop=FALSE)+
 scale_x_continuous(breaks=1:2,limits=c(.65,2.35),expand=expansion(mult=0))+
 scale_y_continuous(breaks=seq(0,1.5,.5),limits=c(0,1.8),expand=expansion(mult=0))+
 labs(x='Follow-up time (years)',y='Cumulative incidence (%)',title='A  Cumulative incidence\n    in high-risk populations')+
 common+theme(strip.background=element_blank(),strip.text=element_text(size=8,face='bold',lineheight=1.15,margin=margin(b=7)),
 panel.spacing.x=grid::unit(6,'mm'))
pb<-ggplot()+
 geom_segment(aes(x=baseline,xend=baseline,y=0,yend=max(inc$row)+brace_offset),linewidth=.35,color='#888888',linetype='22')+
 geom_segment(data=inc,aes(x=expected_cases_per10000,xend=expected_cases_per10000,y=0,yend=row+brace_offset),
 linewidth=.3,color='#BBBBBB',linetype='22')+
 geom_errorbar(data=b,aes(xmin=lower95,xmax=upper95,y=row,color=series),
 orientation='y',width=.12,linewidth=.55,show.legend=FALSE)+
 geom_point(data=b,aes(expected_cases_per10000,row,color=series,shape=series),size=2.4,stroke=.4,show.legend=FALSE)+
 geom_path(data=braces,aes(x=x,y=y,color=series,group=series),
 linewidth=.38,alpha=.42,lineend='round',linejoin='round',show.legend=FALSE)+
 geom_label(data=inc,aes(x=baseline_per10000-2.5,y=row+.58,label=increment_label,color=series),
 hjust=0,family='Arial',size=2.8,fill='white',linewidth=0,parse=TRUE,
 label.padding=grid::unit(.05,'lines'),label.r=grid::unit(0,'lines'),show.legend=FALSE)+
 annotate('text',x=0,y=3.94,label='Increase vs no CT (95% CI)',hjust=0,family='Arial',size=2.8,color='#555555')+
 scale_color_manual(values=colors,breaks=roles,drop=FALSE)+scale_shape_manual(values=shapes,breaks=roles,drop=FALSE)+
 scale_x_continuous(breaks=seq(0,xmax,10),limits=c(0,xmax),expand=expansion(mult=0))+
 scale_y_continuous(breaks=c(.55,1.80,3.05),labels=c('No CT in year 1','Guideline','LEACH-LCS'),limits=c(0,4.15),expand=expansion(mult=0))+
 labs(x='Expected incident cases\nper 10,000 participants',y=NULL,title='B  Two-year incident cases\n    in the validation cohort')+
 common+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank(),axis.text.y=element_text(margin=margin(r=5)))
figure<-(pa+pb)+plot_layout(widths=c(1.05,1.12),guides='collect')+
 plot_annotation(theme=theme(plot.margin=margin(5,5,4,5))) & theme(legend.position='bottom')
stopifnot(nrow(a)==8L,nrow(b)==3L,nrow(inc)==2L,!anyNA(b[,.(expected_cases_per10000,lower95,upper95)]),
 all(b$lower95>0),all(b$upper95<xmax),all(a$upper95<1.8),
 !any(vapply(pa$layers,function(x)class(x$geom)[1],'')%in%c('GeomLine','GeomStep','GeomPath','GeomRibbon')))
if(requireNamespace('showtext',quietly=TRUE))showtext::showtext_auto(FALSE)
filename <- if (v09) 'Figure7_v0.9_TTE_700dpi.tiff' else 'Figure6_CCW_2y_incidence_points_CI_P_700dpi.tiff'
target <- file.path(project, 'figures', filename)
ragg::agg_tiff(target,width=183,height=110,units='mm',res=700,compression='lzw',background='white')
print(figure);invisible(dev.off())
