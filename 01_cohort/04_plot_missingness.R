#!/usr/bin/env Rscript
# Figure Sy at cohort entry and the companion UpSet plot.
# Rebuild with aggregate tables in data/source. No patient records are needed.
# Run from the project root, optional argument specifies its path.
args <- commandArgs(trailingOnly=TRUE)
project_dir <- normalizePath(if(length(args))args[1] else ".",winslash="/",mustWork=TRUE)
data_file <- file.path(project_dir,"data/source/predictors.csv")
prefix <- "LEACH_LC"
style <- "lancet"
if(.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
options(stringsAsFactors=FALSE,scipen=999,digits=15,warn=1)
skill_dir <- Sys.getenv("R_MEDICAL_GRAPHICS_SKILL",unset="C:/Users/USER/.codex/skills/StatsVisual-Skill")
figures_dir <- file.path(project_dir,"figures")
outdata <- file.path(project_dir,"data")
for(f in c(figures_dir,outdata))dir.create(f,recursive=TRUE,showWarnings=FALSE)
pkgs <- c("ggplot2","ragg","systemfonts")
if(!all(vapply(pkgs,requireNamespace,logical(1),quietly=TRUE))){
  source(file.path(skill_dir,"scripts/setup_r_library.R"))
  rmg_ensure_packages(pkgs,project_dir=project_dir,skill_dir=skill_dir)
}
source(file.path(skill_dir,"assets/theme_medical_graphics.R"))
suppressPackageStartupMessages(library(ggplot2))
readagg <- function(fn) read.csv(file.path(dirname(data_file),fn),check.names=FALSE,fileEncoding="UTF-8")
saveagg <- function(z,fn) write.csv(z,file.path(outdata,fn),row.names=FALSE,na="",fileEncoding="UTF-8")
ms <- readagg(basename(data_file))
pat <- readagg("patterns.csv")
ss <- readagg("baseline_SMD.csv")
stopifnot(nrow(ms)==26,nrow(pat)==38,!anyDuplicated(ms$key),sum(pat$n)==520909,
          all(pat$stage=="incomplete_data"),all(abs(pat$pct_stage-100*pat$n/sum(pat$n))<1e-9),
          all(ss$comparison=="incomplete_data"),all(ss$age_anchor=="entry_or_initial_assessment"))
# Decimal points on the baseline in both figures, including ticks, estimates and percentages.
num <- function(z,d=2) formatC(z,format="f",digits=d,decimal.mark=".")
cnt <- function(z) formatC(z,digits=0,format="f",big.mark=",")
pct <- function(z) ifelse(z==0,"0%",ifelse(z<0.01,paste0("<",num(.01),"%"),paste0(num(z),"%")))
np <- function(z,p)paste0(cnt(z)," (",pct(p),")")
pal <- rmg_palette(9,style)
ink <- "#000000"; axis <- "#2A343C"; grey <- "#56636F"
blue <- pal[1]; teal <- pal[4]; red <- pal[7]
paper <- "#FFFFFF"
family <- "Times New Roman"
stopifnot(family %in% systemfonts::system_fonts()$family)
# Construct each figure in a single mm-based coordinate system, with text
# measured in points so that the two TIFFs have consistent row alignment.
W <- 190
sheet <- function(H){
  ggplot()+rmg_theme(style,base_size=10,base_family=family)+
    theme_void(base_family=family)+
    theme(plot.margin=margin(0,0,0,0),plot.background=element_rect(fill=paper,colour=NA),
          panel.background=element_rect(fill=paper,colour=NA),legend.position="none")+
    scale_x_continuous(limits=c(0,W),expand=c(0,0))+
    scale_y_reverse(limits=c(H,0),expand=c(0,0))
}
txt <- function(x,y,label,pt=8,h=0,bold=FALSE,col=ink){
  annotate("text",x=x,y=y,label=label,size=pt*1.055/.pt,family=family,hjust=h,
    fontface=if(bold)"bold" else "plain",lineheight=.96,colour=col)
}
ln <- function(x,x2,y,y2=y,col=axis,w=.25,lt=1){
  annotate("segment",x=x,xend=x2,y=y,yend=y2,linewidth=w,colour=col,linetype=lt,lineend="butt")
}
box <- function(x,x2,y,y2,fill,border=NA,w=.17){
  annotate("rect",xmin=x,xmax=x2,ymin=y,ymax=y2,fill=fill,colour=border,linewidth=w)
}
dot <- function(x,y,colour,size,shape=16,stroke=.18){
  annotate("point",x=x,y=y,colour=colour,fill=colour,size=size,shape=shape,stroke=stroke)
}
writeplot <- function(p,stem,H){
  target <- file.path(figures_dir,paste0(prefix,"_",stem,"_700dpi.tiff"))
  ggsave(target,plot=p,width=W/25.4,height=H/25.4,units="in",
         dpi=700,device=ragg::agg_tiff,compression="lzw")
  stopifnot(file.exists(target),file.size(target)>0)
  message("Exported ",target)
}
# The predictor table is retained as an audit source for the six marginal totals.
f <- ms[ms$section %in% c("eligibility","unavailable"),]
stopifnot(nrow(f)==6,all(f$applicable==520909))
fields <- c("medical","education","physical_activity","BMI","height","packyears")
mem <- t(vapply(strsplit(pat$pattern,"+",fixed=TRUE),function(v)fields %in% v,logical(6)))
colnames(mem) <- fields
stopifnot(all(mem==as.matrix(pat[,fields])),all(colSums(mem*pat$n)==f$missing),all(diff(pat$n)<=0),
  sum(pat$n[mem[,1]&rowSums(mem)>1])==97564)
bx <- c(10.7,28.3,45.9,59.8,71.7,84.8)
# Counts use one zero-based linear axis, with no minimum bar width.
links <- which(rowSums(mem)>1)
x1 <- apply(mem[links,,drop=FALSE],1,function(z) min(bx[z]))
x2 <- apply(mem[links,,drop=FALSE],1,function(z) max(bx[z]))
idx <- which(mem,arr.ind=TRUE)
idle <- which(!mem,arr.ind=TRUE)
draw_patterns <- function() {
  ticks <- seq(0,300000,100000)
  mx <- max(ticks)
  rowgap <- 5.315
  by <- 14.85+(seq_len(nrow(pat))-.5)*rowgap
  lo <- 97
  bw <- 54
  tips <- lo+bw*pat$n/mx
  stopifnot(all(abs((tips-lo)*mx/bw-pat$n)<1e-7),
            all(tips>lo & tips<=lo+bw))
  top <- min(by)-rowgap/2
  bot <- max(by)+rowgap/2
  H <- ceiling(bot+3)
  xt <- lo+bw*ticks/mx
  p <- sheet(H)+dot(4.4,4.4,blue,2.48)+txt(7.5,4.4,"Unavailable",8.7)+
    dot(31.6,4.4,"#C7D1DA",1.94)+txt(34.6,4.4,"Available",8.7)+
    txt(187,4.65,"Participants, n (%)",8.8,1,TRUE)+
    txt(187,10.5,"n=520,909",8.5,1)+
    txt(bx,top-4.45,c("Medical\nrecords","Education","Physical\nactivity","BMI","Height","Pack-\nyears"),8.7,.5,TRUE)+
    txt(lo+bw/2,top-10.2,"Pattern size",9.1,.5,TRUE)+
    txt(xt,top-4.35,cnt(ticks),7.85,.5)+
    ln(2.6,187.5,top,w=.32)+ln(xt,xt,top-2.05,top,w=.24)+
    ln(lo,lo,top,bot,w=.17)+ln(2.6,187.5,bot,w=.29)+
    ln(x1,x2,by[links],col=blue,w=.39)+
    dot(bx[idle[,2]],by[idle[,1]],paper,2.65)+
    dot(bx[idle[,2]],by[idle[,1]],"#C7D1DA",1.7)+
    dot(bx[idx[,2]],by[idx[,1]],blue,2.58)+
    box(lo,tips,by-1.18,by+1.18,"#4284B4")+
    txt(187,by,np(pat$n,pat$pct_stage),8.65,1)
  writeplot(p,"upset_linear",H)
}
if(Sys.getenv("SMD_ONLY")!="1") draw_patterns()

# Love plot. Denominators are retained in the companion table.
lab <- c("@demo"="Age and sex",
 age1="18\u201329 years",age2="30\u201339 years",age3="40\u201349 years",age4="50\u201359 years",
 age5="60\u201369 years",age6="70\u201379 years",age7="\u226580 years",
 male="Male", "@size"="Anthropometry",height="Height, cm",bmi="Body mass index, kg/m\u00b2",
 "@school"="Education",ed1="Less than high school",ed2="High school or equivalent",
 ed3="College or university",ed4="Postgraduate",
 "@smoke"="Smoking status",never="Never",ever="Ever",
 "@pa"="Physical activity",exercise="Regular exercise",act0="Level 0 (none or rare)",act1="Level 1 (low)",
 act2="Level 2 (intermediate)",act3="Level 3 (high)",
 "@med"="Recorded medical history",copd="COPD",mz="Chronic bronchitis",fqz="Emphysema",
 fy="Pneumonia",dm="Diabetes",ca="Personal history of cancer")
ishead <- startsWith(names(lab),"@")
keys <- names(lab)[!ishead]
s <- ss[match(keys,ss$variable),]
stopifnot(nrow(s)==27, nrow(ss)==27,all(keys==s$variable),!anyNA(s$abs_SMD),all(s$abs_SMD<.41),
  all(abs(s$abs_SMD-abs(s$in_mean_or_prop-s$ex_mean_or_prop)/sqrt((s$in_sd^2+s$ex_sd^2)/2))<1e-10),
  all(tail(s$ex_n,6)==135072),
  all(s$ex_n+s$ex_missing==s$ex_applicable),all(s$in_n==s$in_applicable))
arows <- s$variable %in% paste0("age",1:7)
stopifnot(sum(arows)==7,all(s$type[arows]=="binary"),
  sum(s$in_count[arows])==777716,sum(s$ex_count[arows])==520909,
  all(s$ex_n[arows]==520909), all(s$in_count[arows]==c(171044,206930,144523,104644,85462,51477,13636)),
  !any(s$variable %in% c("age","current","former","start","duration","cpd","pack","since")),
  sum(s$in_count[s$variable %in% c("never","ever")])==777716,
  sum(s$ex_count[s$variable %in% c("never","ever")])==520909,
  abs(sum(s$signed_SMD[s$variable %in% c("never","ever")]))<1e-12)
s$display <- unname(lab[keys])
s$included <- ifelse(s$type=="continuous",paste0(num(s$in_mean_or_prop)," (",num(s$in_sd),")"),
                     np(s$in_count,100*s$in_mean_or_prop))
s$excluded <- ifelse(s$type=="continuous",paste0(num(s$ex_mean_or_prop)," (",num(s$ex_sd),")"),
                     np(s$ex_count,100*s$ex_mean_or_prop))
s$estimate <- num(s$abs_SMD,3)
saveagg(data.frame(characteristic=s$display,measure=ifelse(s$type=="continuous","Mean (SD)","n (%)"),
       included_N=s$in_n,included=s$included,excluded_N=s$ex_n,
       excluded_for_incomplete_data=s$excluded,
       absolute_SMD=sprintf("%.3f",s$abs_SMD)),"baseline_comparison.csv")
# Plain white SMD table with bold section labels and no embedded title.
dy <- 6.12
top <- 14.85
yy <- top+dy/2+(seq_along(lab)-1)*dy
yv <- yy[!ishead]
ends <- max(yy)+dy/2
H2 <- ceiling(ends+3)
x <- function(v)116.8+v*138.5
tick <- (0:4)/10
ink <- "#000000"
q <- sheet(H2)+
 txt(3.65,7.9,"Characteristic",9.2,0,TRUE)+
 txt(62.9,4.65,"Included",9.1,.5,TRUE)+txt(62.9,10.5,"n=777,716",8.5,.5)+
 txt(95.3,4.65,"Excluded",9.1,.5,TRUE)+txt(95.3,10.5,"n=520,909",8.5,.5)+
 txt(144.5,4.65,"Absolute SMD",9.1,.5,TRUE)+
 txt(187,7.9,"Value",8.65,1,TRUE)+
 txt(x(tick),10.5,c("0",num(tick[-1],2)),7.85,.5)+
 ln(x(tick),x(tick),12.8,top,w=.24)+ln(2.6,187.5,top,w=.32)+
 ln(x(.10),x(.10),top,ends,col="#5A6371",w=.36,lt="22")+
 txt(3.65,yy[ishead],unname(lab[ishead]),8.7,0,TRUE)+
 txt(3.65,yv,s$display,8.7)+txt(77.4,yv,s$included,8.45,1)+
 txt(109.8,yv,s$excluded,8.45,1)+
 ln(x(0),x(0),top,ends,w=.20)+
 dot(x(s$abs_SMD),yv,blue,2.38)+txt(187,yv,s$estimate,8.65,1)+
 ln(2.6,187.5,ends,w=.29)
if(Sys.getenv("UPSET_ONLY")!="1") writeplot(q,"Figure_Sy_smd_entry_age",H2)
