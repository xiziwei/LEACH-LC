# LEACH-LC. Run from the figure directory with Rscript --vanilla R/analyse_missing_only.R [path_to_validation_code]
# Source RDS files are read only. Only aggregate statistics are written.
options(stringsAsFactors=FALSE, scipen=999, digits=15, warn=1)
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
suppressPackageStartupMessages(library(lubridate))
args <- commandArgs(trailingOnly=TRUE)
out <- file.path(normalizePath(".",winslash="/"),"data","source")
setwd(if(length(args)) args[1] else "../..")
stopifnot(file.exists("data_preparation/baseline.rds"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
export <- function(d,n) write.csv(d,file.path(out,n),row.names=FALSE,na="",fileEncoding="UTF-8")
x <- as.data.frame(readRDS("data_preparation/baseline.rds"))
N <- nrow(x)
stopifnot(N==1362692L, !anyNA(x$idcard), !anyDuplicated(x$idcard))
allrows <- rep(TRUE,N)
num <- function(z) {a <- as.numeric(z);stopifnot(!any(is.na(a)&!is.na(z)));a}
dates <- function(z) {u <- unique(z); as.Date(u)[match(z,u)]}
record <- dates(x$record_time); birth <- dates(x$birthday)
medical <- dates(x$medical_time); died <- dates(x$death_date); lc <- dates(x$lung_ca_date)
# Reconstruct the same dates and filters as data_preparation/filter.R lines 97-156.
timeok <- !is.na(medical) & medical >= as.Date("2000-01-01") &
  medical <= as.Date("2024-12-31") & medical <= (record %m+% years(5))
setup <- pmax(record, medical)
alive <- timeok & (is.na(died) | died > setup)
period <- alive & setup >= as.Date("2010-01-01") & setup <= as.Date("2024-12-31")
eligible <- period & (is.na(lc) | lc > setup)
entryage <- rep(NA_real_,N)
entryage[eligible] <- time_length(interval(birth[eligible],setup[eligible]),"years")
recordage <- num(x$age)
height <- num(x$height); bmi <- num(x$bmi); py <- num(x$packyear)
ss <- x$smoke_status; sex <- x$sex; school <- x$education
rawok <- eligible & complete.cases(entryage,sex,ss,bmi,school,py)
bounds <- unname(quantile(bmi[rawok],c(.01,.99),type=7))
bmiok <- rawok & bmi >= bounds[1] & bmi <= bounds[2]
# Preserve source type for height comparison to reproduce filter.R.
heightok <- bmiok & !is.na(height) & x$height >= 120 & x$height <= 220
# Model input coding, filter.R lines 159-244.
edu <- unname(c("10"=6,"20"=5,"30"=5,"40"=2,"50"=2,"60"=2,"70"=1,"80"=0,"90"=0)[as.character(school)])
smoking <- unname(c("1"=2,"2"=0,"3"=1,"4"=2)[as.character(ss)])
gender <- as.numeric(sex!="1")
former <- smoking==1; current <- smoking==2; ever <- former | current
start <- num(x$smoke_age); quit <- num(x$quit_time_age)
daily <- num(x$daily_smokers); past <- num(x$his_smokers)
cpd <- ifelse(current,daily,ifelse(former,past,0))
freq <- x$exercise_freq; tm <- x$exercise_time
long <- tm %in% c("2","3"); short <- tm %in% "1"
regular <- freq %in% c("1","2","3")
exercise <- ifelse(regular & long,0,ifelse(freq %in% c("4","5","6") | short,1,NA_real_))
activity <- ifelse(freq %in% "4",0,ifelse(freq %in% c("1","2") & long,3,
  ifelse((freq %in% "3" & long) | (freq %in% c("1","2") & short),2,
         ifelse(freq %in% c("5","6") | (freq %in% "3" & short),1,NA_real_))))
inc <- heightok & complete.cases(entryage,gender,smoking,bmi,height,edu,cpd,exercise,activity)
rawmiss <- eligible & !rawok
hmiss <- bmiok & is.na(height)
modelmiss <- heightok & !inc
miss <- rawmiss | hmiss | modelmiss
anthro <- (rawok & !bmiok) | (bmiok & !heightok & !hmiss)
stopifnot(!anyNA(inc),!any(miss & anthro), all(eligible==(inc|miss|anthro)))
stopifnot(all(heightok==(bmiok & !is.na(height) & height>=120 & height<=220)),all(bounds==c(17.01,30.82)))
message("Checking cohort membership and individual fields")
reconstructed <- list(age=entryage,gender=gender,smoking_status=smoking,edu=edu,bmi=bmi,height=height,cpd=cpd,
 exercise=exercise,activity=activity,setup_time=setup,record_time=record,
 year_smoked=ifelse(current,entryage-start,ifelse(former,quit-start,NA_real_)),
 years_quit=ifelse(former,entryage-quit,NA_real_))
histvars <- c("copd","mz","fqz","dm","ca","fy")
fixed <- c(race=3,asian=1,islander=0,american=0,fam_num=0,fam_his=0,relatives_with_lc=0,
           asbestos=0,urban=1,cough_freq=0,inhalation=1)
hist <- setNames(lapply(histvars,function(k){
  dt <- dates(x[[paste0(k,"_time")]])
  as.numeric(!is.na(dt) & dt<=record)
}),histvars)
reconstructed <- c(reconstructed,hist[1:6])
verify <- function(path,n){
  d <- readRDS(path)
  idx <- match(d$idcard,x$idcard)
  stopifnot(length(idx)==n,!anyNA(idx),!anyDuplicated(idx),all(inc[idx]))
  stopifnot(all(names(fixed)%in%names(d)),all(vapply(names(fixed),function(k) all(d[[k]]==fixed[[k]]),logical(1))))
  same <- vapply(names(reconstructed),function(k) isTRUE(all.equal(reconstructed[[k]][idx],d[[k]],check.attributes=FALSE,tolerance=1e-10)),logical(1))
  cat(path,n,"differences:",names(same)[!same],"\n")
  stopifnot(all(same))
  idx
}
included_ids <- verify("data_preparation/data7_new.rds",777716L)
split_ids <- c(verify("leach/train_data_new.rds",388858L), verify("leach/test_data_new.rds",388858L))
stopifnot(sum(inc)==777716L, !anyDuplicated(split_ids),setequal(included_ids,split_ids))
message("All cohort checks passed.")




# Figure 2 uses the allocation in the earlier filter.R under the import
# folder and leach/split.R: check model completeness before height limits.
# Current data_preparation/filter.R combines BMI and height restrictions first.
unclassified <- !complete.cases(gender,smoking,bmi,height,edu,cpd,exercise,activity)
incomplete <- bmiok & unclassified
h_range <- !is.na(height) & (height < 120 | height > 220)
b_range <- !is.na(bmi) & (bmi < bounds[1] | bmi > bounds[2])
h_out <- bmiok & !unclassified & h_range
miss <- rawmiss | incomplete
anymiss <- !complete.cases(recordage,sex,ss,py,school) | unclassified
stopifnot(all(inc==(bmiok & !unclassified & !h_range)),all(!miss | anymiss),
          !any(miss & inc),!any(inc & anymiss),sum(miss)==135072L,
          sum(incomplete & h_range)==41L,sum(h_out)==83L,
          all(eligible==(inc|miss|h_out|(rawok & b_range))),
          all(recordage==floor(as.numeric(record-birth)/365.25)))
no_records <- !timeok
# Report one eligibility exclusion. Date detail is for reconciliation only.
audit_dates <- list(no_linked_date=is.na(medical),
  before_2000=!is.na(medical) & medical < as.Date("2000-01-01"),
  after_2024=!is.na(medical) & medical > as.Date("2024-12-31"),
  within_2000_2024_over_5y=no_records & !is.na(medical) &
    medical >= as.Date("2000-01-01") & medical <= as.Date("2024-12-31"))
date_counts <- vapply(audit_dates,sum,numeric(1))
stopifnot(all(Reduce('+',audit_dates)==as.integer(no_records)),
          all(date_counts==c(241056,59722,4784,80275)),sum(no_records)==385837L,
          !any(no_records & miss),sum(no_records | miss)==520909L)
combined <- no_records | miss
stopifnot(!any(combined & inc),sum(combined & ever)==27127,sum(combined & former)==1188)
pat <- function(stage,g,flags) {
  z <- lapply(flags,function(v)v[g])
  catname <- rep("",sum(g))
  for(k in names(z))catname[z[[k]]] <- paste0(catname[z[[k]]],"+",k)
  tab <- table(substring(catname,2))
  stopifnot(!any(names(tab)==""))
  data.frame(stage=stage,pattern=names(tab),n=as.integer(tab),pct_stage=100*as.integer(tab)/sum(g))
}
stopifnot(!anyNA(entryage[eligible]),!anyNA(sex),!anyNA(smoking),!anyNA(cpd),!anyNA(recordage))
flags <- list(education=is.na(edu),physical_activity=is.na(activity)|is.na(exercise),
              BMI=is.na(bmi),height=is.na(height),packyears=is.na(py))
stopifnot(all(Reduce('|',flags)==anymiss))
flags <- c(list(medical=no_records),flags)
z <- pat("incomplete_data",combined,flags)
z <- z[order(-z$n,z$pattern),]
stopifnot(nrow(z)==38, sum(z$n)==520909)
for(k in names(flags)){
 q <- vapply(strsplit(z$pattern,"+",fixed=TRUE),function(parts) k %in% parts,logical(1))
 stopifnot(sum(z$n[q])==sum(combined & flags[[k]]))
 z[[k]] <- as.integer(q)
}
export(z,"patterns.csv")
# Reproduce validity checks on the fields used by the original SQL.
former_sql <- (former | quit>0) & past>0 & quit>0 & start>0 & start<=quit
current_sql <- (current | start>0) & (quit==0 | is.na(quit)) & daily>0 & start>0 & start<=recordage
never_sql <- !ever & (quit==0 | is.na(quit))
sql_py <- ifelse(former_sql %in% TRUE,past*(quit-start)/20,
  ifelse(current_sql %in% TRUE,daily*(recordage-start)/20,ifelse(never_sql %in% TRUE,0,NA_real_)))
stopifnot(identical(is.na(sql_py),is.na(py)),all(abs(py-sql_py)<1e-8,na.rm=TRUE))
pyreasons <- list(current_with_cessation_age=is.na(py)&current&quit>0,
 former_initiation_zero=is.na(py)&former&start==0,former_cessation_before_start=is.na(py)&former&quit<start)
stopifnot(all(Reduce('+',pyreasons)==is.na(py)))
export(data.frame(issue=names(pyreasons),
 missing_exclusions=sapply(pyreasons,function(z)sum(z&combined)),
 medical_unavailable=sapply(pyreasons,function(z)sum(z&no_records)),
 predictor_exclusions=sapply(pyreasons,function(z)sum(z&miss))),"pack_years.csv")
# Report the 25 predictor concepts in Table S2 plus medical record eligibility.
# Counts represent empty or unclassifiable data except for fields with fixed inputs.
cols <- list()
measure <- function(key,label,section,den=allrows,absent=NULL,fixed_value=NA_character_,mapping=key) {
   n <- sum(combined & den)
   miss_n <- if(is.null(absent))NA_integer_ else sum(combined & den & absent)
   cols[[key]] <<- data.frame(key,label,section,applicable=n,missing=miss_n,
       pct=100*miss_n/n,model_assignment=fixed_value,field=mapping)
}
measure("medical","Medical records","eligibility",absent=no_records,mapping="medical_time, record_time")
measure("edu","Education","unavailable",absent=is.na(edu),mapping="education")
measure("activity","Physical activity","unavailable",absent=flags$physical_activity,mapping="exercise_freq, exercise_time")
measure("bmi","Body mass index","unavailable",absent=is.na(bmi))
measure("height","Height","unavailable",absent=is.na(height))
measure("py","Pack-years not calculable due to inconsistent smoking history","unavailable",absent=is.na(py),mapping="packyear")
measure("age","Age at initial assessment","no_blank",absent=is.na(recordage))
measure("sex","Sex","no_blank",absent=is.na(sex))
measure("smoking","Smoking status","no_blank",absent=is.na(smoking),mapping="smoke_status")
measure("start","Age at smoking initiation","no_blank",ever,is.na(start),mapping="smoke_age")
measure("duration","Smoking duration","no_blank",ever,is.na(start)|(former & is.na(quit)),mapping="year_smoked")
measure("cpd","Cigarettes per day","no_blank",ever,is.na(cpd),mapping="daily_smokers, his_smokers")
measure("since","Years since quitting","no_blank",former,is.na(quit),mapping="years_quit")
for(k in histvars)measure(k,c(copd="COPD",mz="Chronic bronchitis",fqz="Emphysema",dm="Diabetes",ca="Personal history of cancer",fy="Pneumonia")[[k]],
    "medical_history",timeok,is.na(hist[[k]]),mapping=paste0(k,"_time"))
measure("race","Race or ethnicity","fixed",fixed_value="Asian",mapping="race, asian, islander, american")
measure("urban","Residence","fixed",fixed_value="Urban")
measure("family_lc","Family history of lung cancer","fixed",fixed_value="No",mapping="fam_num, fam_his, relatives_with_lc")
measure("family_ca","Cancer in two or more first-degree relatives","fixed",fixed_value="No",mapping="fam_num (LCRS threshold)")
measure("asbestos","Occupational asbestos exposure","fixed",fixed_value="No")
measure("cough_freq","Frequent cough","fixed",fixed_value="No")
measure("inhalation","Inhalation of cigarette smoke","fixed",ever,fixed_value="Yes in ever-smokers")
a <- do.call(rbind,cols)
stopifnot(nrow(a)==26,!anyDuplicated(a$key),all(a$missing[1:6]==c(385837,204500,59320,20189,9282,561)),
  all(a$missing[7:19]==0),all(is.na(a$missing[20:26])))
export(a,"predictors.csv")
export(data.frame(input=names(fixed),code=unname(fixed)),"fixed_codes.csv")
export(data.frame(measure=c("medical_records_only","records_and_predictors","predictors_only",
                         "physical_activity_binary_unclassifiable","physical_activity_four_levels_unclassifiable",
                         "age_at_entry_applicable","nonstandard_sex"),
  n=c(sum(no_records&!anymiss),sum(no_records&anymiss),sum(miss),sum(combined & is.na(exercise)),
  sum(combined & is.na(activity)),sum(combined&eligible),sum(combined & !sex %in% c("1","2")))),"checks.csv")
# Figure Sy. Use Table 1 calendar age and its entry rule when available.
stopifnot(all(setup[inc|miss] == pmax(record[inc|miss],medical[inc|miss])),
          all(!is.na(entryage[inc|miss])), all(is.na(entryage[no_records])))
index_age <- entryage
# No qualifying encounter: retain the initial assessment as a proxy date
# for this comparison only. This does not assign an entry date or eligibility.
index_age[no_records] <- time_length(interval(birth[no_records],record[no_records]),"years")
stopifnot(sum(!is.na(index_age[combined]))==520909L)
# Reconcile all seven included age categories against the manuscript source.
table1 <- read.csv("data_split/table1_20260924_setup/output/Table1.csv",fileEncoding="UTF-8",check.names=FALSE)
t1 <- as.numeric(gsub(",","",sub(" .*","",table1[4:10,2])))
stopifnot(all(t1==c(171044L,206930L,144523L,104644L,85462L,51477L,13636L)))
compare <- function(g,tag,with_history=TRUE){
  stopifnot(!any(g & inc),!anyNA(g),all(g==combined))
  age <- index_age
  rows <- list()
  summarise <- function(v,ix,binary){
    z <- as.numeric(v[ix]); a <- z[!is.na(z)]
    stopifnot(all(is.finite(a)),length(a)>1, !binary || all(a %in% 0:1))
    m <- mean(a)
    qs <- if(binary) rep(NA_real_,3) else unname(quantile(a,c(.25,.5,.75),type=7))
    c(applicable=length(z),n=length(a),missing=length(z)-length(a),
      count=if(binary)sum(a) else NA_real_,mean_or_prop=m,sd=if(binary)sqrt(m*(1-m)) else sd(a),
      q1=qs[1],median=qs[2],q3=qs[3])
  }
  add <- function(k,label,v,binary=TRUE,domain=allrows){
    a <- summarise(v,inc & domain,binary)
    b <- summarise(v,g & domain,binary)
    d <- a["mean_or_prop"]-b["mean_or_prop"]
    pooled <- sqrt((a["sd"]^2+b["sd"]^2)/2)
    smd <- if(pooled>0)d/pooled else if(d==0)0 else NA_real_
    names(a) <- paste0("in_",names(a)); names(b) <- paste0("ex_",names(b))
    rows[[k]] <<- data.frame(comparison=tag,age_anchor="entry_or_initial_assessment",
                             variable=k,label=label,type=if(binary)"binary" else "continuous",
                             as.list(a),as.list(b),signed_SMD=as.numeric(smd),abs_SMD=abs(as.numeric(smd)))
  }
  ag <- cut(age,breaks=c(18,30,40,50,60,70,80,Inf),right=FALSE,labels=FALSE)
  stopifnot(!anyNA(ag[inc|g]),sum(!is.na(ag[g]))==520909L,all(tabulate(ag[inc],7)==t1))
  for(i in seq_len(7))add(paste0("age",i),c("18-29","30-39","40-49","50-59","60-69","70-79","80+")[i],ag==i)
  add("male","Male",gender==0)
  add("height","Height, cm",height,FALSE)
  add("bmi","BMI, kg/m2",bmi,FALSE)
  add("ed1","Less than high school",edu<=1)
  add("ed2","High school or equivalent",edu==2)
  add("ed3","College or university",edu==5)
  add("ed4","Postgraduate",edu==6)
  add("never","Never smoked",smoking==0)
  add("ever","Ever smoked",ever)
  add("exercise","Exercise >=3 times per week for >=30 min per session",exercise==0)
  for(i in 0:3)add(paste0("act",i),paste("Physical activity level",i),activity==i)
  diagnoses <- c("COPD","Chronic bronchitis","Emphysema","Diabetes mellitus","Cancer history",
                 "Pneumonia")
  # A coded zero cannot substitute for a medical history when records are unavailable.
  if(with_history)for(i in seq_along(histvars))
    add(histvars[i],diagnoses[i],replace(hist[[i]],no_records,NA_real_))
  tab <- do.call(rbind,rows)
  expected <- c(male=360498,never=702963,ever=74753)
  if(with_history)expected <- c(expected,copd=11284,mz=37128,fqz=7401,dm=57648,ca=15406)
  stopifnot(all(tab$in_count[match(names(expected),tab$variable)]==expected),
            with_history || !any(tab$variable %in% histvars),
            sum(tab$in_count[tab$variable %in% paste0("ed",1:4)])==sum(inc),
            sum(tab$ex_count[tab$variable %in% paste0("ed",1:4)])==sum(g & !is.na(edu)),
            !anyNA(tab$abs_SMD))
  agrows <- tab$variable %in% paste0("age",1:7)
  stopifnot(nrow(tab)==27,sum(tab$in_count[agrows])==sum(inc),sum(tab$ex_count[agrows])==520909L,
            all(tab$in_count[agrows]==t1),all(tab$ex_n[agrows]==520909L),
            all(tab$ex_count[match(c("never","ever"),tab$variable)]==c(493782,27127)))
  audit <- data.frame(age_band=tab$label[agrows],Table1=t1,Figure_Sy=tab$in_count[agrows],
    excluded_at_entry=tabulate(ag[miss],7),excluded_proxy=tabulate(ag[no_records],7),
    excluded_in_Figure_Sy=tab$ex_count[agrows],excluded_denominator=tab$ex_n[agrows],
    absolute_SMD=tab$abs_SMD[agrows])
  stopifnot(all(audit$excluded_at_entry+audit$excluded_proxy==audit$excluded_in_Figure_Sy),
            sum(audit$excluded_at_entry)==135072L, sum(audit$excluded_proxy)==385837L)
  print(audit)
  export(audit,"age_audit.csv")
  export(tab,"baseline_SMD.csv")
}
compare(combined,"incomplete_data")
message("Verified Table S2 inputs, the final cohort and the single comparison with 520,909 exclusions.")
