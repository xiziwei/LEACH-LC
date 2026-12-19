# District-wide illustration for the two-year TTE. Run using Rscript --vanilla.
# Source: Yinzhou District Seventh National Population Census Yearbook, 2020,
# volume 1, table 1-04, pp. 18-21. Single-year counts for ages 18 through 90.
# https://zjjcmspublic.oss-cn-hangzhou-zwynet-d01-a.internet.cloud.zj.gov.cn/jcms_files/jcms1/web3597/site/attach/0/44ab5d5c961143118e69d9b0bceb956d.pdf#page=44
# For each sex and age band, apply the validation cohort's eligibility proportion
# and mean policy risks to the census count. This assumes full first-year adherence
# and transportability within strata. No inference for stage or survival.
# No individual records are exported. Original TTE tables are not modified.
if (.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
Sys.setenv(TZ="Asia/Shanghai",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
suppressPackageStartupMessages({library(data.table); library(survival); library(splines); library(Rcpp)})
script <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])
out <- dirname(normalizePath(script,winslash="/"))
root <- dirname(out)
project <- file.path(root, "TTE_target388858_20261117")
origin <- file.path(root, "TTE_short_followup_common_20261113")
cen <- fread(file.path(out,"census_2020.csv"))
stopifnot(identical(cen$age,18:90),all(cen$total==cen$men+cen$women),
          sum(cen$total)==1337049, sum(cen$men)==675049, sum(cen$women)==662000)
pop <- rbind(cen[,.(age,gender=0L,people=men)],cen[,.(age,gender=1L,people=women)])
manifest <- fread(file.path(project,"input_manifest.csv"))
stopifnot(all(unname(tools::md5sum(manifest$file))==manifest$md5))
# prepare_full_target writes QA tables, so run it in a private temporary directory.
scratch <- tempfile("tte_district_")
dir.create(file.path(scratch,"tables"),recursive=TRUE)
dir.create(file.path(scratch,"R"))
for(f in c("ccw_weights.R","shared_methods.R","fast_methods.R","fast_cox.cpp","prepare_target.R")) {
  stopifnot(file.copy(file.path(project,"R",f),file.path(scratch,"R",f)))
  if(endsWith(f,".R")) source(file.path(scratch,"R",f))
}
loader <- list.files(file.path(project,"cpp_cache"),pattern="^fast_cox[.]cpp[.]R$",recursive=TRUE,full.names=TRUE)
if(length(loader)==1 && file.exists(file.path(dirname(loader),"sourceCpp_2.dll"))) {
  source(loader)
} else {
  Rcpp::sourceCpp(file.path(scratch,"R","fast_cox.cpp"),cacheDir=scratch)
}
setDTthreads(1L)
z <- prepare_full_target(scratch,origin,root)
d <- copy(z$target)
stopifnot(nrow(d)==388858,all(d$gender %in% 0:1),sum(d$gender==0)==180051,
          sum(d$L)==54520,sum(d$G)==29667,all(floor(d$age) %in% 18:90))
mm <- z$point_models$main_2y
route <- copy(d)
route[,L:=TRUE] # request both potential outcomes for every validation participant
pp <- predict_fast(mm[[1]],mm[[2]],z$Ztarget,route,rep(1,nrow(d)),(1:2)*365.25,FALSE)
stopifnot(identical(pp$index,seq_len(nrow(d))))
d[,`:=`(p0=pp$p0[,2],delta=pp$p1[,2]-pp$p0[,2])]
d[,`:=`(policy_g=p0+as.integer(G)*delta,policy_l=p0+as.integer(L)*delta)]
supplied <- fread(file.path(project,"tables","absolute_estimates_1000.csv"))[
  analysis=="main_2y" & year==2 & metric=="expected_cases"]
stopifnot(abs(sum(d$policy_l)-supplied[policy=="LEACH-LCS",estimate])<1e-7,
          abs(sum(d$policy_g)-supplied[policy=="Guideline",estimate])<1e-7,
          abs(sum(d$p0)-supplied[policy=="No CT in year 1",estimate])<1e-7)
summarise <- function(w,label) {
  G <- sum(w*d$G)
  L <- sum(w*d$L)
  YG <- sum(w*d$policy_g)
  YL <- sum(w*d$policy_l)
  data.table(scenario=label,N=sum(w),CT_guideline=G,CT_LEACH=L,net_CT_people=L-G,
             cases_no_first_year_CT=sum(w*d$p0),cases_guideline=YG,cases_LEACH=YL,
             net_diagnoses=YL-YG,net_per_10000=(YL-YG)*1e4/sum(w),
             percent_over_guideline=(YL/YG-1)*100,net_CT_people_per_net_diagnosis=(L-G)/(YL-YG))
}
direct <- function(breaks,label,save=FALSE) {
  bins <- function(a) cut(a,breaks,include.lowest=TRUE,right=FALSE,
                          labels=paste(head(breaks,-1),tail(breaks,-1)-1,sep="-"))
  ctab <- pop[,.(census=sum(people)),by=.(gender,band=bins(age))]
  vtab <- d[,.(validation=.N,elig_g=mean(G),elig_l=mean(L),risk_g=mean(policy_g),risk_l=mean(policy_l)),
              by=.(gender,band=bins(age))]
  tab <- merge(ctab,vtab,by=c("gender","band"),all=TRUE)
  stopifnot(!anyNA(tab),sum(tab$validation)==388858,sum(tab$census)==1337049)
  tab[,`:=`(sex=ifelse(gender==0,"Men","Women"),weight=census/validation,
            net_CT_people=census*(elig_l-elig_g),net_diagnoses=census*(risk_l-risk_g))]
  w <- tab[data.table(gender=d$gender,band=bins(d$age)),on=.(gender,band),weight]
  ans <- summarise(w,label)
  stopifnot(abs(ans$N-1337049)<1e-6,abs(ans$net_CT_people-sum(tab$net_CT_people))<1e-6,
            abs(ans$net_diagnoses-sum(tab$net_diagnoses))<1e-6)
  if(save) fwrite(tab[,!"gender"],file.path(out,"age_sex_projection.csv"))
  ans
}
results <- rbind(summarise(rep(1,nrow(d)),"Validation"),
                 summarise(rep(2,nrow(d)),"Study cohort size, crude scaling"),
                 summarise(rep(sum(cen$total)/nrow(d),nrow(d)),"District, crude scaling"),
                 direct(c(18,seq(25,85,5),91),"District, age and sex, 18-24 to 85-90",TRUE),
                 direct(c(18,seq(25,80,5),91),"District, age and sex, 18-24 to 80-90"),
                 direct(c(18,seq(30,80,10),91),"District, age and sex, Table 1 age bands"))
fwrite(results,file.path(out,"projection_summary.csv"))
print(results)
# Paired percentile limits here apply ONLY to the validation and scaled study cohort.
b <- fread(file.path(project,"tables","bootstrap_absolute_counts_1000.csv"))
stopifnot(nrow(b)==1000)
lim <- quantile((b$delta_L_per10000-b$delta_G_per10000)*777716/1e4,c(0.025,0.975))
print(lim)
