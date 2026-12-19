# Independent numerical comparisons with survival::coxph, and temporal checks.
suppressPackageStartupMessages({library(data.table);library(survival);library(splines);library(Rcpp)})
args<-commandArgs(FALSE);folder<-dirname(normalizePath(sub('^--file=','',args[startsWith(args,'--file=')][1]),winslash='/'))
source(file.path(folder,'ccw_weights.R'));source(file.path(folder,'shared_methods.R'));source(file.path(folder,'fast_methods.R'))
Rcpp::sourceCpp(file.path(folder,'fast_cox.cpp'),cacheDir=file.path(folder,'cpp_cache'))
checks<-list()
check<-function(name,pass,value=NA_real_){checks[[length(checks)+1L]]<<-data.table(check=name,passed=isTRUE(pass),value=value);if(!isTRUE(pass))stop(name)}
set.seed(5194);n<-4000
Z<-matrix(rnorm(n*4),n,4);colnames(Z)<-paste0('z',1:4)
d<-data.table(rid=1:n,end=pmin(rexp(n,1/1100)+1,1826.25),status=sample(0:2,n,TRUE,c(.45,.25,.30)),
  ct_day=ifelse(runif(n)<plogis(-.3+.4*Z[,1]),runif(n,0,365),NA_real_),
  group=factor(sample(c('Neither','Guideline_only','LEACH_only','Both'),n,TRUE),levels=c('Neither','Guideline_only','LEACH_only','Both')))
d[ct_day>end,ct_day:=NA_real_];d[end==1826.25,status:=0L]
d[,`:=`(L=group%in%c('LEACH_only','Both'),G=group%in%c('Guideline_only','Both'))]
d[1:6,`:=`(end=c(730.5,365,182.5,365,500,100),status=c(1L,1L,2L,2L,1L,1L),ct_day=c(0,365,182.5,NA,NA,50))]
freq<-sample(1:4,n,TRUE)
w<-list(lp=.2*Z[,1],time=c(1e-8,90,180,270,365),H=c(.002,.05,.12,.2,.3),p=plogis(-.6+.3*Z[,2]))
cc<-make_intervals(d,w,freq)
check('Day-zero CT removes no-CT clone',!any(cc$rid==1&cc$action==0))
check('Same-day CT and event is CT-first',!any(cc$rid==2&cc$action==0&cc$status==1))
check('Early event before CT retained in CT clone',any(cc$rid==6&cc$action==1&cc$status==1))
check('CT nonadherer censored at grace end',max(cc[rid==5&action==1,stop])==365)
check('CT weights are one before grace end',all(cc[action==1&start<365,w]==freq[cc[action==1&start<365,rid]]))
for(tv in c(FALSE,TRUE))for(cause in 1:2){
  f<-fit_outcome(cc,Z,d,cause,2,time_varying=tv)
  fast<-fit_fast(d,Z,w,freq,cause,2,time_varying=tv)
  err<-max(abs(unname(coef(f))-drop(fast$coefficients)))
  check(paste('Weighted Cox coefficients match R survival',tv,cause),err<1e-6,err)
  bh<-basehaz(f,centered=FALSE);bh$group<-as.integer(factor(sub('^group=','',as.character(bh$strata)),levels=levels(d$group)))
  maximum<-0
  for(g in 1:4){a<-bh[bh$group==g,];b<-data.table(time=fast$time,dh=fast$dh,group=fast$group)[group==g][order(time)]
    h<-step_at(b$time,cumsum(b$dh),a$time);maximum<-max(maximum,abs(h-a$hazard))}
  check(paste('Weighted Breslow baseline matches R survival',tv,cause),maximum<1e-6,maximum)
  # No outcome information after the requested horizon can affect the fit.
  altered<-copy(d);altered[end>730.5,`:=`(end=end+100,status=as.integer((status+1L)%%3L))]
  ff<-fit_fast(altered,Z,w,freq,cause,2,time_varying=tv)
  err<-max(abs(ff$coefficients-fast$coefficients))
  check(paste('Post-horizon outcomes excluded',tv,cause),err<1e-9,err)
}

# Validate fast cumulative incidence against the direct jump-by-jump recursion,
# including different early and late CT coefficients and unequal death hazards.
for(tv in c(FALSE,TRUE)){
  m<-lapply(1:2,function(cause)fit_fast(d,Z,w,freq,cause,2,time_varying=tv));na<-if(tv)2L else 1L
  pred<-predict_fast(m[[1]],m[[2]],Z,d,freq,c(365.25,730.5),tv)
  i<-pred$index;ref0<-ref1<-matrix(0,length(i),2)
  for(g in 1:4){
    gg<-g
    loc<-which(as.integer(d$group[i])==g);if(!length(loc))next;j<-i[loc]
    b1<-data.table(t=m[[1]]$time,h=m[[1]]$dh,g=m[[1]]$group)[g==gg]
    b2<-data.table(t=m[[2]]$time,h=m[[2]]$dh,g=m[[2]]$group)[g==gg]
    tt<-sort(unique(c(b1$t,b2$t,365.25,730.5)));h1<-h2<-numeric(length(tt));h1[match(b1$t,tt)]<-b1$h;h2[match(b2$t,tt)]<-b2$h
    for(a in 0:1){
      rr1<-exp(drop(Z[j,,drop=FALSE]%*%m[[1]]$coefficients[-seq_len(na)]));rr2<-exp(drop(Z[j,,drop=FALSE]%*%m[[2]]$coefficients[-seq_len(na)]))
      S<-rep(1,length(j));F<-numeric(length(j))
      for(k in seq_along(tt)){
        per<-if(tv&&tt[k]>365)2L else 1L
        u1<-h1[k]*rr1*exp(a*m[[1]]$coefficients[per]);u2<-h2[k]*rr2*exp(a*m[[2]]$coefficients[per]);u<-u1+u2
        fac<-numeric(length(j));nz<-u>0;fac[nz]<- -expm1(-u[nz])/u[nz];F<-F+S*fac*u1;S<-S*exp(-u)
        out<-match(tt[k],c(365.25,730.5));if(!is.na(out)){if(a==0)ref0[loc,out]<-F else ref1[loc,out]<-F}
      }
    }
  }
  err<-max(abs(ref0-pred$p0),abs(ref1-pred$p1))
  check(paste('Competing-risk integration matches direct recursion',tv),err<1e-10,err)
}
point<-readRDS(file.path(folder,'point_results.rds'))
for(s in names(point$results)){
  z<-point$results[[s]];p<-z$predictions;check(paste('CIF nondecreasing',s),all(p$p0[,-1,drop=FALSE]-p$p0[,-ncol(p$p0),drop=FALSE]>=-1e-12)&&all(p$p1[,-1,drop=FALSE]-p$p1[,-ncol(p$p1),drop=FALSE]>=-1e-12))
  dd<-readRDS(file.path(folder,'analysis_data.rds'))$data[p$index]
  delta<-p$p1[,ncol(p$p1)]-p$p0[,ncol(p$p0)]
  exclusive<-sum(delta[dd$L&!dd$G])-sum(delta[!dd$L&dd$G])
  err<-abs(exclusive-tail(z$comparison$additional_difference,1))
  check(paste('Overlap cancels exactly',s),err<1e-7,err)
}
fwrite(rbindlist(checks),file.path(folder,'validation_checks.csv'))
cat('Passed',length(checks),'validation checks\n')
