# Common prediction framework, two selected-population target trials.
# IPCW weights are fitted once in the common validation cohort; no lookback.
suppressPackageStartupMessages({library(data.table);library(survival);library(splines)})
data.table::setDTthreads(1L)

prepare_shared <- function(source_dir) {
  z <- readRDS(file.path(source_dir,'analysis_data.rds'))
  d <- copy(z$data)
  d[,group:=factor(ifelse(L&G,'Both',ifelse(L,'LEACH_only',ifelse(G,'Guideline_only','Neither'))),
    levels=c('Neither','Guideline_only','LEACH_only','Both'))]
  X <- cbind(z$X[,!colnames(z$X)%in%c('other_L','other_G'),drop=FALSE],
    model.matrix(~group,d)[,-1,drop=FALSE])
  # Prespecified continuous adjustment avoids sparse education factor levels.
  Z <- model.matrix(~age+factor(gender)+factor(smoking_status)+log1p(pack_years)+bmi+edu+copd_history+
    splines::ns(calendar,df=3),d)[,-1,drop=FALSE]
  Z <- scale(Z)
  colnames(Z)<-paste0('z',seq_len(ncol(Z)))
  list(d=d,X=X,Z=unclass(Z),metadata=z[setdiff(names(z),c('data','X'))])
}

fit_outcome <- function(cc,Z,d,cause,horizon,time_varying=FALSE) {
  q<-copy(cc[start<horizon*365.25])
  q[stop>horizon*365.25,`:=`(stop=horizon*365.25,status=0L)]
  q[,event:=as.integer(status==cause)]
  q[,group:=d$group[match(rid,d$rid)]]
  idx<-match(q$rid,d$rid)
  for(j in seq_len(ncol(Z)))set(q,j=colnames(Z)[j],value=Z[idx,j])
  if(time_varying){q[,`:=`(a_early=action*as.integer(start<365),a_late=action*as.integer(start>=365))];act<-c('a_early','a_late')}else act<-'action'
  fm<-as.formula(paste('Surv(start,stop,event)~',paste(c(act,colnames(Z),'strata(group)'),collapse='+')))
  f<-coxph(fm,data=q,weights=w,ties='breslow',robust=FALSE,x=FALSE,y=FALSE,model=FALSE,
    control=coxph.control(iter.max=40))
  if(any(!is.finite(coef(f)))||f$iter>=40)stop('Outcome model failed')
  f
}

cause_components <- function(f,Z,groups) {
  bh<-basehaz(f,centered=FALSE)
  bh$strata<-sub('^group=','',as.character(bh$strata))
  b<-coef(f)
  lp<-drop(Z %*% b[colnames(Z)])
  list(bh=bh,lp=lp,beta=unname(b['action']),coef=b)
}

predict_cif <- function(lc,death,d,times,freq) {
  # Only the selected union is required to standardize the two target trials.
  # Predict once per person and action; reuse in both selected populations.
  ii<-which((d$L|d$G)&freq>0)
  out<-vector('list',2L)
  for(a in 0:1){
    pp<-matrix(0,nrow=length(ii),ncol=length(times));dd<-pp
    for(g in levels(d$group)){
      local<-which(d$group[ii]==g);if(!length(local))next
      j<-ii[local]
      b1<-lc$bh[lc$bh$strata==g,];b2<-death$bh[death$bh$strata==g,]
      b1$dh<-c(b1$hazard[1],diff(b1$hazard));b2$dh<-c(b2$hazard[1],diff(b2$hazard))
      et<-sort(unique(c(b1$time[b1$dh>0],b2$time[b2$dh>0],times)))
      h1<-numeric(length(et));h2<-h1
      h1[match(b1$time,et,nomatch=0L)]<-b1$dh[match(b1$time,et,nomatch=0L)>0]
      h2[match(b2$time,et,nomatch=0L)]<-b2$dh[match(b2$time,et,nomatch=0L)>0]
      rr1<-exp(lc$lp[j]+a*lc$beta);rr2<-exp(death$lp[j]+a*death$beta)
      surv<-rep(1,length(j));cif<-numeric(length(j));dead<-cif
      for(k in seq_along(et)){
        u1<-h1[k]*rr1;u2<-h2[k]*rr2;tot<-u1+u2
        fac<-rep(0,length(j));nz<-tot>0;fac[nz]<-(-expm1(-tot[nz]))/tot[nz]
        cif<-cif+surv*fac*u1;dead<-dead+surv*fac*u2;surv<-surv*exp(-tot)
        tt<-match(et[k],times);if(!is.na(tt)){pp[local,tt]<-cif;dd[local,tt]<-dead}
      }
    }
    stopifnot(all(pp>=0),all(pp+dd<=1+1e-10))
    out[[a+1L]]<-list(lc=pp,death=dd)
  }
  list(index=ii,p0=out[[1]]$lc,p1=out[[2]]$lc,death0=out[[1]]$death,death1=out[[2]]$death)
}

summarize_predictions <- function(pred,d,freq,horizon) {
  ii<-pred$index;nsource<-sum(freq);r<-list();g<-list()
  for(k in seq_len(ncol(pred$p0))){
    p0<-pred$p0[,k];p1<-pred$p1[,k];delta<-p1-p0;ff<-freq[ii]
    for(s in c('Guideline','LEACH')){
      flag<-if(s=='LEACH')d$L[ii]else d$G[ii];n<-sum(ff[flag])
      c0<-sum(ff[flag]*p0[flag]);c1<-sum(ff[flag]*p1[flag])
      r[[length(r)+1L]]<-data.table(horizon=horizon,year=k,trial=s,N=n,risk_CT=c1/n,risk_NoCT=c0/n,
        expected_CT=c1,expected_NoCT=c0,additional=c1-c0,risk_ratio=c1/c0,additional_per1000=1000*(c1-c0)/n)
    }
    dl<-sum(ff*d$L[ii]*delta);dg<-sum(ff*d$G[ii]*delta)
    diff<-sum(ff*(as.integer(d$L[ii])-as.integer(d$G[ii]))*delta)
    stopifnot(abs(diff-(dl-dg))<1e-7)
    g[[length(g)+1L]]<-data.table(horizon=horizon,year=k,additional_LEACH=dl,additional_Guideline=dg,
      additional_difference=diff,additional_ratio=dl/dg,population_RD_per10000=10000*diff/nsource,
      per_selected_ratio=(dl/sum(freq*d$L))/(dg/sum(freq*d$G)))
  }
  list(trials=rbindlist(r),comparison=rbindlist(g))
}
