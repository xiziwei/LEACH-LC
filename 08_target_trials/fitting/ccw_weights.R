step_at <- function(time,value,at,left=0) {
  ii<-findInterval(at,time);ans<-rep(left,length(at));ans[ii>0]<-value[ii[ii>0]];ans
}
wsum_index <- function(index,value,n) {
  a<-numeric(n);if(length(index)){s<-rowsum(value,index,reorder=FALSE);a[as.integer(rownames(s))]<-as.numeric(s)};a
}
fit_ipcw <- function(d,X,freq,tie_order='ct_first') {
  v<-apply(X,2,function(x)max(x)-min(x)>1e-12);X<-X[,v,drop=FALSE]
  # Remove deterministic linear aliases within the selected population.
  qrX<-qr(cbind(1,X));keep<-sort(qrX$pivot[seq_len(qrX$rank)]);X<-X[,setdiff(keep,1L)-1L,drop=FALSE]
  event<-!is.na(d$ct_day) & if(tie_order=='ct_first')d$ct_day<=d$end else d$ct_day<d$end
  end<-pmax(pmin(d$end,365,ifelse(event,d$ct_day,Inf)),1e-8)
  # The guideline age restriction can make global spline basis columns aliased.
  # Drop only columns identified as singular by the Cox information matrix.
  repeat {
    f0<-survival::coxph.fit(x=X,y=cbind(end,as.integer(event)),strata=integer(0),offset=rep(0,nrow(d)),init=NULL,
      control=survival::coxph.control(iter.max=50),weights=freq,method='breslow',rownames=as.character(seq_len(nrow(d))))
    aliased<-is.na(f0$coefficients)
    if(!any(aliased))break
    X<-X[,!aliased,drop=FALSE]
    if(!ncol(X))stop('No estimable CT initiation covariates')
  }
  if(any(!is.finite(f0$coefficients))||f0$iter>=50)stop('Invalid CT initiation model; iterations=',f0$iter,'; nonfinite=',paste(colnames(X)[!is.finite(f0$coefficients)],collapse=','))
  lp<-drop(X %*% f0$coefficients);lp<-lp-mean(lp)
  risk<-freq*exp(lp)
  # Weighted Breslow baseline hazard; frequency weights equal participant resampling.
  ord<-order(end);ends<-end[ord];rr<-risk[ord];rs<-rev(cumsum(rev(rr)))
  et<-sort(unique(end[event]));den<-rs[match(et,ends)]
  ev<-wsum_index(match(end[event],et),freq[event],length(et))
  H<-cumsum(ev/den)
  at<-d$end>365;Xa<-cbind(1,X)
  f1<-glm.fit(x=Xa[at,,drop=FALSE],y=as.integer(!is.na(d$ct_day[at])),weights=freq[at],family=binomial(),control=glm.control(maxit=60))
  if(!f1$converged||any(!is.finite(f1$coefficients)))stop('Invalid deadline adherence model')
  p<-plogis(drop(Xa %*% f1$coefficients))
  if(any(p[at & !is.na(d$ct_day)]<=1e-8))stop('Near-zero adherence probability')
  list(lp=lp,time=et,H=H,p=p,X=X,coef0=f0$coefficients,coef1=f1$coefficients)
}
noct_weights <- function(w,t)exp(step_at(w$time,w$H,max(1e-8,min(t,365)))*exp(w$lp))
make_intervals <- function(d,w,freq,steps=12,cap=Inf,tie_order='ct_first',unit=FALSE) {
  ct_censor<-!is.na(d$ct_day)&if(tie_order=='ct_first')d$ct_day<=d$end else d$ct_day<d$end
  end0<-ifelse(ct_censor,d$ct_day,d$end)
  status0<-ifelse(ct_censor,0L,d$status)
  pieces<-list();cuts<-c(seq(0,365,length.out=steps+1),1826.25)
  for(j in seq_len(length(cuts)-1L)) {
    lo<-cuts[j];hi<-cuts[j+1L];i<-which(end0>lo)
    ww<-if(unit)rep(1,nrow(d))else noct_weights(w,lo)
    pieces[[length(pieces)+1L]]<-data.table(rid=d$rid[i],action=0L,start=lo,stop=pmin(end0[i],hi),
      status=ifelse(end0[i]<=hi,status0[i],0L),w=freq[i]*pmin(ww[i],cap))
  }
  pieces[[length(pieces)+1L]]<-data.table(rid=d$rid,action=1L,start=0,stop=pmin(d$end,365),status=ifelse(d$end<=365,d$status,0L),w=freq)
  i<-which(d$end>365&!is.na(d$ct_day))
  pieces[[length(pieces)+1L]]<-data.table(rid=d$rid[i],action=1L,start=365,stop=d$end[i],status=d$status[i],
      w=freq[i]*if(unit)1 else pmin(1/w$p[i],cap))
  q<-rbindlist(pieces);stopifnot(all(q$stop>q$start),all(is.finite(q$w)),all(q$w>0));q
}
