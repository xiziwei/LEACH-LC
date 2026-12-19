fit_fast <- function(d,Z,w,freq,cause,horizon,initial=numeric(),time_varying=FALSE,cap=Inf) {
  w0<-sapply(c(seq(0,365,length.out=13)[1:12],365),function(t)pmin(noct_weights(w,t),cap))
  w1<-pmin(1/w$p,cap)
  ccw_cox_cpp(Z,d$end,as.integer(d$status),d$ct_day,as.integer(d$group),w0,w1,freq,
    cause,horizon*365.25,initial,time_varying)
}

predict_fast <- function(m1,m2,Z,d,freq,times,time_varying=FALSE) {
  na<-if(time_varying)2L else 1L
  i<-which((d$L|d$G)&freq>0)
  rr1<-exp(drop(Z[i,,drop=FALSE]%*%m1$coefficients[-seq_len(na)]))
  rr2<-exp(drop(Z[i,,drop=FALSE]%*%m2$coefficients[-seq_len(na)]))
  grids<-lapply(1:4,function(g){
    b1<-data.table(time=m1$time,dh=m1$dh,group=m1$group)[group==g]
    b2<-data.table(time=m2$time,dh=m2$dh,group=m2$group)[group==g]
    t<-sort(unique(c(b1$time,b2$time,times)))
    h1<-h2<-numeric(length(t));h1[match(b1$time,t)]<-b1$dh;h2[match(b2$time,t)]<-b2$dh
    e1<-cumsum(h1*(t<=365));l1<-cumsum(h1*(t>365))
    e2<-cumsum(h2*(t<=365));l2<-cumsum(h2*(t>365))
    # Death-only jump times are absorbed in the cumulative survival term.
    # This is exact for the same exponential-hazard CIF integration.
    grid<-cbind(time=t,h1=h1,h2=h2,e1pre=e1-h1*(t<=365),l1pre=l1-h1*(t>365),
      e2pre=e2-h2*(t<=365),l2pre=l2-h2*(t>365),e1=e1,l1=l1,e2=e2,l2=l2)
    grid[h1>0|t%in%times,,drop=FALSE]
  })
  pp<-cif_cpp(rr1,rr2,as.integer(d$group[i]),grids,m1$coefficients[seq_len(na)],m2$coefficients[seq_len(na)],times)
  stopifnot(all(pp$p0>=0),all(pp$p1>=0),all(pp$p0+pp$death0<=1+1e-10),all(pp$p1+pp$death1<=1+1e-10))
  pp$index<-i;pp
}
