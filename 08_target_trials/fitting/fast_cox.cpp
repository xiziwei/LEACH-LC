// Exact weighted Breslow Cox likelihood for two cloned strategies.
// Avoids expanding baseline covariates into millions of person-period rows.
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <array>
#include <vector>
using namespace Rcpp;

struct Case {double time; int id; int action;};
struct Evaluation {double ll; arma::vec score; arma::mat info; std::vector<double> bt,bh;std::vector<int> bg;};

// [[Rcpp::export]]
List ccw_cox_cpp(NumericMatrix z, NumericVector end, IntegerVector status,
                 NumericVector ct, IntegerVector group, NumericMatrix w0,
                 NumericVector w1, NumericVector freq, int cause, double horizon,
                 NumericVector initial, bool time_varying=false) {
  int n=z.nrow(),p=z.ncol(),na=time_varying?2:1,q=p+na;
  arma::mat X=arma::mat(z.begin(),n,p,false).t();
  std::vector<double> e0(n),e1(n);std::vector<int> s0(n),s1(n);
  std::array<std::vector<int>,4> ord0,ord1;
  std::array<std::vector<Case>,4> cases;
  for(int i=0;i<n;i++){
    e1[i]=std::min(end[i],horizon);s1[i]=(end[i]<=horizon)?status[i]:0;
    bool has=R_finite(ct[i]);bool cens=has && ct[i]<=end[i];
    e0[i]=cens?std::min(ct[i],horizon):e1[i];s0[i]=cens?0:s1[i];
    if(freq[i]<=0)continue;
    int g=group[i]-1;ord0[g].push_back(i);ord1[g].push_back(i);
    if(s0[i]==cause && e0[i]>0)cases[g].push_back({e0[i],i,0});
    if(s1[i]==cause && (e1[i]<=365.0 || has))cases[g].push_back({e1[i],i,1});
  }
  for(int g=0;g<4;g++){
    std::sort(ord0[g].begin(),ord0[g].end(),[&](int i,int j){return e0[i]>e0[j];});
    std::sort(ord1[g].begin(),ord1[g].end(),[&](int i,int j){return e1[i]>e1[j];});
    std::sort(cases[g].begin(),cases[g].end(),[](Case a,Case b){return a.time>b.time;});
  }
  auto evaluate=[&](const arma::vec& beta,bool hessian,bool baseline)->Evaluation {
    Evaluation ev;ev.ll=0;ev.score.zeros(q);ev.info.zeros(q,q);
    arma::vec eta=X.t()*beta.subvec(na,q-1),risk=arma::exp(eta);
    if(!eta.is_finite()||!risk.is_finite()){ev.ll=R_NegInf;return ev;}
    for(int g=0;g<4;g++){
      size_t ptr0=0,ptr1=0,j=0;int oldphase=-1,oldregime=-1;
      double r0=0,r1=0;arma::vec m0(p,arma::fill::zeros),m1(p,arma::fill::zeros);
      arma::mat v0(p,p,arma::fill::zeros),v1(p,p,arma::fill::zeros);
      auto add=[&](int i,double weight,double& rr,arma::vec& mm,arma::mat& vv){
        double r=weight*freq[i]*risk[i];rr+=r;
        const double* x=X.colptr(i);
        for(int a=0;a<p;a++)mm[a]+=r*x[a];
        if(hessian)for(int a=0;a<p;a++)for(int b=0;b<=a;b++)vv(a,b)+=r*x[a]*x[b];
      };
      while(j<cases[g].size()){
        double t=cases[g][j].time;
        int regime=(t>365.0)?1:0;
        // Interval convention (start, stop]: exact cut belongs to preceding bin.
        int phase=regime?12:std::max(0,std::min(11,(int)std::ceil(t/(365.0/12.0)-1e-12)-1));
        int ai=time_varying?regime:0;double eb=std::exp(beta[ai]);
        if(phase!=oldphase){ptr0=0;r0=0;m0.zeros();v0.zeros();oldphase=phase;}
        if(regime!=oldregime){ptr1=0;r1=0;m1.zeros();v1.zeros();oldregime=regime;}
        while(ptr0<ord0[g].size() && e0[ord0[g][ptr0]]>=t){int i=ord0[g][ptr0++];add(i,w0(i,phase),r0,m0,v0);}
        while(ptr1<ord1[g].size() && e1[ord1[g][ptr1]]>=t){int i=ord1[g][ptr1++];if(!regime||R_finite(ct[i]))add(i,regime?w1[i]:1.0,r1,m1,v1);}
        double denom=r0+eb*r1,dsum=0;
        if(!(denom>0)||!R_finite(denom)){ev.ll=R_NegInf;return ev;}
        arma::vec mean(q,arma::fill::zeros);mean[ai]=eb*r1/denom;
        mean.subvec(na,q-1)=(m0+eb*m1)/denom;
        size_t k=j;
        while(k<cases[g].size() && cases[g][k].time==t){
          Case ce=cases[g][k++];int i=ce.id;double wt=freq[i]*(ce.action?(regime?w1[i]:1.0):w0(i,phase));
          dsum+=wt;ev.ll+=wt*(eta[i]+ce.action*beta[ai]);
          ev.score[ai]+=wt*ce.action;ev.score.subvec(na,q-1)+=wt*X.col(i);
        }
        ev.ll-=dsum*std::log(denom);ev.score-=dsum*mean;
        if(hessian){
          arma::mat moment(q,q,arma::fill::zeros);moment(ai,ai)=eb*r1/denom;
          for(int a=0;a<p;a++){
            moment(na+a,ai)=moment(ai,na+a)=eb*m1[a]/denom;
            for(int b=0;b<=a;b++)moment(na+a,na+b)=moment(na+b,na+a)=(v0(a,b)+eb*v1(a,b))/denom;
          }
          ev.info+=dsum*(moment-mean*mean.t());
        }
        if(baseline){ev.bt.push_back(t);ev.bg.push_back(g+1);ev.bh.push_back(dsum/denom);}
        j=k;
      }
    }
    return ev;
  };
  arma::vec beta(q,arma::fill::zeros);if(initial.size()==q)std::copy(initial.begin(),initial.end(),beta.begin());
  bool converged=false;int iter=0;double maxstep=0;Evaluation now=evaluate(beta,true,false);
  for(iter=0;iter<35;iter++){
    arma::vec step;
    if(!arma::solve(step,now.info,now.score,arma::solve_opts::likely_sympd)||!step.is_finite())stop("Singular outcome information matrix");
    double alpha=1.0;Evaluation next;arma::vec candidate;
    for(int ls=0;ls<25;ls++){
      candidate=beta+alpha*step;next=evaluate(candidate,false,false);
      if(R_finite(next.ll) && next.ll>=now.ll-1e-8)break;
      alpha*=0.5;
    }
    if(!R_finite(next.ll)||next.ll<now.ll-1e-7)stop("Outcome line search failed");
    maxstep=arma::abs(alpha*step).max();beta=candidate;
    if(maxstep<1e-7 || (std::abs(next.ll-now.ll)<1e-9*(1+std::abs(now.ll)) && maxstep<1e-5)){converged=true;iter++;break;}
    now=evaluate(beta,true,false);
  }
  if(!converged)stop("Outcome fit did not converge");
  Evaluation final=evaluate(beta,false,true);
  return List::create(_["coefficients"]=beta,_["time"]=final.bt,_["dh"]=final.bh,_["group"]=final.bg,
    _["loglik"]=final.ll,_["iterations"]=iter,_["maxstep"]=maxstep,_["score_max"]=arma::abs(final.score).max());
}

// [[Rcpp::export]]
List cif_cpp(NumericVector risk1,NumericVector risk2,IntegerVector groups,
             List grids,NumericVector beta1,NumericVector beta2,NumericVector times) {
  int n=risk1.size(),nt=times.size();NumericMatrix lc0(n,nt),lc1(n,nt),d0(n,nt),d1(n,nt);
  for(int i=0;i<n;i++){
    NumericMatrix grid=grids[groups[i]-1];
    for(int a=0;a<2;a++){
      double f=0;int out=0;
      double b1e=std::exp(a*beta1[0]),b1l=std::exp(a*beta1[beta1.size()>1?1:0]);
      double b2e=std::exp(a*beta2[0]),b2l=std::exp(a*beta2[beta2.size()>1?1:0]);
      for(int k=0;k<grid.nrow()&&out<nt;k++){
        double t=grid(k,0);
        double h1=grid(k,1)*risk1[i]*(t<=365.0?b1e:b1l);
        double h2=grid(k,2)*risk2[i]*(t<=365.0?b2e:b2l);
        double before=risk1[i]*(grid(k,3)*b1e+grid(k,4)*b1l)+risk2[i]*(grid(k,5)*b2e+grid(k,6)*b2l);
        double total=h1+h2,fac=(total>0)?(-std::expm1(-total))/total:0;
        if(h1>0)f+=std::exp(-before)*fac*h1;
        if(out<nt && t==times[out]){
          double after=risk1[i]*(grid(k,7)*b1e+grid(k,8)*b1l)+risk2[i]*(grid(k,9)*b2e+grid(k,10)*b2l);
          double d=1-std::exp(-after)-f;
          if(a){lc1(i,out)=f;d1(i,out)=d;}else{lc0(i,out)=f;d0(i,out)=d;}out++;
        }
      }
    }
  }
  return List::create(_["p0"]=lc0,_["p1"]=lc1,_["death0"]=d0,_["death1"]=d1);
}
