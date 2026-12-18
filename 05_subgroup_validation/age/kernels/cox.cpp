// [[Rcpp::plugins(openmp)]]
// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <array>
#include <algorithm>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// Each row is one participant with a bootstrap frequency. Times are compressed
// to the index of the last distinct event time at or before the observed time.
// This retains the complete Efron risk sets and all event ties.
struct Participant {
    double risk, x, spline;
    int time, count;
    bool event;
};
struct Evaluation {
    double likelihood=0, score1=0, score2=0, info11=0, info12=0, info22=0, hazard=0;
};
using Moments = std::array<double, 6>;

static double quantile_sorted(const std::vector<Participant>& rows, int first,
                              int last, int total, double prob) {
    double h = (total - 1) * prob;
    int lo = static_cast<int>(std::floor(h)), hi = static_cast<int>(std::ceil(h));
    double lower = 0; int count = 0;
    for (int i=first; i<=last; ++i) {
        int next = count + rows[i].count;
        if (count <= lo && lo < next) lower = rows[i].x;
        if (hi < next) return lower + (h-lo) * (rows[i].x-lower);
        count = next;
    }
    return R_NaN;
}

static bool spline_basis(std::vector<Participant>& rows, int n) {
    int first=0, last=static_cast<int>(rows.size())-1, remaining=n;
    int low_count=0, high_count=0, max_inside=0;
    for (int i=0; i<=last;) {
        int j=i, count=0;
        while (j<=last && rows[j].x == rows[i].x) count+=rows[j++].count;
        if (i==0) low_count=count;
        else if (j==last+1) high_count=count;
        else max_inside=std::max(max_inside,count);
        i=j;
    }
    // Hmisc::rcspline.eval(nk=3, fractied=.05) moves exterior knots
    // when the smallest or largest value has substantial point mass.
    bool pin_low=max_inside < .05*n && low_count >= .05*n;
    bool pin_high=max_inside < .05*n && high_count >= .05*n;
    double k1, k2, k3;
    if (pin_low) {
        while(rows[first].x == rows[0].x) remaining-=rows[first++].count;
        k1=rows[first].x;
        while (rows[first].x==k1) remaining-=rows[first++].count;
    }
    if (pin_high) {
        double xmax=rows[last].x;
        while (rows[last].x==xmax) remaining-=rows[last--].count;
        k3=rows[last].x;
        while (rows[last].x==k3) remaining-=rows[last--].count;
    }
    if (pin_low && pin_high) k2=quantile_sorted(rows,first,last,remaining,.5);
    else if (pin_high) {
        k1=quantile_sorted(rows,first,last,remaining,.5);
        k2=quantile_sorted(rows,first,last,remaining,.9);
    } else {
        if (!pin_low) k1=quantile_sorted(rows,first,last,remaining,.1);
        k2=quantile_sorted(rows,first,last,remaining,.5);
        k3=quantile_sorted(rows,first,last,remaining,.9);
    }
    if (!(k1<k2 && k2<k3)) return false;
    double scale=(k3-k1)*(k3-k1);
    auto cube=[](double z){return z<=0 ? 0.0 : z*z*z;};
    for (auto& r: rows) {
        double x=r.x;
        r.spline=(cube(x-k1) + ((k2-k1)*cube(x-k3)-(k3-k1)*cube(x-k2))/(k3-k2))/scale;
        r.x-=k2;
    }
    return true;
}

static Evaluation evaluate(const std::vector<Participant>& rows, const std::vector<int>& deaths,
                           double event_x, double event_y, double b1, double b2, bool spline) {
    std::vector<Moments> entering(deaths.size()), tied(deaths.size());
    for (const auto& r: rows) {
        if (r.time==0) continue;
        double y=spline ? r.spline : 0, w=r.count*std::exp(b1*r.x+b2*y);
        Moments v = {w,w*r.x,w*y,w*r.x*r.x,w*r.x*y,w*y*y};
        Moments& a=entering[r.time];
        for(int k=0;k<6;++k) a[k]+=v[k];
        if (r.event) for(int k=0;k<6;++k) tied[r.time][k]+=v[k];
    }
    Evaluation out;
    out.score1=event_x; out.score2=spline ? event_y : 0;
    out.likelihood=b1*event_x+b2*out.score2;
    Moments riskset{};
    for (int j=static_cast<int>(deaths.size())-1;j>=1;--j) {
        for (int k=0;k<6;++k) riskset[k]+=entering[j][k];
        for (int d=0;d<deaths[j];++d) {
            double f=static_cast<double>(d)/deaths[j];
            double denom=riskset[0]-f*tied[j][0];
            double m1=(riskset[1]-f*tied[j][1])/denom, m2=(riskset[2]-f*tied[j][2])/denom;
            out.likelihood-=std::log(denom);
            out.hazard+=1/denom;
            out.score1-=m1; out.score2-=m2;
            out.info11+=(riskset[3]-f*tied[j][3])/denom-m1*m1;
            out.info12+=(riskset[4]-f*tied[j][4])/denom-m1*m2;
            out.info22+=(riskset[5]-f*tied[j][5])/denom-m2*m2;
        }
    }
    return out;
}

static bool solve(const std::vector<Participant>& rows, const std::vector<int>& deaths,
                  double event_x, double event_y, bool spline, double& b1, double& b2, double& hazard) {
    Evaluation current=evaluate(rows,deaths,event_x,event_y,b1,b2,spline);
    for (int step=0;step<40;++step) {
        double delta1, delta2=0;
        if (spline) {
            double det=current.info11*current.info22-current.info12*current.info12;
            if (!(det>0)) return false;
            delta1=(current.info22*current.score1-current.info12*current.score2)/det;
            delta2=(current.info11*current.score2-current.info12*current.score1)/det;
        } else delta1=current.score1/current.info11;
        if (!std::isfinite(delta1) || !std::isfinite(delta2)) return false;
        if (std::max(std::abs(delta1),std::abs(delta2))<1e-8) {
            hazard=current.hazard;
            return true;
        }
        double fraction=1;
        Evaluation next;
        while (fraction>1e-8) {
            next=evaluate(rows,deaths,event_x,event_y,b1+fraction*delta1,b2+fraction*delta2,spline);
            if (std::isfinite(next.likelihood) && next.likelihood>=current.likelihood-1e-8) break;
            fraction*=.5;
        }
        if (fraction<=1e-8) return false;
        b1+=fraction*delta1; b2+=fraction*delta2; current=next;
    }
    return false;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix age_cox_batch(Rcpp::NumericMatrix risk, Rcpp::NumericMatrix lp,
        Rcpp::IntegerMatrix order, Rcpp::IntegerVector time, Rcpp::IntegerVector event,
        Rcpp::IntegerMatrix count, Rcpp::NumericMatrix start, int threads) {
    int n=risk.nrow(), nmodels=risk.ncol(), ndraws=count.ncol();
    int ntimes=*std::max_element(time.begin(),time.end())+1;
    Rcpp::NumericMatrix result(ndraws*nmodels,5);
    std::fill(result.begin(),result.end(),NA_REAL);
    const int* freq=count.begin(); const int* sorted=order.begin();
    const int* times=time.begin(); const int* events=event.begin();
    const double* risks=risk.begin(); const double* lps=lp.begin();
    const double* initial=start.begin(); double* output=result.begin();
    int tasks=ndraws*nmodels;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(threads)
    #endif
    for (int task=0;task<tasks;++task) {
        int b=task/nmodels, m=task%nmodels;
        std::vector<Participant> rows; rows.reserve(n);
        std::vector<int> deaths(ntimes);
        for (int i=0;i<n;++i) {
            int j=sorted[m*n+i]-1, w=freq[b*n+j];
            if (w==0) continue;
            rows.push_back({risks[m*n+j],lps[m*n+j],0,times[j],w,static_cast<bool>(events[j])});
            if (events[j]) deaths[times[j]]+=w;
        }
        if (!spline_basis(rows,n)) continue;
        double event_x=0,event_y=0;
        for (const auto& r: rows) if (r.event) {
            event_x+=r.count*r.x; event_y+=r.count*r.spline;
        }
        double slope=initial[m], zero=0, hazard=0;
        if (solve(rows,deaths,event_x,event_y,false,slope,zero,hazard))
            output[task]=slope;
        double b1=initial[nmodels+m], b2=initial[2*nmodels+m];
        if (solve(rows,deaths,event_x,event_y,true,b1,b2,hazard)) {
            double error=0;
            for (const auto& r: rows) {
                double p=-std::expm1(-hazard*std::exp(b1*r.x+b2*r.spline));
                error+=r.count*std::abs(p-r.risk);
            }
            output[tasks+task]=error/n;
            output[2*tasks+task]=slope; output[3*tasks+task]=b1; output[4*tasks+task]=b2;
        }
    }
    return result;
}
