#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <vector>

// Frequency-weighted form of cut(risk, quantile(risk, ..., type = 7), right = TRUE).
// Keep all tied scores in the same quintile, as in the overall Rmd.
// [[Rcpp::export]]
Rcpp::NumericVector overall_eo(Rcpp::NumericMatrix risk, Rcpp::IntegerMatrix order,
                              Rcpp::IntegerVector time, int ntimes,
                              Rcpp::IntegerVector event, Rcpp::IntegerVector freq) {
    int n = risk.nrow();
    Rcpp::NumericVector result(risk.ncol());
    for (int model=0; model<risk.ncol(); ++model) {
        std::array<double, 4> cuts;
        int offset = 0, seen = 0;
        for (int k=0; k<4; ++k) {
            double at = (n-1) * ((k+1)/5.0);
            int lower = static_cast<int>(at), upper = static_cast<int>(std::ceil(at));
            while (seen+freq[order(offset,model)-1] <= lower) seen += freq[order(offset++,model)-1];
            double a = risk(order(offset,model)-1,model);
            while (seen+freq[order(offset,model)-1] <= upper) seen += freq[order(offset++,model)-1];
            double b = risk(order(offset,model)-1,model);
            double fraction = at-lower;
            cuts[k] = a==b ? a : (1-fraction)*a+fraction*b;
        }
        std::vector<int> exits(5*ntimes), deaths(5*ntimes);
        std::array<int,5> group_n{};
        double predicted_sum=0;
        for (int i=0; i<n; ++i) {
            if (freq[i]==0) continue;
            double r=risk(i,model);
            int g=std::lower_bound(cuts.begin(),cuts.end(),r)-cuts.begin();
            int j=g*ntimes+time[i];
            group_n[g]+=freq[i]; exits[j]+=freq[i]; deaths[j]+=freq[i]*event[i];
            predicted_sum+=freq[i]*r;
        }
        double observed_sum=0;
        for (int g=0; g<5; ++g) {
            int remaining=group_n[g];
            double surv=1;
            for (int t=0; t<ntimes; ++t) {
                int j=g*ntimes+t;
                if (deaths[j]) surv *= 1.0-static_cast<double>(deaths[j])/remaining;
                remaining-=exits[j];
            }
            observed_sum+=group_n[g]*(1.0-surv);
        }
        result[model]=predicted_sum/observed_sum;
    }
    return result;
}
