// Compiled together with the existing frequency-weighted Efron Cox implementation
// in subgroup_age_20261203/age_cox.cpp. Each replicate uses the same subject
// counts for all reference fractions. Tertiles are formed anew before fitting.
static double risk_quantile(const std::vector<Participant>& rows, int n, double p) {
    const double h = (n - 1) * p;
    int lo = std::floor(h), hi = std::ceil(h), seen = 0;
    double low = 0;
    for (const auto& row : rows) {
        int next = seen + row.count;
        if (seen <= lo && lo < next) low = row.risk;
        if (hi < next) return lo == hi || low == row.risk ? row.risk :
            (1 - (h - lo)) * low + (h - lo) * row.risk;
        seen = next;
    }
    return R_NaN;
}

static void fit_reference_cox(std::vector<Participant>& rows, int n, int ntimes,
                              const double* initial, double* out) {
    if (n < 10 || rows.size() < 4 || rows.front().x == rows.back().x) return;
    std::vector<int> deaths(ntimes);
    if (!spline_basis(rows,n)) return;
    double event_x = 0, event_y = 0;
    for (const auto& row : rows) if (row.event) {
        deaths[row.time] += row.count;
        event_x += row.count * row.x;
        event_y += row.count * row.spline;
    }
    double slope = initial[0], zero = 0, hazard = 0;
    if (solve(rows,deaths,event_x,event_y,false,slope,zero,hazard)) out[0] = slope;
    double b1 = initial[1], b2 = initial[2];
    if (solve(rows,deaths,event_x,event_y,true,b1,b2,hazard)) {
        double error = 0;
        for (const auto& row : rows) {
            double calibrated = -std::expm1(-hazard * std::exp(b1*row.x + b2*row.spline));
            error += row.count * std::abs(row.risk-calibrated);
        }
        out[1] = error/n;
        out[2] = slope;
        out[3] = b1;
        out[4] = b2;
    }
}

// [[Rcpp::export]]
Rcpp::NumericVector reference_cox_batch(Rcpp::NumericMatrix risk, Rcpp::NumericMatrix lp,
        Rcpp::IntegerMatrix order, Rcpp::IntegerVector time, Rcpp::IntegerVector event,
        Rcpp::IntegerMatrix freq, Rcpp::NumericVector initial, int threads) {
    const int n = risk.nrow(), nmodel = risk.ncol(), ndraw = freq.ncol();
    const int ntimes = *std::max_element(time.begin(),time.end()) + 1;
    Rcpp::NumericVector ans(5 * 4 * nmodel * ndraw, NA_REAL);
    const double* ri=risk.begin(); const double* l=lp.begin(); const int* ord=order.begin();
    const int* f=freq.begin(); const int* tm=time.begin(); const int* ev=event.begin();
    const double* init=initial.begin(); double* output=ans.begin();
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(threads)
    #endif
    for (int job=0; job<nmodel*ndraw; ++job) {
        int b=job/nmodel, m=job%nmodel;
        size_t col=static_cast<size_t>(n)*m;
        std::vector<Participant> all;
        all.reserve(n);
        for (int j=0; j<n; ++j) {
            int k=ord[col+j]-1, count=f[static_cast<size_t>(b)*n+k];
            if (count) all.push_back({ri[col+k],l[col+k],0,tm[k],count,static_cast<bool>(ev[k])});
        }
        double cut1=risk_quantile(all,n,1./3), cut2=risk_quantile(all,n,2./3);
        if (!(cut1<cut2)) continue;
        std::vector<Participant> groups[3];
        int sizes[3]={};
        for (const auto& row : all) {
            int g = row.risk<=cut1 ? 0 : row.risk<=cut2 ? 1 : 2;
            groups[g].push_back(row);
            sizes[g]+=row.count;
        }
        for (int g=0; g<4; ++g) {
            auto& rows = g==0 ? all : groups[g-1];
            fit_reference_cox(rows,g==0?n:sizes[g-1],ntimes,init+3*(g+4*m),
                              output+5*(g+4*job));
        }
    }
    ans.attr("dim")=Rcpp::IntegerVector::create(5,4,nmodel,ndraw);
    return ans;
}
