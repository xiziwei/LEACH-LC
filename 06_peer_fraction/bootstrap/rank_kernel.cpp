#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>
// [[Rcpp::plugins(openmp)]]

namespace {
// Type-7 quantiles of the expanded participant sample, evaluated on a fixed
// ascending order of the original predictions. All copies of a tie stay together.
std::array<double, 6> cutpoints(const double* risk, const int* order,
                                const int* freq, int n, int sample_size) {
  const std::array<double, 6> probs = {0.2, 1.0/3, 0.4, 0.6, 2.0/3, 0.8};
  std::array<double, 6> cuts{};
  int row = 0, cumulative = freq[order[0]];
  for (int j = 0; j < 6; ++j) {
    double pos = 1 + (sample_size - 1) * probs[j];
    int lo = static_cast<int>(pos);
    while (cumulative < lo && row + 1 < n) cumulative += freq[order[++row]];
    double low = risk[order[row]], h = pos - lo;
    if (h == 0) { cuts[j] = low; continue; }
    while (cumulative < lo + 1 && row + 1 < n) cumulative += freq[order[++row]];
    double high = risk[order[row]];
    cuts[j] = low == high ? low : (1 - h) * low + h * high;
  }
  return cuts;
}

struct Tally {
  std::array<int, 3> exits{}, events{};
  std::array<int, 5> quint_exits{}, quint_events{};
  std::array<double, 4> auc_pairs{};
};
struct Pairs {
  std::array<double, 4> numerator{}, denominator{};
};

void evaluate(const double* risk, const int* rank_order, const int* bins,
              int nbins, const int* first, const int* first_event,
              const int* end, int times, const int* freq, int n,
              int sample_size, double* result, int metric_stride) {
  const auto cut = cutpoints(risk, rank_order, freq, n, sample_size);
  std::vector<Tally> time(times);
  std::vector<int> bin_counts(nbins), blocks((nbins + 31) / 32);
  std::vector<double> control_mid(nbins);
  std::array<int, 3> at_risk{}, controls{};
  std::array<int, 5> quint_n{};
  std::array<double, 3> expected{};
  Pairs concordance, auc;

  for (int t = 0; t < times; ++t) {
    auto& tab = time[t];
    for (int i = first[t]; i < end[t]; ++i) {
      int f = freq[i];
      if (f == 0) continue;
      double score = risk[i];
      int g = (score > cut[1]) + (score > cut[4]);
      int q = (score > cut[0]) + (score > cut[2]) + (score > cut[3]) + (score > cut[5]);
      expected[g] += score * f;
      tab.exits[g] += f; tab.quint_exits[q] += f; quint_n[q] += f;
      int bin = bins[i], block = bin / 32;
      if (i < first_event[t]) {
        bin_counts[bin] += f; blocks[block] += f; at_risk[g] += f;
      } else {
        tab.events[g] += f; tab.quint_events[q] += f;
        int lower_n = std::accumulate(at_risk.begin(), at_risk.begin()+g, 0);
        int lower_controls = std::accumulate(controls.begin(), controls.begin()+g, 0);
        int total_risk = std::accumulate(at_risk.begin(), at_risk.end(), 0);
        int below = std::accumulate(blocks.begin(), blocks.begin()+block, 0);
        below = std::accumulate(bin_counts.begin()+32*block, bin_counts.begin()+bin, below);
        double mid = below + 0.5 * bin_counts[bin];
        concordance.numerator[0] += f * mid;
        concordance.numerator[g+1] += f * (mid - lower_n);
        concordance.denominator[0] += static_cast<double>(f) * total_risk;
        concordance.denominator[g+1] += static_cast<double>(f) * at_risk[g];
        tab.auc_pairs[0] += f * control_mid[bin];
        tab.auc_pairs[g+1] += f * (control_mid[bin] - lower_controls);
      }
    }
    if (t == 0) {
      int below = 0;
      for (int k=0; k<nbins; ++k) {
        control_mid[k] = below + 0.5 * bin_counts[k];
        below += bin_counts[k];
      }
      controls = at_risk;
    }
    // Cancer events tied on time enter the comparison set only after all
    // cases at that time have been compared. Tied censors entered first.
    for (int i = first_event[t]; i < end[t]; ++i) {
      int f = freq[i];
      if (f == 0) continue;
      int bin = bins[i]; bin_counts[bin] += f; blocks[bin/32] += f;
    }
    for (int g=0; g<3; ++g) at_risk[g] += tab.events[g];
  }

  const auto group_n = at_risk;
  auto quint_risk = quint_n;
  std::array<double, 3> km = {1,1,1};
  std::array<double, 5> quint_km = {1,1,1,1,1};
  std::array<double, 4> censor_surv = {1,1,1,1};
  // Time 0 is a sentinel for everyone observed beyond five years. For AUC
  // controls, the common 1/G(5) cancels within each population.
  for (int t=times-1; t>0; --t) {
    const auto& tab = time[t];
    int total_at_risk = std::accumulate(at_risk.begin(), at_risk.end(), 0);
    int total_events = 0, total_cens = 0;
    for (int g=0; g<3; ++g) {
      int e = tab.events[g], cens = tab.exits[g]-e;
      if (e) {
        auc.numerator[g+1] += tab.auc_pairs[g+1] / censor_surv[g+1];
        auc.denominator[g+1] += e / censor_surv[g+1];
        km[g] *= 1.0 - static_cast<double>(e) / at_risk[g];
      }
      // The reverse Kaplan-Meier estimator removes events tied with censors
      // before estimating censoring. Cases are weighted at G(T-).
      if (cens) censor_surv[g+1] *= 1.0 - static_cast<double>(cens) / (at_risk[g]-e);
      total_events += e; total_cens += cens;
      at_risk[g] -= tab.exits[g];
    }
    auc.numerator[0] += tab.auc_pairs[0] / censor_surv[0];
    auc.denominator[0] += total_events / censor_surv[0];
    if (total_cens) censor_surv[0] *= 1.0 - static_cast<double>(total_cens) / (total_at_risk-total_events);
    for (int q=0; q<5; ++q) {
      if (tab.quint_events[q]) quint_km[q] *= 1.0 - static_cast<double>(tab.quint_events[q]) / quint_risk[q];
      quint_risk[q] -= tab.quint_exits[q];
    }
  }
  int total_controls = std::accumulate(controls.begin(), controls.end(), 0);
  double overall_observed = 0;
  for (int q=0; q<5; ++q) overall_observed += quint_n[q] * (1-quint_km[q]);
  for (int g=0; g<4; ++g) {
    result[g] = auc.numerator[g] / (auc.denominator[g] * (g==0 ? total_controls : controls[g-1]));
    result[metric_stride+g] = concordance.numerator[g] / concordance.denominator[g];
    result[2*metric_stride+g] = g==0 ? std::accumulate(expected.begin(),expected.end(),0.0) / overall_observed
                                       : expected[g-1] / (group_n[g-1] * (1-km[g-1]));
  }
}
}

// Inputs follow descending follow-up with censored rows before events at a tie.
// Returns [population, R, metric, resample]. All inputs are prepared once in R.
// [[Rcpp::export]]
Rcpp::NumericVector reference_rank_batch(Rcpp::NumericMatrix risk,
    Rcpp::IntegerMatrix risk_order, Rcpp::IntegerMatrix bins,
    Rcpp::IntegerVector nbins, Rcpp::IntegerVector first,
    Rcpp::IntegerVector first_event, Rcpp::IntegerVector end,
    Rcpp::IntegerMatrix freq, int threads) {
  int n=risk.nrow(), models=risk.ncol(), times=first.size(), draws=freq.ncol();
  if (n<2 || threads<1 || freq.nrow()!=n || risk_order.nrow()!=n || bins.nrow()!=n ||
      risk_order.ncol()!=models || bins.ncol()!=models || nbins.size()!=models ||
      first_event.size()!=times || end.size()!=times || times<2)
    Rcpp::stop("Inconsistent participant, score or time dimensions.");
  Rcpp::NumericVector out(12 * models * draws);
  out.attr("dim") = Rcpp::IntegerVector::create(4, models, 3, draws);
  for (int b=0; b<draws; ++b)
    if (std::accumulate(freq.begin()+b*n, freq.begin()+(b+1)*n, 0)!=n)
      Rcpp::stop("The bootstrap frequency total must match the cohort size.");
  #pragma omp parallel for num_threads(threads) schedule(static)
  for (int task=0; task<models*draws; ++task) {
    int m=task%models, b=task/models;
    evaluate(risk.begin()+m*n, risk_order.begin()+m*n, bins.begin()+m*n, nbins[m],
             first.begin(), first_event.begin(), end.begin(), times, freq.begin()+n*b,
             n, n, out.begin()+4*m+12*models*b, 4*models);
  }
  return out;
}
