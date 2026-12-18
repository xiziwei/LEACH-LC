#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

// Each case score occupies an odd-numbered bin. Controls between two adjacent
// case scores can be combined because every case ranks them identically.
class ScoreCounts {
public:
  explicit ScoreCounts(int bins) : counts(bins, 0), blocks((bins + 31) / 32, 0) {}

  void add(int bin, int count) {
    counts[bin] += count;
    blocks[bin / 32] += count;
  }

  double lower_with_half_ties(int bin) const {
    int complete_blocks = bin / 32;
    int lower = std::accumulate(blocks.begin(), blocks.begin() + complete_blocks, 0);
    lower = std::accumulate(counts.begin() + 32 * complete_blocks, counts.begin() + bin, lower);
    return lower + 0.5 * counts[bin];
  }

  std::vector<double> fixed_control_midcounts() const {
    std::vector<double> midcount(counts.size());
    int lower = 0;
    for (size_t k = 0; k < counts.size(); ++k) {
      midcount[k] = lower + 0.5 * counts[k];
      lower += counts[k];
    }
    return midcount;
  }

private:
  std::vector<int> counts, blocks;
};

// Input rows are sorted by descending follow-up, then censoring before events.
// Group 0 contains everyone followed beyond five years. All indices are zero based.
// [[Rcpp::export]]
Rcpp::NumericMatrix age_discrimination_cpp(Rcpp::IntegerMatrix score_bin,
                                             Rcpp::IntegerVector bins_per_model,
                                             Rcpp::IntegerVector first,
                                             Rcpp::IntegerVector first_event,
                                             Rcpp::IntegerVector end,
                                             Rcpp::IntegerVector counts) {
  int groups = first.size();
  std::vector<int> events(groups), censored(groups);
  std::vector<double> censor_survival_factor(groups, 1.0), case_weight(groups, 1.0);
  int n_at_risk = 0;
  double c_denominator = 0;
  for (int g = 0; g < groups; ++g) {
    censored[g] = std::accumulate(counts.begin() + first[g], counts.begin() + first_event[g], 0);
    events[g] = std::accumulate(counts.begin() + first_event[g], counts.begin() + end[g], 0);
    // Censored subjects at the same time are comparable with cases.
    c_denominator += static_cast<double>(events[g]) * (n_at_risk + censored[g]);
    n_at_risk += censored[g] + events[g];
    // prodlim(reverse=TRUE) removes tied cancer events before censoring.
    if (g > 0 && censored[g] > 0)
      censor_survival_factor[g] = 1.0 - static_cast<double>(censored[g]) / (n_at_risk - events[g]);
  }
  if (censored[0] == 0 || c_denominator <= 0)
    Rcpp::stop("Insufficient cases or controls at the five-year horizon.");

  double survival = 1, weighted_cases = 0;
  for (int g = groups - 1; g > 0; --g) {
    case_weight[g] = 1 / survival;  // G(T-)
    weighted_cases += case_weight[g] * events[g];
    survival *= censor_survival_factor[g];
  }
  if (!std::isfinite(weighted_cases) || weighted_cases <= 0)
    Rcpp::stop("Undefined five-year IPCW case weights.");

  Rcpp::NumericMatrix out(score_bin.ncol(), 2);
  for (int model = 0; model < score_bin.ncol(); ++model) {
    ScoreCounts at_risk(bins_per_model[model]);
    const int* bin = score_bin.begin() + static_cast<size_t>(model) * counts.size();
    for (int i = first[0]; i < end[0]; ++i) at_risk.add(bin[i], counts[i]);
    auto fixed_controls = at_risk.fixed_control_midcounts();
    double auc_numerator = 0, c_numerator = 0;
    for (int g = 1; g < groups; ++g) {
      for (int i = first[g]; i < first_event[g]; ++i) at_risk.add(bin[i], counts[i]);
      for (int i = first_event[g]; i < end[g]; ++i) {
        auc_numerator += counts[i] * case_weight[g] * fixed_controls[bin[i]];
        c_numerator += counts[i] * at_risk.lower_with_half_ties(bin[i]);
      }
      // Cases tied in time never enter each other's Harrell comparison set.
      for (int i = first_event[g]; i < end[g]; ++i) at_risk.add(bin[i], counts[i]);
    }
    // AUC controls share 1/G(5), which cancels from the ratio.
    out(model, 0) = auc_numerator / (weighted_cases * censored[0]);
    out(model, 1) = c_numerator / c_denominator;
  }
  return out;
}
