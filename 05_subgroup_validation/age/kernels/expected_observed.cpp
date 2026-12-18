#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <vector>

// Exact rank-quintile assignment with a shared ordering for ties. Each row
// of a resample is visited in tie-key order even when an individual repeats.
// The integer ranks are the dense ranks of the original risk values.
// [[Rcpp::export]]
Rcpp::NumericVector age_eo_replicate(Rcpp::IntegerMatrix ranks,
                                     Rcpp::NumericMatrix risks,
                                     Rcpp::IntegerVector rank_counts,
                                     Rcpp::IntegerVector time_code,
                                     Rcpp::IntegerVector event,
                                     int time_levels,
                                     Rcpp::IntegerVector index,
                                     Rcpp::IntegerVector tie_key) {
  const int n = index.size();
  const int models = ranks.ncol();
  std::array<int, 5> group_sizes{};
  std::vector<int> rank_group(n);
  int boundary = 0;
  for (int g = 0; g < 5; ++g) {
    group_sizes[g] = n / 5 + (g < n % 5);
    std::fill_n(rank_group.begin() + boundary, group_sizes[g], g);
    boundary += group_sizes[g];
  }
  std::vector<int> tie_order(n);
  for (int i = 0; i < n; ++i) tie_order[tie_key[i] - 1] = index[i] - 1;

  Rcpp::NumericVector ratios(models);
  for (int m = 0; m < models; ++m) {
    const int* dense_rank = ranks.begin() + m * n;
    const double* predicted = risks.begin() + m * n;
    std::vector<int> next_rank(rank_counts[m], 0);
    for (int i = 0; i < n; ++i) ++next_rank[dense_rank[index[i] - 1]];

    // Convert level counts to the number of observations strictly below the
    // level. Incrementing these offsets in tie-key order gives exact ranks.
    int prefix = 0;
    for (int& count : next_rank) {
      const int frequency = count;
      count = prefix;
      prefix += frequency;
    }
    std::vector<int> exits(5 * time_levels, 0);
    std::vector<int> cases(5 * time_levels, 0);
    double expected = 0.0;
    for (int i : tie_order) {
      const int g = rank_group[next_rank[dense_rank[i]]++];
      const int cell = g * time_levels + time_code[i];
      ++exits[cell];
      cases[cell] += event[i];
      expected += predicted[i];
    }

    double observed = 0.0;
    for (int g = 0; g < 5; ++g) {
      int at_risk = group_sizes[g];
      double survival = 1.0;
      for (int t = 0; t < time_levels; ++t) {
        const int cell = g * time_levels + t;
        if (t == time_levels - 1 && at_risk == 0)
          Rcpp::stop("A risk quintile lacks follow-up support at five years.");
        if (cases[cell]) survival *= 1.0 - double(cases[cell]) / at_risk;
        at_risk -= exits[cell];
      }
      observed += group_sizes[g] * (1.0 - survival);
    }
    if (observed <= 0.0) Rcpp::stop("Observed risk is zero.");
    ratios[m] = expected / observed;
  }
  return ratios;
}
