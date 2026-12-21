#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <vector>

namespace rb_coverage {

// Neutral point of two equal-weight Fisher supports.
inline constexpr double cutoff = 0.7153318629591614;

// Ranks supply the trend for three or more samples. Otherwise retain
// MAPQ depths for ratios and use PMH support after neighbour selection.
inline constexpr bool uses_ranks(std::size_t samples) { return samples >= 3; }

inline bool observed(const float *row, int d) {
  return std::any_of(row, row + d, [](float x) { return x > 0; });
}

// Reject by depth before reading any PMH registers. With ranks there is
// no adjustment: returning w directly preserves its original rounding.
template<class PmhSimilarity>
inline float fisher_weight(double w, std::size_t samples, PmhSimilarity pmh) {
  if (!std::isfinite(w) || w < cutoff) return 0.f;
  if (uses_ranks(samples)) return float(w);
  return float(cutoff + pmh() * (w - cutoff));
}

// Project one channel at a time. For at most 128 samples, twice each
// centred midrank fits in a signed byte. Return the inverse rank norm.
inline double project_ranks(const float *row, float *out, int samples, int8_t *twice = nullptr) {
  std::vector<int> order(samples);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int i, int j) { return row[i] < row[j]; });

  // Centred average ranks, with a zero vector for a constant profile.
  double norm = 0.;
  for (int i = 0; i < samples;) {
    int j = i + 1;
    while (j < samples && row[order[j]] == row[order[i]]) ++j;
    const double rank = (i + j - samples) * .5;
    for (int k = i; k < j; ++k) {
      out[order[k]] = float(rank);
      if (twice) twice[order[k]] = int8_t(i + j - samples);
      norm += rank * rank;
    }
    i = j;
  }
  if (norm > 0.) {
    const double inv = 1. / std::sqrt(norm);
    for (int j = 0; j < samples; ++j) out[j] = float(out[j] * inv);
    return inv;
  }
  return 0.;
}

inline double absolute_term(float x, float y, double factor) {
  return std::abs(double(x) - y) * factor;
}

inline double absolute_similarity(double sum, int samples) {
  return std::max(0., 1. - sum / samples);
}

struct Ratios {
  double sum = 0.;
  int count = 0;

  void add(double x, double y) {
    const double hi = std::max(x, y);
    if (hi > 0.) {
      sum += std::min(x, y) / hi;
      ++count;
    }
  }
  // Jointly absent MAPQ leaves the absolute similarity unchanged under min.
  double similarity() const { return count ? sum / count : 1.; }
};

struct Similarity {
  double absolute, relative;
};

// Each half is independently centred and normalized. A constant channel
// contributes zero. Keep the sign of both correlations until after averaging.
inline double mean_rank_similarity(const float *x, const float *y, int samples) {
  double a = 0., u = 0.;
  for (int j = 0; j < samples; ++j) {
    a += double(x[j]) * y[j];
    u += double(x[j + samples]) * y[j + samples];
  }
  return .5 * (std::clamp(a, -1., 1.) + std::clamp(u, -1., 1.));
}

} // namespace rb_coverage
