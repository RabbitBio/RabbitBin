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

// Reject by depth before reading any PMH registers. With ranks there is
// no adjustment: returning w directly preserves its original rounding.
template<class PmhSimilarity>
inline float fisher_weight(double w, std::size_t samples, PmhSimilarity pmh) {
  if (!std::isfinite(w) || w < cutoff) return 0.f;
  if (uses_ranks(samples)) return float(w);
  return float(cutoff + pmh() * (w - cutoff));
}

// Project the MAPQ half for graph screening and scoring. Post-clustering
// uses the original coordinates kept in the depth matrix.
// Return the inverse rank norm. For at most 128 samples, twice each
// centred rank (including a tied rank) fits exactly in a signed byte.
inline double project(const float *row, float *out, int samples, int8_t *twice = nullptr) {
  std::copy_n(row, 2 * samples, out);
  if (!uses_ranks(samples)) return 0.;
  row += samples;
  out += samples;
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
  // Joint absence adds no distance and carries no weight on the graph.
  double similarity() const { return count ? sum / count : 1.; }
};

struct Similarity {
  double absolute, relative;
};

// The second half of each projected multi-sample row holds unit MAPQ ranks.
inline double mapq_rank_similarity(const float *x, const float *y, int samples) {
  double dot = 0.;
  for (int j = samples; j < 2 * samples; ++j) dot += double(x[j]) * y[j];
  return std::clamp(dot, 0., 1.);
}

// Each input is [sqrt(all-read depth), MAPQ depth or unit ranks].
// Factors are inverse square roots of mean depth across long contigs.
inline Similarity compare(const float *x, const float *y, const std::vector<double> &factors) {
  const int m = int(factors.size());
  double sum = 0.;
  for (int j = 0; j < m; ++j) sum += absolute_term(x[j], y[j], factors[j]);
  const double absolute = absolute_similarity(sum, m);
  if (!uses_ranks(m)) {
    Ratios ratios;
    for (int j = m; j < 2 * m; ++j) ratios.add(x[j], y[j]);
    return {absolute, ratios.similarity()};
  }
  return {absolute, mapq_rank_similarity(x, y, m)};
}

inline double edge_weight(const float *x, const float *y, const std::vector<double> &factors) {
  const auto sim = compare(x, y, factors);
  const int m = int(factors.size());
  if (uses_ranks(m)) return std::min(sim.absolute, sim.relative);
  int a = 0, u = 0;
  for (int j = 0; j < m; ++j) {
    a += x[j] > 0 || y[j] > 0;
    u += x[m + j] > 0 || y[m + j] > 0;
  }
  return a + u ? (a * sim.absolute + u * sim.relative) / (a + u) : 0.;
}

} // namespace rb_coverage
