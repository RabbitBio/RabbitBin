#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <vector>

namespace rb_coverage {

// Each transformed row has four consecutive blocks, one value per sample.
// The graph reuses the two unnormalized roots for its absolute similarity.
struct DepthLayout {
  enum { all_root, all_share, mapq_root, mapq_share, blocks };
};

// Neutral point of two equal-weight Fisher supports.
inline constexpr double cutoff = 0.7153318629591614;

// One or two samples use weighted Jaccard and PMH support after neighbour selection.
inline constexpr bool uses_ranks(std::size_t samples) { return samples >= 3; }

inline bool observed(const float *row, int d) {
  return std::any_of(row, row + d, [](float x) { return x > 0; });
}

// In prepared contig and bin profiles, a positive root in each channel
// is equivalent to two positive totals across samples.
inline bool depth_informative(const float *x, int d) {
  const int samples = d / DepthLayout::blocks;
  return observed(x + DepthLayout::all_root * samples, samples) &&
         observed(x + DepthLayout::mapq_root * samples, samples);
}

// Reject by depth before reading any PMH registers. With ranks there is
// no adjustment: returning w directly preserves its original rounding.
template<class PmhSimilarity>
inline float fisher_weight(double w, std::size_t samples, PmhSimilarity pmh) {
  if (!std::isfinite(w) || w < cutoff) return 0.f;
  if (uses_ranks(samples)) return float(w);
  return float(cutoff + pmh() * (w - cutoff));
}

// Center and normalize average ranks for a single channel.
inline void project_ranks(const float *row, float *out, int samples) {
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
      norm += rank * rank;
    }
    i = j;
  }
  if (norm > 0.) {
    const double inv = 1. / std::sqrt(norm);
    for (int j = 0; j < samples; ++j) out[j] = float(out[j] * inv);
  }
}

// Square roots retain the input precision. Normalize differences by the
// corresponding sample mean, then clip each channel before averaging.
inline double absolute_similarity(const float *ax, const float *ay,
                                  const float *ux, const float *uy,
                                  const double *factors, int samples) {
  double a = 0., u = 0.;
  for (int j = 0; j < samples; ++j) {
    a += std::abs(double(ax[j]) - ay[j]) * factors[j];
    u += std::abs(double(ux[j]) - uy[j]) * factors[j + samples];
  }
  const double regular = std::max(0., 1. - a / samples);
  return .5 * (regular + std::max(0., 1. - u / samples));
}

// Sum raw depths within one channel.
inline double weighted_jaccard(const float *x, const float *y, int samples) {
  double intersection = 0., union_depth = 0.;
  for (int j = 0; j < samples; ++j) {
    intersection += std::min(x[j], y[j]);
    union_depth += std::max(x[j], y[j]);
  }
  return union_depth > 0. ? intersection / union_depth : 0.;
}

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
