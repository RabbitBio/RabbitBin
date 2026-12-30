#pragma once

#include "rb_coverage.h"
#include <cstdint>
#include <utility>

namespace rb_coverage {

// Graph normalization uses only long contigs. Raw rows have two channels,
// while prepared rows contain both the root and the root share of each.
class GraphCoverage {
  const float *raw, *features;
  int samples;
  std::vector<double> factors;
  std::vector<float> ranks;
  enum class Signal : uint8_t { none, regular_only, with_mapq };
  std::vector<Signal> signal;

  const float *roots(size_t i, int block) const {
    return features + (i * DepthLayout::blocks + block) * samples;
  }

  bool regular_only(size_t i, size_t j) const {
    return missing_mapq(i) && missing_mapq(j);
  }

  double relative(size_t i, size_t j) const {
    const size_t x = i * 2 * samples, y = j * 2 * samples;
    if (uses_ranks(samples))
      return mean_rank_similarity(ranks.data() + x, ranks.data() + y, samples);
    const double regular = weighted_jaccard(raw + x, raw + y, samples);
    if (regular_only(i, j)) return regular;
    return .5 * (regular + weighted_jaccard(raw + x + samples, raw + y + samples, samples));
  }

public:
  GraphCoverage(const float *depth, const float *prepared, size_t n, int m)
      : raw(depth), features(prepared), samples(m), factors(2 * m) {
    if (!n) return;
    const bool rank_profiles = uses_ranks(m);
    if (!rank_profiles) signal.resize(n);
    for (size_t i = 0; i < n; ++i) {
      const float *row = raw + i * 2 * m;
      for (size_t j = 0; j < factors.size(); ++j) factors[j] += row[j];
      if (rank_profiles) continue;
      if (observed(row + m, m)) {
        signal[i] = Signal::with_mapq;
      } else {
        signal[i] = observed(row, m) ? Signal::regular_only : Signal::none;
      }
    }
    for (double &factor : factors) {
      const double mean = factor / n;
      factor = mean > 1e-12 ? std::sqrt(1. / mean) : 0.;
    }
    if (!rank_profiles) return;

    // Rank the two raw profiles separately so transforms cannot introduce ties.
    ranks.resize(n * 2 * m);
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < n; ++i) {
      const float *row = raw + i * 2 * m;
      float *out = ranks.data() + i * 2 * m;
      project_ranks(row, out, m);
      project_ranks(row + m, out + m, m);
    }
  }

  std::pair<double, double> normalized(size_t i, size_t j) const {
    return {roots(i, DepthLayout::all_root)[j] * factors[j],
            roots(i, DepthLayout::mapq_root)[j] * factors[samples + j]};
  }

  // With one or two samples, two empty MAPQ profiles provide no evidence
  // of agreement in either the absolute screen or weighted Jaccard.
  bool missing_mapq(size_t i) const {
    return !uses_ranks(samples) && signal[i] != Signal::with_mapq;
  }

  double absolute(size_t i, size_t j) const {
    return absolute_similarity(roots(i, DepthLayout::all_root), roots(j, DepthLayout::all_root),
                               roots(i, DepthLayout::mapq_root), roots(j, DepthLayout::mapq_root),
                               factors.data(), samples, regular_only(i, j));
  }

  Similarity compare(size_t i, size_t j) const {
    return {absolute(i, j), relative(i, j)};
  }

  double edge_weight(size_t i, size_t j) const {
    if (!uses_ranks(samples) && signal[i] == Signal::none && signal[j] == Signal::none) return 0.;
    const auto sim = compare(i, j);
    return std::min(sim.absolute, sim.relative);
  }
};

} // namespace rb_coverage
