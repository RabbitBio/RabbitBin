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
  std::vector<uint8_t> valid;

  const float *roots(size_t i, int block) const {
    return features + (i * DepthLayout::blocks + block) * samples;
  }

  double relative(size_t i, size_t j) const {
    const size_t x = i * 2 * samples, y = j * 2 * samples;
    if (uses_ranks(samples))
      return mean_rank_similarity(ranks.data() + x, ranks.data() + y, samples);
    const double regular = weighted_jaccard(raw + x, raw + y, samples);
    return .5 * (regular + weighted_jaccard(raw + x + samples, raw + y + samples, samples));
  }

public:
  GraphCoverage(const float *depth, const float *prepared, size_t n, int m)
      : raw(depth), features(prepared), samples(m), factors(2 * m), valid(n) {
    if (!n) return;
    // All long contigs contribute to the sample means, even if isolated.
    const int d = DepthLayout::blocks * m;
    for (size_t i = 0; i < n; ++i) {
      const float *row = raw + i * 2 * m;
      for (size_t j = 0; j < factors.size(); ++j) factors[j] += row[j];
      valid[i] = depth_informative(features + i * d, d);
    }
    for (double &factor : factors) {
      const double mean = factor / n;
      factor = mean > 1e-12 ? std::sqrt(1. / mean) : 0.;
    }
    if (!uses_ranks(m)) return;

    // Rank the two raw profiles separately so transforms cannot introduce ties.
    ranks.resize(n * 2 * m);
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < n; ++i) {
      if (!valid[i]) continue;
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

  bool eligible(size_t i) const { return valid[i]; }

  double absolute(size_t i, size_t j) const {
    return absolute_similarity(roots(i, DepthLayout::all_root), roots(j, DepthLayout::all_root),
                               roots(i, DepthLayout::mapq_root), roots(j, DepthLayout::mapq_root),
                               factors.data(), samples);
  }

  Similarity compare(size_t i, size_t j) const {
    if (!eligible(i) || !eligible(j)) return {};
    return {absolute(i, j), relative(i, j)};
  }

  double edge_weight(size_t i, size_t j) const {
    const auto sim = compare(i, j);
    return std::min(sim.absolute, sim.relative);
  }
};

} // namespace rb_coverage
