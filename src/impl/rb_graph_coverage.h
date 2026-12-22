#pragma once

#include "rb_coverage.h"
#include <utility>

namespace rb_coverage {

// Only long contigs participate in graph normalization. Reuse the all-read
// roots from refinement, but take MAPQ magnitudes from unscaled depths.
class GraphCoverage {
  const float *raw, *features;
  int samples;
  std::vector<double> factors;
  std::vector<float> mapq_roots, ranks;

  double relative(size_t i, size_t j) const {
    const size_t x = i * 2 * samples, y = j * 2 * samples;
    if (uses_ranks(samples))
      return mean_rank_similarity(ranks.data() + x, ranks.data() + y, samples);
    return .5 * (weighted_jaccard(raw + x, raw + y, samples) +
                 weighted_jaccard(raw + x + samples, raw + y + samples, samples));
  }

public:
  GraphCoverage(const float *depth, const float *prepared, size_t n, int m)
      : raw(depth), features(prepared), samples(m), factors(2 * m), mapq_roots(n * m) {
    if (!n) return;
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < factors.size(); ++j)
        factors[j] += raw[i * 2 * m + j];
    for (double &factor : factors) {
      const double mean = factor / n;
      factor = mean > 1e-12 ? std::sqrt(1. / mean) : 0.;
    }
    if (uses_ranks(m)) ranks.resize(n * 2 * m);
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < n; ++i) {
      const float *row = raw + i * 2 * m;
      for (int j = 0; j < m; ++j) mapq_roots[i * m + j] = std::sqrt(row[m + j]);
      if (uses_ranks(m)) {
        float *out = ranks.data() + i * 2 * m;
        project_ranks(row, out, m);
        project_ranks(prepared + i * 2 * m + m, out + m, m);
      }
    }
  }

  std::pair<double, double> normalized(size_t i, size_t j) const {
    return {features[i * 2 * samples + j] * factors[j],
            mapq_roots[i * samples + j] * factors[samples + j]};
  }

  double absolute(size_t i, size_t j) const {
    return mean_absolute_similarity(features + i * 2 * samples, features + j * 2 * samples,
                                    mapq_roots.data() + i * samples, mapq_roots.data() + j * samples,
                                    factors.data(), samples);
  }

  Similarity compare(size_t i, size_t j) const {
    return {absolute(i, j), relative(i, j)};
  }

  double edge_weight(size_t i, size_t j) const {
    const int d = 2 * samples;
    // Empty profiles agree in both Jaccard terms but cannot support an edge.
    if (!uses_ranks(samples) && !observed(raw + i * d, d) && !observed(raw + j * d, d)) return 0.;
    const auto sim = compare(i, j);
    return std::min(sim.absolute, sim.relative);
  }
};

} // namespace rb_coverage
