#pragma once

#include "rb_rank_screen.h"

namespace rb_coverage {

// Only long contigs participate in graph normalization. Reuse the all-read
// roots from refinement, but take MAPQ magnitudes from unscaled depths.
class GraphCoverage {
  const float *raw, *features;
  int samples;
  std::vector<double> factors;
  std::vector<float> mapq_roots, ranks;

public:
  GraphCoverage(const float *depth, const float *prepared, size_t n, int m, PackedRanks &screen)
      : raw(depth), features(prepared), samples(m), factors(2 * m), mapq_roots(n * m) {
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
      if (uses_ranks(m))
        screen.project_row(i, row, prepared + i * 2 * m + m, ranks.data() + i * 2 * m);
    }
  }

  const float *rank_rows() const { return ranks.data(); }

  Similarity compare(size_t i, size_t j) const {
    const int m = samples;
    const size_t x = i * 2 * m, y = j * 2 * m;
    const double a = absolute_similarity(features + x, features + y, factors.data(), m);
    const double u = absolute_similarity(mapq_roots.data() + i * m, mapq_roots.data() + j * m,
                                         factors.data() + m, m);
    const double relative = uses_ranks(m)
        ? mean_rank_similarity(ranks.data() + x, ranks.data() + y, m)
        : .5 * (ratio_similarity(raw + x, raw + y, m) +
                ratio_similarity(raw + x + m, raw + y + m, m));
    return {.5 * (a + u), relative};
  }

  double edge_weight(size_t i, size_t j) const {
    const int d = 2 * samples;
    if (!observed(raw + i * d, d) && !observed(raw + j * d, d)) return 0.;
    const auto sim = compare(i, j);
    return std::min(sim.absolute, sim.relative);
  }
};

} // namespace rb_coverage
