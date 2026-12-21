#pragma once

#include "rb_rank_screen.h"

namespace rb_coverage {

// Only long contigs participate in graph normalization. Reuse the all-read
// roots from refinement, but take MAPQ magnitudes from unscaled depths.
class GraphCoverage {
  const float *features;
  int samples;
  std::vector<double> factors;
  std::vector<float> mapq_roots, ranks;

public:
  GraphCoverage(const float *raw, const float *prepared, size_t n, int m, PackedRanks &screen)
      : features(prepared), samples(m), factors(uses_ranks(m) ? 2 * m : m) {
    for (size_t i = 0; i < n; ++i)
      for (size_t j = 0; j < factors.size(); ++j)
        factors[j] += raw[i * 2 * m + j];
    for (double &factor : factors) {
      const double mean = factor / n;
      factor = mean > 1e-12 ? std::sqrt(1. / mean) : 0.;
    }
    if (!uses_ranks(m)) return;
    ranks.resize(n * 2 * m);
    mapq_roots.resize(n * m);
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t i = 0; i < n; ++i) {
      const float *row = raw + i * 2 * m;
      for (int j = 0; j < m; ++j) mapq_roots[i * m + j] = std::sqrt(row[m + j]);
      // Preserve raw all-read ties and the existing stabilized MAPQ transform.
      screen.project_row(i, row, prepared + i * 2 * m + m, ranks.data() + i * 2 * m);
    }
  }

  const float *rank_rows() const { return ranks.data(); }

  Similarity compare(size_t i, size_t j) const {
    const int m = samples;
    const float *x = features + i * 2 * m, *y = features + j * 2 * m;
    double a = 0.;
    for (int k = 0; k < m; ++k) a += absolute_term(x[k], y[k], factors[k]);
    if (!uses_ranks(m)) {
      Ratios ratios;
      for (int k = m; k < 2 * m; ++k) ratios.add(x[k], y[k]);
      return {absolute_similarity(a, m), ratios.similarity()};
    }
    double u = 0.;
    for (int k = 0; k < m; ++k)
      u += absolute_term(mapq_roots[i * m + k], mapq_roots[j * m + k], factors[m + k]);
    const double absolute = .5 * (absolute_similarity(a, m) + absolute_similarity(u, m));
    return {absolute, mean_rank_similarity(ranks.data() + i * 2 * m, ranks.data() + j * 2 * m, m)};
  }

  double edge_weight(size_t i, size_t j) const {
    const int d = 2 * samples;
    if (!observed(features + i * d, d) && !observed(features + j * d, d)) return 0.;
    const auto sim = compare(i, j);
    return std::min(sim.absolute, sim.relative);
  }
};

} // namespace rb_coverage
