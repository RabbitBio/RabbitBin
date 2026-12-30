#pragma once

#include "rb_coverage.h"
#include <utility>

namespace rb_coverage {

// Graph normalization uses only long contigs. Raw rows have two channels,
// while prepared rows contain both the root and the root share of each.
class GraphCoverage {
  const float *raw, *features;
  int samples;
  std::vector<double> factors;
  std::vector<float> ranks;

  const float *roots(size_t i, int block) const {
    return features + (i * DepthLayout::blocks + block) * samples;
  }

  double relative(size_t i, size_t j) const {
    const size_t x = i * 2 * samples, y = j * 2 * samples;
    if (uses_ranks(samples))
      return mean_rank_similarity(ranks.data() + x, ranks.data() + y, samples);
    return .5 * (weighted_jaccard(raw + x, raw + y, samples) +
                 weighted_jaccard(raw + x + samples, raw + y + samples, samples));
  }

public:
  GraphCoverage(const float *depth, const float *prepared, size_t n, int m)
      : raw(depth), features(prepared), samples(m), factors(2 * m) {
    if (!n) return;
    double prior = 0.;
    for (size_t i = 0; i < n; ++i) {
      const float *row = raw + i * 2 * m;
      for (size_t j = 0; j < factors.size(); ++j) factors[j] += row[j];
      if (uses_ranks(m))
        for (int j = m; j < 2 * m; ++j) prior += row[j];
    }
    for (double &factor : factors) {
      const double mean = factor / n;
      factor = mean > 1e-12 ? std::sqrt(1. / mean) : 0.;
    }
    if (!uses_ranks(m)) return;

    // Keep the graph's stabilized MAPQ transform, including rounding before
    // ranking. Using the unregularized shares here can change tied ranks.
    prior /= n;
    prior /= m;
    ranks.resize(n * 2 * m);
#pragma omp parallel
    {
      std::vector<float> stabilized(m);
#pragma omp for schedule(dynamic, 64)
      for (size_t i = 0; i < n; ++i) {
        const float *row = raw + i * 2 * m;
        const double total = std::accumulate(row + m, row + 2 * m, prior);
        if (total > 0.) {
#pragma omp simd
          for (int j = 0; j < m; ++j) stabilized[j] = float(std::sqrt(row[m + j] / total));
        } else {
          std::fill(stabilized.begin(), stabilized.end(), 0.f);
        }
        float *out = ranks.data() + i * 2 * m;
        project_ranks(row, out, m);
        project_ranks(stabilized.data(), out + m, m);
      }
    }
  }

  std::pair<double, double> normalized(size_t i, size_t j) const {
    return {roots(i, DepthLayout::all_root)[j] * factors[j],
            roots(i, DepthLayout::mapq_root)[j] * factors[samples + j]};
  }

  double absolute(size_t i, size_t j) const {
    return mean_absolute_similarity(roots(i, DepthLayout::all_root), roots(j, DepthLayout::all_root),
                                    roots(i, DepthLayout::mapq_root), roots(j, DepthLayout::mapq_root),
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
