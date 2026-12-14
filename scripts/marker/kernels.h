#pragma once
#include <cstdint>
#include <algorithm>
#include <cmath>
#include <vector>

namespace rb_marker {
// Each contig has exactly one label or is unassigned. Preserve input order
// within a core for both parameter estimation and calibration.
struct CoreRows {
  std::vector<int64_t> offsets;
  std::vector<int32_t> rows;
  CoreRows(int n, int k, const int32_t *labels, int threads);
  int size() const { return int(offsets.size()) - 1; }
};

inline double length_weight(uint64_t bp) { return std::min(bp / 2500., 20.); }
inline double gaussian_term(double squared, double variance) {
  return -.5 * (std::log(variance) + squared / variance);
}
inline double balanced_score(double comp, double coverage, int d) {
  return 16. * (comp / 32. + coverage / (d - 32));
}

void core_moments(const CoreRows &index, int d, const float *x, const uint64_t *lengths,
                  int threads, float *mass, float *sums, float *squares,
                  double *measured, float *occupancy);

// A query and a core member use the same model. For a core member the
// expected score integrates one extra error draw of the same variance.
enum class Observation { Query, Core };
double row_score(int d, const float *x, const float *mean, const float *variance,
                 const float *noise, uint64_t length, Observation mode, double *terms);

// Serial kernel for a caller that owns a disjoint row range and d scratch terms.
void rb_score_block(int64_t n, int d, int k, const int32_t *rows, const float *x,
                    const uint64_t *lengths, const int32_t *candidates, const float *means,
                    const float *intrinsic, const float *noise, double *terms, float *scores);
} // namespace rb_marker
