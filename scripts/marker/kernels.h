#pragma once
#include <cstdint>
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

void core_moments(const CoreRows &index, int d, const float *x, const float *weights,
                  const double *measurement, int threads, float *mass, float *sums,
                  float *squares, double *measured, float *occupancy);
void calibration_moments(const CoreRows &index, int d, const float *x, const double *weights,
                         int threads, double *mass, double *sums, double *squares);

// Serial kernel for a caller that owns a disjoint row range and d scratch terms.
void rb_score_block(int64_t n, int d, int k, const int32_t *rows, const float *x,
                    const uint64_t *lengths, const int32_t *candidates, const float *means,
                    const float *intrinsic, const float *noise, double *terms, float *scores);
} // namespace rb_marker
