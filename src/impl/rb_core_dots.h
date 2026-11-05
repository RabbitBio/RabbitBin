#pragma once
#include <cstddef>

// Independent output columns share contiguous loads. Each dot product retains
// the scalar dimension order; there is no reassociation or platform-specific
// instruction selection. The compiler can vectorize the independent columns.
inline void rb_core_dots(const double *query, const double *transposed,
                         size_t dimension, size_t count, double *out) {
  size_t column = 0;
  for (; column + 8 <= count; column += 8) {
    double sums[8] = {};
    for (size_t k = 0; k < dimension; ++k) {
      const double *row = transposed + k * count + column;
      for (size_t lane = 0; lane < 8; ++lane)
        sums[lane] += query[k] * row[lane];
    }
    for (size_t lane = 0; lane < 8; ++lane) out[column + lane] = sums[lane];
  }
  for (; column < count; ++column) {
    double sum = 0.;
    for (size_t k = 0; k < dimension; ++k)
      sum += query[k] * transposed[k * count + column];
    out[column] = sum;
  }
}
