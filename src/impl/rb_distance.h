#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>

#if defined(__AVX512F__)
#include <immintrin.h>

namespace rb_distance {
// The native distance loop consumes 16 coordinates at a time. Retain
// the four independent chains of its remainder and their pairwise sum.
// A float difference squared in double is exact, including with FMA.
inline double squared_tail(const float *a, const float *b, size_t d, double sum) {
  size_t i = 0;
  __m256d acc = _mm256_setzero_pd();
  for (; i + 4 <= d; i += 4) {
    const __m128 diff = _mm_sub_ps(_mm_loadu_ps(a + i), _mm_loadu_ps(b + i));
    const __m256d v = _mm256_cvtps_pd(diff);
    acc = _mm256_fmadd_pd(v, v, acc);
  }
  const __m256d pairs = _mm256_hadd_pd(acc, acc);
  sum += _mm_cvtsd_f64(_mm256_castpd256_pd128(pairs)) +
         _mm_cvtsd_f64(_mm256_extractf128_pd(pairs, 1));
  for (; i < d; ++i) {
    const double v = a[i] - b[i];
    sum += v * v;
  }
  return sum;
}
} // namespace rb_distance

#elif defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define RB_DISTANCE_DISPATCH
#include <immintrin.h>

namespace rb_distance {
// Dispatch once per Lloyd iteration. Subtraction is in float. The four
// double accumulators and the final pairwise reduction match rb_sqdist.
__attribute__((target("avx2"))) inline bool assign(const float *x, size_t n, size_t d,
                                                   const float *centers, int k, int *labels) {
  bool changed = false;
  for (size_t r = 0; r < n; ++r) {
    const float *row = x + r * d;
    double best = std::numeric_limits<double>::infinity();
    int label = 0;
    for (int c = 0; c < k; ++c) {
      const float *center = centers + size_t(c) * d;
      __m256d sums = _mm256_setzero_pd();
      size_t j = 0;
      for (; j + 4 <= d; j += 4) {
        const __m128 delta = _mm_sub_ps(_mm_loadu_ps(row + j), _mm_loadu_ps(center + j));
        const __m256d v = _mm256_cvtps_pd(delta);
        sums = _mm256_add_pd(sums, _mm256_mul_pd(v, v));
      }
      const __m256d pairs = _mm256_hadd_pd(sums, sums);
      double dist = _mm_cvtsd_f64(_mm256_castpd256_pd128(pairs)) +
                    _mm_cvtsd_f64(_mm256_extractf128_pd(pairs, 1));
      for (; j < d; ++j) {
        const double v = row[j] - center[j];
        dist += v * v;
      }
      if (dist < best) {
        best = dist;
        label = c;
      }
    }
    changed |= labels[r] != label;
    labels[r] = label;
  }
  return changed;
}

} // namespace rb_distance
#endif
