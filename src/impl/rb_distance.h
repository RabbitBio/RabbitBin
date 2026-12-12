#pragma once

#include <cstddef>
#include <limits>

// Baseline x86 builds can use wider vectors without changing the instruction
// set required by the executable. Keep the original native AVX-512 reductions
// and the generic loops on all other platforms.
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)) && !defined(__AVX512F__)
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

// Store complete tiles as [tile][sample][core]. Long profiles can stream
// contiguous rows without touching a new cache line per sample and query.
// Leave the last partial tile in its ordinary transposed layout.
constexpr size_t width = 16;
inline size_t offset(size_t c, size_t k, size_t samples, size_t count) {
  const size_t first = c / width * width;
  return first * samples + k * (count - first < width ? count - first : width) + (c - first);
}

// Independent cores occupy separate lanes. Accumulate each dot product in
// input sample order, keeping its partial sum in a register across samples.
__attribute__((target("avx2"))) inline size_t score(const double *q, const double *transposed,
                                                    size_t samples, size_t count, double *out) {
  size_t c = 0;
  for (; c + width <= count; c += width) {
    __m256d a = _mm256_setzero_pd(), b = a, e = a, f = a;
    for (size_t k = 0; k < samples; ++k) {
      const __m256d v = _mm256_set1_pd(q[k]);
      const double *row = transposed + c * samples + k * width;
      a = _mm256_add_pd(a, _mm256_mul_pd(v, _mm256_loadu_pd(row)));
      b = _mm256_add_pd(b, _mm256_mul_pd(v, _mm256_loadu_pd(row + 4)));
      e = _mm256_add_pd(e, _mm256_mul_pd(v, _mm256_loadu_pd(row + 8)));
      f = _mm256_add_pd(f, _mm256_mul_pd(v, _mm256_loadu_pd(row + 12)));
    }
    _mm256_storeu_pd(out + c, a);
    _mm256_storeu_pd(out + c + 4, b);
    _mm256_storeu_pd(out + c + 8, e);
    _mm256_storeu_pd(out + c + 12, f);
  }
  return c;
}
} // namespace rb_distance
#endif
