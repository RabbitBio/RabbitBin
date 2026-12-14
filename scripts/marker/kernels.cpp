#include "kernels.h"
#include "../../src/impl/rb_tasks.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <omp.h>
#include <vector>
#if defined(__x86_64__) && defined(__GLIBC__) && (defined(__GNUC__) || defined(__clang__)) &&      \
    !defined(RB_MARKER_NO_SIMD)
#if __GLIBC_PREREQ(2, 22)
#define RB_VECTOR_LOG 1
#include <immintrin.h>
extern "C" __attribute__((target("avx2"))) __m256d _ZGVdN4v_log(__m256d);
#endif
#endif

namespace rb_marker {
static void rb_prefix_counts(int k, int chunks, std::vector<int64_t> &offsets,
                             std::vector<int64_t> &cursor) {
  for (int b = 0; b < k; ++b) {
    int64_t pos = offsets[b];
    for (int c = 0; c < chunks; ++c) {
      auto &count = cursor[size_t(c) * k + b];
      int64_t next = pos + count;
      count = pos;
      pos = next;
    }
    offsets[b + 1] = pos;
  }
}

CoreRows::CoreRows(int n, int k, const int32_t *labels, int threads) : offsets(k + 1) {
  if (!k) return;
  const int chunks = std::max(1, std::min(threads, n / k));
  std::vector<int64_t> cursor(size_t(k) * chunks);
  rb_tasks::each(chunks, threads, [&](int c) {
    auto *counts = cursor.data() + size_t(c) * k;
    for (int64_t i = int64_t(n) * c / chunks; i < int64_t(n) * (c + 1) / chunks; ++i)
      if (labels[i] >= 0) ++counts[labels[i]];
  });
  rb_prefix_counts(k, chunks, offsets, cursor);
  rows.resize(offsets[k]);
  rb_tasks::each(chunks, threads, [&](int c) {
    auto *where = cursor.data() + size_t(c) * k;
    for (int64_t i = int64_t(n) * c / chunks; i < int64_t(n) * (c + 1) / chunks; ++i)
      if (labels[i] >= 0) rows[where[labels[i]]++] = int32_t(i);
  });
}

// Leave-parent-out calibration uses double sums and float squares.
void calibration_moments(const CoreRows &index, int d, const float *x, const double *weights,
                         int threads, double *mass, double *sums, double *squares) {
  const auto &offsets = index.offsets;
  const auto &rows = index.rows;
  rb_tasks::dynamic(index.size(), threads, [&](int b) {
    double *s = sums + int64_t(b) * d;
    double *ss = squares + int64_t(b) * d;
    double m = 0.;
    for (int64_t p = offsets[b]; p < offsets[b + 1]; ++p) {
      const int64_t i = rows[p];
      const double w = weights[i];
      m += w;
      for (int q = 0; q < d; ++q) {
        const float v = x[i * d + q], squared = v * v;
        s[q] += double(v) * w;
        ss[q] += double(squared) * w;
      }
    }
    mass[b] = m;
  });
}

namespace {
#ifdef RB_VECTOR_LOG
// Each SIMD lane accumulates a single feature in ascending input order.
// Keep up to four vectors per moment in registers across all linked rows.
template <int packs>
__attribute__((target("avx512f")))
void core_column(const int32_t *rows, const float *weights, int64_t begin, int64_t end, const float *x, int d,
                 const double *measurement, float &mass, float &occupancy, double &measured,
                 float *s, float *ss) {
  const __mmask16 tail = (1u << (d - (packs - 1) * 16)) - 1;
  __m512 sum[packs], square[packs];
  for (int q = 0; q < packs; ++q) {
    const __mmask16 mask = q + 1 == packs ? tail : 0xffff;
    sum[q] = _mm512_maskz_loadu_ps(mask, s + q * 16);
    square[q] = _mm512_maskz_loadu_ps(mask, ss + q * 16);
  }
  float m = 0.f, oc = 0.f;
  double me = 0.;
  for (int64_t p = begin; p < end; ++p) {
    if (p + 12 < end) {
      const int64_t next = rows[p + 12];
      __builtin_prefetch(measurement + next, 0, 1);
      for (int q = 0; q < packs; ++q)
        __builtin_prefetch(x + next * d + q * 16, 0, 1);
    }
    const int64_t i = rows[p];
    const float w = weights[i];
    m += w;
    oc += 1.f;
    me += double(w) * measurement[i];
    const __m512 weight = _mm512_set1_ps(w);
    for (int q = 0; q < packs; ++q) {
      const __mmask16 mask = q + 1 == packs ? tail : 0xffff;
      const __m512 v = _mm512_maskz_loadu_ps(mask, x + i * d + q * 16);
      const __m512 sq = _mm512_mul_ps(v, v);
      sum[q] = _mm512_add_ps(sum[q], _mm512_mul_ps(weight, v));
      square[q] = _mm512_add_ps(square[q], _mm512_mul_ps(weight, sq));
    }
  }
  mass = m;
  occupancy = oc;
  measured = me;
  for (int q = 0; q < packs; ++q) {
    const __mmask16 mask = q + 1 == packs ? tail : 0xffff;
    _mm512_mask_storeu_ps(s + q * 16, mask, sum[q]);
    _mm512_mask_storeu_ps(ss + q * 16, mask, square[q]);
  }
}
#endif
} // namespace

void core_moments(const CoreRows &index, int d, const float *x, const float *weights,
                  const double *measurement, int threads, float *mass, float *sums,
                  float *squares, double *measured, float *occupancy) {
  const auto &offsets = index.offsets;
  const auto *rows = index.rows.data();
  rb_tasks::dynamic(index.size(), threads, [&](int b) {
    float *s = sums + int64_t(b) * d;
    float *ss = squares + int64_t(b) * d;
#ifdef RB_VECTOR_LOG
    if (d > 0 && d <= 64 && __builtin_cpu_supports("avx512f")) {
      const auto accumulate = d <= 16 ? core_column<1> : d <= 32 ? core_column<2> :
                              d <= 48 ? core_column<3> : core_column<4>;
      accumulate(rows, weights, offsets[b], offsets[b + 1], x, d, measurement,
                 mass[b], occupancy[b], measured[b], s, ss);
      return;
    }
#endif
    float m = 0.f, oc = 0.f;
    double me = 0.;
    for (int64_t p = offsets[b]; p < offsets[b + 1]; ++p) {
#if defined(__GNUC__) || defined(__clang__)
      // Indices are sequential, but feature rows can be far apart on either
      // socket. Fetch the next rows while accumulating the current one.
      if (p + 12 < offsets[b + 1]) {
        const int64_t next = rows[p + 12];
        __builtin_prefetch(measurement + next, 0, 1);
        for (int q = 0; q < d; q += 16)
          __builtin_prefetch(x + next * d + q, 0, 1);
      }
#endif
      const int64_t i = rows[p];
      const float w = weights[i];
      m += w;
      oc += 1.f;
      me += double(w) * measurement[i];
#pragma omp simd
      for (int q = 0; q < d; ++q) {
        const float v = x[i * d + q], sq = v * v;
        s[q] += w * v;
        ss[q] += w * sq;
      }
    }
    mass[b] = m;
    occupancy[b] = oc;
    measured[b] = me;
  });
}

#ifdef RB_VECTOR_LOG
// glibc's vector log uses an AVX2 ABI. Dispatch outside the vector loop so
// the rest of this shared library can run on machines without AVX2.
__attribute__((target("avx2"))) static int rb_log_terms(int d, const float *x, const float *means,
                                                        const float *intrinsic, const float *noise,
                                                        double measurement, double *terms) {
  int q = 0;
  const __m256d measure = _mm256_set1_pd(measurement);
  for (; q + 4 <= d; q += 4) {
    const __m128 delta = _mm_sub_ps(_mm_loadu_ps(x + q), _mm_loadu_ps(means + q));
    const __m256d squared = _mm256_cvtps_pd(_mm_mul_ps(delta, delta));
    const __m256d variance =
        _mm256_add_pd(_mm256_cvtps_pd(_mm_loadu_ps(intrinsic + q)),
                      _mm256_mul_pd(measure, _mm256_cvtps_pd(_mm_loadu_ps(noise + q))));
    const __m256d term =
        _mm256_mul_pd(_mm256_set1_pd(-.5),
                      _mm256_add_pd(_ZGVdN4v_log(variance), _mm256_div_pd(squared, variance)));
    _mm256_storeu_pd(terms + q, term);
  }
  return q;
}
#endif

void rb_score_block(int64_t n, int d, int k, const int32_t *rows, const float *x,
                   const uint64_t *lengths, const int32_t *candidates, const float *means,
                   const float *intrinsic, const float *noise, double *terms, float *scores) {
#ifdef RB_VECTOR_LOG
  const bool vector_log = __builtin_cpu_supports("avx2");
#endif
  for (int64_t r = 0; r < n; ++r) {
    const int64_t i = rows[r];
    const double measurement = 2500. / lengths[i];
    for (int j = 0; j < k; ++j) {
      const int label = candidates[r * k + j];
      if (label < 0) {
        scores[r * k + j] = -std::numeric_limits<float>::infinity();
        continue;
      }
      double comp = 0., coverage = 0.;
      int q = 0;
#ifdef RB_VECTOR_LOG
      if (vector_log)
        q = rb_log_terms(d, x + i * d, means + int64_t(label) * d, intrinsic + int64_t(label) * d,
                         noise, measurement, terms);
#endif
      for (; q < d; ++q) {
        const float delta = x[i * d + q] - means[int64_t(label) * d + q];
        const float squared = delta * delta;
        const double variance = intrinsic[int64_t(label) * d + q] + measurement * noise[q];
        terms[q] = -.5 * (std::log(variance) + squared / variance);
      }
      // Preserve the scalar summation order, including the composition/coverage
      // boundary. Only independent logarithms use the platform vector library.
      for (int t = 0; t < std::min(d, 32); ++t)
        comp += terms[t];
      for (int t = 32; t < d; ++t)
        coverage += terms[t];
      scores[r * k + j] = 16. * (comp / 32. + coverage / (d - 32));
    }
  }
}
} // namespace rb_marker
