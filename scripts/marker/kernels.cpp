#include "kernels.h"
#include "../../src/impl/rb_tasks.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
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

// Row order within a cluster is deterministic across thread counts.
void core_moments(const CoreRows &index, int d, const float *x, const uint64_t *lengths,
                  int threads, float *mass, float *sums, float *squares,
                  double *measured, float *occupancy) {
  rb_tasks::dynamic(index.size(), threads, [&](int b) {
    const size_t start = size_t(b) * d;
    float *s = sums + start, *ss = squares + start;
    double me = 0.;
    float m = 0.f, n = 0.f;
    for (int64_t p = index.offsets[b]; p < index.offsets[b + 1]; ++p) {
      const int64_t i = index.rows[p];
      const float w = length_weight(lengths[i]);
      m += w;
      n += 1.f;
      me += double(w) * (2500. / lengths[i]);
#pragma omp simd
      for (int q = 0; q < d; ++q) {
        const float v = x[i * d + q], square = v * v;
        s[q] += w * v;
        ss[q] += w * square;
      }
    }
    mass[b] = m;
    occupancy[b] = n;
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

double row_score(int d, const float *x, const float *mean, const float *variance,
                 const float *noise, uint64_t length, Observation mode, double *terms) {
  const double measurement = 2500. / length;
  int q = 0;
#ifdef RB_VECTOR_LOG
  if (mode == Observation::Query && __builtin_cpu_supports("avx2"))
    q = rb_log_terms(d, x, mean, variance, noise, measurement, terms);
#endif
  for (; q < d; ++q) {
    const float delta = x[q] - mean[q];
    const double eta = measurement * noise[q];
    const double extra = mode == Observation::Core ? eta : 0.;
    const double sq = mode == Observation::Core ? double(delta) * delta : double(delta * delta);
    terms[q] = gaussian_term(sq + extra, variance[q] + eta + extra);
  }
  double comp = 0., coverage = 0.;
  for (int j = 0; j < 32; ++j) comp += terms[j];
  for (int j = 32; j < d; ++j) coverage += terms[j];
  return balanced_score(comp, coverage, d);
}

void rb_score_block(int64_t n, int d, int k, const int32_t *rows, const float *x,
                    const uint64_t *lengths, const int32_t *candidates, const float *means,
                    const float *intrinsic, const float *noise, double *terms, float *scores) {
  for (int64_t r = 0; r < n; ++r) {
    const int64_t i = rows[r];
    for (int j = 0; j < k; ++j) {
      const int64_t b = candidates[r * k + j];
      scores[r * k + j] = b < 0 ? -std::numeric_limits<float>::infinity()
          : row_score(d, x + i * d, means + b * d, intrinsic + b * d, noise,
                      lengths[i], Observation::Query, terms);
    }
  }
}
} // namespace rb_marker
