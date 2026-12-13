#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>

namespace rb_distance {
struct Choice {
  int core = -1;
  double best = -std::numeric_limits<double>::infinity();
  double second = -std::numeric_limits<double>::infinity();

  void offer(size_t index, double score) {
    if (score > best) {
      second = best;
      best = score;
      core = int(index);
    } else if (score > second) {
      second = score;
    }
  }
};

constexpr size_t queries = 4;
#if defined(__AVX512F__)
constexpr size_t width = 32;
#else
constexpr size_t width = 16;
#endif

// Each tile is [sample][core], including a tightly packed final partial tile.
inline size_t offset(size_t c, size_t k, size_t samples, size_t count) {
  const size_t first = c / width * width;
  return first * samples + k * std::min(width, count - first) + (c - first);
}
} // namespace rb_distance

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

// A fixed trip count lets the compiler retain all sixteen accumulators
// across samples. Handle the last short tile without padding its rows.
inline void dot_tile(const double *query, const double *tile, size_t samples,
                     __m512d (&sums)[queries][width / 8]) {
  for (size_t k = 0; k < samples; ++k) {
    for (size_t b = 0; b < width / 8; ++b) {
      const __m512d v = _mm512_loadu_pd(tile + k * width + 8 * b);
      for (size_t r = 0; r < queries; ++r)
        sums[r][b] = _mm512_fmadd_pd(_mm512_set1_pd(query[r * samples + k]), v, sums[r][b]);
    }
  }
}

// Compare four contigs with the same 32 cores. Each sample of each core
// is loaded once, with the original order of fused additions per dot.
// Only scores above the current runner-up can alter the decision. Visit
// those lanes in ascending order to preserve both ties and the winning ID.
inline void best_batch(const double *query, const double *packed, const double *denom,
                       size_t samples, size_t cores, size_t exclude, Choice *choices) {
  const __m512d zero = _mm512_setzero_pd();
  const __m512d one = _mm512_set1_pd(1.);
  const __m512d minus_one = _mm512_set1_pd(-1.);
  for (size_t first = 0; first < cores; first += width) {
    const size_t size = std::min(width, cores - first);
    const double *tile = packed + first * samples;
    __m512d sums[queries][width / 8];
    for (auto &row : sums)
      for (auto &v : row) v = zero;
    if (size == width) {
      dot_tile(query, tile, samples, sums);
    } else {
      for (size_t b = 0; b < size / 8; ++b) {
        for (size_t k = 0; k < samples; ++k) {
          const __m512d v = _mm512_loadu_pd(tile + k * size + 8 * b);
          for (size_t r = 0; r < queries; ++r)
            sums[r][b] = _mm512_fmadd_pd(_mm512_set1_pd(query[r * samples + k]), v, sums[r][b]);
        }
      }
    }
    for (size_t b = 0; b < size / 8; ++b) {
      const size_t c = first + 8 * b;
      const __m512d d = _mm512_loadu_pd(denom + c);
      __mmask8 valid = _mm512_cmp_pd_mask(d, zero, _CMP_GT_OQ);
      if (exclude >= c && exclude < c + 8) valid &= ~(1u << (exclude - c));
      for (size_t r = 0; r < queries; ++r) {
        const __m512d score = _mm512_maskz_div_pd(valid, sums[r][b], d);
        const __m512d clipped = _mm512_max_pd(minus_one, _mm512_min_pd(score, one));
        unsigned mask = _mm512_mask_cmp_pd_mask(
            valid, clipped, _mm512_set1_pd(choices[r].second), _CMP_GT_OQ);
        if (!mask) continue;
        alignas(64) double values[8];
        _mm512_store_pd(values, clipped);
        while (mask) {
          const unsigned lane = __builtin_ctz(mask);
          choices[r].offer(c + lane, values[lane]);
          mask &= mask - 1;
        }
      }
    }
    for (size_t c = size / 8 * 8; c < size; ++c) {
      if (first + c == exclude || !(denom[first + c] > 0.)) continue;
      for (size_t r = 0; r < queries; ++r) {
        double dot = 0.;
        for (size_t k = 0; k < samples; ++k)
          dot += query[r * samples + k] * tile[k * size + c];
        choices[r].offer(first + c, std::max(-1., std::min(1., dot / denom[first + c])));
      }
    }
  }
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

#ifndef __AVX512F__
namespace rb_distance {
// Score four queries against the same tile. Keep each dot in input order,
// consume scores immediately and visit tied cores in their original order.
#ifdef RB_DISTANCE_DISPATCH
__attribute__((target_clones("avx2", "default")))
#endif
inline void best_batch(const double *query, const double *packed, const double *denom,
                       size_t samples, size_t cores, size_t exclude, Choice *choices) {
  for (size_t c = 0; c < cores; c += width) {
    const size_t size = std::min(width, cores - c);
    const double *tile = packed + c * samples;
    double sums[queries][width]{};
    if (size == width) {
      for (size_t k = 0; k < samples; ++k) {
        const double *row = tile + k * width;
#pragma omp simd
        for (size_t j = 0; j < width; ++j) {
          for (size_t r = 0; r < queries; ++r)
            sums[r][j] += query[r * samples + k] * row[j];
        }
      }
    } else {
      for (size_t k = 0; k < samples; ++k)
        for (size_t j = 0; j < size; ++j)
          for (size_t r = 0; r < queries; ++r)
            sums[r][j] += query[r * samples + k] * tile[k * size + j];
    }
    for (size_t j = 0; j < size; ++j) {
      if (c + j == exclude || !(denom[c + j] > 0.)) continue;
      for (size_t r = 0; r < queries; ++r)
        choices[r].offer(c + j, std::max(-1.0, std::min(1.0, sums[r][j] / denom[c + j])));
    }
  }
}
} // namespace rb_distance
#endif
