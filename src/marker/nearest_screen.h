#pragma once

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)) && !defined(RB_MARKER_NO_SIMD)
#include <algorithm>
#include <cstdint>
#include <immintrin.h>
#include <limits>
#include <vector>
#define RB_MARKER_AVX512

namespace rb_marker {

// Screen a block of queries with ||c||² - 2 x·c. The omitted ||x||² is
// constant across centres. Recompute all contenders by direct subtraction
// in the original dimension order before deciding the nearest neighbours.
class NearestScreen {
  int dims = 0, stride = 0;
  std::vector<float> norms, by_row;
  float largest = 0.f;
  static constexpr float cap = 1.e30f;
  static constexpr int max_dims = 128;

public:
  static constexpr int batch = 4, width = 32;

  NearestScreen(const float *centers, int count, int d) {
    if (count < 256 || d < 8 || d > max_dims || !__builtin_cpu_supports("avx512f")) return;
    dims = d;
    stride = (count + width - 1) / width * width;
    norms.assign(stride, std::numeric_limits<float>::infinity());
    by_row.resize(size_t(count) * d);
    for (int c = 0; c < count; ++c) {
      float norm = 0.f;
      const float *tile = centers + size_t(c / width) * width * d;
      for (int j = 0; j < d; ++j) {
        const float v = tile[j * width + c % width];
        by_row[size_t(c) * d + j] = v;
        norm += v * v;
      }
      if (!(norm <= cap)) {
        stride = 0;
        return;
      }
      norms[c] = norm;
      largest = std::max(largest, norm);
    }
  }

  size_t scratch_size() const { return size_t(batch) * stride; }

  float distance(int c, const float *x) const {
    const float *y = by_row.data() + size_t(c) * dims;
    float sum = 0.f;
    for (int j = 0; j < dims; ++j) {
      const float delta = y[j] - x[j];
      sum += delta * delta;
    }
    return sum;
  }

  // Write one 32-bit mask per tile per query. Nonfinite inputs and dense
  // ties go through the original ordered scan.
  __attribute__((target("avx512f")))
  bool candidates(const float *centers, const float *x, float *scores, uint32_t *masks) const {
    float slack[batch];
    // Reuse each broadcast operand across all centre tiles.
    float scaled[batch][max_dims];
    for (int r = 0; r < batch; ++r) {
      float norm = 0.f;
      for (int j = 0; j < dims; ++j) {
        const float v = x[r * dims + j];
        scaled[r][j] = -2.f * v;
        norm += v * v;
      }
      if (!(norm <= cap)) return false;
      // 2 sum |x_j c_j| <= ||x||² + ||c||². With u = epsilon/2,
      // the norm plus the FMA chain incurs at most gamma(2d+2)
      // times twice this bound, gamma(n) = nu/(1-nu). The direct
      // distance incurs at most gamma(d+3) times twice the bound.
      // Cover both competitors, rounded norms and the final addition.
      // The small floor also covers subnormal products flushed to zero.
      slack[r] = 8.f * (dims + 4) * std::numeric_limits<float>::epsilon() *
                 (norm + largest) + 1.e-30f;
    }
    const int pitch = stride;
    const __m512 inf = _mm512_set1_ps(std::numeric_limits<float>::infinity());
    __m512 minima[batch] = {inf, inf, inf, inf};
    for (int c = 0; c < pitch; c += width) {
      __m512 lo[batch], hi[batch];
      for (int r = 0; r < batch; ++r) {
        lo[r] = _mm512_loadu_ps(norms.data() + c);
        hi[r] = _mm512_loadu_ps(norms.data() + c + 16);
      }
      const float *tile = centers + size_t(c) * dims;
      for (int j = 0; j < dims; ++j) {
        const __m512 a = _mm512_loadu_ps(tile + j * width);
        const __m512 b = _mm512_loadu_ps(tile + j * width + 16);
        for (int r = 0; r < batch; ++r) {
          const __m512 v = _mm512_set1_ps(scaled[r][j]);
          lo[r] = _mm512_fmadd_ps(v, a, lo[r]);
          hi[r] = _mm512_fmadd_ps(v, b, hi[r]);
        }
      }
      for (int r = 0; r < batch; ++r) {
        minima[r] = _mm512_min_ps(minima[r], _mm512_min_ps(lo[r], hi[r]));
        _mm512_storeu_ps(scores + r * pitch + c, lo[r]);
        _mm512_storeu_ps(scores + r * pitch + c + 16, hi[r]);
      }
    }
    int kept = 0;
    for (int r = 0; r < batch; ++r) {
      // Eight disjoint groups supply eight distinct witnesses. Their worst
      // minimum bounds the eighth closest centre, even with exact ties.
      const __m512 m = minima[r];
      const __m512 pairs = _mm512_min_ps(m, _mm512_shuffle_f32x4(m, m, 0x4e));
      const __m512 limit = _mm512_set1_ps(_mm512_reduce_max_ps(pairs) + slack[r]);
      for (int c = 0; c < pitch; c += width) {
        const float *p = scores + r * pitch + c;
        const uint32_t lo = _mm512_cmp_ps_mask(_mm512_loadu_ps(p), limit, _CMP_LE_OQ);
        const uint32_t hi = _mm512_cmp_ps_mask(_mm512_loadu_ps(p + 16), limit, _CMP_LE_OQ);
        const uint32_t bits = lo | (hi << 16);
        masks[(r * pitch + c) / width] = bits;
        kept += __builtin_popcount(bits);
      }
    }
    return kept <= batch * pitch / 8;
  }
};
} // namespace rb_marker
#endif
