#pragma once

#include "rb_distance.h"
#include "rb_vnni.h"
#include <cmath>
#include <cstdint>
#include <vector>

#ifdef RB_RANK8_TARGET
#include <immintrin.h>

namespace rb_distance {

// Screen large, normalized recruitment searches. Only the original double
// dot can enter Choice. Calibration (with an excluded core) stays unchanged.
class RecruitScreen {
  struct alignas(64) Block {
    int8_t value[16][4];
  };
  static constexpr size_t max_samples = 128;
  size_t dims = 0, count = 0, groups = 0, stride = 0;
  std::vector<Block> blocks;
  std::vector<int32_t> bias;
  std::vector<float> scale;
  double max_error = 0.;

  // Precondition for the absolute dot error bound below. Reject degenerate
  // or exceptional vectors so the caller can use its ordinary scoring path.
  static double step(const double *x, size_t n) {
    double peak = 0., norm2 = 0.;
    for (size_t k = 0; k < n; ++k) {
      peak = std::max(peak, std::abs(x[k]));
      norm2 += x[k] * x[k];
    }
    return norm2 >= .99 && norm2 <= 1.01 ? peak / 127. : 0.;
  }
  static int code(double x) { return int(x + std::copysign(.5, x)); }

public:
  RecruitScreen(const double *sums, const double *denom, size_t samples, size_t cores) {
    if (samples < 8 || samples > max_samples || cores < 256 || !rb_has_rank8()) return;
    dims = samples;
    count = cores;
    groups = (dims + 3) / 4;
    stride = (count + 31) / 32 * 32;
    blocks.resize(stride / 16 * groups);
    bias.assign(stride, 0);
    scale.assign(stride, 0.f);
    double x[max_samples];
    for (size_t c = 0; c < count; ++c) {
      if (!(denom[c] > 0)) continue;
      for (size_t k = 0; k < dims; ++k) x[k] = sums[c * dims + k] / denom[c];
      const double s = step(x, dims);
      if (!s) {
        blocks.clear();
        return;
      }
      scale[c] = float(s);
      double err = 0.;
      for (size_t k = 0; k < dims; ++k) {
        const int v = code(x[k] / s);
        blocks[c / 16 * groups + k / 4].value[c % 16][k % 4] = int8_t(v);
        bias[c] -= 128 * v;
        const double delta = x[k] - v * s;
        err += delta * delta;
      }
      max_error = std::max(max_error, std::sqrt(err));
    }
  }

  struct Scratch {
    std::vector<float> scores;
    std::vector<uint16_t> possible;
  };

  Scratch scratch() const {
    const size_t n = blocks.empty() ? 0 : queries * stride;
    return {std::vector<float>(n), std::vector<uint16_t>(n / 16)};
  }

private:
  RB_RANK8_TARGET
  bool screen(const double *query, Scratch &tmp) const {
    float *scores = tmp.scores.data();
    uint32_t rows[queries][max_samples / 4]{};
    float factors[queries], margin[queries];
    for (size_t r = 0; r < queries; ++r) {
      const double *x = query + r * dims;
      const double s = step(x, dims);
      if (!s) return false;
      factors[r] = float(s);
      const double inv = 1. / s;
      for (size_t k = 0; k < dims; ++k)
        rows[r][k / 4] |= uint32_t(128 + code(x[k] * inv)) << (8 * (k % 4));
      // Each query coordinate rounds by at most half a step. For vectors
      // with norms below 1.01, Cauchy-Schwarz bounds the three error terms
      // by 1.01*(eq+ec) + eq*ec. Dots fit in 22 bits, so only two float
      // scales and their multiplies round. Allow 1e-5 for these and the
      // reference double operations. Both competing scores can move.
      const double eq = .51 * std::sqrt(double(dims)) * s;
      margin[r] = float(2 * (1.01 * (eq + max_error) + eq * max_error + 1e-5));
    }

    const __m512 absent = _mm512_set1_ps(-std::numeric_limits<float>::infinity());
    __m512 maxima[queries][2];
    for (auto &m : maxima) m[0] = m[1] = absent;
    for (size_t c = 0; c < stride; c += 32) {
      __m512i dots[queries][2];
      for (auto &row : dots)
        for (int b = 0; b < 2; ++b)
          row[b] = _mm512_loadu_si512(bias.data() + c + 16 * b);
      const auto *tile = blocks.data() + c / 16 * groups;
      for (size_t g = 0; g < groups; ++g) {
        const __m512i a = _mm512_load_si512(tile + g);
        const __m512i b = _mm512_load_si512(tile + g + groups);
        for (size_t r = 0; r < queries; ++r) {
          const __m512i v = _mm512_set1_epi32(int(rows[r][g]));
          dots[r][0] = _mm512_dpbusd_epi32(dots[r][0], v, a);
          dots[r][1] = _mm512_dpbusd_epi32(dots[r][1], v, b);
        }
      }
      for (int b = 0; b < 2; ++b) {
        const __m512 d = _mm512_loadu_ps(scale.data() + c + 16 * b);
        const auto valid = _mm512_cmp_ps_mask(d, _mm512_setzero_ps(), _CMP_GT_OQ);
        for (size_t r = 0; r < queries; ++r) {
          const __m512 v = _mm512_mul_ps(d, _mm512_cvtepi32_ps(dots[r][b]));
          const __m512 score = _mm512_mask_mul_ps(absent, valid, v, _mm512_set1_ps(factors[r]));
          maxima[r][b] = _mm512_max_ps(maxima[r][b], score);
          _mm512_storeu_ps(scores + r * stride + c + 16 * b, score);
        }
      }
    }

    size_t kept = 0;
    for (size_t r = 0; r < queries; ++r) {
      // The lower of two disjoint maxima is a lower bound on second place.
      // Visit all plausible competitors in original order, including ties.
      const float second = std::min(_mm512_reduce_max_ps(maxima[r][0]),
                                    _mm512_reduce_max_ps(maxima[r][1]));
      const __m512 cutoff = _mm512_set1_ps(std::min(1.f, second) - margin[r]);
      for (size_t first = 0; first < count; first += 16) {
        const __m512 v = _mm512_loadu_ps(scores + r * stride + first);
        const auto bits = _mm512_cmp_ps_mask(v, cutoff, _CMP_GE_OQ) &
                          _mm512_cmp_ps_mask(v, absent, _CMP_GT_OQ);
        tmp.possible[(r * stride + first) / 16] = uint16_t(bits);
        kept += __builtin_popcount(bits);
      }
    }
    // For dense ties the vectorized full scan is cheaper than scalar rechecks.
    return kept <= queries * count / 8;
  }

public:
  bool best(const double *query, const double *sums, const double *denom,
            Scratch &tmp, Choice *choices) const {
    if (blocks.empty() || !screen(query, tmp)) return false;
    // Keep exact arithmetic outside the target-specific function. Only
    // complete vectors in the native AVX-512 kernel use explicit FMA.
    for (size_t r = 0; r < queries; ++r) {
      for (size_t first = 0; first < count; first += 16) {
        unsigned bits = tmp.possible[(r * stride + first) / 16];
        while (bits) {
          const size_t c = first + __builtin_ctz(bits);
          bits &= bits - 1;
          const double *x = query + r * dims, *y = sums + c * dims;
          double dot = 0.;
#ifdef __AVX512F__
          if (c < count / 8 * 8) {
            for (size_t k = 0; k < dims; ++k) dot = std::fma(x[k], y[k], dot);
          } else
#endif
          {
            for (size_t k = 0; k < dims; ++k) dot += x[k] * y[k];
          }
          choices[r].offer(c, std::max(-1., std::min(1., dot / denom[c])));
        }
      }
    }
    return true;
  }
};
} // namespace rb_distance
#endif
