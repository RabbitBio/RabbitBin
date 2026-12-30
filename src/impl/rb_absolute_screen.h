#pragma once

#include "rb_graph_coverage.h"
#include <array>
#include <cstdint>
#include <limits>
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512BW__)
#include <immintrin.h>
#elif defined(__SSE2__)
#include <emmintrin.h>
#endif

namespace rb_coverage {

// At a cutoff above 1/2, a clipped channel rules out a two-channel
// match. The mean similarity test reduces to an L1 radius on the
// normalised roots. An all-read-only match uses half that radius.
class AbsoluteScreen {
  static_assert(cutoff > .5);
  static constexpr double scale = 32.;
  static constexpr size_t width = std::numeric_limits<uint32_t>::digits;
  // Interleave four 8-lane SAD results into one 32-bit comparison mask.
  static constexpr size_t lane(size_t i) { return (i % 4) * 8 + i % width / 4; }
  struct alignas(64) Words : std::array<uint64_t, width> {};
  using Errors = std::array<uint16_t, width>;
  struct alignas(64) Bounds { Errors lower, upper; };
  struct Mask { uint32_t pass, check; };
  struct Limits { uint16_t pass, check; };

  const GraphCoverage &coverage;
  const size_t words, dimensions;
  std::vector<uint32_t> order, stop;
  std::vector<Words> packed;
  std::vector<float> roots;
  double radius, tolerance = 0.;
  std::vector<Bounds> errors;
  std::vector<uint32_t> missing_mapq_masks;
  uint16_t low = 0, high = 0;

  // Refine byte comparisons in scan order. Use the exact score near the cutoff.
  bool confirm(size_t i, size_t j, bool regular_only) const {
    const float *x = roots.data() + i * dimensions;
    const float *y = roots.data() + j * dimensions;
    float distance = 0.f;
    double limit = radius;
    if (dimensions <= 4) {
      if (regular_only) limit *= .5;
      distance = std::abs(x[0] - y[0]) + std::abs(x[1] - y[1]);
      if (dimensions == 4) distance += std::abs(x[2] - y[2]) + std::abs(x[3] - y[3]);
    } else {
#pragma omp simd reduction(+:distance)
      for (size_t k = 0; k < dimensions; ++k) distance += std::abs(x[k] - y[k]);
    }
    if (distance < limit - tolerance) return true;
    if (distance > limit + tolerance) return false;
    return coverage.absolute(order[i], order[j]) >= cutoff;
  }

  using Scan = void (*)(const Words *, size_t, const Words *, const Bounds *, size_t, size_t,
                        Limits, Mask *);
  static void scan(const Words *x, size_t slot, const Words *block, const Bounds *error,
                   size_t n, size_t w, Limits t, Mask *out) {
    for (size_t b = 0; b < n; ++b, block += w) {
      Words sums{};
      for (size_t k = 0; k < w; ++k) {
#if defined(__SSE2__)
        const auto a = _mm_set1_epi64x(x[k][slot]);
        for (size_t r = 0; r < width; r += 2) {
          const auto y = _mm_loadu_si128(reinterpret_cast<const __m128i *>(block[k].data() + r));
          auto *dst = reinterpret_cast<__m128i *>(sums.data() + r);
          _mm_storeu_si128(dst, _mm_add_epi64(_mm_loadu_si128(dst), _mm_sad_epu8(a, y)));
        }
#else
        const auto *a = reinterpret_cast<const uint8_t *>(&x[k][slot]);
        for (size_t r = 0; r < width; ++r) {
          const auto *y = reinterpret_cast<const uint8_t *>(&block[k][r]);
          for (int j = 0; j < 8; ++j) sums[r] += std::abs(int(a[j]) - int(y[j]));
        }
#endif
      }
      uint32_t pass = 0, certain = 0;
      for (size_t col = 0; col < width; ++col) {
        const unsigned sum = sums[lane(col)];
        pass |= uint32_t(sum <= t.pass + error[b].lower[col]) << col;
        certain |= uint32_t(sum + error[b].upper[col] < t.check) << col;
      }
      out[b] = {pass, pass & ~certain};
    }
  }

#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512BW__)
  template<size_t count>
#ifdef RB_GRAPH_DISPATCH
  __attribute__((target("avx512f,avx512bw")))
#endif
  static void scan512(const Words *x, size_t slot, const Words *block, const Bounds *error,
                      size_t n, size_t w, Limits t, Mask *out) {
    if (count) w = count;
    const auto hi = _mm512_set1_epi16(t.pass);
    const auto lo = _mm512_set1_epi16(t.check);
    for (size_t b = 0; b < n; ++b, block += w) {
      __m512i sums[4]{};
      for (size_t k = 0; k < w; ++k) {
        const auto a = _mm512_set1_epi64(x[k][slot]);
        for (int r = 0; r < 4; ++r) {
          const auto y = _mm512_load_si512(block[k].data() + 8 * r);
          sums[r] = _mm512_adds_epu16(sums[r], _mm512_sad_epu8(a, y));
        }
      }
      // SAD gives one 16-bit result per 64-bit lane. Interleave four
      // groups to recover the columns in their sorted order.
      const auto a = _mm512_or_si512(sums[0], _mm512_slli_epi64(sums[1], 16));
      const auto c = _mm512_or_si512(sums[2], _mm512_slli_epi64(sums[3], 16));
      const auto sum = _mm512_or_si512(a, _mm512_slli_epi64(c, 32));
      const auto limit = _mm512_add_epi16(hi, _mm512_load_si512(error[b].lower.data()));
      const auto worst = _mm512_adds_epu16(sum, _mm512_load_si512(error[b].upper.data()));
      const uint32_t pass = _mm512_cmple_epu16_mask(sum, limit);
      out[b] = {pass, pass & _mm512_cmpge_epu16_mask(worst, lo)};
    }
  }
#endif

  static Scan kernel(size_t w) {
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512BW__)
#ifdef RB_GRAPH_DISPATCH
    if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw"))
#endif
    {
      switch (w) {
        case 1: return scan512<1>;
        case 2: return scan512<2>;
        case 3: return scan512<3>;
        case 4: return scan512<4>;
        default: return scan512<0>;
      }
    }
#endif
    return scan;
  }

public:
  AbsoluteScreen(const GraphCoverage &g, size_t n, size_t m)
      : coverage(g), words((m + 7) / 8), dimensions(2 * m), order(n), stop(n),
        radius(dimensions * (1. - cutoff)) {
    if (!n) return;
    std::vector<double> totals(n);
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; ++i) {
      order[i] = uint32_t(i);
      for (size_t j = 0; j < m; ++j) {
        const auto x = g.normalized(i, j);
        totals[i] += x.first + x.second;
      }
    }
    std::sort(order.begin(), order.end(), [&](uint32_t i, uint32_t j) {
      return totals[i] < totals[j] || (totals[i] == totals[j] && i < j);
    });
    // Allow for both original double reductions, projection and the two
    // subtractions at the boundary. All input coordinates are nonnegative.
    const double guard = 64 * std::numeric_limits<double>::epsilon() *
                         (m + 1) * (1. + totals[order.back()] + radius);
    for (size_t i = 0, end = 0; i < n; ++i) {
      while (end < n && totals[order[end]] - totals[order[i]] <= radius + guard) ++end;
      stop[i] = uint32_t(end);
    }
    // A saturated SAD is a definite rejection only if the radius plus
    // both rounding errors (at most half a byte per sample and row)
    // fits below saturation. Otherwise use the original comparison.
    if ((radius + guard) * scale + m + 1 >= UINT16_MAX || guard >= radius) return;
    // Bound rounding of both rows by their largest L1 norm, plus
    // the subtraction and at most 2m adds near the decision radius.
    tolerance = guard + 8 * std::numeric_limits<float>::epsilon() *
                        (totals[order.back()] + (dimensions + 1) * radius);
    roots.resize(n * dimensions);
    low = uint16_t(std::ceil((radius - guard) * scale));
    high = uint16_t((radius + guard) * scale);
    errors.resize((n + width - 1) / width);
    if (!uses_ranks(m)) missing_mapq_masks.resize(errors.size());
    packed.resize(errors.size() * words);
#pragma omp parallel for schedule(static)
    for (size_t b = 0; b < errors.size(); ++b) {
      for (size_t i = b * width; i < std::min(n, (b + 1) * width); ++i) {
        if (g.missing_mapq(order[i])) missing_mapq_masks[b] |= 1u << (i % width);
        // Summing channels and clipping to a byte range are contractions
        // in L1. For an upper bound, lift the code back to two equal halves.
        double lower = 0., upper = 0.;
        for (size_t j = 0; j < m; ++j) {
          const auto x = g.normalized(order[i], j);
          roots[i * dimensions + 2 * j] = float(x.first);
          roots[i * dimensions + 2 * j + 1] = float(x.second);
          const double a = x.first * scale, u = x.second * scale;
          const double clipped = std::min(255., a + u);
          const uint8_t value = uint8_t(clipped + .5);
          auto &word = packed[b * words + j / 8][lane(i)];
          reinterpret_cast<uint8_t *>(&word)[j % 8] = value;
          lower += std::abs(clipped - value);
          upper += std::abs(a - value * .5) + std::abs(u - value * .5);
        }
        errors[b].lower[i % width] = uint16_t(std::ceil(lower));
        errors[b].upper[i % width] = uint16_t(std::min(65535., std::ceil(upper)));
      }
    }
  }

  // A complete mask avoids loading part of the same block in two tiles.
  static size_t tile_size(size_t limit) {
    return limit < width ? limit : limit - limit % width;
  }

  uint32_t id(size_t position) const { return order[position]; }

  bool overlaps(size_t end, size_t left) const { return end && left < stop[end - 1]; }

  // Emit positions in the sorted search space. The caller maps back
  // to original IDs for top-k ranking and deterministic tie resolution.
  template<class Emit>
  void visit(size_t first, size_t end, size_t left, size_t right, Emit emit) const {
    const auto run = kernel(words);
    std::vector<Mask> result((right - left) / width + 2);
    for (size_t i = first; i < end; ++i) {
      const size_t start = std::max(i + 1, left);
      const size_t last = std::min<size_t>(right, stop[i]);
      if (last <= start) continue;
      if (packed.empty()) {
        for (size_t j = start; j < last; ++j)
          if (coverage.absolute(order[i], order[j]) >= cutoff) emit(i, j);
        continue;
      }
      const size_t b = start / width;
      const size_t blocks = (last + width - 1) / width - b;
      const auto &e = errors[i / width];
      const Limits t{uint16_t(high + e.lower[i % width]),
                     uint16_t(low - std::min(low, e.upper[i % width]))};
      run(packed.data() + i / width * words, lane(i), packed.data() + b * words, errors.data() + b,
          blocks, words, t, result.data());
      // Two empty MAPQ profiles give zero MAPQ difference. Recheck those
      // lanes at the smaller radius even if the packed scan accepted them.
      const bool missing = coverage.missing_mapq(order[i]);
      for (size_t k = 0; k < blocks; ++k) {
        const uint32_t regular_only = missing ? missing_mapq_masks[b + k] : 0;
        const uint32_t check = result[k].check | regular_only;
        for (auto bits = result[k].pass; bits; bits &= bits - 1) {
          const unsigned bit = __builtin_ctz(bits);
          const size_t j = (b + k) * width + bit;
          if (j < start || j >= last) continue;
          if ((check & (1u << bit)) && !confirm(i, j, regular_only & (1u << bit)))
            continue;
          emit(i, j);
        }
      }
    }
  }
};
} // namespace rb_coverage
