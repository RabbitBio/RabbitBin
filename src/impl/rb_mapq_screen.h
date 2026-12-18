#pragma once

#include "rb_coverage.h"
#include <array>
#include <cstdint>
#include <cstring>
#include <limits>
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512F__)
#include <immintrin.h>
#endif

namespace rb_coverage {

// Both batched screens return 4 x 16 decisions in row-major order.
// Pairs in the rounding interval use the original double dot product.
struct RankMask {
  uint64_t pass, check;

  template<class Emit>
  void visit(const float *rows, size_t samples, size_t first, size_t end,
             size_t base, size_t stop, Emit &emit) const {
    for (auto bits = pass; bits; bits &= bits - 1) {
      const int bit = __builtin_ctzll(bits);
      const size_t r = first + bit / 16, c = base + bit % 16;
      if (r >= end || c <= r || c >= stop) continue;
      if (((check >> bit) & 1) &&
          mapq_rank_similarity(rows + r * 2 * samples, rows + c * 2 * samples, samples) < cutoff)
        continue;
      emit(r, c);
    }
  }
};

// Transpose just the MAPQ ranks of the right tile. The portable screen
// keeps the projected float values, halving the tile's storage.
class MapqTile {
  static constexpr size_t width = 16;
  using Column = std::array<float, width>;
  using Screen = RankMask (*)(const float *, const float *, const float *, const float *,
                               const Column *, size_t, float, float);
  std::vector<Column> columns;
  size_t samples, size;

  static RankMask screen(const float *a, const float *b, const float *c, const float *d,
                         const Column *block, size_t samples, float low, float high) {
    Column sums[4]{};
    for (size_t k = 0; k < samples; ++k) {
#pragma omp simd
      for (size_t j = 0; j < width; ++j) {
        const float y = block[k][j];
        sums[0][j] += a[k] * y;
        sums[1][j] += b[k] * y;
        sums[2][j] += c[k] * y;
        sums[3][j] += d[k] * y;
      }
    }
    uint64_t pass = 0, sure = 0;
    for (int r = 0; r < 4; ++r) {
      uint32_t mask = 0, certain = 0;
#pragma omp simd reduction(| : mask, certain)
      for (size_t j = 0; j < width; ++j) {
        mask |= uint32_t(sums[r][j] >= low) << j;
        certain |= uint32_t(sums[r][j] >= high) << j;
      }
      pass |= uint64_t(mask) << (16 * r);
      sure |= uint64_t(certain) << (16 * r);
    }
    return {pass, pass ^ sure};
  }

#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512F__)
#ifdef RB_GRAPH_DISPATCH
  __attribute__((target("avx512f")))
#endif
  static RankMask screen512(const float *a, const float *b, const float *c, const float *d,
                            const Column *block, size_t samples, float low, float high) {
    __m512 sums[4]{};
    for (size_t k = 0; k < samples; ++k) {
      const auto y = _mm512_loadu_ps(block[k].data());
      const float x[4] = {a[k], b[k], c[k], d[k]};
      for (int r = 0; r < 4; ++r)
        sums[r] = _mm512_fmadd_ps(_mm512_set1_ps(x[r]), y, sums[r]);
    }
    uint64_t pass = 0, sure = 0;
    for (int r = 0; r < 4; ++r) {
      pass |= uint64_t(_mm512_cmp_ps_mask(sums[r], _mm512_set1_ps(low), _CMP_GE_OQ)) << (16 * r);
      sure |= uint64_t(_mm512_cmp_ps_mask(sums[r], _mm512_set1_ps(high), _CMP_GE_OQ)) << (16 * r);
    }
    return {pass, pass ^ sure};
  }
#endif

  static Screen kernel() {
#ifdef RB_GRAPH_DISPATCH
    if (__builtin_cpu_supports("avx512f")) return screen512;
#elif defined(__AVX512F__)
    return screen512;
#endif
    return screen;
  }

public:
  MapqTile(const float *rows, size_t m, size_t count)
      : columns(((count + width - 1) / width) * m), samples(m), size(count) {
    for (size_t j = 0; j < count; ++j) {
      const float *rank = rows + j * (2 * m) + m;
      auto *block = columns.data() + (j / width) * m;
      for (size_t k = 0; k < m; ++k) block[k][j % width] = rank[k];
    }
  }

  template <class Emit>
  void visit(const float *rows, size_t first, size_t end, size_t start_col, Emit emit) const {
    const auto test = kernel();
    // The absolute dot error is bounded by m*u/(1-m*u) times sum |x_j*y_j|,
    // where u = epsilon/2. Projected ranks have unit norm up to float rounding.
    // Allow extra room for rounding both limits and the reference double sum.
    const double e = samples * double(std::numeric_limits<float>::epsilon());
    const double guard = e < .5 ? 2 * e : std::numeric_limits<double>::infinity();
    const float low = float(cutoff - guard), high = float(cutoff + guard);
    for (size_t i = first; i < end; i += 4) {
      const size_t n = std::min<size_t>(4, end - i);
      const auto rank = [&](size_t r) { return rows + (i + std::min(r, n - 1)) * (2 * samples) + samples; };
      const size_t start_block = (std::max(i + 1, start_col) - start_col) / width;
      size_t base = start_col + start_block * width;
      for (size_t k = start_block * samples; k < columns.size(); k += samples, base += width) {
        const auto mask = test(rank(0), rank(1), rank(2), rank(3), columns.data() + k, samples, low, high);
        mask.visit(rows, samples, i, end, base, start_col + size, emit);
      }
    }
  }
};

// Adjacent groups of four signed bytes form one dot-product operand.
// The normalised floats remain authoritative for the graph weights and
// for screening when roundoff could change a threshold decision.
class PackedRanks {
  size_t samples, words;
  std::vector<int32_t> codes;
  std::vector<float> scale;

#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512VNNI__)
#ifdef RB_GRAPH_DISPATCH
  __attribute__((target("avx512f,avx512vnni")))
#endif
  static void screen(const int32_t *x, const int32_t *tile, size_t words,
                     const float *sx, const float *inv, size_t begin, size_t end, RankMask *masks) {
    // Bias once per query row. Centred right ranks sum to zero, so the
    // extra 128 cancels in every unsigned-by-signed VNNI dot product.
    int32_t biased[4 * 32];
    for (size_t k = 0; k < 4 * words; ++k) biased[k] = x[k] ^ 0x80808080u;
    for (size_t col = begin; col < end; ++col) {
      const auto *y = tile + col * 16 * words;
      const auto *sy = inv + col * 16;
      __m512i dot[4]{};
      for (size_t k = 0; k < words; ++k) {
        const __m512i b = _mm512_loadu_si512(y + 16 * k);
        for (int r = 0; r < 4; ++r) {
          const auto a = _mm512_set1_epi32(biased[r * words + k]);
          dot[r] = _mm512_dpbusd_epi32(dot[r], a, b);
        }
      }
      // |dot| <= 128*127^2 < 2^24, exact as both int32 and float. With
      // unit norms, rounding two scales and two products costs <= 4 unit
      // roundoffs to first order. The original float ranks contribute <= 2
      // more by Cauchy-Schwarz. Recheck a wider band (16 unit roundoffs).
      constexpr double margin = 8 * std::numeric_limits<float>::epsilon();
      const auto lower = _mm512_set1_ps(float(cutoff - margin));
      const auto upper = _mm512_set1_ps(float(cutoff + margin));
      const auto right = _mm512_loadu_ps(sy);
      uint64_t pass = 0, sure = 0;
      for (int r = 0; r < 4; ++r) {
        const auto norm = _mm512_mul_ps(_mm512_set1_ps(sx[r]), right);
        const auto v = _mm512_mul_ps(_mm512_cvtepi32_ps(dot[r]), norm);
        pass |= uint64_t(_mm512_cmp_ps_mask(v, lower, _CMP_GE_OQ)) << (16 * r);
        sure |= uint64_t(_mm512_cmp_ps_mask(v, upper, _CMP_GE_OQ)) << (16 * r);
      }
      masks[col] = {pass, pass ^ sure};
    }
  }
#endif

public:
  PackedRanks(size_t n, size_t m) : samples(m), words((m + 3) / 4) {
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512VNNI__)
    if (!uses_ranks(m) || m > 128 || !n) return;
#ifdef RB_GRAPH_DISPATCH
    if (!__builtin_cpu_supports("avx512f") || !__builtin_cpu_supports("avx512vnni")) return;
#endif
    // Zero padding accommodates the last four-row batch.
    codes.resize((n + 3) * words);
    scale.resize(n + 3);
#endif
  }

  void project_row(size_t i, const float *row, float *out) {
    if (codes.empty()) {
      project(row, out, samples);
      return;
    }
    int8_t rank[128];
    scale[i] = float(.5 * project(row, out, samples, rank));
    std::memcpy(codes.data() + i * words, rank, samples);
  }

  template<class Emit>
  void visit(const float *rows, size_t first, size_t end, size_t left, size_t right,
             Emit emit) const {
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512VNNI__)
    if (!codes.empty()) {
      const size_t blocks = (right - left + 15) / 16;
      std::vector<int32_t> tile(blocks * words * 16);
      std::vector<float> inv(blocks * 16);
      for (size_t j = left; j < right; ++j) {
        size_t col = j - left;
        inv[col] = scale[j];
        for (size_t k = 0; k < words; ++k)
          tile[(col / 16 * words + k) * 16 + col % 16] = codes[j * words + k];
      }
      std::vector<RankMask> masks(blocks);
      for (size_t i = first; i < end; i += 4) {
        const size_t begin = (std::max(i + 1, left) - left) / 16;
        screen(codes.data() + i * words, tile.data(), words, scale.data() + i, inv.data(),
               begin, blocks, masks.data());
        for (size_t b = begin; b < blocks; ++b)
          masks[b].visit(rows, samples, i, end, left + b * 16, right, emit);
      }
      return;
    }
#endif
    MapqTile tile(rows + left * 2 * samples, samples, right - left);
    tile.visit(rows, first, end, left, emit);
  }
};

} // namespace rb_coverage
