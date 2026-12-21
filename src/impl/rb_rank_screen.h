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
// Pairs in the rounding interval use both original double dot products.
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
          mean_rank_similarity(rows + r * 2 * samples, rows + c * 2 * samples, samples) < cutoff)
        continue;
      emit(r, c);
    }
  }
};

// Concatenate the two unit-rank vectors only after ranking each channel.
// Their dot product is twice the mean correlation.
class RankTile {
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
  RankTile(const float *rows, size_t m, size_t count)
      : columns(((count + width - 1) / width) * 2 * m), samples(m), size(count) {
    for (size_t j = 0; j < count; ++j) {
      const float *rank = rows + j * 2 * m;
      auto *block = columns.data() + (j / width) * 2 * m;
      for (size_t k = 0; k < 2 * m; ++k) block[k][j % width] = rank[k];
    }
  }

  template <class Emit>
  void visit(const float *rows, size_t first, size_t end, size_t start_col, Emit emit) const {
    const auto test = kernel();
    const size_t d = 2 * samples;
    // Both unit-vector dots contribute to the error in this sum. Leave
    // room for float accumulation, clamping each dot and rounding both limits.
    const double e = d * double(std::numeric_limits<float>::epsilon());
    const double guard = e < .5 ? 4 * e : std::numeric_limits<double>::infinity();
    const float low = float(2 * cutoff - guard), high = float(2 * cutoff + guard);
    for (size_t i = first; i < end; i += 4) {
      const size_t n = std::min<size_t>(4, end - i);
      const auto rank = [&](size_t r) { return rows + (i + std::min(r, n - 1)) * d; };
      const size_t start_block = (std::max(i + 1, start_col) - start_col) / width;
      size_t base = start_col + start_block * width;
      for (size_t k = start_block * d; k < columns.size(); k += d, base += width) {
        const auto mask = test(rank(0), rank(1), rank(2), rank(3), columns.data() + k, d, low, high);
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
    int32_t biased[4 * 2 * 32];
    for (size_t k = 0; k < 4 * 2 * words; ++k) biased[k] = x[k] ^ 0x80808080u;
    for (size_t col = begin; col < end; ++col) {
      __m512 sums[4]{};
      for (size_t channel = 0; channel < 2; ++channel) {
        const size_t block = 2 * col + channel;
        const auto *y = tile + block * 16 * words;
        __m512i dot[4]{};
        for (size_t k = 0; k < words; ++k) {
          const __m512i b = _mm512_loadu_si512(y + 16 * k);
          for (int r = 0; r < 4; ++r) {
            const auto a = _mm512_set1_epi32(biased[(2 * r + channel) * words + k]);
            dot[r] = _mm512_dpbusd_epi32(dot[r], a, b);
          }
        }
        // Ties can give the two channels different norms.
        const auto right = _mm512_loadu_ps(inv + block * 16);
        for (int r = 0; r < 4; ++r) {
          const auto norm = _mm512_mul_ps(_mm512_set1_ps(sx[2 * r + channel]), right);
          sums[r] = _mm512_fmadd_ps(_mm512_cvtepi32_ps(dot[r]), norm, sums[r]);
        }
      }
      // Each integer dot is exact (128*127^2 < 2^24). Recheck a band
      // covering the scale factors, products, addition and float rank rounding.
      constexpr double margin = 16 * std::numeric_limits<float>::epsilon();
      const auto lower = _mm512_set1_ps(float(2 * cutoff - margin));
      const auto upper = _mm512_set1_ps(float(2 * cutoff + margin));
      uint64_t pass = 0, sure = 0;
      for (int r = 0; r < 4; ++r) {
        pass |= uint64_t(_mm512_cmp_ps_mask(sums[r], lower, _CMP_GE_OQ)) << (16 * r);
        sure |= uint64_t(_mm512_cmp_ps_mask(sums[r], upper, _CMP_GE_OQ)) << (16 * r);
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
    codes.resize(2 * (n + 3) * words);
    scale.resize(2 * (n + 3));
#endif
  }

  void project_row(size_t i, const float *all, const float *mapq, float *out) {
    const float *source[2] = {all, mapq};
    int8_t rank[128];
    for (size_t c = 0; c < 2; ++c) {
      const double inv = project_ranks(source[c], out + c * samples, samples,
                                       codes.empty() ? nullptr : rank);
      if (codes.empty()) continue;
      scale[2 * i + c] = float(.5 * inv);
      std::memcpy(codes.data() + (2 * i + c) * words, rank, samples);
    }
  }

  template<class Emit>
  void visit(const float *rows, size_t first, size_t end, size_t left, size_t right,
             Emit emit) const {
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512VNNI__)
    if (!codes.empty()) {
      const size_t blocks = (right - left + 15) / 16;
      std::vector<int32_t> tile(2 * blocks * words * 16);
      std::vector<float> inv(2 * blocks * 16);
      for (size_t j = left; j < right; ++j) {
        const size_t col = j - left;
        for (size_t c = 0; c < 2; ++c) {
          const size_t block = 2 * (col / 16) + c;
          inv[block * 16 + col % 16] = scale[2 * j + c];
          for (size_t k = 0; k < words; ++k)
            tile[(block * words + k) * 16 + col % 16] = codes[(2 * j + c) * words + k];
        }
      }
      std::vector<RankMask> masks(blocks);
      for (size_t i = first; i < end; i += 4) {
        const size_t begin = (std::max(i + 1, left) - left) / 16;
        screen(codes.data() + 2 * i * words, tile.data(), words, scale.data() + 2 * i, inv.data(),
               begin, blocks, masks.data());
        for (size_t b = begin; b < blocks; ++b)
          masks[b].visit(rows, samples, i, end, left + b * 16, right, emit);
      }
      return;
    }
#endif
    RankTile tile(rows + left * 2 * samples, samples, right - left);
    tile.visit(rows, first, end, left, emit);
  }
};

} // namespace rb_coverage
