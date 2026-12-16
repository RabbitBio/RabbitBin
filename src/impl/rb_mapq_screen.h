#pragma once

#include "rb_coverage.h"
#include <array>
#include <cstdint>
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512F__)
#include <immintrin.h>
#endif

namespace rb_coverage {

// Transpose just the MAPQ ranks of the current right tile. Batching across
// neighbours leaves the sample order of every double dot product unchanged.
// Each float input converts exactly to double, as in mapq_rank_similarity.
class MapqTile {
  static constexpr size_t width = 16;
  using Column = std::array<double, width>;
  using Screen = uint64_t (*)(const float *, const float *, const float *, const float *,
                              const Column *, size_t);
  std::vector<Column> columns;
  size_t samples;

  // One sample load feeds four independent rows. Keep the accumulators
  // separate from the much larger PMH heap-update loop.
  static uint64_t screen(const float *a, const float *b, const float *c, const float *d,
               const Column *block, size_t samples) {
    Column sa{}, sb{}, sc{}, sd{};
    for (size_t k = 0; k < samples; ++k) {
#pragma omp simd
      for (size_t j = 0; j < width; ++j) {
        const double y = block[k][j];
        sa[j] += double(a[k]) * y;
        sb[j] += double(b[k]) * y;
        sc[j] += double(c[k]) * y;
        sd[j] += double(d[k]) * y;
      }
    }
    // The cutoff is in (0,1), so clamping a finite dot cannot change
    // this decision. Zero padding never passes, even on a partial tile.
    uint32_t ma = 0, mb = 0, mc = 0, md = 0;
#pragma omp simd reduction(| : ma, mb, mc, md)
    for (size_t j = 0; j < width; ++j) {
      ma |= uint32_t(sa[j] >= cutoff) << j;
      mb |= uint32_t(sb[j] >= cutoff) << j;
      mc |= uint32_t(sc[j] >= cutoff) << j;
      md |= uint32_t(sd[j] >= cutoff) << j;
    }
    return ma | (uint64_t(mb) << 16) | (uint64_t(mc) << 32) | (uint64_t(md) << 48);
  }

#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512F__)
#ifdef RB_GRAPH_DISPATCH
  __attribute__((target("avx512f")))
#endif
  static uint64_t screen512(const float *a, const float *b, const float *c, const float *d,
                            const Column *block, size_t samples) {
    __m512d lo[4]{}, hi[4]{};
    for (size_t k = 0; k < samples; ++k) {
      const __m512d left = _mm512_loadu_pd(block[k].data());
      const __m512d right = _mm512_loadu_pd(block[k].data() + 8);
      const double x[4] = {a[k], b[k], c[k], d[k]};
      for (int r = 0; r < 4; ++r) {
        const auto v = _mm512_set1_pd(x[r]);
        lo[r] = _mm512_fmadd_pd(v, left, lo[r]);
        hi[r] = _mm512_fmadd_pd(v, right, hi[r]);
      }
    }
    const auto threshold = _mm512_set1_pd(cutoff);
    uint64_t mask = 0;
    for (int r = 0; r < 4; ++r) {
      mask |= uint64_t(_mm512_cmp_pd_mask(lo[r], threshold, _CMP_GE_OQ)) << (16 * r);
      mask |= uint64_t(_mm512_cmp_pd_mask(hi[r], threshold, _CMP_GE_OQ)) << (16 * r + 8);
    }
    return mask;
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
      : columns(((count + width - 1) / width) * m), samples(m) {
    for (size_t j = 0; j < count; ++j) {
      const float *rank = rows + j * (2 * m) + m;
      auto *block = columns.data() + (j / width) * m;
      for (size_t k = 0; k < m; ++k) block[k][j % width] = rank[k];
    }
  }

  template <class Emit>
  void visit(const float *rows, size_t first, size_t end, size_t start_col, Emit emit) const {
    const auto test = kernel();
    for (size_t i = first; i < end; i += 4) {
      const size_t n = std::min<size_t>(4, end - i);
      const auto rank = [&](size_t r) { return rows + (i + std::min(r, n - 1)) * (2 * samples) + samples; };
      const size_t start_block = (std::max(i + 1, start_col) - start_col) / width;
      size_t base = start_col + start_block * width;
      for (size_t k = start_block * samples; k < columns.size(); k += samples, base += width) {
        uint64_t bits = test(rank(0), rank(1), rank(2), rank(3), columns.data() + k, samples);
        for (; bits; bits &= bits - 1) {
          const int bit = __builtin_ctzll(bits);
          const size_t row = i + bit / width;
          const size_t j = base + bit % width;
          if (row < end && j > row) emit(row, j);
        }
      }
    }
  }
};

} // namespace rb_coverage
