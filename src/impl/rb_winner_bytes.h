#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512BW__)
#include <immintrin.h>
#endif

namespace rb_winners {
// Only winners in the same register are compared. A canonical four-mer
// register has at most 136 distinct identities. Renumber the *folded*
// values in each column, preserving existing collisions and the zero
// sentinel, so one cache line holds 64 comparisons.
struct alignas(64) WinnerBlock {
  uint8_t code[64];
};

inline std::vector<WinnerBlock> pack_winner_bytes(const std::vector<uint16_t> &winners,
                                                  size_t rows, size_t width, bool &complete) {
  const size_t blocks = (width + 63) / 64;
  std::vector<WinnerBlock> result(rows * blocks);
  int overflow = 0, unset = 0;
#pragma omp parallel for schedule(static) reduction(| : overflow, unset)
  for (size_t b = 0; b < blocks; ++b) {
    const size_t columns = std::min<size_t>(64, width - b * 64);
    std::vector<uint8_t> codes(columns * 65536);
    unsigned used[64]{};
    for (size_t r = 0; r < rows; ++r) {
      const auto *src = winners.data() + r * width + b * 64;
      auto &out = result[r * blocks + b];
      for (size_t c = 0; c < columns; ++c) {
        const uint16_t value = src[c];
        unset |= value == 0;
        auto &code = codes[c * 65536 + value];
        if (!code && value) {
          if (++used[c] > 255) overflow = 1;
          code = uint8_t(used[c]);
        }
        out.code[c] = code;
      }
    }
  }
  complete = !unset;
  if (overflow) return {};
  return result;
}

// At most 2048 registers (32 blocks), so each byte counter fits.
// Defer widening and horizontal reduction until the entire row is done.
template <bool dense>
inline uint32_t count_bytes(const WinnerBlock *a, const WinnerBlock *b, size_t blocks) {
  uint8_t counts[64]{};
  for (size_t k = 0; k < blocks; ++k) {
#pragma omp simd
    for (size_t c = 0; c < 64; ++c) {
      const auto x = a[k].code[c];
      counts[c] += (x == b[k].code[c]) & (dense || x != 0);
    }
  }
  uint32_t sum = 0;
#pragma omp simd reduction(+ : sum)
  for (size_t c = 0; c < 64; ++c) sum += counts[c];
  return sum;
}

using Counter = uint32_t (*)(const WinnerBlock *, const WinnerBlock *, size_t);

#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512BW__)
template <bool dense>
#ifdef RB_GRAPH_DISPATCH
__attribute__((target("avx512f,avx512bw,popcnt")))
#endif
inline uint32_t count_bytes512(const WinnerBlock *a, const WinnerBlock *b, size_t blocks) {
  uint32_t count = 0;
  for (size_t k = 0; k < blocks; ++k) {
    const __m512i x = _mm512_load_si512(a + k);
    const __m512i y = _mm512_load_si512(b + k);
    const __mmask64 nonzero = dense ? ~__mmask64(0) : _mm512_test_epi8_mask(x, x);
    count += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(nonzero, x, y));
  }
  return count;
}

// A complete row scan reuses each loaded block of the query four times.
template <bool dense>
#ifdef RB_GRAPH_DISPATCH
__attribute__((target("avx512f,avx512bw,popcnt")))
#endif
inline void count_run(const WinnerBlock *a, const WinnerBlock *b, size_t blocks,
                      size_t n, uint32_t *out) {
  size_t j = 0;
  for (; j + 4 <= n; j += 4) {
    uint32_t counts[4]{};
    for (size_t k = 0; k < blocks; ++k) {
      const __m512i x = _mm512_load_si512(a + k);
      const __mmask64 valid = dense ? ~__mmask64(0) : _mm512_test_epi8_mask(x, x);
      for (int u = 0; u < 4; ++u) {
        const auto y = _mm512_load_si512(b + (j + u) * blocks + k);
        counts[u] += __builtin_popcountll(_mm512_mask_cmpeq_epi8_mask(valid, x, y));
      }
    }
    std::copy_n(counts, 4, out + j);
  }
  for (; j < n; ++j) out[j] = count_bytes512<dense>(a, b + j * blocks, blocks);
}
#endif

struct Counters {
  Counter pair;
  void (*run)(const WinnerBlock *, const WinnerBlock *, size_t, size_t, uint32_t *);
};

// Choose once per graph. Never execute a specialized function on an
// unsupported CPU, including when the executable was built elsewhere.
inline Counters counters(bool dense) {
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512BW__)
#ifdef RB_GRAPH_DISPATCH
  if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") &&
      __builtin_cpu_supports("popcnt"))
#endif
    return dense ? Counters{count_bytes512<true>, count_run<true>}
                 : Counters{count_bytes512<false>, count_run<false>};
#endif
  return {dense ? count_bytes<true> : count_bytes<false>, nullptr};
}

} // namespace rb_winners
