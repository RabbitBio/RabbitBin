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
#endif

using DenseBatch = void (*)(const WinnerBlock *, const WinnerBlock *, const uint32_t *,
                            size_t, uint16_t *);

#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512BW__)
// The common 449..512-register dense row fits in eight vectors. Load the
// left row once for all the survivors of an abundance tile. Keep the same
// padding convention as the single-pair counter.
#ifdef RB_GRAPH_DISPATCH
__attribute__((target("avx512f,avx512bw,popcnt")))
#endif
inline void dense_batch512(const WinnerBlock *left, const WinnerBlock *base, const uint32_t *ids,
                           size_t n, uint16_t *out) {
  __m512i a[8];
  for (size_t k = 0; k < 8; ++k) a[k] = _mm512_load_si512(left + k);
  for (size_t i = 0; i < n; ++i) {
    const auto *right = base + size_t(ids[i]) * 8;
    unsigned count = 0;
    for (size_t k = 0; k < 8; ++k)
      count += __builtin_popcountll(_mm512_cmpeq_epi8_mask(a[k], _mm512_load_si512(right + k)));
    out[i] = uint16_t(count);
  }
}
#endif

inline DenseBatch dense_batch(size_t blocks, bool dense) {
  if (blocks != 8 || !dense) return nullptr;
#ifdef RB_GRAPH_DISPATCH
  if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") &&
      __builtin_cpu_supports("popcnt"))
    return dense_batch512;
#elif defined(__AVX512BW__)
  return dense_batch512;
#endif
  return nullptr;
}

// Choose once per graph. Never execute a specialized function on an
// unsupported CPU, including when the executable was built elsewhere.
inline Counter counter(bool dense) {
#ifdef RB_GRAPH_DISPATCH
  if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") &&
      __builtin_cpu_supports("popcnt"))
    return dense ? count_bytes512<true> : count_bytes512<false>;
#elif defined(__AVX512BW__)
  return dense ? count_bytes512<true> : count_bytes512<false>;
#endif
  return dense ? count_bytes<true> : count_bytes<false>;
}

} // namespace rb_winners
