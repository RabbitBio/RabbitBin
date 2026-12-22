#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512BW__)
#include <immintrin.h>
#endif

namespace rb_winners {
// Each byte identifies the canonical 4-mer that won this register.
// Empty registers and padding are zero. Align each row for SIMD loads.
struct alignas(64) WinnerBlock {
  uint8_t code[64];
};

inline constexpr size_t blocks_per_row(size_t width) {
  return (width + 63) / 64;
}

template <bool dense>
inline uint32_t count_bytes(const WinnerBlock *a, const WinnerBlock *b, size_t blocks) {
  uint32_t sum = 0;
  // Reduce before a byte lane can overflow, even for very wide sketches.
  while (blocks) {
    const auto batch = std::min<size_t>(blocks, UINT8_MAX);
    uint8_t counts[64]{};
    for (size_t k = 0; k < batch; ++k) {
#pragma omp simd
      for (size_t c = 0; c < 64; ++c) {
        const auto x = a[k].code[c];
        counts[c] += (x == b[k].code[c]) & (dense || x != 0);
      }
    }
#pragma omp simd reduction(+ : sum)
    for (size_t c = 0; c < 64; ++c) sum += counts[c];
    a += batch;
    b += batch;
    blocks -= batch;
  }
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

// Choose once per graph. Never execute a specialized function on an
// unsupported CPU, including when the executable was built elsewhere.
inline Counter counter(bool dense) {
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512BW__)
#ifdef RB_GRAPH_DISPATCH
  if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") &&
      __builtin_cpu_supports("popcnt"))
#endif
    return dense ? count_bytes512<true> : count_bytes512<false>;
#endif
  return dense ? count_bytes<true> : count_bytes<false>;
}

} // namespace rb_winners
