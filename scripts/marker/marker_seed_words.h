#pragma once
#include "marker_seed_index.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>

// Each match packs a 22-bit key and its 10-bit offset in the current chunk.
// The caller supplies count+4 residues and space for count output words.
namespace rb_words {
constexpr unsigned key_bits = 22;
constexpr size_t chunk_size = 1u << (32 - key_bits);
static_assert(RbSeedIndex::space <= (1u << key_bits));
using Probe = size_t (*)(const uint32_t *, const unsigned char *, size_t, uint32_t *);

inline size_t tail(const uint32_t *bitmap, const unsigned char *r, size_t count, uint32_t *out,
                   size_t q, size_t used) {
  for (; q < count; ++q) {
    const uint32_t a = r[q], b = r[q + 1], c = r[q + 2], d = r[q + 3], e = r[q + 4];
    if (std::max({a, b, c, d, e}) >= 20)
      continue;
    const uint32_t key = a * 160000 + b * 8000 + c * 400 + d * 20 + e;
    out[used] = key | (uint32_t(q) << key_bits);
    used += (bitmap[key >> 5] >> (key & 31)) & 1u;
  }
  return used;
}
inline size_t scalar(const uint32_t *bitmap, const unsigned char *r, size_t count, uint32_t *out) {
  return tail(bitmap, r, count, out, 0, 0);
}
} // namespace rb_words

// Keep optional instructions inside separately targeted functions. The same
// binary can run on x86-64 without AVX. Other platforms use the scalar path.
#if defined(__x86_64__) && (defined(__clang__) || (defined(__GNUC__) && __GNUC__ >= 8)) &&         \
    !defined(RB_MARKER_NO_SIMD)
#define RB_WORDS_DISPATCH 1
#include <immintrin.h>
namespace rb_words {
inline unsigned valid_lanes(__m128i a, __m128i b, __m128i c, __m128i d, __m128i e) {
  const auto largest = _mm_max_epu8(_mm_max_epu8(a, b), _mm_max_epu8(c, _mm_max_epu8(d, e)));
  const auto limit = _mm_set1_epi8(19);
  return _mm_movemask_epi8(_mm_cmpeq_epi8(_mm_max_epu8(largest, limit), limit));
}

__attribute__((target("avx2"))) inline size_t avx2(const uint32_t *bitmap, const unsigned char *r,
                                                   size_t count, uint32_t *out) {
  size_t used = 0, q = 0;
  for (; q + 8 <= count; q += 8) {
    const auto *p = r + q;
    const auto a = _mm_loadl_epi64((const __m128i *)(p + 0));
    const auto b = _mm_loadl_epi64((const __m128i *)(p + 1));
    const auto c = _mm_loadl_epi64((const __m128i *)(p + 2));
    const auto d = _mm_loadl_epi64((const __m128i *)(p + 3));
    const auto e = _mm_loadl_epi64((const __m128i *)(p + 4));
    const auto x =
        _mm256_add_epi32(_mm256_mullo_epi32(_mm256_cvtepu8_epi32(a), _mm256_set1_epi32(160000)),
                         _mm256_mullo_epi32(_mm256_cvtepu8_epi32(b), _mm256_set1_epi32(8000)));
    const auto y =
        _mm256_add_epi32(_mm256_mullo_epi32(_mm256_cvtepu8_epi32(c), _mm256_set1_epi32(400)),
                         _mm256_mullo_epi32(_mm256_cvtepu8_epi32(d), _mm256_set1_epi32(20)));
    const auto keys = _mm256_add_epi32(_mm256_add_epi32(x, y), _mm256_cvtepu8_epi32(e));
    // Clamp gather addresses even for malformed or ambiguous residues.
    const auto safe = _mm256_min_epu32(keys, _mm256_set1_epi32(RbSeedIndex::space - 1));
    const auto masks = _mm256_i32gather_epi32(reinterpret_cast<const int *>(bitmap),
                                              _mm256_srli_epi32(safe, 5), 4);
    const auto shifts = _mm256_and_si256(keys, _mm256_set1_epi32(31));
    const auto bits = _mm256_slli_epi32(_mm256_srlv_epi32(masks, shifts), 31);
    unsigned hits = valid_lanes(a, b, c, d, e) & _mm256_movemask_ps(_mm256_castsi256_ps(bits));
    if (hits) {
      alignas(32) uint32_t words[8];
      _mm256_store_si256(reinterpret_cast<__m256i *>(words), keys);
      do {
        unsigned lane = __builtin_ctz(hits);
        out[used++] = words[lane] | (uint32_t(q + lane) << key_bits);
        hits &= hits - 1;
      } while (hits);
    }
  }
  return tail(bitmap, r, count, out, q, used);
}

__attribute__((target("avx512f,popcnt"))) inline size_t
avx512(const uint32_t *bitmap, const unsigned char *r, size_t count, uint32_t *out) {
  size_t used = 0, q = 0;
  const auto lane = _mm512_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
  for (; q + 16 <= count; q += 16) {
    const auto *p = r + q;
    const auto a = _mm_loadu_si128((const __m128i *)(p + 0));
    const auto b = _mm_loadu_si128((const __m128i *)(p + 1));
    const auto c = _mm_loadu_si128((const __m128i *)(p + 2));
    const auto d = _mm_loadu_si128((const __m128i *)(p + 3));
    const auto e = _mm_loadu_si128((const __m128i *)(p + 4));
    const auto x =
        _mm512_add_epi32(_mm512_mullo_epi32(_mm512_cvtepu8_epi32(a), _mm512_set1_epi32(160000)),
                         _mm512_mullo_epi32(_mm512_cvtepu8_epi32(b), _mm512_set1_epi32(8000)));
    const auto y =
        _mm512_add_epi32(_mm512_mullo_epi32(_mm512_cvtepu8_epi32(c), _mm512_set1_epi32(400)),
                         _mm512_mullo_epi32(_mm512_cvtepu8_epi32(d), _mm512_set1_epi32(20)));
    const auto keys = _mm512_add_epi32(_mm512_add_epi32(x, y), _mm512_cvtepu8_epi32(e));
    // Invalid words never touch the bitmap. Compress in ascending position order.
    const __mmask16 valid = valid_lanes(a, b, c, d, e);
    const auto masks = _mm512_mask_i32gather_epi32(_mm512_setzero_si512(), valid,
                                                   _mm512_srli_epi32(keys, 5), bitmap, 4);
    const auto shifts = _mm512_and_si512(keys, _mm512_set1_epi32(31));
    const auto hits =
        _mm512_test_epi32_mask(_mm512_srlv_epi32(masks, shifts), _mm512_set1_epi32(1));
    const auto pos = _mm512_add_epi32(lane, _mm512_set1_epi32(q));
    _mm512_mask_compressstoreu_epi32(out + used, hits,
                                     _mm512_or_si512(keys, _mm512_slli_epi32(pos, key_bits)));
    used += __builtin_popcount(hits);
  }
  return tail(bitmap, r, count, out, q, used);
}
} // namespace rb_words
#endif

namespace rb_words {
inline Probe select_probe() {
#ifdef RB_WORDS_DISPATCH
  if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("popcnt"))
    return avx512;
  if (__builtin_cpu_supports("avx2"))
    return avx2;
#endif
  return scalar;
}
} // namespace rb_words
