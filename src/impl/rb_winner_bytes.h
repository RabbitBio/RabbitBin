#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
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

// A PMH score is a monotone function of the (integer) number of matches.
// Use its distinct *stored float* rank, not a quantized score. Equal scores
// retain the same smaller-neighbour-first ordering as the 64-bit key.
// Only the fixed-size, mutual top-k path can use this representation.
class PackedTopK {
  unsigned bits = 0;
  uint32_t mask = 0;
  size_t stride = 0;
  std::unique_ptr<uint32_t[]> data;
  std::vector<float> scores;

public:
  std::vector<uint32_t> prefix;

  bool init(size_t n, size_t k, const std::vector<float> &table) {
    // Leave unusually large limits to the incremental heap allocator.
    if (n < 2 || n > UINT32_MAX || !k || k > 256 || k > n || table.empty()) return false;
    for (size_t top = n - 1; top; top >>= 1) ++bits;
    if (bits == 32) return false;
    mask = (uint32_t(1) << bits) - 1;
    scores.push_back(0.f);
    prefix.reserve(table.size());
    for (float score : table) {
      if (!(score >= scores.back())) return false;
      if (score > scores.back()) scores.push_back(score);
      if (scores.size() - 1 > (UINT32_MAX >> bits)) return false;
      prefix.push_back(uint32_t(scores.size() - 1) << bits);
    }
    // No zero-fill. Only the first size entries of a row may be read.
    stride = k;
    if (stride > SIZE_MAX / sizeof(uint32_t) / n) return false;
    data.reset(new uint32_t[n * stride]);
    return true;
  }
  explicit operator bool() const { return bool(data); }
  uint32_t key(uint32_t high, uint32_t other) const { return high | (mask - other); }
  uint32_t *row(size_t i) { return data.get() + stride * i; }
  uint32_t id(uint32_t entry) const { return mask - (entry & mask); }
  // Caller owns the row. Return zero while the row has space.
  uint32_t offer(size_t i, uint32_t &size, uint32_t entry) {
    auto *v = row(i);
    if (size < stride) {
      v[size++] = entry;
      if (size < stride) return 0;
      std::make_heap(v, v + size, std::greater<uint32_t>());
    } else if (entry > v[0]) {
      size_t a = 0;
      for (size_t l = 1; l < stride; l = a * 2 + 1) {
        const size_t child = l + (l + 1 < stride && v[l + 1] < v[l]);
        if (entry <= v[child]) break;
        v[a] = v[child];
        a = child;
      }
      v[a] = entry;
    }
    return v[0];
  }
  // Reorder fields only after all heap operations have finished. Now
  // unsigned order equals neighbour order, enabling ordinary binary search.
  void sort_row(size_t i, uint32_t size) {
    auto *v = row(i);
    for (size_t q = 0; q < size; ++q)
      v[q] = (id(v[q]) << (32 - bits)) | (v[q] >> bits);
    std::sort(v, v + size);
  }
  uint32_t neighbour(uint32_t v) const { return v >> (32 - bits); }
  float similarity(uint32_t v) const { return scores[v & (UINT32_MAX >> bits)]; }
  bool reciprocal(uint32_t i, uint32_t v, uint32_t count) const {
    const uint32_t reverse = (i << (32 - bits)) | (v & (UINT32_MAX >> bits));
    const auto *p = data.get() + stride * neighbour(v);
    return std::binary_search(p, p + count, reverse);
  }
  void release() { data.reset(); }
};
} // namespace rb_winners
