#pragma once
#include "probmh.h"
#include <array>

// For a four-base canonical word the random stream is a function of the word,
// sketch width and seed alone. Weight multiplies each register arrival by
// 1/weight. Tabulate the unit-weight arrivals with the ordinary generator,
// including its exact post-permutation winner IDs.
namespace rabbit_pmh {
// ═══════════════════════════════════════════════════════════════════════════
// 2-bit lex encoding LUT  (A/a→0, C/c→1, G/g→2, T/t→3; else→255)
// ═══════════════════════════════════════════════════════════════════════════
static const uint8_t RB_BASE_ENC_LUT[256] = {
    255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,
    255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,
    255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,
    255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,
    255,  0,255,  1,255,255,255,  2,255,255,255,255,255,255,255,255,
    255,255,255,255,  3,255,255,255,255,255,255,255,255,255,255,255,
    255,  0,255,  1,255,255,255,  2,255,255,255,255,255,255,255,255,
    255,255,255,255,  3,255,255,255,255,255,255,255,255,255,255,255,
    255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,
    255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,
    255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,
    255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,
    255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,
    255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,
    255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,255,
};


constexpr unsigned words = 256;
constexpr unsigned canonical = 136;
using Weights = std::array<double, words>;

inline constexpr auto canonical_key = [] {
  std::array<uint8_t, words> result{};
  for (unsigned k = 0; k < words; ++k) {
    unsigned rc = 0;
    for (int q = 0; q < 4; ++q)
      rc = 4 * rc + ((k >> (2 * q) & 3) ^ 3u);
    result[k] = uint8_t(std::min(k, rc));
  }
  return result;
}();

// Column equality is defined on the folded values, including the zero
// sentinel. Preserve that definition even when several keys collide.
inline uint16_t fold16(uint32_t w) {
  if (!w) return 0;
  const auto h = uint16_t(w ^ (w >> 16));
  return h ? h : uint16_t(1);
}

class Table {
  struct Entry {
    double time;
    uint64_t winner;
    uint8_t key, code;
  };
  static constexpr size_t prefix = 4;
  // The common case touches only the first few entries per register. Keep
  // those contiguous across registers. Rare or highly skewed words still
  // have a complete tail, with no truncation or top-k approximation.
  std::vector<std::array<Entry, prefix>> first;
  std::vector<std::array<Entry, canonical - prefix>> rest;

public:
  const uint32_t width;
  const uint64_t seed;
  Table(uint32_t m, uint64_t hash_seed) : first(m), rest(m), width(m), seed(hash_seed) {
    Sketch::ProbMinHash4 sketch(m, 4, seed);
    std::vector<std::array<Entry, canonical>> temp(m);
    unsigned n = 0;
    for (unsigned key = 0; key < words; ++key) {
      if (canonical_key[key] != key)
        continue;
      sketch.reset();
      sketch.addHash(key, 1.);
      for (unsigned r = 0; r < m; ++r)
        temp[r][n] = {sketch.getRegisters()[r], sketch.getWinners()[r], uint8_t(key), 0};
      ++n;
    }
    assert(n == canonical);
    static_assert(canonical <= UINT8_MAX, "canonical keys must fit in a byte");
    // Number the distinct nonzero folded values once per column. Clear
    // just the entries touched by that column before building the next.
    std::vector<uint8_t> codes(1u << 16);
    auto id = [](uint64_t w) { return fold16(uint32_t(w ^ (w >> 32))); };
    for (unsigned r = 0; r < m; ++r) {
      auto &row = temp[r];
      uint8_t next = 0;
      for (auto &entry : row) {
        const uint16_t h = id(entry.winner);
        if (h && !codes[h]) codes[h] = ++next;
        entry.code = codes[h];
      }
      for (const auto &entry : row) codes[id(entry.winner)] = 0;
      std::sort(row.begin(), row.end(), [](const Entry &a, const Entry &b) {
        return a.time < b.time || (a.time == b.time && a.key < b.key);
      });
      std::copy_n(row.begin(), prefix, first[r].begin());
      std::copy(row.begin() + prefix, row.end(), rest[r].begin());
    }
  }

  void evaluate(const Weights &weights, uint32_t *folded, uint64_t *full) const {
    evaluate_impl<false>(weights, folded, full, nullptr);
  }

  void evaluate_bytes(const Weights &weights, uint8_t *codes) const {
    evaluate_impl<true>(weights, nullptr, nullptr, codes);
  }

private:
  template <bool compact>
  void evaluate_impl(const Weights &weights, uint32_t *folded, uint64_t *full, uint8_t *codes) const {
    const double inf = std::numeric_limits<double>::infinity();
    double min_inverse = inf;
    Weights inv;
    for (unsigned k = 0; k < words; ++k) {
      inv[k] = weights[k] > 0 ? 1. / weights[k] : inf;
      min_inverse = std::min(min_inverse, inv[k]);
    }
    if (min_inverse == inf) {
      if constexpr (compact) std::fill_n(codes, width, uint8_t(0));
      else std::fill_n(folded, width, 0u);
      if (full)
        std::fill_n(full, width, 0u);
      return;
    }
    for (unsigned r = 0; r < width; ++r) {
      double best = inf;
      uint64_t winner = 0;
      unsigned best_key = words;
      auto consider = [&](const Entry &e) {
        // Every remaining arrival has at least this lower bound. Keep
        // exact ties for the earlier word in the original ascending loop.
        if (e.time * min_inverse > best)
          return false;
        const double value = e.time * inv[e.key];
        if (value < best || (value == best && value < inf && e.key < best_key)) {
          best = value;
          if constexpr (compact) winner = e.code;
          else winner = e.winner;
          best_key = e.key;
        }
        return true;
      };
      size_t i = 0;
      for (; i < prefix && consider(first[r][i]); ++i) {
      }
      if (i == prefix)
        for (const auto &e : rest[r])
          if (!consider(e))
            break;
      if (full)
        full[r] = winner;
      if constexpr (compact) codes[r] = uint8_t(winner);
      else folded[r] = uint32_t(winner ^ (winner >> 32));
    }
  }
};
} // namespace rabbit_pmh
