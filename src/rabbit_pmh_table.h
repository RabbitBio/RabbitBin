#pragma once
#include "probmh.h"
#include <array>

// The canonical word seeds the PMH random stream. Its dense ID is only
// used to identify the winner after comparing weighted arrival times.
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
using Weights = std::array<double, canonical>;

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

// 16 self-reverse-complements and 120 pairs give 136 canonical words.
// Assign IDs 1..136 in ascending key order, reserving zero for empty slots.
inline constexpr auto keys = [] {
  std::array<uint8_t, canonical> result{};
  unsigned n = 0;
  for (unsigned k = 0; k < words; ++k)
    if (canonical_key[k] == k) result[n++] = uint8_t(k);
  return result;
}();
static_assert(canonical <= UINT8_MAX);
inline constexpr uint8_t winner_id(unsigned index) { return uint8_t(index + 1); }

// Large sketches avoid the arrival table. Use the same keys, weights and
// tie order, writing IDs exactly when the generator replaces a winner.
inline void generate(Sketch::ProbMinHash4 &sketch, const Weights &weights, uint8_t *codes) {
  sketch.reset();
  std::fill_n(codes, sketch.getM(), uint8_t(0));
  for (unsigned i = 0; i < canonical; ++i)
    if (weights[i] > 0) sketch.addHashWithCode(keys[i], weights[i], winner_id(i), codes);
}

class Table {
  struct Entry {
    double time;
    uint8_t index;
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
    for (unsigned i = 0; i < canonical; ++i) {
      sketch.reset();
      sketch.addHash(keys[i], 1.);
      for (unsigned r = 0; r < m; ++r)
        temp[r][i] = {sketch.getRegisters()[r], uint8_t(i)};
    }
    for (unsigned r = 0; r < m; ++r) {
      auto &row = temp[r];
      std::sort(row.begin(), row.end(), [](const Entry &a, const Entry &b) {
        return a.time < b.time || (a.time == b.time && a.index < b.index);
      });
      std::copy_n(row.begin(), prefix, first[r].begin());
      std::copy(row.begin() + prefix, row.end(), rest[r].begin());
    }
  }

  void evaluate(const Weights &weights, uint8_t *codes) const {
    const double inf = std::numeric_limits<double>::infinity();
    double min_inverse = inf;
    Weights inv;
    for (unsigned k = 0; k < canonical; ++k) {
      inv[k] = weights[k] > 0 ? 1. / weights[k] : inf;
      min_inverse = std::min(min_inverse, inv[k]);
    }
    if (min_inverse == inf) {
      std::fill_n(codes, width, uint8_t(0));
      return;
    }
    for (unsigned r = 0; r < width; ++r) {
      double best = inf;
      unsigned best_index = canonical;
      auto consider = [&](const Entry &e) {
        // Every remaining arrival has at least this lower bound. Keep
        // exact ties for the earlier word in the original ascending loop.
        if (e.time * min_inverse > best)
          return false;
        const double value = e.time * inv[e.index];
        if (value < best || (value == best && value < inf && e.index < best_index)) {
          best = value;
          best_index = e.index;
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
      codes[r] = best_index == canonical ? 0 : winner_id(best_index);
    }
  }
};
} // namespace rabbit_pmh
