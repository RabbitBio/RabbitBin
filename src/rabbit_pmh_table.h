#pragma once
#include "probmh.h"
#include <array>

// For a four-base canonical word the random stream is a function of the word,
// sketch width and seed alone. Weight multiplies each register arrival by
// 1/weight. Tabulate the unit-weight arrivals with the ordinary generator,
// including its exact post-permutation winner IDs.
namespace rabbit_pmh {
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

class Table {
  struct Entry {
    double time;
    uint64_t winner;
    uint8_t key;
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
        temp[r][n] = {sketch.getRegisters()[r], sketch.getWinners()[r], uint8_t(key)};
      ++n;
    }
    assert(n == canonical);
    for (unsigned r = 0; r < m; ++r) {
      auto &row = temp[r];
      std::sort(row.begin(), row.end(), [](const Entry &a, const Entry &b) {
        return a.time < b.time || (a.time == b.time && a.key < b.key);
      });
      std::copy_n(row.begin(), prefix, first[r].begin());
      std::copy(row.begin() + prefix, row.end(), rest[r].begin());
    }
  }

  void evaluate(const Weights &weights, uint32_t *folded, uint64_t *full) const {
    const double inf = std::numeric_limits<double>::infinity();
    double min_inverse = inf;
    Weights inv;
    for (unsigned k = 0; k < words; ++k) {
      inv[k] = weights[k] > 0 ? 1. / weights[k] : inf;
      min_inverse = std::min(min_inverse, inv[k]);
    }
    if (min_inverse == inf) {
      std::fill_n(folded, width, 0u);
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
          winner = e.winner;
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
      folded[r] = uint32_t(winner ^ (winner >> 32));
    }
  }
};
} // namespace rabbit_pmh
