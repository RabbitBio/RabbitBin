#include "../src/impl/rb_mapq_screen.h"
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

// Check both the selected kernel and the portable screen against the
// original double calculation, including nonaligned and partial tiles.
static void verify(const std::vector<float> &rows, int m,
                   const rb_coverage::PackedRanks *ranks) {
  const size_t stride = 2 * m, count = rows.size() / stride;
  auto row = [&](size_t i) { return rows.data() + i * stride; };
  for (size_t side : {1, 3, 4, 5, 15, 16, 17, 31, 32, 63, 77}) {
    std::vector<unsigned> visits(count * count);
    for (size_t start = 0; start < count; start += side) {
      const size_t stop = std::min(count, start + side);
      rb_coverage::MapqTile tile(row(start), m, stop - start);
      for (size_t i = 0; i < stop; i += 9) {
        const size_t end = std::min(i + 9, stop - 1);
        auto visit = [&](size_t x, size_t y) {
          if (x < i || x >= end || y < start || y >= stop || x >= y)
            throw std::runtime_error("out-of-tile MAPQ pair");
          ++visits[x * count + y];
        };
        if (ranks) ranks->visit(rows.data(), i, end, start, stop, visit);
        else tile.visit(rows.data(), i, end, start, visit);
      }
    }
    for (size_t i = 0; i < count; ++i)
      for (size_t j = i + 1; j < count; ++j) {
        bool expected = rb_coverage::mapq_rank_similarity(row(i), row(j), m) >= rb_coverage::cutoff;
        if (visits[i * count + j] != unsigned(expected))
          throw std::runtime_error("batched MAPQ screen changed scalar membership");
      }
  }
}

// Permutations on opposite sides of the cutoff, within one part per million.
static void boundary(int m, std::initializer_list<int> swaps, bool passes) {
  std::vector<float> raw(2 * m), rows(4 * m);
  std::iota(raw.begin() + m, raw.end(), 1.f);
  rb_coverage::PackedRanks ranks(2, m);
  ranks.project_row(0, raw.data(), rows.data());
  int i = 0;
  for (int j : swaps) std::swap(raw[m + i++], raw[m + j]);
  ranks.project_row(1, raw.data(), rows.data() + 2 * m);
  const double score = rb_coverage::mapq_rank_similarity(rows.data(), rows.data() + 2 * m, m);
  if ((score >= rb_coverage::cutoff) != passes || std::abs(score - rb_coverage::cutoff) > 1e-6)
    throw std::runtime_error("invalid cutoff fixture");
  verify(rows, m, &ranks);
  verify(rows, m, nullptr);
}

int main() {
  boundary(114, {31, 102, 111, 113}, false);
  boundary(88, {5, 64, 79, 82}, true);
  constexpr size_t count = 77;
  std::mt19937 rng(42);
  for (int m : {3, 4, 8, 10, 21, 23, 100, 127, 128, 129, 257}) {
    const size_t stride = 2 * m;
    std::vector<float> rows(count * stride), raw(stride), reference(stride);
    rb_coverage::PackedRanks ranks(count, m);
    auto row = [&](size_t i) { return rows.data() + i * stride; };
    for (size_t i = 0; i < count; ++i) {
      if (i % 6 != 5)
        for (size_t j = 0; j < stride; ++j)
          raw[j] = float(i % 11 ? rng() % 5 : 0);
      if (i == 3) std::iota(raw.begin(), raw.end(), 1.f);
      rb_coverage::project(raw.data(), reference.data(), m);
      ranks.project_row(i, raw.data(), row(i));
      if (!std::equal(reference.begin(), reference.end(), row(i)))
        throw std::runtime_error("rank packing changed the original projection");
    }
    verify(rows, m, &ranks);
    // Include dots separated by a single binary32 step across the cutoff.
    std::fill_n(row(0), 3 * stride, 0.f);
    row(0)[m] = 1.f;
    row(1)[m] = std::nextafter(float(rb_coverage::cutoff), 0.f);
    row(2)[m] = std::nextafter(float(rb_coverage::cutoff), 1.f);
    verify(rows, m, nullptr);
  }
}
