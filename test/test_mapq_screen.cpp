#include "../src/impl/rb_mapq_screen.h"
#include <cmath>
#include <random>
#include <stdexcept>
#include <vector>

int main() {
  constexpr size_t count = 77;
  std::mt19937 rng(42);
  for (int m : {3, 4, 8, 10, 21, 23, 100, 257}) {
    const size_t stride = 2 * m;
    std::vector<float> rows(count * stride), raw(stride);
    auto row = [&](size_t i) { return rows.data() + i * stride; };
    for (size_t i = 0; i < count; ++i) {
      for (size_t j = 0; j < stride; ++j)
        raw[j] = float(i % 11 ? rng() % 5 : 0);
      rb_coverage::project(raw.data(), row(i), m);
      if (i % 6 == 5) std::copy_n(row(i - 1), stride, row(i));
    }
    // Include dots separated by a single binary32 step across the cutoff.
    std::fill_n(row(0), 3 * stride, 0.f);
    row(0)[m] = 1.f;
    row(1)[m] = std::nextafter(float(rb_coverage::cutoff), 0.f);
    row(2)[m] = std::nextafter(float(rb_coverage::cutoff), 1.f);
    for (size_t side : {1, 3, 4, 5, 15, 16, 17, 31, 32, 63, 77}) {
      std::vector<unsigned> visits(count * count);
      for (size_t start = 0; start < count; start += side) {
        const size_t stop = std::min(count, start + side);
        rb_coverage::MapqTile tile(row(start), m, stop - start);
        for (size_t i = 0; i < stop; i += 9) {
          const size_t end = std::min(i + 9, stop - 1);
          tile.visit(rows.data(), i, end, start, [&](size_t x, size_t y) {
            if (x < i || x >= end || y < start || y >= stop || x >= y)
              throw std::runtime_error("out-of-tile MAPQ pair");
            ++visits[x * count + y];
          });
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
}
