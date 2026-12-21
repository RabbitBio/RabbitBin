#include "../src/impl/rb_graph_coverage.h"
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

// Check both the selected kernel and the portable screen against the
// original double calculation, including nonaligned and partial tiles.
static void verify(const std::vector<float> &rows, int m,
                   rb_coverage::PackedRanks *ranks, bool grouped = false) {
  const size_t stride = 2 * m, count = rows.size() / stride;
  auto row = [&](size_t i) { return rows.data() + i * stride; };
  const rb_coverage::RankOrder identity;
  const size_t active = grouped ? ranks->group_rows(rows.data(), count) : count;
  for (size_t side : {1, 3, 4, 5, 15, 16, 17, 31, 32, 63, 77}) {
    std::vector<unsigned> visits(count * count);
    for (size_t start = 0; start < active; start += side) {
      const size_t stop = std::min(active, start + side);
      rb_coverage::RankTile tile(rows.data(), m, start, stop, identity);
      for (size_t i = 0; i < stop; i += 9) {
        const size_t end = std::min(i + 9, stop - 1);
        auto visit = [&](size_t x, size_t y) {
          if (x >= count || y >= count || x == y) throw std::runtime_error("invalid contig ID");
          if (!grouped && (x < i || x >= end || y < start || y >= stop || x >= y))
            throw std::runtime_error("out-of-tile rank pair");
          if (x > y) std::swap(x, y);
          ++visits[x * count + y];
        };
        if (ranks) ranks->visit(rows.data(), i, end, start, stop, visit);
        else tile.visit(rows.data(), i, end, visit);
      }
    }
    for (size_t i = 0; i < count; ++i)
      for (size_t j = i + 1; j < count; ++j) {
        bool expected = rb_coverage::mean_rank_similarity(row(i), row(j), m) >= rb_coverage::cutoff;
        if (visits[i * count + j] != unsigned(expected))
          throw std::runtime_error("batched rank screen changed scalar membership");
      }
  }
}

// Permutations on opposite sides of the cutoff, within one part per million.
static void boundary(int m, std::initializer_list<int> swaps, bool passes) {
  std::vector<float> raw(m), rows(4 * m);
  std::iota(raw.begin(), raw.end(), 1.f);
  rb_coverage::PackedRanks ranks(2, m);
  ranks.project_row(0, raw.data(), raw.data(), rows.data());
  int i = 0;
  for (int j : swaps) std::swap(raw[i++], raw[j]);
  ranks.project_row(1, raw.data(), raw.data(), rows.data() + 2 * m);
  const double score = rb_coverage::mean_rank_similarity(rows.data(), rows.data() + 2 * m, m);
  if ((score >= rb_coverage::cutoff) != passes || std::abs(score - rb_coverage::cutoff) > 1e-6)
    throw std::runtime_error("invalid cutoff fixture");
  verify(rows, m, &ranks);
  verify(rows, m, &ranks, true);
  verify(rows, m, nullptr);
}

// With three samples a single adjacent swap gives rho = 0.5. The
// unaltered channel can compensate, but a constant profile cannot.
static void dual_ranks() {
  const float up[] = {1, 2, 3}, swap[] = {1, 3, 2}, down[] = {3, 2, 1}, flat[] = {1, 1, 1};
  std::vector<float> rows(6 * 6);
  rb_coverage::PackedRanks ranks(6, 3);
  auto project = [&](int i, const float *a, const float *u, double expected) {
    float *out = rows.data() + 6 * i;
    ranks.project_row(i, a, u, out);
    if (std::abs(rb_coverage::mean_rank_similarity(rows.data(), out, 3) - expected) > 1e-6)
      throw std::runtime_error("two independent rank correlations required");
  };
  project(0, up, up, 1.);
  project(1, up, swap, .75);
  project(2, swap, up, .75);
  project(3, flat, up, .5);
  project(4, down, up, 0.);
  project(5, down, down, -1.);
  verify(rows, 3, &ranks);
  verify(rows, 3, &ranks, true);
  verify(rows, 3, nullptr);
}

static void dual_magnitudes() {
  // The all-read roots agree. The MAPQ roots differ by one in each sample,
  // so that channel alone falls below the cutoff but their mean passes.
  const float raw[] = {36, 49, 64, 9, 16, 25, 36, 49, 64, 4, 9, 16};
  const float prepared[] = {6, 7, 8, .3f, .4f, .5f, 6, 7, 8, .2f, .3f, .4f};
  rb_coverage::PackedRanks screen(2, 3);
  const rb_coverage::GraphCoverage graph(raw, prepared, 2, 3, screen);
  const double u = 1. - (1. / std::sqrt(6.5) + 1. / std::sqrt(12.5) + 1. / std::sqrt(20.5)) / 3;
  const double mean = (1. + u) * .5;
  if (u >= rb_coverage::cutoff || mean < rb_coverage::cutoff ||
      std::abs(graph.edge_weight(0, 1) - mean) > 1e-12)
    throw std::runtime_error("absolute similarity must average both raw depth channels");
}

static void dual_ratios() {
  // Two informative all-read samples and one informative MAPQ sample.
  // Pooling all active columns would give 2/3 instead of 5/8.
  const float raw[] = {4, 8, 4, 0, 4, 4, 2, 0};
  const float prepared[] = {2, std::sqrt(8.f), 4, 0, 2, 2, 2, 0};
  rb_coverage::PackedRanks screen(2, 2);
  const rb_coverage::GraphCoverage graph(raw, prepared, 2, 2, screen);
  if (graph.edge_weight(0, 1) != .625)
    throw std::runtime_error("two-sample ratios must give the channels equal weight");

  // Clip each magnitude separately, even when the MAPQ discrepancy exceeds one.
  const float single[] = {16, 16, 16, 0}, roots[] = {4, 16, 4, 0};
  rb_coverage::PackedRanks unused(2, 1);
  const rb_coverage::GraphCoverage one(single, roots, 2, 1, unused);
  if (one.compare(0, 1).absolute != .5 || one.compare(0, 1).relative != .5)
    throw std::runtime_error("clip within channels before averaging");
}

static void empty_profiles() {
  for (int m : {1, 2, 3, 5}) {
    std::vector<float> empty(4 * m);
    rb_coverage::PackedRanks screen(2, m);
    rb_coverage::GraphCoverage graph(empty.data(), empty.data(), 2, m, screen);
    if (graph.edge_weight(0, 1) != 0.)
      throw std::runtime_error("joint absence cannot support an edge");
    if (m >= 3 && screen.group_rows(graph.rank_rows(), 2) != 0)
      throw std::runtime_error("constant ranks cannot pass the screen");
  }
}

int main() {
  empty_profiles();
  dual_ratios();
  dual_ranks();
  dual_magnitudes();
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
      // Interleave matching ranks with independent ranks, ties and flat rows.
      if (i % 3 == 1) std::copy_n(raw.begin(), m, raw.begin() + m);
      rb_coverage::project_ranks(raw.data(), reference.data(), m);
      rb_coverage::project_ranks(raw.data() + m, reference.data() + m, m);
      ranks.project_row(i, raw.data(), raw.data() + m, row(i));
      if (!std::equal(reference.begin(), reference.end(), row(i)))
        throw std::runtime_error("rank packing changed the original projection");
    }
    verify(rows, m, &ranks);
    verify(rows, m, &ranks, true);
    // Include dots separated by a single binary32 step across the cutoff.
    std::fill_n(row(0), 3 * stride, 0.f);
    row(0)[0] = row(0)[m] = 1.f;
    row(1)[0] = row(1)[m] = std::nextafter(float(rb_coverage::cutoff), 0.f);
    row(2)[0] = row(2)[m] = std::nextafter(float(rb_coverage::cutoff), 1.f);
    verify(rows, m, nullptr);
  }
}
