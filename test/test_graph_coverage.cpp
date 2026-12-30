#include "../src/impl/rb_absolute_screen.h"
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

// Permutations on opposite sides of the cutoff, within one part per million.
static void boundary(int m, std::initializer_list<int> swaps, bool passes) {
  std::vector<float> raw(m), rows(4 * m);
  std::iota(raw.begin(), raw.end(), 1.f);
  for (int c : {0, 1}) rb_coverage::project_ranks(raw.data(), rows.data() + c * m, m);
  int i = 0;
  for (int j : swaps) std::swap(raw[i++], raw[j]);
  for (int c : {2, 3}) rb_coverage::project_ranks(raw.data(), rows.data() + c * m, m);
  const double score = rb_coverage::mean_rank_similarity(rows.data(), rows.data() + 2 * m, m);
  if ((score >= rb_coverage::cutoff) != passes || std::abs(score - rb_coverage::cutoff) > 1e-6)
    throw std::runtime_error("invalid cutoff fixture");
}

// With three samples a single adjacent swap gives rho = 0.5. The
// unaltered channel can compensate, but a constant profile cannot.
static void dual_ranks() {
  const float up[] = {1, 2, 3}, swap[] = {1, 3, 2}, down[] = {3, 2, 1}, flat[] = {1, 1, 1};
  std::vector<float> rows(6 * 6);
  auto project = [&](int i, const float *a, const float *u, double expected) {
    float *out = rows.data() + 6 * i;
    rb_coverage::project_ranks(a, out, 3);
    rb_coverage::project_ranks(u, out + 3, 3);
    if (std::abs(rb_coverage::mean_rank_similarity(rows.data(), out, 3) - expected) > 1e-6)
      throw std::runtime_error("two independent rank correlations required");
  };
  project(0, up, up, 1.);
  project(1, up, swap, .75);
  project(2, swap, up, .75);
  project(3, flat, up, .5);
  project(4, down, up, 0.);
  project(5, down, down, -1.);
}

// Independently construct the row layout consumed by the graph. Fill the
// shares with sentinels so accidental use for graph magnitudes is visible.
static std::vector<float> prepared_roots(const std::vector<float> &raw, int m) {
  std::vector<float> prepared(raw.size() * 2, -1.f);
  for (size_t i = 0; i < raw.size(); ++i)
    prepared[(i / m) * 2 * m + i % m] = std::sqrt(raw[i]);
  return prepared;
}

static void raw_rank_precision() {
  // The next float above one is distinct in raw depth but rounds to one
  // after taking its square root. Both channels must retain the higher rank.
  const float high = std::nextafter(1.f, 2.f);
  const std::vector<float> raw = {1, high, 1, 1, high, 1, 1, high, 1, 1, high, 1};
  const auto prepared = prepared_roots(raw, 3);
  const rb_coverage::GraphCoverage graph(raw.data(), prepared.data(), 2, 3);
  if (std::abs(graph.compare(0, 1).relative - 1.) > 1e-6)
    throw std::runtime_error("rank both raw coverage profiles before rounding can create ties");
}

static void dual_magnitudes() {
  // The all-read roots agree. The MAPQ roots differ by one in each sample,
  // so that channel alone falls below the cutoff but their mean passes.
  const std::vector<float> raw = {36, 49, 64, 9, 16, 25, 36, 49, 64, 4, 9, 16};
  const auto prepared = prepared_roots(raw, 3);
  const rb_coverage::GraphCoverage graph(raw.data(), prepared.data(), 2, 3);
  const double u = 1. - (1. / std::sqrt(6.5) + 1. / std::sqrt(12.5) + 1. / std::sqrt(20.5)) / 3;
  const double mean = (1. + u) * .5;
  if (u >= rb_coverage::cutoff || mean < rb_coverage::cutoff ||
      std::abs(graph.absolute(0, 1) - mean) > 1e-12 || graph.edge_weight(0, 1) != graph.absolute(0, 1))
    throw std::runtime_error("absolute similarity must average both raw depth channels");
}

static void dual_weighted_jaccard() {
  // The two channels have different total depths but equal weight.
  const std::vector<float> raw = {4, 8, 4, 0, 4, 4, 2, 0};
  const auto prepared = prepared_roots(raw, 2);
  const rb_coverage::GraphCoverage graph(raw.data(), prepared.data(), 2, 2);
  const double expected = .5 * (8. / 12. + 2. / 4.);
  if (graph.compare(0, 1).relative != expected || graph.edge_weight(1, 0) != expected)
    throw std::runtime_error("average the two depth Jaccards after summing over samples");

  // Clip each magnitude separately, even when the MAPQ discrepancy exceeds one.
  const std::vector<float> single{16, 16, 16, 0};
  const auto roots = prepared_roots(single, 1);
  const rb_coverage::GraphCoverage one(single.data(), roots.data(), 2, 1);
  if (one.compare(0, 1).absolute != .5 || one.compare(0, 1).relative != .5)
    throw std::runtime_error("clip within channels before averaging");
}

static void empty_profiles() {
  for (int m : {1, 2, 3, 5}) {
    std::vector<float> empty(8 * m);
    rb_coverage::GraphCoverage graph(empty.data(), empty.data(), 2, m);
    if (graph.edge_weight(0, 1) != 0.)
      throw std::runtime_error("joint absence cannot support an edge");
    if (graph.absolute(0, 1) != 1.)
      throw std::runtime_error("empty columns contribute zero absolute difference");
  }
}

static void missing_mapq() {
  for (int m : {1, 2, 3}) {
    // The all-read similarity alone fails, but its mean with 1 would pass.
    std::vector<float> raw(4 * m);
    std::fill_n(raw.begin(), m, 4.f);
    std::fill_n(raw.begin() + 2 * m, m, 9.f);
    const auto prepared = prepared_roots(raw, m);
    const rb_coverage::GraphCoverage graph(raw.data(), prepared.data(), 2, m);
    const auto sim = graph.compare(0, 1);
    const double regular = 1. - 1. / std::sqrt(6.5);
    const double expected = m <= 2 ? regular : .5 * (regular + 1.);
    if (std::abs(sim.absolute - expected) > 1e-12 ||
        sim.relative != (m <= 2 ? 4. / 9. : 0.))
      throw std::runtime_error("jointly missing MAPQ must not reward small-sample pairs");
  }

  // Even a single MAPQ observation on just one endpoint keeps both channels.
  const std::vector<float> raw{10, 12, 0, 0, 10, 12, 0, 1};
  const auto prepared = prepared_roots(raw, 2);
  const rb_coverage::GraphCoverage graph(raw.data(), prepared.data(), 2, 2);
  if (graph.compare(0, 1).relative != .5 || graph.compare(1, 0).relative != .5)
    throw std::runtime_error("partially observed MAPQ must contribute");
}

// Every unordered pair has to appear exactly once if it passes the
// original double-precision test, including on partial or overlapping tiles.
static void check_screen(const std::vector<float> &raw, int m) {
  const size_t n = raw.size() / (2 * m);
  const auto prepared = prepared_roots(raw, m);
  const rb_coverage::GraphCoverage coverage(raw.data(), prepared.data(), n, m);
  const rb_coverage::AbsoluteScreen screen(coverage, n, m);
  std::vector<int> seen(n * n);
  for (size_t i = 0; i < n; i += 41) {
    const size_t end = std::min(n, i + 41);
    for (size_t j = 0; j < n; j += 19) {
      if (!screen.overlaps(end, j)) continue;
      screen.visit(i, end, j, std::min(n, j + 19), [&](size_t a, size_t b) {
        if (a >= n || b >= n || a >= b) throw std::runtime_error("invalid screen positions");
        a = screen.id(a);
        b = screen.id(b);
        if (a >= n || b >= n || a == b) throw std::runtime_error("invalid screen endpoints");
        if (a > b) std::swap(a, b);
        ++seen[a * n + b];
      });
    }
  }
  for (size_t i = 0; i < n; ++i)
    for (size_t j = i + 1; j < n; ++j)
      if (seen[i * n + j] != int(coverage.absolute(i, j) >= rb_coverage::cutoff))
        throw std::runtime_error("screen changed the PMH candidate pool");
}

static void screening() {
  check_screen({}, 3);
  std::mt19937 rng(42);
  for (int m : {1, 2, 3, 7, 8, 9, 16, 17, 24, 25, 32, 33, 257, 258}) {
    std::vector<float> raw(133 * 2 * m);
    for (int i = 1; i < 133; ++i) {
      for (int j = 0; j < m; ++j) {
        const int k = i * (2 * m) + j;
        if (j % 7 == 6) continue; // zero coverage column
        raw[k] = i == 132 && !j ? 1e12f : float(rng() % 43);
        raw[k + m] = i % 3 ? raw[k] : float(rng() % 43);
      }
    }
    check_screen(raw, m);
    if (m <= 2) {
      // Mix empty and observed MAPQ profiles across full and partial blocks.
      for (int i = 0; i < 133; ++i)
        if (i % 3) std::fill_n(raw.begin() + (2 * i + 1) * m, m, 0.f);
      check_screen(raw, m);
    }
    std::fill(raw.begin(), raw.end(), 0.f);
    check_screen(raw, m);
  }
  // Opposite profiles have equal norms. Their byte differences can
  // saturate, so test both the saturating kernel and scalar fallback.
  for (int m : {1024, 3600}) {
    std::vector<float> raw(8 * 2 * m);
    for (int i = 0; i < 8; ++i)
      for (int j = 0; j < 2 * m; ++j)
        raw[i * 2 * m + j] = ((i + j) % 2) ? float(10 + i) : 0.f;
    check_screen(raw, m);
  }
  // Two symmetric rows with mean depth one, straddling the cutoff by
  // a few float ULPs. A large projection error must not decide either case.
  const double d = 1. - rb_coverage::cutoff;
  const float h = float(d * std::sqrt(1. - d * d / 4));
  for (float e : {h - 1e-6f, h + 1e-6f}) {
    check_screen({1.f + e, 1.f + e, 1.f - e, 1.f - e}, 1);
    check_screen({1.f + e, 0.f, 1.f - e, 0.f}, 1);
  }
  check_screen({2.f, 0.f, 0.f, 2.f}, 1);
}

int main() {
  screening();
  empty_profiles();
  missing_mapq();
  dual_weighted_jaccard();
  dual_ranks();
  raw_rank_precision();
  dual_magnitudes();
  boundary(114, {31, 102, 111, 113}, false);
  boundary(88, {5, 64, 79, 82}, true);
}
