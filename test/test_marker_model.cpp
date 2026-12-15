// Numerical regression checks independent of external data.
#include "src/marker/model.h"
#include "src/impl/rb_tasks.h"
#include "scripts/marker/marker_scan.h"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <future>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace rb_marker;

static void check_ungapped_match_bits() {
  // Count start pairs separately for each length to check the closed form.
  // The largest case would overflow a 32-bit product.
  for (size_t n : {1, 20, 101, 100000})
    for (size_t m : {1, 5, 20, 100, 10000}) {
      uint64_t count = 0;
      for (size_t k = 1; k <= std::min(n, m); ++k)
        count += uint64_t(n - k + 1) * (m - k + 1);
      const double bits = rb_scan::ungapped_match_bits(n, m);
      if (!std::isfinite(bits) || std::abs(bits - std::log2(double(count))) > 1e-12)
        throw std::runtime_error("incorrect ungapped match description length");
    }
}

static void check_shared_workers() {
  for (int workers : {1, 2, 5}) {
    rb_tasks::InputPool pool(workers);
    std::vector<std::atomic<int>> visits(503);
    for (auto &v : visits) v = 0;
    std::vector<std::future<void>> futures;
    for (auto source : {rb_tasks::InputPool::depth, rb_tasks::InputPool::screen,
                        rb_tasks::InputPool::post_depth, rb_tasks::InputPool::scoring,
                        rb_tasks::InputPool::graph}) {
      futures.push_back(pool.submit(source, visits.size(), [&](size_t i) { ++visits[i]; }));
    }
    for (auto &f : futures) f.get();
    pool.each(rb_tasks::InputPool::assembly, 0, [](size_t) { std::abort(); });
    auto failed = pool.submit(rb_tasks::InputPool::graph, 17, [](size_t i) {
      if (i == 4) throw std::runtime_error("task failed");
    });
    bool caught = false;
    try { failed.get(); } catch (const std::runtime_error &) { caught = true; }
    if (!caught) throw std::runtime_error("lost task exception");
    pool.each(rb_tasks::InputPool::assembly, visits.size(), [&](size_t i) { ++visits[i]; });
    pool.finish();

    rb_tasks::run(workers, [&] {
      rb_tasks::dynamic(visits.size(), workers, [&](size_t i) { ++visits[i]; });
      rb_tasks::each(visits.size(), workers, [&](size_t i) { ++visits[i]; });
    });
    for (auto &v : visits)
      if (v != 8) throw std::runtime_error("range repeated or skipped");
  }
}

static void check_depth() {
  rb_tasks::InputPool pool(2);
  float large[] = {4, 9, 0, 4, 1, 0, 0, 0}, small[] = {0, 16, 1, 2};
  Inputs input{{nullptr, nullptr, 2}, {2500, 3000, 1500}, large, small, 2};
  // The two long rows give a prior of 1, regardless of the short row.
  const auto depth = prepare_depth(input, pool);
  const std::vector<float> expected = {2, 3, 0, float(std::sqrt(4./5)), 1, 0, 0, 0,
                                       0, 4, .5f, float(std::sqrt(.5))};
  if (depth.d != 4 || depth.x != expected) throw std::runtime_error("dual depth transform");
  large[3] = 0;
  if (prepare_depth(input, pool).x[3] != 0) throw std::runtime_error("zero MAPQ total");
  for (float invalid : {-1.f, std::numeric_limits<float>::infinity(),
                        std::numeric_limits<float>::quiet_NaN()}) {
    small[2] = invalid;
    try { prepare_depth(input, pool); } catch (const std::runtime_error &) { continue; }
    throw std::runtime_error("accepted invalid depth");
  }
  pool.finish();
}

// One sample, all MAPQ features zero. Nonnegative first coordinates are
// already square-root transformed. Every row is 2500 bp.
static void check_partition(const char *name, const std::vector<float> &x, const SplitBins &split,
                            size_t minimum, const Labels &expected, const std::string &hits = {}) {
  std::vector<std::string> names;
  DepthFeatures depth;
  depth.d = 2;
  for (float v : x) {
    names.push_back(std::to_string(names.size()));
    depth.lengths.push_back(2500);
    depth.x.insert(depth.x.end(), {v, 0});
  }
  depth.names = {names.data(), nullptr, names.size()};
  for (int workers : {1, 4})
    if (refine_partition(depth, split, minimum, workers, hits) != expected)
      throw std::runtime_error(name);
}

static void check_scale_and_markers() {
  // Lengths set the shared scale but do not weight the centre. The
  // two-member bin has mean 1, variance 1 and scale 2 / (1 + 1/4) = 1.6.
  const std::string names[] = {"a", "b", "c", "d"};
  const DepthFeatures depth{2, {names, nullptr, 4}, {2500, 10000, 2500, 2500},
                            {0, 0, 2, 0, 3.5f, 0, 3.6f, 0}};
  if (refine_partition(depth, {{0, 1}}, 12500, 2) != Labels{0, 0, 0, -1})
    throw std::runtime_error("pooled inverse-length scale");
  const float a[] = {0, 4, 3, 1}, b[] = {2, 2, 7, 1};
  if (depth_distance(a, b, {1, 2, 4, 1}) != 1.25f)
    throw std::runtime_error("shared distance normalization");

  std::vector<Bin> bins(2);
  const std::string repeated[] = {"r", "r", "a", "b"};
  const auto hits = assign_markers(bins, {repeated, nullptr, 4}, {-1, 0, 0, 1},
                                   "r 7\na 2 2\na 119\nb 0\n");
  if (bins[0].markers.count() != 2 || !bins[0].markers[2] || !bins[0].markers[119] ||
      bins[1].markers.count() != 1 || !bins[1].markers[0] ||
      hits.size() != 3 || !hits.at(0)[7] || hits.count(1) || hits.at(2) != bins[0].markers)
    throw std::runtime_error("repeated marker groups or names");
  try { assign_markers(bins, depth.names, {0, 0, -1, -1}, "a 120\n"); }
  catch (const std::runtime_error &) { return; }
  throw std::runtime_error("accepted invalid marker ID");
}

static void check_recruitment() {
  // Centres 1 and 3 share marker 0. Only the first carries marker 7.
  // At 1.9 the closest wins even by a small margin, unless it conflicts.
  // At 2 the tie stands even if only one core is compatible.
  check_partition("depth before markers", {0, 2, 3, 2, 1.9f, 1.9f, 2.1f, 2}, {{0, 1}, {2}},
                  0, {0, 0, 1, -1, 0, -1, 1, -1}, "0 0 7\n2 0\n5 7\n6 7\n7 7\n");
  check_partition("released rows keep individual markers", {0, 0, 0, 0, 0},
                  {{0, 1, 2}, {3, 4}}, 7500, {0, 0, 0, -1, 0}, "0 1\n3 1\n4 8\n");
  check_partition("inclusive unit radius", {0, 2, 3, std::nextafter(3.f, 4.f)},
                  {{0, 1}}, 5000, {0, 0, 0, -1});

  // Both original core members contribute markers. The unassigned long
  // row and the first short row conflict. The next two rows can share a
  // marker absent from the frozen core. The final row carries no marker.
  const std::string large[] = {"a", "b", "c"}, small[] = {"d", "e", "f", "g"};
  const DepthFeatures depth{2, {large, small, 3}, {2500, 2500, 2500, 1000, 1000, 1000, 1000},
                            std::vector<float>(14, 0)};
  for (int workers : {1, 4}) {
    auto labels = refine_partition(depth, {{0}, {1}}, 5000, workers,
                                   "a 1\nb 2\nc 1\nd 2\ne 7\nf 7\n");
    if (labels != Labels{0, 0, -1, -1, 0, 0, 0})
      throw std::runtime_error("frozen merged markers");
  }
}

static void check_block_boundaries() {
  // Every centre shares a marker, so none can merge. The final singleton
  // in a partial block ties the first centre. Moving the first centre
  // makes the last one the unique nearest neighbour.
  const int n = 67;
  std::vector<float> x(n + 2, 100);
  SplitBins split(n);
  Labels expected(n + 2, -1);
  std::string hits;
  for (int i = 0; i < n; ++i) {
    split[i].push_back(i);
    expected[i] = i;
    hits += std::to_string(i) + " 0\n";
  }
  x[0] = x[n - 1] = x[n] = 0;
  x[31] = x[n + 1] = 1;
  expected[n + 1] = 31;
  check_partition("cross-block tie", x, split, 0, expected, hits);
  x[0] = 2;
  expected[n] = n - 1;
  check_partition("last-block nearest", x, split, 0, expected, hits);
  x[0] = x[32] = .0001f;
  check_partition("closer centre clears an earlier tie", x, split, 0, expected, hits);

  // The only in-radius pair crosses two block boundaries. All other
  // components are too short to become cores or too far to join the core.
  for (int i = 0; i < n; ++i) x[i] = float(i + 1);
  x[n - 1] = x[0];
  x[n] = x[n + 1] = 100;
  expected.assign(n + 2, -1);
  expected[0] = expected[n - 1] = 0;
  check_partition("cross-block merge", x, split, 5000, expected);
}

static void check_radius_rounding() {
  // The first two rows give centre 1 and scale 2 / (1 + 2500/4244).
  // For the outer query direct division rounds just above 1, while
  // multiplication by a rounded reciprocal would round down to 1.
  const float outside = 3.2437472f;
  const std::string names[] = {"a", "b", "inside", "outside"};
  const DepthFeatures depth{2, {names, nullptr, 4}, {2500, 4244, 2500, 2500},
                            {0, 0, 2, 0, std::nextafter(outside, 0.f), 0, outside, 0}};
  for (int workers : {1, 4})
    if (refine_partition(depth, {{0, 1}}, 6744, workers) != Labels{0, 0, 0, -1})
      throw std::runtime_error("recruitment radius rounding");
}

int main() {
  check_ungapped_match_bits();
  check_shared_workers();
  check_depth();
  check_scale_and_markers();
  check_recruitment();
  check_block_boundaries();
  check_radius_rounding();
  check_partition("empty", {}, {}, 0, {});
  check_partition("no seeds", {1, 2}, {}, 0, {-1, -1});
  check_partition("no core", {0, 0}, {{0}, {1}}, 5001, {-1, -1});
  check_partition("singletons", {0, 0, 0, 1}, {{0}, {1}}, 5000, {0, 0, 0, -1});
  check_partition("zero scatter", {0, 0, .0001f, .001f}, {{0, 1}}, 5000, {0, 0, 0, -1});
  check_partition("marker recheck", {0, 0, 0, 0}, {{0}, {1}, {2}}, 0, {0, 0, 1, -1},
                  "0 119 119\n2 119\n");
  check_partition("small bin conflict", {0, 0, 0}, {{0, 1}, {2}}, 5000, {0, 0, -1}, "0 1\n2 1\n");
  // Nonconsecutive rows, a small component and two queries. Core IDs follow
  // split traversal order, independent of the first row in each core.
  check_partition("split order", {9, 1, 7, 9, 1, 1, 9}, {{1, 4}, {2}, {0, 3}}, 5000,
                  {1, 0, -1, 1, 0, 0, 1});
  // Rows 0 and 2 in the same bin have centre 1 and scale 1. Singletons
  // cannot dilute that scale. Both edges have distance 1 before the first
  // join. The new centre then rules out the second join.
  check_partition("ID tie and distance recheck", {0, 5, 2, 3}, {{0, 2}, {3}, {1}}, 0, {0, 1, 0, 0});
  // A two-row centre at 1 joins a singleton at 3. The new centre is 5/3,
  // so 3.8 is out of range. Equal weighting of the two bins would accept it.
  check_partition("member-weighted join", {0, 2, 3, 3.8f}, {{0, 1}, {2}}, 0, {0, 0, 0, -1});
  check_partition("frozen centre", {0, 2, 3, 3.1f}, {{0, 1}}, 5000, {0, 0, 0, -1});
  std::cout << "Marker, depth, merge and recruitment checks passed\n";
}
