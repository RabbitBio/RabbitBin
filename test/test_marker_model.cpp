// Numerical regression checks independent of external data.
#include "src/marker/model.h"
#include "src/impl/rb_coverage.h"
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
  Inputs input{{nullptr, nullptr, 2}, {2500, 3000, 1500}, large, small, 2, {1., .5}};
  const auto depth = prepare_depth(input, pool);
  const std::vector<float> expected = {2, 3, 0, 4, 1, 0, 0, 0, 0, 4, 1, 2};
  if (depth.d != 4 || depth.x != expected || depth.factors != input.factors)
    throw std::runtime_error("low-sample depth transform");

  // Three samples use the long rows for the prior and damp the short row too.
  float a[] = {4,9,0, 0,3,0}, b[] = {0,16,1, 1,2,0};
  Inputs multi{{nullptr, nullptr, 1}, {2500,1500}, a, b, 3, {1., .5, 0.}};
  const auto profiles = prepare_depth(multi, pool);
  if (profiles.x != std::vector<float>{2,3,0, 0,float(std::sqrt(.75)),0,
                                       0,4,1, .5f,float(std::sqrt(.5)),0})
    throw std::runtime_error("MAPQ proportions");
  a[4] = 0;
  if (prepare_depth(multi, pool).x[4] != 0) throw std::runtime_error("zero MAPQ total");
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
                            size_t minimum, const Labels &expected, const std::string &hits = {},
                            double factor = 1.) {
  std::vector<std::string> names;
  DepthFeatures depth;
  depth.d = 2;
  depth.factors = {factor};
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
  // The length-weighted centre is 1.6. With no MAPQ contribution, the
  // unit joint radius here allows an absolute difference of 2.95.
  const std::string names[] = {"a", "b", "c", "d"};
  const DepthFeatures depth{2, {names, nullptr, 4}, {2500, 10000, 2500, 2500},
                            {0, 0, 2, 0, 4.5f, 0, 4.6f, 0},
                            {2. * (1. - rb_coverage::cutoff) / 2.95}};
  if (refine_partition(depth, {{0, 1}}, 12500, 2) != Labels{0, 0, 0, -1})
    throw std::runtime_error("weighted centre and absolute normalization");

  const float a[] = {0, 4, 3, 1}, b[] = {2, 2, 7, 1};
  const auto sim = rb_coverage::compare(a, b, {.25, .125});
  if (sim.absolute != .625 || std::abs(sim.relative - 5./7.) > 1e-10)
    throw std::runtime_error("shared channel similarities");

  const std::string repeated[] = {"r", "r", "a", "b"};
  auto bits = marker_presence({repeated, nullptr, 4}, "r 7\na 2 2\na 119\nb 0\n");
  if (!bits[0][7] || bits[1].any() || bits[2].count() != 2 || !bits[2][2] ||
      !bits[2][119] || bits[3].count() != 1 || !bits[3][0])
    throw std::runtime_error("repeated marker groups or names");
  try { marker_presence(depth.names, "a 120\n"); }
  catch (const std::runtime_error &) { return; }
  throw std::runtime_error("accepted invalid marker ID");
}

static void check_recruitment() {
  // Core 0 vetoes the closest query carrying marker 7, even when core 1 is compatible.
  check_partition("marker veto after nearest-core selection", {0, 2, 3, 2, 1.9f, 1.9f, 2.1f, 2}, {{0, 1}, {2}},
                  0, {0, 0, 1, -1, 0, -1, 1, -1}, "0 0 7\n2 0\n5 7\n6 7\n7 7\n", .25);
  check_partition("inclusive unit radius", {0, 2, 3, std::nextafter(3.f, 4.f)},
                  {{0, 1}}, 5000, {0, 0, 0, -1}, {}, 1. - rb_coverage::cutoff);

  // Long and short queries see the merged marker union. Queries sharing a
  // new marker may both enter because core marker masks are frozen.
  const std::string large[] = {"a", "b", "c"}, small[] = {"d", "e", "f", "g"};
  const DepthFeatures depth{2, {large, small, 3, 4}, {2500, 2500, 2500, 1000, 1000, 1000, 1000},
                            std::vector<float>(14, 1), {1.}};
  for (int workers : {1, 4}) {
    auto labels = refine_partition(depth, {{0}, {1}}, 5000, workers,
                                   "a 1\nb 2\nc 1\nd 2\ne 7\nf 7\n");
    if (labels != Labels{0, 0, -1, -1, 0, 0, 0})
      throw std::runtime_error("long and short recruitment");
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
  x[0] = x[n - 1] = x[n] = 3;
  x[31] = x[n + 1] = 1;
  expected[n + 1] = 31;
  check_partition("cross-block tie", x, split, 0, expected, hits);
  x[0] = 2;
  expected[n] = n - 1;
  check_partition("last-block nearest", x, split, 0, expected, hits);
  x[0] = x[32] = 3.0001f;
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
  // Consecutive query coordinates fall at and just above unit distance.
  const float inside = 3.5f, outside = std::nextafter(inside, 4.f);
  const float centre = float(2. * 4244 / 6744);
  const std::string names[] = {"a", "b", "inside", "outside"};
  const DepthFeatures depth{2, {names, nullptr, 4}, {2500, 4244, 2500, 2500},
                            {0, 0, 2, 0, inside, 0, outside, 0},
                            {2. * (1. - rb_coverage::cutoff) / (inside - double(centre))}};
  for (int workers : {1, 4})
    if (refine_partition(depth, {{0, 1}}, 6744, workers) != Labels{0, 0, 0, -1})
      throw std::runtime_error("recruitment radius rounding");
}

static void check_channel_consensus() {
  const std::string names[] = {"a", "b", "c", "d"};
  const std::string small[] = {"e", "f", "g", "h", "i", "j", "k"};
  // Centres (.5, .25) and (1.5, 1). The mapped ratio ties at .5.
  // An absent MAPQ query uses joint distance, including the missing signal.
  const DepthFeatures depth{2, {names, small, 4, 7}, std::vector<uint64_t>(11,2500),
    {0,0, 1,.5f, 1,1, 2,1, .7f,.3f, .6f,.8f, 1,.2f, .4f,.5f,
     1.1f,0, 1.3f,.9f, .2f,.55f}, {1.}};
  for (int workers : {1, 4})
    if (refine_partition(depth, {{0,1},{2,3}}, 5000, workers)
        != Labels{0,0,1,1,0,-1,-1,-1,-1,1,-1})
      throw std::runtime_error("conflicting, tied or absent channel");
  Bin a{}, b{};
  a.mean={1.f,2.f}; b.mean={4.f,5.f};
  a.bp=5000; b.bp=10000; a.markers.set(0); b.markers.set(1);
  a.join(b);
  if (a.bp!=15000 || a.mean!=std::vector<float>({3.f,4.f}) || a.markers.count()!=2)
    throw std::runtime_error("length-weighted join");
}

static void check_profiles() {
  const std::string names[] = {"a", "b"};
  auto check = [&](int d, std::vector<float> rows, Labels expected) {
    const DepthFeatures depth{d, {names, nullptr, 2}, {2500, 2500}, rows, std::vector<double>(d/2, 1.)};
    for (int threads : {1, 4})
      if (refine_partition(depth, {{0, 1}}, 2500, threads) != expected)
        throw std::runtime_error("profile contrast");
  };
  check(2, {1,.2f, 8,.8f}, {0,0});
  check(4, {4,0,.7f,0, 0,4,0,.7f}, {0,0});
  // A constant profile gives zero rank similarity.
  check(8, {1,1,1,1,.1f,.1f,.1f,.1f, 5,5,5,5,.4f,.4f,.4f,.4f}, {0,1});
  check(8, {2,1,1,1,.5f,.2f,.2f,.2f, 8,1,1,1,.9f,.2f,.2f,.2f}, {0,0});
  check(8, {4,0,4,0,.7f,0,.7f,0, 0,4,0,4,0,.7f,0,.7f}, {0,1});
}

// Both channels show variation across the cluster, even though different
// pairs of contigs contribute in different samples.
static void check_profile_channels() {
  DepthFeatures m;
  m.d = 6;
  m.factors.assign(3, 1.);
  m.names.nlong = 20;
  m.lengths.assign(20, 2500);
  m.x = {4,2,2, 4,2,2,  0,2,2, 0,2,2,  2,4,2, 2,4,2,  2,0,2, 2,0,2};
  m.x.resize(20 * m.d, 10);
  SplitBins groups{{0,1,2,3}, {}};
  for (size_t i = 4; i < 20; ++i) groups.back().push_back(i);
  Labels expected(20, 4);
  for (int i = 0; i < 4; ++i) expected[i] = i;
  for (int workers : {1, 4})
    if (refine_partition(m, groups, 2500, workers) != expected)
      throw std::runtime_error("profile variation in both channels");

  // With no marker conflict, a strong signal in just one channel cannot
  // split the pair. The same sample can supply evidence in both channels.
  groups = {{0,1}, {}};
  for (size_t i = 2; i < 20; ++i) groups.back().push_back(i);
  for (int workers : {1, 4}) {
    auto check = [&](float depth, float proportion, bool split) {
      m.x = {depth,2,2, proportion,.4f,.1f, 2,2,2, .25f,.4f,.1f};
      m.x.resize(20 * m.d, 10);
      Labels labels(20, split ? 2 : 1);
      labels[0] = 0;
      labels[1] = split ? 1 : 0;
      if (refine_partition(m, groups, 2500, workers) != labels)
        throw std::runtime_error("unmarked split requires both profile channels");
    };
    check(4, .25f, false);
    check(2, .5f, false);
    check(4, .5f, true);
  }
}

static void check_marker_support() {
  const std::string names[] = {"a","b","c"};
  const std::string duplicate = "a 7\nb 7\n";
  DepthFeatures pair{4, {names, nullptr, 2}, {2500,2500}, {4,0,.7f,0, 0,4,0,.7f}, {1.,1.}};
  DepthFeatures near{4, {names, nullptr, 3}, {2500,2500,2500},
                     {4,0,.7f,0, 4,0,.7f,0, 0,4,0,.7f}, {1.,1.}};
  for (int threads : {1, 4}) {
    if (refine_partition(pair, {{0,1}}, 2500, threads, duplicate) != Labels{0,1} ||
        refine_partition(pair, {{0,1}}, 2500, threads, "a 7 7\na 7\n") != Labels{0,0} ||
        refine_partition(near, {{0,1,2}}, 2500, threads, duplicate) != Labels{0,1,2})
      throw std::runtime_error("marker support needs distinct members and a profile contrast");
  }
  // With identical profiles there is no reason to split, even with a
  // duplicated marker. The support must come from different members.
  const DepthFeatures identical{2, {names, nullptr, 2}, {2500, 2500}, {1,.5f, 1,.5f}, {1.}};
  const DepthFeatures distinct{2, {names, nullptr, 2}, {2500, 2500}, {1,.25f, 5,.75f}, {1.}};
  const DepthFeatures flat{4, {names, nullptr, 2}, {2500, 2500}, {1,1,.25f,.25f, 5,5,.75f,.75f}, {1.,1.}};
  const DepthFeatures very_long{2, {names, nullptr, 2}, {10000, 10000}, distinct.x, {1.}};
  for (int workers : {1, 4}) {
    auto check = [&](const DepthFeatures &d, const std::string &hits, Labels expected) {
      if (refine_partition(d, {{0,1}}, 2500, workers, hits) != expected)
        throw std::runtime_error("marker-supported abundance level");
    };
    check(identical, duplicate, {0,0});
    check(distinct, "", {0,0});
    check(distinct, "a 7 7\na 7\n", {0,0});
    check(distinct, duplicate, {0,1});
    check(flat, duplicate, {0,1});
    // Scaling both lengths equally leaves the centre unchanged.
    check(DepthFeatures{4, {names, nullptr, 2}, {10000,10000},
                        {5,1,.75f,.25f, 1,5,.25f,.75f}, {1.,1.}}, duplicate, {0,1});
    check(DepthFeatures{6, {names, nullptr, 2}, {10000,10000},
                        {5,5,1,.75f,.75f,.75f, 1,1,5,.25f,.25f,.25f}, {1.,1.,1.}}, duplicate, {0,1});
    check(very_long, duplicate, {0,1});
    check(DepthFeatures{2, {names, nullptr, 2}, {2500,2500}, {0,0,0,0}, {1.}}, duplicate, {0,0});
  }
  // One active channel yields evidence exactly at the boundary.
  check_partition("level at boundary", {1, 3}, {{0,1}}, 2500, {0,0}, "0 7\n1 7\n",
                  .5 * (1. - rb_coverage::cutoff));
  check_partition("level above boundary", {1, 3}, {{0,1}}, 2500, {0,1}, "0 7\n1 7\n",
                  .51 * (1. - rb_coverage::cutoff));
}

// Thousands of overlapping edges must cross several prediction batches.
// Compare the parallel rechecks with a direct, ordered single-worker traversal.
static void check_ordered_merges() {
  constexpr size_t n = 640;
  for (int samples : {1, 3, 17}) {
    DepthFeatures depth;
    depth.d = samples * 2;
    depth.factors.assign(samples, .8);
    std::vector<std::string> names;
    std::string hits;
    SplitBins split(n);
    for (size_t i = 0; i < n; ++i) {
      names.push_back(std::to_string(i));
      if (i % 3) hits += names.back() + " " + std::to_string(i % 11) + "\n";
      split[i].push_back(i);
      depth.lengths.push_back(2500 + i * 89 % 1500);
      for (int j = 0; j < samples; ++j)
        depth.x.push_back(.01f * (30 + (47 * i + j * i) % 97));
      for (int j = 0; j < samples; ++j)
        depth.x.push_back(1.f + j + .1f * ((i * j + 3 * i) % 15));
    }
    depth.names = {names.data(), nullptr, n};
    auto expected = refine_partition(depth, split, 2500, 1, hits);
    for (int workers : {2, 3, 4, 7})
      if (refine_partition(depth, split, 2500, workers, hits) != expected)
        throw std::runtime_error("ordered merge changed when a root or marker was updated");
  }
}


int main() {
  check_ordered_merges();
  check_marker_support();
  check_profiles();
  check_profile_channels();
  check_channel_consensus();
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
  check_partition("unobserved singletons", {0, 0, 0}, {{0}, {1}}, 5000, {-1, -1, -1});
  check_partition("unobserved core stays frozen", {0, 0, 0}, {{0, 1}}, 5000, {0, 0, -1});
  check_partition("no zero query", {1, 3, 0}, {{0, 1}}, 5000, {0, 0, -1});
  check_partition("singletons", {1, 1, 1, 2}, {{0}, {1}}, 5000, {0, 0, 0, -1});
  check_partition("joint radius", {1, 1, 1.5f, 1.6f}, {{0, 1}}, 5000, {0, 0, 0, -1});
  check_partition("marker recheck", {1, 1, 1, 1}, {{0}, {1}, {2}}, 0, {0, 0, 1, -1},
                  "0 119 119\n2 119\n");
  check_partition("released singleton shares core marker", {1, 1, 1}, {{0, 1}, {2}},
                  5000, {0, 0, -1}, "0 1\n2 1\n");
  // Nonconsecutive rows, a small component and two queries. Core IDs follow
  // split traversal order, independent of the first row in each core.
  check_partition("split order", {9, 1, 7, 9, 1, 1, 9}, {{1, 4}, {2}, {0, 3}}, 5000,
                  {1, 0, -1, 1, 0, 0, 1});
  // The centres 1, 1.5 and 2 give tied edges. The first join rules out the second.
  check_partition("ID tie and distance recheck", {0, 2, 2, 1.5f}, {{0, 2}, {3}, {1}}, 0, {0, 1, 0, 0});
  // The updated centre is 7/6. Giving each bin equal weight would admit 1.75.
  check_partition("member-weighted join", {0, 2, 1.5f, 1.75f}, {{0, 1}, {2}}, 0, {0, 0, 0, -1});
  check_partition("frozen centre", {0, 2, 1.5f, 1.6f}, {{0, 1}}, 5000, {0, 0, 0, -1});
  std::cout << "Marker, depth, merge and recruitment checks passed\n";
}
