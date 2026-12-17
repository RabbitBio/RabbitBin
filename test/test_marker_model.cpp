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

// Distinct markers are measured on contigs, not repeated calls on one row.
// Extra compact bins supply independent, known zero scatter in this fixture.
static void check_supported_split() {
  const std::string names[] = {"a", "b", "c", "d", "e", "f", "g", "h", "i"};
  DepthFeatures m{2,
                  {names, nullptr, 9},
                  std::vector<uint64_t>(9, 2500),
                  {1, 1, 1, 1, 1, 1, 11, 11, 11, 11, 21, 21, 21, 21, 31, 31, 31, 31},
                  {1.}};
  const SplitBins groups{{0, 1, 2}, {3, 4}, {5, 6}, {7, 8}};
  const std::string dup = "a 7\nc 7\n";
  for (int threads : {1, 4}) {
    auto check = [&](const DepthFeatures &depth, const std::string &hits, ContigEdges graph,
                     const Labels &expected) {
      if (refine_partition(depth, groups, 2500, threads, hits, graph) != expected)
        throw std::runtime_error("marker-supported graph split");
    };
    check(m, dup, {}, {0, 0, 0, 1, 1, 2, 2, 3, 3});
    auto level = m;
    level.x[4] = level.x[5] = 5;
    check(level, "a 7 7\na 7\n", {}, {0, 0, 0, 1, 1, 2, 2, 3, 3});
    check(level, dup, {}, {0, 0, 1, 2, 2, 3, 3, 4, 4});
    // A bridge can join either side but not both. Strongest edge first,
    // then by endpoint IDs for equal weights, independently of edge storage.
    DepthFeatures q{2,
                    {names, nullptr, 5},
                    std::vector<uint64_t>(5, 2500),
                    {1, 1, 2, 2, 3, 3, 9.5f, 9.5f, 10.5f, 10.5f},
                    {1.}};
    uint32_t from[] = {1, 0}, to[] = {2, 1};
    float weights[] = {.95f, .8f};
    auto probe = [&](Labels expected) {
      if (refine_partition(q, {{0, 1, 2}, {3, 4}}, 2500, threads, dup, {from, to, weights, 2}) !=
          expected)
        throw std::runtime_error("sparse edge order or component marker update");
    };
    probe({0, 1, 1, 2, 2});
    weights[1] = weights[0];
    probe({0, 0, 1, 2, 2});
  }
}

static void check_cores_and_queries() {
  const std::string lg[] = {"a", "b", "c", "d"};
  const std::string sm[] = {"e", "f", "g", "h", "i", "j", "k", "l", "m"};
  // Means (2,2), (4,4). Marker 9 keeps the two roots separate.
  // Two simultaneous queries with marker 11 can both join the first core.
  const DepthFeatures depth{
      2,
      {lg, sm, 4, 9},
      {2500, 2500, 2500, 2500, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000},
      {1, 1, 3, 3, 3, 3, 5, 5, 2, 2, 2, 2, 3, 2, 2, 4, 4, 4, 0, 0, 2, 2, 2, 0, 10, 10},
      {1.}};
  const std::string hits = "a 9 7\nc 9\ne 7\nf 11\nk 11\n";
  for (int n : {1, 4}) {
    const auto ids = refine_partition(depth, {{0, 1}, {2, 3}}, 5000, n, hits);
    if (ids != Labels{0, 0, 1, 1, -1, 0, -1, -1, 1, -1, 0, 0, -1})
      throw std::runtime_error("frozen cores, veto, tied or conflicting channel");
    if (refine_partition(depth, {}, 5000, n, hits) != Labels(13, -1) ||
        refine_partition(depth, {{0, 1}, {2, 3}}, 5001, n, hits) != Labels(13, -1))
      throw std::runtime_error("empty core set");
  }
  Bin a{5000, {}, {1, 2}}, b{10000, {}, {4, 5}};
  a.markers.set(0);
  b.markers.set(1);
  a.join(b);
  if (a.bp != 15000 || a.mean != std::vector<float>({3.f, 4.f}) || a.markers.count() != 2)
    throw std::runtime_error("length-weighted join");
  auto mask = marker_presence(depth.names, "a 7 7\na 119\ne 0\n");
  if (mask.size() != 13 || mask[0].count() != 2 || !mask[4].test(0))
    throw std::runtime_error("long and short marker mapping");
  try {
    marker_presence(depth.names, "a 120\n");
  } catch (const std::runtime_error &) {
    return;
  }
  throw std::runtime_error("accepted invalid marker ID");
}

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
  check_ungapped_match_bits();
  check_shared_workers();
  check_depth();
  check_supported_split();
  check_cores_and_queries();
  check_ordered_merges();
  std::cout << "Checked input, split, merge, and frozen recruitment\n";
}
