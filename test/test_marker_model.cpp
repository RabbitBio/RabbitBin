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
#include <numeric>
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
  // Compare all four blocks against scalar roots, including short rows,
  // identical channels, a zero denominator and partial SIMD vectors.
  for (size_t samples : {1, 2, 3, 8, 17, 23, 100}) {
    std::vector<float> raw(8 * samples);
    for (size_t i = 0; i < raw.size(); ++i) raw[i] = float((i * 7 + 5) % 23) / 3;
    std::copy_n(raw.data(), samples, raw.data() + samples);
    std::fill_n(raw.data() + 3 * samples, samples, 0.f);
    std::fill_n(raw.data() + 4 * samples, samples, 0.f);
    Inputs input{{nullptr, nullptr, 2, 2}, {2500, 3000, 1500, 1000},
                 raw.data(), raw.data() + 4 * samples, samples};
    const auto depth = prepare_depth(input, pool);
    if (size_t(depth.d) != 4 * samples || depth.x.size() != 4 * size_t(depth.d))
      throw std::runtime_error("invalid feature dimensions");
    for (size_t i = 0; i < 8; ++i) {
      const auto *row = raw.data() + i * samples;
      const double total = std::accumulate(row, row + samples, 0.);
      const auto *out = depth.x.data() + 2 * i * samples;
      for (size_t j = 0; j < samples; ++j) {
        const float share = total ? float(std::sqrt(double(row[j]) / total)) : 0.f;
        if (out[j] != std::sqrt(row[j]) || out[samples + j] != share)
          throw std::runtime_error("depth or proportion root changed");
      }
    }
  }
  float large[] = {4, 9, 0, 4}, small[] = {0, 16, 1, 2};
  Inputs input{{nullptr, nullptr, 1, 1}, {2500, 1500}, large, small, 2};
  for (float invalid : {-1.f, std::numeric_limits<float>::infinity(),
                        std::numeric_limits<float>::quiet_NaN()}) {
    small[2] = invalid;
    try { prepare_depth(input, pool); } catch (const std::runtime_error &) { continue; }
    throw std::runtime_error("accepted invalid depth");
  }
  pool.finish();
}

static void check_cores_and_queries() {
  const std::string lg[] = {"a", "b", "c", "d"};
  const std::string sm[] = {"e", "f", "g", "h", "i", "j", "k", "l", "m"};
  // Means (2,2), (4,4). Marker 9 keeps the two roots separate.
  // Equal-distance queries f and k compete for group 11. The lower row ID wins.
  const DepthFeatures depth{
      4,
      {lg, sm, 4, 9},
      {2500, 2500, 2500, 2500, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000, 1000},
      {1,1,1,1, 3,3,3,3, 3,3,3,3, 5,5,5,5,
       2,2,2,2, 2,2,2,2, 3,2,3,2, 2,4,2,4, 4,4,4,4,
       0,0,0,0, 2,2,2,2, 2,2,0,0, 10,10,10,10}};
  const auto marks = marker_presence(depth.names, "a 9 7\nc 9\ne 7\nf 11\nk 11\n");
  for (int n : {1, 4}) {
    const auto ids = refine_partition(depth, {{0, 1}, {2, 3}}, 5000, n, marks, 42);
    if (ids != Labels{0, 0, 1, 1, -1, 0, -1, -1, 1, -1, -1, -1, -1})
      throw std::runtime_error("frozen cores, veto, tied or conflicting view");
    if (refine_partition(depth, {}, 5000, n, marks, 42) != Labels(13, -1) ||
        refine_partition(depth, {{0, 1}, {2, 3}}, 5001, n, marks, 42) != Labels(13, -1))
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

static void check_split_restarts() {
  // Exercise both the 600-member silhouette sample and parallel restarts.
  DepthFeatures m;
  m.d = 4;
  m.lengths.assign(1026, 2500);
  const std::vector<double> scale{.5, 3., .5, 3.};
  std::vector<size_t> members;
  for (size_t i = 0; i < 1026; ++i) {
    const float x = i % 2 ? 99.f : 2.f;
    m.x.insert(m.x.end(), {x, 1.f, x, 1.f});
    members.push_back(i);
  }
  const auto expected = split_by_depth(m, members, scale, 3, 42);
  if (expected.size() != 2 || expected[0].size() != 513 || expected[1].size() != 513)
    throw std::runtime_error("unbalanced split of separated profiles");
  rb_tasks::run(4, [&] {
    if (split_by_depth(m, members, scale, 3, 42) != expected)
      throw std::runtime_error("split changed with parallel restart order");
  });
  if (!split_by_depth(m, {0, 1}, scale, 0, 42).empty() ||
      !split_by_depth(m, {0, 1, 2}, scale, 0, 42).empty())
    throw std::runtime_error("insufficient support for splitting a tiny parent");
}

static void check_split_to_recruitment() {
  // Two 100 kb children each need a matching singleton to reach the core
  // threshold. A sketch pooled over the unsplit parent cannot do this.
  const float raw[] = {1,1, 100,100, 1,1, 100,100, 1,1, 100,100};
  const float small[] = {1,1, 100,100, 1,1};
  Inputs input{{nullptr, nullptr, 6, 3},
               {50000,50000,50000,50000,100000,100000,1000,1000,1000}, raw, small, 1};
  rb_tasks::InputPool pool(2);
  const auto depth = prepare_depth(input, pool);
  pool.finish();
  const Pmh pmh{[](const std::vector<size_t> &group) {
    const auto mode = group.front() % 2;
    for (auto i : group)
      if (i % 2 != mode) return Pmh::Signature{0};
    return Pmh::Signature{uint8_t(mode + 1)};
  }, 0.};
  std::vector<MarkerSet> marks(9);
  marks[0].set(7);
  marks[8].set(7);
  for (int workers : {1, 4}) {
    const auto ids = refine_partition(depth, {{0,1,2,3}, {4}, {5}}, 200000, workers, marks, 42, &pmh);
    if (ids[0] < 0 || ids[1] < 0 || ids[0] == ids[1] || ids[8] != -1)
      throw std::runtime_error("split children must form two marker-exclusive cores");
    for (size_t i = 2; i < 8; ++i)
      if (ids[i] != ids[i % 2]) throw std::runtime_error("incorrect child pooling or recruitment");
  }
}

static void check_ordered_merges() {
  constexpr size_t n = 640;
  for (int samples : {1, 3, 17}) {
    DepthFeatures depth;
    depth.d = samples * 4;
    std::vector<std::string> names;
    std::string hits;
    FisherBins groups(n);
    for (size_t i = 0; i < n; ++i) {
      names.push_back(std::to_string(i));
      if (i % 3) hits += names.back() + " " + std::to_string(i % 11) + "\n";
      groups[i].push_back(i);
      depth.lengths.push_back(2500 + i * 89 % 1500);
      for (int j = 0; j < 2 * samples; ++j)
        depth.x.push_back(.01f * (30 + (47 * i + j * i) % 97));
      for (int j = 0; j < 2 * samples; ++j)
        depth.x.push_back(1.f + j + .1f * ((i * j + 3 * i) % 15));
    }
    depth.names = {names.data(), nullptr, n};
    const auto marks = marker_presence(depth.names, hits);
    auto expected = refine_partition(depth, groups, 2500, 1, marks, 42);
    for (int workers : {2, 3, 4, 7})
      if (refine_partition(depth, groups, 2500, workers, marks, 42) != expected)
        throw std::runtime_error("ordered merge changed when a root or marker was updated");
  }
}

int main() {
  check_ungapped_match_bits();
  check_shared_workers();
  check_depth();
  check_cores_and_queries();
  check_split_restarts();
  check_split_to_recruitment();
  check_ordered_merges();
  std::cout << "Checked input, splitting, merging and exclusive recruitment\n";
}
