// Exercise the same blocked searches and component updates as refinement.
#include "src/marker/model.cpp"
#include <iostream>
#include <stdexcept>

using namespace std;
using namespace rb_marker;
using rb_coverage::observed;

namespace {
int checks = 0;
void expect(bool value, const char *name) {
  if (!value) throw runtime_error(name);
  ++checks;
}

void batch_reference() {
  for (int m : {1, 2, 3, 4, 17, 23}) {
    vector<float> weights(4 * m);
    for (int j = 0; j < 4 * m; ++j) weights[j] = float(1 + 19 * j % 7) / 7;
    for (int n : {0, 1, 31, 32, 33, 64, 65, 97}) {
      DepthBlocks table(n, weights);
      vector<vector<float>> y(n, vector<float>(4 * m));
      for (int i = 0; i < n; ++i) {
        if (i % 23 != 14)
          for (int j = 0; j < 4 * m; ++j) y[i][j] = float((13 * i + 23 * j + i * j) % 17) / 4;
        table.set(i, y[i].data());
      }
      for (int q = 0; q < 8; ++q) {
        vector<float> x(4 * m);
        for (int j = 0; j < 4 * m; ++j) x[j] = .25f * ((q * 9 + j * 7) % 11);
        // Independent scalar reference. Each vote combines corresponding
        // coordinates of the two physical channels before normalization.
        auto reference = [&](int i) {
          float parts[4]{};
          for (int j = 0; j < 4 * m; ++j) {
            const float diff = x[j] - y[i][j];
            parts[j / m] += (diff * diff) * weights[j];
          }
          const float magnitude = parts[0] + parts[2], share = parts[1] + parts[3];
          return array<float, 3>{(magnitude + share) / (4 * m), magnitude / (2 * m), share / (2 * m)};
        };
        vector<int> good, want, all;
        for (int k = 0; k < n; k += DepthBlocks::width) {
          table.visit(x.data(), k, 1, [&](int j, float d) {
            expect(d == rb_marker::depth_distance(x.data(), y[j].data(), weights), "radius");
            good.push_back(j);
          });
          table.visit<Measure::all>(x.data(), k, numeric_limits<float>::infinity(),
                                    [&](int j, float d, float a, float b) {
                                      expect(array<float, 3>{d, a, b} == reference(j), "joint and views");
                                      all.push_back(j);
                                    });
        }
        vector<int> seen;
        for (int i = 0; i < n; ++i)
          if (observed(y[i].data(), m) && observed(y[i].data() + 2 * m, m)) {
            if (reference(i)[0] <= 1) want.push_back(i);
            seen.push_back(i);
          }
        expect(good == want && all == seen, "mask, tail or traversal");
        UniqueBest absolute{-numeric_limits<float>::infinity()}, relative = absolute;
        for (int j : seen) {
          const auto d = reference(j);
          absolute.add(j, -d[1]);
          relative.add(j, -d[2]);
        }
        const int target = absolute.id;
        const bool accept = target >= 0 && target == relative.id && reference(target)[0] <= 1.f;
        float distance = numeric_limits<float>::infinity();
        expect(depth_choice(table, x.data(), distance) == (accept ? target : -1) &&
                   (!accept || distance == reference(target)[0]),
               "short-circuit vote differs from exhaustive search");
        vector<int> bounded, expected;
        // A tie or improvement in either view must still be visited.
        for (int j : seen) {
          auto scores = reference(j);
          if (scores[1] <= 0.5f || scores[2] <= 1.f) expected.push_back(j);
        }
        for (int k = 0; k < n; k += DepthBlocks::width)
          table.visit<Measure::all>(x.data(), k, numeric_limits<float>::infinity(),
                                    [&](int j, float, float, float) { bounded.push_back(j); }, 0.5f, 1.f);
        expect(bounded == expected, "view bounds removed a competitor");
      }
    }
  }
}

void verify_rules() {
  vector<float> w(4, 1.f);
  MarkerSet a, b;
  expect(compatible(1, a, b) && !compatible(nextafterf(1, 2), a, b), "radius boundary");
  a.set(1);
  b.set(1);
  expect(!compatible(0, a, b), "marker intersection");
  b.reset();
  b.set(2);
  vector<Bin> bins{{1, a, {1, 1, 1, 1}}, {3, b, {2, 2, 2, 2}},
                   {1, b, {2, 2, 2, 2}}, {1, {}, {3, 3, 3, 3}}};
  Labels parent{0, 1, 2, 3};
  expect(try_join(bins, parent, 0, 1, w), "admit equal radius");
  expect(bins[0].bp == 4 && bins[0].mean[0] == 1.75f && bins[0].markers.count() == 2,
         "weighted centre and union");
  expect(!try_join(bins, parent, 1, 2, w), "current marker veto");
  expect(!try_join(bins, parent, 1, 3, w), "current distance veto");
  expect(!try_join(bins, parent, 1, 0, w), "same component");
  vector<float> a0(4, 1.f), a1(4, 2.f);
  DepthBlocks frozen(2, w);
  frozen.set(0, a0.data());
  frozen.set(1, a1.data());
  DepthFeatures q;
  q.d = 4;
  q.x = {1,1,1,1, 1,2,1,2, 1.5f,1,1.5f,1, 0,0,0,0, 1,0,1,0,
         1,1,1,1, 1,1,1,1, 2,2,2,2, 3,3,3,3, 5,5,5,5};
  q.lengths.assign(10, 1000);
  vector<MarkerSet> marks(10);
  marks[0].set(1);
  marks[5].set(7);
  marks[6].set(7);
  const vector<MarkerSet> cores{a, b};
  for (int n : {1, 4}) {
    Labels y(10, -1);
    recruit(q, y, frozen, n, marks, cores);
    expect(y == Labels{-1, -1, -1, -1, 0, 0, -1, 1, 1, -1},
           "ties, target veto without fallback, marker tie by ID, empty and threshold");
  }
}

void check_dispersion() {
  DepthFeatures q;
  q.d = 4;
  vector<MarkerSet> marks(5);
  marks[0].set(1);
  // Closed form. Two high-contrast members in the first bin and three
  // identical members in the second. The mean of the two within-bin
  // dispersions is (2 + 0) / 2 = 1, so both weights are 1/2.
  q.x = {1,1,1,1, 3,3,3,3, 10,10,10,10, 10,10,10,10, 10,10,10,10};
  q.lengths.assign(5, 2500);
  q.names.nlong = 5;
  const FisherBins groups{{0, 1}, {2, 3, 4}};
  vector<Bin> bins;
  for (const auto &group : groups) bins.push_back(summarize(q, group, marks));
  const auto weights = dispersion_weights(q, groups, bins, 4);
  expect(weights == vector<float>(4, .5f) && weights == dispersion_weights(q, groups, bins, 1),
         "dispersion estimate");
  const auto singleton = summarize(q, {2}, marks);
  expect(bins[0].bp == 5000 && singleton.bp == 2500 && singleton.mean == vector<float>(4, 10.f) &&
             bins[0].markers == marks[0],
         "intact cluster and singleton");
}

void check_split_geometry() {
  DepthFeatures m;
  m.d = 4;
  m.x = {1,1,1,1, 1,2,1,2, 2,1,2,1, 2,2,2,2};
  m.lengths.assign(4, 50000);
  const vector<MarkerSet> marks(4);
  const FisherBins parent{{0, 1, 2, 3}};
  const auto split = [&](float a, float u) {
    auto groups = parent;
    vector<Bin> bins{summarize(m, groups.front(), marks)};
    split_groups(m, groups, bins, marks, {a, u, a, u}, 200000, 1, 42);
    sort(groups.begin(), groups.end());
    return groups;
  };
  // A 4:1 ratio of squared-distance weights gives a 2:1 rectangle
  // (silhouette below .70). A 16:1 ratio gives a 4:1 rectangle (above .70).
  expect(split(4, 1) == parent && split(16, 1) == FisherBins{{0, 1}, {2, 3}} &&
         split(1, 16) == FisherBins{{0, 2}, {1, 3}} && split(64, 4) == split(16, 1),
         "split and silhouette must use the square roots of the distance weights");
  m.x[2] = m.x[3] = 0.f;
  expect(split(16, 1) == parent, "a member missing one channel prevents splitting");
}

void check_depth_split() {
  DepthFeatures m;
  m.d = 4;
  m.lengths.assign(14, 50000);
  m.names.nlong = m.lengths.size();
  vector<MarkerSet> marks(m.names.nlong);
  for (size_t i = 0; i < m.names.nlong; ++i) {
    // The last four members form a homogeneous parent.
    const float u = i < 9 && i % 2 ? 1.f : 100.f;
    m.x.insert(m.x.end(), {10.f, 1.f, u, 1.f});
    marks[i].set(i);
  }
  // The first mixed parent is one base too short. The next is exactly
  // eligible. Both children must reach merging, even at only 100 kb.
  m.lengths[1] -= 1;
  const FisherBins original{{0}, {1,2,3,4}, {5,6,7,8}, {9,10,11,12}, {13}};
  for (int workers : {1, 4}) {
    auto groups = original;
    vector<Bin> bins;
    for (const auto &g : groups) bins.push_back(summarize(m, g, marks));
    split_groups(m, groups, bins, marks, dispersion_weights(m, groups, bins, workers),
                 200000, workers, 42);
    expect(groups.size() == 6 && bins.size() == 6 && groups[0] == original[0] &&
           groups[1] == original[1] && groups[4] == original[3] && groups[5] == original[4],
           "split gate, homogeneous parent or traversal order");
    for (size_t c : {2, 3}) {
      const auto &child = groups[c];
      expect(child == vector<size_t>{5, 7} || child == vector<size_t>{6, 8},
             "split must use the MAPQ channel and keep original member order");
      expect(bins[c].markers == (marks[child[0]] | marks[child[1]]) && bins[c].bp == 100000 &&
             bins[c].mean == vector<float>{10.f, 1.f, m.row(child[0])[2], 1.f}, "child summary");
    }
    expect(groups[2] != groups[3], "repeated split child");
  }
}

void exclusive_recruitment() {
  const vector<float> weights(4, 1.f);
  DepthBlocks centres(2, weights);
  const float a[] = {1, 1, 1, 1}, b[] = {2, 2, 2, 2};
  centres.set(0, a);
  centres.set(1, b);
  DepthFeatures q;
  q.d = 4;
  q.x = {1.25f,1.25f,1.25f,1.25f, 1,1,1,1, 1.375f,1.375f,1.375f,1.375f,
         2,2,2,2, 1,1,1,1};
  vector<MarkerSet> marks(5);
  marks[0].set(1).set(2);
  marks[1].set(1);
  marks[2].set(2);
  marks[3].set(1);
  // The nearer row 1 wins group 1 over row 0. The rejected proposal
  // neither consumes group 2 nor falls back to the other eligible core.
  for (int n : {1, 2, 4}) {
    Labels ids(5, -1);
    recruit(q, ids, centres, n, marks, vector<MarkerSet>(2));
    expect(ids == Labels{-1, 0, 0, 1, 0}, "all-or-none claims per core");
  }

  // Row 1 beats the closer row 0 on joint support. Rows 2 to 4 all score
  // 3/8, so row 3 wins on distance over row 2 and on ID over row 4.
  const Pmh pmh{[](const vector<size_t> &group) {
    const size_t matches[] = {1, 4, 6, 3, 3};
    Pmh::Signature signature(8);
    fill_n(signature.data(), matches[group.front()], 1);
    return signature;
  }, 0};
  const Ranking ranking{&pmh, {{1, 1, 1, 1, 1, 1, 1, 1}}};
  DepthBlocks core(1, weights);
  core.set(0, a);
  q.x = {1,1,1,1, 1.5f,1.5f,1.5f,1.5f, 1.5f,1.5f,1.5f,1.5f,
         1,1,1,1, 1,1,1,1};
  for (size_t i = 0; i < marks.size(); ++i) marks[i] = MarkerSet(i < 2 ? 1 : 2);
  Labels ids(5, -1);
  recruit(q, ids, core, 2, marks, vector<MarkerSet>(1), ranking);
  expect(ids == Labels{-1, 0, -1, 0, -1}, "marker claims by PMH support, distance and ID");
}

void verify_pmh_ranking() {
  const Pmh pmh{[](const vector<size_t> &ids) -> Pmh::Signature {
    if (ids.front() == 2) return {0, 0, 0, 0};
    return {1, 1, 1, 1};
  }, 1};
  const Ranking profiles{&pmh, {{1, 1, 2, 2}, {1, 1, 1, 1}}};
  expect(profiles.similarity({0, 1, 3, 3}, 0) == 0.f, "background match");
  expect(profiles.score(.5f, .25f) == .25f, "PMH weights the Euclidean margin");
  expect(profiles.score(1.f, 1.f) == 0.f, "no support at radius boundary");
  for (int samples : {1, 2}) {
    const int d = 4 * samples;
    vector<float> weights(d, 1.f), a(d, 1.f), b(d, 1.5f);
    DepthBlocks centres(2, weights);
    centres.set(0, a.data());
    centres.set(1, b.data());
    DepthFeatures query;
    query.d = d;
    query.x.assign(3 * d, 1.f);
    Labels ids(3, -1);
    vector<MarkerSet> marks(3), cores(2);
    marks[1].set(3);
    cores[1].set(3);
    recruit(query, ids, centres, 2, marks, cores, profiles);
    expect(ids == Labels{1, -1, -1}, "PMH winner, marker veto without retry, empty sketch");

    vector<Bin> bins{{1, {}, a}, {1, {}, a}, {1, {}, b}};
    const Ranking initial{&pmh, {{1, 1, 1, 1}, {1, 1, 2, 2}, {1, 1, 1, 1}}};
    Labels parent{0, 1, 2};
    auto ranges = merge_candidates(bins, weights, 2, initial);
    auto edges = ordered_candidates(ranges.front(), bins, parent, 2);
    expect(edges.size() == 3 && get<1>(edges.front()) == 0 && get<2>(edges.front()) == 2,
           "PMH ranks a stronger pair ahead of identical depths");
  }
}

void verify_pmh_baseline() {
  // 382/500 rounds down in float. Equality must fail the positive-score
  // test, and one more match must survive a direct cast of 1/118.
  const Pmh background{nullptr, 382};
  Pmh::Signature target(500);
  fill_n(target.data(), 500, 1);
  const Ranking pooled{&background, {target}};
  auto check = [&](size_t k, double expected) {
    Pmh::Signature query(500);
    fill_n(query.data(), k, 1);
    expect(rabbit_pmh::corrected_similarity(k, 500, 382) == expected, "integer PMH baseline");
    expect(pooled.similarity(query, 0) == float(expected), "pooled PMH rounding");
  };
  check(381, 0.);
  check(382, 0.);
  check(383, 1. / 118);
  check(500, 1. - 1e-6);
}

void verify_pmh_blocks() {
  // Empty registers and zero padding must not count as matches.
  for (size_t width : {2, 63, 64, 65, 500, 2049}) {
    Pmh::Signature x(width), y(width);
    size_t matches = 0;
    for (size_t i = 0; i < width; ++i) {
      x.data()[i] = i % 5 ? 1 : 0;
      y.data()[i] = i % 3 ? x.data()[i] : 2;
      matches += x.data()[i] && x.data()[i] == y.data()[i];
    }
    for (size_t baseline : {size_t(0), width / 4, width}) {
      const Pmh pmh{nullptr, baseline};
      const Ranking ranking{&pmh, {y}};
      const double b = baseline == width ? 0. : double(baseline) / width;
      const double p = max(0., (double(matches) / width - b) / (1. - b));
      expect(ranking.similarity(x, 0) == float(p), "PMH uses the unpadded width");
    }
  }

  // A potential common winner in a later block still has to compete
  // against an outside core in the first block.
  const int n = DepthBlocks::width + 1;
  const vector<float> weights(4, 1.f);
  DepthBlocks centres(n, weights);
  const float outside[] = {1, 3, 1, 3}, boundary[] = {2, 1, 2, 1};
  const float inside[] = {1.5f, 1.5f, 1.5f, 1.5f}, query[] = {1, 1, 1, 1};
  centres.set(0, outside);
  centres.set(n - 1, boundary);
  expect(!can_agree_on_depth(centres, query), "the two positive votes need a common target");
  centres.set(n - 1, inside);
  expect(can_agree_on_depth(centres, query), "the last block contains a possible target");
  const Pmh pmh{[](const vector<size_t> &) -> Pmh::Signature { return {1}; }, 0};
  const Ranking ranking{&pmh, vector<Pmh::Signature>(n, {1})};
  DepthFeatures m;
  m.d = 4;
  m.x = {1, 1, 1, 1};
  Labels labels(1, -1);
  recruit(m, labels, centres, 1, vector<MarkerSet>(1), vector<MarkerSet>(n), ranking);
  expect(labels[0] == -1, "the first block must still participate in the PMH vote");
}


// Compare the actual union sequence with a single global sort. Many
// equal scores and conflicting roots exercise both kinds of permanent veto.
void check_edge_batches() {
  // Cross the 32-bit pair boundary and multiple batches with tied scores.
  const int n = 65537;
  vector<Bin> bins(n);
  Labels parent(n);
  iota(parent.begin(), parent.end(), 0);
  EdgeRange rows(2);
  vector<Edge> expected;
  for (int i : {0, 32767, 32768, 65535, 1}) {
    for (int j = i + 1; j <= min(n - 1, i + 2081); ++j) {
      const float key = (j % 5) * .125f;
      rows[i % 2].add(key, i, j, EdgeBuffer::id_bits(n));
      expected.emplace_back(key, i, j);
    }
  }
  sort(expected.begin(), expected.end());
  expect(ordered_candidates(rows, bins, parent, 4) == expected, "lossless merge pair storage");
}

void check_merge_order() {
  const Pmh composition{nullptr, 1};
  const int count = 259;
  for (int samples : {1, 2, 3, 19}) {
    const vector<float> weights(4 * samples, 1.f);
    vector<Bin> bins(count);
    Ranking rank{samples <= 2 ? &composition : nullptr, {}};
    for (int i = 0; i < count; ++i) {
      bins[i].bp = 1000 + 173 * i;
      if (i % 3) bins[i].markers.set(i % 11);
      for (int k = 0; k < 4 * samples; ++k)
        bins[i].mean.push_back(float(1 + (i * 7 + k * (i % 6 + 1)) % 13) / 5);
      rank.rows.push_back({1, 2, uint8_t(i % 5 + 1), uint8_t(i % 7 + 1)});
    }
    vector<Edge> all;
    for (int i = 0; i < count; ++i)
      for (int j = i + 1; j < count; ++j) {
        if (!markers_disjoint(bins[i].markers, bins[j].markers)) continue;
        const float d = depth_distance(bins[i].mean.data(), bins[j].mean.data(), weights);
        if (d > 1.f) continue;
        const float score = rank.score(rank.pmh ? rank.similarity(rank.rows[i], j) : 1.f, d);
        if (score > rank.minimum_score()) all.emplace_back(-score, i, j);
      }
    sort(all.begin(), all.end());
    vector<Edge> expected;
    auto reference = bins;
    Labels roots(count);
    iota(roots.begin(), roots.end(), 0);
    for (auto edge : all)
      if (try_join(reference, roots, get<1>(edge), get<2>(edge), weights))
        expected.push_back(edge);
    for (int n : {1, 4}) {
      vector<Edge> accepted;
      auto actual = bins;
      Labels parent(count);
      iota(parent.begin(), parent.end(), 0);
      for (auto &range : merge_candidates(actual, weights, n, rank))
        for (auto edge : ordered_candidates(range, actual, parent, n))
          if (try_join(actual, parent, get<1>(edge), get<2>(edge), weights))
            accepted.push_back(edge);
      expect(!expected.empty() && accepted == expected, "global merge order and live marker veto");
    }
  }
}

// An observed core can affect either view before the joint radius check.
void ranking_boundaries() {
  const Pmh pmh{[](const vector<size_t> &) -> Pmh::Signature { return {1}; }, 0};
  const Ranking composition{&pmh, {{1}, {1}}};
  const Ranking depth;
  const vector<MarkerSet> marks(1), cores(2);
  auto decide = [&](const Ranking &rank, const vector<float> &weights,
                    vector<float> x, vector<float> a, vector<float> b) {
    DepthFeatures m;
    m.d = weights.size();
    m.x.assign(x.begin(), x.end());
    m.lengths = {1000};
    DepthBlocks index(2, weights);
    index.set(0, a.data());
    index.set(1, b.data());
    Labels label(1, -1);
    recruit(m, label, index, 1, marks, cores, rank);
    return label[0];
  };

  for (int samples : {1, 2}) {
    const vector<float> weights(4 * samples, 1.f), query(4 * samples, 1.f);
    const vector<float> target(4 * samples, 1.5f), empty(4 * samples);
    expect(decide(composition, weights, query, target, empty) == 0,
           "a unique positive PMH target is accepted");
    for (int view : {0, 1}) {
      vector<float> outside(4 * samples, 3.f);
      auto start = outside.begin() + view * samples;
      fill_n(start, samples, 1.f);
      fill_n(start + 2 * samples, samples, 1.f);
      expect(decide(composition, weights, query, target, outside) == -1,
             "an outside core can win one PMH vote");
      fill_n(start, samples, 1.5f);
      fill_n(start + 2 * samples, samples, 1.5f);
      expect(decide(composition, weights, query, target, outside) == -1,
             "an outside core can tie one PMH vote");
    }
  }
  expect(decide(composition, {1,1,1,1}, {1,1,0,0}, {1,1,1,1}, {1,2,1,2}) == -1,
         "PMH cannot replace a missing channel");
  expect(decide(composition, {1,1,1,1}, {1,1,1,1}, {2,2,2,2}, {0,0,0,0}) == -1,
         "PMH score must be strictly positive");

  // Repeat the same magnitude and share profiles on both physical channels.
  auto repeat = [](vector<float> v) {
    auto out = v;
    out.insert(out.end(), v.begin(), v.end());
    return out;
  };
  const auto w = repeat({1,1,1,64,64,64}), x = repeat({1,1,1,.125f,.25f,.375f});
  const vector<float> empty(12);
  expect(decide(depth, w, x, repeat({1.25f,1,1,.125f,.25f,.375f}),
                repeat({1,1,1,.625f,.25f,.375f})) == -1,
         "a core outside the radius can veto the nearest-core consensus");
  expect(decide(depth, w, x, repeat({2,2,2,.25f,.375f,.5f}), empty) == 0,
         "depth-only recruitment includes unit distance");
  expect(decide(depth, w, x, repeat({2.25f,2.25f,2.25f,.125f,.25f,.375f}), empty) == 0,
         "depth-only ranking has no separate view cutoff");

  // On both views this difference survives in d but disappears in 1-d.
  auto close = x;
  close[0] += 0x1p-14f;
  close[3] += 0x1p-17f;
  const float d = depth_distance(x.data(), close.data(), w);
  expect(d > 0 && 1.f - d == 1.f && decide(depth, w, x, close, x) == 1,
         "subtracting a small distance from one would create a false tie");
}

void verify_signal() {
  for (int m : {1, 2, 3, 9}) {
    const int d = 4 * m;
    const vector<float> metric(d, 1.f), constant(d, 1.f);
    auto all_only = constant, filtered_only = constant;
    fill_n(all_only.begin() + 2 * m, 2 * m, 0.f);
    fill_n(filtered_only.begin(), 2 * m, 0.f);
    vector<Bin> bins{{5000, {}, all_only}, {5000, {}, filtered_only}, {5000, {}, constant}};
    Labels ids{0, 1, 2};
    vector<MarkerSet> masks;
    auto table = merge_bins(bins, metric, ids, 5000, 4, masks);
    expect(table.size() == 3 && !table.accepts(0) && !table.accepts(1) && table.accepts(2),
           "retain incomplete cores and allow positive constant profiles");
    DepthFeatures query;
    query.d = d;
    for (const auto &bin : bins)
      query.x.insert(query.x.end(), bin.mean.begin(), bin.mean.end());
    Labels y(3, -1);
    recruit(query, y, table, 4, vector<MarkerSet>(3), masks);
    expect(y == Labels{-1, -1, 2}, "both channels must be observed");
  }
}

// An equal minimum in the tail block vetoes a match in the first block.
void cross_block_tie() {
  const vector<float> weights(4, 1.f);
  const int n = DepthBlocks::width + 1;
  DepthBlocks cores(n, weights);
  const float first[] = {1, 1, 1, 1}, last[] = {3, 3, 3, 3};
  cores.set(0, first);
  cores.set(n - 1, last);
  DepthFeatures query;
  query.d = 4;
  query.x = {2,2,2,2, 1,1,1,1, 3,3,3,3};
  query.lengths.assign(3, 1000);
  Labels assigned(3, -1);
  recruit(query, assigned, cores, 4, vector<MarkerSet>(3), vector<MarkerSet>(n));
  expect(assigned == Labels{-1, 0, n - 1}, "cross-block tie or partial block");
  // Absolute winner in the last block, relative tie in an earlier one.
  const float other[] = {1, 3, 1, 3};
  DepthBlocks tied(n, weights);
  tied.set(0, other);
  tied.set(n - 1, last);
  float distance = numeric_limits<float>::infinity();
  expect(depth_choice(tied, last, distance) == -1, "earlier block tied the second vote");
}
} // namespace

int main() {
  cross_block_tie();
  verify_signal();
  ranking_boundaries();
  verify_pmh_ranking();
  verify_pmh_baseline();
  verify_pmh_blocks();
  check_edge_batches();
  check_merge_order();
  exclusive_recruitment();
  check_dispersion();
  check_split_geometry();
  check_depth_split();
  batch_reference();
  verify_rules();
  cout << "PASS " << checks << " checks\n";
}
