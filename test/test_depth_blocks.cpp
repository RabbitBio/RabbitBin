// Exercise the same blocked searches and component updates as refinement.
#include "src/marker/model.cpp"
#include <iostream>
#include <stdexcept>

using namespace std;
using namespace rb_marker;

namespace {
int checks = 0;
void expect(bool value, const char *name) {
  if (!value) throw runtime_error(name);
  ++checks;
}

void batch_reference() {
  for (int m : {1, 2, 3, 4, 17, 23}) {
    vector<float> weights(2 * m);
    for (int j = 0; j < 2 * m; ++j) weights[j] = float(1 + 19 * j % 7) / 7;
    for (int n : {0, 1, 31, 32, 33, 64, 65, 97}) {
      DepthBlocks table(n, weights);
      vector<vector<float>> y(n, vector<float>(2 * m));
      for (int i = 0; i < n; ++i) {
        if (i % 23 != 14)
          for (int j = 0; j < 2 * m; ++j) y[i][j] = float((13 * i + 23 * j + i * j) % 17) / 4;
        table.set(i, y[i].data());
      }
      for (int q = 0; q < 8; ++q) {
        vector<float> x(2 * m);
        for (int j = 0; j < 2 * m; ++j) x[j] = .25f * ((q * 9 + j * 7) % 11);
        vector<int> good, want, all;
        for (int k = 0; k < n; k += DepthBlocks::width) {
          table.visit(x.data(), k, 1, [&](int j, float d) {
            expect(d == rb_marker::depth_distance(x.data(), y[j].data(), weights), "radius");
            good.push_back(j);
          });
          table.visit<true>(x.data(), k, numeric_limits<float>::infinity(),
                            [&](int j, float d, float a, float b) {
                              float u = 0, v = 0, joint = 0;
                              for (int r = 0; r < 2 * m; ++r) {
                                float diff = x[r] - y[j][r];
                                float t = (diff * diff) * weights[r];
                                (r < m ? u : v) += t;
                                joint += t;
                              }
                              expect(a == u / m && b == v / m && d == joint / (2 * m), "channels");
                              all.push_back(j);
                            });
        }
        vector<int> seen;
        for (int i = 0; i < n; ++i)
          if (observed(y[i].data(), 2 * m)) {
            if (mapq_informative(y[i].data(), 2 * m) &&
                rb_marker::depth_distance(x.data(), y[i].data(), weights) <= 1)
              want.push_back(i);
            seen.push_back(i);
          }
        expect(good == want && all == seen, "mask, tail or traversal");
        vector<int> bounded, reference;
        // A tie or improvement in either channel must still be visited.
        for (int j : seen) {
          float a = 0, u = 0;
          for (int r = 0; r < 2 * m; ++r) {
            const float delta = x[r] - y[j][r];
            (r < m ? a : u) += delta * delta * weights[r];
          }
          if (a / m <= 0.5f || u / m <= 1.f) reference.push_back(j);
        }
        for (int k = 0; k < n; k += DepthBlocks::width)
          table.visit<true>(x.data(), k, numeric_limits<float>::infinity(),
                            [&](int j, float, float, float) { bounded.push_back(j); }, 0.5f, 1.f);
        expect(bounded == reference, "channel bounds removed a competitor");
      }
    }
  }
}

void verify_rules() {
  vector<float> w{1, 1};
  MarkerSet a, b;
  expect(compatible(1, a, b) && !compatible(nextafterf(1, 2), a, b), "radius boundary");
  a.set(1);
  b.set(1);
  expect(!compatible(0, a, b), "marker intersection");
  b.reset();
  b.set(2);
  vector<Bin> bins{{1, a, {1, 1}}, {3, b, {2, 2}}, {1, b, {2, 2}}, {1, {}, {3, 3}}};
  Labels parent{0, 1, 2, 3};
  expect(try_join(bins, parent, 0, 1, w), "admit equal radius");
  expect(bins[0].bp == 4 && bins[0].mean[0] == 1.75f && bins[0].markers.count() == 2,
         "weighted centre and union");
  expect(!try_join(bins, parent, 1, 2, w), "current marker veto");
  expect(!try_join(bins, parent, 1, 3, w), "current distance veto");
  expect(!try_join(bins, parent, 1, 0, w), "same component");
  vector<float> a0{1, 1}, a1{2, 2};
  DepthBlocks frozen(2, w);
  frozen.set(0, a0.data());
  frozen.set(1, a1.data());
  DepthFeatures q;
  q.d = 2;
  q.x = {1, 1, 1, 2, 1.5f, 1, 0, 0, 1, 0, 1, 1, 1, 1, 2, 2, 3, 3, 5, 5};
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
  q.d = 2;
  vector<MarkerSet> marks(5);
  marks[0].set(1);
  // Closed form. Two high-contrast members in the first bin and three
  // identical members in the second. The mean of the two within-bin
  // dispersions is (2 + 0) / 2 = 1, so both weights are 1/2.
  q.x = {1, 1, 3, 3, 10, 10, 10, 10, 10, 10};
  q.lengths.assign(5, 2500);
  q.names.nlong = 5;
  const FisherBins groups{{0, 1}, {2, 3, 4}};
  vector<Bin> bins;
  for (const auto &group : groups) bins.push_back(summarize(q, group, marks));
  const auto weights = dispersion_weights(q, groups, bins);
  expect(weights.size() == 2 && weights[0] == weights[1] && weights[0] == 0.5f,
         "dispersion estimate");
  const auto singleton = summarize(q, {2}, marks);
  expect(bins[0].bp == 5000 && singleton.bp == 2500 && singleton.mean == vector<float>{10, 10} &&
             bins[0].markers == marks[0],
         "intact cluster and singleton");
}

void check_split_geometry() {
  DepthFeatures m;
  m.d = 2;
  m.x = {0, 0, 0, 1, 1, 0, 1, 1};
  m.lengths.assign(4, 50000);
  const vector<MarkerSet> marks(4);
  const FisherBins parent{{0, 1, 2, 3}};
  const auto split = [&](float a, float u) {
    auto groups = parent;
    vector<Bin> bins{summarize(m, groups.front(), marks)};
    split_groups(m, groups, bins, marks, {a, u}, 200000, 1, 42);
    sort(groups.begin(), groups.end());
    return groups;
  };
  // A 4:1 ratio of squared-distance weights gives a 2:1 rectangle
  // (silhouette below .70). A 16:1 ratio gives a 4:1 rectangle (above .70).
  expect(split(4, 1) == parent && split(16, 1) == FisherBins{{0, 1}, {2, 3}} &&
         split(1, 16) == FisherBins{{0, 2}, {1, 3}} && split(64, 4) == split(16, 1),
         "split and silhouette must use the square roots of the distance weights");
}

void check_depth_split() {
  DepthFeatures m;
  m.d = 2;
  m.lengths.assign(14, 50000);
  m.names.nlong = m.lengths.size();
  vector<MarkerSet> marks(m.names.nlong);
  for (size_t i = 0; i < m.names.nlong; ++i) {
    // The last four members form a homogeneous parent.
    const float u = i < 9 && i % 2 ? 1.f : 100.f;
    m.x.insert(m.x.end(), {10.f, u});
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
    split_groups(m, groups, bins, marks, dispersion_weights(m, groups, bins), 200000, workers, 42);
    expect(groups.size() == 6 && bins.size() == 6 && groups[0] == original[0] &&
           groups[1] == original[1] && groups[4] == original[3] && groups[5] == original[4],
           "split gate, homogeneous parent or traversal order");
    for (size_t c : {2, 3}) {
      const auto &child = groups[c];
      expect(child == vector<size_t>{5, 7} || child == vector<size_t>{6, 8},
             "split must use the MAPQ channel and keep original member order");
      expect(bins[c].markers == (marks[child[0]] | marks[child[1]]) && bins[c].bp == 100000 &&
             bins[c].mean == vector<float>{10.f, m.row(child[0])[1]}, "child summary");
    }
    expect(groups[2] != groups[3], "repeated split child");
  }
}

void exclusive_recruitment() {
  const vector<float> weights{1, 1};
  DepthBlocks centres(2, weights);
  const float a[] = {1, 1}, b[] = {2, 2};
  centres.set(0, a);
  centres.set(1, b);
  DepthFeatures q;
  q.d = 2;
  q.x = {1.25f, 1.25f, 1, 1, 1.375f, 1.375f, 2, 2, 1, 1};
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
    const size_t matches[] = {2, 4, 4, 3, 3};
    Pmh::Signature signature(8);
    fill_n(signature.data(), matches[group.front()], 1);
    return signature;
  }, 0.};
  const Ranking ranking{&pmh, {{1, 1, 1, 1, 1, 1, 1, 1}}};
  DepthBlocks core(1, weights);
  core.set(0, a);
  q.x = {1, 1, 1.5f, 1.5f, 1.5f, 1.5f, 1, 1, 1, 1};
  for (size_t i = 0; i < marks.size(); ++i) marks[i] = MarkerSet(i < 2 ? 1 : 2);
  Labels ids(5, -1);
  recruit(q, ids, core, 2, marks, vector<MarkerSet>(1), ranking);
  expect(ids == Labels{-1, 0, -1, 0, -1}, "marker claims by PMH support, distance and ID");
}

void verify_pmh_ranking() {
  const Pmh pmh{[](const vector<size_t> &ids) -> Pmh::Signature {
    if (ids.front() == 2) return {0, 0, 0, 0};
    return {1, 1, 1, 1};
  }, .25};
  const Ranking profiles{&pmh, {{1, 1, 2, 2}, {1, 1, 1, 1}}};
  expect(profiles.similarity({0, 1, 3, 3}, 0) == 0.f, "background match");
  expect(profiles.score(1.f, 1.f) == 0.f, "no support at radius boundary");
  for (int samples : {1, 2}) {
    const int d = 2 * samples;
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
    for (double baseline : {0., .25, 1.}) {
      const Pmh pmh{nullptr, baseline};
      const Ranking ranking{&pmh, {y}};
      const double raw = double(matches) / width;
      const double p = baseline == .25 ? max(0., (raw - baseline) / (1. - baseline)) : raw;
      expect(ranking.similarity(x, 0) == 1.f - float(1. - p), "PMH uses the unpadded width");
    }
  }

  // A potential common winner in a later block still has to compete
  // against an outside core in the first block.
  const int n = DepthBlocks::width + 1;
  const vector<float> weights{1, 1};
  DepthBlocks centres(n, weights);
  const float outside[] = {1, 3}, boundary[] = {2, 1}, inside[] = {1.5f, 1.5f};
  const float query[] = {1, 1};
  centres.set(0, outside);
  centres.set(n - 1, boundary);
  expect(!can_agree_on_depth(centres, query), "the two positive votes need a common target");
  centres.set(n - 1, inside);
  expect(can_agree_on_depth(centres, query), "the last block contains a possible target");
  const Pmh pmh{[](const vector<size_t> &) -> Pmh::Signature { return {1}; }, 0.};
  const Ranking ranking{&pmh, vector<Pmh::Signature>(n, {1})};
  DepthFeatures m;
  m.d = 2;
  m.x = {1, 1};
  Labels labels(1, -1);
  recruit(m, labels, centres, 1, vector<MarkerSet>(1), vector<MarkerSet>(n), ranking);
  expect(labels[0] == -1, "the first block must still participate in the PMH vote");
}


// Compare the actual union sequence with a single global sort. Many
// equal scores and conflicting roots exercise both kinds of permanent veto.
void check_merge_order() {
  const Pmh composition{nullptr, .125};
  const int count = 259;
  for (int samples : {1, 2, 3, 19}) {
    const vector<float> weights(2 * samples, 1.f);
    vector<Bin> bins(count);
    Ranking rank{samples <= 2 ? &composition : nullptr, {}};
    for (int i = 0; i < count; ++i) {
      bins[i].bp = 1000 + 173 * i;
      if (i % 3) bins[i].markers.set(i % 11);
      for (int k = 0; k < 2 * samples; ++k)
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

// An observed core can affect either channel before the joint radius check.
void ranking_boundaries() {
  const Pmh pmh{[](const vector<size_t> &) -> Pmh::Signature { return {1}; }, 0.};
  const Ranking composition{&pmh, {{1}, {1}}};
  const Ranking depth;
  const vector<MarkerSet> marks(1), cores(2);
  auto decide = [&](const Ranking &rank, const vector<float> &weights,
                    vector<float> x, vector<float> a, vector<float> b) {
    DepthFeatures m;
    m.d = weights.size();
    m.x = std::move(x);
    m.lengths = {1000};
    DepthBlocks index(2, weights);
    index.set(0, a.data());
    index.set(1, b.data());
    Labels label(1, -1);
    recruit(m, label, index, 1, marks, cores, rank);
    return label[0];
  };

  for (int samples : {1, 2}) {
    const vector<float> weights(2 * samples, 1.f), query(2 * samples, 1.f);
    const vector<float> target(2 * samples, 1.5f), empty(2 * samples);
    expect(decide(composition, weights, query, target, empty) == 0,
           "a unique positive PMH target is accepted");
    for (int channel : {0, 1}) {
      vector<float> outside(2 * samples, 3.f);
      auto start = outside.begin() + channel * samples;
      fill_n(start, samples, 1.f);
      expect(decide(composition, weights, query, target, outside) == -1,
             "an outside core can win one PMH vote");
      fill_n(start, samples, 1.5f);
      expect(decide(composition, weights, query, target, outside) == -1,
             "an outside core can tie one PMH vote");
    }
  }
  expect(decide(composition, {1,1}, {1,0}, {1,1}, {1,2}) == 0,
         "without MAPQ signal an outside core has no positive joint support");
  expect(decide(composition, {1,1}, {1,1}, {2,2}, {0,0}) == -1,
         "PMH score must be strictly positive");

  const vector<float> w{1,1,1,64,64,64}, x{1,1,1,.125f,.25f,.375f}, empty(6);
  expect(decide(depth, w, x, {1.25f,1,1,.125f,.25f,.375f}, {1,1,1,.625f,.25f,.375f}) == -1,
         "a core outside the radius can veto the nearest-core consensus");
  expect(decide(depth, w, x, {2,2,2,.25f,.375f,.5f}, empty) == 0,
         "depth-only recruitment includes unit distance");
  expect(decide(depth, w, x, {2.25f,2.25f,2.25f,.125f,.25f,.375f}, empty) == 0,
         "depth-only ranking has no separate channel cutoff");

  // On both channels this difference survives in d but disappears in 1-d.
  auto close = x;
  close[0] += 0x1p-14f;
  close[3] += 0x1p-17f;
  const float d = depth_distance(x.data(), close.data(), w);
  expect(d > 0 && 1.f - d == 1.f && decide(depth, w, x, close, x) == 1,
         "subtracting a small distance from one would create a false tie");
}

void verify_mapq() {
  const vector<float> metric(6, 1.f);
  const float a[] = {1, 1, 1, 0, 0, 0};
  const float b[] = {1, 1, 1, 1, 1, 1};
  const float c[] = {2, 2, 2, 1, 1, 2};
  expect(!mapq_informative(a, 6) && !mapq_informative(b, 6) && mapq_informative(c, 6), "flat MAPQ");
  expect(mapq_informative(a, 4) && mapq_informative(b, 2), "small profiles");
  vector<Bin> bins{{5000, {}, vector<float>(b, b + 6)}, {5000, {}, vector<float>(c, c + 6)}};
  Labels ids{0, 1};
  vector<MarkerSet> masks;
  auto table = merge_bins(bins, metric, ids, 5000, 4, masks);
  expect(table.size() == 2 && !table.accepts(0) && table.accepts(1), "retain constant core");
  DepthFeatures m;
  m.d = 6;
  m.x = {1, 1, 1, 1, 1, 1.1f, 2, 2, 2, 1, 1, 1, 2, 2, 2, 1, 1, 2, 1, 1, 1, 1, 1, 2};
  Labels y(4, -1);
  recruit(m, y, table, 4, vector<MarkerSet>(4), masks);
  expect(y == Labels{-1, -1, 1, -1}, "no fallback and constant core competes on absolute depth");
}
// An equal minimum in the tail block vetoes a match in the first block.
void cross_block_tie() {
  const vector<float> weights{1, 1};
  const int n = DepthBlocks::width + 1;
  DepthBlocks cores(n, weights);
  const float first[] = {1, 1}, last[] = {3, 3};
  cores.set(0, first);
  cores.set(n - 1, last);
  DepthFeatures query;
  query.d = 2;
  query.x = {2, 2, 1, 1, 3, 3};
  query.lengths.assign(3, 1000);
  Labels assigned(3, -1);
  recruit(query, assigned, cores, 4, vector<MarkerSet>(3), vector<MarkerSet>(n));
  expect(assigned == Labels{-1, 0, n - 1}, "cross-block tie or partial block");
}
} // namespace

int main() {
  cross_block_tie();
  verify_mapq();
  ranking_boundaries();
  verify_pmh_ranking();
  verify_pmh_blocks();
  check_merge_order();
  exclusive_recruitment();
  check_dispersion();
  check_split_geometry();
  check_depth_split();
  batch_reference();
  verify_rules();
  cout << "PASS " << checks << " checks\n";
}
