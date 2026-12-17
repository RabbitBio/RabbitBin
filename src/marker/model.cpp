#include "model.h"
#include "../impl/rb_tasks.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace rb_marker {
using namespace std;

void Bin::join(const Bin &other) {
  const uint64_t total = bp + other.bp;
  for (size_t j = 0; j < mean.size(); ++j)
    mean[j] = float((double(bp) * mean[j] + double(other.bp) * other.mean[j]) / total);
  bp = total;
  markers |= other.markers;
}

namespace {
constexpr float max_distance = 1.f;

bool compatible(const MarkerSet &a, const MarkerSet &b) {
  return (a & b).none();
}

bool compatible(float distance, const MarkerSet &a, const MarkerSet &b) {
  return distance <= max_distance && compatible(a, b);
}

bool observed(const float *row, int d) {
  return any_of(row, row + d, [](float x) { return x > 0; });
}

// A constant multi-sample profile provides no rank evidence on the graph.
// Require variation for new links too. Existing cores remain eligible for output.
bool mapq_informative(const float *x, int d) {
  const int m = d / 2;
  return m < 3 || any_of(x + m + 1, x + d, [v = x[m]](float u) { return u != v; });
}

// Fixed per-coordinate weights are shared by every post-Fisher comparison.
inline float contribution(float delta, float weight) {
  return delta * delta * weight;
}

float depth_distance(const float *x, const float *y, const vector<float> &weights) {
  float sum = 0;
  for (size_t j = 0; j < weights.size(); ++j)
    sum += contribution(x[j] - y[j], weights[j]);
  return sum / weights.size();
}

bool should_split(const DepthFeatures &m, const vector<size_t> &members,
                  const vector<float> &mean, bool conflict, const vector<float> &weights) {
  const int samples = m.d / 2;
  if (members.size() < 2 || (!conflict && samples < 3)) return false;
  double channel[2] = {};
  for (size_t i : members) {
    for (int c = 0; c < 2; ++c) {
      float sum = 0;
      for (int j = c * samples; j < (c + 1) * samples; ++j)
        sum += contribution(m.row(i)[j] - mean[j], weights[j]);
      channel[c] += 2. * (sum / samples);
    }
  }
  const double score = conflict ? (channel[0] + channel[1]) / 2. : min(channel[0], channel[1]);
  return score > members.size() - 1;
}

// The same root checks and length-weighted updates apply to both merge orders.
int root_of(Labels &parent, int i) {
  while (parent[i] != i) {
    parent[i] = parent[parent[i]];
    i = parent[i];
  }
  return i;
}

bool try_join(vector<Bin> &bins, Labels &parent, int a, int b, const vector<float> &weights) {
  const int i = root_of(parent, a), j = root_of(parent, b);
  if (i == j || !mapq_informative(bins[i].mean.data(), weights.size()) ||
      !mapq_informative(bins[j].mean.data(), weights.size())) return false;
  if (!compatible(depth_distance(bins[i].mean.data(), bins[j].mean.data(), weights),
                  bins[i].markers, bins[j].markers)) return false;
  bins[i].join(bins[j]);
  parent[j] = i;
  return true;
}

struct LocalSplit {
  size_t bin;
  // Lexicographic order of (-weight, smaller contig ID, larger contig ID).
  vector<tuple<float, uint32_t, uint32_t>> edges;
  vector<Bin> parts;
};

// Original edges propose joins. Test the current component centres and
// marker sets each time, as earlier joins may have changed both.
void partition_group(const DepthFeatures &m, const vector<MarkerSet> &markers,
                     const vector<size_t> &group, LocalSplit &split, Labels &labels,
                     const vector<float> &weights) {
  const size_t n = group.size();
  Labels parent(n);
  iota(parent.begin(), parent.end(), 0);
  vector<Bin> bins;
  bins.reserve(n);
  for (size_t i : group) {
    const float *x = m.row(i);
    bins.push_back({m.lengths[i], markers[i], vector<float>(x, x + m.d)});
  }

  sort(split.edges.begin(), split.edges.end());
  for (auto [weight, x, y] : split.edges)
    try_join(bins, parent, labels[x], labels[y], weights);

  // Number components by first member, independently of the chosen roots.
  Labels number(n, -1);
  for (size_t i : group) {
    const int a = root_of(parent, labels[i]);
    if (number[a] < 0) {
      number[a] = int(split.parts.size());
      split.parts.push_back(move(bins[a]));
    }
    labels[i] = number[a];
  }
}

// Consume the input lists here so their storage is freed before merging.
vector<Bin> fit_bins(const DepthFeatures &m, SplitBins members, Labels &labels,
                     int threads, const vector<MarkerSet> &markers, ContigEdges graph,
                     vector<float> &weights) {
  // Weight each observation by its sequence length. The merged centre uses
  // exactly the same weights regardless of how the initial bin was split.
  vector<Bin> bins(members.size());
  rb_tasks::dynamic(bins.size(), threads, [&](size_t b) {
    auto &bin = bins[b];
    if (members[b].size() == 1) {
      const size_t i = members[b].front();
      bin.bp = m.lengths[i];
      bin.mean.assign(m.row(i), m.row(i) + m.d);
      return;
    }
    vector<double> sum(m.d);
    for (size_t i : members[b]) {
      bin.bp += m.lengths[i];
      const auto *x = m.row(i);
      for (int j = 0; j < m.d; ++j) sum[j] += double(m.lengths[i]) * x[j];
    }
    bin.mean.resize(m.d);
    for (int j = 0; j < m.d; ++j) bin.mean[j] = float(sum[j] / bin.bp);
  });

  // Singletons cannot estimate within-bin dispersion. Each other
  // Fisher bin contributes once, with the same divisor as should_split.
  // Every varying coordinate thus has mean normalized dispersion one.
  vector<double> scatter(m.d), residual(m.d);
  size_t count = 0;
  for (size_t b = 0; b < bins.size(); ++b) {
    const auto &group = members[b];
    if (group.size() < 2) continue;
    ++count;
    fill(residual.begin(), residual.end(), 0.);
    for (size_t i : group) {
      for (int j = 0; j < m.d; ++j) {
        const double delta = double(m.row(i)[j]) - bins[b].mean[j];
        residual[j] += delta * delta;
      }
    }
    for (int j = 0; j < m.d; ++j) scatter[j] += residual[j] / (group.size() - 1);
  }
  // Store 1/(2v) once. Keep the historical fallback for zero scatter.
  weights.resize(m.d);
  for (int j = 0; j < m.d; ++j) {
    const float v = count ? float(scatter[j] / count) : 0.f;
    weights[j] = .5f / (v > 0 ? v : 1e-8f);
  }

  vector<LocalSplit> splits;
  for (size_t b = 0; b < bins.size(); ++b) {
    const auto &group = members[b];
    Bin &bin = bins[b];
    bool conflict = false;
    for (size_t i : group) {
      conflict |= !compatible(bin.markers, markers[i]);
      bin.markers |= markers[i];
    }
    if (should_split(m, group, bin.mean, conflict, weights))
      splits.push_back({b, {}, {}});
  }

  // Collect positive edges in one pass. Until a group has been processed,
  // labels[i] stores the offset of i in that group. Jobs own disjoint rows.
  if (!splits.empty()) {
    Labels owner(m.names.nlong, -1);
    for (size_t b = 0; b < splits.size(); ++b) {
      const auto &group = members[splits[b].bin];
      for (size_t i = 0; i < group.size(); ++i) {
        owner[group[i]] = int(b);
        labels[group[i]] = int(i);
      }
    }
    for (size_t e = 0; e < graph.size; ++e) {
      if (graph.weight[e] <= 0) continue;
      const auto x = graph.from[e], y = graph.to[e];
      const int b = owner[x];
      if (b >= 0 && b == owner[y])
        splits[b].edges.emplace_back(-graph.weight[e], min(x, y), max(x, y));
    }
    rb_tasks::dynamic(splits.size(), threads, [&](size_t b) {
      auto &split = splits[b];
      partition_group(m, markers, members[split.bin], split, labels, weights);
    });
  }

  // Preserve Fisher traversal order, including singletons and intact bins.
  vector<Bin> units;
  units.reserve(bins.size());
  size_t next = 0;
  for (size_t b = 0; b < bins.size(); ++b) {
    if (next < splits.size() && splits[next].bin == b) {
      for (size_t i : members[b]) labels[i] += int(units.size());
      for (auto &part : splits[next].parts) units.push_back(move(part));
      ++next;
    } else {
      for (size_t i : members[b]) labels[i] = int(units.size());
      units.push_back(move(bins[b]));
    }
  }
  return units;
}

// A block holds one centre per mask bit. Traverse coordinates in their
// original order and vectorize across centres, never across the reduction.
class DepthBlocks {
public:
  static constexpr int width = numeric_limits<uint32_t>::digits;

  DepthBlocks(int n, const vector<float> &metric)
      : count(n), d(metric.size()), columns(size_t((n + width - 1) / width) * d),
        valid((n + width - 1) / width), eligible(valid.size()), weights(metric) {}

  int size() const { return count; }
  bool accepts(int i) const { return (eligible[i / width] >> (i % width)) & 1u; }

  void set(int i, const float *x) {
    // Keep existing all-zero cores but never infer new membership
    // from an unobserved centre.
    if (!observed(x, d)) return;
    const uint32_t bit = uint32_t(1) << (i % width);
    valid[i / width] |= bit;
    if (mapq_informative(x, d)) eligible[i / width] |= bit;
    auto *block = columns.data() + size_t(i / width) * d;
    for (int j = 0; j < d; ++j) block[j][i % width] = x[j];
  }

  // Return complete distances in input order, retaining ties at the boundary.
  template<bool channels = false, class Visit>
  void visit(const float *x, int start, float limit, Visit candidate) const {
    const auto *block = columns.data() + size_t(start / width) * d;
    Column sum{}, all{}, mapped{};
    for (int j = 0; j < d; ++j) {
#pragma omp simd
      for (int b = 0; b < width; ++b) {
        const float term = contribution(x[j] - block[j][b], weights[j]);
        sum[b] += term;
        if constexpr (channels) (j < d/2 ? all : mapped)[b] += term;
      }
    }
    uint32_t mask = 0;
#pragma omp simd reduction(|:mask)
    for (int b = 0; b < width; ++b) {
      sum[b] /= d;
      if (sum[b] <= limit) mask |= uint32_t(1) << b;
    }
    // Merging needs only eligible endpoints. Recruitment needs the
    // independent minima over all observed cores before applying a veto.
    mask &= channels ? valid[start / width] : eligible[start / width];
    while (mask) {
      const int b = __builtin_ctz(mask);
      if (start + b < count) {
        if constexpr (channels) candidate(start + b, sum[b], all[b] / (d/2), mapped[b] / (d/2));
        else candidate(start + b, sum[b]);
      }
      mask &= mask - 1;
    }
  }

private:
  using Column = array<float, width>;
  int count, d;
  vector<Column> columns;
  vector<uint32_t> valid, eligible;
  const vector<float> &weights;
};

using Edge = tuple<float, int, int>;

// The complete key (distance, left ID, right ID) is unique. Disjoint
// key ranges can be sorted independently without changing the join order.
void order_edges(Edge *begin, Edge *end, int workers) {
  if (workers <= 1 || end - begin <= 1) {
    sort(begin, end);
    return;
  }
  auto *mid = begin + (end - begin) / 2;
  nth_element(begin, mid, end);
#pragma omp task firstprivate(begin, mid, workers)
  { order_edges(begin, mid, workers / 2); }
  order_edges(mid, end, workers - workers / 2);
#pragma omp taskwait
}

vector<Edge> merge_edges(const vector<Bin> &bins, const vector<float> &weights, int threads) {
  const int n = bins.size();
  constexpr int width = DepthBlocks::width;
  DepthBlocks index(n, weights);
  for (int i = 0; i < n; ++i) index.set(i, bins[i].mean.data());

  vector<vector<Edge>> rows((n + width - 1) / width);
  rb_tasks::dynamic(rows.size(), threads, [&](int r) {
    for (int k = r * width; k < n; k += width) {
      for (int i = r * width; i < min(n, (r + 1) * width); ++i) {
        const auto *x = bins[i].mean.data();
        if (!index.accepts(i)) continue;
        index.visit(x, k, max_distance, [&](int j, float d) {
          if (j > i && compatible(bins[i].markers, bins[j].markers))
            rows[r].emplace_back(d, i, j);
        });
      }
    }
  });
  size_t count = 0;
  for (const auto &row : rows) count += row.size();
  vector<Edge> edges;
  edges.reserve(count);
  for (const auto &row : rows) edges.insert(edges.end(), row.begin(), row.end());
  rows.clear();
  if (!edges.empty())
    rb_tasks::run(threads, [&] { order_edges(edges.data(), edges.data() + edges.size(), threads); });
  return edges;
}

DepthBlocks merge_bins(vector<Bin> bins, const vector<float> &weights, Labels &labels,
                       size_t minimum, int threads, vector<MarkerSet> &core_marks) {
  Labels parent(bins.size());
  iota(parent.begin(), parent.end(), 0);
  for (auto [score, a, b] : merge_edges(bins, weights, threads))
    try_join(bins, parent, a, b, weights);

  // A small component releases its members for the single recruitment pass.
  int count = 0;
  Labels ids(bins.size(), -1);
  for (int i = 0; i < int(bins.size()); ++i)
    if (parent[i] == i && bins[i].bp >= minimum) ids[i] = count++;

  // Pack the frozen roots directly in their final ID order.
  core_marks.resize(count);
  DepthBlocks centres(count, weights);
  for (int i = 0; i < int(ids.size()); ++i) {
    if (ids[i] < 0) ids[i] = ids[root_of(parent, i)];
    else {
      core_marks[ids[i]] = bins[i].markers;
      centres.set(ids[i], bins[i].mean.data());
    }
  }
  for (int &b : labels)
    if (b >= 0) b = ids[b];
  return centres;
}

struct Nearest {
  float best = numeric_limits<float>::infinity();
  int id = -1;
  void add(int b, float dist) {
    if (dist < best) {
      best = dist;
      id = b;
    } else if (dist == best) {
      id = -1;
    }
  }
};

void recruit(const DepthFeatures &m, Labels &labels, const DepthBlocks &centres, int threads,
             const vector<MarkerSet> &marks, const vector<MarkerSet> &core_marks) {
  if (centres.size() == 0) return;
  rb_tasks::each(labels.size(), threads, [&](size_t i) {
    if (labels[i] >= 0) return;
    const auto *x = m.row(i);
    if (!observed(x, m.d) || !mapq_informative(x, m.d)) return;
    const bool dual = observed(x + m.d / 2, m.d / 2);
    Nearest first, mapped;
    float distance = numeric_limits<float>::infinity();
    // A common unique minimum also minimizes the joint distance.
    for (int k = 0; k < centres.size(); k += DepthBlocks::width) {
      centres.visit<true>(x, k, numeric_limits<float>::infinity(),
                          [&](int b, float joint, float a, float u) {
        first.add(b, dual ? a : joint);
        if (dual) mapped.add(b, u);
        if (first.id == b) distance = joint;
      });
    }
    // All observed cores compete, even if they cannot accept a new link.
    // Never redirect a vetoed match or change a core during this pass.
    if (first.id >= 0 && (!dual || first.id == mapped.id) && centres.accepts(first.id) &&
        compatible(distance, marks[i], core_marks[first.id]))
      labels[i] = first.id;
  });
}
} // namespace

Labels refine_partition(const DepthFeatures &m, SplitBins split, size_t minimum, int threads,
                        const string &hits, ContigEdges graph) {
  Labels labels(m.lengths.size(), -1);
  if (split.empty()) return labels;
  if (m.d <= 0 || m.factors.size() * 2 != size_t(m.d))
    throw invalid_argument("coverage factors do not match depth dimensions");
  vector<float> weights;
  const auto marks = marker_presence(m.names, hits);
  vector<MarkerSet> core_marks;
  auto bins = fit_bins(m, std::move(split), labels, threads, marks, graph, weights);
  const auto centres = merge_bins(std::move(bins), weights, labels, minimum, threads, core_marks);
  recruit(m, labels, centres, threads, marks, core_marks);
  return labels;
}
} // namespace rb_marker
