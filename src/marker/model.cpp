#include "model.h"
#include "../impl/rb_tasks.h"
#include <algorithm>
#include <array>
#include <limits>
#include <numeric>
#include <tuple>
#include <utility>

namespace rb_marker {
using namespace std;

void Bin::join(const Bin &other) {
  const float total = count + other.count;
  for (size_t j = 0; j < mean.size(); ++j)
    mean[j] = (count * mean[j] + other.count * other.mean[j]) / total;
  count = total;
  bp += other.bp;
  markers |= other.markers;
}

// The block search and the scalar recheck of joined centres must round
// identically at the unit radius. Keep the division in each coordinate.
static inline float scaled_square(float diff, float scale) {
  return diff * diff / (2.f * scale);
}

float depth_distance(const float *x, const float *y, const vector<float> &scale) {
  float sum = 0;
  for (size_t j = 0; j < scale.size(); ++j)
    sum += scaled_square(x[j] - y[j], scale[j]);
  return sum / scale.size();
}

namespace {
constexpr float max_distance = 1.f;

bool compatible(const MarkerSet &a, const MarkerSet &b) {
  return (a & b).none();
}

// Consume the split lists here so their storage is freed before merging.
vector<Bin> fit_bins(const DepthFeatures &m, SplitBins members, Labels &labels,
                     int threads, vector<float> &scale) {
  // Singletons supply a centre for merging but no within-bin information.
  struct Within {
    vector<float> variance;
    double exposure = 0.;
  };
  vector<Within> within(members.size());
  vector<Bin> bins(members.size());
  rb_tasks::dynamic(bins.size(), threads, [&](size_t b) {
    auto &bin = bins[b];
    auto &w = within[b];
    bin.count = float(members[b].size());
    if (members[b].size() == 1) {
      const size_t i = members[b].front();
      labels[i] = b;
      bin.bp = m.lengths[i];
      bin.mean.assign(m.row(i), m.row(i) + m.d);
      return;
    }

    constexpr double reference_bp = 2500.;
    bin.mean.resize(m.d);
    w.variance.resize(m.d);
    for (size_t i : members[b]) {
      labels[i] = b;
      bin.bp += m.lengths[i];
      w.exposure += reference_bp / m.lengths[i];
      const auto *x = m.row(i);
#pragma omp simd
      for (int j = 0; j < m.d; ++j) {
        bin.mean[j] += x[j];
        w.variance[j] += x[j] * x[j];
      }
    }
    for (int j = 0; j < m.d; ++j) {
      bin.mean[j] /= bin.count;
      w.variance[j] = max(w.variance[j] / bin.count - bin.mean[j] * bin.mean[j], 0.f);
    }
  });

  // Pool scatter per unit of inverse length once, before any centres move.
  double total = 0.;
  vector<double> scatter(m.d);
  for (size_t i = 0; i < bins.size(); ++i) {
    if (bins[i].count < 2) continue;
    total += within[i].exposure;
    for (int j = 0; j < m.d; ++j)
      scatter[j] += double(within[i].variance[j]) * bins[i].count;
  }
  scale.resize(m.d);
  for (int j = 0; j < m.d; ++j) {
    const float v = total > 0 ? float(scatter[j] / total) : 0.f;
    scale[j] = v > 0 ? v : 1e-8f;
  }
  return bins;
}

// A block holds one centre per mask bit. Traverse coordinates in their
// original order and vectorize across centres, never across the reduction.
class DepthBlocks {
public:
  static constexpr int width = numeric_limits<uint32_t>::digits;

  DepthBlocks(int n, const vector<float> &pooled)
      : count(n), d(pooled.size()), columns(size_t((n + width - 1) / width) * d), scale(pooled) {}

  int size() const { return count; }

  void set(int i, const float *x) {
    auto *block = columns.data() + size_t(i / width) * d;
    for (int j = 0; j < d; ++j) block[j][i % width] = x[j];
  }

  // Return complete distances in input order, retaining ties at the boundary.
  template<class Visit>
  void visit(const float *x, int start, float limit, Visit candidate) const {
    const auto *block = columns.data() + size_t(start / width) * d;
    Column sum{};
    for (int j = 0; j < d; ++j) {
#pragma omp simd
      for (int b = 0; b < width; ++b)
        sum[b] += scaled_square(x[j] - block[j][b], scale[j]);
    }
    uint32_t mask = 0;
#pragma omp simd reduction(|:mask)
    for (int b = 0; b < width; ++b) {
      sum[b] /= d;
      if (sum[b] <= limit) mask |= uint32_t(1) << b;
    }
    while (mask) {
      const int b = __builtin_ctz(mask);
      if (start + b < count) candidate(start + b, sum[b]);
      mask &= mask - 1;
    }
  }

private:
  using Column = array<float, width>;
  int count, d;
  vector<Column> columns;
  const vector<float> &scale;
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

vector<Edge> merge_edges(const vector<Bin> &bins, const vector<float> &scale, int threads) {
  const int n = bins.size();
  constexpr int width = DepthBlocks::width;
  DepthBlocks index(n, scale);
  for (int i = 0; i < n; ++i) index.set(i, bins[i].mean.data());

  vector<vector<Edge>> rows((n + width - 1) / width);
  rb_tasks::dynamic(rows.size(), threads, [&](int r) {
    for (int k = r * width; k < n; k += width) {
      for (int i = r * width; i < min(n, (r + 1) * width); ++i) {
        const auto *x = bins[i].mean.data();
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

struct FrozenCores {
  DepthBlocks centres;
  vector<MarkerSet> markers;
};

FrozenCores merge_bins(vector<Bin> bins, const vector<float> &scale, Labels &labels,
                       size_t minimum, int threads) {
  Labels parent(bins.size());
  iota(parent.begin(), parent.end(), 0);
  auto root = [&](int i) {
    while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };
  // Generate candidates once. Recheck current roots because a previous
  // join may have changed either centre or introduced a marker conflict.
  for (auto [score, a, b] : merge_edges(bins, scale, threads)) {
    const int i = root(a), j = root(b);
    if (i == j || !compatible(bins[i].markers, bins[j].markers)) continue;
    if (depth_distance(bins[i].mean.data(), bins[j].mean.data(), scale) > max_distance) continue;
    bins[i].join(bins[j]);
    parent[j] = i;
  }

  // A small component releases its members for the single recruitment pass.
  int count = 0;
  Labels ids(bins.size(), -1);
  for (int i = 0; i < int(bins.size()); ++i)
    if (parent[i] == i && bins[i].bp >= minimum) ids[i] = count++;

  // Pack the frozen roots directly in their final ID order.
  FrozenCores cores{DepthBlocks(count, scale), vector<MarkerSet>(count)};
  for (int i = 0; i < int(ids.size()); ++i) {
    if (ids[i] >= 0) {
      cores.centres.set(ids[i], bins[i].mean.data());
      cores.markers[ids[i]] = bins[i].markers;
    } else {
      ids[i] = ids[root(i)];
    }
  }
  for (int &b : labels)
    if (b >= 0) b = ids[b];
  return cores;
}

void recruit(const DepthFeatures &m, Labels &labels, const FrozenCores &cores,
             const ContigMarkers &markers, int threads) {
  const auto &centres = cores.centres;
  if (centres.size() == 0) return;
  rb_tasks::each(labels.size(), threads, [&](size_t i) {
    if (labels[i] >= 0) return;
    float best = numeric_limits<float>::infinity();
    int winner = -1;
    bool tied = false;
    for (int k = 0; k < centres.size(); k += DepthBlocks::width) {
      centres.visit(m.row(i), k, best, [&](int b, float v) {
        if (v < best) {
          best = v;
          winner = b;
          tied = false;
        } else if (v == best) {
          tied = true;
        }
      });
    }
    // Markers can veto the nearest core, never redirect a contig to another.
    if (winner < 0 || tied || best > max_distance) return;
    const auto hit = markers.find(i);
    if (hit != markers.end() && !compatible(hit->second, cores.markers[winner])) return;
    labels[i] = winner;
  });
}
} // namespace

Labels refine_partition(const DepthFeatures &m, SplitBins split, size_t minimum, int threads,
                        const string &hits) {
  Labels labels(m.lengths.size(), -1);
  if (split.empty()) return labels;
  vector<float> scale;
  auto bins = fit_bins(m, std::move(split), labels, threads, scale);
  const auto markers = assign_markers(bins, m.names, labels, hits);
  const auto cores = merge_bins(std::move(bins), scale, labels, minimum, threads);
  recruit(m, labels, cores, markers, threads);
  return labels;
}
} // namespace rb_marker
