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
  const float total = count + other.count;
  for (size_t j = 0; j < mean.size(); ++j)
    mean[j] = (count * mean[j] + other.count * other.mean[j]) / total;
  count = total;
  bp += other.bp;
  markers |= other.markers;
}

float depth_distance(const float *x, const float *y, const vector<float> &scale) {
  float sum = 0;
  for (size_t j = 0; j < scale.size(); ++j) {
    const float diff = x[j] - y[j];
    sum += diff * diff / (2.f * scale[j]);
  }
  return sum / scale.size();
}

namespace {
// Keep input order within bins and split ID order across bins. Both the
// floating-point reductions and the tie break for equal distances depend on it.
vector<Bin> fit_bins(const DepthFeatures &m, Labels &labels, int threads, vector<float> &scale) {
  vector<Labels> members;
  for (size_t i = 0; i < labels.size(); ++i) {
    const int b = labels[i];
    if (b < 0) continue;
    if (size_t(b) >= members.size()) members.resize(size_t(b) + 1);
    members[b].push_back(i);
  }
  members.erase(remove_if(members.begin(), members.end(),
                          [](const Labels &rows) { return rows.empty(); }), members.end());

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
      const int i = members[b].front();
      labels[i] = b;
      bin.bp = m.lengths[i];
      bin.mean.assign(m.row(i), m.row(i) + m.d);
      return;
    }

    constexpr double reference_bp = 2500.;
    bin.mean.resize(m.d);
    w.variance.resize(m.d);
    for (int i : members[b]) {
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

  DepthBlocks(int n, const vector<float> &scale)
      : count(n), d(scale.size()), columns(size_t((n + width - 1) / width) * d), lower(d) {
    // The rounded reciprocal can lie above the true reciprocal. Stepping
    // toward zero makes every product a lower bound on the original division.
    for (int j = 0; j < d; ++j)
      lower[j] = nextafter(1.f / (2.f * scale[j]), 0.f);
  }

  void set(int i, const float *x) {
    auto *block = columns.data() + size_t(i / width) * d;
    for (int j = 0; j < d; ++j) block[j][i % width] = x[j];
  }

  // Only rule out distances strictly above the current bound. All survivors
  // use depth_distance, including exact ties and the radius boundary.
  template<class Visit>
  void visit(const float *x, int start, float limit, Visit candidate) const {
    const auto *block = columns.data() + size_t(start / width) * d;
    Column sum{};
    for (int j = 0; j < d; ++j) {
#pragma omp simd
      for (int b = 0; b < width; ++b) {
        const float diff = x[j] - block[j][b];
        sum[b] += diff * diff * lower[j];
      }
    }
    uint32_t mask = 0;
#pragma omp simd reduction(|:mask)
    for (int b = 0; b < width; ++b)
      if (!(sum[b] / d > limit)) mask |= uint32_t(1) << b;
    while (mask) {
      const int i = start + __builtin_ctz(mask);
      if (i < count) candidate(i);
      mask &= mask - 1;
    }
  }

private:
  using Column = array<float, width>;
  int count, d;
  vector<Column> columns;
  vector<float> lower;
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
        index.visit(x, k, 1.f, [&](int j) {
          if (j <= i) return;
          const float d = depth_distance(x, bins[j].mean.data(), scale);
          if (d <= 1 && (bins[i].markers & bins[j].markers).none())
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

using Centers = vector<vector<float>>;
Centers merge_bins(vector<Bin> bins, const vector<float> &scale, Labels &labels,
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
    if (i == j || (bins[i].markers & bins[j].markers).any()) continue;
    if (depth_distance(bins[i].mean.data(), bins[j].mean.data(), scale) > 1) continue;
    bins[i].join(bins[j]);
    parent[j] = i;
  }

  // A small component releases its members for the single recruitment pass.
  Centers cores;
  Labels ids(bins.size(), -1);
  for (int i = 0; i < int(bins.size()); ++i) {
    if (parent[i] != i || bins[i].bp < minimum) continue;
    ids[i] = cores.size();
    cores.push_back(std::move(bins[i].mean));
  }
  for (int i = 0; i < int(ids.size()); ++i) ids[i] = ids[root(i)];
  for (int &b : labels)
    if (b >= 0) b = ids[b];
  return cores;
}

void recruit(const DepthFeatures &m, Labels &labels, const Centers &cores,
             const vector<float> &scale, int threads) {
  DepthBlocks index(cores.size(), scale);
  for (int i = 0; i < int(cores.size()); ++i) index.set(i, cores[i].data());
  const double factor = 1. + sqrt(2. / m.d);
  rb_tasks::each(labels.size(), threads, [&](size_t i) {
    if (labels[i] >= 0) return;
    // Include ties in the runner-up distance so an ambiguous query is rejected.
    float best = numeric_limits<float>::infinity(), second = best;
    int winner = -1;
    for (int k = 0; k < int(cores.size()); k += DepthBlocks::width) {
      index.visit(m.row(i), k, second, [&](int b) {
        const float v = depth_distance(m.row(i), cores[b].data(), scale);
        if (v < best) {
          second = best;
          best = v;
          winner = b;
        } else if (v < second) {
          second = v;
        }
      });
    }
    if (best <= 1 && best < second && best * factor <= second)
      labels[i] = winner;
  });
}
} // namespace

Labels refine_partition(const DepthFeatures &m, Labels labels, size_t minimum, int threads,
                        const string &hits) {
  if (labels.size() != m.lengths.size())
    throw runtime_error("inconsistent depth and split rows");
  vector<float> scale;
  auto bins = fit_bins(m, labels, threads, scale);
  if (bins.empty()) return labels;
  assign_markers(bins, m.names, labels, hits);
  const auto cores = merge_bins(std::move(bins), scale, labels, minimum, threads);
  if (!cores.empty()) recruit(m, labels, cores, scale, threads);
  return labels;
}
} // namespace rb_marker
