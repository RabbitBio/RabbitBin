#include "model.h"
#include "../impl/rb_tasks.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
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

constexpr double reference_bp = 2500.;

bool observed(const float *row, int d) {
  return any_of(row, row + d, [](float x) { return x > 0; });
}

// Reuse the merge distance for overall depth. Each contig counts once.
bool depth_differs(const DepthFeatures &m, const vector<size_t> &members,
                   const vector<float> &mean, const vector<float> &scale) {
  double total = 0.;
  for (size_t i : members) total += depth_distance(m.row(i), mean.data(), scale);
  return 2. * total > members.size() - 1;
}

// Remove each contig's average offset in each channel. Without marker
// support the contrast must survive leaving out any one sample.
bool profiles_differ(const DepthFeatures &m, const vector<size_t> &members,
                     const vector<float> &mean, const vector<double> &sigma, bool conflict) {
  const int samples = m.d / 2;
  const int kept = conflict ? samples : samples - 1;
  if (kept < 2) return false;
  vector<double> energy(samples), residual(samples);
  for (size_t i : members) {
    const double weight = m.lengths[i] / reference_bp;
    for (int base = 0; base < m.d; base += samples) {
      for (int t = 0; t < samples; ++t) {
        const int j = base + t;
        residual[t] = (double(m.row(i)[j]) - mean[j]) / sigma[j];
      }
      const double offset = accumulate(residual.begin(), residual.end(), 0.) / samples;
      for (int t = 0; t < samples; ++t) {
        const double delta = residual[t] - offset;
        energy[t] += weight * delta * delta;
      }
    }
  }
  double total = accumulate(energy.begin(), energy.end(), 0.);
  // Removing the strongest sample and recentering leaves the least variation.
  if (!conflict) total -= *max_element(energy.begin(), energy.end()) * samples / kept;
  return total > 2. * kept * (members.size() - 1);
}

// Consume the input lists here so their storage is freed before merging.
vector<Bin> fit_bins(const DepthFeatures &m, SplitBins members, Labels &labels,
                     int threads, vector<float> &scale, const vector<MarkerSet> &markers) {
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

  // Residuals describe individual contigs. Include each one once and
  // retain the reference-length exposure in the denominator.
  double total = 0.;
  vector<double> scatter(m.d);
  for (size_t b = 0; b < bins.size(); ++b) {
    if (members[b].size() < 2) continue;
    double exposure = 0.;
    for (size_t i : members[b]) {
      exposure += reference_bp / m.lengths[i];
      const auto *x = m.row(i);
      for (int j = 0; j < m.d; ++j) {
        const double delta = double(x[j]) - bins[b].mean[j];
        scatter[j] += delta * delta;
      }
    }
    total += exposure;
  }
  scale.resize(m.d);
  vector<double> sigma(m.d);
  for (int j = 0; j < m.d; ++j) {
    const float v = total > 0 ? float(scatter[j] / total) : 0.f;
    scale[j] = v > 0 ? v : 1e-8f;
    sigma[j] = sqrt(double(scale[j]));
  }

  // Reopen only supported splits. Preserve the order of bins and of
  // their members, including ties in the subsequent merge schedule.
  vector<Bin> units;
  units.reserve(bins.size());
  for (size_t b = 0; b < bins.size(); ++b) {
    const auto &group = members[b];
    Bin &bin = bins[b];
    bool conflict = false;
    for (size_t i : group) {
      conflict |= !compatible(bin.markers, markers[i]);
      bin.markers |= markers[i];
    }
    if (group.size() > 1 &&
        ((conflict && depth_differs(m, group, bin.mean, scale)) ||
         profiles_differ(m, group, bin.mean, sigma, conflict))) {
      for (size_t i : group) {
        labels[i] = units.size();
        units.push_back({m.lengths[i], markers[i], vector<float>(m.row(i), m.row(i) + m.d)});
      }
    } else {
      for (size_t i : group) labels[i] = units.size();
      units.push_back(move(bin));
    }
  }
  return units;
}

// A block holds one centre per mask bit. Traverse coordinates in their
// original order and vectorize across centres, never across the reduction.
class DepthBlocks {
public:
  static constexpr int width = numeric_limits<uint32_t>::digits;

  DepthBlocks(int n, const vector<float> &pooled)
      : count(n), d(pooled.size()), columns(size_t((n + width - 1) / width) * d),
        valid((n + width - 1) / width), scale(pooled) {}

  int size() const { return count; }

  void set(int i, const float *x) {
    // Keep existing all-zero cores but never infer new membership
    // from an unobserved centre.
    if (!observed(x, d)) return;
    valid[i / width] |= uint32_t(1) << (i % width);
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
        const float term = scaled_square(x[j] - block[j][b], scale[j]);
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
    mask &= valid[start / width];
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
  vector<uint32_t> valid;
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
        if (!observed(x, scale.size())) continue;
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

DepthBlocks merge_bins(vector<Bin> bins, const vector<float> &scale, Labels &labels,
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
  DepthBlocks centres(count, scale);
  for (int i = 0; i < int(ids.size()); ++i) {
    if (ids[i] >= 0) centres.set(ids[i], bins[i].mean.data());
    else ids[i] = ids[root(i)];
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

void recruit(const DepthFeatures &m, Labels &labels, const DepthBlocks &centres, int threads) {
  if (centres.size() == 0) return;
  rb_tasks::each(labels.size(), threads, [&](size_t i) {
    if (labels[i] >= 0) return;
    const auto *x = m.row(i);
    if (!observed(x, m.d)) return;
    const bool dual = observed(x + m.d / 2, m.d / 2);
    Nearest first, mapped;
    float distance = numeric_limits<float>::infinity();
    // A common unique minimum also minimizes the sum. Preserve the
    // original joint accumulation for the radius and for missing MAPQ.
    for (int k = 0; k < centres.size(); k += DepthBlocks::width) {
      centres.visit<true>(x, k, numeric_limits<float>::infinity(),
                          [&](int b, float joint, float a, float u) {
        first.add(b, dual ? a : joint);
        if (dual) mapped.add(b, u);
        if (first.id == b) distance = joint;
      });
    }
    if (distance <= max_distance && (!dual || first.id == mapped.id))
      labels[i] = first.id;
  });
}
} // namespace

Labels refine_partition(const DepthFeatures &m, SplitBins split, size_t minimum, int threads,
                        const string &hits) {
  Labels labels(m.lengths.size(), -1);
  if (split.empty()) return labels;
  vector<float> scale;
  auto bins = fit_bins(m, std::move(split), labels, threads, scale,
                       marker_presence(m.names, hits));
  const auto centres = merge_bins(std::move(bins), scale, labels, minimum, threads);
  recruit(m, labels, centres, threads);
  return labels;
}
} // namespace rb_marker
