#include "model.h"
#include "../impl/rb_coverage.h"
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

// Both channels use the same member-to-centre distances as merging.
// A repeated marker supports the mean score. Otherwise require both.
bool should_split(const DepthFeatures &m, const vector<size_t> &members,
                  const vector<float> &mean, bool conflict) {
  const int samples = m.d / 2;
  if (members.size() < 2 || (!conflict && samples < 3)) return false;
  vector<float> x(m.d), centre(m.d);
  rb_coverage::project(mean.data(), centre.data(), samples);
  double absolute = 0., relative = 0.;
  for (size_t i : members) {
    rb_coverage::project(m.row(i), x.data(), samples);
    const auto sim = rb_coverage::compare(x.data(), centre.data(), m.factors);
    absolute += 2. * rb_coverage::distance(sim.absolute);
    relative += 2. * rb_coverage::distance(sim.relative);
  }
  const double score = conflict ? (absolute + relative) / 2. : min(absolute, relative);
  return score > members.size() - 1;
}

// Consume the input lists here so their storage is freed before merging.
vector<Bin> fit_bins(const DepthFeatures &m, SplitBins members, Labels &labels,
                     int threads, const vector<MarkerSet> &markers) {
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
    if (should_split(m, group, bin.mean, conflict)) {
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

  DepthBlocks(int n, const vector<double> &weights)
      : count(n), d(2 * weights.size()), columns(size_t((n + width - 1) / width) * d),
        valid((n + width - 1) / width), factors(weights) {}

  int size() const { return count; }

  void set(int i, const float *x) {
    valid[i / width] |= uint32_t(1) << (i % width);
    auto *block = columns.data() + size_t(i / width) * d;
    for (int j = 0; j < d; ++j) block[j][i % width] = x[j];
  }

  // Return complete distances in input order, retaining ties at the boundary.
  template<bool channels = false, class Visit>
  void visit(const float *x, int start, float limit, Visit candidate) const {
    const auto *block = columns.data() + size_t(start / width) * d;
    const int m = d / 2;
    Column sum{}, absolute{}, relative{};
    if (m >= 3) {
      array<double, width> dot{};
      for (int j = m; j < d; ++j) {
#pragma omp simd
        for (int b = 0; b < width; ++b) dot[b] += double(x[j]) * block[j][b];
      }
      for (int b = 0; b < width; ++b) relative[b] = rb_coverage::distance(dot[b]);
    } else {
      for (int b = 0; b < width; ++b) {
        rb_coverage::Ratios ratios;
        for (int j = m; j < d; ++j) ratios.add(x[j], block[j][b]);
        relative[b] = rb_coverage::distance(ratios.similarity());
      }
    }
    // The other channel is nonnegative. During recruitment both channels
    // need independent global minima, so never prune that search.
    if constexpr (!channels)
      if (*min_element(relative.begin(), relative.end()) > 2.f * limit) return;

    array<double, width> delta{};
    for (int j = 0; j < m; ++j) {
#pragma omp simd
      for (int b = 0; b < width; ++b)
        delta[b] += rb_coverage::absolute_term(x[j], block[j][b], factors[j]);
    }
    uint32_t mask = 0;
#pragma omp simd reduction(|:mask)
    for (int b = 0; b < width; ++b) {
      absolute[b] = rb_coverage::distance(rb_coverage::absolute_similarity(delta[b], m));
      sum[b] = .5f * (absolute[b] + relative[b]);
      if (sum[b] <= limit) mask |= uint32_t(1) << b;
    }
    mask &= valid[start / width];
    while (mask) {
      const int b = __builtin_ctz(mask);
      if (start + b < count) {
        if constexpr (channels) candidate(start + b, sum[b], absolute[b], relative[b]);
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
  const vector<double> &factors;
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

vector<Edge> merge_edges(const vector<Bin> &bins, const vector<vector<float>> &profiles,
                         const vector<double> &factors, int threads) {
  const int n = bins.size();
  constexpr int width = DepthBlocks::width;
  DepthBlocks index(n, factors);
  for (int i = 0; i < n; ++i)
    if (!profiles[i].empty()) index.set(i, profiles[i].data());

  vector<vector<Edge>> rows((n + width - 1) / width);
  rb_tasks::dynamic(rows.size(), threads, [&](int r) {
    for (int k = r * width; k < n; k += width) {
      for (int i = r * width; i < min(n, (r + 1) * width); ++i) {
        if (profiles[i].empty()) continue;
        index.visit(profiles[i].data(), k, max_distance, [&](int j, float d) {
          if (j > i && compatible(d, bins[i].markers, bins[j].markers))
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

DepthBlocks merge_bins(vector<Bin> bins, const vector<double> &factors, Labels &labels,
                       size_t minimum, int threads, vector<MarkerSet> &core_marks) {
  Labels parent(bins.size());
  iota(parent.begin(), parent.end(), 0);
  auto root = [&](int i) {
    while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  };
  // A missing profile keeps its existing core but cannot attract new members.
  const int samples = int(factors.size());
  vector<vector<float>> profiles(bins.size());
  rb_tasks::each(bins.size(), threads, [&](size_t i) {
    if (!observed(bins[i].mean.data(), 2 * samples)) return;
    profiles[i].resize(2 * samples);
    rb_coverage::project(bins[i].mean.data(), profiles[i].data(), samples);
  });

  // On an unchanged root, the compatibility decision can be evaluated
  // ahead of its turn. Ordered commits below are the only writers.
  auto can_join = [&](int i, int j) {
    const auto sim = rb_coverage::compare(profiles[i].data(), profiles[j].data(), factors);
    return compatible(sim.joint_distance(), bins[i].markers, bins[j].markers);
  };
  auto current = [&](int i) {
    while (parent[i] != i) i = parent[i];  // read-only during the parallel pass
    return i;
  };
  {
    const auto edges = merge_edges(bins, profiles, factors, threads);
    // Bound temporary storage to a page of predictions per worker. The
    // first block is processed directly, when roots are changing fastest.
    const size_t batch = threads > 1 ? size_t(threads) * 4096 : edges.size();
    vector<unsigned char> accepted(edges.size() > batch ? batch : 0);
    vector<size_t> changed(bins.size(), 0);
#pragma omp parallel num_threads(threads) if(edges.size() > batch)
    {
      for (size_t first = 0; first < edges.size(); first += batch) {
        const size_t end = min(first + batch, edges.size());
        if (first > 0) {
#pragma omp for schedule(static)
          for (size_t k = first; k < end; ++k) {
            const auto [score, a, b] = edges[k];
            const int i = current(a), j = current(b);
            accepted[k - first] = i != j && can_join(i, j);
          }
        }
#pragma omp single
        {
          for (size_t k = first; k < end; ++k) {
            const auto [score, a, b] = edges[k];
            const int i = root(a), j = root(b);
            if (i == j) continue;
            // A changed endpoint always resolves to a root tagged in this
            // block, even if its previous root has since been absorbed.
            const bool recheck = first == 0 || changed[i] == first || changed[j] == first;
            if (!(recheck ? can_join(i, j) : accepted[k - first])) continue;
            bins[i].join(bins[j]);
            rb_coverage::project(bins[i].mean.data(), profiles[i].data(), samples);
            parent[j] = i;
            changed[i] = first;
          }
        }
      }
    }
  }

  // A small component releases its members for the single recruitment pass.
  int count = 0;
  Labels ids(bins.size(), -1);
  for (int i = 0; i < int(bins.size()); ++i)
    if (parent[i] == i && bins[i].bp >= minimum) ids[i] = count++;

  // Pack the frozen roots directly in their final ID order.
  core_marks.resize(count);
  DepthBlocks centres(count, factors);
  for (int i = 0; i < int(ids.size()); ++i) {
    if (ids[i] < 0) ids[i] = ids[root(i)];
    else {
      core_marks[ids[i]] = bins[i].markers;
      if (!profiles[i].empty()) centres.set(ids[i], profiles[i].data());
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
    if (!observed(x, m.d)) return;
    const bool dual = observed(x + m.d / 2, m.d / 2);
    vector<float> profile(m.d);
    rb_coverage::project(x, profile.data(), m.d / 2);
    Nearest first, mapped;
    float distance = numeric_limits<float>::infinity();
    // A common unique minimum also minimizes the joint distance.
    for (int k = 0; k < centres.size(); k += DepthBlocks::width) {
      centres.visit<true>(profile.data(), k, numeric_limits<float>::infinity(),
                          [&](int b, float joint, float a, float u) {
        first.add(b, dual ? a : joint);
        if (dual) mapped.add(b, u);
        if (first.id == b) distance = joint;
      });
    }
    // The target is fixed before the marker veto. Recruits never update the cores.
    if (first.id >= 0 && (!dual || first.id == mapped.id) &&
        compatible(distance, marks[i], core_marks[first.id]))
      labels[i] = first.id;
  });
}
} // namespace

Labels refine_partition(const DepthFeatures &m, SplitBins split, size_t minimum, int threads,
                        const string &hits) {
  Labels labels(m.lengths.size(), -1);
  if (split.empty()) return labels;
  if (m.d <= 0 || m.factors.size() * 2 != size_t(m.d))
    throw std::invalid_argument("coverage factors do not match depth dimensions");
  const auto marks = marker_presence(m.names, hits);
  vector<MarkerSet> core_marks;
  auto bins = fit_bins(m, std::move(split), labels, threads, marks);
  const auto centres = merge_bins(std::move(bins), m.factors, labels, minimum, threads, core_marks);
  recruit(m, labels, centres, threads, marks, core_marks);
  return labels;
}
} // namespace rb_marker
