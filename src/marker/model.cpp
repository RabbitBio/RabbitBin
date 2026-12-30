#include "model.h"
#include "../impl/rb_coverage.h"
#include "../impl/rb_pmh_similarity.h"
#include "../impl/rb_tasks.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512F__)
#include <immintrin.h>
#endif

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
using Layout = rb_coverage::DepthLayout;
using rb_coverage::observed;
constexpr float max_distance = 1.f;

// Both searches maximize the same score. Only the composition-assisted
// path requires pooled sketches and a strictly positive score.
struct Ranking {
  const Pmh *pmh = nullptr;
  vector<Pmh::Signature> rows;

  void build(const FisherBins &groups, int threads) {
    if (!pmh) return;
    rows.resize(groups.size());
    rb_tasks::dynamic(groups.size(), threads, [&](size_t i) {
      rows[i] = pmh->build(groups[i]);
    });
  }

  float similarity(const Pmh::Signature &x, size_t j) const {
    const auto &y = rows[j];
    static const auto count = rb_winners::counter(false);
    const auto matches = count(x.blocks.data(), y.blocks.data(), x.blocks.size());
    const double b = pmh->baseline;
    const double raw = double(matches) / x.width;
    const double p = rabbit_pmh::clip_similarity(
        rabbit_pmh::can_correct(b) ? (raw - b) / (1. - b) : raw);
    // Preserve the float dissimilarity rounding used to rank close ties.
    return 1.f - float(1. - p);
  }

  float score(float p, float distance) const {
    // PMH multiplies the standardized Euclidean margin. With depth alone
    // rank by squared distance to preserve all ordering and exact ties.
    return pmh ? float(double(p) * (1. - sqrt(double(distance)))) : -distance;
  }

  float minimum_score() const { return pmh ? 0.f : -numeric_limits<float>::infinity(); }
};

bool compatible(float distance, const MarkerSet &a, const MarkerSet &b) {
  return distance <= max_distance && markers_disjoint(a, b);
}

// Require observed signal in both channels for every sample count.
bool depth_informative(const float *x, int d) {
  const int samples = d / Layout::blocks;
  return observed(x + Layout::all_root * samples, samples) &&
         observed(x + Layout::mapq_root * samples, samples);
}

// Fixed per-coordinate weights are shared by every post-Fisher comparison.
inline float contribution(float delta, float weight) {
  return delta * delta * weight;
}

// Sum each block in sample order, then pair like views across the two
// channels. The centre search uses this same reduction order for ties.
float depth_distance(const float *x, const float *y, const vector<float> &weights) {
  const int samples = int(weights.size()) / Layout::blocks;
  float part[Layout::blocks]{};
  for (int k = 0; k < Layout::blocks; ++k)
    for (int j = k * samples; j < (k + 1) * samples; ++j)
      part[k] += contribution(x[j] - y[j], weights[j]);
  const float absolute = part[Layout::all_root] + part[Layout::mapq_root];
  const float relative = part[Layout::all_share] + part[Layout::mapq_share];
  return (absolute + relative) / weights.size();
}

int root_of(Labels &parent, int i) {
  while (parent[i] != i) {
    parent[i] = parent[parent[i]];
    i = parent[i];
  }
  return i;
}

bool try_join(vector<Bin> &bins, Labels &parent, int a, int b, const vector<float> &weights) {
  const int i = root_of(parent, a), j = root_of(parent, b);
  if (i == j || !markers_disjoint(bins[i].markers, bins[j].markers) ||
      !depth_informative(bins[i].mean.data(), weights.size()) ||
      !depth_informative(bins[j].mean.data(), weights.size())) return false;
  if (!(depth_distance(bins[i].mean.data(), bins[j].mean.data(), weights) <= max_distance))
    return false;
  bins[i].join(bins[j]);
  parent[j] = i;
  return true;
}

// Preserve the member order when accumulating length-weighted centres.
Bin summarize(const DepthFeatures &m, const vector<size_t> &members, const vector<MarkerSet> &marks) {
  Bin bin;
  if (members.size() == 1) {
    const size_t i = members.front();
    bin.bp = m.lengths[i];
    bin.markers = marks[i];
    bin.mean.assign(m.row(i), m.row(i) + m.d);
    return bin;
  }
  vector<double> sum(m.d);
  for (size_t i : members) {
    bin.bp += m.lengths[i];
    bin.markers |= marks[i];
    const auto *x = m.row(i);
    for (int j = 0; j < m.d; ++j) sum[j] += double(m.lengths[i]) * x[j];
  }
  bin.mean.resize(m.d);
  for (int j = 0; j < m.d; ++j) bin.mean[j] = float(sum[j] / bin.bp);
  return bin;
}

vector<float> dispersion_weights(const DepthFeatures &m, const FisherBins &members,
                                 const vector<Bin> &bins) {
  // Singletons cannot estimate within-bin dispersion. Each other
  // Fisher bin contributes once, using its own n-1 divisor.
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
  vector<float> weights(m.d);
  for (int j = 0; j < m.d; ++j) {
    const float v = count ? float(scatter[j] / count) : 0.f;
    weights[j] = .5f / (v > 0 ? v : 1e-8f);
  }

  return weights;
}

// Only a parent is subject to the size gate. A short child still participates
// in the global merge. Flatten children in parent order, then cluster order.
void split_groups(const DepthFeatures &m, FisherBins &groups, vector<Bin> &bins,
                  const vector<MarkerSet> &marks, const vector<float> &weights,
                  size_t minimum, int threads, uint64_t seed) {
  struct Split {
    size_t parent;
    FisherBins children;
    vector<Bin> summaries;
  };
  vector<Split> trials;
  for (size_t b = 0; b < groups.size(); ++b)
    if (groups[b].size() >= 3 && bins[b].bp >= minimum) trials.push_back({b, {}, {}});
  if (trials.empty()) return;
  // D(x,y) = ||z(x)-z(y)||^2 / d for z_j = sqrt(weight_j) * x_j.
  // The common factor 1/d cancels in K-means and the silhouette.
  vector<double> scale(weights.size());
  for (size_t j = 0; j < weights.size(); ++j) scale[j] = sqrt(double(weights[j]));

  rb_tasks::dynamic(trials.size(), threads, [&](size_t i) {
    auto &trial = trials[i];
    // A split would reassign the whole parent. Keep the original parent
    // intact if a point lacks either of the two sources of evidence.
    const auto &members = groups[trial.parent];
    if (!all_of(members.begin(), members.end(), [&](size_t j) {
          return depth_informative(m.row(j), m.d);
        })) return;
    trial.children = split_by_depth(m, members, scale, trial.parent, seed);
    for (const auto &child : trial.children)
      trial.summaries.push_back(summarize(m, child, marks));
  });
  size_t count = groups.size();
  for (const auto &trial : trials)
    if (!trial.children.empty()) count += trial.children.size() - 1;
  if (count == groups.size()) return;

  FisherBins units;
  vector<Bin> centres;
  units.reserve(count);
  centres.reserve(count);
  auto next = trials.begin();
  for (size_t b = 0; b < groups.size(); ++b) {
    if (next != trials.end() && next->parent == b) {
      auto &trial = *next++;
      if (!trial.children.empty()) {
        for (auto &child : trial.children) units.push_back(std::move(child));
        for (auto &bin : trial.summaries) centres.push_back(std::move(bin));
        continue;
      }
    }
    units.push_back(std::move(groups[b]));
    centres.push_back(std::move(bins[b]));
  }
  groups = std::move(units);
  bins = std::move(centres);
}

// A block holds one centre per mask bit. Traverse coordinates in their
// original order and vectorize across centres, never across the reduction.
class DepthBlocks {
public:
  static constexpr int width = numeric_limits<uint32_t>::digits;

  DepthBlocks(int n, const vector<float> &metric)
      : count(n), d(metric.size()), columns(size_t((n + width - 1) / width) * d),
        eligible((n + width - 1) / width), weights(metric) {}

  int size() const { return count; }
  bool accepts(int i) const { return (eligible[i / width] >> (i % width)) & 1u; }

  void set(int i, const float *x) {
    // Keep the core in the output, but compare only centres that can accept a match.
    if (!depth_informative(x, d)) return;
    eligible[i / width] |= uint32_t(1) << (i % width);
    auto *block = columns.data() + size_t(i / width) * d;
    for (int j = 0; j < d; ++j) block[j][i % width] = x[j];
  }

  // Return complete distances in input order, retaining ties at the boundary.
  template<bool views = false, class Visit>
  void visit(const float *x, int start, float limit, Visit candidate,
             float best_absolute = numeric_limits<float>::infinity(),
             float best_relative = numeric_limits<float>::infinity()) const {
    if (!eligible[start / width]) return;
    const auto *block = columns.data() + size_t(start / width) * d;
    Column sum, absolute, relative;
    uint32_t mask = distances<views>(block, x, limit, best_absolute, best_relative,
                                     sum, absolute, relative);
    mask &= eligible[start / width];
    while (mask) {
      const int b = __builtin_ctz(mask);
      if (start + b < count) {
        if constexpr (views) candidate(start + b, sum[b], absolute[b], relative[b]);
        else candidate(start + b, sum[b]);
      }
      mask &= mask - 1;
    }
  }

private:
  struct alignas(64) Column : array<float, width> {};

#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512F__)
  // Each lane owns one centre. Interleave four independent accumulators
  // so additions for different blocks do not wait on one another.
  template<bool views>
#ifdef RB_GRAPH_DISPATCH
  __attribute__((target("avx512f")))
#endif
  uint32_t distances512(const Column *block, const float *x, float limit,
                        float best_absolute, float best_relative,
                        Column &sum, Column &absolute, Column &relative) const {
    static_assert(width == 32);
    const int samples = d / Layout::blocks;
    __m512 part[Layout::blocks][2]{};
    for (int j = 0; j < samples; ++j) {
      for (int k = 0; k < Layout::blocks; ++k) {
        const int i = k * samples + j;
        const auto query = _mm512_set1_ps(x[i]);
        const auto weight = _mm512_set1_ps(weights[i]);
        for (int r = 0; r < 2; ++r) {
          const auto dx = _mm512_sub_ps(query, _mm512_load_ps(block[i].data() + 16 * r));
          const auto term = _mm512_mul_ps(_mm512_mul_ps(dx, dx), weight);
          part[k][r] = _mm512_add_ps(part[k][r], term);
        }
      }
    }
    uint32_t mask = 0;
    for (int r = 0; r < 2; ++r) {
      const auto roots = _mm512_add_ps(part[Layout::all_root][r], part[Layout::mapq_root][r]);
      const auto shares = _mm512_add_ps(part[Layout::all_share][r], part[Layout::mapq_share][r]);
      const auto joint = _mm512_div_ps(_mm512_add_ps(roots, shares), _mm512_set1_ps(d));
      auto keep = _mm512_cmple_ps_mask(joint, _mm512_set1_ps(limit));
      _mm512_store_ps(sum.data() + 16 * r, joint);
      if constexpr (views) {
        const auto a = _mm512_div_ps(roots, _mm512_set1_ps(d / 2));
        const auto q = _mm512_div_ps(shares, _mm512_set1_ps(d / 2));
        keep &= _mm512_cmple_ps_mask(a, _mm512_set1_ps(best_absolute)) |
                _mm512_cmple_ps_mask(q, _mm512_set1_ps(best_relative));
        _mm512_store_ps(absolute.data() + 16 * r, a);
        _mm512_store_ps(relative.data() + 16 * r, q);
      }
      mask |= uint32_t(keep) << (16 * r);
    }
    return mask;
  }
#endif

  template<bool views>
  uint32_t distances(const Column *block, const float *x, float limit,
                     float best_absolute, float best_relative,
                     Column &sum, Column &absolute, Column &relative) const {
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512F__)
#ifdef RB_GRAPH_DISPATCH
    if (__builtin_cpu_supports("avx512f"))
#endif
      return distances512<views>(block, x, limit, best_absolute, best_relative, sum, absolute, relative);
#endif
    const int samples = d / Layout::blocks;
    Column part[Layout::blocks]{};
    for (int k = 0; k < Layout::blocks; ++k) {
      for (int j = k * samples; j < (k + 1) * samples; ++j) {
#pragma omp simd
        for (int b = 0; b < width; ++b)
          part[k][b] += contribution(x[j] - block[j][b], weights[j]);
      }
    }
    uint32_t mask = 0;
#pragma omp simd reduction(|:mask)
    for (int b = 0; b < width; ++b) {
      const float roots = part[Layout::all_root][b] + part[Layout::mapq_root][b];
      const float shares = part[Layout::all_share][b] + part[Layout::mapq_share][b];
      sum[b] = (roots + shares) / d;
      bool keep = sum[b] <= limit;
      if constexpr (views) {
        absolute[b] = roots / (d / 2);
        relative[b] = shares / (d / 2);
        // Retain ties in either view.
        keep &= (absolute[b] <= best_absolute) | (relative[b] <= best_relative);
      }
      if (keep) mask |= uint32_t(1) << b;
    }
    return mask;
  }

  int count, d;
  vector<Column> columns;
  vector<uint32_t> eligible;
  const vector<float> &weights;
};

using Edge = tuple<float, int, int>;

// The complete key (rank, left ID, right ID) is unique. Disjoint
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

// Partition the full sort by monotone score ranges. These are work
// buffers, not thresholds: every edge retains its exact score and IDs.
using EdgeRange = vector<vector<Edge>>;
vector<EdgeRange> merge_candidates(const vector<Bin> &bins, const vector<float> &weights,
                                   int threads, const Ranking &ranking) {
  const int n = bins.size();
  constexpr int width = DepthBlocks::width;
  DepthBlocks index(n, weights);
  for (int i = 0; i < n; ++i) index.set(i, bins[i].mean.data());

  const int blocks = (n + width - 1) / width;
  const int ranges = min(64, blocks);
  const int workers = omp_in_parallel() ? omp_get_num_threads() : threads;
  vector<EdgeRange> edges(ranges, EdgeRange(workers));
  rb_tasks::dynamic(blocks, threads, [&](int r) {
    const int worker = omp_get_thread_num();
    for (int k = r * width; k < n; k += width) {
      for (int i = r * width; i < min(n, (r + 1) * width); ++i) {
        const auto *x = bins[i].mean.data();
        if (!index.accepts(i)) continue;
        index.visit(x, k, max_distance, [&](int j, float d) {
          if (j <= i || !markers_disjoint(bins[i].markers, bins[j].markers)) return;
          const float p = ranking.pmh ? ranking.similarity(ranking.rows[i], j) : 1.f;
          const float score = ranking.score(p, d);
          if (!(score > ranking.minimum_score())) return;
          const float key = ranking.pmh ? 1.f - score : -score;
          const int range = min(ranges - 1, int(key * ranges));
          edges[range][worker].emplace_back(-score, i, j);
        });
      }
    }
  });
  return edges;
}

// A union never loses a marker or separates a component. Drop these
// permanent vetoes before sorting the next range. Centre distances and
// depth validity can change, so check them only at the actual join.
vector<Edge> ordered_candidates(EdgeRange &rows, const vector<Bin> &bins,
                                Labels &parent, int threads) {
  if (all_of(rows.begin(), rows.end(), [](const auto &row) { return row.empty(); })) return {};
  for (int i = 0; i < int(parent.size()); ++i) parent[i] = root_of(parent, i);
  rb_tasks::each(rows.size(), threads, [&](size_t r) {
    auto &row = rows[r];
    row.erase(remove_if(row.begin(), row.end(), [&](const Edge &edge) {
      const int a = parent[get<1>(edge)], b = parent[get<2>(edge)];
      return a == b || !markers_disjoint(bins[a].markers, bins[b].markers);
    }), row.end());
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
                       size_t minimum, int threads, vector<MarkerSet> &core_marks,
                       const Ranking &ranking = {}) {
  Labels parent(bins.size());
  iota(parent.begin(), parent.end(), 0);
  for (auto &range : merge_candidates(bins, weights, threads, ranking))
    for (auto [score, a, b] : ordered_candidates(range, bins, parent, threads))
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

struct UniqueBest {
  float best;
  int id = -1;
  void add(int b, float score) {
    if (score > best) {
      best = score;
      id = b;
    } else if (score == best) {
      id = -1;
    }
  }
};

// A shared positive PMH winner needs both distances below one. This can
// rule out a whole query before sketching, but never discards a competitor
// from the subsequent vote.
bool can_agree_on_depth(const DepthBlocks &centres, const float *x) {
  bool possible = false;
  for (int k = 0; k < centres.size() && !possible; k += DepthBlocks::width) {
    centres.visit<true>(x, k, numeric_limits<float>::infinity(), [&](int, float, float a, float q) {
      possible |= a < max_distance && q < max_distance;
    }, max_distance, max_distance);
  }
  return possible;
}

void recruit(const DepthFeatures &m, Labels &labels, const DepthBlocks &centres, int threads,
             const vector<MarkerSet> &marks, vector<MarkerSet> core_marks,
             const Ranking &ranking = {}) {
  if (centres.size() == 0) return;
  // Magnitude and share must independently choose the same unique core.
  // Both votes use the all-read and MAPQ-filtered channels.
  constexpr float infinity = numeric_limits<float>::infinity();
  vector<float> priority(labels.size(), infinity);
  vector<float> support(ranking.pmh ? labels.size() : 0);
  auto choose = [&](size_t i) {
    if (labels[i] >= 0) return;
    const auto *x = m.row(i);
    if (!depth_informative(x, m.d)) return;
    if (ranking.pmh && !can_agree_on_depth(centres, x)) return;
    UniqueBest absolute{ranking.minimum_score()}, relative{ranking.minimum_score()};
    float distance = infinity;
    float winner_similarity = 0.f;
    Pmh::Signature query;
    // A core outside the joint radius can still win or tie one view.
    // Skip PMH only if neither view can give a positive score.
    for (int k = 0; k < centres.size(); k += DepthBlocks::width) {
      centres.visit<true>(x, k, infinity, [&](int b, float joint, float a, float q) {
        if (ranking.pmh && !query.width) query = ranking.pmh->build({i});
        const float p = ranking.pmh ? ranking.similarity(query, b) : 1.f;
        absolute.add(b, ranking.score(p, a));
        relative.add(b, ranking.score(p, q));
        if (absolute.id == b) {
          distance = joint;
          winner_similarity = p;
        }
      }, ranking.pmh ? max_distance : -absolute.best,
         ranking.pmh ? max_distance : -relative.best);
    }
    // Apply the joint radius and marker veto only to the selected target.
    if (absolute.id >= 0 && absolute.id == relative.id &&
        compatible(distance, marks[i], core_marks[absolute.id])) {
      labels[i] = absolute.id;
      if (marks[i].any()) {
        priority[i] = distance;
        if (ranking.pmh) support[i] = ranking.score(winner_similarity, distance);
      }
    }
  };
  if (ranking.pmh) {
    // Length-sorted input concentrates sketch builds among the short
    // contigs. Hand out small batches to balance work without per-row dispatch.
    constexpr size_t batch = 16;
    rb_tasks::dynamic((labels.size() + batch - 1) / batch, threads, [&](size_t b) {
      const size_t end = min(labels.size(), (b + 1) * batch);
      for (size_t i = b * batch; i < end; ++i) choose(i);
    });
  } else {
    rb_tasks::each(labels.size(), threads, choose);
  }

  // Claim all groups together by joint support, then distance and contig ID.
  // With depth alone, descending support is already ascending distance.
  // A conflict leaves the contig unassigned. No second choice or refit.
  vector<size_t> ranked;
  for (size_t i = 0; i < priority.size(); ++i)
    if (isfinite(priority[i])) ranked.push_back(i);
  sort(ranked.begin(), ranked.end(), [&](size_t a, size_t b) {
    if (ranking.pmh && support[a] != support[b]) return support[a] > support[b];
    return tie(priority[a], a) < tie(priority[b], b);
  });
  for (size_t i : ranked) {
    auto &occupied = core_marks[labels[i]];
    if (markers_disjoint(occupied, marks[i]))
      occupied |= marks[i];
    else
      labels[i] = -1;
  }
}
} // namespace

Labels refine_partition(const DepthFeatures &m, FisherBins groups, size_t minimum, int threads,
                        const vector<MarkerSet> &marks, uint64_t seed, const Pmh *pmh) {
  Labels labels(m.lengths.size(), -1);
  if (groups.empty()) return labels;
  if (m.d <= 0 || m.d % Layout::blocks || m.x.size() != m.lengths.size() * size_t(m.d))
    throw invalid_argument("invalid dual-depth matrix dimensions");
  if (marks.size() != labels.size()) throw runtime_error("missing contig marker sets");

  // Estimate the common metric on Fisher parents exactly once. Only new
  // children need new centres, marker sets and (for small sample counts) PMH.
  vector<Bin> bins(groups.size());
  rb_tasks::dynamic(groups.size(), threads, [&](size_t b) {
    bins[b] = summarize(m, groups[b], marks);
  });
  const auto weights = dispersion_weights(m, groups, bins);
  split_groups(m, groups, bins, marks, weights, minimum, threads, seed);
  rb_tasks::each(groups.size(), threads, [&](size_t b) {
    for (size_t i : groups[b]) labels[i] = int32_t(b);
  });

  Ranking ranking{pmh, {}};
  ranking.build(groups, threads);
  FisherBins().swap(groups);
  vector<MarkerSet> core_marks;
  const auto centres = merge_bins(std::move(bins), weights, labels, minimum, threads, core_marks, ranking);
  if (pmh) {
    // The initial order is fixed during merging. Re-pool only the frozen cores.
    FisherBins cores(centres.size());
    for (size_t i = 0; i < labels.size(); ++i)
      if (labels[i] >= 0) cores[labels[i]].push_back(i);
    ranking.build(cores, threads);
  }
  recruit(m, labels, centres, threads, marks, std::move(core_marks), ranking);
  return labels;
}
} // namespace rb_marker
