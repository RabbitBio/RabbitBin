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
                                 const vector<Bin> &bins, int threads) {
  // Each non-singleton contributes one variance with its own n-1 divisor.
  // Compute them independently, then reduce in Fisher order to keep rounding.
  vector<size_t> parents;
  for (size_t b = 0; b < members.size(); ++b)
    if (members[b].size() > 1) parents.push_back(b);
  const size_t count = parents.size();
  vector<double> scatter(m.d), residual(count * m.d);
  rb_tasks::dynamic(count, threads, [&](size_t t) {
    const size_t b = parents[t];
    const auto &group = members[b];
    auto *sum = residual.data() + t * m.d;
    for (size_t i : group) {
      for (int j = 0; j < m.d; ++j) {
        const double delta = double(m.row(i)[j]) - bins[b].mean[j];
        sum[j] += delta * delta;
      }
    }
    for (int j = 0; j < m.d; ++j) sum[j] /= group.size() - 1;
  });
  for (size_t t = 0; t < count; ++t)
    for (int j = 0; j < m.d; ++j) scatter[j] += residual[t * m.d + j];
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

  // Schedule larger parents first, but flatten children in Fisher order.
  vector<size_t> order(trials.size());
  iota(order.begin(), order.end(), 0);
  sort(order.begin(), order.end(), [&](size_t a, size_t b) {
    return groups[trials[a].parent].size() > groups[trials[b].parent].size();
  });
  rb_tasks::dynamic(trials.size(), threads, [&](size_t i) {
    auto &trial = trials[order[i]];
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

// A search can request one view, the joint metric or all three scores.
enum class Measure { joint, absolute, relative, all };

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
  template<Measure mode = Measure::joint, class Visit>
  void visit(const float *x, int start, float limit, Visit candidate,
             float best_absolute = numeric_limits<float>::infinity(),
             float best_relative = numeric_limits<float>::infinity()) const {
    if (!eligible[start / width]) return;
    const auto *block = columns.data() + size_t(start / width) * d;
    Column sum, absolute, relative;
    uint32_t mask = distances<mode>(block, x, limit, best_absolute, best_relative,
                                    sum, absolute, relative);
    mask &= eligible[start / width];
    while (mask) {
      const int b = __builtin_ctz(mask);
      if (start + b < count) {
        if constexpr (mode == Measure::all) candidate(start + b, sum[b], absolute[b], relative[b]);
        else candidate(start + b, sum[b]);
      }
      mask &= mask - 1;
    }
  }

private:
  struct alignas(64) Column : array<float, width> {};

#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512F__)
  // Interleave independent sums while keeping the sample order of each one.
  template<Measure mode>
#ifdef RB_GRAPH_DISPATCH
  __attribute__((target("avx512f")))
#endif
  void accumulate512(const Column *block, const float *x, int begin, int end,
                     __m512 (&part)[Layout::blocks][2]) const {
    const int samples = d / Layout::blocks;
    constexpr bool single = mode == Measure::absolute || mode == Measure::relative;
    constexpr int first = mode == Measure::relative ? Layout::all_share : Layout::all_root;
    constexpr int stride = single ? 2 : 1;
    for (int j = begin; j < end; ++j) {
      for (int k = first; k < Layout::blocks; k += stride) {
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
  }

  template<Measure mode>
#ifdef RB_GRAPH_DISPATCH
  __attribute__((target("avx512f")))
#endif
  uint32_t distances512(const Column *block, const float *x, float limit,
                        float best_absolute, float best_relative,
                        Column &sum, Column &absolute, Column &relative) const {
    static_assert(width == 32);
    const int samples = d / Layout::blocks;
    constexpr bool single = mode == Measure::absolute || mode == Measure::relative;
    const auto divisor = _mm512_set1_ps(single ? d / 2 : d);
    __m512 part[Layout::blocks][2]{};
    // All contributions are nonnegative. A whole block can be skipped
    // only if every partial distance already strictly exceeds the limit.
    const int stop = mode == Measure::all ? 0 : samples / 3;
    if (stop) {
      accumulate512<mode>(block, x, 0, stop, part);
      __mmask16 possible = 0;
      for (int r = 0; r < 2; ++r) {
        const auto roots = _mm512_add_ps(part[Layout::all_root][r], part[Layout::mapq_root][r]);
        const auto shares = _mm512_add_ps(part[Layout::all_share][r], part[Layout::mapq_share][r]);
        const auto lower = _mm512_div_ps(_mm512_add_ps(roots, shares), divisor);
        possible |= _mm512_cmple_ps_mask(lower, _mm512_set1_ps(limit));
      }
      if (!possible) return 0;
    }
    accumulate512<mode>(block, x, stop, samples, part);
    uint32_t mask = 0;
    for (int r = 0; r < 2; ++r) {
      const auto roots = _mm512_add_ps(part[Layout::all_root][r], part[Layout::mapq_root][r]);
      const auto shares = _mm512_add_ps(part[Layout::all_share][r], part[Layout::mapq_share][r]);
      const auto distance = _mm512_div_ps(_mm512_add_ps(roots, shares), divisor);
      auto keep = _mm512_cmple_ps_mask(distance, _mm512_set1_ps(limit));
      _mm512_store_ps(sum.data() + 16 * r, distance);
      if constexpr (mode == Measure::all) {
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

  template<Measure mode>
  uint32_t distances(const Column *block, const float *x, float limit,
                     float best_absolute, float best_relative,
                     Column &sum, Column &absolute, Column &relative) const {
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512F__)
#ifdef RB_GRAPH_DISPATCH
    if (__builtin_cpu_supports("avx512f"))
#endif
      return distances512<mode>(block, x, limit, best_absolute, best_relative, sum, absolute, relative);
#endif
    const int samples = d / Layout::blocks;
    constexpr bool single = mode == Measure::absolute || mode == Measure::relative;
    constexpr int first = mode == Measure::relative ? Layout::all_share : Layout::all_root;
    constexpr int stride = single ? 2 : 1;
    Column part[Layout::blocks]{};
    for (int k = first; k < Layout::blocks; k += stride) {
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
      sum[b] = (roots + shares) / (single ? d / 2 : d);
      bool keep = sum[b] <= limit;
      if constexpr (mode == Measure::all) {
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

// Within a batch the high bits of the endpoint pair are shared, so each
// candidate needs just one float and a 32-bit offset. Reserve full batches
// only for dense runs. The encoded pair and score are both lossless.
struct EdgeBuffer {
  struct Item { float score; uint32_t offset; };
  struct Batch { uint64_t prefix; vector<Item> items; };
  vector<Batch> batches;

  static int id_bits(int n) {
    return numeric_limits<unsigned>::digits - __builtin_clz(unsigned(max(1, n - 1)));
  }

  void add(float score, int i, int j, int bits) {
    constexpr size_t capacity = 1024;
    const uint64_t pair = (uint64_t(i) << bits) | uint32_t(j);
    const uint64_t prefix = pair & ~uint64_t(UINT32_MAX);
    if (batches.empty() || batches.back().prefix != prefix) {
      batches.push_back({prefix, {}});
    } else if (batches.back().items.size() == capacity) {
      batches.push_back({prefix, {}});
      batches.back().items.reserve(capacity);
    }
    batches.back().items.push_back({score, uint32_t(pair)});
  }
};

// Monotone score ranges can be processed in sequence without changing
// the order of the full (score, left ID, right ID) sort.
using EdgeRange = vector<EdgeBuffer>;

vector<EdgeRange> merge_candidates(const vector<Bin> &bins, const vector<float> &weights,
                                   int threads, const Ranking &ranking) {
  const int n = bins.size();
  constexpr int width = DepthBlocks::width;
  DepthBlocks index(n, weights);
  for (int i = 0; i < n; ++i) index.set(i, bins[i].mean.data());

  const int bits = EdgeBuffer::id_bits(n);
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
          edges[range][worker].add(-score, i, j, bits);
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
  if (all_of(rows.begin(), rows.end(), [](const auto &row) { return row.batches.empty(); }))
    return {};
  for (int i = 0; i < int(parent.size()); ++i) parent[i] = root_of(parent, i);
  const int bits = EdgeBuffer::id_bits(bins.size());
  const uint32_t mask = (1u << bits) - 1;
  vector<vector<Edge>> keep(rows.size());
  rb_tasks::each(rows.size(), threads, [&](size_t r) {
    for (const auto &batch : rows[r].batches) {
      for (const auto &[score, offset] : batch.items) {
        const int i = int((batch.prefix | offset) >> bits), j = int(offset & mask);
        const int a = parent[i], b = parent[j];
        if (a != b && markers_disjoint(bins[a].markers, bins[b].markers))
          keep[r].emplace_back(score, i, j);
      }
    }
    rows[r].batches.clear();
  });
  size_t count = 0;
  for (const auto &row : keep) count += row.size();
  vector<Edge> edges;
  edges.reserve(count);
  for (const auto &row : keep) edges.insert(edges.end(), row.begin(), row.end());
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
    centres.visit<Measure::all>(x, k, numeric_limits<float>::infinity(), [&](int, float, float a, float q) {
      possible |= a < max_distance && q < max_distance;
    }, max_distance, max_distance);
  }
  return possible;
}

// A unique winner in the first view is the only possible shared winner.
// The other view can stop at the first tie or better competitor.
int depth_choice(const DepthBlocks &centres, const float *x, float &distance) {
  constexpr float infinity = numeric_limits<float>::infinity();
  constexpr int width = DepthBlocks::width;
  UniqueBest first{-infinity};
  for (int k = 0; k < centres.size(); k += width)
    centres.visit<Measure::absolute>(x, k, -first.best, [&](int b, float d) { first.add(b, -d); });
  if (first.id < 0) return -1;
  const int block = first.id / width * width;
  UniqueBest second{-infinity};
  centres.visit<Measure::all>(x, block, infinity, [&](int b, float joint, float, float q) {
    if (b == first.id) distance = joint;
    second.add(b, -q);
  });
  if (second.id != first.id || !(distance <= max_distance)) return -1;
  for (int k = 0; k < centres.size(); k += width) {
    if (k == block) continue;
    centres.visit<Measure::relative>(x, k, -second.best, [&](int b, float d) { second.add(b, -d); });
    if (second.id != first.id) return -1;
  }
  return first.id;
}

int pmh_choice(const DepthBlocks &centres, const float *x, size_t i, const Ranking &ranking,
               float &distance, float &winner_similarity) {
  constexpr float infinity = numeric_limits<float>::infinity();
  if (!can_agree_on_depth(centres, x)) return -1;
  UniqueBest absolute{ranking.minimum_score()}, relative{ranking.minimum_score()};
  Pmh::Signature query;
  // A core outside the joint radius can still win or tie one view.
  // Skip PMH only if neither view can give a positive score.
  for (int k = 0; k < centres.size(); k += DepthBlocks::width) {
    centres.visit<Measure::all>(x, k, infinity, [&](int b, float joint, float a, float q) {
      if (!query.width) query = ranking.pmh->build({i});
      const float p = ranking.similarity(query, b);
      absolute.add(b, ranking.score(p, a));
      relative.add(b, ranking.score(p, q));
      if (absolute.id == b) {
        distance = joint;
        winner_similarity = p;
      }
    }, max_distance, max_distance);
  }
  return absolute.id == relative.id ? absolute.id : -1;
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
    float distance = infinity, winner_similarity = 0.f;
    const int target = ranking.pmh ? pmh_choice(centres, x, i, ranking, distance, winner_similarity)
                                   : depth_choice(centres, x, distance);
    if (target >= 0 && compatible(distance, marks[i], core_marks[target])) {
      labels[i] = target;
      if (marks[i].any()) {
        priority[i] = distance;
        if (ranking.pmh) support[i] = ranking.score(winner_similarity, distance);
      }
    }
  };
  // Assigned contigs and PMH work are unevenly distributed in length order.
  // Schedule contiguous batches, with smaller ones for sketch comparisons.
  const size_t batch = ranking.pmh ? 16 : 128;
  rb_tasks::dynamic((labels.size() + batch - 1) / batch, threads, [&](size_t b) {
    const size_t end = min(labels.size(), (b + 1) * batch);
    for (size_t i = b * batch; i < end; ++i) choose(i);
  });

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
  const auto weights = dispersion_weights(m, groups, bins, threads);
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
