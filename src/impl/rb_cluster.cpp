// RabbitBin module: rb_cluster.cpp
#include "../marker/pipeline.h"
#include "../phmap.h"
#include "rb_coverage.h"
#include <array>
#include <atomic>
#include <numeric>
#include <string_view>

// Closed-form CDF of a chi-squared distribution with 2·m degrees of freedom,
// evaluated at twice the log support from m neighbouring edges. For integer
// shape the regularized lower incomplete gamma reduces to a finite Poisson sum:
//   cdf(2m, x) = 1 − e^{−u}·Σ_{i=0}^{m−1} u^i/i!,   u = x/2.
// Accumulating the Poisson terms p_i = e^{−u}·u^i/i! (p_0=e^{−u}, p_i=p_{i-1}·u/i)
// keeps every term in [0,1] so there is no overflow for large u, and replaces
// boost's general incomplete-gamma evaluation (called tens of millions of times
// in label propagation) with a handful of multiplies.  Mathematically identical
// to boost::math::cdf(chi_squared(2m), x) up to floating-point ULPs.
static inline double chi2_2dof_sf(int m, double x) {   // upper tail Q
  const double u = 0.5 * x;
  double p = std::exp(-u);   // p_0
  double Q = p;
  for (int i = 1; i < m; ++i) { p *= u / (double)i; Q += p; }
  return Q;
}
static inline double chi2_2dof_cdf(int m, double x) {
  double v = 1.0 - chi2_2dof_sf(m, x);
  return v < 0.0 ? 0.0 : v;
}

// Fisher-style support from the label’s negative log evidence (acc = -X).
static inline double lpa_combine(int m, double acc) {
  return chi2_2dof_cdf(m, -2.0 * acc);
}

// Retain the current label when its score is tied with the best candidate up
// to floating-point noise.  Besides making ties deterministic, this prevents
// score-equivalent labels from generating spurious updates and lets the main
// propagation loop stop on a full sweep with zero actual label changes.
static constexpr double LPA_SCORE_EPS = 1e-12;

// A profile is shared only by complete MAPQ observations with exactly
// the same graph coordinates. The row views expire with the local map.
// Positive raw depths and the graph's canonical unit ranks have unique
// float encodings, including a positive zero for a centred tie.
static constexpr GraphNodeId unshared_profile = UINT32_MAX;

static std::vector<GraphNodeId> relative_profile_ids(const float *rows, const float *depth,
                                                     size_t n, size_t samples) {
  std::vector<GraphNodeId> ids(n, unshared_profile);
  phmap::flat_hash_map<std::string_view, GraphNodeId> first;
  for (size_t i = 0; i < n; ++i) {
    const size_t offset = (2 * i + 1) * samples;
    const float *u = depth + offset;
    if (std::find(u, u + samples, 0.f) != u + samples) continue;
    const std::string_view key(reinterpret_cast<const char *>(rows + offset),
                               samples * sizeof(float));
    const auto [it, inserted] = first.emplace(key, GraphNodeId(i));
    if (!inserted) {
      const auto representative = it->second;
      ids[representative] = ids[i] = representative;
    }
  }
  return ids;
}

// Canonical CSR view used by the label-propagation hot loop.  Graph::incs stores
// an edge id for every incidence, which makes each visit chase that id through
// from[]/to[] (plus a branch in getOtherNode) and then through logsscr[].  Flatten
// the already neighbour-sorted incidence lists once into an 8-byte, contiguous
// {neighbour, weight} stream.  Iterating each row in the same order preserves the
// exact floating-point accumulation and first-max tie-break of the legacy path.
struct LpaArc {
  uint32_t neighbor;
  StoredDistance weight;
};
static_assert(sizeof(LpaArc) == 8, "LPA CSR arc must stay compact");

struct LpaCsr {
  std::vector<size_t> offsets;
  std::vector<LpaArc> arcs;
  std::vector<unsigned char> can_repeat;
};

static LpaCsr build_lpa_csr(Graph &g, const std::vector<StoredDistance> &edge_weight,
                            const std::vector<GraphNodeId> &profiles) {
  const size_t n = g.getNodeCount();
  LpaCsr csr;
  csr.offsets.resize(n + 1, 0);
  for (size_t v = 0; v < n; ++v)
    csr.offsets[v + 1] = csr.offsets[v] + g.incs[v].size();
  csr.arcs.resize(csr.offsets[n]);
  csr.can_repeat.resize(n);

  rb_tasks::each(n, numThreads, [&](size_t v) {
    size_t out = csr.offsets[v], shared = 0;
    const std::vector<GraphEdgeId> &inc = g.incs[v];
    for (size_t j = 0; j < inc.size(); ++j) {
      const size_t edge = inc[j];
      const GraphNodeId u = g.getOtherNode(edge, v);
      csr.arcs[out++] = LpaArc{u, edge_weight[edge]};
      shared += profiles[u] != unshared_profile;
    }
    // With fewer than two potentially repeated profiles, every label
    // has the unadjusted Fisher score in every sweep.
    csr.can_repeat[v] = shared >= 2;
  });
  return csr;
}

// All k edges contribute their log support above the graph cutoff. Edges
// sharing a complete MAPQ profile within a label share one cutoff term.
// With r repeats the evidence is -sum(log(1-w)) + r*log(1-cutoff).
// Keep the original edge count for Fisher's degrees of freedom.
struct alignas(64) FisherScores {
  struct Slot {
    GraphNodeId label = UINT32_MAX;
    int count = 0;
    double log_sum = 0.;
    int repeats = 0;

    double score() const {
      static const double base = std::log1p(-rb_coverage::cutoff);
      return lpa_combine(count, log_sum - repeats * base);
    }
  };

  std::vector<Slot> slots;
  std::vector<size_t> touched;
  phmap::flat_hash_set<uint64_t> seen;
  unsigned hash_shift = 0;

  void begin(size_t degree) {
    seen.clear();
    for (size_t i : touched) slots[i] = Slot{};
    touched.clear();
    const size_t needed = 2 * degree + 1;
    if (slots.size() < needed) {
      size_t capacity = 8;
      hash_shift = 61;  // At capacity eight, use the top three hash bits.
      while (capacity < needed) {
        capacity *= 2;
        --hash_shift;
      }
      slots.assign(capacity, Slot{});
      touched.reserve(degree);
    }
  }

  void add(GraphNodeId label, GraphNodeId profile, StoredDistance log_weight) {
    size_t i = (uint64_t(label) * UINT64_C(11400714819323198485)) >> hash_shift;
    while (slots[i].label != UINT32_MAX && slots[i].label != label)
      i = (i + 1) & (slots.size() - 1);
    Slot &slot = slots[i];
    if (slot.label == UINT32_MAX) {
      slot.label = label;
      touched.push_back(i);
    }
    slot.log_sum += log_weight;
    ++slot.count;
    // Optional assembly links below the depth cutoff have no such term.
    static const StoredDistance boundary =
        StoredDistance(std::log(1. - StoredDistance(rb_coverage::cutoff)));
    if (profile != unshared_profile && log_weight <= boundary) {
      const uint64_t key = (uint64_t(label) << 32) | profile;
      if (!seen.insert(key).second) ++slot.repeats;
    }
  }

  GraphNodeId winner(const LpaArc *first, const LpaArc *last,
                     const std::vector<size_t> &labels, GraphNodeId current,
                     const std::vector<GraphNodeId> &profiles, bool can_repeat = true) {
    begin(last - first);
    for (auto arc = first; arc != last; ++arc) {
      const auto profile = can_repeat ? profiles[arc->neighbor] : unshared_profile;
      add(labels[arc->neighbor], profile, arc->weight);
    }

    GraphNodeId best = current;
    double best_value = -std::numeric_limits<double>::infinity();
    double current_value = -std::numeric_limits<double>::infinity();
    for (size_t i : touched) {
      const Slot &slot = slots[i];
      const double value = slot.score();
      if (slot.label == current) current_value = value;
      if (value > best_value) {
        best_value = value;
        best = slot.label;
      }
    }
    return current_value >= best_value - LPA_SCORE_EPS ? current : best;
  }
};

// Orient dependencies by the seeded sweep order, without changing the graph.
// Neighbours depend on each other's labels. Non-neighbours carrying a common
// marker can compete for a label or release that marker for a later move.
static void fisher_levels(const LpaCsr &csr, const std::vector<size_t> &order,
                          const std::vector<rb_marker::MarkerSet> &marks,
                          std::vector<size_t> &offsets, std::vector<GraphNodeId> &vertices) {
  std::vector<GraphNodeId> level(order.size(), 0);
  std::array<GraphNodeId, rb_marker::MarkerSet{}.size()> last{};
  size_t max_level = 0;
  for (size_t v : order) {
    if (csr.offsets[v] == csr.offsets[v + 1]) continue;
    GraphNodeId predecessor = 0;
    for (size_t e = csr.offsets[v]; e < csr.offsets[v + 1]; ++e)
      predecessor = std::max(predecessor, level[csr.arcs[e].neighbor]);
    const auto &mask = marks[v];
    if (mask.any()) {
      for (size_t j = 0; j < last.size(); ++j)
        if (mask[j]) predecessor = std::max(predecessor, last[j]);
      for (size_t j = 0; j < last.size(); ++j)
        if (mask[j]) last[j] = predecessor + 1;
    }
    level[v] = predecessor + 1;
    max_level = std::max<size_t>(max_level, level[v]);
  }

  offsets.assign(max_level + 2, 0);
  for (GraphNodeId k : level)
    if (k != 0) ++offsets[size_t(k) + 1];
  std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
  vertices.resize(offsets.back());
  auto cursor = offsets;
  for (size_t v = 0; v < level.size(); ++v)
    if (level[v] != 0) vertices[cursor[level[v]]++] = v;
}

static void propagate_fisher_in_order(const LpaCsr &csr, std::vector<size_t> &labels,
                                      const std::vector<size_t> &order,
                                      const std::vector<rb_marker::MarkerSet> &marks,
                                      const std::vector<GraphNodeId> &profiles) {
  const size_t n = labels.size();
  // Each vertex starts in its own label. The veto preserves at most one
  // owner per marker in a label, so removing a vertex can clear its bits.
  std::vector<rb_marker::MarkerSet> occupied(marks.begin(), marks.begin() + n);
  std::vector<size_t> offsets;
  std::vector<GraphNodeId> vertices;
  if (omp_get_num_threads() > 1) fisher_levels(csr, order, marks, offsets, vertices);

  std::vector<FisherScores> scores(omp_get_num_threads());
  std::vector<std::atomic<unsigned char>> active(n);
  for (size_t v = 0; v < n; ++v)
    active[v].store(csr.offsets[v] != csr.offsets[v + 1], std::memory_order_relaxed);
  std::vector<unsigned char> frozen(n, 0);
  // The cycle guard remembers the initial label and every assignment.
  // Store the first departed non-initial label inline to avoid an allocation
  // for vertices which change only once or twice.
  std::vector<GraphNodeId> first_departed(n, UINT32_MAX);
  std::vector<std::vector<GraphNodeId>> other_departed(n);
  auto update = [&](GraphNodeId v, FisherScores &scratch, size_t &changed) {
    if (frozen[v] || !active[v].load(std::memory_order_relaxed)) return;
    active[v].store(0, std::memory_order_relaxed);
    const auto *first = csr.arcs.data() + csr.offsets[v];
    const auto *last = csr.arcs.data() + csr.offsets[v + 1];
    const GraphNodeId previous = labels[v];
    const GraphNodeId next = scratch.winner(first, last, labels, previous, profiles, csr.can_repeat[v]);
    if (next == previous) return;

    const auto &mask = marks[v];
    if (mask.any()) {
      // Vertices at this level carry disjoint groups, but their updates
      // can still write different bits of the same machine word.
      bool allowed;
#pragma omp critical(rb_fisher_markers)
      {
        allowed = rb_marker::markers_disjoint(occupied[next], mask);
        if (allowed) {
          occupied[previous] &= ~mask;
          occupied[next] |= mask;
        }
      }
      if (!allowed) {
        // A non-neighbour may release a blocking group. Retry on the
        // next sweep without recording a visit or trying another label.
        active[v].store(1, std::memory_order_relaxed);
        return;
      }
    }
    labels[v] = next;
    ++changed;
    auto &history = other_departed[v];
    if (next == v || next == first_departed[v] ||
        std::find(history.begin(), history.end(), next) != history.end()) {
      frozen[v] = 1;
    }
    if (previous != v) {
      if (first_departed[v] == UINT32_MAX)
        first_departed[v] = previous;
      else
        history.push_back(previous);
    }
    // Independent vertices can wake the same neighbour. The level barriers
    // publish label writes, so relaxed atomic stores suffice for the flags.
    for (auto arc = first; arc != last; ++arc)
      active[arc->neighbor].store(1, std::memory_order_relaxed);
  };

  // Small tails can run directly in sweep order on the calling worker.
  const size_t parallel_cutoff = std::max<size_t>(256, vertices.size() / 150);
  size_t changed = n;
  while (changed) {
    if (vertices.empty() || changed < parallel_cutoff) {
      changed = 0;
      auto &scratch = scores[omp_get_thread_num()];
      for (size_t v : order) update(v, scratch, changed);
      continue;
    }
    std::atomic<size_t> moved{0};
    size_t serial = 0;
    constexpr size_t chunk = 256;
    for (size_t k = 1; k + 1 < offsets.size(); ++k) {
      const size_t last = offsets[k + 1];
      // A single task cannot exploit the team. Execute that level
      // inline after the preceding taskgroup has finished.
      if (last - offsets[k] <= chunk) {
        auto &scratch = scores[omp_get_thread_num()];
        for (size_t i = offsets[k]; i < last; ++i) update(vertices[i], scratch, serial);
        continue;
      }
#pragma omp taskgroup
      {
        for (size_t start = offsets[k]; start < last; start += chunk) {
          const size_t stop = std::min(last, start + chunk);
#pragma omp task firstprivate(start, stop) shared(scores, vertices, update, moved)
          {
            size_t local = 0;
            auto &scratch = scores[omp_get_thread_num()];
            for (size_t i = start; i < stop; ++i) update(vertices[i], scratch, local);
            if (local) moved.fetch_add(local, std::memory_order_relaxed);
          }
        }
      }
    }
    changed = serial + moved.load(std::memory_order_relaxed);
  }
}

static void cluster_by_propagation(Graph &g, std::vector<size_t> &membership,
                                   const std::vector<size_t> &node_order,
                                   const std::vector<rb_marker::MarkerSet> &marks,
                                   const std::vector<GraphNodeId> &profiles) {
  size_t no_of_nodes = g.getNodeCount();
  size_t no_of_edges = g.getEdgeCount();

  if (marks.size() < no_of_nodes || profiles.size() != no_of_nodes ||
      node_order.size() != no_of_nodes)
    throw std::runtime_error("incomplete Fisher inputs");
  membership.resize(no_of_nodes);
  std::iota(membership.begin(), membership.end(), 0);
  if (no_of_nodes == 0 || no_of_edges == 0) {
    cerr << "There were " << no_of_nodes << " nodes and " << no_of_edges
         << " edges -- skipping cluster_by_propagation" << endl;
    return;
  }

  if (g.edgeScore.size() != no_of_edges) {
    cerr << "edgeScore != no_of_edges" << endl;
    exit(1);
  }

  // Compute the Fisher log-weight once per edge before building the CSR.
  std::vector<StoredDistance> logsscr(no_of_edges);
  std::atomic<bool> negative{false};
  rb_tasks::each(no_of_edges, numThreads, [&](size_t e) {
    if (g.edgeScore[e] < 0) negative.store(true, std::memory_order_relaxed);
    logsscr[e] = (StoredDistance)LOG(1. - g.edgeScore[e]);
  });
  if (negative.load(std::memory_order_relaxed)) {
    cerr << "edgeScore must be non-negative" << endl;
    exit(1);
  }
  const auto csr = build_lpa_csr(g, logsscr, profiles);
  rb_tasks::run(numThreads, [&] {
    propagate_fisher_in_order(csr, membership, node_order, marks, profiles);
  });
}

// Optional confidence is the nonnegative margin over the best other
// final label, using the same profile-aware votes as propagation.
void compute_node_confidence(Graph &g,
                             const std::vector<size_t> &membership,
                             const std::vector<GraphNodeId> &profiles,
                             std::vector<float> &confidence,
                             std::vector<size_t> &second_choice,
                             std::vector<float> &second_score) {
  const size_t nnodes = g.getNodeCount();
  const size_t nedges = g.getEdgeCount();
  confidence.assign(nnodes, 0.0f);
  second_choice.assign(nnodes, SIZE_MAX);
  second_score.assign(nnodes, 0.0f);
  if (nnodes == 0 || nedges == 0) return;
  if (profiles.size() != nnodes || membership.size() != nnodes)
    throw std::runtime_error("incomplete confidence inputs");

  std::vector<StoredDistance> logsscr(nedges);
  for (size_t e = 0; e < nedges; ++e)
    logsscr[e] = (StoredDistance)LOG(1. - g.edgeScore[e]);

  FisherScores votes;
  for (size_t v1 = 0; v1 < nnodes; ++v1) {
    const auto &edges = g.incs[v1];
    if (edges.empty() || membership[v1] >= nnodes) continue;
    votes.begin(edges.size());
    for (GraphEdgeId e : edges) {
      const GraphNodeId v = g.getOtherNode(e, v1);
      if (membership[v] < nnodes)
        votes.add(membership[v], profiles[v], logsscr[e]);
    }

    const size_t kAssigned = membership[v1];
    double assigned_val = 0.0;
    double best_other = -std::numeric_limits<double>::infinity();
    size_t best_other_k = SIZE_MAX;
    for (size_t i : votes.touched) {
      const auto &slot = votes.slots[i];
      const size_t k = slot.label;
      const double val = slot.score();
      if (k == kAssigned) {
        assigned_val = val;
      } else if (val > best_other) {
        best_other = val; best_other_k = k;
      }
    }
    double bo = (best_other_k == SIZE_MAX) ? 0.0 : best_other;
    double margin = assigned_val - bo;
    if (margin < 0.0) margin = 0.0;
    if (margin > 1.0) margin = 1.0;
    confidence[v1]   = (float)margin;
    second_choice[v1] = best_other_k;
    second_score[v1]  = (best_other_k == SIZE_MAX) ? 0.0f : (float)best_other;
  }
}
