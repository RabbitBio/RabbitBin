// RabbitBin module: rb_cluster.cpp
#include "../marker/pipeline.h"
#include <array>
#include <atomic>
#include <numeric>

// Closed-form CDF of a chi-squared distribution with 2·m degrees of freedom,
// evaluated at x (here m = neighbour count, x = -2·Σlog(1-sim)).  For integer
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

// Fisher-style support from the sum of log(1 - weight) over a label.
static inline double lpa_combine(int m, double acc) {
  return chi2_2dof_cdf(m, -2.0 * acc);
}

// Retain the current label when its score is tied with the best candidate up
// to floating-point noise.  Besides making ties deterministic, this prevents
// score-equivalent labels from generating spurious updates and lets the main
// propagation loop stop on a full sweep with zero actual label changes.
static constexpr double LPA_SCORE_EPS = 1e-12;

// Count and fill disjoint slots in parallel. The slot assignment depends
// on scheduling, so restore input edge order before any Fisher reductions.
// Mutual PMH edges arrive in (source, target) order. Only extra assembly
// links require a second ordering by neighbour.
static size_t build_incidence(Graph &g, bool has_assembly_links) {
  constexpr StoredDistance max_weight = 1.f - 1e-6f;  // keep log(1-w) finite
  g.requireCompactEdgeIds();
  const size_t n = g.getNodeCount(), edges = g.getEdgeCount();
  g.incs.resize(n);
  std::vector<std::atomic<GraphEdgeId>> cursor(n);
  for (auto &c : cursor) c.store(0, std::memory_order_relaxed);
  size_t connected = 0;
#pragma omp parallel num_threads(numThreads) reduction(+:connected)
  {
#pragma omp for schedule(static)
    for (size_t e = 0; e < edges; ++e) {
      if (!(g.edgeScore[e] > 0)) continue;
      g.edgeScore[e] = std::min(max_weight, g.edgeScore[e]);
      cursor[g.from[e]].fetch_add(1, std::memory_order_relaxed);
      cursor[g.to[e]].fetch_add(1, std::memory_order_relaxed);
    }
#pragma omp for schedule(static)
    for (size_t v = 0; v < n; ++v) {
      const auto degree = cursor[v].load(std::memory_order_relaxed);
      connected += degree != 0;
      g.incs[v].resize(degree);
      cursor[v].store(0, std::memory_order_relaxed);
    }
#pragma omp for schedule(static)
    for (size_t e = 0; e < edges; ++e) {
      if (!(g.edgeScore[e] > 0)) continue;
      for (auto v : {g.from[e], g.to[e]}) {
        const auto slot = cursor[v].fetch_add(1, std::memory_order_relaxed);
        g.incs[v][slot] = GraphEdgeId(e);
      }
    }
#pragma omp for schedule(static)
    for (size_t v = 0; v < n; ++v) {
      auto &inc = g.incs[v];
      std::sort(inc.begin(), inc.end());
      if (has_assembly_links)
        std::sort(inc.begin(), inc.end(), [&](size_t a, size_t b) {
          return g.getOtherNode(a, v) < g.getOtherNode(b, v);
        });
    }
  }
  return connected;
}

// Store vertices in seeded sweep order so level construction and serial
// sweeps stream through the CSR. The neighbour list *within* each row
// keeps its original order for the Fisher sum and first-maximum tie break.
struct LpaArc {
  uint32_t neighbor;
  StoredDistance weight;
};
static_assert(sizeof(LpaArc) == 8, "LPA CSR arc must stay compact");

struct LpaCsr {
  std::vector<size_t> offsets;
  std::vector<LpaArc> arcs;
};

static LpaCsr build_lpa_csr(const Graph &g, const std::vector<StoredDistance> &edge_weight,
                            const std::vector<size_t> &order) {
  const size_t n = order.size();
  std::vector<GraphNodeId> position(n);
  LpaCsr csr;
  csr.offsets.resize(n + 1, 0);
  for (size_t i = 0; i < n; ++i) {
    position[order[i]] = GraphNodeId(i);
    csr.offsets[i + 1] = csr.offsets[i] + g.incs[order[i]].size();
  }
  csr.arcs.resize(csr.offsets[n]);
  rb_tasks::each(n, numThreads, [&](size_t i) {
    const auto v = order[i];
    size_t out = csr.offsets[i];
    for (auto edge : g.incs[v])
      csr.arcs[out++] = {position[g.getOtherNode(edge, v)], edge_weight[edge]};
  });
  return csr;
}

// One worker only needs an accumulator for each distinct neighbouring label.
// Keep the first-encounter order used to break ties in the serial sweep.
struct alignas(64) FisherScores {
  struct Slot {
    GraphNodeId label = UINT32_MAX;
    int count = 0;
    double log_sum = 0.0;
  };
  std::vector<Slot> slots;
  std::vector<size_t> touched;
  unsigned hash_shift = 0;

  GraphNodeId winner(const LpaArc *first, const LpaArc *last,
                     const std::vector<size_t> &labels, GraphNodeId current) {
    const size_t degree = last - first;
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
    for (auto arc = first; arc != last; ++arc) {
      const GraphNodeId label = labels[arc->neighbor];
      size_t i = (uint64_t(label) * UINT64_C(11400714819323198485)) >> hash_shift;
      while (slots[i].label != UINT32_MAX && slots[i].label != label)
        i = (i + 1) & (slots.size() - 1);
      Slot &slot = slots[i];
      if (slot.label == UINT32_MAX) {
        slot.label = label;
        touched.push_back(i);
      }
      slot.log_sum += arc->weight;
      ++slot.count;
    }

    GraphNodeId best = current;
    double best_value = -std::numeric_limits<double>::infinity();
    double current_value = -std::numeric_limits<double>::infinity();
    for (size_t i : touched) {
      Slot &slot = slots[i];
      const double value = lpa_combine(slot.count, slot.log_sum);
      if (slot.label == current) current_value = value;
      if (value > best_value) {
        best_value = value;
        best = slot.label;
      }
      slot = Slot{};
    }
    touched.clear();
    return current_value >= best_value - LPA_SCORE_EPS ? current : best;
  }
};

// Orient dependencies by the seeded sweep order, without changing the graph.
// Neighbours depend on each other's labels. Non-neighbours carrying a common
// marker can compete for a label or release that marker for a later move.
static void fisher_levels(const LpaCsr &csr, const std::vector<rb_marker::MarkerSet> &marks,
                          std::vector<size_t> &offsets, std::vector<GraphNodeId> &vertices) {
  std::vector<GraphNodeId> level(marks.size(), 0);
  std::array<GraphNodeId, rb_marker::MarkerSet{}.size()> last{};
  size_t max_level = 0;
  for (size_t v = 0; v < level.size(); ++v) {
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
                                      const std::vector<rb_marker::MarkerSet> &marks) {
  const size_t n = labels.size();
  // Each vertex starts in its own label. The veto preserves at most one
  // owner per marker in a label, so removing a vertex can clear its bits.
  auto occupied = marks;
  std::vector<size_t> offsets;
  std::vector<GraphNodeId> vertices;
  size_t workers = 1;
  if (numThreads > 1) {
    fisher_levels(csr, marks, offsets, vertices);
    // Size the team to the available parallelism. A short level should
    // not pay a full-team barrier for a handful of vertices.
    constexpr size_t per_line = alignof(FisherScores) / sizeof(GraphNodeId);
    const size_t mean_width = vertices.size() / std::max<size_t>(1, offsets.size() - 2);
    workers = std::min(numThreads, 1 + mean_width / per_line);
  }

  std::vector<FisherScores> scores(workers);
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
    if (!active[v].load(std::memory_order_relaxed) || frozen[v]) return;
    active[v].store(0, std::memory_order_relaxed);
    const auto *first = csr.arcs.data() + csr.offsets[v];
    const auto *last = csr.arcs.data() + csr.offsets[v + 1];
    const GraphNodeId previous = labels[v];
    const GraphNodeId next = scratch.winner(first, last, labels, previous);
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
    if (workers == 1 || changed < parallel_cutoff) {
      changed = 0;
      for (size_t v = 0; v < n; ++v) update(v, scores[0], changed);
      continue;
    }
    // An implicit barrier after each level makes all earlier label
    // updates visible. No task queue or shared change counter is needed.
    size_t moved = 0;
#pragma omp parallel num_threads(workers) reduction(+:moved)
    {
      auto &scratch = scores[omp_get_thread_num()];
      for (size_t k = 1; k + 1 < offsets.size(); ++k) {
#pragma omp for schedule(static)
        for (size_t i = offsets[k]; i < offsets[k + 1]; ++i)
          update(vertices[i], scratch, moved);
      }
    }
    changed = moved;
  }
}

static void cluster_by_propagation(Graph &g, std::vector<size_t> &membership,
                                   const std::vector<size_t> &node_order,
                                   const std::vector<rb_marker::MarkerSet> &marks) {
  size_t no_of_nodes = g.getNodeCount();
  size_t no_of_edges = g.getEdgeCount();

  if (marks.size() < no_of_nodes || node_order.size() != no_of_nodes)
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
  const auto csr = build_lpa_csr(g, logsscr, node_order);
  std::vector<rb_marker::MarkerSet> ordered_marks(no_of_nodes);
  for (size_t i = 0; i < no_of_nodes; ++i) ordered_marks[i] = marks[node_order[i]];
  propagate_fisher_in_order(csr, membership, ordered_marks);

  // Both the row and its assigned label are sweep positions at this point.
  std::vector<size_t> original(no_of_nodes);
  for (size_t i = 0; i < no_of_nodes; ++i)
    original[node_order[i]] = node_order[membership[i]];
  membership.swap(original);
}

// ── Per-node assignment confidence + soft (second-choice) assignment ─────────
// Feature #8: after label propagation converges, quantify how strongly each
// node belongs to its assigned bin.  For node v we combine the per-neighbour-
// cluster Fisher p-values (exactly as the propagation step does) and report:
//   confidence[v]   = chi2cdf(assigned cluster) − chi2cdf(best OTHER cluster),
//                     clamped to [0,1].  1.0 = unambiguous; ~0 = borderline.
//   second_choice[v]= the competing cluster id (best alternative bin).
//   second_score[v] = that competitor's chi2cdf score.
// This is the soft / uncertainty information almost no binner exposes, computed
// in a single O(|E|) pass over the converged graph (negligible cost).  Nodes
// with no positive-weight edge get confidence 0 and second_choice = SIZE_MAX.
void compute_node_confidence(Graph &g,
                             const std::vector<size_t> &membership,
                             std::vector<float> &confidence,
                             std::vector<size_t> &second_choice,
                             std::vector<float> &second_score) {
  const size_t nnodes = g.getNodeCount();
  const size_t nedges = g.getEdgeCount();
  confidence.assign(nnodes, 0.0f);
  second_choice.assign(nnodes, SIZE_MAX);
  second_score.assign(nnodes, 0.0f);
  if (nnodes == 0 || nedges == 0) return;

  std::vector<StoredDistance> logsscr(nedges);
  for (size_t e = 0; e < nedges; ++e)
    logsscr[e] = (StoredDistance)LOG(1. - g.edgeScore[e]);

  std::vector<double>  nscore(nnodes, 0.0);
  std::vector<int32_t> ncount(nnodes, 0);
  std::vector<size_t>  touched;
  touched.reserve(256);

  for (size_t v1 = 0; v1 < nnodes; ++v1) {
    std::vector<GraphEdgeId> &ineis = g.incs[v1];
    if (ineis.empty() || membership[v1] >= nnodes) continue;
    touched.clear();
    for (size_t j = 0; j < ineis.size(); ++j) {
      size_t edgeID = ineis[j];
      size_t k = membership[g.getOtherNode(edgeID, v1)];
      if (k >= nnodes) continue;  // unassigned neighbour
      if (ncount[k] == 0) touched.push_back(k);
      nscore[k] += logsscr[edgeID];
      ncount[k]++;
    }
    const size_t kAssigned = membership[v1];
    double assigned_val = 0.0;
    double best_other = -std::numeric_limits<double>::infinity();
    size_t best_other_k = SIZE_MAX;
    for (size_t k : touched) {
      const double val = lpa_combine(ncount[k], nscore[k]);
      if (k == kAssigned) {
        assigned_val = val;
      } else if (val > best_other) {
        best_other = val; best_other_k = k;
      }
      nscore[k] = 0.0; ncount[k] = 0;   // reset for next node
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
