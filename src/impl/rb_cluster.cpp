// RabbitBin module: rb_cluster.cpp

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
};

static LpaCsr build_lpa_csr(Graph &g,
                            const std::vector<StoredDistance> &edge_weight) {
  const size_t n = g.getNodeCount();
  LpaCsr csr;
  csr.offsets.resize(n + 1, 0);
  for (size_t v = 0; v < n; ++v)
    csr.offsets[v + 1] = csr.offsets[v] + g.incs[v].size();
  csr.arcs.resize(csr.offsets[n]);

  rb_tasks::each(n, numThreads, [&](size_t v) {
    size_t out = csr.offsets[v];
    const std::vector<GraphEdgeId> &inc = g.incs[v];
    for (size_t j = 0; j < inc.size(); ++j) {
      const size_t edge = inc[j];
      csr.arcs[out++] = LpaArc{(uint32_t)g.getOtherNode(edge, v),
                               edge_weight[edge]};
    }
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

static void propagate_fisher_in_order(const LpaCsr &csr, std::vector<size_t> &labels,
                                      const std::vector<size_t> &order) {
  const size_t n = labels.size();
  // Orient every edge along the original sweep order. Only earlier neighbours
  // have a nonzero level when we visit v. No two vertices at one level are
  // adjacent, and each vertex sees the same neighbour labels as in serial.
  std::vector<GraphNodeId> level(n, 0);
  size_t max_level = 0;
  for (size_t v : order) {
    if (csr.offsets[v] == csr.offsets[v + 1]) continue;
    GraphNodeId predecessor = 0;
    for (size_t e = csr.offsets[v]; e < csr.offsets[v + 1]; ++e)
      predecessor = std::max(predecessor, level[csr.arcs[e].neighbor]);
    level[v] = predecessor + 1;
    max_level = std::max<size_t>(max_level, level[v]);
  }

  std::vector<size_t> offsets(max_level + 2, 0);
  for (GraphNodeId k : level)
    if (k != 0) ++offsets[size_t(k) + 1];
  std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
  std::vector<GraphNodeId> vertices(offsets.back());
  std::vector<size_t> cursor = offsets;
  for (size_t v = 0; v < n; ++v)
    if (level[v] != 0) vertices[cursor[level[v]]++] = v;

  std::vector<FisherScores> scores(omp_get_num_threads());
  std::vector<std::atomic<unsigned char>> active(n);
  for (auto &flag : active) flag.store(1, std::memory_order_relaxed);
  std::vector<unsigned char> frozen(n, 0);
  const auto initial = labels;
  // The serial cycle guard remembers the initial label and every assignment.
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
    const GraphNodeId next = scratch.winner(first, last, labels, previous);
    if (next == previous) return;

    labels[v] = next;
    ++changed;
    auto &history = other_departed[v];
    if (next == initial[v] || next == first_departed[v] ||
        std::find(history.begin(), history.end(), next) != history.end()) {
      frozen[v] = 1;
    }
    if (previous != initial[v]) {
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

  // All resolutions share one team. Synchronise only the tasks
  // for the current level of this resolution. A task owns its local count
  // and uses the executing worker's scratch, never a nested parallel team.
  const size_t parallel_cutoff = std::max<size_t>(256, vertices.size() / 150);
  size_t changed = vertices.size();
  while (changed) {
    if (changed < parallel_cutoff) {
      changed = 0;
      auto &scratch = scores[omp_get_thread_num()];
      for (GraphNodeId v : vertices) update(v, scratch, changed);
      continue;
    }
    std::atomic<size_t> moved{0};
    constexpr size_t chunk = 256;
    for (size_t k = 1; k <= max_level; ++k) {
      const size_t last = offsets[k + 1];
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
    changed = moved.load(std::memory_order_relaxed);
  }
}

static void rb_ordered_lpa(std::vector<size_t> &membership,
                           const std::vector<size_t> &node_order, const LpaCsr &lpa_csr) {
  const size_t no_of_nodes = membership.size();
  if (no_of_nodes >= 25000 && numThreads > 1) {
    rb_tasks::run(numThreads, [&] { propagate_fisher_in_order(lpa_csr, membership, node_order); });
    return;
  }
  // Reusable dense per-cluster accumulators (cluster IDs ∈ [0, no_of_nodes)).
  // Replaces the per-node unordered_map<cluster,(score,count)> — no hashing and
  // no per-node allocation.  Only the `touched` clusters are reset each node.
  std::vector<double>  nscore(no_of_nodes, 0.0);
  std::vector<int32_t> ncount(no_of_nodes, 0);
  std::vector<size_t>  touched;
  touched.reserve(256);

  // Active-set acceleration: a node's best cluster can only change when one of
  // its neighbours changed label since the node was last processed; otherwise
  // reprocessing it is a no-op (kPrev == best → no state change).  We therefore
  // process only "active" nodes and re-activate a node's neighbours whenever it
  // changes.  This is bit-identical to scanning every node each round (skipped
  // nodes are provably no-ops) but avoids the wasted scans once most nodes have
  // stabilised — which dominates the later rounds.
  std::vector<char> active(no_of_nodes, 1);
  // The common case is one or two moves. Keep the exact label history in
  // one arena, with a per-node head, instead of allocating a hash set per
  // changed vertex. A repeated assignment freezes a vertex permanently.
  constexpr size_t unseen = std::numeric_limits<size_t>::max();
  constexpr size_t locked = unseen - 1;
  struct Visit { size_t label, previous; };
  std::vector<size_t> head(no_of_nodes, unseen);
  std::vector<Visit> visits;
  visits.reserve(no_of_nodes);

  while (true) {
    size_t changed = 0;

    /* In the prescribed order, loop over the vertices and reassign labels */
    for (size_t i = 0; i < node_order.size();
         i++) { // we reconsider all nodes regardless of its previous status,
                // but is it better?
      size_t v1 = node_order[i];
      if (!active[v1]) continue;   // unchanged neighbourhood → guaranteed no-op
      active[v1] = 0;              // consume; re-activated if a neighbour changes

      // Accumulate summed log-p-value and neighbour count per neighbouring
      // cluster into the reusable dense arrays (only `touched` ones are live).
      touched.clear();
      const LpaArc *arc = lpa_csr.arcs.data() + lpa_csr.offsets[v1];
      const LpaArc *end = lpa_csr.arcs.data() + lpa_csr.offsets[v1 + 1];
      for (; arc != end; ++arc) {
        size_t k = membership[arc->neighbor];
        if (ncount[k] == 0) touched.push_back(k);
        nscore[k] += arc->weight;
        ncount[k]++;
      }

      if (!touched.empty()) {
        // Use the Fisher score. If the current label is tied for
        // best within LPA_SCORE_EPS, retain it and avoid a meaningless update.
        const size_t current_k = membership[v1];
        bool current_is_candidate = false;
        double current_val = -std::numeric_limits<double>::infinity();
        double best_val = -std::numeric_limits<double>::infinity();
        size_t best_k = touched[0];
        for (size_t k : touched) {
          double val = lpa_combine((int)ncount[k], nscore[k]);
          if (k == current_k) {
            current_is_candidate = true;
            current_val = val;
          }
          if (val > best_val) { best_val = val; best_k = k; }
          nscore[k] = 0.0; ncount[k] = 0;   // reset for the next node
        }
        if (current_is_candidate &&
            current_val >= best_val - LPA_SCORE_EPS)
          best_k = current_k;

        size_t kPrev = membership[v1];
        if (kPrev != best_k && head[v1] != locked) {
          membership[v1] = best_k;
          ++changed;

          // v1 changed → its neighbours must reconsider (re-activate them).
          const LpaArc *arc = lpa_csr.arcs.data() + lpa_csr.offsets[v1];
          const LpaArc *end = lpa_csr.arcs.data() + lpa_csr.offsets[v1 + 1];
          for (; arc != end; ++arc) active[arc->neighbor] = 1;

          // Label retention removes score ties, but strict Fisher preferences
          // can still form a cycle. Record every assigned label and freeze only
          // a node that actually returns to one, guaranteeing that a later full
          // sweep can reach changed == 0 without a patience heuristic.
          size_t &last = head[v1];
          if (last == unseen) {
            visits.push_back({kPrev, unseen});
            last = visits.size() - 1;
          }
          size_t pos = last;
          while (pos != unseen && visits[pos].label != best_k) pos = visits[pos].previous;
          if (pos != unseen) {
            last = locked;
          } else {
            visits.push_back({best_k, last});
            last = visits.size() - 1;
          }
        }
      }
    }
    if (changed == 0) break;
  }
}

int cluster_by_propagation(Graph &g, std::vector<size_t> &membership,
                      std::vector<size_t> &node_order) {
  size_t no_of_nodes = g.getNodeCount();
  size_t no_of_edges = g.getEdgeCount();

  if (no_of_nodes == 0 || no_of_edges == 0) {
    cerr << "There were " << no_of_nodes << " nodes and " << no_of_edges
         << " edges -- skipping cluster_by_propagation" << endl;
    return 0;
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
  rb_ordered_lpa(membership, node_order, build_lpa_csr(g, logsscr));
  return 0;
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
      double val = chi2_2dof_cdf((int)ncount[k], -2.0 * nscore[k]);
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

StoredDistance get_element(Matrix const &m, int i, int j) { return m(i, j); }
