// Compact, atomically published labels use the exact same row order as this
// invocation's raw-measurement export. IDs follow native output traversal.
static std::vector<int32_t> rb_partition(const BinMap &bins, size_t minimum) {
  std::vector<int32_t> labels(nobs + nobs1, -1);
  int32_t label = 0;
  for (const auto &bin : bins) {
    size_t bp = 0;
    for (size_t c : bin.second)
      bp += c < nobs ? seq_lens[c] : small_seq_lens[c - nobs];
    if (bp < minimum)
      continue;
    for (size_t c : bin.second)
      labels[c] = label;
    ++label;
  }
  return labels;
}

static void rb_candidate_labels(const std::string &path, const BinMap &bins, size_t minimum) {
  auto labels = rb_partition(bins, minimum);
  const std::string temporary = path + ".tmp";
  FILE *f = fopen(temporary.c_str(), "wb");
  if (!f)
    throw std::runtime_error("cannot create candidate labels: " + path);
  const bool failed = fwrite(labels.data(), sizeof(int32_t), labels.size(), f) != labels.size();
  if (fclose(f) || failed || rename(temporary.c_str(), path.c_str()))
    throw std::runtime_error("failed writing candidate labels: " + path);
}

using RbCandidateJobs = std::array<std::future<BinMap>, 3>;

static bool rb_can_parallelize_candidates() {
  // Each extra cutoff is at least as strict as the native one. Preserve
  // the independent rebuild for custom graph modes and diagnostic runs.
  return numThreads >= 12 && min_edge_weight <= .8 && g_edge_power == 1. &&
         !getenv("RABBIT_CLUSTER") && !getenv("RABBIT_LPA_LEGACY") &&
         !getenv("RABBIT_PAR_LPA") && !getenv("RB_SPLIT_AUDIT") &&
         !getenv("RB_LPA_TRACE") && !getenv("RB_LPA_CSR_PROF") && !g_lpa_prof;
}

// Build only the compact arcs for this resolution, from the native graph's
// sorted surviving edges. Compare before rounding, and square before casting
// for power2. The topology and raw weights are read-only throughout all jobs.
static BinMap rb_candidate_sweep(const Graph &g, const std::vector<size_t> &order,
                                 const std::vector<double> &weights, int config,
                                 size_t workers) {
  const double cutoff = config == 0 ? .8 : config == 1 ? .9 : min_edge_weight;
  LpaCsr csr;
  csr.offsets.resize(nobs + 1);
  std::vector<StoredDistance> scores(weights.size());
#pragma omp parallel for schedule(static) num_threads(workers)
  for (size_t e = 0; e < weights.size(); ++e) {
    const double w = weights[e];
    if (!(w >= cutoff)) continue;
    const StoredDistance score = std::min(StoredDistance(config == 2 ? w * w : w), 1.f - 1e-6f);
    scores[e] = g_lpa_raw_w ? score : StoredDistance(LOG(1. - score));
  }
#pragma omp parallel for schedule(static) num_threads(workers)
  for (size_t v = 0; v < nobs; ++v) {
    size_t count = 0;
    for (GraphEdgeId e : g.incs[v]) count += scores[e] != 0;
    csr.offsets[v + 1] = count;
  }
  std::partial_sum(csr.offsets.begin(), csr.offsets.end(), csr.offsets.begin());
  csr.arcs.resize(csr.offsets.back());
#pragma omp parallel for schedule(static) num_threads(workers)
  for (size_t v = 0; v < nobs; ++v) {
    size_t out = csr.offsets[v];
    for (GraphEdgeId e : g.incs[v])
      if (scores[e] != 0)
        csr.arcs[out++] = {g.getOtherNode(e, v), scores[e]};
  }
  std::vector<StoredDistance>().swap(scores);
  std::vector<size_t> labels(nobs);
  std::iota(labels.begin(), labels.end(), 0);
  rb_ordered_lpa(g, labels, order, true, csr, {});
  BinMap bins;
  for (size_t v = 0; v < nobs; ++v)
    if (csr.offsets[v] != csr.offsets[v + 1]) bins[labels[v]].push_back(v);
  return bins;
}

static void rb_launch_candidates(RbCandidateJobs &jobs, const Graph &g,
                                 const std::vector<size_t> &order,
                                 const std::vector<double> &weights) {
  const size_t workers = std::min(size_t(10), numThreads / 6);
  for (int config = 0; config < 3; ++config) {
    jobs[config] = std::async(std::launch::async, [&, config, workers] {
      BinMap bins = rb_candidate_sweep(g, order, weights, config, workers);
      if (!g_no_singleton_rescue) promote_singleton_bins(bins);
      abundance_guided_split_current(bins, nullptr, min_bin_bp, g_split_sil, workers);
      return bins;
    });
  }
}

// Reuse this invocation's features and candidate topology. No prior partition,
// marker result or reference genome label is consumed by this interface.
static void rb_export_candidates(Graph &g, const BinMap &raw, bool has_depth,
                                 const std::string &directory, RbRecruitProfiles &profiles, RbSplitChoices &choices,
                                 const std::function<void(const char *, std::vector<int32_t>)> &sink,
                                 RbCandidateJobs &jobs) {
  const auto saved_min = min_bin_bp;
  const auto saved_edge = min_edge_weight;
  const auto saved_power = g_edge_power;
  const auto saved_sil = g_split_sil;
  const auto saved_threads = numThreads;
  const auto saved_omp = omp_get_max_threads();
  const bool concurrent = jobs[0].valid();
  numThreads = std::min(size_t(16), concurrent ? saved_threads / 4 : saved_threads);
  omp_set_num_threads((int)numThreads);
  auto emit = [&](const char *name, const BinMap &bins, size_t minimum = min_bin_bp) {
    if (sink) sink(name, rb_partition(bins, minimum));
    else rb_candidate_labels(directory + "/" + name + ".labels.i32", bins, minimum);
  };
  auto split = [&](BinMap bins, size_t minimum, double threshold, RbSplitChoices *memo) {
    if (!g_no_singleton_rescue) promote_singleton_bins(bins, minimum);
    abundance_guided_split_current(bins, memo, minimum, threshold);
    return bins;
  };
  auto finish = [&](BinMap bins, const char *name, const char *core = nullptr) {
    if (core) emit(core, bins);
    recruit_unbinned_to_cores(bins, min_bin_bp, &profiles);
    emit(name, bins);
  };
  auto split50 = std::async(concurrent ? std::launch::async : std::launch::deferred,
                            [&] { return split(raw, saved_min, .5, &choices); });
  // Only the merge handoff includes groups below the output floor.
  emit("split", split(raw, 1, saved_sil, nullptr), 1);
  rb_phase("  candidates: split");
  finish(split50.get(), "native_split50");
  rb_phase("  candidates: split50");
  if (concurrent) {
    // Publish in the same order as the serial path. Recruitment scratch
    // and the model input queue are touched only by the caller.
    finish(jobs[0].get(), "native_edge80", "native_edge80_core");
    finish(jobs[1].get(), "native_edge90", "native_edge90_core");
    finish(jobs[2].get(), "native_power2");
    rb_phase("  candidates: resolutions");
    numThreads = saved_threads;
    omp_set_num_threads(saved_omp);
    return;
  }
  std::vector<size_t> order(nobs);
  std::iota(order.begin(), order.end(), 0);
  std::shuffle(order.begin(), order.end(), std::default_random_engine(seed));
  // All resolutions use this invocation's same immutable topology. Sort its
  // full adjacency once; each resolution only filters it by the new weights.
  // Keep edges rejected at the starting cutoff because another cutoff may be
  // lower. This does not assume any particular dataset or starting threshold.
  std::vector<std::vector<GraphEdgeId>> canonical(nobs);
  for (size_t e = 0; e < g.getEdgeCount(); ++e) {
    canonical[g.from[e]].push_back((GraphEdgeId)e);
    canonical[g.to[e]].push_back((GraphEdgeId)e);
  }
#pragma omp parallel for schedule(dynamic, 256)
  for (size_t v = 0; v < nobs; ++v) {
    auto &inc = canonical[v];
    std::sort(inc.begin(), inc.end(),
              [&](size_t a, size_t b) { return g.getOtherNode(a, v) < g.getOtherNode(b, v); });
  }
  // Retain unrounded weights only after the original conservative bound lets
  // an edge through. Each configuration still applies its own bound, cutoff,
  // power and float conversion. A later, lower cutoff computes missing edges.
  std::vector<double> raw_weights(has_depth ? g.getEdgeCount() : 0);
  std::vector<uint8_t> weight_ready(has_depth ? g.getEdgeCount() : 0, 0);
  for (int config = 0; config < 3; ++config) {
    min_edge_weight = config == 0 ? .8 : config == 1 ? .9 : saved_edge;
    g_edge_power = config == 2 ? 2. : 1.;
    if (has_depth)
      prepare_coverage_edge_scoring();
#pragma omp parallel for schedule(static)
    for (size_t e = 0; e < g.getEdgeCount(); ++e) {
      if (has_depth) {
        if (num_depth_samples > 0 && wjac_total_bound_rejects(g.from[e], g.to[e])) {
          g.edgeScore[e] = 0.f;
          continue;
        }
        if (!weight_ready[e]) {
          raw_weights[e] = depth_graph_raw_weight(g.from[e], g.to[e], g.sComp[e]);
          weight_ready[e] = 1;
        }
        double w = raw_weights[e];
        if (num_depth_samples > 0 && (!std::isfinite(w) || w < (double)min_edge_weight))
          w = 0.;
        if (g_edge_power != 1. && w > 0.)
          w = std::pow(w, g_edge_power);
        g.edgeScore[e] = (StoredDistance)w;
      } else
        g.edgeScore[e] = g.sComp[e] < min_edge_weight ? 0.f : g.sComp[e];
      if (g.edgeScore[e] > 1.f - 1e-6f)
        g.edgeScore[e] = 1.f - 1e-6f;
    }
    // Edges retain their canonical topology; rebuilding incidence removes only
    // those rejected by this cutoff. Neighbour order matches a separate run.
#pragma omp parallel for schedule(dynamic, 256)
    for (size_t v = 0; v < nobs; ++v) {
      auto &inc = g.incs[v];
      inc.clear();
      for (GraphEdgeId e : canonical[v])
        if (g.edgeScore[e] > 0)
          inc.push_back(e);
    }
    std::vector<size_t> labels;
    cluster_by_propagation(g, labels, order);
    BinMap bins;
    for (size_t i = 0; i < nobs; ++i)
      if (!g.incs[i].empty() && labels[i] != std::numeric_limits<size_t>::max())
        bins[labels[i]].push_back(i);
    finish(split(std::move(bins), saved_min, saved_sil, nullptr),
           config == 0   ? "native_edge80"
           : config == 1 ? "native_edge90"
                         : "native_power2",
           config == 0   ? "native_edge80_core"
           : config == 1 ? "native_edge90_core"
                         : nullptr);
  }
  min_edge_weight = saved_edge;
  g_edge_power = saved_power;
  numThreads = saved_threads;
  omp_set_num_threads(saved_omp);
}

// A small handoff of measurements, without graph/rank arrays or saved labels.
// Atomic rename lets the caller start representation work during native tails.
static void rb_export_model_features(const std::string &path) {
  if (!num_depth_samples || g_large_means.size() != nobs * num_depth_samples)
    throw std::runtime_error("raw depth measurements unavailable for model export");
  const std::string temporary = path + ".tmp";
  FILE *f = fopen(temporary.c_str(), "wb");
  if (!f)
    throw std::runtime_error("cannot create model measurements: " + path);
  fwrite("RBMODEL1", 1, 8, f);
  for (uint64_t value :
       {uint64_t(nobs), uint64_t(nobs1), uint64_t(num_depth_samples), uint64_t(g_coverage_samples)})
    rbc_wr_pod(f, value);
  rbc_wr_strvec(f, contig_names);
  rbc_wr_strvec(f, small_contig_names);
  rbc_wr_vec(f, seq_lens);
  rbc_wr_vec(f, small_seq_lens);
  rbc_wr_vec(f, g_large_means);
  rbc_wr_mat(f, small_depth_matrix);
  const bool failed = ferror(f);
  if (fclose(f) || failed || rename(temporary.c_str(), path.c_str()))
    throw std::runtime_error("failed exporting model measurements: " + path);
}
