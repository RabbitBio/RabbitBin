// Compact, atomically published labels use the exact same row order as this
// invocation's raw-measurement export. IDs follow native output traversal.
static void rb_candidate_labels(const std::string &path, const BinMap &bins,
                                size_t minimum) {
  std::vector<int32_t> labels(nobs + nobs1, -1);
  int32_t label = 0;
  for (const auto &bin : bins) {
    size_t bp = 0;
    for (size_t c : bin.second) bp += c < nobs ? seq_lens[c] : small_seq_lens[c-nobs];
    if (bp < minimum) continue;
    for (size_t c : bin.second) labels[c] = label;
    ++label;
  }
  const std::string temporary = path + ".tmp";
  FILE *f = fopen(temporary.c_str(), "wb");
  if (!f) throw std::runtime_error("cannot create candidate labels: " + path);
  const bool failed = fwrite(labels.data(), sizeof(int32_t), labels.size(), f) != labels.size();
  if (fclose(f) || failed || rename(temporary.c_str(), path.c_str()))
    throw std::runtime_error("failed writing candidate labels: " + path);
}

// Reuse this invocation's features and candidate topology. No prior partition,
// marker result or reference genome label is consumed by this interface.
static void rb_export_candidates(Graph &g, const BinMap &raw, bool has_depth,
                                 const std::string &directory, RbRecruitProfiles &profiles) {
  const auto saved_min = min_bin_bp;
  const auto saved_edge = min_edge_weight;
  const auto saved_power = g_edge_power;
  const auto saved_sil = g_split_sil;
  const auto saved_threads = numThreads;
  const auto saved_omp = omp_get_max_threads();
  numThreads = std::min(decltype(numThreads)(16), saved_threads);
  omp_set_num_threads((int)numThreads);
  auto emit = [&](const char *name, const BinMap &bins) {
    rb_candidate_labels(directory + "/" + name + ".labels.i32", bins, min_bin_bp);
    std::string path = directory + "/" + name + ".members.tsv";
    const std::string temporary = path + ".tmp";
    std::ofstream out(temporary);
    if (!out) throw std::runtime_error("cannot create candidate output: " + path);
    out << "BinNum\tSequenceName\n";
    size_t label = 1;
    for (const auto &bin : bins) {
      size_t bp = 0;
      for (size_t c : bin.second)
        bp += c < nobs ? seq_lens[c] : small_seq_lens[c-nobs];
      if (bp < min_bin_bp) continue;
      for (size_t c : bin.second)
        out << label << '\t' << (c < nobs ? contig_names[c] : small_contig_names[c-nobs]) << '\n';
      ++label;
    }
    out.close();
    if (!out || rename(temporary.c_str(), path.c_str()))
      throw std::runtime_error("failed writing candidate output: " + path);
  };
  auto rescue = [&](BinMap &bins) { if (!g_no_singleton_rescue) promote_singleton_bins(bins); };
  min_bin_bp = 1;
  BinMap initial = raw;
  rescue(initial);
  emit("initial", initial);
  abundance_guided_split_current(initial);
  emit("split", initial);
  min_bin_bp = 200000;
  auto refine = [&](BinMap bins, const char *name, const char *core = nullptr) {
    rescue(bins);
    abundance_guided_split_current(bins);
    if (core) emit(core, bins);
    recruit_unbinned_to_cores(bins, min_bin_bp, &profiles);
    emit(name, bins);
  };
  g_split_sil = .5;
  refine(raw, "native_split50");
  g_split_sil = saved_sil;
  std::vector<size_t> order(nobs);
  std::iota(order.begin(), order.end(), 0);
  std::shuffle(order.begin(), order.end(), std::default_random_engine(seed));
  // All resolutions use this invocation's same immutable topology. Sort its
  // full adjacency once; each resolution only filters it by the new weights.
  // Keep edges rejected at the starting cutoff because another cutoff may be
  // lower. This does not assume any particular dataset or starting threshold.
  std::vector<std::vector<GraphEdgeId>> canonical(nobs);
  for (size_t e=0;e<g.getEdgeCount();++e) {
    canonical[g.from[e]].push_back((GraphEdgeId)e);
    canonical[g.to[e]].push_back((GraphEdgeId)e);
  }
#pragma omp parallel for schedule(dynamic, 256)
  for (size_t v=0;v<nobs;++v) {
    auto &inc=canonical[v];
    std::sort(inc.begin(),inc.end(),[&](size_t a,size_t b) {
      return g.getOtherNode(a,v)<g.getOtherNode(b,v);
    });
  }
  // Retain unrounded weights only after the original conservative bound lets
  // an edge through. Each configuration still applies its own bound, cutoff,
  // power and float conversion. A later, lower cutoff computes missing edges.
  std::vector<double> raw_weights(has_depth ? g.getEdgeCount() : 0);
  std::vector<uint8_t> weight_ready(has_depth ? g.getEdgeCount() : 0,0);
  for (int config = 0; config < 3; ++config) {
    min_edge_weight = config == 0 ? .8 : config == 1 ? .9 : saved_edge;
    g_edge_power = config == 2 ? 2. : 1.;
    if (has_depth) prepare_coverage_edge_scoring();
#pragma omp parallel for schedule(static)
    for (size_t e = 0; e < g.getEdgeCount(); ++e) {
      if (has_depth) {
        if (num_depth_samples>0 && wjac_total_bound_rejects(g.from[e],g.to[e])) {
          g.edgeScore[e]=0.f;
          continue;
        }
        if (!weight_ready[e]) {
          raw_weights[e]=depth_graph_raw_weight(g.from[e],g.to[e],g.sComp[e]);
          weight_ready[e]=1;
        }
        double w=raw_weights[e];
        if (num_depth_samples>0 && (!std::isfinite(w) || w<(double)min_edge_weight)) w=0.;
        if (g_edge_power!=1. && w>0.) w=std::pow(w,g_edge_power);
        g.edgeScore[e]=(StoredDistance)w;
      } else g.edgeScore[e]=g.sComp[e]<min_edge_weight ? 0.f : g.sComp[e];
      if (g.edgeScore[e] > 1.f - 1e-6f) g.edgeScore[e] = 1.f - 1e-6f;
    }
    // Edges retain their canonical topology; rebuilding incidence removes only
    // those rejected by this cutoff. Neighbour order matches a separate run.
#pragma omp parallel for schedule(dynamic, 256)
    for (size_t v = 0; v < nobs; ++v) {
      auto &inc = g.incs[v];
      inc.clear();
      for (GraphEdgeId e:canonical[v]) if (g.edgeScore[e]>0) inc.push_back(e);
    }
    std::vector<size_t> labels;
    cluster_by_propagation(g, labels, order);
    BinMap bins;
    for (size_t i = 0; i < nobs; ++i)
      if (!g.incs[i].empty() && labels[i] != std::numeric_limits<size_t>::max())
        bins[labels[i]].push_back(i);
    refine(std::move(bins), config == 0 ? "native_edge80" : config == 1 ? "native_edge90" : "native_power2",
           config == 0 ? "native_edge80_core" : config == 1 ? "native_edge90_core" : nullptr);
  }
  min_bin_bp = saved_min;
  min_edge_weight = saved_edge;
  g_edge_power = saved_power;
  g_split_sil = saved_sil;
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
  if (!f) throw std::runtime_error("cannot create model measurements: " + path);
  fwrite("RBMODEL1", 1, 8, f);
  for (uint64_t value : {uint64_t(nobs), uint64_t(nobs1), uint64_t(num_depth_samples), uint64_t(g_coverage_samples)})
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
