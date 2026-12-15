// Included only by the integration test driver, after the graph helpers.
#pragma once

// Edge regression tests inspect weights before the LPA clamp.
static void dump_coverage_edge_scores(const Graph &g) {
  if (num_depth_samples == 0) return;
  const char *path = rb_getenv("RB_PAIR_DUMP");
  if (!path || !*path) return;
  FILE *f = fopen(path, "w");
  if (!f) {
    cerr << "[Warn] RB_PAIR_DUMP: cannot open " << path << "\n";
    return;
  }
  fprintf(f, "name_i\tname_j\tsComp\tdterm\tok\trho\tJcov\tweight\tAmean\n");
  for (size_t e = 0; e < g.from.size(); ++e) {
    if (edge_is_gfa(g.sComp[e])) continue;
    const size_t i = g.from[e], j = g.to[e];
    if (i >= contig_names.size() || j >= contig_names.size()) continue;
    bool ok = true;
    const double undefined = std::numeric_limits<double>::quiet_NaN();
    const double d = depth_edge_term(i, j, ok);
    fprintf(f, "%s\t%s\t%.9g\t%.9g\t%d\t%.9g\t%.9g\t%.9g\t%.9g\n",
            contig_names[i].c_str(), contig_names[j].c_str(),
            (double)g.sComp[e], d, ok ? 1 : 0,
            low_sample_coverage() ? undefined : depth_corr_fast(i, j),
            cal_depth_wjac(i, j), (double)g.edgeScore[e],
            low_sample_coverage() ? cal_depth_mean_ratio(i, j) : undefined);
  }
  fclose(f);
  verbose_message("RB_PAIR_DUMP: wrote %zu candidate pairs to %s\n",
                  g.from.size(), path);
}

// Compare the depth matrix before FASTA label normalization.
static void dump_depth_matrix(const DepthMatrixOut &cols) {
  const char *path = rb_getenv("RABBIT_FUSE_DUMP_DEPTH");
  if (!path) return;
  std::ofstream f(path);
  f.precision(9);
  for (size_t i = 0; i < cols.names.size(); ++i) {
    f << cols.names[i] << '\t' << cols.lens[i];
    const float *row = cols.row(i);
    for (size_t j = 0; j < cols.num_samples; ++j)
      f << '\t' << row[j];
    f << '\n';
  }
  if (!f) throw std::runtime_error("cannot write test depth matrix");
}
