// Included only by the integration test driver, after the graph helpers.
#pragma once

// Edge regression tests inspect weights before the LPA clamp.
static void dump_coverage_edge_scores(const Graph &g, const float *rows,
                                      const std::vector<double> &factors) {
  if (num_depth_samples == 0) return;
  const char *path = rb_getenv("RB_PAIR_DUMP");
  if (!path || !*path) return;
  const double tau = rb_coverage::cutoff;
  if (rb_apply_depth_weight(std::nextafter(tau, 0.)) != 0.f ||
      rb_apply_depth_weight(tau) != StoredDistance(tau) ||
      rb_apply_depth_weight(std::nextafter(tau, 1.)) == 0.f)
    throw std::runtime_error("Fisher edge threshold must include equality at double precision");
  FILE *f = fopen(path, "w");
  if (!f) {
    cerr << "[Warn] RB_PAIR_DUMP: cannot open " << path << "\n";
    return;
  }
  fprintf(f, "name_i\tname_j\tsComp\tabsolute\trelative\traw\tweight\n");
  for (size_t e = 0; e < g.from.size(); ++e) {
    if (edge_is_gfa(g.sComp[e])) continue;
    const size_t i = g.from[e], j = g.to[e];
    if (i >= contig_names.size() || j >= contig_names.size()) continue;
    const float *x = rows + i * num_depth_samples, *y = rows + j * num_depth_samples;
    const auto sim = rb_coverage::compare(x, y, factors);
    fprintf(f, "%s\t%s\t%.9g\t%.9g\t%.9g\t%.9g\t%.9g\n",
            contig_names[i].c_str(), contig_names[j].c_str(), (double)g.sComp[e],
            sim.absolute, sim.relative, rb_coverage::edge_weight(x, y, factors),
            (double)g.edgeScore[e]);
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
