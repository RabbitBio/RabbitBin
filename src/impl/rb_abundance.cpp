// Depth correlations and bin output paths.
template <typename D>
double _cal_depth_corr(size_t r1, size_t r2, const Matrix &depth1,
                     const Matrix &depth2) {
  assert(num_depth_samples > 1);
  double sum_xsq = 0.0, sum_ysq = 0.0, sum_cross = 0.0;
  D ratio, delta_x, delta_y;
  double mean_x = 0.0, mean_y = 0.0;
  D r = 0.0;

  for (int i = 0; i < (int)num_depth_samples; ++i) {
    D m1 = depth1(r1, i);
    D m2 = depth2(r2, i);
    if (i == 0) { mean_x = m1; mean_y = m2; continue; }
    D i_plus1 = i + 1;
    ratio = i / i_plus1;
    delta_x = m1 - mean_x;
    delta_y = m2 - mean_y;
    sum_xsq   += delta_x * delta_x * ratio;
    sum_ysq   += delta_y * delta_y * ratio;
    sum_cross += delta_x * delta_y * ratio;
    mean_x += delta_x / i_plus1;
    mean_y += delta_y / i_plus1;
  }
  if (sum_xsq <= 0.0 || sum_ysq <= 0.0) return 0.0;
  r = sum_cross / (sqrt(sum_xsq) * sqrt(sum_ysq));
  if (!std::isfinite(r)) return 0.0;
  return r;
}

double cal_depth_corr(size_t r1, size_t r2, bool second_is_small) {
  return _cal_depth_corr<CALC_TYPE>(r1, r2,
                                  depth_matrix,
                                  second_is_small   ? small_depth_matrix     : depth_matrix);
}

void promote_singleton_bins(BinMap &cls, size_t minimum) {
  verbose_message("There are %d bins already\n", cls.size());
  std::unordered_set<size_t> large_unbinned;
  for (auto i = 0; i < (int)nobs; i++)
    if (seq_lens[i] >= minimum) large_unbinned.insert(i);
  for (auto it = cls.begin(); it != cls.end(); ++it) {
    for (auto it2 = cls[it->first].begin(); it2 != cls[it->first].end(); ++it2)
      if (*it2 < nobs && seq_lens[*it2] >= minimum)
        large_unbinned.erase(*it2);
  }
  if (verbose && large_unbinned.size() > 0)
    verbose_message("Rescued %d large contig(s) into singleton bin(s)\n",
                    large_unbinned.size());
  for (auto id : large_unbinned) {
    assert(cls.find(id) == cls.end());
    cls[id].push_back(id);
  }
}


static std::string rb_bins_info_path() {
  return outFile + ".bins.tsv";
}
static std::string rb_members_path() {
  return outFile + ".members.tsv";
}
static std::string rb_matrix_path() {
  return outFile + ".members.matrix.tsv";
}
static std::string rb_bin_output_path(size_t bin_id) {
  char buf[512];
  std::snprintf(buf, sizeof(buf), "%s_bin_%03zu%s", outFile.c_str(), bin_id, onlyLabel ? "" : ".fa");
  return buf;
}
static std::string rb_unbinned_path() {
  std::string p = outFile + ".unbinned";
  if (!onlyLabel) p += ".fa";
  return p;
}
