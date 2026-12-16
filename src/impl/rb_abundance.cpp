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
