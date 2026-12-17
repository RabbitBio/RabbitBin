// Marker profiles are installed next to the executable. Never search the
// input directory or start an interpreter based on a user-supplied path.
static std::string rb_marker_reference() {
  namespace fs = boost::filesystem;
  fs::path home =
      fs::canonical("/proc/self/exe").parent_path().parent_path() / "share/rabbitbin/marker";
  if (const char *path = std::getenv("RABBITBIN_MARKER_HOME"))
    home = fs::absolute(path);
  if (!fs::is_regular_file(home / "markers.gz") || !fs::is_regular_file(home / "marker.py"))
    throw std::runtime_error("missing marker files in " + home.string() +
                             ". Reinstall the RabbitBin marker data");
  return home.string();
}

static std::string rb_marker_cache(const po::variables_map &options) {
  if (options.count("no-marker-cache"))
    return {};
  if (options.count("marker-cache-dir"))
    return options.at("marker-cache-dir").as<std::string>();
  if (const char *dir = std::getenv("XDG_CACHE_HOME"))
    if (*dir)
      return std::string(dir) + "/rabbitbin/markers";
  if (const char *dir = std::getenv("HOME"))
    if (*dir)
      return std::string(dir) + "/.cache/rabbitbin/markers";
  return {};
}

static rb_marker::Inputs rb_marker_inputs() {
  rb_marker::Inputs in;
  in.samples = g_coverage_samples;
  if (!in.samples || in.samples * 2 != num_depth_samples ||
      depth_matrix.size1() != nobs || depth_matrix.size2() != size_t(num_depth_samples) ||
      small_depth_matrix.size1() != nobs1 || small_depth_matrix.size2() != size_t(num_depth_samples) ||
      contig_names.size() != nobs || small_contig_names.size() != nobs1 ||
      seq_lens.size() != nobs || small_seq_lens.size() != nobs1)
    throw std::runtime_error("raw marker inputs unavailable");
  in.factors.reserve(in.samples);
  for (size_t j = 0; j < in.samples; ++j) {
    double sum = 0.;
    for (size_t i = 0; i < nobs; ++i) sum += depth_matrix(i, j);
    const double mean = sum / nobs;
    in.factors.push_back(mean > 1e-12 ? std::sqrt(1. / mean) : 0.);
  }
  in.names = {contig_names.data(), small_contig_names.data(), nobs, nobs1};
  in.large = &depth_matrix(0, 0);
  in.small = nobs1 ? &small_depth_matrix(0, 0) : nullptr;
  in.lengths.reserve(nobs + nobs1);
  in.lengths.insert(in.lengths.end(), seq_lens.begin(), seq_lens.end());
  in.lengths.insert(in.lengths.end(), small_seq_lens.begin(), small_seq_lens.end());
  return in;
}

// Map traversal order breaks equal-distance ties. Propagation already emits
// each bin's rows in input order, so transfer the lists intact.
static rb_marker::FisherBins rb_take_fisher_bins(BinMap &bins) {
  rb_marker::FisherBins groups;
  groups.reserve(bins.size());
  for (auto &bin : bins)
    if (!bin.second.empty()) groups.push_back(std::move(bin.second));
  bins.clear();
  return groups;
}

static void rb_assign_bins(BinMap &bins, const std::vector<int32_t> &labels) {
  for (size_t i = 0; i < labels.size(); ++i) {
    const int32_t label = labels[i];
    if (label == -1)
      continue;
    if (label < 0 || size_t(label) >= labels.size())
      throw std::runtime_error("invalid marker bin ID");
    bins[label].push_back(i);
  }
  for (size_t id = 0; id < bins.size(); ++id)
    if (!bins.count(int(id)))
      throw std::runtime_error("noncontiguous marker bin IDs");
}
