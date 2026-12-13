// Marker profiles are installed next to the executable. Never search the
// input directory or start an interpreter based on a user-supplied path.
#ifdef RABBITBIN_ENABLE_MARKER
static std::string rb_marker_incompatible(const po::variables_map &options) {
  if (!cache_load_file.empty())
    return "a graph cache has no fragment depths";
  if (fuse_bams.empty() || !depth_file.empty())
    return "sorted BAM input is required";
  if (min_bin_bp != 200000)
    return "the marker ensemble uses --min-bin-size 200000";
  if (g_strain_scan || !g_reference_file.empty())
    return "SNV/CRAM input is unsupported";
  for (const auto &bam : fuse_bams)
    if (bam.size() >= 5 && bam.compare(bam.size() - 5, 5, ".cram") == 0)
      return "CRAM input is unsupported";
  if (fuse_dual_depth <= 0 ||
      (getenv("RABBIT_DUAL_DEPTH") && atoi(getenv("RABBIT_DUAL_DEPTH")) <= 0) ||
      (getenv("RABBIT_DEPTH_B2") && atoi(getenv("RABBIT_DEPTH_B2")) == 0))
    return "dual-depth BAM scanning is required";
  if (getenv("RABBIT_REUSE_SWEEP") || getenv("RABBIT_SEED_ENSEMBLE") || rb_env_snn_on() ||
      rb_env_edge_cut_mode() != 0)
    return "an alternative graph mode is enabled";
  static const std::set<std::string> compatible{"marker",
                                                "marker-cache-dir",
                                                "no-marker-cache",
                                                "assembly",
                                                "fasta",
                                                "output",
                                                "threads",
                                                "seed",
                                                "bam",
                                                "bam-list",
                                                "min-bin-size",
                                                "sketch-m",
                                                "max-edges",
                                                "dual-depth",
                                                "min-contig-length",
                                                "verbose",
                                                "quiet",
                                                "bin-fasta",
                                                "no-bin-fasta",
                                                "no-sample-depths",
                                                "labels-only",
                                                "save-matrix",
                                                "unbinned",
                                                "bioboxes",
                                                "percent-identity",
                                                "min-contig-depth",
                                                "max-edge-bases",
                                                "long-read"};
  for (const auto &option : options)
    if (!option.second.defaulted() && !compatible.count(option.first))
      return "incompatible option --" + option.first;
  return {};
}

static std::string rb_marker_reference() {
  namespace fs = boost::filesystem;
  fs::path home =
      fs::canonical("/proc/self/exe").parent_path().parent_path() / "share/rabbitbin/marker";
  if (const char *path = std::getenv("RABBITBIN_MARKER_HOME"))
    home = fs::absolute(path);
  if (!fs::is_regular_file(home / "markers.gz") || !fs::is_regular_file(home / "marker.py"))
    throw std::runtime_error("missing marker files in " + home.string() +
                             ". Reinstall RabbitBin or use --no-marker");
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
  in.nlong = nobs;
  in.samples = g_coverage_samples;
  in.names.reserve(nobs + nobs1);
  in.names.insert(in.names.end(), contig_names.begin(), contig_names.end());
  in.names.insert(in.names.end(), small_contig_names.begin(), small_contig_names.end());
  in.lengths.reserve(nobs + nobs1);
  in.lengths.insert(in.lengths.end(), seq_lens.begin(), seq_lens.end());
  in.lengths.insert(in.lengths.end(), small_seq_lens.begin(), small_seq_lens.end());
  if (in.samples == 0 || in.samples * 2 != num_depth_samples ||
      g_large_means.size() != nobs * num_depth_samples || in.names.size() != nobs + nobs1)
    throw std::runtime_error("raw marker inputs unavailable");
  in.depth.resize((nobs + nobs1) * in.samples);
#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < nobs + nobs1; ++i)
    for (size_t j = 0; j < in.samples; ++j)
      in.depth[i * in.samples + j] =
          i < nobs ? g_large_means[i * num_depth_samples + j] : small_depth_matrix(i - nobs, j);
  return in;
}
#endif

static void rb_apply_marker_selection(BinMap &bins, const std::vector<int32_t> &labels) {
  bins.clear();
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

// One int32 per row of this invocation's measurement export, in native byte
// order. Reading from the parent pipe makes premature exit an EOF, and keeps
// the assembly, depths and optional FASTA sequences alive in this process.
static void rb_read_marker_selection(BinMap &bins) {
  std::vector<int32_t> labels(nobs + nobs1);
  if (!std::cin.read(reinterpret_cast<char *>(labels.data()), labels.size() * sizeof(int32_t)) ||
      std::cin.peek() != std::char_traits<char>::eof())
    throw std::runtime_error("invalid marker label count");
  rb_apply_marker_selection(bins, labels);
}
