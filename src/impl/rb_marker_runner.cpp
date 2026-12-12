// Optional marker runner. Only explicit --marker calls need Python or profiles.
// Use argv directly, never a shell command constructed from user paths.
#ifdef RABBITBIN_FUSE
static int rb_launch_marker(const po::variables_map &options) {
  namespace fs = boost::filesystem;
  if (fuse_bams.empty() || !depth_file.empty())
    throw std::runtime_error("--marker requires sorted BAM input via --bam or --bam-list");
  if (min_bin_bp != 200000)
    throw std::runtime_error("--marker uses a fixed --min-bin-size of 200000 bp");
  if (options.count("no-marker-cache") && options.count("marker-cache-dir"))
    throw std::runtime_error("choose either --no-marker-cache or --marker-cache-dir");

  // Only use a runner installed with this executable or explicitly configured
  // by the user. Never search the input directory for executable scripts.
  const fs::path exe = fs::canonical("/proc/self/exe");
  const fs::path prefix = exe.parent_path().parent_path();
  fs::path home = prefix / "share/rabbitbin/marker";
  if (const char *path = std::getenv("RABBITBIN_MARKER_HOME"))
    home = fs::absolute(path);
  else if (!fs::is_regular_file(home / "run_pipeline.py"))
    home = prefix.parent_path() / "scripts/marker";
  if (!fs::is_regular_file(home / "run_pipeline.py") ||
      !fs::is_regular_file(home / "bin/marker_seed"))
    throw std::runtime_error("build scripts/marker first (see scripts/marker/README.md), "
                             "or set RABBITBIN_MARKER_HOME to the built marker directory");

  const fs::path python = home / "venv/bin/python";
  std::vector<std::string> args{
      fs::exists(python) ? python.string() : "python3", (home / "run_pipeline.py").string(),
      "--rabbitbin", exe.string(), "--assembly", fs::absolute(inFile).string(),
      "--bin-prefix", fs::absolute(outFile).string(),
      "--seed", std::to_string(options.at("seed").defaulted() ? 42 : seed),
      "--sketch-m", std::to_string(sketch_size), "--max-edges", std::to_string(maxEdges),
      "--dual-depth", std::to_string(fuse_dual_depth),
      "--min-contig-length", std::to_string(options.at("min-contig-length").defaulted()
                                                ? 1000 : fuse_min_contig_len)};
  if (numThreads) {
    args.push_back("--threads");
    args.push_back(std::to_string(numThreads));
  }
  // Boost has already expanded --bam-list and positional BAMs, in order.
  for (const auto &bam : fuse_bams) {
    args.push_back("--input-bam");
    args.push_back(fs::absolute(bam).string());
  }
  if (options.count("marker-cache-dir")) {
    args.push_back("--marker-cache-dir");
    args.push_back(fs::absolute(options.at("marker-cache-dir").as<std::string>()).string());
  }
  if (options.count("no-marker-cache")) args.push_back("--no-marker-cache");

  // The ensemble exports a fixed set of candidates. Reject incompatible
  // experimental modes explicitly instead of silently discarding options.
  static const std::set<std::string> handled{
      "marker", "marker-cache-dir", "no-marker-cache", "assembly", "fasta", "output",
      "threads", "seed", "bam", "bam-list", "min-bin-size", "sketch-m", "max-edges",
      "dual-depth", "min-contig-length"};
  static const std::set<std::string> forwarded{
      "verbose", "bin-fasta", "no-bin-fasta", "no-sample-depths", "labels-only",
      "save-matrix", "unbinned", "bioboxes"};
  args.push_back("--bin-options");
  for (const auto &option : options) {
    if (option.second.defaulted() || handled.count(option.first)) continue;
    if (!forwarded.count(option.first))
      throw std::runtime_error("--marker does not support --" + option.first);
    args.push_back("--" + option.first);
  }
  std::vector<char *> argv;
  for (auto &arg : args) argv.push_back(&arg[0]);
  argv.push_back(nullptr);
  execvp(argv[0], argv.data());
  throw std::runtime_error("cannot start marker runner with " + args.front());
}
#endif

// One int32 per row of this invocation's measurement export, in native byte
// order. Reading from the parent pipe makes premature exit an EOF, and keeps
// the assembly, depths and optional FASTA sequences alive in this process.
static void rb_read_marker_selection(BinMap &bins) {
  std::vector<int32_t> labels(nobs + nobs1);
  if (!std::cin.read(reinterpret_cast<char *>(labels.data()), labels.size() * sizeof(int32_t)) ||
      std::cin.peek() != std::char_traits<char>::eof())
    throw std::runtime_error("invalid marker label count");
  bins.clear();
  for (size_t i = 0; i < labels.size(); ++i) {
    const int32_t label = labels[i];
    if (label == -1) continue;
    if (label < 0 || size_t(label) >= labels.size())
      throw std::runtime_error("invalid marker bin ID");
    bins[label].push_back(i);
  }
  for (size_t id = 0; id < bins.size(); ++id)
    if (!bins.count(int(id))) throw std::runtime_error("noncontiguous marker bin IDs");
}
