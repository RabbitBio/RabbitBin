// RabbitBin module: rb_qc.cpp
//
// `rabbitbin qc` — fast, reference-free bin quality estimation from single-copy
// marker genes (SCGs).  This is the in-house, multithreaded analogue of the
// completeness/contamination step that CheckM / MaxBin / MetaDecoder perform.
//
// Design (matches RabbitBin's "expensive once, cheap many" philosophy):
//   * The EXPENSIVE part — ORF prediction (Prodigal) + HMM search (hmmsearch)
//     against a single-copy marker set — is run ONCE per assembly by an external
//     helper (rabbitbin_markers.sh), producing a contig->marker map.
//   * `rabbitbin qc` then scores ANY binning of that assembly in milliseconds:
//     it never touches sequences, only the (binning, marker-map) pair.
//
// Per-bin metrics (CheckM-style, copy-number based over a marker set of size G):
//   present(bin)        = # distinct markers found on >=1 contig of the bin
//   completeness  (%)   = 100 * present / G
//   contamination (%)   = 100 * sum_m max(copies_m - 1, 0) / G
//   (copies_m = # contigs in the bin carrying marker m)
// MIMAG-style tiers:
//   HQ (high-quality)   : completeness > 90 AND contamination < 5
//   MQ (medium-quality) : completeness >= 50 AND contamination < 10  (and not HQ)
//
// Marker-map file (one contig per line, tab-separated):
//   contigName <TAB> markerA <TAB> markerB ...        (a contig may repeat)
//   # marker_set_size=107                             (optional header comment)
// Lines beginning with '#' are comments; `# marker_set_size=N` sets G.
//
// Binning input mirrors `rabbitbin amber`: --binning (CAMI bioboxes or 2-col
// SEQUENCEID<TAB>BINID) or --members (rabbitbin members.tsv: BinNum<TAB>Name).
//
// Reuses rb_amber:: helpers (map_file / split_tabs / Interner); this file is
// #included after rb_amber.cpp.

// ── Output-time marker/taxonomy loading + per-bin metrics (features #1/#7/#8) ─
// Build a name -> unified-contig-index map (large: i; small: j+nobs), exactly as
// the membership/output stages index contigs.
static void rb_build_name2idx(phmap::flat_hash_map<std::string, size_t> &m) {
  m.reserve((nobs + nobs1) * 2);
  auto add = [&](const std::string &raw, size_t idx) {
    std::string nm = raw;
    size_t sp = nm.find_first_of(" \t");
    if (sp != std::string::npos) nm.resize(sp);
    m.emplace(std::move(nm), idx);
  };
  for (size_t i = 0; i < nobs; ++i)  add(contig_names[i], i);
  for (size_t j = 0; j < nobs1; ++j) add(small_contig_names[j], j + nobs);
}

bool rb_load_markers_unified() {
  using namespace rb_amber;
  if (g_markers_file.empty()) return false;
  g_allcontig_markers.assign(nobs + nobs1, {});
  phmap::flat_hash_map<std::string, size_t> name2idx;
  rb_build_name2idx(name2idx);

  Mapped km;
  if (!map_file(g_markers_file, km)) {
    cerr << "[Error!] cannot open --markers file: " << g_markers_file << "\n";
    return false;
  }
  Interner markers;
  long hdr = 0; size_t hits = 0, matched = 0;
  const char *p = km.data, *end = km.data + km.len;
  const char *fb[64], *fe[64];
  while (p < end) {
    const char *nl = (const char *)memchr(p, '\n', (size_t)(end - p));
    const char *le = nl ? nl : end;
    if (le > p) {
      if (p[0] == '#') {
        static const char *kw = "marker_set_size"; const size_t kl = strlen(kw);
        for (const char *q = p; q + kl < le; ++q)
          if (strncmp(q, kw, kl) == 0) {
            const char *eq = (const char *)memchr(q + kl, '=', (size_t)(le - (q + kl)));
            if (eq) hdr = (long)parse_uint(eq + 1, le);
            break;
          }
      } else {
        int n = split_tabs(p, le, fb, fe, 64);
        if (n >= 2) {
          std::string contig(fb[0], (size_t)(fe[0] - fb[0]));
          auto it = name2idx.find(contig);
          if (it != name2idx.end()) {
            auto &vec = g_allcontig_markers[it->second];
            for (int c = 1; c < n; ++c)
              if (fe[c] > fb[c]) { vec.push_back(markers.intern(fb[c], fe[c])); ++hits; }
            ++matched;
          } else {
            for (int c = 1; c < n; ++c)
              if (fe[c] > fb[c]) markers.intern(fb[c], fe[c]);
          }
        }
      }
    }
    if (!nl) break;
    p = nl + 1;
  }
  g_marker_set_size = hdr > 0 ? hdr : (long)markers.names.size();
  verbose_message("QC markers: %zu hits on %zu contigs, G=%ld%s\n",
                  hits, matched, g_marker_set_size, hdr > 0 ? " (header)" : "");
  return g_marker_set_size > 0 && hits > 0;
}

bool rb_load_taxonomy_unified() {
  using namespace rb_amber;
  if (g_taxonomy_file.empty()) return false;
  g_contig_taxon.assign(nobs + nobs1, -1);
  g_taxon_names.clear();
  phmap::flat_hash_map<std::string, size_t> name2idx;
  rb_build_name2idx(name2idx);
  phmap::flat_hash_map<std::string, int> taxid;

  Mapped tm;
  if (!map_file(g_taxonomy_file, tm)) {
    cerr << "[Error!] cannot open --taxonomy file: " << g_taxonomy_file << "\n";
    return false;
  }
  size_t matched = 0;
  const char *p = tm.data, *end = tm.data + tm.len;
  const char *fb[4], *fe[4];
  while (p < end) {
    const char *nl = (const char *)memchr(p, '\n', (size_t)(end - p));
    const char *le = nl ? nl : end;
    if (le > p && p[0] != '#') {
      int n = split_tabs(p, le, fb, fe, 2);
      if (n >= 2 && fe[1] > fb[1]) {
        std::string contig(fb[0], (size_t)(fe[0] - fb[0]));
        auto it = name2idx.find(contig);
        if (it != name2idx.end()) {
          std::string lin(fb[1], (size_t)(fe[1] - fb[1]));
          auto r = taxid.try_emplace(lin, (int)g_taxon_names.size());
          if (r.second) g_taxon_names.push_back(lin);
          g_contig_taxon[it->second] = r.first->second;
          ++matched;
        }
      }
    }
    if (!nl) break;
    p = nl + 1;
  }
  verbose_message("Taxonomy: %zu contigs labelled, %zu distinct lineages\n",
                  matched, g_taxon_names.size());
  return matched > 0;
}

void rb_bin_qc(const ContigVector &contigs, double &comp, double &cont) {
  comp = cont = 0.0;
  if (g_marker_set_size <= 0 || g_allcontig_markers.empty()) return;
  phmap::flat_hash_map<int, int> cnt;
  for (size_t c : contigs)
    if (c < g_allcontig_markers.size())
      for (int m : g_allcontig_markers[c]) cnt[m] += 1;
  long pres = 0, extra = 0;
  for (auto &mp : cnt) { if (mp.second >= 1) ++pres; if (mp.second > 1) extra += mp.second - 1; }
  const double invG = 100.0 / (double)g_marker_set_size;
  comp = (double)pres * invG;
  cont = (double)extra * invG;
}

int rb_bin_taxon(const ContigVector &contigs) {
  if (g_contig_taxon.empty()) return -1;
  phmap::flat_hash_map<int, size_t> votes;   // taxon id -> summed bp
  for (size_t c : contigs) {
    if (c >= g_contig_taxon.size()) continue;
    int t = g_contig_taxon[c];
    if (t < 0) continue;
    size_t len = (c < nobs) ? seq_lens[c] : small_seq_lens[c - nobs];
    votes[t] += len;
  }
  int best = -1; size_t best_bp = 0;
  for (auto &kv : votes)
    if (kv.second > best_bp || (kv.second == best_bp && (best < 0 || kv.first < best))) {
      best_bp = kv.second; best = kv.first;
    }
  return best;
}

static int rb_cmd_qc(int ac, char *av[]) {
  using namespace rb_amber;

  std::string query_path, members_path, markers_path, out_path;
  size_t threads = 0;
  long set_size_opt = 0;        // 0 = auto (header comment, else distinct seen)
  double hq_comp = 90.0, hq_cont = 5.0;   // MIMAG high-quality thresholds
  double mq_comp = 50.0, mq_cont = 10.0;  // MIMAG medium-quality thresholds
  bool quiet_qc = false;

  po::options_description desc("rabbitbin qc options", 100, 50);
  desc.add_options()
      ("help,h", "Show help")
      ("binning,i", po::value<std::string>(&query_path), "Binning to score (CAMI bioboxes or 2-col SEQUENCEID<TAB>BINID)")
      ("members", po::value<std::string>(&members_path), "Binning as rabbitbin members.tsv (BinNum<TAB>SequenceName)")
      ("markers,k", po::value<std::string>(&markers_path), "Contig->marker map (contig<TAB>marker[...]; from rabbitbin_markers.sh) [required]")
      ("marker-set-size", po::value<long>(&set_size_opt)->default_value(0), "Total markers in the set G (0=auto: header comment or distinct seen)")
      ("output,o", po::value<std::string>(&out_path), "Write per-bin metrics TSV here (dir or file; optional)")
      ("hq-completeness", po::value<double>(&hq_comp)->default_value(90.0), "HQ completeness threshold (%)")
      ("hq-contamination", po::value<double>(&hq_cont)->default_value(5.0), "HQ contamination threshold (%)")
      ("mq-completeness", po::value<double>(&mq_comp)->default_value(50.0), "MQ completeness threshold (%)")
      ("mq-contamination", po::value<double>(&mq_cont)->default_value(10.0), "MQ contamination threshold (%)")
      ("threads,t", po::value<size_t>(&threads)->default_value(0), "Threads (0=all available CPUs)")
      ("quiet,q", po::value<bool>(&quiet_qc)->zero_tokens(), "Only print the summary");

  po::variables_map vm;
  po::store(po::command_line_parser(ac, av).options(desc).run(), vm);
  po::notify(vm);

  if (query_path.empty() && !members_path.empty()) query_path = members_path;
  const bool query_is_members = !members_path.empty();

  if (vm.count("help") || query_path.empty() || markers_path.empty()) {
    cerr << "\nrabbitbin qc: reference-free bin quality (SCG completeness/contamination)\n\n"
         << "Usage: rabbitbin qc --members out.members.tsv --markers contigs.markers.tsv\n"
         << "       rabbitbin qc -i prediction.binning -k contigs.markers.tsv -o qc/\n\n"
         << "Generate the marker map once per assembly:\n"
         << "       rabbitbin_markers.sh contigs.fa contigs.markers.tsv\n\n"
         << desc << "\n";
    return vm.count("help") ? 0 : 1;
  }

  threads = rb_threads::configure(threads);

  auto t_start = std::chrono::steady_clock::now();
  auto secs = [&](std::chrono::steady_clock::time_point a) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - a).count();
  };

  // ── 1. Parse marker map → contig -> [markerId...], intern markers ──────────
  Mapped km;
  if (!map_file(markers_path, km)) { cerr << "[Error!] cannot open markers: " << markers_path << "\n"; return 1; }

  Interner markers;
  phmap::flat_hash_map<std::string, std::vector<int>> contig_markers;
  contig_markers.reserve(1u << 20);
  long set_size_hdr = 0;
  size_t marker_hits = 0;
  {
    const char *p = km.data, *end = km.data + km.len;
    const char *fb[64], *fe[64];
    while (p < end) {
      const char *nl = (const char *)memchr(p, '\n', (size_t)(end - p));
      const char *le = nl ? nl : end;
      if (le > p) {
        if (p[0] == '#') {
          // optional "# marker_set_size=N": scan the line for the '=' that
          // follows the keyword (no memmem; keep portable under _XOPEN_SOURCE).
          static const char *kw = "marker_set_size";
          const size_t kl = strlen(kw);
          for (const char *q = p; q + kl < le; ++q) {
            if (strncmp(q, kw, kl) == 0) {
              const char *eq = (const char *)memchr(q + kl, '=', (size_t)(le - (q + kl)));
              if (eq) set_size_hdr = (long)parse_uint(eq + 1, le);
              break;
            }
          }
        } else {
          int n = split_tabs(p, le, fb, fe, 64);
          if (n >= 2) {
            std::string contig(fb[0], (size_t)(fe[0] - fb[0]));
            auto &vec = contig_markers[contig];
            for (int c = 1; c < n; ++c) {
              if (fe[c] <= fb[c]) continue;          // skip empty fields
              vec.push_back(markers.intern(fb[c], fe[c]));
              ++marker_hits;
            }
          }
        }
      }
      if (!nl) break;
      p = nl + 1;
    }
  }

  long G = set_size_opt > 0 ? set_size_opt
         : (set_size_hdr > 0 ? set_size_hdr : (long)markers.names.size());
  if (G <= 0) { cerr << "[Error!] empty marker set\n"; return 1; }
  if (!quiet_qc) {
    fprintf(stderr, "[rabbitbin qc] markers: %zu contigs carry %zu hits, "
                    "%zu distinct; marker-set size G=%ld%s in %.2fs\n",
            contig_markers.size(), marker_hits, markers.names.size(), G,
            (set_size_opt > 0 ? " (--marker-set-size)"
                              : set_size_hdr > 0 ? " (header)" : " (distinct-seen)"),
            secs(t_start));
    if (set_size_opt == 0 && set_size_hdr == 0)
      fprintf(stderr, "[rabbitbin qc] WARNING: G inferred from distinct markers seen; "
                      "pass --marker-set-size for accurate completeness.\n");
  }

  // ── 2. Parse binning → seq2bin (intern bins) ──────────────────────────────
  auto t_q = std::chrono::steady_clock::now();
  Mapped qm;
  if (!map_file(query_path, qm)) { cerr << "[Error!] cannot open binning: " << query_path << "\n"; return 1; }

  Interner bins;
  phmap::flat_hash_map<std::string, int> seq2bin;
  seq2bin.reserve(1u << 20);
  {
    int seq_col = 0, bin_col = 1;
    if (query_is_members) { bin_col = 0; seq_col = 1; }
    const char *qp = qm.data, *qend = qm.data + qm.len;
    const char *fb2[8], *fe2[8];
    bool first_line = true;
    while (qp < qend) {
      const char *nl = (const char *)memchr(qp, '\n', (size_t)(qend - qp));
      const char *le = nl ? nl : qend;
      if (le > qp) {
        if (qp[0] == '@') {
          int sc, bc, lc;
          if (parse_cami_header(qp, le, sc, bc, lc)) { seq_col = sc; bin_col = bc; }
        } else if (first_line && (le - qp >= 6) && strncmp(qp, "BinNum", 6) == 0) {
          bin_col = 0; seq_col = 1; first_line = false;
        } else {
          int maxc = std::max(seq_col, bin_col) + 1;
          if (maxc > 8) maxc = 8;
          int n = split_tabs(qp, le, fb2, fe2, maxc);
          if (n > seq_col && n > bin_col) {
            int b = bins.intern(fb2[bin_col], fe2[bin_col]);
            std::string sk(fb2[seq_col], (size_t)(fe2[seq_col] - fb2[seq_col]));
            seq2bin.try_emplace(std::move(sk), b);   // first wins on multi-bin
          }
          first_line = false;
        }
      }
      if (!nl) break;
      qp = nl + 1;
    }
  }
  const int nbins = (int)bins.names.size();

  // Flatten contigs that have markers AND are binned: (bin, marker-list ptr).
  std::vector<int> ent_bin;
  std::vector<const std::vector<int> *> ent_mk;
  ent_bin.reserve(contig_markers.size());
  ent_mk.reserve(contig_markers.size());
  std::vector<long> bin_ncontig(nbins, 0);
  for (auto &kv : contig_markers) {
    auto it = seq2bin.find(kv.first);
    if (it == seq2bin.end()) continue;            // marker contig not in binning
    ent_bin.push_back(it->second);
    ent_mk.push_back(&kv.second);
  }
  // total contigs per bin (all binned contigs, for reporting)
  for (auto &kv : seq2bin) bin_ncontig[kv.second] += 1;
  const size_t NE = ent_bin.size();

  // ── 3. Per-bin marker copy counts (lock-free: partition bins across threads) ─
  std::vector<phmap::flat_hash_map<int, int>> bin_mk(nbins);
#pragma omp parallel
  {
    const int T = omp_get_num_threads();
    const int tid = omp_get_thread_num();
    for (size_t i = 0; i < NE; ++i) {
      int b = ent_bin[i];
      if ((b % T) != tid) continue;
      auto &cnt = bin_mk[b];
      for (int m : *ent_mk[i]) cnt[m] += 1;
    }
  }

  // ── 4. Completeness / contamination per bin ───────────────────────────────
  std::vector<double> comp(nbins, 0.0), cont(nbins, 0.0);
  std::vector<long>   present(nbins, 0);
  const double invG = 100.0 / (double)G;
#pragma omp parallel for schedule(dynamic, 256)
  for (int b = 0; b < nbins; ++b) {
    if (bin_mk[b].empty()) continue;
    long pres = 0; long extra = 0;
    for (auto &mp : bin_mk[b]) {
      if (mp.second >= 1) ++pres;
      if (mp.second > 1)  extra += (mp.second - 1);
    }
    present[b] = pres;
    comp[b] = (double)pres * invG;
    cont[b] = (double)extra * invG;
  }

  // ── 5. Tally MIMAG tiers ──────────────────────────────────────────────────
  long hq = 0, mq = 0, with_marker = 0;
  double sum_comp = 0.0, sum_cont = 0.0;
  for (int b = 0; b < nbins; ++b) {
    if (bin_mk[b].empty()) continue;
    ++with_marker;
    sum_comp += comp[b];
    sum_cont += cont[b];
    bool is_hq = comp[b] > hq_comp && cont[b] < hq_cont;
    bool is_mq = comp[b] >= mq_comp && cont[b] < mq_cont;
    if (is_hq) ++hq;
    else if (is_mq) ++mq;
  }

  // ── 6. Optional per-bin TSV ───────────────────────────────────────────────
  if (!out_path.empty()) {
    std::string fpath = out_path;
    struct stat st;
    bool is_dir = (stat(out_path.c_str(), &st) == 0 && S_ISDIR(st.st_mode));
    if (is_dir || (!out_path.empty() && out_path.back() == '/')) {
      if (!out_path.empty() && out_path.back() != '/') fpath = out_path + "/";
      else fpath = out_path;
      boost::filesystem::create_directories(fpath);
      fpath += "qc_per_bin.tsv";
    }
    FILE *f = fopen(fpath.c_str(), "w");
    if (!f) { cerr << "[Error!] cannot write metrics: " << fpath << "\n"; return 1; }
    fputs("BINID\tCompleteness\tContamination\tmarkers_present\tmarkers_total\tn_contigs\ttier\n", f);
    for (int b = 0; b < nbins; ++b) {
      const char *tier = "-";
      if (!bin_mk[b].empty()) {
        if (comp[b] > hq_comp && cont[b] < hq_cont) tier = "HQ";
        else if (comp[b] >= mq_comp && cont[b] < mq_cont) tier = "MQ";
        else tier = "LQ";
      }
      fprintf(f, "%s\t%.2f\t%.2f\t%ld\t%ld\t%ld\t%s\n",
              bins.names[b].c_str(), comp[b], cont[b], present[b], G,
              bin_ncontig[b], tier);
    }
    fclose(f);
    if (!quiet_qc) fprintf(stderr, "[rabbitbin qc] wrote per-bin metrics: %s\n", fpath.c_str());
  }

  if (!quiet_qc)
    fprintf(stderr, "[rabbitbin qc] binning: %zu binned seqs, %d bins, "
                    "%zu marker-bearing contigs matched in %.2fs\n",
            seq2bin.size(), nbins, NE, secs(t_q));

  // ── Summary (stdout) ──────────────────────────────────────────────────────
  printf("== rabbitbin qc summary ==\n");
  printf("marker set size G       : %ld\n", G);
  printf("total bins              : %d\n", nbins);
  printf("bins with >=1 marker    : %ld\n", with_marker);
  printf("HQ (comp>%.0f, cont<%.0f)  : %ld\n", hq_comp, hq_cont, hq);
  printf("MQ (comp>=%.0f, cont<%.0f) : %ld\n", mq_comp, mq_cont, mq);
  printf("avg completeness (%%)    : %.2f\n", with_marker ? sum_comp / with_marker : 0.0);
  printf("avg contamination (%%)   : %.2f\n", with_marker ? sum_cont / with_marker : 0.0);
  printf("total time              : %.2fs (%zu threads)\n", secs(t_start), threads);
  return 0;
}
