// HMM sequence scores and marker groups. The input is the current assembly.
// Use the same curated cutoffs, five-residue seeds and tie breaks as the
// diagnostic implementation in scripts/marker/seed_markers.py.
#include "extract.h"
#include "marker_scan.h"
#include <boost/filesystem.hpp>
#include <openssl/evp.h>
#include <zlib.h>
#include <condition_variable>
#include <deque>
#include <future>
#include <map>
#include <numeric>
#include <set>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_map>

extern "C" {
#include <hmmer.h>
int rb_hmm_score_only(int mode);
}

namespace rb_marker {
namespace {
namespace fs = boost::filesystem;
using namespace std;
using namespace rb_scan;

template <class T, class D> auto owned(T *object, D destroy) {
  if (!object)
    throw bad_alloc();
  return unique_ptr<T, D>(object, destroy);
}
void check(int status) {
  if (status != eslOK)
    throw runtime_error("marker HMM operation failed (" + to_string(status) + ")");
}

struct Digest {
  unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx{EVP_MD_CTX_new(), EVP_MD_CTX_free};
  Digest() {
    if (!ctx || EVP_DigestInit_ex(ctx.get(), EVP_sha256(), nullptr) != 1)
      throw runtime_error("cannot initialize SHA-256");
  }
  void add(const char *data, size_t n) {
    if (EVP_DigestUpdate(ctx.get(), data, n) != 1)
      throw runtime_error("cannot update SHA-256");
  }
  string finish() {
    unsigned char bytes[32];
    if (EVP_DigestFinal_ex(ctx.get(), bytes, nullptr) != 1)
      throw runtime_error("cannot finish SHA-256");
    const char *hex = "0123456789abcdef";
    string s;
    for (auto b : bytes) {
      s += hex[b >> 4];
      s += hex[b & 15];
    }
    return s;
  }
};
string hash_text(const string &s) {
  Digest h;
  h.add(s.data(), s.size());
  return h.finish();
}
string hash_file(const string &path) {
  ifstream in(path, ios::binary);
  if (!in)
    throw runtime_error("cannot read " + path);
  Digest h;
  vector<char> buf(1024 * 1024);
  while (in) {
    in.read(buf.data(), buf.size());
    h.add(buf.data(), in.gcount());
  }
  if (in.bad())
    throw runtime_error("error reading " + path);
  return h.finish();
}

struct Profiles {
  using Model = unique_ptr<P7_HMM, decltype(&p7_hmm_Destroy)>;
  unique_ptr<ESL_ALPHABET, decltype(&esl_alphabet_Destroy)> abc{nullptr, esl_alphabet_Destroy};
  vector<Model> hmms;
  vector<int> groups;
  vector<uint32_t> lengths;
  vector<float> cutoffs, gates;
  vector<vector<float>> matrices;
  vector<Seed> seeds;

  explicit Profiles(const string &dir) {
    // The verified mapping is data only. Never import or execute marker.py.
    ifstream input(dir + "/marker.py");
    string text((istreambuf_iterator<char>(input)), {});
    map<string, int> mapping;
    size_t pos = text.find("markerHash = {");
    while ((pos = text.find('\'', pos)) != string::npos) {
      size_t end = text.find('\'', pos + 1);
      string acc = text.substr(pos + 1, end - pos - 1);
      int id = stoi(text.substr(end + 2));
      if (id < 0 || id >= 120)
        throw runtime_error("invalid marker group");
      mapping.emplace(acc, id);
      pos = end + 1;
    }
    auto file = owned(gzopen((dir + "/markers.gz").c_str(), "rb"), gzclose);
    vector<char> buffer(65536);
    string data;
    int bytes;
    while ((bytes = gzread(file.get(), buffer.data(), buffer.size())) > 0)
      data.append(buffer.data(), bytes);
    if (bytes < 0)
      throw runtime_error("cannot decompress marker reference");
    P7_HMMFILE *raw = nullptr;
    check(p7_hmmfile_OpenBuffer(data.data(), data.size(), &raw));
    auto source = owned(raw, p7_hmmfile_Close);
    // A mapped buffer has no FILE to seek when the reader advances to a second HMM.
    source->do_stdin = true;
    check(p7_FLogsumInit());
    for (;;) {
      P7_HMM *hmm = nullptr;
      auto alphabet = abc.get();
      int status = p7_hmmfile_Read(source.get(), &alphabet, &hmm);
      if (!abc)
        abc.reset(alphabet);
      if (status == eslEOF)
        break;
      check(status);
      hmms.emplace_back(hmm, p7_hmm_Destroy);
      if (!hmm->acc || !mapping.count(hmm->acc) || hmm->M > 10000 || hmm->M < 1)
        throw runtime_error("inconsistent marker profiles");
      groups.push_back(mapping.at(hmm->acc));
      const bool trusted = strncmp(hmm->acc, "TIGR", 4) == 0;
      if (!(hmm->flags & (trusted ? p7H_TC : p7H_GA)))
        throw runtime_error("missing HMM cutoff");
      const float t = hmm->cutoff[trusted ? p7_TC1 : p7_GA1];
      cutoffs.push_back(t);
      gates.push_back(min(32.f, t * .5f + 8.f));
      lengths.push_back(hmm->M);
    }
    if (hmms.empty() || hmms.size() != mapping.size() || abc->type != eslAMINO)
      throw runtime_error("incomplete marker database");
    auto bg = owned(p7_bg_Create(abc.get()), p7_bg_Destroy);
    for (size_t p = 0; p < hmms.size(); ++p) {
      auto &h = hmms[p];
      auto &matrix = matrices.emplace_back(h->M * 20);
      vector<int> consensus(h->M);
      for (int q = 0; q < h->M; ++q) {
        auto prob = h->mat[q + 1];
        consensus[q] = max_element(prob, prob + 20) - prob;
        for (int a = 0; a < 20; ++a)
          matrix[q * 20 + a] = log2(max(prob[a], 1e-9f) / bg->f[a]);
      }
      for (int q = 0; q + 5 <= h->M; ++q) {
        auto add_seed = [&](int change, int residue) {
          uint32_t key = 0, seen = 0;
          for (int i = 0; i < 5; ++i) {
            int aa = i == change ? residue : consensus[q + i];
            key = key * 20 + aa;
            seen |= 1u << aa;
          }
          if (__builtin_popcount(seen) >= 3)
            seeds.push_back({key, uint16_t(p), uint16_t(q + 4)});
        };
        add_seed(-1, 0);
        for (int i = 0; i < 5; ++i)
          for (int a = 0; a < 20; ++a)
            if (a != consensus[q + i] && h->mat[q + i + 1][a] >= .1f)
              add_seed(i, a);
      }
    }
  }
};

using Gene = tuple<size_t, int, int, int>;
struct Target {
  const string *protein;
  vector<Gene> genes;
  int score = -1;
};
struct Job {
  int profile;
  vector<Target *> targets;
};

// Each thread owns its background, pipeline, DP buffers and RNG. The scanner
// publishes pointers to immutable sequence keys. Only it writes the aliases.
struct Worker {
  const Profiles &db;
  unique_ptr<P7_BG, decltype(&p7_bg_Destroy)> bg;
  unique_ptr<P7_PIPELINE, decltype(&p7_pipeline_Destroy)> pli;
  unique_ptr<ESL_SQ, decltype(&esl_sq_Destroy)> sq;
  unique_ptr<P7_TOPHITS, decltype(&p7_tophits_Destroy)> hits;
  explicit Worker(const Profiles &d)
      : db(d), bg(owned(p7_bg_Create(d.abc.get()), p7_bg_Destroy)),
        pli(owned(p7_pipeline_Create(nullptr, 128, 128, false, p7_SEARCH_SEQS),
                  p7_pipeline_Destroy)),
        sq(owned(esl_sq_CreateDigital(d.abc.get()), esl_sq_Destroy)),
        hits(owned(p7_tophits_Create(), p7_tophits_Destroy)) {
    pli->by_E = pli->inc_by_E = false;
    pli->Z_setby = p7_ZSETBY_OPTION;
    pli->Z = 1;
    check(esl_sq_SetName(sq.get(), "target"));
  }
  void score(const Job &job) {
    int p = job.profile;
    auto &h = db.hmms[p];
    auto gm = owned(p7_profile_Create(h->M, db.abc.get()), p7_profile_Destroy);
    auto om = owned(p7_oprofile_Create(h->M, db.abc.get()), p7_oprofile_Destroy);
    check(p7_ProfileConfig(h.get(), bg.get(), gm.get(), job.targets.front()->protein->size(),
                           p7_LOCAL));
    check(p7_oprofile_Convert(gm.get(), om.get()));
    pli->T = pli->incT = db.cutoffs[p];
    pli->nseqs = 0;
    check(esl_randomness_Init(pli->r, 42));
    check(p7_pli_NewModel(pli.get(), om.get(), bg.get()));
    for (Target *item : job.targets) {
      const auto &protein = *item->protein;
      int n = protein.size();
      check(esl_sq_GrowTo(sq.get(), n));
      check(esl_abc_Digitize(db.abc.get(), protein.c_str(), sq->dsq));
      sq->n = sq->L = sq->W = sq->end = n;
      sq->start = 1;
      check(p7_pli_NewSeq(pli.get(), sq.get()));
      check(p7_bg_SetLength(bg.get(), n));
      check(p7_oprofile_ReconfigLength(om.get(), n));
      check(p7_Pipeline(pli.get(), om.get(), bg.get(), sq.get(), nullptr, hits.get()));
      // By-score reporting is final at p7_Pipeline. Z only affects E-values.
      if (hits->N) {
        int score = int(nearbyint(double(hits->unsrt[0].score) * 10));
        if (score / 10. >= db.cutoffs[p])
          item->score = score;
        check(p7_tophits_Reuse(hits.get()));
      }
      check(p7_pipeline_Reuse(pli.get()));
    }
  }
};

// Run small bounded HMM batches concurrently with scanning. Extra workers
// join at EOF when the FASTA team releases its cores.
class Queue {
  const Profiles &db;
  atomic<int> &load;
  mutex lock;
  condition_variable changed;
  deque<Job> jobs;
  vector<future<void>> workers;
  int active = 0, screening, limit;
  bool done = false;
  exception_ptr error;
  void publish() { load = screening + min(limit, active + int(jobs.size())); }
  void work() {
    try {
      rb_hmm_score_only(2);
      Worker worker(db);
      unique_lock<mutex> guard(lock);
      for (;;) {
        changed.wait(guard, [&] { return error || done || !jobs.empty(); });
        if (error || jobs.empty())
          break;
        Job job = move(jobs.front());
        jobs.pop_front();
        ++active;
        guard.unlock();
        worker.score(job);
        guard.lock();
        --active;
        publish();
      }
    } catch (...) {
      lock_guard<mutex> guard(lock);
      if (!error)
        error = current_exception();
      changed.notify_all();
    }
    rb_hmm_score_only(0);
  }

public:
  Queue(const Profiles &d, atomic<int> &l, int n, int s)
      : db(d), load(l), screening(s), limit(n - s) {
    load = screening;
  }
  ~Queue() {
    {
      lock_guard<mutex> guard(lock);
      done = true;
      jobs.clear();
    }
    changed.notify_all();
    for (auto &w : workers)
      w.wait();
  }
  void submit(Job job) {
    lock_guard<mutex> guard(lock);
    if (error)
      rethrow_exception(error);
    jobs.push_back(move(job));
    if (int(workers.size()) < limit && int(workers.size()) < active + int(jobs.size()))
      workers.push_back(async(launch::async, [this] { work(); }));
    publish();
    changed.notify_one();
  }
  void finish(int n) {
    {
      lock_guard<mutex> guard(lock);
      screening = 0;
      limit = n;
      done = true;
      publish();
      while (int(workers.size()) < load.load())
        workers.push_back(async(launch::async, [this] { work(); }));
    }
    changed.notify_all();
    for (auto &w : workers)
      w.wait();
    if (error)
      rethrow_exception(error);
  }
};

string compute(const string &assembly, const string &reference, int threads, atomic<int> &load) {
  Profiles db(reference);
  const int n = db.hmms.size(), screen = max(1, threads / 3);
  vector<unordered_map<string, Target>> targets(n);
  vector<vector<Target *>> pending(n);
  vector<size_t> residues(n);
  vector<string> names;
  Queue pool(db, load, threads, screen);
  auto submit = [&](int p) {
    if (!pending[p].empty()) {
      pool.submit({p, move(pending[p])});
      pending[p].clear();
      residues[p] = 0;
    }
  };
  auto accept = [&](vector<Record> &records) {
    for (auto &r : records) {
      for (auto &hit : r.hits) {
        int p = hit.profile;
        auto inserted = targets[p].try_emplace(move(hit.protein));
        auto &entry = *inserted.first;
        auto &target = entry.second;
        target.genes.emplace_back(names.size(), hit.frame, hit.begin, hit.end);
        if (inserted.second) {
          target.protein = &entry.first;
          pending[p].push_back(&target);
          residues[p] += entry.first.size();
          if (pending[p].size() >= 128 || residues[p] >= 100000 ||
              db.lengths[p] * residues[p] >= 6000000)
            submit(p);
        }
      }
      if (!r.hits.empty())
        names.push_back(move(r.name));
    }
  };
  scan(assembly.c_str(), 1000, screen, db.lengths, db.gates, db.matrices, move(db.seeds), accept);
  vector<int> order(n);
  iota(order.begin(), order.end(), 0);
  sort(order.begin(), order.end(),
       [&](int a, int b) { return db.lengths[a] * residues[a] > db.lengths[b] * residues[b]; });
  for (int p : order)
    submit(p);
  pool.finish(threads);
  map<Gene, pair<int, int>> best;
  for (int p = 0; p < n; ++p)
    for (auto &entry : targets[p]) {
      auto &target = entry.second;
      if (target.score >= 0)
        for (auto &gene : target.genes) {
          auto &top = best[gene];
          if (target.score > top.first)
            top = {target.score, p};
        }
    }
  map<string, set<int>> groups;
  for (auto &hit : best)
    groups[names[get<0>(hit.first)]].insert(db.groups[hit.second.second]);
  string result;
  for (auto &row : groups) {
    result += row.first;
    for (int id : row.second)
      result += '\t' + to_string(id);
    result += '\n';
  }
  return result;
}

// File metadata is a fast negative filter. An actual hit always requires
// checking the complete assembly, executable, reference and cached table.
string stamp(const string &path) {
  struct stat st{};
  if (stat(path.c_str(), &st))
    throw runtime_error("cannot stat " + path);
  return to_string(st.st_dev) + ":" + to_string(st.st_ino) + ":" + to_string(st.st_size) + ":" +
         to_string(st.st_mtim.tv_sec) + ":" + to_string(st.st_mtim.tv_nsec) + ":" +
         to_string(st.st_ctim.tv_sec) + ":" + to_string(st.st_ctim.tv_nsec);
}
void save(const fs::path &path, const string &contents) {
  boost::system::error_code ec;
  fs::create_directories(path.parent_path(), ec);
  auto tmp = path.string() + ".XXXXXX";
  int fd = mkstemp(tmp.data());
  if (fd < 0) {
    cerr << "[marker] cannot create cache file in " << path.parent_path() << "\n";
    return;
  }
  const auto bytes = write(fd, contents.data(), contents.size());
  if (close(fd) || bytes != ssize_t(contents.size()) || rename(tmp.c_str(), path.c_str())) {
    unlink(tmp.c_str());
    cerr << "[marker] cannot save hits in " << path.parent_path() << "\n";
  }
}
} // namespace

Hits extract(const string &assembly, const string &reference, const string &cache, int threads,
             atomic<int> &load) {
  const double start = omp_get_wtime();
  if (hash_file(reference + "/marker.py") != RB_MAPPING_SHA ||
      hash_file(reference + "/markers.gz") != RB_PROFILE_SHA)
    throw runtime_error("incorrect marker reference files in " + reference);
  Hits result;
  if (cache.empty()) {
    result.table = compute(assembly, reference, threads, load);
  } else {
    string before = stamp(assembly);
    string key = hash_text(before + hash_file("/proc/self/exe") + RB_MAPPING_SHA + RB_PROFILE_SHA);
    fs::path path = fs::path(cache) / (key + ".hits");
    auto digest = async(launch::async, [&] { return hash_file(assembly); }).share();
    ifstream in(path.string(), ios::binary);
    string header;
    if (in && getline(in, header) && header.size() == 64) {
      load = 1;
      string table((istreambuf_iterator<char>(in)), {});
      if (!in.bad() && header == hash_text(key + digest.get() + table)) {
        result.cached = true;
        result.table = move(table);
      }
    }
    if (!result.cached)
      result.table = compute(assembly, reference, threads, load);
    const string &hash = digest.get();
    if (stamp(assembly) != before)
      throw runtime_error("assembly changed during marker extraction");
    if (!result.cached)
      save(path, hash_text(key + hash + result.table) + "\n" + result.table);
  }
  load = 0;
  result.seconds = omp_get_wtime() - start;
  return result;
}
} // namespace rb_marker
