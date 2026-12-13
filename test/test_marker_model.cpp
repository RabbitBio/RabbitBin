// Small numerical regression checks independent of the CAMI datasets.
#include "src/marker/model.h"
#include "src/impl/rb_tasks.h"
#include "scripts/marker/kernels.h"
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <tuple>
#include <unistd.h>

using namespace rb_marker;

static void check_shared_workers() {
  for (int workers : {1, 2, 5}) {
    rb_tasks::InputPool pool(workers);
    std::vector<std::atomic<int>> visits(503);
    for (auto &v : visits) v = 0;
    std::vector<std::future<void>> futures;
    for (auto source : {rb_tasks::InputPool::depth, rb_tasks::InputPool::screen,
                        rb_tasks::InputPool::composition, rb_tasks::InputPool::scoring,
                        rb_tasks::InputPool::graph}) {
      futures.push_back(pool.submit(source, visits.size(), [&](size_t i) { ++visits[i]; }));
    }
    for (auto &f : futures) f.get();
    pool.each(rb_tasks::InputPool::assembly, 0, [](size_t) { std::abort(); });
    auto failed = pool.submit(rb_tasks::InputPool::graph, 17, [](size_t i) {
      if (i == 4) throw std::runtime_error("task failed");
    });
    bool caught = false;
    try { failed.get(); } catch (const std::runtime_error &) { caught = true; }
    if (!caught) throw std::runtime_error("lost task exception");
    pool.each(rb_tasks::InputPool::assembly, visits.size(), [&](size_t i) { ++visits[i]; });
    pool.finish();

    std::future<void> background;
    rb_tasks::run(workers, [&] {
      background = rb_tasks::submit([&] {
        rb_tasks::dynamic(visits.size(), workers, [&](size_t i) { ++visits[i]; });
      });
      rb_tasks::each(visits.size(), workers, [&](size_t i) { ++visits[i]; });
    });
    background.get();
    for (auto &v : visits)
      if (v != 8) throw std::runtime_error("range repeated or skipped");
  }
}

static void check_moments() {
  const int n = 353, d = 7, k = 13;
  std::vector<float> x(n*d), w(n), probs;
  std::vector<double> noise(n);
  Labels ptr{0}, cols;
  for (int i = 0; i < n; ++i) {
    for (int q = 0; q < d; ++q) x[i*d+q] = float((i+q) % 19) / 29;
    w[i] = (i % 11) * .11f;
    noise[i] = 3. / (i + 1);
    for (int j = 0; j < i % 6; ++j) {
      cols.push_back((2*i+j) % (k-1));
      probs.push_back(.07f * (j+1));
    }
    ptr.push_back(cols.size());
  }
  auto moments = [&](int threads) {
    std::vector<float> mass(k), sums(k*d), squares(k*d), occ(k);
    std::vector<double> measured(k);
    rb_soft_moments(n, d, k, x.data(), ptr.data(), cols.data(), probs.data(), w.data(),
                    noise.data(), threads, mass.data(), sums.data(), squares.data(),
                    measured.data(), occ.data());
    return std::make_tuple(mass, sums, squares, measured, occ);
  };
  if (moments(1) != moments(3) || moments(1) != moments(8))
    throw std::runtime_error("moment accumulation changed with worker count");
}

static void check_composition() {
  // A run of 258 bases has 255 four-base words. Repeat the same counts in
  // a full row, a half and a short row on either side of the byte limit.
  char path[] = "rb-composition-XXXXXX";
  int fd = mkstemp(path);
  if (fd < 0) throw std::runtime_error("cannot create composition fixture");
  close(fd);
  struct Cleanup {
    const char *path;
    ~Cleanup() { std::remove(path); }
  } cleanup{path};
  const std::string a = std::string(258, 'A') + std::string(2242, 'N');
  const std::string c = std::string(259, 'C') + std::string(2241, 'N');
  {
    std::ofstream fasta(path);
    fasta << ">whole\n" << a << c << "\n>a\n" << a << "\n>c\n" << c
          << "\n>overflow\n" << c.substr(0, 1000) << '\n';
    // Exercise another block and the final partial block.
    for (int i = 0; i < 4100; ++i)
      fasta << ">short" << i << '\n' << a.substr(0, 1000) << '\n';
    if (!fasta) throw std::runtime_error("failed to write composition fixture");
  }
  rb_tasks::InputPool pool(3);
  auto comp = composition(path, pool);
  auto &scores = comp.scores;
  auto left = comp.index.at("whole").halves;
  auto &pa = scores.at(comp.index.at("a").whole);
  auto &pc = scores.at(comp.index.at("c").whole);
  if (pa == pc || scores.at(left) != pa || scores.at(left + 1) != pc ||
      scores.at(comp.index.at("short0").whole) != pa ||
      scores.at(comp.index.at("short4099").whole) != pa ||
      scores.at(comp.index.at("overflow").whole) != pc)
    throw std::runtime_error("composition counts lost precision or row order");
}

static void check_selection() {
  // Identical candidates tie on every key except source. After removing
  // the winner's rows, the overlapping bin is exactly at the size floor.
  const int n = 5;
  Labels labels{0, 0, -1, -1, 2, 1, 1, -1, -1, -1, -1, 0, 0, 0, -1};
  const int32_t *parts[] = {labels.data(), labels.data() + n, labels.data() + 2 * n};
  std::vector<uint64_t> lengths(n, 100000);
  std::vector<uint8_t> dense(n * 120), groups;
  std::vector<size_t> offsets{0};
  for (int i = 0; i < n; ++i) {
    // The third partition starts with duplicated groups on rows 1 and 2.
    for (int j = 0; j < 12; ++j) {
      int group = (i == 2 ? 1 : i) * 12 + j;
      dense[i * 120 + group] = 1;
      groups.push_back(group);
    }
    offsets.push_back(groups.size());
  }
  for (int workers : {0, 1, 2, 7}) {
    Labels result(n, -1), source(n, -1);
    int count = -1;
    int accepted = workers
        ? rb_select_sparse(n, 3, parts, lengths.data(), offsets.data(), groups.data(),
                           200000, result.data(), source.data(), &count, workers)
        : rb_select(n, 3, labels.data(), lengths.data(), dense.data(), 200000,
                    result.data(), source.data(), &count);
    if (count != 3 || accepted != 2 || result != Labels{0, 0, 1, 1, -1} ||
        source[0] != 0 || source[1] != 2)
      throw std::runtime_error("candidate ownership or priority changed");
  }

  // Exercise the packed owner rows with missing labels and a filtered bin.
  const int large = 100000;
  Labels padded(3 * large, -1), result(large, -1), source(large, -1);
  const int32_t *rows[3];
  for (int p = 0; p < 3; ++p) {
    std::copy_n(parts[p], n, padded.data() + p * large);
    rows[p] = padded.data() + p * large;
  }
  lengths.resize(large, 1);
  offsets.resize(large + 1, groups.size());
  int count = -1;
  int accepted = rb_select_sparse(large, 3, rows, lengths.data(), offsets.data(),
                                  groups.data(), 200000, result.data(), source.data(),
                                  &count, 4);
  Labels expected(large, -1);
  expected[0] = expected[1] = 0;
  expected[2] = expected[3] = 1;
  if (count != 3 || accepted != 2 || result != expected || source[0] != 0 || source[1] != 2)
    throw std::runtime_error("packed candidate owners changed selection");
}

static Model example() {
  Model m{};
  m.d = 34;
  m.n = 10;
  m.x.resize(m.n * m.d);
  m.noise.assign(m.d, .01f);
  m.lengths.assign(m.n, 50000);
  m.weights.assign(m.n, 20.f);
  m.hard_weights.assign(m.n, 20.);
  m.measurements.assign(m.n, .05);
  m.marker_offsets.assign(m.n + 1, 0);
  for (int i = 0; i < m.n; ++i) {
    m.names.push_back("row" + std::to_string(i));
    m.parents.push_back(i);
    for (int j = 0; j < m.d; ++j)
      m.x[i * m.d + j] = (i % 2) * 3.f;
    for (int h = 0; h < 2; ++h)
      for (int j = 0; j < m.d; ++j)
        m.halves.push_back(m.x[i * m.d + j]);
  }
  return m;
}

static void check_compact_scores(Model m) {
  constexpr int width = 3;
  Labels ids;
  for (int i = 0; i < m.n; ++i) {
    m.lengths[i] += 131 * i;
    ids.insert(ids.end(), {i % 2, -1, 1 - i % 2});
  }
  std::vector<float> variance(2 * m.d, .5f), full(ids.size());
  rb_score(m.n, m.d, width, m.x.data(), m.lengths.data(), ids.data(), m.x.data(),
           variance.data(), m.noise.data(), 1, 1, 1, full.data());
  Labels rows{7, 0, 4, 9, 1}, compact_ids;
  std::vector<float> expected;
  for (int i : rows) {
    compact_ids.insert(compact_ids.end(), &ids[i * width], &ids[i * width] + width);
    expected.insert(expected.end(), &full[i * width], &full[i * width] + width);
  }
  std::vector<float> actual(expected.size());
  rb_score_rows(rows.size(), m.d, width, rows.data(), m.x.data(), m.lengths.data(),
                compact_ids.data(), m.x.data(), variance.data(), m.noise.data(),
                1, 1, 3, actual.data());
  if (actual != expected) throw std::runtime_error("compact marker scores changed");
}

int main() {
  check_shared_workers();
  check_moments();
  check_composition();
  check_selection();
  Model m = example();
  check_compact_scores(m);
  Labels cores{0, 1, 0, 1, 0, 1, 0, 1, -1, -1};
  Labels expected{0, 1, 0, 1, 0, 1, 0, 1, 0, 1};
  Labels rejected(m.n, -1);
  if (compact(cores, m, 200000) != cores || compact(cores, m, 200001) != rejected)
    throw std::runtime_error("inclusive size threshold failed");
  if (compact(cores, m, 200000, true) != cores)
    throw std::runtime_error("candidate IDs changed");
  for (int threads : {1, 3}) {
    Labels extra;
    if (fit(m, cores, 200000, threads, &extra) != expected || extra != expected ||
        fit(m, cores, 200000, threads, nullptr) != expected)
      throw std::runtime_error("recruitment mismatch");
    if (fit(m, rejected, 200000, threads, &extra) != rejected || extra != rejected)
      throw std::runtime_error("empty model gained assignments");
  }
  Labels split{0, 1, 0, 1, 2, 1, 2, 1, -1, -1};
  if (merge(m, split, 2) != cores)
    throw std::runtime_error("compatible fragments were not merged");
  load_hits(m, "row0\t11\t10\nrow4\t10\nrow0\t10\nignored\t7\n");
  if (m.marker_groups != std::vector<uint8_t>{10, 11, 10} ||
      m.marker_offsets != std::vector<size_t>{0, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3})
    throw std::runtime_error("sparse marker group deduplication failed");
  if (merge(m, split, 2) != split)
    throw std::runtime_error("shared marker did not veto merge");
  std::vector<double> values{4, 1, 2, 3};
  if (std::abs(quantile(values, .95) - 3.85) > 1e-10)
    throw std::runtime_error("fragment calibration quantile changed");
  std::cout << "Native marker model checks passed\n";
}
