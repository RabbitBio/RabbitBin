// Small numerical regression checks independent of the CAMI datasets.
#include "src/marker/model.h"
#include "src/marker/nearest_screen.h"
#include <algorithm>
#include <random>
#include "src/impl/rb_tasks.h"
#include "scripts/marker/kernels.h"
#include "scripts/marker/marker_scan.h"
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

static void check_ungapped_match_bits() {
  // Count start pairs separately for each length to check the closed form.
  // The largest case would overflow a 32-bit product.
  for (size_t n : {1, 20, 101, 100000})
    for (size_t m : {1, 5, 20, 100, 10000}) {
      uint64_t count = 0;
      for (size_t k = 1; k <= std::min(n, m); ++k)
        count += uint64_t(n - k + 1) * (m - k + 1);
      const double bits = rb_scan::ungapped_match_bits(n, m);
      if (!std::isfinite(bits) || std::abs(bits - std::log2(double(count))) > 1e-12)
        throw std::runtime_error("incorrect ungapped match description length");
    }
}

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

static void check_moments(int d) {
  const int n = 353, k = 13;
  std::vector<float> x(n*d), w(n), probs;
  std::vector<double> noise(n);
  Labels ptr{0}, cols;
  for (int i = 0; i < n; ++i) {
    for (int q = 0; q < d; ++q) x[i*d+q] = float((i+q) % 19) / 29;
    w[i] = (i % 11) * .11f;
    noise[i] = 3. / (i + 1);
    for (int j = 0; j < i % 6; ++j) {
      cols.push_back((2*i+j) % (k-1));
      probs.push_back(i % 17 == 0 ? std::numeric_limits<float>::denorm_min() : .07f * (j+1));
    }
    ptr.push_back(cols.size());
  }
  // Compare with the original scalar, row-ordered sum. In particular the
  // final partial vector must neither read nor write the following bin.
  auto moments = [&](int threads, bool split = false) {
    std::vector<float> mass(k), sums(k*d), squares(k*d), occ(k);
    std::vector<double> measured(k);
    if (!threads) {
      for (int i = 0; i < n; ++i)
        for (int j = ptr[i]; j < ptr[i+1]; ++j) {
          const int b = cols[j];
          const float weight = probs[j] * w[i];
          mass[b] += weight;
          occ[b] += probs[j];
          volatile double weighted = double(weight) * noise[i];
          measured[b] += weighted;
          for (int q = 0; q < d; ++q) {
            const float v = x[i*d+q];
            volatile float first = weight * v, second = weight * (v * v);
            sums[b*d+q] += first;
            squares[b*d+q] += second;
          }
        }
    } else if (split) {
      std::vector<RbSoftSlice> parts;
      std::vector<Labels> offsets;
      for (int i = 0; i < n; i += 51) {
        int count = std::min(51, n-i);
        offsets.emplace_back(ptr.begin()+i, ptr.begin()+i+count+1);
        for (auto &value : offsets.back()) value -= ptr[i];
        parts.push_back({i, count, offsets.back().data(), cols.data()+ptr[i], probs.data()+ptr[i]});
      }
      rb_soft_slices(d, k, x.data(), parts.data(), parts.size(), w.data(), noise.data(), threads,
                     mass.data(), sums.data(), squares.data(), measured.data(), occ.data());
    } else {
      rb_soft_moments(n, d, k, x.data(), ptr.data(), cols.data(), probs.data(), w.data(),
                      noise.data(), threads, mass.data(), sums.data(), squares.data(),
                      measured.data(), occ.data());
    }
    return std::make_tuple(mass, sums, squares, measured, occ);
  };
  const auto reference = moments(0);
  for (int threads : {1, 3, 8})
    if (moments(threads) != reference || moments(threads, true) != reference)
      throw std::runtime_error("sparse moment sum or accumulation order changed");
}

static void check_hard_moments() {
  constexpr int n = 373, d = 37, k = 17;
  std::vector<float> x(n*d);
  std::vector<double> w(n);
  Labels labels(n);
  for (int i = 0; i < n; ++i) {
    labels[i] = i % 5 == 0 ? -1 : (11*i) % (k-1);
    w[i] = double(i % 13) / 7;
    for (int q = 0; q < d; ++q) x[i*d+q] = float((7*i+q) % 23 - 11) / 27;
  }
  auto moments = [&](int threads) {
    std::vector<double> mass(k), sums(k*d), squares(k*d);
    if (threads) {
      rb_hard_moments(n, d, k, x.data(), labels.data(), w.data(), threads,
                      mass.data(), sums.data(), squares.data());
    } else {
      for (int i = 0; i < n; ++i) {
        const int b = labels[i];
        if (b < 0) continue;
        mass[b] += w[i];
        for (int q = 0; q < d; ++q) {
          const float v = x[i*d+q];
          volatile double first = double(v) * w[i], second = double(v * v) * w[i];
          sums[b*d+q] += first;
          squares[b*d+q] += second;
        }
      }
    }
    return std::make_tuple(mass, sums, squares);
  };
  const auto reference = moments(0);
  for (int threads : {1, 3, 8})
    if (moments(threads) != reference)
      throw std::runtime_error("hard moment sum or accumulation order changed");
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
    m.parents.push_back(i);
    for (int j = 0; j < m.d; ++j)
      m.x[i * m.d + j] = (i % 2) * 3.f;
    for (int h = 0; h < 2; ++h)
      for (int j = 0; j < m.d; ++j)
        m.halves.push_back(m.x[i * m.d + j]);
  }
  return m;
}

// Force both the dense and the indexed query path to process a second
// batch. Its short final group starts with a different parity for indexed
// queries, and includes an assigned row that must never be overwritten.
static void check_batch_boundary() {
  Model m = example();
  m.n = (1 << 18) + 23;
  m.x.resize(size_t(m.n) * m.d);
  m.lengths.resize(m.n, 50000);
  m.weights.resize(m.n, 20.f);
  m.hard_weights.resize(m.n, 20.);
  m.measurements.resize(m.n, .05);
  m.marker_offsets.resize(m.n + 1, 0);
  Labels expected(m.n), seeds(m.n, -1), recruited;
  for (int i = 0; i < m.n; ++i) {
    expected[i] = i % 2;
    std::fill_n(m.x.data() + size_t(i) * m.d, m.d, expected[i] * 3.f);
    if (i < 9 || i == m.n - 1) seeds[i] = expected[i];
  }
  if (fit(m, seeds, 200000, 3, &recruited) != expected || recruited != expected ||
      fit(m, seeds, 200000, 3, nullptr) != expected)
    throw std::runtime_error("marker assignment changed across a batch boundary");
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

#ifdef RB_MARKER_AVX512
static void check_nearest_screen() {
  if (!__builtin_cpu_supports("avx512f")) return;
  std::mt19937 rng(7472);
  std::normal_distribution<float> random;
  constexpr int batch = NearestScreen::batch, width = NearestScreen::width;
  for (int n : {257, 512, 2365}) {
    const int blocks = (n + width - 1) / width;
    for (int d : {8, 23, 32, 55, 128}) {
      std::vector<float> packed(blocks * width * d), x(batch * d);
      for (float &v : x) v = random(rng);
      auto value = [&](int c, int j) -> float & {
        return packed[(c / width * d + j) * width + c % width];
      };
      for (int c = 0; c < n; ++c)
        for (int j = 0; j < d; ++j) value(c, j) = random(rng);
      // Exact ties and an almost equal contender in the final block.
      for (int c : {0, 32, 55, 68, 72, 85, 96, 120, 151, n - 1})
        for (int j = 0; j < d; ++j) value(c, j) = x[j];
      value(32, 1) = std::nextafter(x[1], 2.f);
      for (int j = 0; j < d; ++j) value(n - 2, j) = x[d + j];

      NearestScreen screen(packed.data(), n, d);
      std::vector<float> scores(screen.scratch_size());
      std::vector<uint32_t> masks(batch * blocks);
      for (int k : {6, 8}) {
        if (scores.empty() ||
            !screen.candidates(packed.data(), x.data(), scores.data(), masks.data(), k))
          throw std::runtime_error("unexpected nearest screen fallback");
        for (int r = 0; r < batch; ++r) {
          std::vector<std::pair<float, int>> ref, kept;
          for (int c = 0; c < blocks * width; ++c) {
            const bool hit = (masks[r * blocks + c / width] >> (c % width)) & 1;
            if (c >= n) {
              if (hit) throw std::runtime_error("nearest screen returned padding");
              continue;
            }
            float sum = 0;
            for (int j = 0; j < d; ++j) {
              const float delta = value(c, j) - x[r * d + j];
              sum += delta * delta;
            }
            ref.emplace_back(sum, c);
            if (hit) kept.emplace_back(screen.distance(c, x.data() + r * d), c);
          }
          std::sort(ref.begin(), ref.end());
          std::sort(kept.begin(), kept.end());
          if (int(kept.size()) < k || !std::equal(ref.begin(), ref.begin() + k, kept.begin()))
            throw std::runtime_error("nearest screen lost a contender or changed a tie");
        }
      }
      x[0] = std::numeric_limits<float>::quiet_NaN();
      if (screen.candidates(packed.data(), x.data(), scores.data(), masks.data()))
        throw std::runtime_error("nonfinite query must fall back");
      value(10, 0) = std::numeric_limits<float>::infinity();
      if (NearestScreen(packed.data(), n, d).scratch_size())
        throw std::runtime_error("nonfinite centre must fall back");
      std::fill(packed.begin(), packed.end(), 1.f);
      std::fill(x.begin(), x.end(), 1.f);
      NearestScreen ties(packed.data(), n, d);
      if (ties.candidates(packed.data(), x.data(), scores.data(), masks.data()))
        throw std::runtime_error("dense ties must fall back");
    }
  }
}
#endif

int main() {
  check_ungapped_match_bits();
#ifdef RB_MARKER_AVX512
  check_nearest_screen();
#endif
  check_shared_workers();
  for (int d : {1, 7, 16, 17, 32, 33, 48, 49, 55, 64, 65, 119}) check_moments(d);
  check_hard_moments();
  check_composition();
  check_selection();
  Model m = example();
  check_compact_scores(m);
  check_batch_boundary();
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
  std::vector<std::string> names;
  for (int i = 0; i < m.n; ++i) names.push_back("row" + std::to_string(i));
  m.names = {names.data(), names.data() + 4, 4};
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
