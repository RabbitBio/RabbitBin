#include <cmath>
#include "model.h"
#include "composition.h"
#include <algorithm>
#include <memory>
#include <numeric>
#include <sstream>

namespace rb_marker {
using namespace std;
namespace {
constexpr int K = 136;
using Counts = array<float, K>;
using Row = array<double, K>;

// A symmetric Jacobi eigensolver suffices for the fixed 136 x 136 covariance.
// Retain only the largest 32 directions. Sign flips cancel in the distance
// and variance calculations. No platform-specific BLAS installation is needed.
vector<Projection> directions(vector<Row> &a) {
  vector<Row> basis(K);
  for (int i = 0; i < K; ++i)
    basis[i][i] = 1;
  for (int sweep = 0; sweep < 64; ++sweep) {
    bool changed = false;
    for (int i = 0; i < K; ++i)
      for (int j = i + 1; j < K; ++j) {
        double cross = a[i][j];
        if (abs(cross) <= 1e-14 * (abs(a[i][i]) + abs(a[j][j]) + 1e-24))
          continue;
        changed = true;
        double t = (a[j][j] - a[i][i]) / (2 * cross);
        t = copysign(1., t) / (abs(t) + hypot(1., t));
        double c = 1 / sqrt(1 + t * t), s = c * t;
        a[i][i] -= t * cross;
        a[j][j] += t * cross;
        a[i][j] = a[j][i] = 0;
        for (int k = 0; k < K; ++k) {
          if (k != i && k != j) {
            double u = a[i][k], v = a[j][k];
            a[k][i] = a[i][k] = c * u - s * v;
            a[k][j] = a[j][k] = s * u + c * v;
          }
          double x = basis[i][k], y = basis[j][k];
          basis[i][k] = c * x - s * y;
          basis[j][k] = s * x + c * y;
        }
      }
    if (!changed)
      break;
  }
  vector<int> order(K);
  iota(order.begin(), order.end(), 0);
  stable_sort(order.begin(), order.end(), [&](int i, int j) { return a[i][i] < a[j][j]; });
  vector<Projection> proj(K);
  for (int i = 0; i < K; ++i)
    for (int j = 0; j < 32; ++j)
      proj[i][j] = basis[order[K - 32 + j]][i];
  return proj;
}
} // namespace

double quantile(vector<double> &v, double fraction) {
  const double p = fraction * (v.size() - 1);
  const size_t k = size_t(p);
  nth_element(v.begin(), v.begin() + k, v.end());
  if (p == k)
    return v[k];
  double hi = *min_element(v.begin() + k + 1, v.end());
  return v[k] + (p - k) * (hi - v[k]);
}

Composition composition(const string &assembly, rb_tasks::InputPool &pool) {
  // The number of FASTA rows (including calibration halves) is unknown.
  // Grow by fixed blocks so a reallocation never copies all 136 columns.
  constexpr size_t block_size = 4096;
  vector<unique_ptr<Counts[]>> blocks;
  size_t count = 0;
  auto row_at = [&](size_t i) -> Counts & { return blocks[i / block_size][i % block_size]; };
  auto append = [&](const Counts &row) {
    if (!(count % block_size)) blocks.push_back(unique_ptr<Counts[]>(new Counts[block_size]));
    row_at(count++) = row;
  };
  vector<int> large;
  Composition comp;
  rb_comp::count(assembly.c_str(), 1000, pool.size(), [&](const rb_comp::Record &r) {
    size_t row = count, half = size_t(-1);
    append(r.whole);
    if (r.sequence.size() >= 2500)
      large.push_back(row);
    if (r.sequence.size() >= 5000) {
      half = count;
      append(r.left);
      append(r.right);
    }
    comp.index.emplace(r.name, Composition::Row{row, half});
  }, &pool);
  if (large.size() < 2)
    return comp;
  pool.each(rb_tasks::InputPool::composition, count, [&](size_t i) {
    auto &x = row_at(i);
    float total = max(1.f, accumulate(x.begin(), x.end(), 0.f));
    for (float &v : x)
      v = sqrt(v / total);
  });
  Row mean{};
  Counts center{};
  for (int i : large) {
    const auto &row = row_at(i);
    for (int q = 0; q < K; ++q) {
      mean[q] += row[q];
      center[q] += row[q];
    }
  }
  for (int q = 0; q < K; ++q) {
    mean[q] /= large.size();
    center[q] /= large.size();
  }
  vector<Row> cov(K);
  // Assign independent rows of the covariance matrix to workers. Process
  // small row tiles so the accumulator stays hot and reductions stay ordered.
  pool.each(rb_tasks::InputPool::composition, K / 8, [&](int block) {
    const int base = block * 8;
    for (int i : large) {
      const auto &row = row_at(i);
      Row x;
      for (int q = 0; q < K; ++q)
        x[q] = row[q] - mean[q];
      for (int q = base; q < base + 8; ++q) {
        auto &dest = cov[q];
#pragma omp simd
        for (int r = base; r < K; ++r)
          dest[r] += x[q] * x[r];
      }
    }
  });
  for (int i = 0; i < K; ++i)
    for (int j = 0; j < i; ++j)
      cov[i][j] = cov[j][i];
  auto proj = directions(cov);
  comp.scores.resize(count);
  pool.each(rb_tasks::InputPool::composition, blocks.size(), [&](size_t b) {
    auto block = move(blocks[b]);
    const size_t rows = min(block_size, count - b * block_size);
    for (size_t i = 0; i < rows; ++i) {
      auto &score = comp.scores[b * block_size + i];
      for (int q = 0; q < K; ++q) {
        float x = block[i][q] - center[q];
#pragma omp simd
        for (int r = 0; r < 32; ++r)
          score[r] += x * proj[q][r];
      }
    }
  });
  return comp;
}

Model prepare_model(Inputs in, Composition comp, const vector<string> &fragments,
                    const vector<float> &depth, rb_tasks::InputPool &pool) {
  Model m{};
  size_t n = in.names.size(), samples = in.samples, d = 32 + samples;
  if (!samples || in.nlong < 2 || comp.scores.empty() || fragments.empty())
    return m;
  if (n > INT32_MAX / 13 || depth.size() != fragments.size() * 4 * samples ||
      in.depth.size() != n * samples || in.lengths.size() != n)
    throw runtime_error("invalid marker input dimensions");
  m.n = n;
  m.d = d;
  m.lengths = move(in.lengths);
  m.names = move(in.names);
  vector<float> scale(samples);
  for (size_t i = 0; i < in.nlong; ++i)
    for (size_t j = 0; j < samples; ++j)
      scale[j] += in.depth[i * samples + j];
  for (auto &v : scale)
    v = max(.01f, v / in.nlong);
  vector<Composition::Row> index(n);
  const auto &lookup = comp.index;
  pool.each(rb_tasks::InputPool::composition, n, [&](size_t i) {
    index[i] = lookup.at(m.names[i]);
  });
  vector<int> matched;
  {
    // Reuse the FASTA dictionary. The first long input row for a name
    // wins, as with emplace into a second name-to-row map.
    vector<int> parent(comp.scores.size(), -1);
    for (size_t i = 0; i < in.nlong; ++i) {
      int &id = parent[index[i].whole];
      if (id < 0) id = i;
    }
    for (size_t r = 0; r < fragments.size(); ++r) {
      auto it = lookup.find(fragments[r]);
      if (it == lookup.end() || it->second.halves == size_t(-1)) continue;
      int id = parent[it->second.whole];
      if (id < 0) continue;
      m.parents.push_back(id);
      matched.push_back(r);
    }
  }
  decltype(comp.index)().swap(comp.index);
  if (m.parents.empty())
    return m;
  auto fill = [&](float *out, size_t proj, const float *cov) {
    copy_n(comp.scores[proj].data(), 32, out);
    for (size_t j = 0; j < samples; ++j)
      out[32 + j] = log1p(cov[j] / scale[j]);
  };
  m.x.resize(n * d);
  m.weights.resize(n);
  m.measurements.resize(n);
  m.hard_weights.resize(n);
  pool.each(rb_tasks::InputPool::composition, n, [&](size_t i) {
    fill(&m.x[i * d], index[i].whole, &in.depth[i * samples]);
    m.measurements[i] = 2500. / m.lengths[i];
    m.weights[i] = m.hard_weights[i] = min(m.lengths[i] / 2500., 20.);
  });
  m.halves.resize(m.parents.size() * 2 * d);
  pool.each(rb_tasks::InputPool::composition, m.parents.size(), [&](size_t i) {
    for (int h = 0; h < 2; ++h)
      fill(&m.halves[(2 * i + h) * d], index[m.parents[i]].halves + h,
           &depth[(2 * matched[i] + h) * 2 * samples]);
  });
  m.noise.resize(d);
  pool.each(rb_tasks::InputPool::composition, d, [&](size_t q) {
    vector<double> scaled(m.parents.size());
    for (size_t i = 0; i < scaled.size(); ++i) {
      auto length = m.lengths[m.parents[i]];
      float diff = m.halves[(2 * i) * d + q] - m.halves[(2 * i + 1) * d + q];
      scaled[i] = double(diff * diff) / (2500. * (1. / (length / 2) + 1. / (length - length / 2)));
    }
    double bound = quantile(scaled, .95), sum = 0, mean = 0, var = 0;
    for (double v : scaled)
      sum += min(bound, v);
    for (size_t i = 0; i < in.nlong; ++i)
      mean += m.x[i * d + q];
    mean /= in.nlong;
    for (size_t i = 0; i < in.nlong; ++i) {
      double delta = m.x[i * d + q] - mean;
      var += delta * delta;
    }
    m.noise[q] = max(sum / scaled.size(), var / in.nlong * 1e-4);
    if (!m.noise[q])
      m.noise[q] = 1e-8f;
  });
  return m;
}

void load_hits(Model &m, const string &table) {
  // Index only names present in the hit table. Consume each entry at its
  // first matching input row, preserving the original duplicate-name rule.
  unordered_map<string, vector<int>> by_name;
  istringstream lines(table);
  string line, name;
  while (getline(lines, line)) {
    istringstream row(line);
    if (!(row >> name)) continue;
    auto &groups = by_name[name];
    int group;
    while (row >> group) groups.push_back(group);
  }
  m.marker_offsets.assign(size_t(m.n) + 1, 0);
  m.marker_groups.clear();
  m.marker_groups.reserve(by_name.size());
  for (int i = 0; i < m.n; ++i) {
    auto it = by_name.find(m.names[i]);
    if (it != by_name.end()) {
      auto &groups = it->second;
      sort(groups.begin(), groups.end());
      for (int group : groups) {
        if (group < 0 || group >= 120)
          throw runtime_error("invalid marker group");
        if (m.marker_groups.size() == m.marker_offsets[i] || group != m.marker_groups.back())
          m.marker_groups.push_back(uint8_t(group));
      }
      by_name.erase(it);
    }
    m.marker_offsets[i + 1] = m.marker_groups.size();
  }
}
} // namespace rb_marker
