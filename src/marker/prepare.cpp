#include <cmath>
#include "model.h"
#include <algorithm>
#include <numeric>
#include <sstream>

namespace rb_marker {
using namespace std;
namespace {
constexpr int K = 136;
using Row = array<double, K>;

void normalize(Counts &x) {
  const float total = max(1.f, accumulate(x.begin(), x.end(), 0.f));
  for (float &v : x) v = sqrt(v / total);
}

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

// The main reader hands off whole-contig canonical counts in depth-row order.
// Long rows fit one PCA basis. Short rows are projected with that same basis.
Model prepare_model(Inputs in, CountRows counts, rb_tasks::InputPool &pool) {
  const size_t n = in.lengths.size(), samples = in.samples, d = 32 + samples;
  const size_t nlong = in.names.nlong;
  if (!samples || !nlong || nlong > n || counts.size() != n || !in.large ||
      (n > nlong && !in.small) || n > INT32_MAX / 13)
    throw runtime_error("invalid marker input dimensions");
  Model m{};
  m.n = n;
  m.d = d;
  m.lengths = std::move(in.lengths);
  m.names = in.names;
  pool.each(rb_tasks::InputPool::composition, n, [&](size_t i) { normalize(*counts[i]); });
  Row mean{};
  Counts center{};
  for (size_t i = 0; i < nlong; ++i) {
    const auto &row = *counts[i];
    for (int q = 0; q < K; ++q) {
      mean[q] += row[q];
      center[q] += row[q];
    }
  }
  for (int q = 0; q < K; ++q) {
    mean[q] /= nlong;
    center[q] /= nlong;
  }
  vector<Row> cov(K);
  // Assign independent rows of the covariance matrix to workers. Process
  // small row tiles so the accumulator stays hot and reductions stay ordered.
  pool.each(rb_tasks::InputPool::composition, K / 8, [&](int block) {
    const int base = block * 8;
    for (size_t i = 0; i < nlong; ++i) {
      const auto &row = *counts[i];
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
  vector<float> scale(samples);
  for (size_t i = 0; i < nlong; ++i)
    for (size_t j = 0; j < samples; ++j)
      scale[j] += in.depth_row(i)[j];
  for (auto &v : scale) v = max(.01f, v / nlong);
  m.x.resize(n * d);
  pool.each(rb_tasks::InputPool::composition, n, [&](size_t i) {
    auto row = std::move(counts[i]);
    auto *out = m.x.data() + i * d;
    for (int q = 0; q < K; ++q) {
      const float x = (*row)[q] - center[q];
#pragma omp simd
      for (int r = 0; r < 32; ++r)
        out[r] += x * proj[q][r];
    }
    for (size_t j = 0; j < samples; ++j)
      out[32 + j] = log1p(in.depth_row(i)[j] / scale[j]);
  });
  return m;
}

void load_hits(Model &m, const string &table) {
  // Index only names present in the hit table. Consume each entry at its
  // first matching input row, preserving the original duplicate-name rule.
  phmap::flat_hash_map<string, vector<int>> by_name;
  by_name.reserve(count(table.begin(), table.end(), '\n'));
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
