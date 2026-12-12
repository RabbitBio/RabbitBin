#include <cmath>
#include "model.h"
#include "composition.h"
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

Composition composition(const string &assembly, int workers) {
  vector<Counts> all;
  vector<int> large;
  Composition comp;
  rb_comp::count(assembly.c_str(), 1000, workers, [&](const rb_comp::Record &r) {
    size_t row = all.size(), half = size_t(-1);
    all.push_back(r.whole);
    if (r.sequence.size() >= 2500)
      large.push_back(row);
    if (r.sequence.size() >= 5000) {
      half = all.size();
      all.push_back(r.left);
      all.push_back(r.right);
    }
    comp.index.emplace(r.name, Composition::Row{row, half});
  });
  if (large.size() < 2)
    return comp;
#pragma omp parallel for schedule(static) num_threads(workers)
  for (size_t i = 0; i < all.size(); ++i) {
    auto &x = all[i];
    float total = max(1.f, accumulate(x.begin(), x.end(), 0.f));
    for (float &v : x)
      v = sqrt(v / total);
  }
  Row mean{};
  Counts center{};
  for (int i : large)
    for (int q = 0; q < K; ++q) {
      mean[q] += all[i][q];
      center[q] += all[i][q];
    }
  for (int q = 0; q < K; ++q) {
    mean[q] /= large.size();
    center[q] /= large.size();
  }
  vector<Row> cov(K);
  // Assign independent rows of the covariance matrix to workers. Process
  // small row tiles so the accumulator stays hot and reductions stay ordered.
#pragma omp parallel for schedule(dynamic) num_threads(workers)
  for (int base = 0; base < K; base += 8) {
    for (int i : large) {
      Row x;
      for (int q = 0; q < K; ++q)
        x[q] = all[i][q] - mean[q];
      for (int q = base; q < base + 8; ++q) {
        auto &dest = cov[q];
#pragma omp simd
        for (int r = base; r < K; ++r)
          dest[r] += x[q] * x[r];
      }
    }
  }
  for (int i = 0; i < K; ++i)
    for (int j = 0; j < i; ++j)
      cov[i][j] = cov[j][i];
  auto proj = directions(cov);
  comp.scores.resize(all.size());
#pragma omp parallel for schedule(static) num_threads(workers)
  for (size_t i = 0; i < all.size(); ++i) {
    auto &score = comp.scores[i];
    for (int q = 0; q < K; ++q) {
      float x = all[i][q] - center[q];
#pragma omp simd
      for (int r = 0; r < 32; ++r)
        score[r] += x * proj[q][r];
    }
  }
  return comp;
}

Model prepare_model(Inputs in, Composition comp, const vector<string> &fragments,
                    const vector<float> &depth, int threads) {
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
  unordered_map<string, int> rows;
  vector<Composition::Row> index;
  for (size_t i = 0; i < n; ++i) {
    index.push_back(comp.index.at(m.names[i]));
    if (i < in.nlong)
      rows.emplace(m.names[i], i);
  }
  vector<int> matched;
  for (size_t r = 0; r < fragments.size(); ++r) {
    auto it = rows.find(fragments[r]);
    if (it == rows.end() || index[it->second].halves == size_t(-1))
      continue;
    m.parents.push_back(it->second);
    matched.push_back(r);
  }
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
#pragma omp parallel for schedule(static) num_threads(threads)
  for (size_t i = 0; i < n; ++i) {
    fill(&m.x[i * d], index[i].whole, &in.depth[i * samples]);
    m.measurements[i] = 2500. / m.lengths[i];
    m.weights[i] = m.hard_weights[i] = min(m.lengths[i] / 2500., 20.);
  }
  m.halves.resize(m.parents.size() * 2 * d);
#pragma omp parallel for schedule(static) num_threads(threads)
  for (size_t i = 0; i < m.parents.size(); ++i)
    for (int h = 0; h < 2; ++h)
      fill(&m.halves[(2 * i + h) * d], index[m.parents[i]].halves + h,
           &depth[(2 * matched[i] + h) * 2 * samples]);
  m.noise.resize(d);
#pragma omp parallel for schedule(static) num_threads(threads)
  for (size_t q = 0; q < d; ++q) {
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
  }
  return m;
}

void load_hits(Model &m, const string &table) {
  m.markers.assign(size_t(m.n) * 120, 0);
  unordered_map<string, int> index;
  for (int i = 0; i < m.n; ++i)
    index.emplace(m.names[i], i);
  istringstream lines(table);
  string line, name;
  while (getline(lines, line)) {
    istringstream row(line);
    row >> name;
    auto it = index.find(name);
    if (it == index.end())
      continue;
    int group;
    while (row >> group) {
      if (group < 0 || group >= 120)
        throw runtime_error("invalid marker group");
      m.markers[size_t(it->second) * 120 + group] = 1;
    }
  }
}
} // namespace rb_marker
