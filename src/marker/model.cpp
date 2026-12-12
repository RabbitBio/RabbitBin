// Sparse Gaussian fitting, held-out calibration and marker-compatible mergers.
// The reference formulas are in scripts/marker/{fast_models,models}.py.
#include "model.h"
#include "kernels.h"
#include <algorithm>
#include <bitset>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <unordered_set>

namespace rb_marker {
using namespace std;

Labels compact(Labels labels, const Model &m, size_t minimum, bool appearance) {
  vector<uint64_t> sizes(m.n);
  for (int i = 0; i < m.n; ++i)
    if (labels[i] >= 0)
      sizes[labels[i]] += m.lengths[i];
  Labels ids(m.n, -1);
  int count = 0;
  if (!appearance)
    for (int j = 0; j < m.n; ++j)
      if (sizes[j] >= minimum && sizes[j])
        ids[j] = count++;
  for (int &id : labels) {
    if (id < 0)
      continue;
    if (sizes[id] < minimum)
      id = -1;
    else {
      if (ids[id] < 0)
        ids[id] = count++;
      id = ids[id];
    }
  }
  return labels;
}

namespace {
constexpr float neg = -numeric_limits<float>::infinity();
struct Sparse {
  Labels rows, columns;
  vector<float> values;
  void clear() {
    rows.clear();
    columns.clear();
    values.clear();
    rows.push_back(0);
  }
  void append(int id, float p) {
    columns.push_back(id);
    values.push_back(p);
  }
  void end_row() { rows.push_back(columns.size()); }
  explicit Sparse(const Labels &ids) {
    clear();
    for (auto id : ids) {
      if (id >= 0)
        append(id, 1.f);
      end_row();
    }
  }
};

struct Parameters {
  int k, d;
  vector<float> mass, mean, variance, occupancy;
  Parameters(const Model &m, int ncluster, const Sparse &r, int threads)
      : k(ncluster), d(m.d), mass(k), mean(size_t(k) * d), variance(size_t(k) * d), occupancy(k) {
    vector<double> measured(k);
    rb_soft_moments(m.n, d, k, m.x.data(), r.rows.data(), r.columns.data(), r.values.data(),
                    m.weights.data(), m.measurements.data(), threads, mass.data(), mean.data(),
                    variance.data(), measured.data(), occupancy.data());
    for (int b = 0; b < k; ++b) {
      float z = max(mass[b], 1e-5f);
      for (int j = 0; j < d; ++j) {
        size_t index = size_t(b) * d + j;
        float mu = mean[index] /= z;
        float observed = max(variance[index] / z - mu * mu, 0.f);
        double v = max(observed - measured[b] / z * m.noise[j], double(m.noise[j] * .02f));
        variance[index] = (v * mass[b] + 2 * m.noise[j]) / (mass[b] + 2);
      }
    }
  }
};

// Compare several queries against a contiguous tile of transposed centroids.
// Vector lanes are distinct centroids, so SIMD width cannot reorder a sum.
constexpr int lanes = 32, queries = 4;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target_clones("avx512f", "avx2", "default")))
#endif
void distances(const float *centers, const float *x, int dims, float *out) {
  alignas(64) float sums[queries][lanes] = {};
  for (int q = 0; q < dims; ++q) {
    const float *row = centers + q * lanes;
    for (int r = 0; r < queries; ++r) {
      float val = x[r * dims + q];
#pragma omp simd
      for (int b = 0; b < lanes; ++b) {
        float diff = row[b] - val;
        sums[r][b] += diff * diff;
      }
    }
  }
  for (int r = 0; r < queries; ++r)
    copy_n(sums[r], lanes, out + r * lanes);
}

struct Nearest {
  int first, d, blocks;
  Labels active;
  vector<float> scale, centers;
  Nearest(const Parameters &p, int start, int dims, bool merging = false)
      : first(start), d(dims), scale(d) {
    for (int i = 0; i < p.k; ++i)
      if (merging || p.occupancy[i] > .01f)
        active.push_back(i);
    if (active.empty())
      throw runtime_error("marker model has no active components");
    blocks = (active.size() + lanes - 1) / lanes;
    centers.resize(size_t(blocks) * lanes * d);
    for (int j = 0; j < d; ++j) {
      float mean = 0, var = 0;
      auto value = [&](int i) { return p.mean[size_t(i) * p.d + first + j]; };
      for (int i : active)
        mean += value(i);
      mean /= active.size();
      for (int i : active) {
        float diff = value(i) - mean;
        var += diff * diff;
      }
      scale[j] = max(sqrt(var / active.size()), merging ? 1e-5f : 1e-4f);
      for (size_t b = 0; b < active.size(); ++b)
        centers[(b / lanes * d + j) * lanes + b % lanes] = value(active[b]) / scale[j];
    }
  }
  void search(const vector<float> &x, int stride, const Labels &rows, int top, int width,
              int offset, Labels &ids, int threads) const {
    const int k = min<int>(top, active.size());
#pragma omp parallel num_threads(threads)
    {
      vector<float> query(queries * d);
#pragma omp for schedule(static)
      for (int t = 0; t < int(rows.size()); t += queries) {
        int count = min<int>(queries, rows.size() - t);
        float best[queries][8];
        for (int r = 0; r < count; ++r) {
          fill_n(best[r], k, numeric_limits<float>::infinity());
          const float *src = &x[size_t(rows[t + r]) * stride + first];
          for (int j = 0; j < d; ++j)
            query[r * d + j] = src[j] / scale[j];
        }
        for (int b = 0; b < blocks; ++b) {
          alignas(64) float dist[queries * lanes];
          distances(&centers[size_t(b) * lanes * d], query.data(), d, dist);
          int size = min<int>(lanes, active.size() - b * lanes);
          for (int r = 0; r < count; ++r) {
            int *indices = &ids[size_t(rows[t + r]) * width + offset];
            for (int u = 0; u < size; ++u) {
              float v = dist[r * lanes + u];
              if (v >= best[r][k - 1])
                continue;
              int a = k - 1;
              while (a && v < best[r][a - 1]) {
                best[r][a] = best[r][a - 1];
                indices[a] = indices[a - 1];
                --a;
              }
              best[r][a] = v;
              indices[a] = active[b * lanes + u];
            }
          }
        }
      }
    }
  }
};

// PCG64 initialized with the reference seed 42. Use multiply-high bounded
// draws and partial Fisher-Yates for the fixed-size parent sample.
struct Sampler {
  using Wide = __uint128_t;
  Wide state = (Wide(0xcea44f6798798f2aULL) << 64) | 0xacbc7c9d68860ac8ULL;
  bool pending = false;
  uint32_t high = 0;
  uint32_t next() {
    pending = !pending;
    if (!pending)
      return high;
    state = state * ((Wide(0x2360ed051fc65da4ULL) << 64) | 0x4385df649fccf645ULL) +
            ((Wide(0xfa505436c9a8416eULL) << 64) | 0x66caf2e28d25abffULL);
    uint64_t x = uint64_t(state >> 64) ^ uint64_t(state);
    int r = state >> 122;
    uint64_t v = (x >> r) | (x << ((-r) & 63));
    high = v >> 32;
    return uint32_t(v);
  }
  int draw(uint32_t bound) {
    uint64_t p;
    do {
      p = uint64_t(next()) * bound;
    } while (uint32_t(p) < -bound % bound);
    return p >> 32;
  }
  void sample(Labels &rows) {
    const int n = rows.size(), take = 20000;
    if (n <= take)
      return;
    if (take > n / 50) {
      for (int i = n - 1; i >= n - take; --i)
        swap(rows[i], rows[draw(i + 1)]);
      rows.erase(rows.begin(), rows.end() - take);
    } else {
      unordered_set<int> chosen;
      for (int j = n - take; j < n; ++j)
        if (!chosen.insert(draw(j + 1)).second)
          chosen.insert(j);
      Labels subset;
      for (auto j : chosen)
        subset.push_back(rows[j]);
      rows.swap(subset);
    }
  }
};

double cutoff(const Model &m, const Labels &labels, int k, int threads) {
  const int d = m.d;
  vector<double> mass(k), sums(size_t(k) * d), squares(size_t(k) * d);
  rb_hard_moments(m.n, d, k, m.x.data(), labels.data(), m.hard_weights.data(), threads, mass.data(),
                  sums.data(), squares.data());
  Labels rows;
  for (int r = 0; r < int(m.parents.size()); ++r) {
    int i = m.parents[r], id = labels[i];
    if (id >= 0 && mass[id] - m.hard_weights[i] > 2)
      rows.push_back(r);
  }
  if (rows.empty())
    return neg;
  Sampler().sample(rows);
  vector<double> values(rows.size() * 2);
#pragma omp parallel for num_threads(threads) schedule(static)
  for (size_t r = 0; r < rows.size(); ++r) {
    int i = m.parents[rows[r]], id = labels[i];
    double w = m.hard_weights[i], z = mass[id] - w;
    uint64_t len = m.lengths[i];
    double sum[2][2] = {};
    for (int q = 0; q < d; ++q) {
      size_t idx = size_t(id) * d + q;
      float v = m.x[size_t(i) * d + q];
      double mu = (sums[idx] - v * w) / z;
      double sigma = max((squares[idx] - v * v * w) / z - mu * mu, double(m.noise[q] * .05f));
      for (int h = 0; h < 2; ++h) {
        double var = sigma + double(m.noise[q] * 2500) / (h ? len - len / 2 : len / 2);
        double diff = m.halves[(2 * size_t(rows[r]) + h) * d + q] - mu;
        sum[h][q >= 32] += -.5 * (log(var) + diff * diff / var);
      }
    }
    for (int h = 0; h < 2; ++h)
      values[r * 2 + h] = 16 * (sum[h][0] / 32 + sum[h][1] / (d - 32));
  }
  return quantile(values, .01);
}
} // namespace

Labels fit(const Model &m, Labels labels, size_t floor, int threads, Labels *recruit) {
  labels = compact(move(labels), m, floor);
  const int k = *max_element(labels.begin(), labels.end()) + 1;
  if (recruit)
    *recruit = labels;
  if (!k)
    return labels;
  const int iterations = recruit ? 6 : 1;
  const int n = m.n;
  Sparse r(labels);
  Labels query;
  for (int i = 0; i < n; ++i)
    if (recruit || labels[i] < 0)
      query.push_back(i);
  for (int it = 0; it < iterations; ++it) {
    Parameters p(m, k, r, threads);
    Nearest a(p, 0, 32), b(p, 32, m.d - 32);
    int half = min<int>(6, a.active.size()), width = 1 + 2 * half;
    Labels ids(size_t(n) * width, -1);
    a.search(m.x, m.d, query, 6, width, 1, ids, threads);
    b.search(m.x, m.d, query, 6, width, 1 + half, ids, threads);
#pragma omp parallel for schedule(static) num_threads(threads)
    for (int i = 0; i < n; ++i) {
      int *row = &ids[size_t(i) * width];
      row[0] = labels[i];
      sort(row, row + width);
      for (int j = width - 1; j > 0; --j)
        if (row[j] == row[j - 1])
          row[j] = -1;
    }
    vector<float> scores(ids.size());
    rb_score(n, m.d, width, m.x.data(), m.lengths.data(), ids.data(), p.mean.data(),
             p.variance.data(), m.noise.data(), 1, 1, threads, scores.data());
    double threshold = cutoff(m, labels, k, threads);
    Labels next = labels;
    int changed = 0;
#pragma omp parallel for num_threads(threads) schedule(static) reduction(+ : changed)
    for (size_t z = 0; z < query.size(); ++z) {
      int i = query[z], old = labels[i];
      auto c = &ids[size_t(i) * width];
      auto s = &scores[size_t(i) * width];
      int best = max_element(s, s + width) - s;
      float peak = s[best], own = neg, sum = 0;
      for (int j = 0; j < width; ++j) {
        if (c[j] == old)
          own = s[j];
        sum += exp(s[j] - peak);
      }
      float normalizer = peak + log(sum);
      sum = 0;
      for (int j = 0; j < width; ++j) {
        s[j] = exp(s[j] - normalizer);
        sum += s[j];
      }
      for (int j = 0; j < width; ++j)
        s[j] /= sum;
      int id = c[best];
      if (old >= 0) {
        if (peak - own < 5)
          id = old;
      } else if (peak < threshold || s[best] < .9f)
        id = -1;
      next[i] = id;
      if (it == 0 && recruit && old < 0)
        (*recruit)[i] = id;
      changed += (id != old);
    }
    labels.swap(next);
    if (!changed || it + 1 == iterations)
      break;
    r.clear();
    for (int i = 0; i < n; ++i) {
      if (labels[i] >= 0)
        for (int j = 0; j < width; ++j) {
          auto idx = size_t(i) * width + j;
          if (ids[idx] >= 0)
            r.append(ids[idx], scores[idx]);
        }
      r.end_row();
    }
  }
  return labels;
}

Labels merge(const Model &m, Labels split, int threads) {
  Labels labels = compact(move(split), m, 20000);
  int k = *max_element(labels.begin(), labels.end()) + 1;
  if (!k)
    return labels;
  Parameters p(m, k, Sparse(labels), threads);
  vector<bitset<120>> present(k);
  for (int i = 0; i < m.n; ++i)
    if (labels[i] >= 0)
      for (int j = 0; j < 120; ++j)
        if (m.markers[size_t(i) * 120 + j])
          present[labels[i]].set(j);
  int d = m.d;
  for (int i = 0; i < k; ++i)
    for (int j = 0; j < d; ++j) {
      float &v = p.variance[size_t(i) * d + j];
      v = (v + m.noise[j]) / max(1.f, sqrt(p.occupancy[i]));
    }
  Labels uf(k);
  iota(uf.begin(), uf.end(), 0);
  Labels near(size_t(k) * 8, -1);
  Nearest(p, 0, d, true).search(p.mean, d, uf, 8, 8, 0, near, threads);
  auto distance = [&](int i, int j) {
    float sum = 0;
    for (int q = 0; q < d; ++q) {
      size_t a = size_t(i) * d + q, b = size_t(j) * d + q;
      float diff = p.mean[a] - p.mean[b];
      sum += diff * diff / (p.variance[a] + p.variance[b]);
    }
    return sum / d;
  };
  auto root = [&](int i) {
    while (uf[i] != i) {
      uf[i] = uf[uf[i]];
      i = uf[i];
    }
    return i;
  };
  vector<tuple<float, int, int>> edges;
  for (int i = 0; i < k; ++i)
    for (int q = 0; q < 8; ++q) {
      int j = near[size_t(i) * 8 + q];
      if (j <= i || (present[i] & present[j]).any())
        continue;
      float score = distance(i, j);
      if (score <= 1)
        edges.emplace_back(score, i, j);
    }
  sort(edges.begin(), edges.end());
  for (auto [score, a, b] : edges) {
    int i = root(a), j = root(b);
    if (i == j || (present[i] & present[j]).any() || distance(i, j) > 1)
      continue;
    float total = p.mass[i] + p.mass[j];
    for (int q = 0; q < d; ++q) {
      size_t u = size_t(i) * d + q, v = size_t(j) * d + q;
      p.mean[u] = (p.mass[i] * p.mean[u] + p.mass[j] * p.mean[v]) / total;
      p.variance[u] = max(p.variance[u], p.variance[v]);
    }
    p.mass[i] = total;
    present[i] |= present[j];
    uf[j] = i;
  }
  for (int &id : labels)
    if (id >= 0)
      id = root(id);
  return labels;
}
} // namespace rb_marker
