// Sparse Gaussian fitting, held-out calibration and marker-compatible mergers.
// The reference formulas are in scripts/marker/{fast_models,models}.py.
#include "model.h"
#include "nearest_screen.h"
#include "../impl/rb_tasks.h"
#include "kernels.h"
#include <algorithm>
#include <bitset>
#include <cmath>
#include <cstring>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <unordered_set>

namespace rb_marker {
using namespace std;

Labels compact(Labels labels, const Model &m, size_t minimum, bool appearance) {
  // Candidate labels are usually much denser than the input row space.
  // Keep the original numeric order for non-appearance compaction.
  int extent = 0;
  for (int id : labels)
    if (id >= 0) extent = max(extent, id + 1);
  if (!extent) return labels;
  vector<uint64_t> sizes(extent);
  for (int i = 0; i < m.n; ++i)
    if (labels[i] >= 0)
      sizes[labels[i]] += m.lengths[i];
  Labels ids(extent, -1);
  int count = 0;
  if (!appearance)
    for (int j = 0; j < extent; ++j)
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
// Keep each contiguous row block in the worker's own storage. The
// next iteration transposes the blocks in order, with no global CSR copy.
struct alignas(64) SparsePart {
  int first = 0;
  Labels offsets, columns;
  vector<float> values;
  void reset(int begin, size_t count) {
    first = begin;
    offsets.resize(count + 1);
    offsets[0] = 0;
    columns.clear();
    values.clear();
  }
  RbSoftSlice view() const {
    return {first, int64_t(offsets.size() - 1), offsets.data(), columns.data(), values.data()};
  }
};
using Sparse = vector<SparsePart>;

Sparse initial_rows(const Labels &labels, int threads) {
  const size_t n = labels.size();
  const size_t blocks = min(size_t(threads), (n + 1023) / 1024);
  Sparse result(blocks);
  rb_tasks::each(blocks, threads, [&](size_t b) {
    auto &part = result[b];
    size_t begin = n * b / blocks, end = n * (b + 1) / blocks;
    part.reset(begin, end - begin);
    part.columns.reserve(end - begin);
    for (size_t i = begin; i < end; ++i) {
      if (labels[i] >= 0) part.columns.push_back(labels[i]);
      part.offsets[i + 1 - begin] = part.columns.size();
    }
    part.values.assign(part.columns.size(), 1.f);
  });
  return result;
}

struct Parameters {
  int k, d;
  vector<float> mass, mean, variance, occupancy;
  Parameters(const Model &m, int ncluster, const Sparse &r, int threads)
      : k(ncluster), d(m.d), mass(k), mean(size_t(k) * d), variance(size_t(k) * d), occupancy(k) {
    vector<double> measured(k);
    vector<RbSoftSlice> slices;
    slices.reserve(r.size());
    for (const auto &part : r) slices.push_back(part.view());
    rb_soft_slices(d, k, m.x.data(), slices.data(), slices.size(), m.weights.data(),
                   m.measurements.data(), threads, mass.data(), mean.data(), variance.data(),
                   measured.data(), occupancy.data());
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
constexpr int lanes = 32;
#ifdef RB_MARKER_AVX512
constexpr int queries = NearestScreen::batch;
#else
constexpr int queries = 4;
#endif
#ifdef RB_MARKER_AVX512
// Keep the queries' sums in registers for the entire tile. The marker
// target disables contraction, so each square rounds before the addition.
__attribute__((target("avx512f")))
void distances512(const float *centers, const float *x, int dims, const float *limit,
                  float *out, uint32_t *passed) {
  static_assert(lanes == 32 && queries == 8);
  __m512 left[queries], right[queries];
  for (int r = 0; r < queries; ++r)
    left[r] = right[r] = _mm512_setzero_ps();
  for (int j = 0; j < dims; ++j) {
    const __m512 lo = _mm512_loadu_ps(centers + j * lanes);
    const __m512 hi = _mm512_loadu_ps(centers + j * lanes + 16);
    for (int r = 0; r < queries; ++r) {
      const __m512 value = _mm512_set1_ps(x[r * dims + j]);
      const __m512 a = _mm512_sub_ps(lo, value);
      const __m512 b = _mm512_sub_ps(hi, value);
      left[r] = _mm512_add_ps(left[r], _mm512_mul_ps(a, a));
      right[r] = _mm512_add_ps(right[r], _mm512_mul_ps(b, b));
    }
  }
  for (int r = 0; r < queries; ++r) {
    const __m512 cutoff = _mm512_set1_ps(limit[r]);
    // Unordered values must reach the scalar tie/NaN handling below.
    const uint32_t lo = _mm512_cmp_ps_mask(left[r], cutoff, _CMP_NGE_UQ);
    const uint32_t hi = _mm512_cmp_ps_mask(right[r], cutoff, _CMP_NGE_UQ);
    passed[r] = lo | (hi << 16);
    if (passed[r]) {
      _mm512_storeu_ps(out + r * lanes, left[r]);
      _mm512_storeu_ps(out + r * lanes + 16, right[r]);
    }
  }
}

__attribute__((target_clones("avx2", "default")))
#endif
void distances(const float *centers, const float *x, int dims, const float *limit,
               float *out, uint32_t *passed) {
  alignas(64) float sums[queries][lanes] = {};
  // Keep one partial distance live across four coordinates. This reduces
  // loads and stores of the tile while preserving the original addition
  // order, including tails and exact ties in the nearest-centre list.
  int q = 0;
  for (; q + 4 <= dims; q += 4) {
    const float *row = centers + q * lanes;
#pragma omp simd
    for (int b = 0; b < lanes; ++b) {
      for (int r = 0; r < queries; ++r) {
        const float *v = x + r * dims + q;
        float sum = sums[r][b];
        const float d0 = row[b] - v[0];
        const float d1 = row[lanes + b] - v[1];
        const float d2 = row[2 * lanes + b] - v[2];
        const float d3 = row[3 * lanes + b] - v[3];
        sum += d0 * d0;
        sum += d1 * d1;
        sum += d2 * d2;
        sum += d3 * d3;
        sums[r][b] = sum;
      }
    }
  }
  for (; q < dims; ++q) {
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
  // The kth distance can only decrease as we insert finite candidates.
  // Skip whole tiles without writing them out, then visit the remaining
  // lanes in order so equal distances still favour the earlier centre.
  static_assert(lanes == 32, "one bit per centre");
  for (int r = 0; r < queries; ++r) {
    uint32_t bits = 0;
#pragma omp simd reduction(| : bits)
    for (int u = 0; u < lanes; ++u)
      bits |= uint32_t(!(sums[r][u] >= limit[r])) << u;
    passed[r] = bits;
    if (bits) std::memcpy(out + r * lanes, sums[r], sizeof(sums[r]));
  }
}

struct Nearest {
  int first, d, blocks;
  Labels active;
  vector<float> scale, centers;
#ifdef RB_MARKER_AVX512
  unique_ptr<NearestScreen> filter;
#endif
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
#ifdef RB_MARKER_AVX512
    filter = make_unique<NearestScreen>(centers.data(), active.size(), d);
#endif
  }
  struct Buffer {
    vector<float> query, scratch;
    vector<uint32_t> masks;
    explicit Buffer(const Nearest &index) : query(size_t(queries) * index.d) {
#ifdef RB_MARKER_AVX512
      scratch.resize(index.filter->scratch_size());
      masks.resize(scratch.size() / lanes);
#endif
    }
  };
  void search(const float *x, int stride, const int32_t *rows, size_t nrows, int top,
              int width, int offset, int32_t *ids, Buffer &buffer) const {
    const int k = min<int>(top, active.size());
    auto &query = buffer.query;
    auto measure = distances;
#ifdef RB_MARKER_AVX512
    if (__builtin_cpu_supports("avx512f")) measure = distances512;
    static_assert(queries == NearestScreen::batch && lanes == NearestScreen::width);
    const auto &screen = *filter;
    auto &scratch = buffer.scratch;
    auto &masks = buffer.masks;
#endif
    for (int t = 0; t < int(nrows); t += queries) {
      int count = min<int>(queries, nrows - t);
      // Keep the insertion lists local while scanning all centres.
      // Commit each result once, in query order, including unset slots.
      float best[queries][8];
      int32_t nearest[queries][8];
      for (int r = 0; r < count; ++r) {
        fill_n(best[r], k, numeric_limits<float>::infinity());
        fill_n(nearest[r], k, -1);
        const size_t row = rows ? rows[t + r] : t + r;
        const float *src = x + row * stride + first;
        for (int j = 0; j < d; ++j)
          query[r * d + j] = src[j] / scale[j];
      }
      auto insert = [&](int r, int c, float v) {
        auto *indices = nearest[r];
        int a = k - 1;
        while (a && v < best[r][a - 1]) {
          best[r][a] = best[r][a - 1];
          indices[a] = indices[a - 1];
          --a;
        }
        best[r][a] = v;
        indices[a] = active[c];
      };
#ifdef RB_MARKER_AVX512
      if (!scratch.empty() && count == queries && k <= 8 &&
          screen.candidates(centers.data(), query.data(), scratch.data(), masks.data(), k)) {
        for (int r = 0; r < queries; ++r) {
          for (int b = 0; b < blocks; ++b) {
            uint32_t bits = masks[r * blocks + b];
            while (bits) {
              const int c = b * lanes + __builtin_ctz(bits);
              bits &= bits - 1;
              const float v = screen.distance(c, query.data() + r * d);
              if (v < best[r][k - 1]) insert(r, c, v);
            }
          }
        }
      } else
#endif
      {
        for (int b = 0; b < blocks; ++b) {
          alignas(64) float dist[queries * lanes];
          float limit[queries] = {};
          for (int r = 0; r < count; ++r) limit[r] = best[r][k - 1];
          uint32_t passed[queries];
          measure(&centers[size_t(b) * lanes * d], query.data(), d, limit, dist, passed);
          const int size = min<int>(lanes, active.size() - b * lanes);
          const uint32_t valid = ~uint32_t(0) >> (lanes - size);
          for (int r = 0; r < count; ++r) {
            uint32_t bits = passed[r] & valid;
            while (bits) {
              const int u = __builtin_ctz(bits);
              bits &= bits - 1;
              float v = dist[r * lanes + u];
              if (v >= best[r][k - 1])
                continue;
              // A NaN breaks monotonicity. Resume the scalar scan for
              // every subsequent lane, even those above the old cutoff.
              if (std::isnan(v)) bits = valid & (~uint32_t(1) << u);
              insert(r, b * lanes + u, v);
            }
          }
        }
      }
      for (int r = 0; r < count; ++r)
        copy_n(nearest[r], k, ids + size_t(t + r) * width + offset);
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
  rb_tasks::each(rows.size(), threads, [&](size_t r) {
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
  });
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
  Labels query;
  if (!recruit) {
    for (int i = 0; i < n; ++i)
      if (labels[i] < 0) query.push_back(i);
    if (query.empty()) return labels;
  }
  Sparse r = initial_rows(labels, threads);
  // Each worker carries a tile all the way from both nearest-neighbour
  // searches to the posterior. No synchronization is needed between tiles.
  // Only the last tile can have a partial SIMD group.
  constexpr size_t tile = 1024;
  static_assert(tile % queries == 0, "do not split SIMD query groups");
  const size_t total = recruit ? size_t(n) : query.size();
  const size_t tiles = (total + tile - 1) / tile;
  const size_t blocks = min(tiles, size_t(threads) * 8);
  vector<size_t> starts(blocks + 1);
  for (size_t i = 0; i <= blocks; ++i)
    starts[i] = min(total, (tiles * i / blocks) * tile);
  Labels next = labels;
  for (int it = 0; it < iterations; ++it) {
    Parameters p(m, k, r, threads);
    Nearest a(p, 0, 32), b(p, 32, m.d - 32);
    int half = min<int>(6, a.active.size()), width = 1 + 2 * half;
    const bool keep = it + 1 < iterations;
    if (keep) r.resize(blocks);
    else Sparse().swap(r);
    const double threshold = cutoff(m, labels, k, threads);
    rb_tasks::each(blocks, threads, [&](size_t block) {
      Nearest::Buffer left(a), right(b);
      Labels ids(tile * width);
      vector<float> scores(tile * width);
      vector<double> terms(m.d);
      if (keep) r[block].reset(starts[block], starts[block + 1] - starts[block]);
      for (size_t first = starts[block]; first < starts[block + 1]; first += tile) {
        const size_t count = min(tile, starts[block + 1] - first);
        const auto *rows = recruit ? nullptr : query.data() + first;
        const size_t offset = recruit ? first : 0;
        const float *x = m.x.data() + offset * m.d;
        const auto *lengths = m.lengths.data() + offset;
        a.search(x, m.d, rows, count, 6, width, 1, ids.data(), left);
        b.search(x, m.d, rows, count, 6, width, 1 + half, ids.data(), right);
        for (size_t z = 0; z < count; ++z) {
          int32_t *row = &ids[z * width];
          row[0] = labels[rows ? rows[z] : first + z];
          sort(row, row + width);
          for (int j = width - 1; j > 0; --j)
            if (row[j] == row[j - 1]) row[j] = -1;
        }
        rb_score_block(count, m.d, width, rows, x, lengths, ids.data(), p.mean.data(),
                       p.variance.data(), m.noise.data(), 1, 1, terms.data(), scores.data());
        for (size_t z = 0; z < count; ++z) {
          const int i = rows ? rows[z] : first + z, old = labels[i];
          const auto *c = &ids[z * width];
          auto *s = &scores[z * width];
          const int best = max_element(s, s + width) - s;
          const float peak = s[best];
          int id = -1;
          if (!(old < 0 && peak < threshold)) {
            float own = neg, sum = 0;
            for (int j = 0; j < width; ++j) {
              if (c[j] == old) own = s[j];
              sum += exp(s[j] - peak);
            }
            const float normalizer = peak + log(sum);
            sum = 0;
            for (int j = 0; j < width; ++j) {
              s[j] = exp(s[j] - normalizer);
              sum += s[j];
            }
            for (int j = 0; j < width; ++j) s[j] /= sum;
            id = c[best];
            if (old >= 0) {
              if (peak - own < 5) id = old;
            } else if (s[best] < .9f) id = -1;
          }
          next[i] = id;
          if (it == 0 && recruit && old < 0) (*recruit)[i] = id;
          if (keep) {
            auto &part = r[block];
            // Preserve component order, including subnormal probabilities.
            if (id >= 0)
              for (int j = 0; j < width; ++j)
                if (c[j] >= 0 && s[j] != 0.f) {
                  part.columns.push_back(c[j]);
                  part.values.push_back(s[j]);
                }
            part.offsets[i + 1 - part.first] = part.columns.size();
          }
        }
      }
    });
    const bool again = keep && labels != next;
    labels.swap(next);
    if (!again) break;
  }
  return labels;
}

Labels merge(const Model &m, Labels split, int threads) {
  Labels labels = compact(move(split), m, 20000);
  int k = *max_element(labels.begin(), labels.end()) + 1;
  if (!k)
    return labels;
  Parameters p(m, k, initial_rows(labels, threads), threads);
  vector<bitset<120>> present(k);
  for (int i = 0; i < m.n; ++i)
    if (labels[i] >= 0)
      for (size_t j = m.marker_offsets[i]; j < m.marker_offsets[i + 1]; ++j)
        present[labels[i]].set(m.marker_groups[j]);
  int d = m.d;
  for (int i = 0; i < k; ++i)
    for (int j = 0; j < d; ++j) {
      float &v = p.variance[size_t(i) * d + j];
      v = (v + m.noise[j]) / max(1.f, sqrt(p.occupancy[i]));
    }
  Labels uf(k);
  iota(uf.begin(), uf.end(), 0);
  Labels near(size_t(k) * 8, -1);
  const Nearest index(p, 0, d, true);
  rb_tasks::ranges((k + queries - 1) / queries, threads, [&](size_t begin, size_t end) {
    Nearest::Buffer buf(index);
    size_t first = begin * queries;
    index.search(p.mean.data() + first * d, d, nullptr, min<size_t>(k, end * queries) - first,
                 8, 8, 0, near.data() + first * 8, buf);
  });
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
