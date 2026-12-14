// Single-partition marker merging and whole-contig recruitment.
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

namespace rb_marker {
using namespace std;

Labels compact(Labels labels, const Model &m, size_t minimum, Labels *retained) {
  // Preserve numeric order when removing empty or undersized clusters.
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
  for (int j = 0; j < extent; ++j)
    if (sizes[j] >= minimum && sizes[j]) {
      if (retained) retained->push_back(j);
      ids[j] = count++;
    }
  for (int &id : labels)
    if (id >= 0) id = ids[id];
  return labels;
}

namespace {
struct Parameters {
  int k, d;
  vector<float> mass, mean, variance, occupancy;
  double exposure = 0;

  Parameters(const Model &m, const CoreRows &index, int threads)
      : k(index.size()), d(m.d), mass(k), mean(size_t(k) * d), variance(size_t(k) * d), occupancy(k) {
    vector<double> measured(k);
    core_moments(index, d, m.x.data(), m.lengths.data(), threads,
                 mass.data(), mean.data(), variance.data(), measured.data(), occupancy.data());
    for (int b = 0; b < k; ++b) {
      exposure += measured[b];
      for (int q = 0; q < d; ++q) {
        const size_t j = size_t(b) * d + q;
        const float mu = mean[j] /= mass[b];
        variance[j] = max(variance[j] / mass[b] - mu * mu, 0.f);
      }
    }
  }

  // A merge uses the within/between decomposition of the second moment.
  // The distance test keeps its own conservative uncertainty envelope.
  void join(int a, int b) {
    const float x = mass[a], y = mass[b], total = x + y;
    for (int q = 0; q < d; ++q) {
      const size_t i = size_t(a) * d + q, j = size_t(b) * d + q;
      const float diff = mean[i] - mean[j];
      variance[i] = (x * variance[i] + y * variance[j] + (x * y / total) * diff * diff) / total;
      mean[i] = (x * mean[i] + y * mean[j]) / total;
    }
    mass[a] = total;
  }

  // Recruitment only needs the retained means and variances, in label order.
  void retain(const Labels &roots) {
    k = roots.size();
    for (int i = 0; i < k; ++i) {
      const int src = roots[i];
      if (src == i) continue;
      copy_n(mean.data() + size_t(src) * d, d, mean.data() + size_t(i) * d);
      copy_n(variance.data() + size_t(src) * d, d, variance.data() + size_t(i) * d);
    }
  }

  // Pool the observed within-cluster scatter per unit of inverse length.
  // This is an empirical scale, not a separate estimate of technical error.
  vector<float> pooled_scale() const {
    vector<double> scatter(d);
    for (int b = 0; b < k; ++b)
      for (int q = 0; q < d; ++q)
        scatter[q] += double(variance[size_t(b) * d + q]) * mass[b];
    vector<float> scale(d, 1e-8f);
    for (int q = 0; q < d; ++q)
      if (scatter[q] > 0 && exposure > 0) scale[q] = scatter[q] / exposure;
    return scale;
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
  size_t active;
  vector<float> scale, centers;
#ifdef RB_MARKER_AVX512
  unique_ptr<NearestScreen> filter;
#endif
  Nearest(const Parameters &p, int start, int dims, bool merging = false)
      : first(start), d(dims), active(p.k), scale(d) {
    if (!active)
      throw runtime_error("marker model has no active components");
    blocks = (active + lanes - 1) / lanes;
    centers.resize(size_t(blocks) * lanes * d);
    for (int j = 0; j < d; ++j) {
      float mean = 0, var = 0;
      auto value = [&](int i) { return p.mean[size_t(i) * p.d + first + j]; };
      for (size_t i = 0; i < active; ++i)
        mean += value(i);
      mean /= active;
      for (size_t i = 0; i < active; ++i) {
        float diff = value(i) - mean;
        var += diff * diff;
      }
      scale[j] = max(sqrt(var / active), merging ? 1e-5f : 1e-4f);
      for (size_t b = 0; b < active; ++b)
        centers[(size_t(b) / lanes * d + j) * lanes + b % lanes] = value(b) / scale[j];
    }
#ifdef RB_MARKER_AVX512
    filter = make_unique<NearestScreen>(centers.data(), active, d);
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
    const int k = min<int>(top, active);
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
        indices[a] = c;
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
          const int size = min<int>(lanes, active - b * lanes);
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

// Predict the expected score of each core member after one additional
// independent perturbation with the same inverse-length variance. The
// expected squared residual increases by eta, and the variance by eta.
double cutoff(const Model &m, const Labels &labels, const Labels &cores,
              const Parameters &p, int threads) {
  vector<double> scores(cores.size());
  rb_tasks::ranges(scores.size(), threads, [&](size_t start, size_t end) {
    vector<double> terms(m.d);
    for (size_t r = start; r < end; ++r) {
      const size_t i = cores[r], at = size_t(labels[i]) * m.d;
      scores[r] = row_score(m.d, m.x.data() + i * m.d, p.mean.data() + at,
                            p.variance.data() + at, m.noise.data(), m.lengths[i],
                            Observation::Core, terms.data());
    }
  });
  return quantile(scores, .01);
}
} // namespace

// Utility of the better supported marker panel. Penalize both the proportion
// of duplicated groups and the excess copy count relative to panel size.
using MarkerCounts = array<int, 120>;
static double marker_utility(const MarkerCounts &counts) {
  double best = -numeric_limits<double>::infinity();
  for (auto [first, last] : {pair{0, 55}, pair{16, 120}}) {
    int present = 0, duplicated = 0, extra = 0;
    for (int j = first; j < last; ++j) {
      present += counts[j] > 0;
      duplicated += counts[j] > 1;
      extra += max(counts[j] - 1, 0);
    }
    const double score = double(present) / (last - first) -
                         .5 * duplicated / max(present, 1) - .5 * extra / (last - first);
    best = max(best, score);
  }
  return best;
}

// The core is fixed. A single batch of additions is accepted or declined
// per core, without ranking bins or assigning a rejected row to another core.
static void check_additions(const Model &m, int k, const Labels &core, const Labels &query,
                            Labels &next) {
  vector<MarkerCounts> counts(k);
  auto add = [&](int row, int bin) {
    for (size_t h = m.marker_offsets[row]; h < m.marker_offsets[row + 1]; ++h)
      ++counts[bin][m.marker_groups[h]];
  };
  for (int i = 0; i < m.n; ++i)
    if (core[i] >= 0) add(i, core[i]);
  vector<double> before(k);
  for (int j = 0; j < k; ++j)
    before[j] = marker_utility(counts[j]);
  for (int i : query)
    if (next[i] >= 0) add(i, next[i]);
  vector<unsigned char> decline(k);
  for (int j = 0; j < k; ++j)
    decline[j] = marker_utility(counts[j]) < before[j];
  for (int i : query)
    if (next[i] >= 0 && decline[next[i]]) next[i] = -1;
}

static Labels recruit(const Model &m, Labels labels, const Parameters &p, int threads) {
  const int k = p.k;
  if (!k) return labels;
  Labels query, cores;
  for (int i = 0; i < m.n; ++i)
    (labels[i] < 0 ? query : cores).push_back(i);
  if (query.empty()) return labels;
  Nearest a(p, 0, 32), b(p, 32, m.d - 32);
  const int half = min<int>(6, a.active), width = 2 * half;
  const double threshold = cutoff(m, labels, cores, p, threads);
  // Each worker carries a tile all the way from both nearest-neighbour
  // searches to the posterior. No synchronization is needed between tiles.
  // Only the last tile can have a partial SIMD group.
  constexpr size_t tile = 1024;
  static_assert(tile % queries == 0, "do not split SIMD query groups");
  const size_t total = query.size();
  const size_t tiles = (total + tile - 1) / tile;
  const size_t blocks = min(tiles, size_t(threads) * 8);
  vector<size_t> starts(blocks + 1);
  for (size_t i = 0; i <= blocks; ++i)
    starts[i] = min(total, (tiles * i / blocks) * tile);
  Labels next = labels;
  rb_tasks::each(blocks, threads, [&](size_t block) {
    Nearest::Buffer left(a), right(b);
    Labels ids(tile * width);
    vector<float> scores(tile * width);
    vector<double> terms(m.d);
    for (size_t first = starts[block]; first < starts[block + 1]; first += tile) {
      const size_t count = min(tile, starts[block + 1] - first);
      const auto *rows = query.data() + first;
      const float *x = m.x.data();
      const auto *lengths = m.lengths.data();
      a.search(x, m.d, rows, count, 6, width, 0, ids.data(), left);
      b.search(x, m.d, rows, count, 6, width, half, ids.data(), right);
      for (size_t z = 0; z < count; ++z) {
        int32_t *row = &ids[z * width];
        sort(row, row + width);
        for (int j = width - 1; j > 0; --j)
          if (row[j] == row[j - 1]) row[j] = -1;
      }
      rb_score_block(count, m.d, width, rows, x, lengths, ids.data(), p.mean.data(),
                     p.variance.data(), m.noise.data(), terms.data(), scores.data());
      for (size_t z = 0; z < count; ++z) {
        const auto *c = &ids[z * width];
        auto *scores_row = &scores[z * width];
        const int best = max_element(scores_row, scores_row + width) - scores_row;
        const float peak = scores_row[best];
        if (peak < threshold || !isfinite(peak)) continue;
        // The best softmax numerator is one after shifting by the peak.
        float sum = 0;
        for (int j = 0; j < width; ++j) sum += exp(scores_row[j] - peak);
        if (1.f / sum >= .9f) next[rows[z]] = c[best];
      }
    }
  });
  check_additions(m, k, labels, query, next);
  return next;
}

static void merge_cores(const Model &m, Labels &labels, Parameters &p, int threads) {
  const int k = p.k;
  vector<bitset<120>> present(k);
  for (int i = 0; i < m.n; ++i)
    if (labels[i] >= 0)
      for (size_t j = m.marker_offsets[i]; j < m.marker_offsets[i + 1]; ++j)
        present[labels[i]].set(m.marker_groups[j]);
  const int d = m.d;
  vector<float> spread(p.variance.size());
  for (int i = 0; i < k; ++i)
    for (int j = 0; j < d; ++j) {
      const size_t at = size_t(i) * d + j;
      spread[at] = (p.variance[at] + m.noise[j]) / max(1.f, sqrt(p.occupancy[i]));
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
      sum += diff * diff / (spread[a] + spread[b]);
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
      if (j < 0 || j == i || (present[i] & present[j]).any())
        continue;
      // In the union of two directed neighbour lists, the reverse edge
      // is redundant only if the smaller index also listed the larger.
      if (j < i) {
        const auto first = near.begin() + size_t(j) * 8;
        if (find(first, first + 8, i) != first + 8) continue;
      }
      float score = distance(i, j);
      if (score <= 1)
        edges.emplace_back(score, min(i, j), max(i, j));
    }
  sort(edges.begin(), edges.end());
  for (auto [score, a, b] : edges) {
    int i = root(a), j = root(b);
    if (i == j || (present[i] & present[j]).any() || distance(i, j) > 1)
      continue;
    p.join(i, j);
    for (int q = 0; q < d; ++q) {
      const size_t u = size_t(i) * d + q, v = size_t(j) * d + q;
      spread[u] = max(spread[u], spread[v]);
    }
    present[i] |= present[j];
    uf[j] = i;
  }
  for (int &id : labels)
    if (id >= 0)
      id = root(id);
}

Labels refine_partition(Model &m, Labels split, size_t floor, int threads) {
  if (split.empty()) return split;
  Labels labels = compact(std::move(split), m, merge_min_bp);
  const int k = *max_element(labels.begin(), labels.end()) + 1;
  if (!k) return labels;
  Parameters p(m, CoreRows(m.n, k, labels.data(), threads), threads);
  m.noise = p.pooled_scale();
  merge_cores(m, labels, p, threads);
  Labels roots;
  labels = compact(std::move(labels), m, floor, &roots);
  p.retain(roots);
  return recruit(m, std::move(labels), p, threads);
}
} // namespace rb_marker
