#include "model.h"
#include "../impl/rb_tasks.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <utility>
#if defined(__AVX512F__) || defined(RB_GRAPH_DISPATCH)
#include <immintrin.h>
#endif

namespace rb_marker {
using namespace std;

namespace {
constexpr int max_clusters = 6;
constexpr int restarts = 10;
constexpr int max_iterations = 200;
constexpr size_t silhouette_limit = 600;
constexpr double split_threshold = .70;

// Standardized dual-depth profiles in Fisher member order.
struct Profiles {
  size_t n, d;
  vector<float> values;
  vector<uint64_t> bp;
  // A seed is a row of this matrix until the first Lloyd update.
  vector<double> squared{};

  const double *distances(size_t i) const {
    return squared.empty() ? nullptr : squared.data() + i * n;
  }

  const float *row(size_t i) const { return values.data() + i * d; }
};

#if defined(RB_GRAPH_DISPATCH) && !defined(__AVX512F__)
// Keep the same four independent sums and final pairwise additions as the
// portable kernel. A vector lane always accumulates the same coordinates.
__attribute__((target("avx")))
double squared_avx(const float *a, const float *b, size_t d) {
  __m256d sums = _mm256_setzero_pd();
  size_t i = 0;
  for (; i + 4 <= d; i += 4) {
    const auto delta = _mm256_cvtps_pd(_mm_sub_ps(_mm_loadu_ps(a + i), _mm_loadu_ps(b + i)));
    sums = _mm256_add_pd(sums, _mm256_mul_pd(delta, delta));
  }
  const auto pairs = _mm256_hadd_pd(sums, sums);
  double result = _mm_cvtsd_f64(_mm256_castpd256_pd128(pairs)) +
                  _mm_cvtsd_f64(_mm256_extractf128_pd(pairs, 1));
  for (; i < d; ++i) {
    const double delta = a[i] - b[i];
    result += delta * delta;
  }
  return result;
}
#endif

// Subtract in input precision and widen before squaring. Keep the same
// reduction order for seeding, Lloyd assignments and silhouette distances.
double block_square(const float *a, const float *b, size_t d) {
  if (d == 2) {
    const double x = a[0] - b[0], y = a[1] - b[1];
    return x * x + y * y;
  }
#if defined(RB_GRAPH_DISPATCH) && !defined(__AVX512F__)
  if (__builtin_cpu_supports("avx")) return squared_avx(a, b, d);
#endif
  size_t i = 0;
  double sum = 0.;
#ifdef __AVX512F__
  if (d >= 16) {
    __m512d lo = _mm512_setzero_pd(), hi = _mm512_setzero_pd();
    for (; i + 16 <= d; i += 16) {
      const auto x = _mm512_cvtps_pd(_mm256_sub_ps(_mm256_loadu_ps(a + i), _mm256_loadu_ps(b + i)));
      const auto y = _mm512_cvtps_pd(_mm256_sub_ps(_mm256_loadu_ps(a + i + 8), _mm256_loadu_ps(b + i + 8)));
      lo = _mm512_fmadd_pd(x, x, lo);
      hi = _mm512_fmadd_pd(y, y, hi);
    }
    sum = _mm512_reduce_add_pd(_mm512_add_pd(lo, hi));
  }
#endif
  double partial[4]{};
  for (; i + 4 <= d; i += 4) {
    for (size_t j = 0; j < 4; ++j) {
      const double delta = a[i + j] - b[i + j];
      partial[j] += delta * delta;
    }
  }
  sum += (partial[0] + partial[1]) + (partial[2] + partial[3]);
  for (; i < d; ++i) {
    const double delta = a[i] - b[i];
    sum += delta * delta;
  }
  return sum;
}

#if defined(RB_GRAPH_DISPATCH) && !defined(__AVX512F__)
// Process both depth blocks in parallel, preserving the four partial sums
// in each half and the scalar order of the last two coordinates.
__attribute__((target("avx512f")))
double paired_square(const float *a, const float *b, size_t m) {
  __m512d sums = _mm512_setzero_pd();
  size_t i = 0;
  for (; i + 4 <= m; i += 4) {
    const auto x = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(a + i)),
                                        _mm_loadu_ps(a + m + i), 1);
    const auto y = _mm256_insertf128_ps(_mm256_castps128_ps256(_mm_loadu_ps(b + i)),
                                        _mm_loadu_ps(b + m + i), 1);
    const auto delta = _mm512_cvtps_pd(_mm256_sub_ps(x, y));
    sums = _mm512_add_pd(sums, _mm512_mul_pd(delta, delta));
  }
  const auto pairs = _mm256_hadd_pd(_mm512_castpd512_pd256(sums), _mm512_extractf64x4_pd(sums, 1));
  auto total = _mm_add_pd(_mm256_castpd256_pd128(pairs), _mm256_extractf128_pd(pairs, 1));
  for (; i < m; ++i) {
    const auto delta = _mm_set_pd(a[m + i] - b[m + i], a[i] - b[i]);
    total = _mm_add_pd(total, _mm_mul_pd(delta, delta));
  }
  return _mm_cvtsd_f64(total) + _mm_cvtsd_f64(_mm_unpackhi_pd(total, total));
}
#endif

// Swapping the two depth blocks only exchanges the two operands.
double squared_distance(const float *a, const float *b, size_t d) {
  const size_t m = d / 2;
#if defined(RB_GRAPH_DISPATCH) && !defined(__AVX512F__)
  if (m >= 4 && __builtin_cpu_supports("avx512f")) return paired_square(a, b, m);
#endif
  return block_square(a, b, m) + block_square(a + m, b + m, m);
}

using SeedRows = array<const double *, max_clusters>;

// K-means++ samples in proportion to squared distance to the nearest seed.
void initialize(const Profiles &x, int k, mt19937 &rng, float *centres,
                vector<double> &nearest, SeedRows &seeds) {
  uniform_int_distribution<size_t> uniform(0, x.n - 1);
  const auto first = uniform(rng);
  seeds[0] = x.distances(first);
  copy_n(x.row(first), x.d, centres);
  fill(nearest.begin(), nearest.end(), numeric_limits<double>::infinity());
  for (int c = 1; c < k; ++c) {
    if (const auto *dist = seeds[c - 1]) {
      for (size_t i = 0; i < x.n; ++i) nearest[i] = min(nearest[i], dist[i]);
    } else {
      const float *last = centres + (c - 1) * x.d;
      for (size_t i = 0; i < x.n; ++i)
        nearest[i] = min(nearest[i], squared_distance(x.row(i), last, x.d));
    }
    const double total = accumulate(nearest.begin(), nearest.end(), 0.);
    size_t pick = x.n - 1;
    if (total > 0.) {
      const double draw = uniform_real_distribution<double>(0., total)(rng);
      double cumulative = 0.;
      for (size_t i = 0; i < x.n; ++i) {
        cumulative += nearest[i];
        if (cumulative >= draw) {
          pick = i;
          break;
        }
      }
    } else {
      pick = uniform(rng);
    }
    seeds[c] = x.distances(pick);
    copy_n(x.row(pick), x.d, centres + c * x.d);
  }
}

struct Fit {
  vector<int> labels;
  double inertia = 0.;
};

#if defined(RB_GRAPH_DISPATCH) && !defined(__AVX512F__)
__attribute__((target("avx512f")))
void add_row_avx512(double *sums, const float *row, double bp, size_t d) {
  const auto weight = _mm512_set1_pd(bp);
  size_t j = 0;
  for (; j + 8 <= d; j += 8) {
    const auto y = _mm512_cvtps_pd(_mm256_loadu_ps(row + j));
    _mm512_storeu_pd(sums + j, _mm512_add_pd(_mm512_loadu_pd(sums + j), _mm512_mul_pd(y, weight)));
  }
  for (; j < d; ++j) sums[j] += bp * row[j];
}
#endif

Fit lloyd(const Profiles &x, int k, float *centres, const SeedRows &seeds = {}) {
  Fit fit;
  fit.labels.resize(x.n);
  vector<double> sums(k * x.d);
  vector<double> gap(x.n);
  double twice_shift = 0.;
  // Round the gap down conservatively. Allow for float subtraction in
  // both distance evaluations and double rounding in sums and shifts.
  // This changes only whether to recheck a point, never the tie rule.
  const double error = 8 * (numeric_limits<float>::epsilon() +
                            (x.d + max_iterations) * numeric_limits<double>::epsilon());
  for (int iteration = 0; iteration < max_iterations; ++iteration) {
    unsigned changed = 0;
    for (size_t i = 0; i < x.n; ++i) {
      const float *row = x.row(i);
      int best = fit.labels[i];
      // Any distance changes by at most the largest centre movement. The
      // gap between the closest two can thus shrink by at most twice that.
      gap[i] -= twice_shift;
      if (!(gap[i] > 0.)) {
        best = 0;
        auto dist = [&](int c) {
          if (iteration == 0 && seeds[c]) return seeds[c][i];
          return squared_distance(row, centres + c * x.d, x.d);
        };
        double distance = dist(0);
        double runner = numeric_limits<double>::infinity();
        for (int c = 1; c < k; ++c) {
          const double candidate = dist(c);
          if (candidate < distance) {
            runner = distance;
            best = c;
            distance = candidate;
          } else {
            runner = min(runner, candidate);
          }
        }
        gap[i] = sqrt(runner) * (1. - error) - sqrt(distance);
        if (fit.labels[i] != best)
          changed |= (1u << fit.labels[i]) | (1u << best);
        fit.labels[i] = best;
      }
    }
    // Once initialized, an unchanged set of members has exactly the same
    // centre. Rebuild only changed centres, still in original member order.
    if (iteration && !changed) break;
    fill(sums.begin(), sums.end(), 0.);
    array<uint64_t, max_clusters> mass{};
    for (size_t i = 0; i < x.n; ++i) {
      const int best = fit.labels[i];
      if (iteration && !(changed & (1u << best))) continue;
      mass[best] += x.bp[i];
      double *sum = sums.data() + best * x.d;
      const float *row = x.row(i);
#if defined(RB_GRAPH_DISPATCH) && !defined(__AVX512F__)
      if (x.d >= 8 && __builtin_cpu_supports("avx512f")) {
        add_row_avx512(sum, row, x.bp[i], x.d);
        continue;
      }
#endif
      for (size_t j = 0; j < x.d; ++j) sum[j] += double(x.bp[i]) * row[j];
    }
    double shift2 = 0.;
    for (int c = 0; c < k; ++c) {
      if (!mass[c]) continue;
      double moved[2]{};
      for (size_t j = 0; j < x.d; ++j) {
        const auto u = c * x.d + j;
        const float value = float(sums[u] / mass[c]);
        const double delta = double(value) - centres[u];
        moved[j >= x.d / 2] += delta * delta;
        centres[u] = value;
      }
      shift2 = max(shift2, moved[0] + moved[1]);
    }
    twice_shift = 2. * sqrt(shift2);
    if (!changed) break;
  }
  for (size_t i = 0; i < x.n; ++i)
    fit.inertia += double(x.bp[i]) * squared_distance(x.row(i), centres + fit.labels[i] * x.d, x.d);
  return fit;
}

vector<int> kmeans(const Profiles &x, int k, mt19937 &rng) {
  // Consume randomness in restart order, including for large parents whose
  // independent Lloyd fits can share the existing OpenMP team.
  vector<float> centres(restarts * k * x.d);
  vector<double> nearest(x.n);
  array<SeedRows, restarts> seeds{};
  for (int r = 0; r < restarts; ++r)
    initialize(x, k, rng, centres.data() + r * k * x.d, nearest, seeds[r]);
  array<Fit, restarts> fits;
  auto fit = [&](size_t r) {
    fits[r] = lloyd(x, k, centres.data() + r * k * x.d, seeds[r]);
  };
  if (x.n >= 1024 && omp_in_parallel())
    rb_tasks::each(restarts, omp_get_num_threads(), fit);
  else
    for (int r = 0; r < restarts; ++r) fit(r);

  // Equal inertia selects the earliest restart, regardless of task order.
  auto best = min_element(fits.begin(), fits.end(),
                          [](const Fit &a, const Fit &b) { return a.inertia < b.inertia; });
  return std::move(best->labels);
}

double silhouette(const Profiles &x, const vector<int> &labels, int k, mt19937 &rng) {
  vector<size_t> sample(x.n);
  iota(sample.begin(), sample.end(), 0);
  if (x.n > silhouette_limit) {
    shuffle(sample.begin(), sample.end(), rng);
    sample.resize(silhouette_limit);
  }
  const size_t n = sample.size();
  array<size_t, max_clusters> count{};
  for (size_t i : sample) ++count[labels[i]];
  const size_t represented = count_if(count.begin(), count.end(), [](size_t v) { return v > 0; });
  if (represented < 2 || represented == n) return -1.;

  vector<double> sums(n * k);
  for (size_t i = 0; i < n; ++i) {
    const size_t a = sample[i];
    const auto *cached = x.distances(a);
    for (size_t j = i + 1; j < n; ++j) {
      const size_t b = sample[j];
      const double distance = sqrt(cached ? cached[b] : squared_distance(x.row(a), x.row(b), x.d));
      sums[i * k + labels[b]] += distance;
      sums[j * k + labels[a]] += distance;
    }
  }
  double score = 0.;
  for (size_t i = 0; i < n; ++i) {
    const int own = labels[sample[i]];
    if (count[own] <= 1) continue; // Singletons contribute zero to the mean.
    const double *row = sums.data() + i * k;
    const double a = row[own] / (count[own] - 1);
    double b = numeric_limits<double>::infinity();
    for (int c = 0; c < k; ++c)
      if (c != own && count[c]) b = min(b, row[c] / count[c]);
    if (max(a, b) > 0.) score += (b - a) / max(a, b);
  }
  return score / n;
}
} // namespace

FisherBins split_by_depth(const DepthFeatures &depth, const vector<size_t> &members,
                          const vector<double> &scale, size_t parent, uint64_t seed) {
  const size_t n = members.size(), d = depth.d;
  if (n < 3) return {};
  Profiles x{n, d, vector<float>(n * d), vector<uint64_t>(n)};
  for (size_t i = 0; i < n; ++i) {
    x.bp[i] = depth.lengths[members[i]];
    const float *row = depth.row(members[i]);
    for (size_t j = 0; j < d; ++j) x.values[i * d + j] = float(row[j] * scale[j]);
  }

  mt19937 rng(unsigned(seed + parent * 2654435761ULL));
  double best = -1.;
  int best_k = 1;
  vector<int> assignment;
  // Share exact distances across restarts and K without changing sampling.
  // Bound the cache by the work of the sampled silhouette trials. Large
  // parents continue to compute distances on demand.
  constexpr size_t budget = (max_clusters - 1) * silhouette_limit * silhouette_limit;
  if (n > 3 && n <= budget / n) {
    x.squared.resize(n * n);
    for (size_t i = 0; i < n; ++i)
      for (size_t j = i + 1; j < n; ++j) {
        const auto sq = squared_distance(x.row(i), x.row(j), d);
        x.squared[i * n + j] = x.squared[j * n + i] = sq;
      }
  }
  for (int k = 2; k <= min(max_clusters, int(n) - 1); ++k) {
    auto labels = kmeans(x, k, rng);
    if (all_of(labels.begin(), labels.end(), [&](int c) { return c == labels.front(); })) continue;
    const double score = silhouette(x, labels, k, rng);
    if (score > best) {
      best = score;
      best_k = k;
      assignment = std::move(labels);
    }
  }
  if (best < split_threshold) return {};
  FisherBins children(best_k);
  for (size_t i = 0; i < n; ++i) children[assignment[i]].push_back(members[i]);
  children.erase(remove_if(children.begin(), children.end(),
                           [](const auto &child) { return child.empty(); }), children.end());
  return children;
}
} // namespace rb_marker
