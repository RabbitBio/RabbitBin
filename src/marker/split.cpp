#include "model.h"
#include "../impl/rb_tasks.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <utility>
#ifdef __AVX512F__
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

// Rows are the parent's log(1 + depth) profiles, in Fisher member order.
struct Profiles {
  size_t n, d;
  vector<float> values;

  const float *row(size_t i) const { return values.data() + i * d; }
};

// Subtract in input precision and widen before squaring. Keep the same
// reduction order for seeding, Lloyd assignments and silhouette distances.
double squared_distance(const float *a, const float *b, size_t d) {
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

// K-means++ samples in proportion to squared distance to the nearest seed.
void initialize(const Profiles &x, int k, mt19937 &rng, float *centres, vector<double> &nearest) {
  uniform_int_distribution<size_t> uniform(0, x.n - 1);
  copy_n(x.row(uniform(rng)), x.d, centres);
  fill(nearest.begin(), nearest.end(), numeric_limits<double>::infinity());
  for (int c = 1; c < k; ++c) {
    const float *last = centres + (c - 1) * x.d;
    for (size_t i = 0; i < x.n; ++i)
      nearest[i] = min(nearest[i], squared_distance(x.row(i), last, x.d));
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
    copy_n(x.row(pick), x.d, centres + c * x.d);
  }
}

struct Fit {
  vector<int> labels;
  double inertia = 0.;
};

Fit lloyd(const Profiles &x, int k, float *centres) {
  Fit fit;
  fit.labels.resize(x.n);
  vector<double> sums(k * x.d);
  for (int iteration = 0; iteration < max_iterations; ++iteration) {
    bool changed = false;
    fill(sums.begin(), sums.end(), 0.);
    array<size_t, max_clusters> count{};
    for (size_t i = 0; i < x.n; ++i) {
      const float *row = x.row(i);
      int best = 0;
      double distance = squared_distance(row, centres, x.d);
      for (int c = 1; c < k; ++c) {
        const double candidate = squared_distance(row, centres + c * x.d, x.d);
        if (candidate < distance) {
          best = c;
          distance = candidate;
        }
      }
      if (fit.labels[i] != best) changed = true;
      fit.labels[i] = best;
      ++count[best];
      double *sum = sums.data() + best * x.d;
      for (size_t j = 0; j < x.d; ++j) sum[j] += row[j];
    }
    for (int c = 0; c < k; ++c) {
      if (!count[c]) continue;
      for (size_t j = 0; j < x.d; ++j)
        centres[c * x.d + j] = float(sums[c * x.d + j] / count[c]);
    }
    if (!changed) break;
  }
  for (size_t i = 0; i < x.n; ++i)
    fit.inertia += squared_distance(x.row(i), centres + fit.labels[i] * x.d, x.d);
  return fit;
}

vector<int> kmeans(const Profiles &x, int k, mt19937 &rng) {
  // Consume randomness in restart order, including for large parents whose
  // independent Lloyd fits can share the existing OpenMP team.
  vector<float> centres(restarts * k * x.d);
  vector<double> nearest(x.n);
  for (int r = 0; r < restarts; ++r)
    initialize(x, k, rng, centres.data() + r * k * x.d, nearest);
  array<Fit, restarts> fits;
  auto fit = [&](size_t r) { fits[r] = lloyd(x, k, centres.data() + r * k * x.d); };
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
    for (size_t j = i + 1; j < n; ++j) {
      const size_t b = sample[j];
      const double distance = sqrt(squared_distance(x.row(a), x.row(b), x.d));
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
                          size_t parent, uint64_t seed) {
  const size_t n = members.size(), d = depth.d;
  if (n < 3) return {};
  Profiles x{n, d, vector<float>(n * d)};
  for (size_t i = 0; i < n; ++i) {
    const float *raw = depth.raw_large + members[i] * d;
    for (size_t j = 0; j < d; ++j) x.values[i * d + j] = float(log(1. + double(raw[j])));
  }

  mt19937 rng(unsigned(seed + parent * 2654435761ULL));
  double best = -1.;
  int best_k = 1;
  vector<int> assignment;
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
