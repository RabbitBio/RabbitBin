#include "kernels.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <omp.h>
#include <queue>
#include <tuple>
#include <vector>
#if defined(__x86_64__) && defined(__GLIBC__) && (defined(__GNUC__) || defined(__clang__)) &&      \
    !defined(RB_MARKER_NO_SIMD)
#if __GLIBC_PREREQ(2, 22)
#define RB_VECTOR_LOG 1
#include <immintrin.h>
extern "C" __attribute__((target("avx2"))) __m256d _ZGVdN4v_log(__m256d);
#endif
#endif

// Hard-label sufficient statistics in the same row order as CSR transpose
// multiplication. Fuse weighting and squaring instead of allocating two N x D
// float64 arrays on every leave-parent-out calibration. Each bin has one owner;
// changing the thread count does not change its floating-point summation order.
extern "C" void rb_hard_moments(int64_t n, int d, int k, const float *x, const int32_t *labels,
                                const double *weights, int threads, double *mass, double *sums,
                                double *squares) {
  std::vector<int64_t> offsets(k + 1, 0);
  for (int64_t i = 0; i < n; ++i)
    if (labels[i] >= 0)
      ++offsets[labels[i] + 1];
  for (int b = 0; b < k; ++b)
    offsets[b + 1] += offsets[b];
  std::vector<int64_t> rows(offsets[k]), cursor(offsets.begin(), offsets.end() - 1);
  for (int64_t i = 0; i < n; ++i)
    if (labels[i] >= 0)
      rows[cursor[labels[i]]++] = i;
#pragma omp parallel for schedule(dynamic, 8) num_threads(threads)
  for (int b = 0; b < k; ++b) {
    double *s = sums + int64_t(b) * d;
    double *ss = squares + int64_t(b) * d;
    double m = 0.;
    for (int64_t p = offsets[b]; p < offsets[b + 1]; ++p) {
      const int64_t i = rows[p];
      const double w = weights[i];
      m += w;
      for (int q = 0; q < d; ++q) {
        const float v = x[i * d + q], squared = v * v;
        s[q] += double(v) * w;
        ss[q] += double(squared) * w;
      }
    }
    mass[b] = m;
  }
}

// Sparse soft-label moments, without COO conversion or dense weighted X/X².
// Convert only the sparse row links to bin order, retaining ascending input
// row order within every bin. Match SciPy's float32 sums and float64 measured
// noise sum; in particular, square X in float32 before multiplying its weight.
extern "C" void rb_soft_moments(int64_t n, int d, int k, const float *x, const int32_t *indptr,
                                const int32_t *indices, const float *probabilities,
                                const float *weights, const double *measurement, int threads,
                                float *mass, float *sums, float *squares, double *measured,
                                float *occupancy) {
  std::vector<int64_t> offsets(k + 1, 0);
  const int64_t nnz = indptr[n];
  for (int64_t p = 0; p < nnz; ++p)
    ++offsets[indices[p] + 1];
  for (int b = 0; b < k; ++b)
    offsets[b + 1] += offsets[b];
  std::vector<int64_t> cursor(offsets.begin(), offsets.end() - 1);
  std::vector<int32_t> rows(nnz);
  std::vector<float> weighted(nnz), prob(nnz);
  for (int64_t i = 0; i < n; ++i)
    for (int64_t p = indptr[i]; p < indptr[i + 1]; ++p) {
      const int64_t dest = cursor[indices[p]]++;
      rows[dest] = i;
      prob[dest] = probabilities[p];
      weighted[dest] = probabilities[p] * weights[i];
    }
#pragma omp parallel for schedule(dynamic, 8) num_threads(threads)
  for (int b = 0; b < k; ++b) {
    float *s = sums + int64_t(b) * d;
    float *ss = squares + int64_t(b) * d;
    float m = 0.f, oc = 0.f;
    double me = 0.;
    for (int64_t p = offsets[b]; p < offsets[b + 1]; ++p) {
      const int64_t i = rows[p];
      const float w = weighted[p];
      m += w;
      oc += prob[p];
      me += double(w) * measurement[i];
      for (int q = 0; q < d; ++q) {
        const float v = x[i * d + q], sq = v * v;
        s[q] += w * v;
        ss[q] += w * sq;
      }
    }
    mass[b] = m;
    occupancy[b] = oc;
    measured[b] = me;
  }
}

// Merge exact nearest-neighbour IDs into the same sorted, deduplicated sparse
// candidate rows. Keep int32 IDs throughout and parallelize the short sorts;
// avoid two mapped int64 matrices plus a concatenated int64 matrix in NumPy.
extern "C" void rb_combine_candidates(int64_t n, int a, int b, int active_count,
                                      const int32_t *active, const int32_t *labels,
                                      const int32_t *first, const int32_t *second, int threads,
                                      int32_t *result) {
  const int width = 1 + a + b;
#pragma omp parallel for schedule(static) num_threads(threads)
  for (int64_t i = 0; i < n; ++i) {
    int32_t *row = result + i * width;
    row[0] = labels[i];
    for (int j = 0; j < a; ++j) {
      int index = first[i * a + j];
      if (index < 0)
        index += active_count;
      row[1 + j] = active[index];
    }
    for (int j = 0; j < b; ++j) {
      int index = second[i * b + j];
      if (index < 0)
        index += active_count;
      row[1 + a + j] = active[index];
    }
    std::sort(row, row + width);
    int32_t previous = row[0];
    for (int j = 1; j < width; ++j) {
      const int32_t current = row[j];
      if (current == previous)
        row[j] = -1;
      previous = current;
    }
  }
}

#ifdef RB_VECTOR_LOG
// glibc's vector log uses an AVX2 ABI. Dispatch outside the vector loop so
// the rest of this shared library can run on machines without AVX2.
__attribute__((target("avx2"))) static int rb_log_terms(int d, const float *x, const float *means,
                                                        const float *intrinsic, const float *noise,
                                                        double measurement, double *terms) {
  int q = 0;
  const __m256d measure = _mm256_set1_pd(measurement);
  for (; q + 4 <= d; q += 4) {
    const __m128 delta = _mm_sub_ps(_mm_loadu_ps(x + q), _mm_loadu_ps(means + q));
    const __m256d squared = _mm256_cvtps_pd(_mm_mul_ps(delta, delta));
    const __m256d variance =
        _mm256_add_pd(_mm256_cvtps_pd(_mm_loadu_ps(intrinsic + q)),
                      _mm256_mul_pd(measure, _mm256_cvtps_pd(_mm_loadu_ps(noise + q))));
    const __m256d term =
        _mm256_mul_pd(_mm256_set1_pd(-.5),
                      _mm256_add_pd(_ZGVdN4v_log(variance), _mm256_div_pd(squared, variance)));
    _mm256_storeu_pd(terms + q, term);
  }
  return q;
}
#endif

// Fuse the sparse Gaussian E-step without materializing N x K x D tensors.
// Keep NumPy's float32 residual/square and float64 variance arithmetic.
extern "C" void rb_score(int64_t n, int d, int k, const float *x, const uint64_t *lengths,
                         const int32_t *candidates, const float *means, const float *intrinsic,
                         const float *noise, int balanced, int length_noise, int threads,
                         float *scores) {
#ifdef RB_VECTOR_LOG
  const bool vector_log = __builtin_cpu_supports("avx2");
#endif
#pragma omp parallel num_threads(threads)
  {
    std::vector<double> terms(d);
#pragma omp for schedule(static)
    for (int64_t i = 0; i < n; ++i) {
      const double measurement = length_noise ? 2500. / lengths[i] : 1.;
      for (int j = 0; j < k; ++j) {
        const int label = candidates[i * k + j];
        if (label < 0) {
          scores[i * k + j] = -std::numeric_limits<float>::infinity();
          continue;
        }
        double comp = 0., coverage = 0.;
        int q = 0;
#ifdef RB_VECTOR_LOG
        if (vector_log)
          q = rb_log_terms(d, x + i * d, means + int64_t(label) * d, intrinsic + int64_t(label) * d,
                           noise, measurement, terms.data());
#endif
        for (; q < d; ++q) {
          const float delta = x[i * d + q] - means[int64_t(label) * d + q];
          const float squared = delta * delta;
          const double variance = intrinsic[int64_t(label) * d + q] + measurement * noise[q];
          terms[q] = -.5 * (std::log(variance) + squared / variance);
        }
        // Preserve the scalar summation order, including the composition/coverage
        // boundary. Only independent logarithms use the platform vector library.
        for (int t = 0; t < std::min(d, 32); ++t)
          comp += terms[t];
        for (int t = 32; t < d; ++t)
          coverage += terms[t];
        scores[i * k + j] = balanced ? 16. * (comp / 32. + coverage / (d - 32)) : comp + coverage;
      }
    }
  }
}

namespace {
using Quality = std::tuple<double, double, double>;
Quality marker_quality(const std::vector<int> &counts) {
  Quality best{-1e100, 0., 0.};
  for (auto range : {std::pair<int, int>{0, 55}, {16, 120}}) {
    int unique = 0, duplicated_types = 0, copies = 0;
    for (int m = range.first; m < range.second; ++m) {
      unique += counts[m] > 0;
      duplicated_types += counts[m] > 1;
      copies += std::max(counts[m] - 1, 0);
    }
    const double recall = double(unique) / (range.second - range.first);
    const double contamination = double(copies) / std::max(unique, 1);
    const double score = recall - .5 * duplicated_types / std::max(unique, 1) -
                         .5 * copies / (range.second - range.first);
    best = std::max(best, Quality{score, recall, contamination});
  }
  return best;
}
struct Candidate {
  std::vector<int> ids, markers = std::vector<int>(120, 0);
  int64_t bp = 0;
  int source = 0, version = 0;
};
} // namespace

// Same greedy selector as the reference, but update only affected bins and
// nonzero markers. No candidate-by-marker dense product per accepted bin.
extern "C" int rb_select(int n, int partitions, const int32_t *labels, const uint64_t *lengths,
                         const uint8_t *markers, int64_t min_bp, int32_t *assigned,
                         int32_t *provenance, int32_t *candidate_count) {
  try {
    std::vector<Candidate> bins;
    // Each row belongs to at most one bin per partition. Keep fixed-stride
    // ownership and one compact list of nonzero columns instead of two
    // independently growing vectors per contig.
    std::vector<int> owners(size_t(n) * partitions), owner_count(n);
    std::vector<size_t> offsets(size_t(n) + 1);
    std::vector<uint8_t> columns;
    for (int i = 0; i < n; ++i) {
      for (int m = 0; m < 120; ++m)
        if (markers[int64_t(i) * 120 + m])
          columns.push_back(uint8_t(m));
      offsets[i + 1] = columns.size();
    }
    auto update = [&](Candidate &b, int i, int sign) {
      for (size_t j = offsets[i]; j < offsets[i + 1]; ++j) {
        const int m = columns[j];
        b.markers[m] += sign * markers[int64_t(i) * 120 + m];
      }
    };
    for (int p = 0; p < partitions; ++p) {
      const int32_t *labs = labels + int64_t(p) * n;
      int k = 0;
      for (int i = 0; i < n; ++i)
        k = std::max(k, labs[i] + 1);
      std::vector<std::vector<int>> groups(k);
      std::vector<int64_t> sizes(k, 0);
      for (int i = 0; i < n; ++i)
        if (labs[i] >= 0) {
          groups[labs[i]].push_back(i);
          sizes[labs[i]] += lengths[i];
        }
      for (int g = 0; g < k; ++g)
        if (sizes[g] >= min_bp) {
          const int bid = bins.size();
          bins.emplace_back();
          Candidate &b = bins.back();
          b.ids = std::move(groups[g]);
          b.bp = sizes[g];
          b.source = p;
          for (int i : b.ids) {
            owners[size_t(i) * partitions + owner_count[i]++] = bid;
            update(b, i, 1);
          }
        }
    }
    *candidate_count = bins.size();
    using Item = std::tuple<int, double, double, int64_t, int, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> queue;
    auto priority = [&](int b) {
      auto [score, recall, contamination] = marker_quality(bins[b].markers);
      int high = recall > .9 && contamination < .05;
      return Item{-high, -score, -recall, -bins[b].bp, b, bins[b].version};
    };
    for (int b = 0; b < int(bins.size()); ++b)
      queue.push(priority(b));
    std::fill(assigned, assigned + n, -1);
    std::vector<int> touched, stamps(bins.size(), -1);
    int accepted = 0;
    while (!queue.empty()) {
      auto item = queue.top();
      queue.pop();
      int bid = std::get<4>(item), version = std::get<5>(item);
      Candidate &b = bins[bid];
      if (b.version != version || b.bp < min_bp)
        continue;
      auto [score, recall, contamination] = marker_quality(b.markers);
      if (recall < .2 || score <= 0.)
        continue;
      touched.clear();
      for (int i : b.ids)
        if (assigned[i] < 0) {
          assigned[i] = accepted;
          for (int j = 0; j < owner_count[i]; ++j) {
            const int other = owners[size_t(i) * partitions + j];
            Candidate &o = bins[other];
            o.bp -= lengths[i];
            update(o, i, -1);
            if (stamps[other] != accepted) {
              stamps[other] = accepted;
              touched.push_back(other);
            }
          }
        }
      provenance[accepted++] = b.source;
      for (int other : touched) {
        ++bins[other].version;
        if (bins[other].bp >= min_bp)
          queue.push(priority(other));
      }
    }
    return accepted;
  } catch (...) {
    return -1;
  }
}
