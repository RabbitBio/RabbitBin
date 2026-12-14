#include "kernels.h"
#include "../../src/impl/rb_tasks.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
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

static void rb_prefix_counts(int k, int chunks, std::vector<int64_t> &offsets,
                             std::vector<int64_t> &cursor) {
  for (int b = 0; b < k; ++b) {
    int64_t pos = offsets[b];
    for (int c = 0; c < chunks; ++c) {
      auto &count = cursor[size_t(c) * k + b];
      int64_t next = pos + count;
      count = pos;
      pos = next;
    }
    offsets[b + 1] = pos;
  }
}

// Hard-label sufficient statistics in the same row order as CSR transpose
// multiplication. Fuse weighting and squaring instead of allocating two N x D
// float64 arrays on every leave-parent-out calibration. Each bin has one owner;
// changing the thread count does not change its floating-point summation order.
extern "C" void rb_hard_moments(int64_t n, int d, int k, const float *x, const int32_t *labels,
                                const double *weights, int threads, double *mass, double *sums,
                                double *squares) {
  if (!k) return;
  // Prefix counts per range make the scatter parallel without changing
  // the summation order inside any component.
  const int chunks = std::max<int64_t>(1, std::min<int64_t>(threads, n / k));
  std::vector<int64_t> offsets(k + 1), cursor(size_t(k) * chunks);
  rb_tasks::each(chunks, threads, [&](int c) {
    auto *counts = cursor.data() + size_t(c) * k;
    for (int64_t i = n * c / chunks; i < n * (c + 1) / chunks; ++i)
      if (labels[i] >= 0) ++counts[labels[i]];
  });
  rb_prefix_counts(k, chunks, offsets, cursor);
  std::unique_ptr<int64_t[]> rows(new int64_t[offsets[k]]);
  rb_tasks::each(chunks, threads, [&](int c) {
    auto *where = cursor.data() + size_t(c) * k;
    for (int64_t i = n * c / chunks; i < n * (c + 1) / chunks; ++i)
      if (labels[i] >= 0) rows[where[labels[i]]++] = i;
  });
  rb_tasks::dynamic(k, threads, [&](int b) {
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
  });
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
  if (!k) return;
  const int blocks = std::max<int64_t>(1, std::min<int64_t>(threads, int64_t(indptr[n]) / k));
  std::vector<RbSoftSlice> slices(blocks);
  for (int c = 0; c < blocks; ++c) {
    const int64_t first = n * c / blocks;
    slices[c] = {first, n * (c + 1) / blocks - first, indptr + first, indices, probabilities};
  }
  rb_soft_slices(d, k, x, slices.data(), blocks, weights, measurement, threads,
                 mass, sums, squares, measured, occupancy);
}

namespace {
struct Link { int32_t row; float prob, weighted; };

#ifdef RB_VECTOR_LOG
// Each SIMD lane accumulates a single feature in ascending input order.
// Keep up to four vectors per moment in registers across all linked rows.
template <int packs>
__attribute__((target("avx512f")))
void soft_column(const Link *links, int64_t begin, int64_t end, const float *x, int d,
                 const double *measurement, float &mass, float &occupancy, double &measured,
                 float *s, float *ss) {
  const __mmask16 tail = (1u << (d - (packs - 1) * 16)) - 1;
  __m512 sum[packs], square[packs];
  for (int q = 0; q < packs; ++q) {
    const __mmask16 mask = q + 1 == packs ? tail : 0xffff;
    sum[q] = _mm512_maskz_loadu_ps(mask, s + q * 16);
    square[q] = _mm512_maskz_loadu_ps(mask, ss + q * 16);
  }
  float m = 0.f, oc = 0.f;
  double me = 0.;
  for (int64_t p = begin; p < end; ++p) {
    if (p + 12 < end) {
      const int64_t next = links[p + 12].row;
      __builtin_prefetch(measurement + next, 0, 1);
      for (int q = 0; q < packs; ++q)
        __builtin_prefetch(x + next * d + q * 16, 0, 1);
    }
    const int64_t i = links[p].row;
    const float w = links[p].weighted;
    m += w;
    oc += links[p].prob;
    me += double(w) * measurement[i];
    const __m512 weight = _mm512_set1_ps(w);
    for (int q = 0; q < packs; ++q) {
      const __mmask16 mask = q + 1 == packs ? tail : 0xffff;
      const __m512 v = _mm512_maskz_loadu_ps(mask, x + i * d + q * 16);
      const __m512 sq = _mm512_mul_ps(v, v);
      sum[q] = _mm512_add_ps(sum[q], _mm512_mul_ps(weight, v));
      square[q] = _mm512_add_ps(square[q], _mm512_mul_ps(weight, sq));
    }
  }
  mass = m;
  occupancy = oc;
  measured = me;
  for (int q = 0; q < packs; ++q) {
    const __mmask16 mask = q + 1 == packs ? tail : 0xffff;
    _mm512_mask_storeu_ps(s + q * 16, mask, sum[q]);
    _mm512_mask_storeu_ps(ss + q * 16, mask, square[q]);
  }
}
#endif
} // namespace

void rb_soft_slices(int d, int k, const float *x, const RbSoftSlice *slices, int blocks,
                    const float *weights, const double *measurement, int threads,
                    float *mass, float *sums, float *squares, double *measured, float *occupancy) {
  if (!k) return;
  int64_t nnz = 0;
  for (int b = 0; b < blocks; ++b)
    nnz += slices[b].offsets[slices[b].count] - slices[b].offsets[0];
  const int chunks = std::max<int64_t>(1, std::min<int64_t>(std::min(threads, blocks), nnz / k));
  std::vector<int64_t> offsets(k + 1), cursor(size_t(k) * chunks);
  rb_tasks::each(chunks, threads, [&](int c) {
    auto *counts = cursor.data() + size_t(c) * k;
    for (int b = blocks * c / chunks; b < blocks * (c + 1) / chunks; ++b) {
      const auto &part = slices[b];
      for (int64_t p = part.offsets[0]; p < part.offsets[part.count]; ++p)
        ++counts[part.columns[p]];
    }
  });
  rb_prefix_counts(k, chunks, offsets, cursor);
  // Write each link once. All three fields are consumed together in the
  // subsequent traversal, and no thread writes another range's slice.
  std::unique_ptr<Link[]> links(new Link[nnz]);
  rb_tasks::each(chunks, chunks, [&](int c) {
    auto *dest = cursor.data() + size_t(c) * k;
    for (int b = blocks * c / chunks; b < blocks * (c + 1) / chunks; ++b) {
      const auto &part = slices[b];
      for (int64_t z = 0; z < part.count; ++z) {
        const int64_t i = part.first + z;
        for (int64_t p = part.offsets[z]; p < part.offsets[z + 1]; ++p)
          links[dest[part.columns[p]]++] = {int32_t(i), part.values[p], part.values[p] * weights[i]};
      }
    }
  });
  rb_tasks::dynamic(k, threads, [&](int b) {
    float *s = sums + int64_t(b) * d;
    float *ss = squares + int64_t(b) * d;
#ifdef RB_VECTOR_LOG
    if (d > 0 && d <= 64 && __builtin_cpu_supports("avx512f")) {
      const auto accumulate = d <= 16 ? soft_column<1> : d <= 32 ? soft_column<2> :
                              d <= 48 ? soft_column<3> : soft_column<4>;
      accumulate(links.get(), offsets[b], offsets[b + 1], x, d, measurement,
                 mass[b], occupancy[b], measured[b], s, ss);
      return;
    }
#endif
    float m = 0.f, oc = 0.f;
    double me = 0.;
    for (int64_t p = offsets[b]; p < offsets[b + 1]; ++p) {
#if defined(__GNUC__) || defined(__clang__)
      // Links are sequential, but feature rows can be far apart on either
      // socket. Fetch the next rows while accumulating the current one.
      if (p + 12 < offsets[b + 1]) {
        const int64_t next = links[p + 12].row;
        __builtin_prefetch(measurement + next, 0, 1);
        for (int q = 0; q < d; q += 16)
          __builtin_prefetch(x + next * d + q, 0, 1);
      }
#endif
      const int64_t i = links[p].row;
      const float w = links[p].weighted;
      m += w;
      oc += links[p].prob;
      me += double(w) * measurement[i];
#pragma omp simd
      for (int q = 0; q < d; ++q) {
        const float v = x[i * d + q], sq = v * v;
        s[q] += w * v;
        ss[q] += w * sq;
      }
    }
    mass[b] = m;
    occupancy[b] = oc;
    measured[b] = me;
  });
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
  rb_score_rows(n, d, k, nullptr, x, lengths, candidates, means, intrinsic, noise, balanced,
                length_noise, threads, scores);
}

void rb_score_rows(int64_t n, int d, int k, const int32_t *rows, const float *x,
                   const uint64_t *lengths, const int32_t *candidates, const float *means,
                   const float *intrinsic, const float *noise, int balanced, int length_noise,
                   int threads, float *scores) {
  rb_tasks::ranges(n, threads, [&](size_t first, size_t last) {
    std::vector<double> terms(d);
    rb_score_block(last - first, d, k, rows ? rows + first : nullptr, rows ? x : x + first * d,
                   rows ? lengths : lengths + first, candidates + first * k, means, intrinsic,
                   noise, balanced, length_noise, terms.data(), scores + first * k);
  });
}

void rb_score_block(int64_t n, int d, int k, const int32_t *rows, const float *x,
                   const uint64_t *lengths, const int32_t *candidates, const float *means,
                   const float *intrinsic, const float *noise, int balanced, int length_noise,
                   double *terms, float *scores) {
#ifdef RB_VECTOR_LOG
  const bool vector_log = __builtin_cpu_supports("avx2");
#endif
  for (int64_t r = 0; r < n; ++r) {
    const int64_t i = rows ? rows[r] : r;
    const double measurement = length_noise ? 2500. / lengths[i] : 1.;
    for (int j = 0; j < k; ++j) {
      const int label = candidates[r * k + j];
      if (label < 0) {
        scores[r * k + j] = -std::numeric_limits<float>::infinity();
        continue;
      }
      double comp = 0., coverage = 0.;
      int q = 0;
#ifdef RB_VECTOR_LOG
      if (vector_log)
        q = rb_log_terms(d, x + i * d, means + int64_t(label) * d, intrinsic + int64_t(label) * d,
                         noise, measurement, terms);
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
      scores[r * k + j] = balanced ? 16. * (comp / 32. + coverage / (d - 32)) : comp + coverage;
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

// Keep the dense interface for diagnostic callers, including counts > 1.
extern "C" int rb_select(int n, int partitions, const int32_t *labels, const uint64_t *lengths,
                         const uint8_t *markers, int64_t min_bp, int32_t *assigned,
                         int32_t *provenance, int32_t *candidate_count) {
  try {
    std::vector<size_t> offsets(size_t(n) + 1);
    std::vector<uint8_t> columns, counts;
    for (int i = 0; i < n; ++i) {
      for (int m = 0; m < 120; ++m)
        if (const auto count = markers[int64_t(i) * 120 + m]) {
          columns.push_back(uint8_t(m));
          counts.push_back(count);
        }
      offsets[i + 1] = columns.size();
    }
    std::vector<const int32_t *> rows(partitions);
    for (int p = 0; p < partitions; ++p) rows[p] = labels + int64_t(p) * n;
    return rb_select_sparse(n, partitions, rows.data(), lengths, offsets.data(), columns.data(),
                            min_bp, assigned, provenance, candidate_count, 1, counts.data());
  } catch (...) {
    return -1;
  }
}

// Native binary hits already have this layout. Only visit nonzero groups
// when a candidate gains or loses a contig.
int rb_select_sparse(int n, int partitions, const int32_t *const *labels, const uint64_t *lengths,
                     const size_t *offsets, const uint8_t *columns, int64_t min_bp,
                     int32_t *assigned, int32_t *provenance, int32_t *candidate_count,
                     int threads, const uint8_t *counts) {
  try {
    std::vector<Candidate> bins;
    // The input labels already encode every contig's owners. Translate the
    // compact group numbers to candidate IDs instead of allocating and
    // scattering another n x partitions owner matrix.
    std::vector<std::vector<int>> owners(partitions);
    std::vector<std::vector<Candidate>> local(partitions);
    auto update = [&](Candidate &b, int i, int sign) {
      for (size_t j = offsets[i]; j < offsets[i + 1]; ++j) {
        const int m = columns[j];
        b.markers[m] += sign * (counts ? counts[j] : 1);
      }
    };
    // Build partitions independently, then assign IDs in source order.
    // Heap ties depend on these IDs, including after an overlap is removed.
    std::vector<std::exception_ptr> errors(partitions);
    rb_tasks::each(partitions, std::min(partitions, threads), [&](int p) {
      try {
        const int32_t *labs = labels[p];
        int k = 0;
        for (int i = 0; i < n; ++i) k = std::max(k, labs[i] + 1);
        std::vector<int64_t> sizes(k);
        std::vector<int> rows(k);
        for (int i = 0; i < n; ++i) {
          const int g = labs[i];
          if (g < 0) continue;
          sizes[g] += lengths[i];
          ++rows[g];
        }
        auto &index = owners[p];
        auto &part = local[p];
        index.assign(k, -1);
        for (int g = 0; g < k; ++g) {
          if (sizes[g] < min_bp) continue;
          index[g] = part.size();
          auto &b = part.emplace_back();
          b.ids.reserve(rows[g]);
          b.bp = sizes[g];
          b.source = p;
        }
        for (int i = 0; i < n; ++i) {
          const int g = labs[i];
          if (g < 0 || index[g] < 0) continue;
          auto &b = part[index[g]];
          b.ids.push_back(i);
          update(b, i, 1);
        }
      } catch (...) {
        errors[p] = std::current_exception();
      }
    });
    for (int p = 0; p < partitions; ++p) {
      if (errors[p]) std::rethrow_exception(errors[p]);
      for (int &id : owners[p])
        if (id >= 0) id += int(bins.size());
      for (auto &b : local[p]) bins.push_back(std::move(b));
    }
    *candidate_count = bins.size();
    // Greedy selection visits contigs in bin order. On large inputs put all
    // their owner IDs together, replacing one random label read and one map
    // lookup per source with a single short contiguous row.
    std::unique_ptr<uint16_t[]> by_row;
    if (n >= 100000 && partitions > 1 && bins.size() <= UINT16_MAX) {
      by_row.reset(new uint16_t[size_t(n) * partitions]);
      rb_tasks::ranges(n, threads, [&](size_t first, size_t last) {
        for (size_t i = first; i < last; ++i) {
          auto *row = by_row.get() + i * partitions;
          for (int p = 0; p < partitions; ++p) {
            const int g = labels[p][i];
            row[p] = g < 0 ? UINT16_MAX : uint16_t(owners[p][g]);
          }
        }
      });
    }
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
          auto remove = [&](int other) {
            Candidate &o = bins[other];
            o.bp -= lengths[i];
            update(o, i, -1);
            if (stamps[other] != accepted) {
              stamps[other] = accepted;
              touched.push_back(other);
            }
          };
          if (by_row) {
            const auto *row = by_row.get() + size_t(i) * partitions;
            for (int p = 0; p < partitions; ++p)
              if (row[p] != UINT16_MAX) remove(row[p]);
          } else {
            for (int p = 0; p < partitions; ++p) {
              const int g = labels[p][i];
              if (g >= 0 && owners[p][g] >= 0) remove(owners[p][g]);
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
