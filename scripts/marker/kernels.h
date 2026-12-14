#pragma once
#include <cstddef>
#include <cstdint>
extern "C" void rb_hard_moments(int64_t n, int d, int k, const float *x, const int32_t *labels,
                                const double *weights, int threads, double *mass, double *sums,
                                double *squares);
extern "C" void rb_soft_moments(int64_t n, int d, int k, const float *x, const int32_t *indptr,
                                const int32_t *indices, const float *probabilities,
                                const float *weights, const double *measurement, int threads,
                                float *mass, float *sums, float *squares, double *measured,
                                float *occupancy);
// Consecutive CSR blocks need not share a single backing allocation.
// Each row offset indexes the arrays of this block.
struct RbSoftSlice {
  int64_t first, count;
  const int32_t *offsets, *columns;
  const float *values;
};
void rb_soft_slices(int d, int k, const float *x, const RbSoftSlice *slices, int blocks,
                    const float *weights, const double *measurement, int threads,
                    float *mass, float *sums, float *squares, double *measured, float *occupancy);
extern "C" void rb_combine_candidates(int64_t n, int a, int b, int active_count,
                                      const int32_t *active, const int32_t *labels,
                                      const int32_t *first, const int32_t *second, int threads,
                                      int32_t *result);
extern "C" void rb_score(int64_t n, int d, int k, const float *x, const uint64_t *lengths,
                         const int32_t *candidates, const float *means, const float *intrinsic,
                         const float *noise, int balanced, int length_noise, int threads,
                         float *scores);
// Candidates and scores are dense in query order. Only the input features
// and lengths need an optional mapping to the original assembly rows.
void rb_score_rows(int64_t n, int d, int k, const int32_t *rows, const float *x,
                   const uint64_t *lengths, const int32_t *candidates, const float *means,
                   const float *intrinsic, const float *noise, int balanced, int length_noise,
                   int threads, float *scores);
// Serial kernel for a caller that already owns a disjoint row range.
// The caller supplies scratch storage for d terms.
void rb_score_block(int64_t n, int d, int k, const int32_t *rows, const float *x,
                   const uint64_t *lengths, const int32_t *candidates, const float *means,
                   const float *intrinsic, const float *noise, int balanced, int length_noise,
                   double *terms, float *scores);
extern "C" int rb_select(int n, int partitions, const int32_t *labels, const uint64_t *lengths,
                         const uint8_t *markers, int64_t min_bp, int32_t *assigned,
                         int32_t *provenance, int32_t *candidate_count);
int rb_select_sparse(int n, int partitions, const int32_t *const *labels, const uint64_t *lengths,
                     const std::size_t *offsets, const uint8_t *columns, int64_t min_bp,
                     int32_t *assigned, int32_t *provenance, int32_t *candidate_count,
                     int threads, const uint8_t *counts = nullptr);
