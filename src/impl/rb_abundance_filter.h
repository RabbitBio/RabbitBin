#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

namespace rabbit_abundance {

// Orthogonal rotations of disjoint column pairs. Retain their sum coordinates
// and replace the difference vector by its norm. For any two rows x and y,
//   x.y = sum_x.sum_y + diff_x.diff_y
//       <= sum_x.sum_y + ||diff_x|| ||diff_y||.
// Pairing correlated columns tightens the bound but is never required for it.
class DotProjection {
  struct Pair { size_t a, b; double sign; };
  std::vector<Pair> pairs_;
  size_t single_ = 0;
  bool odd_ = false;

public:
  size_t width() const { return pairs_.size() + odd_ + 1; }
  void project(const float *row, float *out) const {
    constexpr double scale = 0.7071067811865475244;
    double residual = 0;
    for (const auto &p : pairs_) {
      const double a = row[p.a], b = p.sign * row[p.b];
      *out++ = float((a + b) * scale);
      residual += (a - b) * (a - b);
    }
    if (odd_) *out++ = row[single_];
    *out = float(std::sqrt(residual * .5));
  }

  // A bounded, evenly spaced sample estimates the cost of extra full dot
  // tests. It has no role in deciding whether an individual pair survives.
  bool plan(const float *rows, size_t n, size_t d, float threshold) {
    constexpr size_t sample = 128;
    if (d < 6 || n / sample < d || threshold <= 0) return false;
    auto row = [&](size_t i) { return rows + i * (n / sample) * d; };
    std::vector<double> dots(d * d);
    for (size_t i = 0; i < sample; ++i) {
      const float *x = row(i);
      for (size_t a = 0; a < d; ++a)
        for (size_t b = a + 1; b < d; ++b)
          dots[a * d + b] += double(x[a]) * x[b];
    }
    pairs_.clear();
    odd_ = d % 2;
    std::vector<bool> used(d);
    for (size_t a = 0; a < d; ++a) {
      if (used[a]) continue;
      size_t best = d;
      for (size_t b = a + 1; b < d; ++b)
        if (!used[b] && (best == d || std::abs(dots[a * d + b]) > std::abs(dots[a * d + best])))
          best = b;
      if (best == d) {
        single_ = a;
        break;
      }
      pairs_.push_back({a, best, dots[a * d + best] < 0 ? -1. : 1.});
      used[best] = true;
    }
    std::vector<float> projected(sample * width());
    for (size_t i = 0; i < sample; ++i)
      project(row(i), projected.data() + i * width());
    auto dot = [](const float *a, const float *b, size_t len) {
      double sum = 0;
      for (size_t k = 0; k < len; ++k) sum += double(a[k]) * b[k];
      return sum;
    };
    size_t extra = 0;
    for (size_t i = 0; i < sample; ++i)
      for (size_t j = 0; j < i; ++j)
        if (dot(projected.data() + i * width(), projected.data() + j * width(), width()) >= threshold
            && dot(row(i), row(j), d) < threshold)
          ++extra;
    // Allow for the additional gather and exact dot on each false positive.
    return 2 * extra * d < sample * (sample - 1) / 2 * (d - width());
  }
};

// Batch independent dot products across columns, rather than horizontally
// reducing one dot product per pair. The fixed batch is a storage layout, not
// an ISA/cache-size choice: ordinary C++ works with any compiler vector width.
// This is ONLY a rejection filter. Every survivor must still be checked with
// the original dot routine before it reaches the candidate-neighbour heaps.
class DotFilter {
public:
  static constexpr size_t width = 32;

  bool build(const float *rows, size_t count, size_t dims, float threshold,
             int threads) {
    data_.clear();
    projected_.clear();
    dims_ = 0;
    if (!rows || !count || !dims || !std::isfinite(threshold)) return false;
    const double eps = std::numeric_limits<float>::epsilon();
    // Both the batch dot and the original SIMD/scalar dot have at most this
    // many rounding operations on a dependency path. The extra operations
    // cover vector-accumulator merges and horizontal reductions.
    const double nerr = (2.0 * dims + 16.0) * eps;
    if (nerr >= 0.5) return false;
    const size_t blocks = count / width + (count % width != 0);
    if (dims > std::numeric_limits<size_t>::max() / width / blocks) return false;
    const size_t original = dims;
    DotProjection projection;
    if (projection.plan(rows, count, dims, threshold)) {
      dims = projection.width();
      projected_.resize(count * dims);
#pragma omp parallel for num_threads(threads) schedule(static)
      for (size_t i = 0; i < count; ++i)
        projection.project(rows + i * original, projected_.data() + i * dims);
      rows = projected_.data();
    }
    data_.assign(blocks * dims * width, 0.0f);
    double max_norm_sq = 0.0;
    int bad = 0;
#pragma omp parallel for num_threads(threads) schedule(static) \
    reduction(max : max_norm_sq) reduction(| : bad)
    for (size_t b = 0; b < blocks; ++b) {
      float *dst = data_.data() + b * dims * width;
      for (size_t lane = 0; lane < width && b * width + lane < count; ++lane) {
        const float *src = rows + (b * width + lane) * dims;
        double norm_sq = 0.0;
        for (size_t k = 0; k < dims; ++k) {
          const float x = src[k];
          dst[k * width + lane] = x;
          norm_sq += (double)x * x;
          if (!std::isfinite(x)) bad = 1;
        }
        max_norm_sq = std::max(max_norm_sq, norm_sq);
      }
    }
    if (bad || !std::isfinite(max_norm_sq)) {
      std::vector<float>().swap(data_);
      return false;
    }
    // |dot_new - dot_old| <= 2*gamma_n*||a||*||b|| by Cauchy-Schwarz.
    // Use 4*gamma_n for additional room for norm accumulation and rounding the
    // bound. The absolute term also covers underflow/flush-to-zero. Round the
    // cutoff DOWN, so a float cast cannot make the rejection test stricter.
    const double gamma = nerr / (1.0 - nerr);
    // Keep the error budget for the FULL dimension, including the original
    // dot. Rotation and residual norm use double before one float rounding
    // per coordinate. Rotation preserves the norm in exact arithmetic.
    const double slack = 4.0 * gamma * max_norm_sq +
        (4.0 * original + 32.0) * std::numeric_limits<float>::min();
    cutoff_ = std::nextafter((float)((double)threshold - slack),
                            -std::numeric_limits<float>::infinity());
    dims_ = dims;
    return true;
  }

  // Returned mask includes only lanes that require the ORIGINAL dot test.
  // Padding lanes are masked by the caller, which also handles is_nz and the
  // upper-triangle boundary. Neither PMH scores nor top-k ordering change.
#if defined(__GNUC__) || defined(__clang__)
  // Keep the dot accumulators out of the large graph/heap OpenMP worker's
  // register allocation; otherwise inlining spills them on every sample.
  __attribute__((noinline))
#endif
  uint32_t candidates(const float *left, size_t block) const {
    const float *right = data_.data() + block * dims_ * width;
#if defined(__GNUC__) || defined(__clang__)
    // Keep the 32 independent sums as arithmetic values across samples.
    // An array updated by an inner SIMD loop can be stored and reloaded at
    // every sample boundary. These small value groups avoid that array
    // recurrence without selecting an ISA or changing sample order.
    DotLanes s0{}, s1{}, s2{}, s3{}, s4{}, s5{}, s6{}, s7{};
    for (size_t k = 0; k < dims_; ++k) {
      const float a = left[k];
      const float *r = right + k * width;
      s0 += a * load_lanes(r);
      s1 += a * load_lanes(r + 4);
      s2 += a * load_lanes(r + 8);
      s3 += a * load_lanes(r + 12);
      s4 += a * load_lanes(r + 16);
      s5 += a * load_lanes(r + 20);
      s6 += a * load_lanes(r + 24);
      s7 += a * load_lanes(r + 28);
    }
    // Build the 32-bit survivor mask with integer bit operations, without
    // storing the sums and visiting all 32 lanes through scalar branches.
    // Complementing '<' retains NaNs, exactly as !(sum < cutoff) below does.
    static_assert(width == 32, "dot mask width mismatch");
    const DotLanes threshold = {cutoff_, cutoff_, cutoff_, cutoff_};
    const DotFlags bits = {1u, 2u, 4u, 8u};
    DotFlags mask = (DotFlags)~(s0 < threshold) & bits;
    mask |= (DotFlags)~(s1 < threshold) & (bits << 4);
    mask |= (DotFlags)~(s2 < threshold) & (bits << 8);
    mask |= (DotFlags)~(s3 < threshold) & (bits << 12);
    mask |= (DotFlags)~(s4 < threshold) & (bits << 16);
    mask |= (DotFlags)~(s5 < threshold) & (bits << 20);
    mask |= (DotFlags)~(s6 < threshold) & (bits << 24);
    mask |= (DotFlags)~(s7 < threshold) & (bits << 28);
    return mask[0] | mask[1] | mask[2] | mask[3];
#else
    float sums[width] = {};
    for (size_t k = 0; k < dims_; ++k) {
      const float a = left[k];
#pragma omp simd
      for (size_t lane = 0; lane < width; ++lane)
        sums[lane] += a * right[k * width + lane];
    }
    uint32_t mask = 0;
    for (size_t lane = 0; lane < width; ++lane)
      if (!(sums[lane] < cutoff_)) mask |= uint32_t(1) << lane;
    return mask;
#endif
  }

  const float *left_row(size_t i, const float *original) const {
    return projected_.empty() ? original : projected_.data() + i * dims_;
  }
  size_t dimensions() const { return dims_; }
  size_t bytes() const { return (data_.size() + projected_.size()) * sizeof(float); }

private:
#if defined(__GNUC__) || defined(__clang__)
  // Compiler vector values work on all of its targets, including scalar
  // lowering when vector instructions are unavailable. No architecture
  // intrinsics, alignment assumptions or CPU/cache-size dispatch are used.
  using DotLanes = float __attribute__((vector_size(4 * sizeof(float))));
  using DotFlags = uint32_t __attribute__((vector_size(4 * sizeof(uint32_t))));
  static inline DotLanes load_lanes(const float *p) {
    DotLanes value;
    std::memcpy(&value, p, sizeof(value));
    return value;
  }
#endif

  size_t dims_ = 0;
  float cutoff_ = 0;
  std::vector<float> data_, projected_;
};

} // namespace rabbit_abundance
