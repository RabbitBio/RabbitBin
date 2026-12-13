#include "src/impl/rb_distance.h"
#include "src/impl/rb_recruit_screen.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

static void check_scores() {
  using namespace rb_distance;
  std::mt19937 rng(124);
  std::uniform_real_distribution<double> random(-1., 1.);
#ifdef __AVX512F__
  for (size_t tail = 0; tail < 16; ++tail) {
    float a[16], b[16];
    double partial[4]{};
    for (size_t i = 0; i < tail; ++i) {
      a[i] = random(rng);
      b[i] = random(rng);
      const double delta = a[i] - b[i];
      if (i < tail / 4 * 4) partial[i % 4] += delta * delta;
    }
    double expected = .125 + ((partial[0] + partial[1]) + (partial[2] + partial[3]));
    for (size_t i = tail / 4 * 4; i < tail; ++i) {
      const double delta = a[i] - b[i];
      expected += delta * delta;
    }
    if (squared_tail(a, b, tail, .125) != expected)
      throw std::runtime_error("K-means distance tail changed reduction order");
  }
#endif
  for (size_t d : {3, 4, 7, 16, 20, 23, 31, 46, 62, 100, 200, 211}) {
    for (size_t n : {2, 7, 8, 15, 16, 17, 32, 33, 63, 65, 128, 2398}) {
      std::vector<double> x(queries * d), cores(n * d), packed(n * d), denom(n);
      for (double &v : x) v = random(rng);
      for (double &v : cores) v = random(rng);
      for (size_t c = 0; c < n; ++c) {
        denom[c] = c % 11 == 4 ? 0. : std::sqrt(double(d));
        for (size_t j = 0; j < d; ++j)
          packed.at(offset(c, j, d, n)) = cores[j * n + c];
      }
      // All scores tie for the first query. The first eligible core wins.
      std::fill_n(x.begin(), d, 0.);
      for (size_t exclude : {size_t(0), n / 2, n - 1, n}) {
        Choice result[queries];
        best_batch(x.data(), packed.data(), denom.data(), d, n, exclude, result);
        for (size_t r = 0; r < queries; ++r) {
          Choice want;
          for (size_t c = 0; c < n; ++c) {
            if (c == exclude || !denom[c]) continue;
            double sum = 0;
#ifdef __AVX512F__
            // Only the native full vectors use fused additions.
            if (c < n / 8 * 8) {
              for (size_t j = 0; j < d; ++j)
                sum = std::fma(x[r * d + j], cores[j * n + c], sum);
            } else
#endif
            {
              for (size_t j = 0; j < d; ++j)
                sum += x[r * d + j] * cores[j * n + c];
            }
            want.offer(c, std::clamp(sum / denom[c], -1., 1.));
          }
          if (want.core != result[r].core || want.best != result[r].best ||
              want.second != result[r].second)
            throw std::runtime_error("batched recruitment changed a top-two score");
        }
      }
    }
  }
}

#ifdef RB_RANK8_TARGET
static void check_recruit_screen() {
  using namespace rb_distance;
  if (!rb_has_rank8()) return;
  std::mt19937 rng(5843);
  std::normal_distribution<double> random;
  for (size_t d : {8, 23, 46, 65, 128}) {
    for (size_t n : {256, 257, 270, 513, 2398}) {
      std::vector<double> x(queries * d), sums(n * d), packed(n * d), denom(n);
      for (double &v : x) v = random(rng);
      for (size_t r = 0; r < queries; ++r) {
        double ss = 0;
        for (size_t j = 0; j < d; ++j) ss += x[r * d + j] * x[r * d + j];
        for (size_t j = 0; j < d; ++j) x[r * d + j] /= std::sqrt(ss);
      }
      for (double &v : sums) v = random(rng);
      // Equal scores in different tiles, a near tie on a quantization
      // boundary, and a winner in the final partial tile.
      std::copy_n(x.data(), d, sums.data() + 3 * d);
      std::copy_n(x.data(), d, sums.data() + 87 * d);
      std::copy_n(x.data() + d, d, sums.data() + 4 * d);
      std::copy_n(x.data() + d, d, sums.data() + 55 * d);
      sums[4 * d + 1] += 1.e-6;
      std::copy_n(x.data() + 2 * d, d, sums.data() + (n - 1) * d);
      for (size_t c = 0; c < n; ++c) {
        for (size_t j = 0; j < d; ++j) {
          double v = sums[c * d + j];
          packed[offset(c, j, d, n)] = v;
          denom[c] += v * v;
        }
        denom[c] = c % 19 == 0 ? 0. : std::sqrt(denom[c]);
      }
      for (int sparse : {0, 1}) {
        // An empty half of the screen cannot supply a runner-up.
        if (sparse)
          for (size_t c = 0; c < n; ++c)
            if (c % 32 >= 16) denom[c] = 0.;
        RecruitScreen screen(sums.data(), denom.data(), d, n);
        auto scratch = screen.scratch();
        Choice fast[queries], ref[queries];
        best_batch(x.data(), packed.data(), denom.data(), d, n, n, ref);
        const bool screened = screen.best(x.data(), sums.data(), denom.data(), scratch, fast);
        if (screened == bool(sparse))
          throw std::runtime_error("unexpected recruitment screen selection");
        if (!screened) continue;
        for (size_t r = 0; r < queries; ++r)
          if (fast[r].core != ref[r].core || fast[r].best != ref[r].best ||
              fast[r].second != ref[r].second)
            throw std::runtime_error("recruitment screen changed top two");
        std::vector<double> zero(queries * d);
        if (screen.best(zero.data(), sums.data(), denom.data(), scratch, fast))
          throw std::runtime_error("unnormalized queries must use original dot");
      }
    }
  }
}
#endif

int main() {
  check_scores();
#ifdef RB_RANK8_TARGET
  check_recruit_screen();
#endif
#ifdef RB_DISTANCE_DISPATCH
  if (!__builtin_cpu_supports("avx2"))
    return 0;
  std::mt19937 rng(7519);
  const size_t n = 257;
  for (size_t d : {4, 7, 16, 20, 31, 62, 200, 211}) {
    for (int k : {2, 3, 6, 16, 32, 39}) {
      std::vector<float> x(n * d), centers(k * d);
      for (auto &v : x)
        v = std::uniform_real_distribution<float>(-5, 6)(rng);
      for (auto &v : centers)
        v = std::uniform_real_distribution<float>(-5, 6)(rng);
      // Equal scores keep the first center.
      std::copy_n(centers.data(), d, centers.data() + d);
      std::vector<int> expected(n), actual(n, -1);
      for (size_t i = 0; i < n; ++i) {
        double best = std::numeric_limits<double>::infinity();
        for (int c = 0; c < k; ++c) {
          double acc[4]{};
          size_t j = 0;
          for (; j + 4 <= d; j += 4)
            for (int q = 0; q < 4; ++q) {
              double v = x[i * d + j + q] - centers[c * d + j + q];
              acc[q] += v * v;
            }
          double sum = (acc[0] + acc[1]) + (acc[2] + acc[3]);
          for (; j < d; ++j) {
            double v = x[i * d + j] - centers[c * d + j];
            sum += v * v;
          }
          if (sum < best) {
            best = sum;
            expected[i] = c;
          }
        }
      }
      auto assign = [&] {
        return rb_distance::assign(x.data(), n, d, centers.data(), k, actual.data());
      };
      if (!assign() || actual != expected || assign())
        throw std::runtime_error("cluster assignments or convergence changed");
    }
  }
  std::cout << "SIMD assignments and recruitment match scalar reductions\n";
#endif
}
