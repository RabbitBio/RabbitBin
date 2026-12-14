#include "src/impl/rb_distance.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

#ifdef __AVX512F__
static void check_scores() {
  using namespace rb_distance;
  std::mt19937 rng(124);
  std::uniform_real_distribution<double> random(-1., 1.);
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
}
#endif

int main() {
#ifdef __AVX512F__
  check_scores();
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
