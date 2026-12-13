#include "src/impl/rb_distance.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

int main() {
#ifdef __AVX512F__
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
  for (size_t d : {3, 23, 46, 100}) {
    for (size_t n : {2, 7, 8, 15, 32, 33, 63, 65, 128, 2398}) {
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
            // Reference the original full vectors and strided scalar tail.
            if (c < n / 8 * 8) {
              for (size_t j = 0; j < d; ++j)
                sum = std::fma(x[r * d + j], cores[j * n + c], sum);
            } else {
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
      std::vector<double> q(d), t(d * k), out(k);
      for (auto &v : q)
        v = std::uniform_real_distribution<double>(-1, 1)(rng);
      for (auto &v : t)
        v = std::uniform_real_distribution<double>(-1, 1)(rng);
      std::vector<double> packed(t.size());
      for (size_t j = 0; j < d; ++j)
        for (int c = 0; c < k; ++c)
          packed.at(rb_distance::offset(c, j, d, k)) = t[j * k + c];
      const auto done = rb_distance::score(q.data(), packed.data(), d, k, out.data());
      if (done != (size_t(k) / 16) * 16)
        throw std::runtime_error("tile length mismatch");
      for (size_t c = 0; c < size_t(k); ++c) {
        if (c >= done)
          for (size_t j = 0; j < d; ++j)
            out[c] += q[j] * packed[done * d + j * (k - done) + c - done];
        double want = 0;
        for (size_t j = 0; j < d; ++j)
          want += q[j] * t[j * k + c];
        if (out[c] != want)
          throw std::runtime_error("recruitment score changed");
      }
    }
  }
  std::cout << "SIMD assignments and recruitment match scalar reductions\n";
#endif
}
