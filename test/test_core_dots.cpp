#include "../src/impl/rb_core_dots.h"
#include <cmath>
#include <random>
#include <stdexcept>
#include <vector>

int main() {
  std::mt19937 rng(193);
  std::uniform_real_distribution<double> value(-3., 3.);
  for (size_t d : {0, 1, 2, 3, 10, 20, 33, 42, 100, 200})
    for (size_t n : {0, 1, 7, 8, 9, 15, 16, 17, 123, 512})
      for (int trial = 0; trial < 10; ++trial) {
        std::vector<double> q(d), t(d*n), out(n);
        for (auto &x : q) x = value(rng);
        for (auto &x : t) x = value(rng);
        rb_core_dots(q.data(), t.data(), d, n, out.data());
        for (size_t j = 0; j < n; ++j) {
          double expected = 0.;
          for (size_t k = 0; k < d; ++k) expected += q[k]*t[k*n+j];
          if (out[j] != expected) throw std::runtime_error("dot product changed");
        }
      }
}
