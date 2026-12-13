#include "src/impl/rb_threads.h"

#include <stdexcept>
#include <string>

static void require(bool ok, const char *message) {
  if (!ok) throw std::runtime_error(message);
}

int main() {
  using namespace rb_threads;
#ifdef __linux__
  // Simulate both quota formats and an unrestricted leaf below a fixed cap.
  std::ofstream("cpu.max") << "max 100000\n";
  std::ofstream("job/cpu.max") << "9600000 100000\n";
  std::ofstream("job/step/cpu.max") << "max 100000\n";
  require(hierarchy_limit(128, ".", "/job/step", true) == 96, "parent quota above 64");
  require(hierarchy_limit(256, ".", "/", true) == 256, "unlimited CPU count");
  std::ofstream("job/step/cpu.max") << "250000 100000\n";
  require(hierarchy_limit(128, ".", "/job/step", true) == 3, "fractional quota");
  require(hierarchy_limit(2, ".", "/job/step", true) == 2, "affinity below quota");
  std::ofstream("cpu.cfs_quota_us") << "-1\n";
  std::ofstream("job/cpu.cfs_quota_us") << "400000\n";
  std::ofstream("job/cpu.cfs_period_us") << "100000\n";
  require(hierarchy_limit(128, ".", "/job/step", false) == 4, "v1 parent quota");
  require(hierarchy_limit(128, ".", "/", false) == 128, "v1 unlimited quota");
#endif
  const int n = configure();
  require(n >= 1 && n <= 3 && !omp_get_dynamic(), "runtime thread limit");
  int actual = 0;
#pragma omp parallel
  {
#pragma omp single
    actual = omp_get_num_threads();
  }
  require(n == actual, "unexpected team size");
  require(configure(1) == 1 && omp_get_max_threads() == 1, "explicit thread request");
  require(configure(0) == n, "stale OpenMP default");
  require(configure(1000) == n, "request exceeds allocation");
}
