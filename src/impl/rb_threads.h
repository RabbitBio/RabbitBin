#pragma once

#include <algorithm>
#include <cstddef>
#include <omp.h>
#ifdef __linux__
#include <fstream>
#include <sched.h>
#include <string>
#endif

namespace rb_threads {

#ifdef __linux__
// A cpuset can expose many more processors than the cgroup can run on.
// A fractional last CPU still needs a worker to use its share of the period.
inline int quota_limit(int available, long long quota, long long period) {
  if (quota <= 0 || period <= 0) return available;
  return int(std::min<long long>(available, 1 + (quota - 1) / period));
}

// A parent may impose a tighter limit than the job's own cgroup. Walk up
// to the visible controller root, including when mounted in a container.
inline int hierarchy_limit(int available, const std::string &root, std::string path, bool unified) {
  if (path.empty() || path[0] != '/' || (path + "/").find("/../") != std::string::npos)
    path.clear();
  for (;;) {
    if (path == "/") path.clear();
    const std::string dir = root + path;
    long long quota, period;
    if (unified) {
      if (std::ifstream(dir + "/cpu.max") >> quota >> period)
        available = quota_limit(available, quota, period);
    } else if (std::ifstream(dir + "/cpu.cfs_quota_us") >> quota && quota > 0 &&
               std::ifstream(dir + "/cpu.cfs_period_us") >> period) {
      available = quota_limit(available, quota, period);
    }
    if (path.empty() || available == 1) return available;
    path.resize(path.rfind('/'));
  }
}

inline int cgroup_limit(int available) {
  std::ifstream groups("/proc/self/cgroup");
  std::string line;
  while (std::getline(groups, line)) {
    const auto begin = line.find(':');
    if (begin == std::string::npos) continue;
    const auto end = line.find(':', begin + 1);
    if (end == std::string::npos) continue;
    const auto controllers = line.substr(begin + 1, end - begin - 1);
    if (controllers.empty()) {
      available = hierarchy_limit(available, "/sys/fs/cgroup", line.substr(end + 1), true);
    } else if (("," + controllers + ",").find(",cpu,") != std::string::npos) {
      const char *root = "/sys/fs/cgroup/cpu";
      if (!std::ifstream(std::string(root) + "/cpu.cfs_quota_us"))
        root = "/sys/fs/cgroup/cpu,cpuacct";
      available = hierarchy_limit(available, root, line.substr(end + 1), false);
    }
  }
  return available;
}
#endif

inline int available_cpus() {
  // Use the processor count, not omp_get_max_threads(), which reflects
  // OMP_NUM_THREADS even when that is an inherited, smaller default.
  int n = std::max(1, omp_get_num_procs());
#ifdef __linux__
  // Binding can pin the initial thread to just its first OpenMP place.
  // In that case the runtime knows the team's original CPU allocation.
  cpu_set_t mask;
  if (omp_get_proc_bind() == omp_proc_bind_false &&
      sched_getaffinity(0, sizeof(mask), &mask) == 0)
    n = std::max(1, CPU_COUNT(&mask));
  n = cgroup_limit(n);
#endif
  return std::max(1, std::min(n, omp_get_thread_limit()));
}

inline int configure(std::size_t requested = 0) {
  const int available = available_cpus();
  const int threads = requested ? int(std::min<std::size_t>(requested, available)) : available;
  omp_set_dynamic(0);
  omp_set_num_threads(threads);
  return threads;
}
} // namespace rb_threads
