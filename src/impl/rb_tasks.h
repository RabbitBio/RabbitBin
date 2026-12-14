#pragma once

#include <algorithm>
#include <cstddef>
#include <exception>
#include <omp.h>

// Run synchronous row loops on the calling OpenMP team when available.
namespace rb_tasks {
template <class F> void run(int workers, F work) {
  std::exception_ptr error;
#pragma omp parallel num_threads(workers)
  {
#pragma omp single
    {
      try {
        work();
      } catch (...) {
        error = std::current_exception();
      }
    }
  }
  if (error) std::rethrow_exception(error);
}

template <class F> void each(std::size_t count, int workers, F work) {
  if (!count) return;
  if (!omp_in_parallel()) {
#pragma omp parallel for num_threads(workers) schedule(static)
    for (std::size_t i = 0; i < count; ++i) work(i);
    return;
  }
  // Independent blocks share the existing OpenMP team.
  const std::size_t blocks = std::min(count, std::size_t(omp_get_num_threads()) * 8);
#pragma omp taskgroup
  {
    for (std::size_t b = 0; b < blocks; ++b) {
      const std::size_t begin = count * b / blocks, end = count * (b + 1) / blocks;
#pragma omp task firstprivate(begin, end) shared(work)
      {
        for (std::size_t i = begin; i < end; ++i) work(i);
      }
    }
  }
}

// For skewed, size-sorted bins a contiguous range can put all expensive rows
// on a single worker. Hand them out separately as workers finish earlier bins.
template <class F> void dynamic(std::size_t count, int workers, F work) {
  if (!count) return;
  if (!omp_in_parallel()) {
#pragma omp parallel for schedule(dynamic, 1) num_threads(workers)
    for (std::size_t i = 0; i < count; ++i) work(i);
    return;
  }
  const std::size_t blocks = std::min(count, std::size_t(omp_get_num_threads()) * 8);
  each(blocks, workers, [&](std::size_t block) {
    for (std::size_t i = block; i < count; i += blocks) work(i);
  });
}
} // namespace rb_tasks
