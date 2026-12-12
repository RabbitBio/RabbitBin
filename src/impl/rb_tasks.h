#pragma once

#include <algorithm>
#include <cstddef>
#include <exception>
#include <future>
#include <memory>
#include <omp.h>
#include <utility>

// Give independent models, partitions and their row loops a single OpenMP
// team. No nested teams or reserved worker counts. Every range is synchronous
// with its caller. Only the outer jobs explicitly submitted below can outlive
// their call, and the team barrier always joins those jobs before returning.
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

// Only the producer retrieves a submitted result. All jobs must finish
// before the enclosing team releases their inputs. In a serial invocation
// defer execution to get(), including exceptions.
template <class F> auto submit(F work) {
  if (!omp_in_parallel())
    return std::async(std::launch::deferred, std::move(work));
  using Job = std::packaged_task<decltype(work())()>;
  auto job = std::make_shared<Job>(std::move(work));
  auto result = job->get_future();
#pragma omp task firstprivate(job)
  { (*job)(); }
  return result;
}

template <class F> void ranges(std::size_t count, int workers, F work) {
  if (!count) return;
  // Keep independent blocks small enough for workers to pick up more work
  // when some rows are skipped, including on the standalone recruitment path.
  if (!omp_in_parallel()) {
    const std::size_t blocks = std::min(count, std::size_t(workers) * 8);
#pragma omp parallel for num_threads(workers) schedule(dynamic, 1)
    for (std::size_t i = 0; i < blocks; ++i)
      work(count * i / blocks, count * (i + 1) / blocks);
    return;
  }
  // Use more blocks than workers for load balance, but keep tiny row loops
  // from generating a task per contig. The team can take blocks from any job.
  const std::size_t blocks = std::min(count, std::size_t(omp_get_num_threads()) * 8);
#pragma omp taskgroup
  {
    for (std::size_t i = 0; i < blocks; ++i) {
      const std::size_t begin = count * i / blocks, end = count * (i + 1) / blocks;
#pragma omp task firstprivate(begin, end) shared(work)
      { work(begin, end); }
    }
  }
}

template <class F> void each(std::size_t count, int workers, F work) {
  if (!count) return;
  if (!omp_in_parallel()) {
#pragma omp parallel for num_threads(workers) schedule(static)
    for (std::size_t i = 0; i < count; ++i) work(i);
    return;
  }
  ranges(count, workers, [&](std::size_t begin, std::size_t end) {
    for (std::size_t i = begin; i < end; ++i) work(i);
  });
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
