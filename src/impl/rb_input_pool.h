#pragma once

#include <algorithm>
#include <array>
#include <condition_variable>
#include <cstddef>
#include <deque>
#include <exception>
#include <functional>
#include <future>
#include <memory>
#include <mutex>
#include <omp.h>
#include <stdexcept>
#include <utility>

namespace rb_tasks {

// The FASTA readers and BAM producer submit work at different times and may
// block on I/O. Use one team for their compute kernels. Only the producers
// wait on completion. A worker always executes a leaf job, then pulls again.
class InputPool {
public:
  enum Source { screen, composition, scoring, depth, assembly, graph, sources };
  using Loop = std::function<void(std::size_t)>;

private:
  struct Batch {
    Loop work;
    std::size_t next = 0, count, remaining;
    std::promise<void> done;
    std::exception_ptr error;
    Batch(std::size_t n, Loop f) : work(std::move(f)), count(n), remaining(n) {}
  };
  const int size_;
  std::mutex lock_;
  std::condition_variable ready_;
  std::array<std::deque<std::shared_ptr<Batch>>, sources> queues_;
  std::array<int, sources> running_{};
  bool stopping_ = false;
  std::future<void> team_;

  // Prefer a ready producer with fewer workers currently serving it. When a
  // queue empties its workers can immediately take jobs from any other queue.
  int pick() const {
    int best = -1;
    for (int i = 0; i < sources; ++i)
      if (!queues_[i].empty() && (best < 0 || running_[i] < running_[best]))
        best = i;
    return best;
  }

  void worker() {
    std::unique_lock<std::mutex> guard(lock_);
    for (;;) {
      ready_.wait(guard, [&] { return stopping_ || pick() >= 0; });
      const int source = pick();
      if (source < 0) return;
      auto batch = queues_[source].front();
      const auto index = batch->next++;
      if (batch->next == batch->count) queues_[source].pop_front();
      ++running_[source];
      guard.unlock();
      std::exception_ptr error;
      try {
        batch->work(index);
      } catch (...) {
        error = std::current_exception();
      }
      guard.lock();
      --running_[source];
      if (error && !batch->error) batch->error = error;
      if (!--batch->remaining) {
        if (batch->error) batch->done.set_exception(batch->error);
        else batch->done.set_value();
      }
    }
  }

public:
  explicit InputPool(int size) : size_(size), team_(std::async(std::launch::async, [this] {
    // The producer's OpenMP settings do not carry over to std::async.
    // Match the CLI's requested team size, subject to the runtime limit.
    omp_set_dynamic(0);
#pragma omp parallel num_threads(size_)
    { worker(); }
  })) {}
  ~InputPool() { finish(); }

  void finish() {
    if (!team_.valid()) return;
    {
      std::lock_guard<std::mutex> guard(lock_);
      stopping_ = true;
    }
    ready_.notify_all();
    team_.get();
  }

  int size() const { return size_; }

  std::future<void> submit(Source source, std::size_t count, Loop fn) {
    auto batch = std::make_shared<Batch>(count, std::move(fn));
    auto done = batch->done.get_future();
    if (count == 0) {
      batch->done.set_value();
      return done;
    }
    {
      std::lock_guard<std::mutex> guard(lock_);
      if (stopping_) throw std::logic_error("input pool already closed");
      queues_[source].push_back(std::move(batch));
    }
    if (count == 1) ready_.notify_one();
    else ready_.notify_all();
    return done;
  }

  template <class F> void each(Source source, std::size_t count, F work) {
    const std::size_t blocks = std::min(count, std::size_t(size_) * 8);
    submit(source, blocks, [&](std::size_t b) {
      for (std::size_t i = b * count / blocks; i < (b + 1) * count / blocks; ++i)
        work(i);
    }).get();
  }
};
} // namespace rb_tasks
