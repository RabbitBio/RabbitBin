#pragma once
#include <atomic>
#include <string>
#include <vector>

namespace rb_marker {
struct Hits {
  std::string table;
  double seconds = 0;
  bool cached = false;
};
Hits extract(const std::string &assembly, const std::string &reference, const std::string &cache,
             int threads, std::atomic<int> &load);
} // namespace rb_marker
