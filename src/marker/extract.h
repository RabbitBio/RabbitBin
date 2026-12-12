#pragma once
#include "../impl/rb_input_pool.h"
#include <string>
#include <vector>

namespace rb_marker {
struct Hits {
  std::string table;
  double seconds = 0;
  bool cached = false;
};
Hits extract(const std::string &assembly, const std::string &reference, const std::string &cache,
             rb_tasks::InputPool &pool);
} // namespace rb_marker
