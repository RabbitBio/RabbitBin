#include "../src/impl/rb_label_history.h"
#include <random>
#include <stdexcept>
#include <unordered_set>

int main() {
  RbLabelHistory history(100);
  std::vector<std::unordered_set<size_t>> expected(100);
  std::mt19937 rng(81);
  for (size_t i = 0; i < 100000; ++i) {
    const size_t node = rng()%100, previous = rng()%100, next = rng()%100;
    auto &seen = expected[node];
    if (seen.empty()) seen.insert(previous);
    const bool repeat = !seen.insert(next).second;
    if (history.repeated(node,previous,next) != repeat)
      throw std::runtime_error("label cycle detection changed");
  }
}
