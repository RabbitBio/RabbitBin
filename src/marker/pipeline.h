#pragma once
#include <atomic>
#include <cstdint>
#include <future>
#include <memory>
#include <string>
#include <vector>
#include "extract.h"

namespace rb_marker {
using Labels = std::vector<int32_t>;
struct Composition;
struct Model;
struct Inputs {
  std::vector<std::string> names;
  std::vector<uint64_t> lengths;
  std::vector<float> depth;
  size_t nlong = 0, samples = 0;
};

class Pipeline {
public:
  Pipeline(const std::string &assembly, const std::string &reference, const std::string &cache,
           int threads, size_t minimum);
  ~Pipeline();
  rb_tasks::InputPool &pool();
  void prepare(Inputs input);
  void submit(const std::string &name, Labels labels);
  Labels select(Labels baseline);
  std::vector<std::string> fragment_names;
  std::vector<float> fragment_depth;

private:
  struct State;
  std::unique_ptr<State> s;
};
} // namespace rb_marker
