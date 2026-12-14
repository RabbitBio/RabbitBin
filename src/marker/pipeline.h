#pragma once
#include <array>
#include <cstdint>
#include <future>
#include <memory>
#include <string>
#include <vector>
#include "extract.h"

namespace rb_marker {
using Labels = std::vector<int32_t>;
using Counts = std::array<float, 136>;
using CountRow = std::unique_ptr<Counts>;
using CountRows = std::vector<CountRow>;
struct Model;
// Frozen after the FASTA/depth join. The pipeline joins its tasks before
// the caller releases these names and row-major matrices. Only the first
// half of each dual-coverage row is consumed by the marker model.
struct Names {
  const std::string *large = nullptr, *small = nullptr;
  size_t nlong = 0;
  const std::string &operator[](size_t i) const {
    return i < nlong ? large[i] : small[i - nlong];
  }
};
struct Inputs {
  Names names;
  std::vector<uint64_t> lengths;
  const float *large = nullptr, *small = nullptr;
  size_t samples = 0;
  const float *depth_row(size_t i) const {
    return i < names.nlong ? large + i * 2 * samples
                           : small + (i - names.nlong) * 2 * samples;
  }
};

class Pipeline {
public:
  Pipeline(const std::string &assembly, const std::string &reference, const std::string &cache,
           int threads, size_t minimum);
  ~Pipeline();
  rb_tasks::InputPool &pool();
  void prepare(Inputs input);
  Labels refine(Labels split);
  // The input reader owns each row until the corresponding sketch task completes.
  CountRows large, small;

private:
  struct State;
  std::unique_ptr<State> s;
};
} // namespace rb_marker
