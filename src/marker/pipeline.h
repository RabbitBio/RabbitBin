#pragma once
#include <cstdint>
#include <memory>
#include <string>
#include <vector>
#include "../impl/rb_input_pool.h"

namespace rb_marker {
using Labels = std::vector<int32_t>;
// Nonempty, disjoint bins in split traversal order. Each bin keeps its
// original ascending contig row IDs for reproducible depth accumulation.
using SplitBins = std::vector<std::vector<size_t>>;

// Frozen after the FASTA/depth join. The pipeline joins its tasks before
// the caller releases the row-major dual depths and contig names.
struct Names {
  const std::string *large = nullptr, *small = nullptr;
  size_t nlong = 0, nsmall = 0;
  const std::string &operator[](size_t i) const {
    return i < nlong ? large[i] : small[i - nlong];
  }
};

struct Inputs {
  Names names;
  std::vector<uint64_t> lengths;
  const float *large = nullptr, *small = nullptr;
  size_t samples = 0;
  std::vector<double> factors;
  const float *depth_row(size_t i) const {
    return i < names.nlong ? large + i * 2 * samples
                           : small + (i - names.nlong) * 2 * samples;
  }
};

// Read-only view of the original contig graph, valid through refine().
struct ContigEdges {
  const uint32_t *from = nullptr, *to = nullptr;
  const float *weight = nullptr;
  size_t size = 0;
};

struct DepthFeatures;

class Pipeline {
public:
  Pipeline(const std::string &assembly, const std::string &reference, const std::string &cache,
           int threads, size_t minimum);
  ~Pipeline();
  rb_tasks::InputPool &pool();
  const DepthFeatures &prepare(Inputs input);
  Labels refine(SplitBins split, ContigEdges graph);
private:
  struct State;
  std::unique_ptr<State> s;
};
} // namespace rb_marker
