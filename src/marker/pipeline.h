#pragma once
#include <algorithm>
#include <bitset>
#include <cstdint>
#include <initializer_list>
#include <memory>
#include <string>
#include <vector>
#include "../impl/rb_input_pool.h"
#include "../impl/rb_winner_bytes.h"

namespace rb_marker {
using Labels = std::vector<int32_t>;
// Nonempty, disjoint bins in Fisher traversal order. Each bin keeps its
// original ascending contig row IDs for reproducible depth accumulation.
using FisherBins = std::vector<std::vector<size_t>>;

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
  const float *depth_row(size_t i) const {
    return i < names.nlong ? large + i * 2 * samples
                           : small + (i - names.nlong) * 2 * samples;
  }
};

using MarkerSet = std::bitset<120>;

inline bool markers_disjoint(const MarkerSet &a, const MarkerSet &b) {
  return (a & b).none();
}

// One and two samples use the same PMH estimator for contigs and pooled bins.
// The caller owns the sequence views until refinement completes.
struct Pmh {
  // Use the graph's aligned winner blocks. Unused tail bytes stay zero
  // and do not contribute to either the match count or the sketch width.
  struct Signature {
    size_t width;
    std::vector<rb_winners::WinnerBlock> blocks;

    explicit Signature(size_t n = 0) : width(n), blocks(rb_winners::blocks_per_row(n)) {}
    Signature(std::initializer_list<uint8_t> codes) : Signature(codes.size()) {
      std::copy(codes.begin(), codes.end(), data());
    }
    uint8_t *data() { return reinterpret_cast<uint8_t *>(blocks.data()); }
  };

  Signature (*build)(const std::vector<size_t> &members);
  size_t baseline_matches;
};

struct DepthFeatures;

class Pipeline {
public:
  Pipeline(const std::string &assembly, const std::string &reference, const std::string &cache,
           int threads, size_t minimum);
  ~Pipeline();
  rb_tasks::InputPool &pool();
  const DepthFeatures &prepare(Inputs input);
  const std::vector<MarkerSet> &markers();
  Labels refine(FisherBins bins, uint64_t seed, const Pmh *pmh);
private:
  struct State;
  std::unique_ptr<State> s;
};
} // namespace rb_marker
