#pragma once
#include "pipeline.h"

namespace rb_marker {
struct DepthFeatures {
  int d = 0;
  Names names;
  std::vector<uint64_t> lengths;
  std::vector<float> x;
  // Borrow the input matrix until refinement returns. Only the original
  // long-contig rows are needed for log-depth splitting.
  const float *raw_large = nullptr;
  const float *row(size_t i) const { return x.data() + i * d; }
};

struct Bin {
  uint64_t bp = 0;
  MarkerSet markers;
  std::vector<float> mean;
  void join(const Bin &other);
};

DepthFeatures prepare_depth(Inputs in, rb_tasks::InputPool &pool);
std::vector<MarkerSet> marker_presence(const Names &names, const std::string &hits);
// Empty means keep the parent intact. Children preserve member order.
FisherBins split_by_depth(const DepthFeatures &depth, const std::vector<size_t> &members,
                          size_t parent, uint64_t seed);
Labels refine_partition(const DepthFeatures &m, FisherBins bins, size_t minimum, int threads,
                        const std::vector<MarkerSet> &marks, uint64_t seed, const Pmh *pmh = nullptr);
} // namespace rb_marker
