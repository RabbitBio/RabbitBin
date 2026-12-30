#pragma once
#include "pipeline.h"
#include <boost/container/vector.hpp>

namespace rb_marker {
struct DepthFeatures {
  int d = 0;
  Names names;
  std::vector<uint64_t> lengths;
  boost::container::vector<float> x;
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
                          const std::vector<double> &scale, size_t parent, uint64_t seed);
Labels refine_partition(const DepthFeatures &m, FisherBins bins, size_t minimum, int threads,
                        const std::vector<MarkerSet> &marks, uint64_t seed, const Pmh *pmh = nullptr);
} // namespace rb_marker
