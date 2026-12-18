#pragma once
#include "pipeline.h"

namespace rb_marker {
struct DepthFeatures {
  int d = 0;
  Names names;
  std::vector<uint64_t> lengths;
  std::vector<float> x;
  std::vector<double> factors;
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
Labels refine_partition(const DepthFeatures &m, FisherBins bins, size_t minimum, int threads,
                        const std::vector<MarkerSet> &marks, const Pmh *pmh = nullptr);
} // namespace rb_marker
