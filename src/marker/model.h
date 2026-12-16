#pragma once
#include "pipeline.h"
#include <bitset>

namespace rb_marker {
struct DepthFeatures {
  int d = 0;
  Names names;
  std::vector<uint64_t> lengths;
  std::vector<float> x;
  const float *row(size_t i) const { return x.data() + i * d; }
};

using MarkerSet = std::bitset<120>;
struct Bin {
  uint64_t bp = 0;
  MarkerSet markers;
  std::vector<float> mean;
  void join(const Bin &other);
};

DepthFeatures prepare_depth(Inputs in, rb_tasks::InputPool &pool);
std::vector<MarkerSet> marker_presence(const Names &names, const std::string &hits);
float depth_distance(const float *x, const float *y, const std::vector<float> &scale);
Labels refine_partition(const DepthFeatures &m, SplitBins split, size_t minimum, int threads,
                        const std::string &hits = {});
} // namespace rb_marker
