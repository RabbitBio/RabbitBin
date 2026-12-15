#pragma once
#include "pipeline.h"
#include "../phmap.h"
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
using ContigMarkers = phmap::flat_hash_map<size_t, MarkerSet>;

struct Bin {
  uint64_t bp = 0;
  float count = 0; // Keep the same single precision as the centre update.
  MarkerSet markers;
  std::vector<float> mean;
  void join(const Bin &other);
};

DepthFeatures prepare_depth(Inputs in, rb_tasks::InputPool &pool);
ContigMarkers assign_markers(std::vector<Bin> &bins, const Names &names, const Labels &labels,
                             const std::string &hits);
float depth_distance(const float *x, const float *y, const std::vector<float> &scale);
Labels refine_partition(const DepthFeatures &m, SplitBins split, size_t minimum, int threads,
                        const std::string &hits = {});
} // namespace rb_marker
