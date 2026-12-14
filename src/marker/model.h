#pragma once
#include "pipeline.h"
#include "../phmap.h"
#include <array>
#include <utility>

namespace rb_marker {
using Projection = std::array<float, 32>;
struct Model {
  int n, d;
  std::vector<uint64_t> lengths;
  std::vector<float> x, noise;
  // Each hit is a presence, stored once per (row, group). Most rows are empty.
  std::vector<size_t> marker_offsets;
  std::vector<uint8_t> marker_groups;
  Names names;
};
Model prepare_model(Inputs in, CountRows counts, rb_tasks::InputPool &pool);
void load_hits(Model &m, const std::string &table);
double quantile(std::vector<double> &values, double fraction);
Labels compact(Labels labels, const Model &m, size_t floor, Labels *retained = nullptr);
inline constexpr size_t merge_min_bp = 20000;
Labels refine_partition(Model &m, Labels split, size_t floor, int threads);
} // namespace rb_marker
