#pragma once
#include "pipeline.h"
#include <array>
#include <unordered_map>
#include <utility>

namespace rb_marker {
using Projection = std::array<float, 32>;
struct Composition {
  struct Row {
    size_t whole, halves;
  };
  std::unordered_map<std::string, Row> index;
  std::vector<Projection> scores;
};
struct Model {
  int n, d;
  std::vector<uint64_t> lengths;
  std::vector<float> x, noise, halves, weights;
  std::vector<double> measurements, hard_weights;
  std::vector<int> parents;
  // Each hit is a presence, stored once per (row, group). Most rows are empty.
  std::vector<size_t> marker_offsets;
  std::vector<uint8_t> marker_groups;
  std::vector<std::string> names;
  bool usable() const { return !parents.empty(); }
};
Composition composition(const std::string &assembly, rb_tasks::InputPool &pool);
Model prepare_model(Inputs in, Composition comp, const std::vector<std::string> &fragments,
                    const std::vector<float> &depth, rb_tasks::InputPool &pool);
void load_hits(Model &m, const std::string &table);
double quantile(std::vector<double> &values, double fraction);
Labels compact(Labels labels, const Model &m, size_t floor, bool appearance = false);
Labels fit(const Model &m, Labels labels, size_t floor, int threads, Labels *recruit);
Labels merge(const Model &m, Labels split, int threads);
} // namespace rb_marker
