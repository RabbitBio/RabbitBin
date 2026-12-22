#include "../src/impl/rb_graph_coverage.h"
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>

// Permutations on opposite sides of the cutoff, within one part per million.
static void boundary(int m, std::initializer_list<int> swaps, bool passes) {
  std::vector<float> raw(m), rows(4 * m);
  std::iota(raw.begin(), raw.end(), 1.f);
  for (int c : {0, 1}) rb_coverage::project_ranks(raw.data(), rows.data() + c * m, m);
  int i = 0;
  for (int j : swaps) std::swap(raw[i++], raw[j]);
  for (int c : {2, 3}) rb_coverage::project_ranks(raw.data(), rows.data() + c * m, m);
  const double score = rb_coverage::mean_rank_similarity(rows.data(), rows.data() + 2 * m, m);
  if ((score >= rb_coverage::cutoff) != passes || std::abs(score - rb_coverage::cutoff) > 1e-6)
    throw std::runtime_error("invalid cutoff fixture");
}

// With three samples a single adjacent swap gives rho = 0.5. The
// unaltered channel can compensate, but a constant profile cannot.
static void dual_ranks() {
  const float up[] = {1, 2, 3}, swap[] = {1, 3, 2}, down[] = {3, 2, 1}, flat[] = {1, 1, 1};
  std::vector<float> rows(6 * 6);
  auto project = [&](int i, const float *a, const float *u, double expected) {
    float *out = rows.data() + 6 * i;
    rb_coverage::project_ranks(a, out, 3);
    rb_coverage::project_ranks(u, out + 3, 3);
    if (std::abs(rb_coverage::mean_rank_similarity(rows.data(), out, 3) - expected) > 1e-6)
      throw std::runtime_error("two independent rank correlations required");
  };
  project(0, up, up, 1.);
  project(1, up, swap, .75);
  project(2, swap, up, .75);
  project(3, flat, up, .5);
  project(4, down, up, 0.);
  project(5, down, down, -1.);
}

static void dual_magnitudes() {
  // The all-read roots agree. The MAPQ roots differ by one in each sample,
  // so that channel alone falls below the cutoff but their mean passes.
  const float raw[] = {36, 49, 64, 9, 16, 25, 36, 49, 64, 4, 9, 16};
  const float prepared[] = {6, 7, 8, .3f, .4f, .5f, 6, 7, 8, .2f, .3f, .4f};
  const rb_coverage::GraphCoverage graph(raw, prepared, 2, 3);
  const double u = 1. - (1. / std::sqrt(6.5) + 1. / std::sqrt(12.5) + 1. / std::sqrt(20.5)) / 3;
  const double mean = (1. + u) * .5;
  if (u >= rb_coverage::cutoff || mean < rb_coverage::cutoff ||
      std::abs(graph.absolute(0, 1) - mean) > 1e-12 || graph.edge_weight(0, 1) != graph.absolute(0, 1))
    throw std::runtime_error("absolute similarity must average both raw depth channels");
}

static void dual_weighted_jaccard() {
  // The two channels have different total depths but equal weight.
  const float raw[] = {4, 8, 4, 0, 4, 4, 2, 0};
  const float prepared[] = {2, std::sqrt(8.f), 4, 0, 2, 2, 2, 0};
  const rb_coverage::GraphCoverage graph(raw, prepared, 2, 2);
  const double expected = .5 * (8. / 12. + 2. / 4.);
  if (graph.compare(0, 1).relative != expected || graph.edge_weight(1, 0) != expected)
    throw std::runtime_error("average the two depth Jaccards after summing over samples");

  // Clip each magnitude separately, even when the MAPQ discrepancy exceeds one.
  const float single[] = {16, 16, 16, 0}, roots[] = {4, 16, 4, 0};
  const rb_coverage::GraphCoverage one(single, roots, 2, 1);
  if (one.compare(0, 1).absolute != .5 || one.compare(0, 1).relative != .5)
    throw std::runtime_error("clip within channels before averaging");
}

static void empty_profiles() {
  for (int m : {1, 2, 3, 5}) {
    std::vector<float> empty(4 * m);
    rb_coverage::GraphCoverage graph(empty.data(), empty.data(), 2, m);
    if (graph.edge_weight(0, 1) != 0.)
      throw std::runtime_error("joint absence cannot support an edge");
    if (graph.absolute(0, 1) != 1.)
      throw std::runtime_error("empty columns contribute zero absolute difference");
  }
}

int main() {
  empty_profiles();
  dual_weighted_jaccard();
  dual_ranks();
  dual_magnitudes();
  boundary(114, {31, 102, 111, 113}, false);
  boundary(88, {5, 64, 79, 82}, true);
}
