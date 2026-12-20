// The same Fisher kernel runs serial sweeps and ordered parallel levels.
#include "src/rabbitbin.h"
#include "src/impl/rb_tasks.h"
#include "src/impl/rb_cluster.cpp"

namespace {
using rb_marker::MarkerSet;
using std::vector;

void edge(Graph &g, GraphNodeId a, GraphNodeId b, float w) {
  const GraphEdgeId id = g.getEdgeCount();
  g.from.push_back(a);
  g.to.push_back(b);
  g.edgeScore.push_back(w);
  g.incs[a].push_back(id);
  g.incs[b].push_back(id);
}

void check(Graph &g, const vector<size_t> &order, const vector<MarkerSet> &marks,
           const vector<size_t> &expected, bool multi_sample) {
  const auto weights = g.edgeScore;
  for (int workers : {1, 4}) {
    numThreads = workers;
    vector<size_t> labels;
    cluster_by_propagation(g, labels, order, marks, multi_sample);
    if (labels != expected || g.edgeScore != weights)
      throw std::runtime_error("unexpected constrained Fisher partition or modified edge");
    vector<MarkerSet> used(labels.size());
    for (size_t i = 0; i < labels.size(); ++i) {
      auto &mask = used.at(labels[i]);
      if ((mask & marks[i]).any()) throw std::runtime_error("marker collision");
      mask |= marks[i];
    }
  }
}

void check(Graph &g, const vector<size_t> &order, const vector<MarkerSet> &marks,
           const vector<size_t> &expected) {
  for (bool multi_sample : {false, true})
    check(g, order, marks, expected, multi_sample);
}

void competing_edge() {
  // Vertices 1 and 2 join 3, and 4 joins 5 before 0 votes. Three .8 edges
  // beat either competing edge, but two .8 edges give only about .831.
  for (float rival : {.82f, .85f}) {
    Graph g(6);
    g.incs.resize(6);
    for (size_t i : {1, 2, 3}) edge(g, 0, i, .8f);
    edge(g, 0, 4, rival);
    edge(g, 1, 3, .99f);
    edge(g, 2, 3, .99f);
    edge(g, 4, 5, .99f);
    const vector<size_t> order{1, 2, 3, 4, 5, 0};
    vector<MarkerSet> marks(6);
    vector<size_t> expected{3, 3, 3, 3, 5, 5};
    check(g, order, marks, expected, false);
    if (rival == .85f) expected[0] = 0;
    check(g, order, marks, expected, true);
    marks[0].set(4);
    marks[1].set(4);
    check(g, order, marks, {0, 3, 3, 3, 5, 5});
  }
}

void strongest_support() {
  FisherScores scores;
  auto vote = [&](const vector<size_t> &labels, const vector<double> &weights,
                  bool multi_sample, GraphNodeId expected) {
    vector<LpaArc> arcs;
    for (double w : weights)
      arcs.push_back({uint32_t(arcs.size()), StoredDistance(std::log(1. - w))});
    if (scores.winner(arcs.data(), arcs.data() + arcs.size(), labels, 0, multi_sample) != expected)
      throw std::runtime_error("unexpected Fisher move");
  };
  // The winning label can have just one edge. The stronger rival is
  // weakened by its second vote, so the full Fisher scores favour 1.
  vote({1, 2, 2}, {.89, .90, .72}, false, 1);
  vote({1, 2, 2}, {.89, .90, .72}, true, 0);
  // A tied strongest edge belongs to both labels. Preserve the first
  // winner even though its two-edge score is below the single-edge score.
  vote({1, 2, 1, 2}, {.90, .90, .72, .72}, true, 1);
  vote({1, 0, 1, 0}, {.90, .90, .72, .72}, true, 0);
  // The strongest two may arrive last. Reuse scratch across different votes.
  vote({1, 2, 1, 1}, {.79, .82, .80, .80}, true, 1);
  vote({1, 2, 1, 1}, {.79, .85, .80, .80}, true, 0);
}

void best_label_only() {
  Graph g(5);
  g.incs.resize(5);
  edge(g, 0, 1, .99f);
  edge(g, 0, 2, .8f);
  edge(g, 2, 3, .98f);
  vector<MarkerSet> marks(5);
  marks[0].set(1);
  marks[1].set(1);
  // The highest-scoring edge stays in the graph and vetoes the move.
  // Skipping it before scoring would redirect vertex 0 to the weaker label.
  check(g, {0, 1, 2, 3, 4}, marks, {0, 1, 3, 3, 4});
  check(g, {0, 1, 2, 3, 4}, vector<MarkerSet>(5), {1, 1, 3, 3, 4});
}

void release_and_retry() {
  Graph g(7);
  g.incs.resize(7);
  edge(g, 0, 1, .9f);
  edge(g, 0, 2, .8f);
  edge(g, 0, 5, .87f);
  edge(g, 0, 6, .87f);
  edge(g, 1, 3, .88f);
  edge(g, 1, 4, .88f);
  edge(g, 3, 4, .99f);
  vector<MarkerSet> marks(7);
  marks[1].set(3);
  marks[2].set(3);
  // Vertex 1 releases group 3 when it leaves label 1 for label 4.
  // Vertex 2 must retry even though its only neighbour 0 stayed in 1.
  check(g, {0, 2, 1, 3, 4, 5, 6}, marks, {1, 4, 1, 4, 4, 1, 1});
}

void contested_label() {
  // Nonadjacent leaves in different task chunks compete for the centre.
  // Reverse ID order to distinguish sweep order from vertex order.
  constexpr size_t n = 1025;
  Graph g(n);
  g.incs.resize(n);
  vector<MarkerSet> marks(n);
  vector<size_t> order(n), expected(n, 0);
  std::iota(order.rbegin(), order.rend(), 0);
  for (size_t i = 1; i < n; ++i) edge(g, 0, i, .9f);
  for (size_t i : {1, 400, 800}) marks[i].set(48);
  marks[256].set(2);
  marks[512].set(12);
  expected[1] = 1;
  expected[400] = 400;
  check(g, order, marks, expected);
}
} // namespace

int main() {
  Graph empty(0);
  check(empty, {}, {}, {});
  competing_edge();
  strongest_support();
  best_label_only();
  release_and_retry();
  contested_label();
}
