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
           const vector<size_t> &expected, vector<GraphNodeId> profiles = {}) {
  if (profiles.empty()) profiles.assign(order.size(), unshared_profile);
  const auto weights = g.edgeScore;
  for (int workers : {1, 4}) {
    numThreads = workers;
    vector<size_t> labels;
    cluster_by_propagation(g, labels, order, marks, profiles);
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

void combined_support() {
  // Before 0 votes, vertices 1 and 2 join 3, and 4 joins 5. Three .8
  // edges give label 3 a Fisher score of .860, beating the .85 edge to 5.
  Graph g(6);
  g.incs.resize(6);
  for (size_t i : {1, 2, 3}) edge(g, 0, i, .8f);
  edge(g, 0, 4, .85f);
  edge(g, 1, 3, .99f);
  edge(g, 2, 3, .99f);
  edge(g, 4, 5, .99f);
  const vector<size_t> order{1, 2, 3, 4, 5, 0};
  vector<MarkerSet> marks(6);
  check(g, order, marks, {3, 3, 3, 3, 5, 5});

  // A marker conflict with the winning label leaves 0 in place.
  marks[0].set(4);
  marks[1].set(4);
  check(g, order, marks, {0, 3, 3, 3, 5, 5});

  // When all three .8 edges have the same complete profile, their
  // score falls to .408. The edge to label 5 now wins outright.
  marks.assign(6, MarkerSet{});
  const auto none = unshared_profile;
  const vector<GraphNodeId> profiles{none, 1, 1, 1, none, none};
  const vector<size_t> assigned{5, 3, 3, 3, 5, 5};
  check(g, order, marks, assigned, profiles);

  vector<float> confidence, second_score;
  vector<size_t> other;
  compute_node_confidence(g, assigned, profiles, confidence, other, second_score);
  const double expected = lpa_combine(3, 3 * std::log(.2) - 2 * std::log1p(-rb_coverage::cutoff));
  if (other[0] != 3 || std::abs(second_score[0] - expected) > 1e-6 ||
      std::abs(confidence[0] - (.85 - expected)) > 1e-6)
    throw std::runtime_error("confidence disagrees with the Fisher vote");

  // A marker collision with 5 must not redirect vertex 0 to 3.
  marks[0].set(6);
  marks[5].set(6);
  check(g, order, marks, {0, 3, 3, 3, 5, 5}, profiles);
}

void repeated_profiles() {
  // The first four rows share a MAPQ order. A missing observation
  // must not count as another measurement of the same complete trend.
  const float depth[] = {
    3, 4, 5, 1, 2, 3,
    5, 4, 3, 7, 8, 9,
    3, 1, 4, 0, 2, 3,
    3, 1, 4, 0, 2, 3,
    1, 2, 3, 1, 2, 2,
    7, 8, 9, 4, 8, 8
  };
  float rows[36];
  for (size_t i = 0; i < 6; ++i)
    rb_coverage::project(depth + 6 * i, rows + 6 * i, 3);
  const auto none = unshared_profile;
  if (relative_profile_ids(rows, depth, 6, 3) != vector<GraphNodeId>{0,0,none,none,4,4})
    throw std::runtime_error("complete, tied or missing profile mismatch");

  // One and two samples use the raw graph coordinates.
  const float one[] = {3,1, 2,1, 4,2, 2,0, 3,0};
  const float two[] = {1,2,3,4, 5,6,3,4, 9,1,6,8};
  if (relative_profile_ids(one, one, 5, 1) != vector<GraphNodeId>{0,0,none,none,none} ||
      relative_profile_ids(two, two, 3, 2) != vector<GraphNodeId>{0,0,none})
    throw std::runtime_error("unexpected grouping of raw MAPQ depths");
}

void shared_evidence() {
  FisherScores votes;
  const auto none = unshared_profile;
  const double t = rb_coverage::cutoff;
  const auto boundary = StoredDistance(std::log(1. - StoredDistance(t)));
  const auto low = StoredDistance(std::log(1. - .4));
  const auto a = StoredDistance(std::log(1. - .8));
  const auto b = StoredDistance(std::log(1. - .9));
  auto check_score = [&](size_t index, double expected) {
    const auto &slot = votes.slots.at(votes.touched.at(index));
    if (!(std::abs(slot.score() - expected) <= 1e-7))
      throw std::runtime_error("unexpected Fisher evidence");
  };
  // Label 8 and label 9 share the same profile independently. The
  // threshold term is retained once per label, even for mixed weights.
  votes.begin(8);
  votes.add(8, 2, a);
  votes.add(9, 2, a);
  votes.add(8, 1, a);
  votes.add(8, 2, b);
  votes.add(9, 2, b);
  check_score(0, lpa_combine(3, 2. * a + b - std::log1p(-t)));
  check_score(1, lpa_combine(2, double(a) + b - std::log1p(-t)));

  // Sufficiently strong edges can still win together, even when all
  // their supporters have the same profile.
  votes.begin(3);
  for (int i = 0; i < 3; ++i) votes.add(4, 7, StoredDistance(std::log(.05)));
  if (votes.slots[votes.touched.front()].score() <= .95)
    throw std::runtime_error("support above the cutoff was lost");

  // The initial equality for two cutoff edges applies to distinct
  // evidence. Two identical profiles share just one cutoff term.
  votes.begin(8);
  votes.add(1, none, boundary);
  votes.add(1, none, boundary);
  votes.add(2, 7, boundary);
  votes.add(2, 7, boundary);
  votes.add(3, 2, low);
  votes.add(3, 2, low);
  check_score(0, t);
  check_score(1, lpa_combine(2, std::log1p(-t)));
  check_score(2, lpa_combine(2, 2. * low));

  // Reuse the scratch space and reverse the within-group order.
  votes.begin(2);
  votes.add(9, 2, b);
  votes.add(9, 2, a);
  check_score(0, lpa_combine(2, double(a) + b - std::log1p(-t)));
}

void label_scores() {
  FisherScores scores;
  auto vote = [&](const vector<size_t> &labels, const vector<double> &weights,
                  GraphNodeId expected) {
    vector<LpaArc> arcs;
    for (double w : weights)
      arcs.push_back({uint32_t(arcs.size()), StoredDistance(std::log(1. - w))});
    vector<GraphNodeId> profiles(labels.size(), unshared_profile);
    if (scores.winner(arcs.data(), arcs.data() + arcs.size(), labels, 0, profiles) != expected)
      throw std::runtime_error("unexpected Fisher move");
  };
  // The second vote lowers label 2's combined score below label 1's.
  vote({1, 2, 2}, {.89, .90, .72}, 1);
  // Tied labels retain encounter order unless the current label ties.
  vote({1, 2, 1, 2}, {.90, .90, .72, .72}, 1);
  vote({1, 0, 1, 0}, {.90, .90, .72, .72}, 0);
  // Reuse the accumulator with a different number of votes per label.
  vote({1, 2, 1, 1}, {.79, .85, .80, .80}, 1);
  vote({1, 2, 1, 1}, {.79, .87, .80, .80}, 2);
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
  combined_support();
  label_scores();
  repeated_profiles();
  shared_evidence();
  best_label_only();
  release_and_retry();
  contested_label();
}
