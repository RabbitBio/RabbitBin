#include "model.h"
#include "../impl/rb_tasks.h"
#include <algorithm>
#include <cstdio>
#include <stdexcept>

namespace rb_marker {
using namespace std;
struct Pipeline::State {
  const int threads;
  const size_t minimum;
  rb_tasks::InputPool pool;
  future<Hits> hits;
  future<Composition> counts;
  future<Model> measurements;

  State(int n, size_t floor) : threads(n), minimum(floor), pool(n) {}
};

Pipeline::Pipeline(const string &assembly, const string &reference, const string &cache,
                   int threads, size_t floor)
    : s(make_unique<State>(threads, floor)) {
  s->hits = async(launch::async, [this, assembly, reference, cache] {
    return extract(assembly, reference, cache, s->pool);
  });
  s->counts = async(launch::async, [this, assembly] { return composition(assembly, s->pool); });
}

Pipeline::~Pipeline() = default;

rb_tasks::InputPool &Pipeline::pool() { return s->pool; }

void Pipeline::prepare(Inputs input) {
  s->measurements = async(launch::async, [this, in = move(input)]() mutable {
    auto model = prepare_model(move(in), s->counts.get(), fragment_names, fragment_depth, s->pool);
    vector<string>().swap(fragment_names);
    vector<float>().swap(fragment_depth);
    return model;
  });
}

Labels Pipeline::refine(Labels split) {
  auto model = s->measurements.get();
  auto hits = s->hits.get();
  s->pool.finish();
  fprintf(stderr, "[marker] %s (V6-QU)\n", hits.cached ? "hit" : "computed");
  if (split.size() != model.lengths.size())
    throw runtime_error("inconsistent marker and split rows");
  // No core can be formed below the internal merge floor. This includes
  // tiny assemblies without any eligible half-contig measurements.
  if (!model.usable()) {
    split = compact(move(split), model, merge_min_bp);
    if (all_of(split.begin(), split.end(), [](int id) { return id < 0; })) return split;
    throw runtime_error("V6-QU requires matched half-contig depths for calibration");
  }
  load_hits(model, hits.table);
  model.names = {};
  auto joined = merge(model, move(split), s->threads);
  return recruit(model, move(joined), s->minimum, s->threads);
}
} // namespace rb_marker
