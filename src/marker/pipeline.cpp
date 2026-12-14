#include "model.h"
#include <cstdio>
#include <stdexcept>

namespace rb_marker {
using namespace std;
struct Pipeline::State {
  const int threads;
  const size_t minimum;
  rb_tasks::InputPool pool;
  future<Hits> hits;
  future<Model> measurements;

  State(int n, size_t floor) : threads(n), minimum(floor), pool(n) {}
};

Pipeline::Pipeline(const string &assembly, const string &reference, const string &cache,
                   int threads, size_t floor)
    : s(make_unique<State>(threads, floor)) {
  s->hits = async(launch::async, [this, assembly, reference, cache] {
    return extract(assembly, reference, cache, s->pool);
  });
}

Pipeline::~Pipeline() = default;

rb_tasks::InputPool &Pipeline::pool() { return s->pool; }

void Pipeline::prepare(Inputs input) {
  if (large.size() != input.names.nlong || large.size() + small.size() != input.lengths.size())
    throw runtime_error("composition and depth row counts disagree");
  large.reserve(input.lengths.size());
  for (auto &row : small) large.push_back(std::move(row));
  CountRows().swap(small);
  s->measurements = async(launch::async, [this, in = std::move(input), counts = std::move(large)]() mutable {
    return prepare_model(std::move(in), std::move(counts), s->pool);
  });
}

Labels Pipeline::refine(Labels split) {
  auto model = s->measurements.get();
  auto hits = s->hits.get();
  s->pool.finish();
  fprintf(stderr, "[marker] %s (V6-QU)\n", hits.cached ? "hit" : "computed");
  if (split.size() != model.lengths.size())
    throw runtime_error("inconsistent marker and split rows");
  load_hits(model, hits.table);
  model.names = {};
  return refine_partition(model, std::move(split), s->minimum, s->threads);
}
} // namespace rb_marker
