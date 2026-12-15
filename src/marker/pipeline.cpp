#include "model.h"
#include "extract.h"
#include <cstdio>
#include <functional>
#include <future>
#include <utility>

namespace rb_marker {
using namespace std;
struct Pipeline::State {
  const int threads;
  const size_t minimum;
  rb_tasks::InputPool pool;
  future<Hits> hits;
  future<DepthFeatures> depth;

  State(int n, size_t floor) : threads(n), minimum(floor), pool(n) {}
};

Pipeline::Pipeline(const string &assembly, const string &reference, const string &cache,
                   int threads, size_t floor)
    : s(make_unique<State>(threads, floor)) {
  s->hits = async(launch::async, extract, assembly, reference, cache, ref(s->pool));
}

Pipeline::~Pipeline() = default;

rb_tasks::InputPool &Pipeline::pool() { return s->pool; }

void Pipeline::prepare(Inputs input) {
  s->depth = async(launch::async, prepare_depth, std::move(input), ref(s->pool));
}

Labels Pipeline::refine(SplitBins split) {
  auto depth = s->depth.get();
  auto hits = s->hits.get();
  s->pool.finish();
  fprintf(stderr, "[marker] %s (PMH + dual depth + marker)\n", hits.cached ? "hit" : "computed");
  return refine_partition(depth, std::move(split), s->minimum, s->threads, hits.table);
}
} // namespace rb_marker
