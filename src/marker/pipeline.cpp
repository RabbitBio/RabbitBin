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
  DepthFeatures depth;
  vector<MarkerSet> marks;

  State(int n, size_t floor) : threads(n), minimum(floor), pool(n) {}
};

Pipeline::Pipeline(const string &assembly, const string &reference, const string &cache,
                   int threads, size_t floor)
    : s(make_unique<State>(threads, floor)) {
  s->hits = async(launch::async, extract, assembly, reference, cache, ref(s->pool));
}

Pipeline::~Pipeline() = default;

rb_tasks::InputPool &Pipeline::pool() { return s->pool; }

const DepthFeatures &Pipeline::prepare(Inputs input) {
  s->depth = prepare_depth(std::move(input), s->pool);
  return s->depth;
}

const vector<MarkerSet> &Pipeline::markers() {
  if (s->hits.valid()) {
    auto hits = s->hits.get();
    s->pool.finish();
    fprintf(stderr, "[marker] %s (PMH + dual depth + marker)\n", hits.cached ? "hit" : "computed");
    s->marks = marker_presence(s->depth.names, hits.table);
  }
  return s->marks;
}

Labels Pipeline::refine(FisherBins bins, uint64_t seed, const Pmh *pmh) {
  return refine_partition(s->depth, std::move(bins), s->minimum, s->threads, markers(), seed, pmh);
}
} // namespace rb_marker
