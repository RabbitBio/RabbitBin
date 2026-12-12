#include "model.h"
#include "kernels.h"
#include <algorithm>
#include <cstdio>
#include <map>
#include <omp.h>
#include <stdexcept>

namespace rb_marker {
using namespace std;
struct Pipeline::State {
  const int threads;
  const size_t minimum;
  const double start = omp_get_wtime();
  atomic<int> marker_load, composition_load;
  shared_future<Hits> hits;
  double load_seconds = 0;
  future<Composition> counts;
  future<Model> measurements;
  Model model;
  map<string, Labels> partitions;
  Labels recruited;
  map<string, future<Labels>> fits;

  State(int n, size_t floor)
      : threads(n), minimum(floor), marker_load(max(1, n / 6)), composition_load(max(1, n / 16)) {}
};

Pipeline::Pipeline(const string &assembly, const string &reference, const string &cache,
                   int threads, size_t floor)
    : s(make_unique<State>(threads, floor)) {
  // Keep one worker for the graph. On small budgets defer work rather
  // than demanding a minimum number of CPUs to enable the marker option.
  s->hits = async(threads < 2 ? launch::deferred : launch::async,
                  [this, assembly, reference, cache, threads] {
                    return extract(assembly, reference, cache, max(1, threads / 2), s->marker_load);
                  });
  s->counts = async(threads < 3 ? launch::deferred : launch::async, [this, assembly] {
    auto comp = composition(assembly, s->composition_load);
    s->composition_load = 0;
    return comp;
  });
}

Pipeline::~Pipeline() = default;

int Pipeline::budget() const { return max(1, s->threads - s->marker_load - s->composition_load); }

void Pipeline::prepare(Inputs input) {
  s->measurements =
      async(s->threads < 3 ? launch::deferred : launch::async, [this, in = move(input)]() mutable {
        auto model = prepare_model(move(in), s->counts.get(), fragment_names, fragment_depth,
                                   min(8, max(1, s->threads / 4)));
        vector<string>().swap(fragment_names);
        vector<float>().swap(fragment_depth);
        return model;
      });
}

void Pipeline::submit(const string &name, Labels ids) {
  auto &p = s->partitions;
  if (name == "split") {
    s->model = s->measurements.get();
    if (s->model.usable()) {
      // Only merge consumes the marker matrix. Populate it while the other
      // models read the disjoint, immutable measurement fields. Joining this
      // future synchronizes the final selector with both writes.
      const int workers = min(8, max(1, s->threads / 8));
      s->fits["merge_marker"] = async(s->threads < 8 ? launch::deferred : launch::async,
                                      [this, workers, split = ids, pending = s->hits]() mutable {
                                        const auto &hits = pending.get();
                                        if (hits.table.empty())
                                          return Labels{};
                                        const double start = omp_get_wtime();
                                        load_hits(s->model, hits.table);
                                        s->load_seconds = omp_get_wtime() - start;
                                        return merge(s->model, move(split), workers);
                                      });
    }
  }
  if (!s->model.usable())
    return;
  if (name == "split" || name == "native_edge80_core" || name == "native_edge90_core") {
    const bool primary = name == "split";
    const string result =
        primary ? "mixture_preserve" : name.substr(0, name.size() - 5) + "_calibrated";
    int threads = primary ? min(32, max(1, s->threads / 2)) : min(8, max(1, s->threads / 8));
    s->fits[result] = async(s->threads < 4 ? launch::deferred : launch::async,
                            [this, primary, threads, labels = move(ids)]() mutable {
                              return fit(s->model, move(labels), s->minimum, threads,
                                         primary ? &s->recruited : nullptr);
                            });
  } else
    p[name] = move(ids);
}

Labels Pipeline::select(Labels baseline) {
  auto &p = s->partitions;
  auto &model = s->model;
  const double start = omp_get_wtime();
  const auto &hits = s->hits.get();
  const double wait = omp_get_wtime() - start;
  for (auto &pair : s->fits)
    p[pair.first] = pair.second.get();
  Labels selected;
  int accepted = 0;
  if (model.usable() && !hits.table.empty()) {
    p["baseline"] = move(baseline);
    p["recruit_calibrated"] = move(s->recruited);
    vector<int32_t> partitions;
    partitions.reserve(10 * size_t(model.n));
    for (string name : {"baseline", "recruit_calibrated", "mixture_preserve", "merge_marker",
                        "native_edge80", "native_edge90", "native_power2", "native_split50",
                        "native_edge80_calibrated", "native_edge90_calibrated"}) {
      auto &v = p.at(name);
      if (int(v.size()) != model.n)
        throw runtime_error("inconsistent candidate size for " + name);
      if (name != "baseline")
        v = compact(move(v), model, s->minimum, true);
      partitions.insert(partitions.end(), v.begin(), v.end());
      Labels().swap(v);
    }
    selected.resize(model.n);
    Labels source(model.n);
    int count = 0;
    accepted = rb_select(model.n, 10, partitions.data(), model.lengths.data(), model.markers.data(),
                         s->minimum, selected.data(), source.data(), &count);
    if (accepted < 0)
      throw runtime_error("marker selection failed");
  }
  fprintf(stderr, "[marker] %s  stage=%.2fs  wait=%.3fs  load=%.3fs  total=%.2fs  bins=%d\n",
          hits.cached ? "hit" : "computed", hits.seconds, wait, s->load_seconds,
          omp_get_wtime() - s->start, accepted);
  if (!accepted) {
    fprintf(stderr, "[marker] no supported bins, retaining native partition\n");
    selected.clear();
  }
  return selected;
}
} // namespace rb_marker
