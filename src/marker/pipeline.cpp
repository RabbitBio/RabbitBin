#include "model.h"
#include "kernels.h"
#include "../impl/rb_tasks.h"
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
  rb_tasks::InputPool pool;
  shared_future<Hits> hits;
  double load_seconds = 0;
  future<Composition> counts;
  future<Model> measurements;
  Model model;
  map<string, Labels> partitions;
  Labels recruited;
  map<string, future<Labels>> fits;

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

void Pipeline::submit(const string &name, Labels ids) {
  auto &p = s->partitions;
  if (name == "split") {
    s->model = s->measurements.get();
    if (s->model.usable()) {
      // Only merge consumes the hit lists. The other models read disjoint,
      // immutable fields. All input work has joined once the hits are ready.
      s->fits["merge_marker"] = rb_tasks::submit([this, split = ids]() mutable {
        const auto &hits = s->hits.get();
        s->pool.finish();
        if (hits.table.empty()) return Labels{};
        const double start = omp_get_wtime();
        load_hits(s->model, hits.table);
        vector<string>().swap(s->model.names);
        s->load_seconds = omp_get_wtime() - start;
        return merge(s->model, move(split), s->threads);
      });
    }
  }
  if (!s->model.usable()) return;
  if (name == "split" || name == "native_edge80_core" || name == "native_edge90_core") {
    const bool primary = name == "split";
    const string result =
        primary ? "mixture_preserve" : name.substr(0, name.size() - 5) + "_calibrated";
    s->fits[result] = rb_tasks::submit([this, primary, labels = move(ids)]() mutable {
      return fit(s->model, move(labels), s->minimum, s->threads, primary ? &s->recruited : nullptr);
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
    vector<Labels *> sources;
    for (string name : {"baseline", "recruit_calibrated", "mixture_preserve", "merge_marker",
                        "native_edge80", "native_edge90", "native_power2", "native_split50",
                        "native_edge80_calibrated", "native_edge90_calibrated"}) {
      auto &v = p.at(name);
      if (int(v.size()) != model.n)
        throw runtime_error("inconsistent candidate size for " + name);
      sources.push_back(&v);
    }
    // Labels in each source are independent. Preserve the source order
    // and the first-appearance order inside each partition for heap ties.
    vector<const int32_t *> partitions(sources.size());
    rb_tasks::each(sources.size(), min<int>(s->threads, sources.size()), [&](size_t i) {
      auto &v = *sources[i];
      if (i) v = compact(move(v), model, s->minimum, true);
      partitions[i] = v.data();
    });
    selected.resize(model.n);
    Labels source(model.n);
    int count = 0;
    accepted = rb_select_sparse(model.n, partitions.size(), partitions.data(), model.lengths.data(),
                                model.marker_offsets.data(), model.marker_groups.data(),
                                s->minimum, selected.data(), source.data(), &count, s->threads);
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
