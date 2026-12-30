#include "model.h"
#include "../impl/rb_coverage.h"
#include "../phmap.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace rb_marker {
using namespace std;

namespace {
using Layout = rb_coverage::DepthLayout;

// Preserve the sample-order sum and normalize in double before rounding
// the share root. The absolute root uses the input precision.
inline void transform_profile(const float *depth, float *out, size_t samples) {
  double total = 0.;
  for (size_t j = 0; j < samples; ++j) {
    if (depth[j] < 0) throw runtime_error("invalid depth for marker model");
    total += depth[j];
  }
  if (!isfinite(total)) throw runtime_error("invalid depth for marker model");
  if (samples == 1) {
    out[0] = sqrt(*depth);
    out[1] = total > 0.;
    return;
  }
  if (!total) {
    copy_n(depth, samples, out);
    fill_n(out + samples, samples, 0.f);
    return;
  }
#pragma omp simd
  for (size_t j = 0; j < samples; ++j) {
    out[j] = sqrt(depth[j]);
    out[samples + j] = float(sqrt(double(depth[j]) / total));
  }
}
} // namespace

DepthFeatures prepare_depth(Inputs in, rb_tasks::InputPool &pool) {
  const size_t n = in.lengths.size(), samples = in.samples;
  const size_t nlong = in.names.nlong;
  // Keep the signed row limit and check dimensions before multiplying.
  if (!samples || !nlong || nlong > n || !in.large || (n > nlong && !in.small) ||
      n > INT32_MAX / 13 || samples > INT32_MAX / Layout::blocks ||
      Layout::blocks * samples > SIZE_MAX / n)
    throw runtime_error("invalid marker input dimensions");
  const size_t d = Layout::blocks * samples;
  DepthFeatures m{};
  m.d = d;
  m.names = in.names;
  m.lengths = std::move(in.lengths);
  // Workers write every element, including absent profiles. Avoid a serial
  // zero-fill of the entire matrix before first touch by the pool.
  m.x.resize(n * d, boost::container::default_init);
  pool.each(rb_tasks::InputPool::post_depth, n, [&](size_t i) {
    if (!m.lengths[i]) throw runtime_error("empty marker input row");
    const float *x = in.depth_row(i);
    float *out = m.x.data() + i * d;
    transform_profile(x, out, samples);
    // Identical raw profiles also have identical denominators and roots.
    if (samples > 1 && memcmp(x, x + samples, samples * sizeof(float)) == 0)
      copy_n(out, d / 2, out + d / 2);
    else
      transform_profile(x + samples, out + d / 2, samples);
  });
  return m;
}

vector<MarkerSet> marker_presence(const Names &names, const string &hits) {
  // Recruitment uses the same assembly-wide marker hits as refinement.
  vector<MarkerSet> markers(names.nlong + names.nsmall);
  if (hits.empty()) return markers;
  // Repeated hits in a group are one presence. Consume each name on its
  // first input row, including rows that have no initial bin.
  phmap::flat_hash_map<string, MarkerSet> by_name;
  by_name.reserve(count(hits.begin(), hits.end(), '\n'));
  istringstream lines(hits);
  string line, name;
  while (getline(lines, line)) {
    istringstream row(line);
    if (!(row >> name)) continue;
    auto &mask = by_name[name];
    for (int group; row >> group;) {
      if (group < 0 || size_t(group) >= mask.size())
        throw runtime_error("invalid marker group");
      mask.set(group);
    }
  }
  for (size_t i = 0; i < markers.size() && !by_name.empty(); ++i) {
    auto found = by_name.find(names[i]);
    if (found == by_name.end()) continue;
    markers[i] = found->second;
    by_name.erase(found);
  }
  return markers;
}
} // namespace rb_marker
