#include "model.h"
#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace rb_marker {
using namespace std;

// Retain absolute coverage in the first channel. The second channel
// represents MAPQ-supported sample proportions. Dampen the influence
// of a profile supported by very little unique coverage.
DepthFeatures prepare_depth(Inputs in, rb_tasks::InputPool &pool) {
  const size_t n = in.lengths.size(), samples = in.samples;
  const size_t nlong = in.names.nlong;
  // Keep the signed row limit and check dimensions before multiplying.
  if (!samples || !nlong || nlong > n || !in.large || (n > nlong && !in.small) ||
      n > INT32_MAX / 13 || samples > INT32_MAX / 2 || 2 * samples > SIZE_MAX / n)
    throw runtime_error("invalid marker input dimensions");
  const size_t d = 2 * samples;
  DepthFeatures m{};
  m.d = d;
  m.names = in.names;
  m.lengths = std::move(in.lengths);
  m.x.resize(n * d);
  double prior = 0.;
  for (size_t i = 0; i < nlong; ++i)
    for (size_t j = samples; j < d; ++j)
      prior += in.depth_row(i)[j];
  prior /= nlong;
  prior /= samples;
  pool.each(rb_tasks::InputPool::post_depth, n, [&](size_t i) {
    const float *row = in.depth_row(i);
    float *out = m.x.data() + i * d;
    if (!m.lengths[i]) throw runtime_error("empty marker input row");
    double total = prior;
    for (size_t j = 0; j < samples; ++j) {
      const float a = row[j], u = row[j + samples];
      if (!(a >= 0 && u >= 0) || !isfinite(a) || !isfinite(u))
        throw runtime_error("invalid depth for marker model");
      out[j] = sqrt(a);
      total += u;
    }
    if (total > 0.)
      for (size_t j = samples; j < d; ++j) out[j] = sqrt(row[j] / total);
  });
  return m;
}

ContigMarkers assign_markers(vector<Bin> &bins, const Names &names, const Labels &labels,
                             const string &hits) {
  if (hits.empty()) return {};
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
  // Keep individual hits even for assigned rows. A small component can
  // release its members for recruitment after merging.
  ContigMarkers markers;
  markers.reserve(by_name.size());
  for (size_t i = 0; i < labels.size() && !by_name.empty(); ++i) {
    auto found = by_name.find(names[i]);
    if (found == by_name.end()) continue;
    markers.emplace(i, found->second);
    if (labels[i] >= 0) bins[labels[i]].markers |= found->second;
    by_name.erase(found);
  }
  return markers;
}
} // namespace rb_marker
