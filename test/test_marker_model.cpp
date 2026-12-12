// Small numerical regression checks independent of the CAMI datasets.
#include "src/marker/model.h"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace rb_marker;

static Model example() {
  Model m{};
  m.d = 34;
  m.n = 10;
  m.x.resize(m.n * m.d);
  m.noise.assign(m.d, .01f);
  m.lengths.assign(m.n, 50000);
  m.weights.assign(m.n, 20.f);
  m.hard_weights.assign(m.n, 20.);
  m.measurements.assign(m.n, .05);
  m.markers.assign(m.n * 120, 0);
  for (int i = 0; i < m.n; ++i) {
    m.names.push_back("row" + std::to_string(i));
    m.parents.push_back(i);
    for (int j = 0; j < m.d; ++j)
      m.x[i * m.d + j] = (i % 2) * 3.f;
    for (int h = 0; h < 2; ++h)
      for (int j = 0; j < m.d; ++j)
        m.halves.push_back(m.x[i * m.d + j]);
  }
  return m;
}

int main() {
  Model m = example();
  Labels cores{0, 1, 0, 1, 0, 1, 0, 1, -1, -1};
  Labels expected{0, 1, 0, 1, 0, 1, 0, 1, 0, 1};
  Labels rejected(m.n, -1);
  if (compact(cores, m, 200000) != cores || compact(cores, m, 200001) != rejected)
    throw std::runtime_error("inclusive size threshold failed");
  if (compact(cores, m, 200000, true) != cores)
    throw std::runtime_error("candidate IDs changed");
  for (int threads : {1, 3}) {
    Labels extra;
    if (fit(m, cores, 200000, threads, &extra) != expected || extra != expected ||
        fit(m, cores, 200000, threads, nullptr) != expected)
      throw std::runtime_error("recruitment mismatch");
    if (fit(m, rejected, 200000, threads, &extra) != rejected || extra != rejected)
      throw std::runtime_error("empty model gained assignments");
  }
  Labels split{0, 1, 0, 1, 2, 1, 2, 1, -1, -1};
  if (merge(m, split, 2) != cores)
    throw std::runtime_error("compatible fragments were not merged");
  load_hits(m, "row0\t10\t11\nrow4\t10\nignored\t7\n");
  if (merge(m, split, 2) != split)
    throw std::runtime_error("shared marker did not veto merge");
  std::vector<double> values{4, 1, 2, 3};
  if (std::abs(quantile(values, .95) - 3.85) > 1e-10)
    throw std::runtime_error("fragment calibration quantile changed");
  std::cout << "Native marker model checks passed\n";
}
