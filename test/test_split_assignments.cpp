// Check the Lloyd movement bound against an exhaustive assignment at every step.
#include "src/marker/split.cpp"
#include <stdexcept>

using namespace std;
using namespace rb_marker;

static void compare(const Profiles &x, int k, vector<float> centres) {
  auto actual = centres;
  const auto fit = lloyd(x, k, actual.data());
  vector<int> labels(x.n);
  for (int iteration = 0; iteration < max_iterations; ++iteration) {
    vector<double> sums(k * x.d);
    vector<uint64_t> mass(k);
    auto previous = labels;
    for (size_t i = 0; i < x.n; ++i) {
      double best = numeric_limits<double>::infinity();
      for (int j = 0; j < k; ++j) {
        const double distance = squared_distance(x.row(i), centres.data() + j * x.d, x.d);
        if (distance < best) {
          labels[i] = j;
          best = distance;
        }
      }
      mass[labels[i]] += x.bp[i];
      for (size_t j = 0; j < x.d; ++j) sums[labels[i] * x.d + j] += double(x.bp[i]) * x.row(i)[j];
    }
    for (size_t j = 0; j < sums.size(); ++j)
      if (mass[j / x.d]) centres[j] = float(sums[j] / mass[j / x.d]);
    if (labels == previous) break;
  }
  double inertia = 0.;
  for (size_t i = 0; i < x.n; ++i)
    inertia += double(x.bp[i]) * squared_distance(x.row(i), centres.data() + labels[i] * x.d, x.d);
  if (fit.labels != labels || actual != centres || fit.inertia != inertia)
    throw runtime_error("skipping a Lloyd update changed the result");
}

int main() {
  // The middle point is equidistant. Perturb it by one float step on each side.
  for (float t : {1.f, nextafter(1.f, 0.f), nextafter(1.f, 2.f)})
    compare({6, 2, {0, 0, 0, 0, t, 0, 2, 0, 2, 0, 5, 0}, {1, 1, 1, 1, 1, 1}},
            3, {0, 0, 2, 0, 2, 0});

  mt19937 rng(42);
  for (size_t d : {4, 8, 12, 16, 36, 92, 400}) {
    Profiles x{151, d, vector<float>(151 * d), vector<uint64_t>(151)};
    for (auto &bp : x.bp) bp = 1000 + rng() % 40000;
    for (auto &v : x.values) v = float(log1p(rng() % 37));
    Profiles cached = x;
    cached.squared.resize(x.n * x.n);
    for (size_t i = 0; i < x.n; ++i)
      for (size_t j = 0; j < x.n; ++j) {
        const auto *a = x.row(i), *b = x.row(j);
        const double split = block_square(a, b, d / 2) + block_square(a + d / 2, b + d / 2, d / 2);
        if (squared_distance(a, b, d) != split)
          throw runtime_error("paired distance changed the order of summation");
        cached.squared[i * x.n + j] = split;
      }
    for (int k = 2; k <= max_clusters; ++k) {
      mt19937 first(29), second(29);
      auto direct = kmeans(x, k, first);
      auto reused = kmeans(cached, k, second);
      if (direct != reused || silhouette(x, direct, k, first) != silhouette(cached, reused, k, second)
          || first != second)
        throw runtime_error("distance reuse changed the split or random sequence");
      vector<float> centres(x.values.begin(), x.values.begin() + k * d);
      compare(x, k, centres);
      copy_n(centres.begin(), d, centres.begin() + d);
      compare(x, k, centres);
    }
  }
}
