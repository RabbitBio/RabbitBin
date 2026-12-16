// Exercise the private centre index without adding a production inspection API.
#include "src/marker/model.cpp"
#include <random>
#include <stdexcept>

int main() {
  std::mt19937 rng(42);
  for (int samples : {1, 2, 3, 17}) {
    constexpr int count = 67;
    std::vector<double> factors(samples, .25);
    rb_marker::DepthBlocks index(count, factors);
    std::vector<std::vector<float>> rows(count, std::vector<float>(2 * samples));
    for (int i = 0; i < count; ++i) {
      std::vector<float> raw(2 * samples);
      for (auto &x : raw) x = (rng() % 13) * .25f;
      if (i % 9 == 0) std::fill(raw.begin() + samples, raw.end(), 0.f);
      rb_coverage::project(raw.data(), rows[i].data(), samples);
      if (i % 11 != 0) index.set(i, rows[i].data());
    }
    for (const auto &query : rows) {
      std::vector<int> expected, actual;
      int visits = 0;
      for (int start = 0; start < count; start += index.width) {
        index.visit<true>(query.data(), start, std::numeric_limits<float>::infinity(),
                          [&](int i, float d, float a, float u) {
          const auto sim = rb_coverage::compare(query.data(), rows[i].data(), factors);
          if (i % 11 == 0 || a != rb_coverage::distance(sim.absolute) ||
              u != rb_coverage::distance(sim.relative) || d != sim.joint_distance())
            throw std::runtime_error("centre block disagrees with scalar channel distances");
          if (d <= 1.f) expected.push_back(i);
          ++visits;
        });
        index.visit(query.data(), start, 1.f, [&](int i, float) { actual.push_back(i); });
      }
      if (visits != 60 || expected != actual)
        throw std::runtime_error("centre mask or inclusive radius changed the candidates");
    }
  }
}
