#include "marker_seed_index.h"
#include <algorithm>
#include <cassert>
#include <random>
#include <tuple>
#include <vector>

struct Seed {
  uint32_t key;
  uint16_t profile, position;
};

static void check(std::vector<Seed> seeds) {
  std::sort(seeds.begin(), seeds.end(), [](const Seed &a, const Seed &b) {
    return std::tie(a.key, a.profile, a.position) < std::tie(b.key, b.profile, b.position);
  });
  RbSeedIndex index(seeds);
  size_t cursor = 0;
  // Exhaustive comparison to the sorted posting lists, including every
  // absent word and every bitmap-bucket boundary in the full key space.
  for (uint32_t key = 0; key < RbSeedIndex::space; ++key) {
    const size_t begin = cursor;
    while (cursor < seeds.size() && seeds[cursor].key == key)
      ++cursor;
    const uint32_t value = index.lookup(key);
    assert(bool(value) == (cursor != begin));
    if (!value)
      continue;
    RbSeedIndex::Location single;
    const auto hits = index.hits(value, single);
    assert(hits.count == cursor - begin);
    for (size_t i = 0; i < hits.count; ++i) {
      assert(hits.data[i].profile == seeds[begin + i].profile);
      assert(hits.data[i].position == seeds[begin + i].position);
    }
  }
}

int main() {
  check({});
  std::vector<Seed> seeds{
      {0, 0, 0}, {63, 1023, 65535}, {64, 0, 65535}, {65, 1023, 0}, {RbSeedIndex::space - 1, 0, 0}};
  std::mt19937 random(1729);
  for (int i = 0; i < 180000; ++i)
    seeds.push_back(
        {uint32_t(random() % RbSeedIndex::space), uint16_t(random() % 1024), uint16_t(random())});
  for (int i = 0; i < 10000; ++i)
    seeds.push_back({64, uint16_t(i % 1024), uint16_t(i)});
  check(std::move(seeds));
  for (const auto &bad :
       std::vector<std::vector<Seed>>{{{64, 0, 0}, {63, 0, 0}}, {{RbSeedIndex::space, 0, 0}}}) {
    bool rejected = false;
    try {
      RbSeedIndex index(bad);
    } catch (const std::runtime_error &) {
      rejected = true;
    }
    assert(rejected);
  }
}
