#include "marker_seed_words.h"
#include <array>
#include <algorithm>
#include <cassert>
#include <random>
#include <tuple>
#include <vector>

struct Seed {
  uint32_t key;
  uint16_t profile, position;
};

// Verify all supported paths against scalar lookup, including tails, dense
// output, zero-valued keys, the last packed offset and masked invalid lanes.
static void check_probes(const RbSeedIndex &index) {
  std::vector<rb_words::Probe> probes{rb_words::scalar, rb_words::select_probe()};
#ifdef RB_WORDS_DISPATCH
  if (__builtin_cpu_supports("avx2"))
    probes.push_back(rb_words::avx2);
  if (__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("popcnt"))
    probes.push_back(rb_words::avx512);
#endif
  std::mt19937 rng(41);
  std::array<unsigned char, rb_words::chunk_size + 4> residues{};
  std::array<uint32_t, rb_words::chunk_size> actual{};
  for (size_t count = 0; count <= rb_words::chunk_size; ++count) {
    for (auto &r : residues)
      r = rng() % 20;
    if (count % 4 == 0)
      residues.fill(count % 8 == 0 ? 0 : 19);
    else if (count % 4 == 1)
      for (size_t i = 0; i < residues.size(); i += 13)
        residues[i] = i % 2 ? 20 : 255;
    std::vector<uint32_t> expected;
    for (size_t q = 0; q < count; ++q) {
      uint32_t key = 0;
      bool valid = true;
      for (size_t j = 0; j < 5; ++j) {
        valid &= residues[q + j] < 20;
        key = key * 20 + residues[q + j];
      }
      if (valid && index.lookup(key))
        expected.push_back(key | (uint32_t(q) << rb_words::key_bits));
    }
    for (auto probe : probes) {
      const size_t used = probe(index.bitmap(), residues.data(), count, actual.data());
      assert(used == expected.size());
      assert(std::equal(expected.begin(), expected.end(), actual.begin()));
    }
  }
}

static void check(std::vector<Seed> seeds) {
  std::sort(seeds.begin(), seeds.end(), [](const Seed &a, const Seed &b) {
    return std::tie(a.key, a.profile, a.position) < std::tie(b.key, b.profile, b.position);
  });
  RbSeedIndex index(seeds);
  check_probes(index);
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
  // Dense blocks reach the maximum byte offset of 224 for the last mask.
  for (uint32_t i = 0; i < 256; ++i) {
    seeds.push_back({i, 1, uint16_t(i)});
    seeds.push_back({RbSeedIndex::space - 256 + i, 2, uint16_t(i)});
  }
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
