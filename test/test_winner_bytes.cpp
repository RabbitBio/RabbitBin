#include "src/impl/rb_winner_bytes.h"

#include <random>
#include <stdexcept>

// Compare a shuffled insertion order with an explicit sort of the original
// float scores. Include ties, partial rows, powers of two and their neighbours.
static void check_topk() {
  std::mt19937 rng(81);
  const std::vector<float> scores{0.f, 0.f, .1f, .1f, .3f, .5f, .5f, .9f};
  for (uint32_t n : {31u, 32u, 33u, 257u}) {
    for (uint32_t k : {1u, 3u, 15u, 200u}) {
      if (n < k) continue;
      rb_winners::PackedTopK top;
      if (!top.init(n, k, scores) || top.prefix[0] || top.prefix[2] != top.prefix[3])
        throw std::runtime_error("cannot encode distinct stored scores");
      std::vector<uint32_t> sizes(n);
      std::vector<std::vector<std::pair<uint32_t, float>>> ref(n);
      for (uint32_t i = 0; i < n; ++i) {
        for (uint32_t j = 0; j < n; ++j) {
          const size_t c = (i + j * i + j) % scores.size();
          if (j != i && scores[c] && i && j) ref[i].emplace_back(j, scores[c]);
        }
        auto &v = ref[i];
        std::shuffle(v.begin(), v.end(), rng);
        for (auto entry : v) {
          const auto rank = (i + entry.first * i + entry.first) % scores.size();
          top.offer(i, sizes[i], top.key(top.prefix[rank], entry.first));
        }
        std::sort(v.begin(), v.end(), [](const auto &a, const auto &b) {
          return a.second != b.second ? a.second > b.second : a.first < b.first;
        });
        if (v.size() > k) v.resize(k);
        std::sort(v.begin(), v.end());
        if (sizes[i] != v.size()) throw std::runtime_error("incorrect top-k size");
        top.sort_row(i, sizes[i]);
      }
      for (uint32_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < sizes[i]; ++j) {
          const auto entry = top.row(i)[j];
          const auto other = top.neighbour(entry);
          if (std::make_pair(other, top.similarity(entry)) != ref[i][j])
            throw std::runtime_error("incorrect top-k order");
          const auto &peer = ref[other];
          const auto reverse = std::make_pair(i, ref[i][j].second);
          if (top.reciprocal(i, entry, sizes[other]) !=
              std::binary_search(peer.begin(), peer.end(), reverse))
            throw std::runtime_error("incorrect mutual neighbour test");
        }
      }
    }
  }
  if (rb_winners::PackedTopK().init(1u << 31, 1, scores) ||
      rb_winners::PackedTopK().init(100, 4, {0.f, 1.f, .75f}))
    throw std::runtime_error("unrepresentable scores must use the wide heap");
}

int main() {
  check_topk();
  using namespace rb_winners;
  std::mt19937 rng(43);
  const size_t rows = 11;
  for (size_t width : {1, 63, 64, 65, 448, 449, 500, 512, 513, 2048}) {
    const size_t blocks = (width + 63) / 64;
    for (bool dense : {false, true}) {
      std::vector<uint16_t> input(width * rows);
      for (auto &x : input) x = uint16_t(1 + rng() % 17);
      if (!dense)
        for (size_t i = 0; i < input.size(); i += 3) input[i] = 0;
      bool complete = !dense;
      auto codes = pack_winner_bytes(input, rows, width, complete);
      if (complete != dense || codes.size() != rows * blocks)
        throw std::runtime_error("wrong winner packing");
      auto batch = dense_batch(blocks, dense);
      if (batch && (blocks != 8 || !dense))
        throw std::runtime_error("invalid batch selection");
      for (size_t i = 0; i < rows; ++i) {
        if (batch) {
          uint32_t order[] = {7, 3, 9, 1, 10, 3, 0};
          uint16_t counts[7]{};
          const auto *left = codes.data() + i * blocks;
          batch(left, codes.data(), order, 7, counts);
          for (size_t t = 0; t < 7; ++t)
            if (counts[t] != count_bytes<true>(left, codes.data() + order[t] * blocks, blocks))
              throw std::runtime_error("batched winner count changed");
        }
        for (size_t j = i; j < rows; ++j) {
          const auto *a = codes.data() + i * blocks, *b = codes.data() + j * blocks;
          uint32_t expected = dense ? uint32_t(blocks * 64 - width) : 0;
          for (size_t k = 0; k < width; ++k) {
            const auto x = input[i * width + k];
            expected += x != 0 && x == input[j * width + k];
          }
          const auto portable = dense ? count_bytes<true> : count_bytes<false>;
          if (portable(a, b, blocks) != expected || counter(dense)(a, b, blocks) != expected)
            throw std::runtime_error("byte count differs from original winners");
        }
      }
    }
  }
  std::vector<uint16_t> input(256);
  for (size_t i = 0; i < input.size(); ++i) input[i] = uint16_t(i + 1);
  bool complete;
  if (!pack_winner_bytes(input, input.size(), 1, complete).empty())
    throw std::runtime_error("byte overflow must fall back to the original winners");
}
