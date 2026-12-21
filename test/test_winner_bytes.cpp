#include "src/impl/rb_winner_bytes.h"

#include <random>
#include <stdexcept>

int main() {
  using namespace rb_winners;
  std::mt19937 rng(43);
  const size_t rows = 19;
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
      const auto count = counters(dense);
      for (size_t i = 0; i < rows; ++i) {
        std::vector<uint32_t> run(rows - i);
        const auto *a = codes.data() + i * blocks;
        if (count.run) count.run(a, a, blocks, rows - i, run.data());
        for (size_t j = i; j < rows; ++j) {
          const auto *b = codes.data() + j * blocks;
          uint32_t expected = dense ? uint32_t(blocks * 64 - width) : 0;
          for (size_t k = 0; k < width; ++k) {
            const auto x = input[i * width + k];
            expected += x != 0 && x == input[j * width + k];
          }
          const auto portable = dense ? count_bytes<true> : count_bytes<false>;
          if (portable(a, b, blocks) != expected || count.pair(a, b, blocks) != expected ||
              (count.run && run[j - i] != expected))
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
