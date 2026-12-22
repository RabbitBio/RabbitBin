#include "src/impl/rb_winner_bytes.h"

#include <random>
#include <stdexcept>
#include <vector>

int main() {
  using namespace rb_winners;
  std::mt19937 rng(43);
  constexpr size_t rows = 9;
  // Cross SIMD tails, the table limit and the 255-block accumulator limit.
  for (size_t width : {1, 2, 63, 64, 65, 448, 449, 500, 512, 513, 2048, 2049, 16320, 16321, 32769}) {
    const size_t blocks = blocks_per_row(width);
    for (bool dense : {false, true}) {
      std::vector<WinnerBlock> codes(rows * blocks);
      for (size_t i = 0; i < rows; ++i)
        for (size_t k = 0; k < width; ++k) {
          const bool empty = !dense && (i == 0 || (i + k) % 3 == 0);
          codes[i * blocks + k / 64].code[k % 64] = empty ? 0 : uint8_t(1 + rng() % 136);
        }
      const auto count = counter(dense);
      const auto portable = dense ? count_bytes<true> : count_bytes<false>;
      const auto padding = dense ? blocks * 64 - width : 0;
      for (size_t i = 0; i < rows; ++i) {
        const auto *a = codes.data() + i * blocks;
        for (size_t j = i; j < rows; ++j) {
          const auto *b = codes.data() + j * blocks;
          size_t expected = 0;
          for (size_t k = 0; k < width; ++k) {
            const auto x = a[k / 64].code[k % 64];
            expected += x != 0 && x == b[k / 64].code[k % 64];
          }
          if (portable(a, b, blocks) != expected + padding ||
              count(a, b, blocks) != expected + padding)
            throw std::runtime_error("PMH count disagrees with nonempty byte equality");
        }
      }
    }
  }
}
