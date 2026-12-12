#include "src/rabbit_pmh_table.h"
#include <iostream>
#include <random>
#include <stdexcept>

int main() {
  std::mt19937_64 random(937);
  for (unsigned m : {2u, 3u, 17u, 128u, 499u, 500u, 1024u}) {
    uint64_t seed = random();
    rabbit_pmh::Table table(m, seed);
    Sketch::ProbMinHash4 reference(m, 4, seed);
    std::vector<uint64_t> full(m);
    std::vector<uint32_t> folded(m);
    for (int rep = 0; rep < 160; ++rep) {
      rabbit_pmh::Weights w{};
      reference.reset();
      for (unsigned key = 0; key < 256; ++key) {
        unsigned rc = 0;
        for (unsigned q = 0; q < 4; ++q)
          rc = (rc << 2) | ((key >> (q * 2) & 3) ^ 3u);
        if (key > rc || rep == 0 || (rep < 32 && key != unsigned(rep)) ||
            (rep > 32 && random() % 4 == 0))
          continue;
        double value =
            rep <= 32 ? 1. : std::ldexp(double(1 + random() % 5000), int(random() % 35) - 20);
        reference.addHash(key, value);
        w[key] = value;
      }
      table.evaluate(w, folded.data(), full.data());
      for (unsigned r = 0; r < m; ++r) {
        uint64_t want = reference.getWinners()[r];
        if (full[r] != want || folded[r] != uint32_t(want ^ (want >> 32)))
          throw std::runtime_error("PMH winner identity mismatch");
      }
    }
  }
  std::cout << "PMH table matches the direct generator\n";
}
