#include "src/rabbit_pmh_table.h"
#include <iostream>
#include <random>
#include <stdexcept>

int main() {
  using namespace rabbit_pmh;
  // Verify canonicalization independently, including the 16 palindromes.
  unsigned index = 0, palindromes = 0;
  for (unsigned key = 0; key < 256; ++key) {
    unsigned rc = 0;
    for (unsigned q = 0; q < 4; ++q)
      rc = (rc << 2) | (3 - ((key >> (q * 2)) & 3));
    if (canonical_key[key] != std::min(key, rc))
      throw std::runtime_error("wrong reverse complement");
    if (key <= rc && keys.at(index++) != key)
      throw std::runtime_error("canonical IDs must follow ascending key order");
    palindromes += key == rc;
  }
  if (index != 136 || palindromes != 16)
    throw std::runtime_error("wrong canonical alphabet");

  std::mt19937_64 random(937);
  for (unsigned m : {2u, 3u, 17u, 128u, 499u, 500u, 1024u, 2048u, 2049u}) {
    const uint64_t seed = m == 500 ? 42 : random();
    Table table(m, seed);
    Sketch::ProbMinHash4 reference(m, 4, seed), streaming(m, 4, seed);
    std::vector<uint8_t> bytes(m), generated(m);
    std::vector<double> arrivals(canonical * m);
    for (unsigned i = 0; i < canonical; ++i) {
      reference.reset();
      reference.addHash(keys[i], 1.);
      std::copy_n(reference.getRegisters(), m, arrivals.begin() + i * m);
    }
    // Each isolated word must produce the same unique ID in every register.
    // Also test an empty sketch after reuse, equal weights and skewed mixtures.
    for (unsigned rep = 0; rep < canonical + 130; ++rep) {
      Weights weights{};
      if (rep < canonical) weights[rep] = 1.;
      else if (rep == canonical + 1) weights.fill(1.);
      else if (rep > canonical + 1)
        for (auto &value : weights)
          if (random() % 4) value = std::ldexp(1. + random() % 5000, int(random() % 35) - 20);

      // Exhaustive minimum in original key order, independent of table pruning.
      std::vector<double> best(m, std::numeric_limits<double>::infinity());
      std::vector<uint8_t> expected(m);
      reference.reset();
      for (unsigned i = 0; i < canonical; ++i) {
        if (weights[i] == 0) continue;
        reference.addHash(keys[i], weights[i]);
        const double inv = 1. / weights[i];
        for (unsigned r = 0; r < m; ++r) {
          const double t = arrivals[i * m + r] * inv;
          if (t < best[r]) {
            best[r] = t;
            expected[r] = uint8_t(i + 1);
          }
        }
      }
      table.evaluate(weights, bytes.data());
      generate(streaming, weights, generated.data());
      if (bytes != expected || generated != expected)
        throw std::runtime_error("winner ID differs from the minimum weighted arrival");
      for (unsigned r = 0; r < m; ++r) {
        if (rep < canonical && bytes[r] != rep + 1)
          throw std::runtime_error("canonical ID depends on the register");
        if (reference.getRegisters()[r] != best[r] || streaming.getRegisters()[r] != best[r] ||
            reference.getWinners()[r] != streaming.getWinners()[r])
          throw std::runtime_error("generator changed on byte output");
      }
    }
  }
  std::cout << "All 136 PMH IDs agree across table and streaming generation\n";
}
