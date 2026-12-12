#pragma once
// One bounded-memory FASTA pass: whole/half k4 counts for composition and calibration.
#include <array>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
#include "fasta_reader.h"
#include "../../src/impl/rb_input_pool.h"

namespace rb_comp {
struct Record {
  std::string name, sequence;
  std::array<float, 136> whole{}, left{}, right{};
};

template <class Consumer>
void count(const char *assembly, size_t minimum, int threads, Consumer consume,
           rb_tasks::InputPool *pool = nullptr) {
  std::array<int, 256> canonical{}, indices{}, alphabet{};
  indices.fill(-1);
  alphabet.fill(-1);
  int dimension = 0;
  for (unsigned code = 0; code < 256; ++code) {
    unsigned reverse = 0, v = code;
    for (int q = 0; q < 4; ++q) {
      reverse = (reverse << 2) | (3 - (v & 3));
      v >>= 2;
    }
    canonical[code] = std::min(code, reverse);
    if (canonical[code] == int(code))
      indices[code] = dimension++;
  }
  for (unsigned code = 0; code < 256; ++code)
    indices[code] = indices[canonical[code]];
  alphabet['A'] = alphabet['a'] = 0;
  alphabet['C'] = alphabet['c'] = 1;
  alphabet['G'] = alphabet['g'] = 2;
  alphabet['T'] = alphabet['t'] = 3;
  std::vector<Record> batch;
  size_t batch_bp = 0, n = 0, half_count = 0;
  auto flush = [&] {
    auto count_one = [&](size_t i) {
      auto &r = batch[i];
      const size_t mid = r.sequence.size() / 2;
      unsigned code = 0, valid = 0;
      for (size_t p = 0; p < r.sequence.size(); ++p) {
        int base = alphabet[(unsigned char)r.sequence[p]];
        if (base < 0) {
          code = valid = 0;
          continue;
        }
        code = ((code << 2) | base) & 255;
        if (++valid < 4)
          continue;
        int d = indices[code];
        r.whole[d] += 1.f;
        if (p < mid)
          r.left[d] += 1.f;
        else if (p >= mid + 3)
          r.right[d] += 1.f;
      }
    };
    if (pool) {
      pool->each(rb_tasks::InputPool::composition, batch.size(), count_one);
    } else {
#pragma omp parallel for schedule(dynamic, 8) num_threads(threads)
      for (size_t i = 0; i < batch.size(); ++i) count_one(i);
    }
    for (auto &record : batch)
      consume(record);
    batch.clear();
    batch_bp = 0;
  };
  Record current;
  auto emit = [&] {
    if (!current.name.empty() && current.sequence.size() >= minimum) {
      batch_bp += current.sequence.size();
      batch.push_back(std::move(current));
      if (batch_bp >= 32u * 1024u * 1024u)
        flush();
    }
    current = Record{};
  };
  rb_fasta_lines(assembly, [&](const char *line, size_t length) {
    if (length && line[0] == '>') {
      emit();
      size_t end = 1;
      while (end < length && line[end] != ' ' && line[end] != '\t')
        ++end;
      current.name.assign(line + 1, end - 1);
    } else
      current.sequence.append(line, length);
  });
  emit();
  flush();
}
} // namespace rb_comp
