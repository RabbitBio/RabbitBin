#pragma once
// Profile-derived amino-acid seeds screen six-frame ORFs. Every reported marker
// is subsequently checked by its original HMM and curated score threshold.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <exception>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <omp.h>
#include "fasta_reader.h"
#include "../../src/impl/rb_input_pool.h"

#include "marker_seed_words.h"
namespace rb_scan {

struct Seed {
  uint32_t key;
  uint16_t profile, position;
};
static_assert(sizeof(Seed) == 8, "seed format");
struct Hit {
  int profile, frame, begin, end;
  std::string protein;
};
struct Record {
  std::string name, sequence;
  std::vector<Hit> hits;
};
struct Anchor {
  int target = -1000, profile = -1000;
};
struct ProfileState {
  std::array<Anchor, 4> anchors;
  int used = 0, last_emitted = -1, checked_diagonal = -1000000000;
  uint64_t stamp = 0;
};
struct alignas(64) ScreenState {
  std::vector<ProfileState> profiles;
  std::string reverse, translated;
  std::array<uint32_t, rb_words::chunk_size> words;
  uint64_t generation = 0;
  explicit ScreenState(size_t n) : profiles(n) {}
};

struct Stats {
  size_t candidates = 0, contigs = 0, bases = 0, index_bytes = 0;
  double wait = 0, write = 0, read = 0;
};

// A span of length k has (n-k+1)(m-k+1) possible pairs of starts. Sum over
// all nonempty spans of the ORF and profile. Under a uniform code the cost of
// specifying one such match is log2(count) bits. Both lengths are positive.
inline double ungapped_match_bits(size_t n, size_t m) {
  const double a = std::min(n, m), b = std::max(n, m);
  return std::log2(a * (a + 1) * (3 * b - a + 1) / 6);
}

template <class Consumer>
Stats scan(const char *assembly, size_t minimum, int threads,
           const std::vector<uint32_t> &model_lengths,
           const std::vector<std::vector<float>> &matrices, std::vector<Seed> seeds,
           Consumer consume, rb_tasks::InputPool *pool = nullptr) {
  const uint32_t profiles = model_lengths.size();
  std::sort(seeds.begin(), seeds.end(), [](const Seed &a, const Seed &b) {
    return std::tie(a.key, a.profile, a.position) < std::tie(b.key, b.profile, b.position);
  });
  const RbSeedIndex index(seeds);
  std::vector<Seed>().swap(seeds);
  std::array<unsigned char, 256> nt{};
  nt.fill(6);
  std::array<int, 256> aa{};
  aa.fill(-1);
  nt['T'] = nt['t'] = 0;
  nt['C'] = nt['c'] = 1;
  nt['A'] = nt['a'] = 2;
  nt['G'] = nt['g'] = 3;
  const std::string alphabet = "ACDEFGHIKLMNPQRSTVWY";
  for (int i = 0; i < 20; ++i)
    aa[(int)alphabet[i]] = i;
  const char *genetic_code = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
  std::array<unsigned char, 512> digital_code;
  digital_code.fill(20);
  for (size_t i = 0; i < 64; ++i)
    digital_code[((i >> 4) << 6) | (((i >> 2) & 3) << 3) | (i & 3)] =
        genetic_code[i] == '*' ? 21 : aa[(unsigned char)genetic_code[i]];
  const std::string decoded_alphabet = alphabet + "X";
  size_t contigs = 0, candidates = 0, bases = 0, batch_bp = 0;
  const double scan_start = omp_get_wtime();
  double wait_seconds = 0., write_seconds = 0.;
  std::vector<Record> batch;
  std::vector<ScreenState> states;
  states.reserve(threads);
  for (int t = 0; t < threads; ++t)
    states.emplace_back(profiles);
  const auto probe = rb_words::select_probe();
  auto process = [&](Record &record) {
    constexpr auto key_bits = rb_words::key_bits;
    auto &state = states[omp_get_thread_num()];
    auto &generation = state.generation;
    auto &reverse = state.reverse;
    reverse.resize(record.sequence.size());
    // Decode each nucleotide once. Both strands keep numeric bases through
    // all three frames, avoiding six repeated character-table lookups per
    // input base. Six represents every unknown/ambiguous character;
    // XOR 2 produces four on the reverse strand, also an unknown code.
    // The original DNA is no longer consumed after screening this record.
    const size_t length = record.sequence.size();
    auto *forward_bases = record.sequence.data();
    auto *reverse_bases = reverse.data();
    for (size_t i = 0; i < length; ++i) {
      const unsigned char v = nt[(unsigned char)forward_bases[i]];
      forward_bases[i] = v;
      reverse_bases[length - 1 - i] = v ^ 2;
    }
    for (int strand = 0; strand < 2; ++strand)
      for (int frame = 0; frame < 3; ++frame) {
        const auto &sequence = strand ? reverse : record.sequence;
        const size_t translated_length =
            sequence.size() > size_t(frame) ? (sequence.size() - frame) / 3 : 0;
        // Keep residues digital throughout matching and profile scoring.
        // Only the small set of emitted candidates needs ASCII conversion.
        auto &translated = state.translated;
        translated.resize(translated_length);
        for (size_t q = 0; q < translated_length; ++q) {
          const size_t pos = frame + 3 * q;
          const unsigned a = (unsigned char)sequence[pos], b = (unsigned char)sequence[pos + 1],
                         c = (unsigned char)sequence[pos + 2];
          translated[q] = digital_code[(a << 6) | (b << 3) | c];
        }
        size_t begin = 0;
        while (begin < translated.size()) {
          size_t end = translated.find(char(21), begin);
          if (end == std::string::npos)
            end = translated.size();
          if (end - begin >= 20) {
            ++generation;
            // Bounded scratch even for a very long stop-free reading frame.
            // Anchor state spans chunks; only independent lookups are batched.
            for (size_t chunk = begin; chunk + 4 < end; chunk += state.words.size()) {
              auto &words = state.words;
              const size_t count = std::min(words.size(), end - chunk - 4);
              const auto *residues =
                  reinterpret_cast<const unsigned char *>(translated.data() + chunk);
              const size_t used = probe(index.bitmap(), residues, count, words.data());
              for (size_t w = 0; w < used; ++w) {
                const size_t pos = chunk + (words[w] >> key_bits) + 4;
                const uint32_t value = index.present_value(words[w] & ((1u << key_bits) - 1));
                RbSeedIndex::Location single;
                const auto range = index.hits(value, single);
                for (uint32_t h = 0; h < range.count; ++h) {
                  const auto &s = range.data[h];
                  const int p = s.profile, t = int(pos - begin);
                  auto &ps = state.profiles[p];
                  if (ps.stamp != generation) {
                    // The first seed cannot match an earlier anchor. Install it
                    // directly, without clearing or scanning the unused slots.
                    ps.stamp = generation;
                    ps.used = 1;
                    ps.last_emitted = -1;
                    ps.checked_diagonal = -1000000000;
                    ps.anchors[0] = Anchor{t, int(s.position)};
                    continue;
                  }
                  if (t < ps.last_emitted)
                    continue;
                  bool match = false;
                  // Unused slots previously held a sentinel at target -1000;
                  // their distance can never pass the 128-residue bound.
                  // Skip them without clearing or loading four anchors per ORF.
                  for (int i = 0; i < std::min(ps.used, 4); ++i) {
                    const auto &a = ps.anchors[i];
                    const int delta = t - a.target;
                    if (delta >= 5 && delta <= 128 &&
                        std::abs(delta - (int(s.position) - a.profile)) <= 12) {
                      match = true;
                      break;
                    }
                  }
                  if (match) {
                    const int diagonal = t - int(s.position);
                    if (ps.checked_diagonal == diagonal)
                      continue;
                    ps.checked_diagonal = diagonal;
                    // The diagonal's log-odds gain must cover the match location
                    // and length. This heuristic can miss homologs. The full
                    // HMM still decides whether to accept the marker.
                    const double threshold = ungapped_match_bits(end - begin, model_lengths[p]);
                    float score = 0.f, best = 0.f;
                    const int low = std::max(0, -diagonal);
                    const int high = std::min(int(model_lengths[p]), int(end - begin) - diagonal);
                    for (int q = low; q < high; ++q) {
                      const int residue = (unsigned char)translated[begin + diagonal + q];
                      score = std::max(
                          0.f, score + (residue >= 20 ? 0.f : matrices[p][q * 20 + residue]));
                      best = std::max(best, score);
                      // Only the threshold decision is used. Once it passes,
                      // the remaining positions cannot change the result.
                      if (best >= threshold)
                        break;
                    }
                    if (best < threshold)
                      continue;
                    const int context = std::max(100, int(2 * model_lengths[p]));
                    const int left = std::max(0, t - context),
                              right = std::min(int(end - begin), t + context);
                    std::string protein(right - left, 'X');
                    for (int q = left; q < right; ++q)
                      protein[q - left] = decoded_alphabet[(unsigned char)translated[begin + q]];
                    record.hits.push_back(Hit{p, (strand ? -1 : 1) * (frame + 1), int(begin) + left,
                                              int(begin) + right, std::move(protein)});
                    ps.last_emitted = right;
                  } else {
                    const int previous = (ps.used + 3) % 4;
                    if (!ps.used || t - ps.anchors[previous].target >= 5) {
                      ps.anchors[ps.used % 4] = Anchor{t, int(s.position)};
                      ++ps.used;
                    }
                  }
                }
              }
            }
          }
          begin = end + 1;
        }
      }
  };

  // Retain each batch until its worker tasks finish. The single reader
  // publishes groups of whole records, never a partially read contig.
  constexpr size_t batch_size = 32u * 1024u * 1024u;
  constexpr size_t task_size = 64u * 1024u;
  size_t first = 0, task_bp = 0;
  std::vector<std::pair<Record *, size_t>> ranges;
  auto submit = [&] {
    if (first == batch.size())
      return;
    Record *records = batch.data() + first;
    const size_t n = batch.size() - first;
    first = batch.size();
    task_bp = 0;
    if (pool) {
      ranges.emplace_back(records, n);
      return;
    }
#pragma omp task firstprivate(records, n) shared(process)
    {
      for (size_t i = 0; i < n; ++i)
        process(records[i]);
    }
  };
  auto flush = [&] {
    submit();
    const double wait_start = omp_get_wtime();
    if (pool) {
      pool->submit(rb_tasks::InputPool::screen, ranges.size(), [&](size_t t) {
        auto [records, n] = ranges[t];
        for (size_t i = 0; i < n; ++i) process(records[i]);
      }).get();
      ranges.clear();
    } else {
#pragma omp taskwait
    }
    wait_seconds += omp_get_wtime() - wait_start;
    first = 0;
    const double write_start = omp_get_wtime();

    consume(batch);
    for (const auto &r : batch) {
      ++contigs;
      candidates += r.hits.size();
      bases += r.sequence.size();
    }
    batch.clear();
    batch_bp = 0;
    write_seconds += omp_get_wtime() - write_start;
  };
  Record record;
  auto emit = [&] {
    if (!record.name.empty() && record.sequence.size() >= minimum) {
      // The tasks keep pointers into the vector. A growth would invalidate
      // them, so finish and emit this batch first, even for very small inputs.
      if (batch.size() == batch.capacity())
        flush();
      batch_bp += record.sequence.size();
      task_bp += record.sequence.size();
      batch.push_back(std::move(record));
      if (task_bp >= task_size)
        submit();
      if (batch_bp >= batch_size)
        flush();
    }
    record = Record{};
  };
  batch.reserve(batch_size / std::max(minimum, size_t(1000)) + 1);
  auto read = [&] {
    rb_fasta_lines(assembly, [&](const char *line, size_t length) {
      if (length && line[0] == '>') {
        emit();
        size_t end = 1;
        while (end < length && line[end] != ' ' && line[end] != '\t')
          ++end;
        record.name.assign(line + 1, end - 1);
      } else
        record.sequence.append(line, length);
    });
    emit();
    flush();
  };
  std::exception_ptr error;
  if (pool) {
    read();
  } else {
#pragma omp parallel num_threads(threads)
    {
#pragma omp single
      {
        try { read(); }
        catch (...) { error = std::current_exception(); }
      }
    }
  }
  if (error)
    std::rethrow_exception(error);

  return {candidates,
          contigs,
          bases,
          index.bytes(),
          wait_seconds,
          write_seconds,
          omp_get_wtime() - scan_start - wait_seconds - write_seconds};
}
} // namespace rb_scan
