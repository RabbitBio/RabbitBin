// Profile-derived amino-acid seeds screen six-frame ORFs. Every reported marker
// is subsequently checked by its original HMM and curated score threshold.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <omp.h>
#include "fasta_reader.h"
#include "marker_seed_index.h"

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
struct WordHit {
  size_t position;
  uint32_t value;
};
struct ScreenState {
  std::vector<ProfileState> profiles;
  std::vector<WordHit> words;
  std::array<uint32_t, 1024> keys{};
  uint64_t generation = 0;
  explicit ScreenState(size_t n) : profiles(n) { words.reserve(keys.size()); }
};

int main(int argc, char **argv) {
  if (argc != 7 && !(argc == 8 && std::string(argv[7]) == "--stream")) {
    std::cerr << "usage: marker_seed ASSEMBLY SEEDS OUTPUT_PREFIX MIN_LENGTH THREADS MIN_HITS "
                 "[--stream]\n";
    return 2;
  }
  const int threads = std::stoi(argv[5]), min_hits = std::stoi(argv[6]);
  const bool stream = argc == 8;
  const size_t minimum = std::stoull(argv[4]);
  if (threads < 1 || min_hits != 2)
    throw std::runtime_error("invalid screen configuration");
  std::ifstream seed_file(argv[2], std::ios::binary);
  char magic[8];
  seed_file.read(magic, 8);
  if (std::string(magic, 8) != "RBSEED02")
    throw std::runtime_error("unsupported seed version");
  uint32_t profiles = 0, nseeds = 0;
  seed_file.read((char *)&profiles, 4);
  seed_file.read((char *)&nseeds, 4);
  if (!seed_file || !profiles || profiles > 1024 || nseeds > 10000000)
    throw std::runtime_error("invalid seed file");
  std::vector<uint32_t> model_lengths(profiles);
  seed_file.read((char *)model_lengths.data(), 4 * profiles);
  std::vector<float> gates(profiles);
  seed_file.read((char *)gates.data(), 4 * profiles);
  std::vector<std::vector<float>> matrices(profiles);
  for (uint32_t p = 0; p < profiles; ++p) {
    if (!model_lengths[p] || model_lengths[p] > 10000)
      throw std::runtime_error("invalid model length");
    matrices[p].resize(model_lengths[p] * 20);
    seed_file.read((char *)matrices[p].data(), matrices[p].size() * 4);
  }
  std::vector<Seed> seeds(nseeds);
  seed_file.read((char *)seeds.data(), 8 * nseeds);
  if (!seed_file)
    throw std::runtime_error("truncated seeds");
  constexpr uint32_t space = 3200000;
  for (const auto &s : seeds) {
    if (s.key >= space || s.profile >= profiles)
      throw std::runtime_error("bad seed");
  }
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
  const std::string prefix = argv[3];
  std::vector<std::ofstream> output(stream ? 0 : profiles);
  for (uint32_t p = 0; !stream && p < profiles; ++p) {
    output[p].open(prefix + "." + std::to_string(p) + ".faa");
    if (!output[p])
      throw std::runtime_error("cannot open marker candidates");
  }
  std::ofstream metadata(prefix + ".names.tsv");
  if (!metadata)
    throw std::runtime_error("cannot open marker metadata");
  size_t contigs = 0, candidates = 0, bases = 0, batch_bp = 0;
  const double scan_start = omp_get_wtime();
  double compute_seconds = 0., write_seconds = 0.;
  if (stream)
    std::cout.write("RBHITS01", 8);
  std::vector<Record> batch;
  std::vector<ScreenState> states;
  for (int t = 0; t < threads; ++t)
    states.emplace_back(profiles);
  auto flush = [&] {
    const double compute_start = omp_get_wtime();
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (size_t r = 0; r < batch.size(); ++r) {
      auto &record = batch[r];
      auto &state = states[omp_get_thread_num()];
      auto &generation = state.generation;
      std::string reverse(record.sequence.size(), char(4));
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
          std::string translated(translated_length, char(20));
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
              for (size_t chunk = begin; chunk + 4 < end; chunk += state.keys.size()) {
                auto &words = state.words;
                words.clear();
                const size_t count = std::min(state.keys.size(), end - chunk - 4);
                auto &keys = state.keys;
                const auto *residues =
                    reinterpret_cast<const unsigned char *>(translated.data() + chunk);
                // Independent integer expressions expose parallel work to any
                // optimizing compiler, with no platform-specific vector kernel.
                for (size_t q = 0; q < count; ++q) {
                  const uint32_t a = residues[q], b = residues[q + 1], c = residues[q + 2],
                                 d = residues[q + 3], e = residues[q + 4];
                  keys[q] = (a >= 20 || b >= 20 || c >= 20 || d >= 20 || e >= 20)
                                ? space
                                : a * 160000 + b * 8000 + c * 400 + d * 20 + e;
                }
                for (size_t q = 0; q < count; ++q) {
                  if (keys[q] == space)
                    continue;
                  const auto value = index.lookup(keys[q]);
                  if (value)
                    words.push_back({chunk + q + 4, value});
                }
                // Separate the independent dictionary probes from the stateful
                // anchor updates; hits retain their exact original order.
                for (const auto &hit : words) {
                  const size_t pos = hit.position;
                  RbSeedIndex::Location single;
                  const auto range = index.hits(hit.value, single);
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
                      // Cheap ungapped profile score on the seed diagonal. This
                      // screen can miss homologs; the downstream HMM remains the
                      // authority for accepting a marker. No CAMI labels enter it.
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
                        if (best >= gates[p])
                          break;
                      }
                      if (best < gates[p])
                        continue;
                      const int context = std::max(100, int(2 * model_lengths[p]));
                      const int left = std::max(0, t - context),
                                right = std::min(int(end - begin), t + context);
                      std::string protein(right - left, 'X');
                      for (int q = left; q < right; ++q)
                        protein[q - left] = decoded_alphabet[(unsigned char)translated[begin + q]];
                      record.hits.push_back(Hit{p, (strand ? -1 : 1) * (frame + 1),
                                                int(begin) + left, int(begin) + right,
                                                std::move(protein)});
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
    }
    compute_seconds += omp_get_wtime() - compute_start;
    const double write_start = omp_get_wtime();
    std::string payload;
    for (const auto &record : batch) {
      metadata << contigs << '\t' << record.name << '\n';
      for (const auto &hit : record.hits) {
        if (!stream)
          output[hit.profile] << '>' << contigs << '_' << hit.frame << '_' << hit.begin << '_'
                              << hit.end << '\n'
                              << hit.protein << '\n';
        if (stream) {
          payload += '>';
          payload += std::to_string(hit.profile);
          payload += ':';
          payload += std::to_string(contigs);
          payload += '_' + std::to_string(hit.frame);
          payload += '_' + std::to_string(hit.begin);
          payload += '_' + std::to_string(hit.end);
          payload += '\n';
          payload += hit.protein;
          payload += '\n';
        }
        ++candidates;
      }
      ++contigs;
      bases += record.sequence.size();
    }
    if (stream && !payload.empty()) {
      const uint64_t length = payload.size();
      std::cout.write(reinterpret_cast<const char *>(&length), sizeof(length));
      std::cout.write(payload.data(), payload.size());
      std::cout.flush();
      if (!std::cout)
        throw std::runtime_error("candidate stream failed");
    }
    batch.clear();
    batch_bp = 0;
    write_seconds += omp_get_wtime() - write_start;
  };
  Record record;
  auto emit = [&] {
    if (!record.name.empty() && record.sequence.size() >= minimum) {
      batch_bp += record.sequence.size();
      batch.push_back(std::move(record));
      if (batch_bp >= 32u * 1024u * 1024u)
        flush();
    }
    record = Record{};
  };
  rb_fasta_lines(argv[1], [&](const char *line, size_t length) {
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
  metadata.flush();
  for (auto &file : output) {
    file.flush();
    if (!file)
      throw std::runtime_error("candidate output failed");
  }
  if (!metadata)
    throw std::runtime_error("marker I/O failed");
  if (stream) {
    const uint64_t end = 0;
    std::cout.write(reinterpret_cast<const char *>(&end), sizeof(end));
  }
  std::cout << "{\"contigs\":" << contigs << ",\"bases\":" << bases
            << ",\"candidate_regions\":" << candidates << ",\"seed_index_bytes\":" << index.bytes()
            << ",\"screen_compute_s\":" << compute_seconds
            << ",\"screen_write_s\":" << write_seconds << ",\"screen_read_s\":"
            << omp_get_wtime() - scan_start - compute_seconds - write_seconds << "}\n";
}
