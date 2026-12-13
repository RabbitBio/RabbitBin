#include "marker_scan.h"
using namespace rb_scan;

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
  std::string version(8, '\0');
  seed_file.read(version.data(), version.size());
  if (version != "RBSEED03" && version != "RBSEED02")
    throw std::runtime_error("unsupported seed version");
  uint32_t profiles = 0, nseeds = 0;
  seed_file.read((char *)&profiles, 4);
  seed_file.read((char *)&nseeds, 4);
  if (!seed_file || !profiles || profiles > 1024 || nseeds > 10000000)
    throw std::runtime_error("invalid seed file");
  std::vector<uint32_t> model_lengths(profiles);
  seed_file.read((char *)model_lengths.data(), 4 * profiles);
  // Legacy --seeds files store an obsolete fixed threshold per profile.
  if (version == "RBSEED02")
    seed_file.ignore(4 * profiles);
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
  for (const auto &s : seeds) {
    if (s.key >= RbSeedIndex::space || s.profile >= profiles)
      throw std::runtime_error("bad seed");
  }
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
  size_t contigs = 0;
  if (stream)
    std::cout.write("RBHITS01", 8);

  auto emit = [&](const std::vector<Record> &batch) {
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
      }
      ++contigs;
    }
    if (stream && !payload.empty()) {
      const uint64_t length = payload.size();
      std::cout.write(reinterpret_cast<const char *>(&length), sizeof(length));
      std::cout.write(payload.data(), payload.size());
      std::cout.flush();
      if (!std::cout)
        throw std::runtime_error("candidate stream failed");
    }
  };
  const auto stats =
      scan(argv[1], minimum, threads, model_lengths, matrices, std::move(seeds), emit);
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
  std::cout << "{\"contigs\":" << contigs << ",\"bases\":" << stats.bases
            << ",\"candidate_regions\":" << stats.candidates
            << ",\"seed_index_bytes\":" << stats.index_bytes << ",\"screen_wait_s\":" << stats.wait
            << ",\"screen_write_s\":" << stats.write
            << ",\"screen_read_and_submit_s\":" << stats.read << "}\n";
}
