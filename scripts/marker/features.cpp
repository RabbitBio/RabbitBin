#include "composition.h"
int main(int argc, char **argv) {
  if (argc != 6) {
    std::cerr << "usage: features ASSEMBLY PREFIX MIN_LENGTH HALF_MIN THREADS\n";
    return 2;
  }
  const size_t minimum = std::stoull(argv[3]), half_min = std::stoull(argv[4]);
  const int threads = std::stoi(argv[5]);
  if (threads < 1)
    throw std::runtime_error("invalid thread count");
  const std::string prefix = argv[2];
  std::ofstream names(prefix + ".nodes.tsv"), whole(prefix + ".f32", std::ios::binary);
  std::ofstream halves_names(prefix + ".halves.nodes.tsv"),
      halves(prefix + ".halves.f32", std::ios::binary);
  if (!names || !whole || !halves_names || !halves)
    throw std::runtime_error("cannot open feature input/output");
  names << "index\tcontig\tlength_bp\n";
  halves_names << "index\tcontig\tlength_bp\tparent\thalf\n";
  size_t n = 0, half_count = 0;
  rb_comp::count(argv[1], minimum, threads, [&](const rb_comp::Record &r) {
    names << n << '\t' << r.name << '\t' << r.sequence.size() << '\n';
    whole.write((const char *)r.whole.data(), sizeof(r.whole));
    const size_t mid = r.sequence.size() / 2;
    if (mid >= half_min) {
      for (int h = 0; h < 2; ++h) {
        halves_names << half_count++ << '\t' << r.name << "/fragment" << h << '\t'
                     << (h ? r.sequence.size() - mid : mid) << '\t' << r.name << '\t' << h << '\n';
        const auto &counts = h ? r.right : r.left;
        halves.write((const char *)counts.data(), sizeof(counts));
      }
    }
    ++n;
  });
  names.flush();
  whole.flush();
  halves_names.flush();
  halves.flush();
  if (!names || !whole || !halves_names || !halves)
    throw std::runtime_error("feature I/O failed");
  std::cout << "contigs=" << n << " fragments=" << half_count << '\n';
}
