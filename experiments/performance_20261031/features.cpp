// One bounded-memory FASTA pass: whole/half k4 counts and short search windows.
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

struct Record {
  std::string name, sequence;
  std::array<float, 136> whole{}, left{}, right{};
};

int main(int argc, char** argv) {
  if (argc != 7) {
    std::cerr << "usage: features ASSEMBLY PREFIX MIN_LENGTH HALF_MIN THREADS WINDOW_BP\n";
    return 2;
  }
  const size_t minimum = std::stoull(argv[3]), half_min = std::stoull(argv[4]);
  const int threads = std::stoi(argv[5]);
  const size_t window = std::stoull(argv[6]);
  if ((window && window < 6000) || threads < 1) throw std::runtime_error("invalid window or threads");
  const std::string prefix = argv[2];
  std::ofstream names(prefix+".nodes.tsv"), whole(prefix+".f32", std::ios::binary);
  std::ofstream halves_names(prefix+".halves.nodes.tsv"), halves(prefix+".halves.f32", std::ios::binary);
  std::ofstream screen(prefix+".screen.fa");
  if (!names || !whole || !halves_names || !halves || !screen)
    throw std::runtime_error("cannot open feature input/output");
  std::array<int,256> canonical{}, indices{}, alphabet{};
  indices.fill(-1); alphabet.fill(-1);
  int dimension = 0;
  for (unsigned code = 0; code < 256; ++code) {
    unsigned reverse = 0, v = code;
    for (int q = 0; q < 4; ++q) { reverse = (reverse<<2) | (3-(v&3)); v >>= 2; }
    canonical[code] = std::min(code, reverse);
    if (canonical[code] == int(code)) indices[code] = dimension++;
  }
  for (unsigned code = 0; code < 256; ++code) indices[code] = indices[canonical[code]];
  alphabet['A']=alphabet['a']=0; alphabet['C']=alphabet['c']=1;
  alphabet['G']=alphabet['g']=2; alphabet['T']=alphabet['t']=3;
  names << "index\tcontig\tlength_bp\n";
  halves_names << "index\tcontig\tlength_bp\tparent\thalf\n";
  std::vector<Record> batch;
  size_t batch_bp=0, n=0, half_count=0;
  auto flush = [&] {
    #pragma omp parallel for schedule(dynamic,8) num_threads(threads)
    for (size_t i=0; i<batch.size(); ++i) {
      auto& r=batch[i];
      const size_t mid=r.sequence.size()/2;
      unsigned code=0, valid=0;
      for (size_t p=0; p<r.sequence.size(); ++p) {
        int base=alphabet[(unsigned char)r.sequence[p]];
        if (base<0) { code=valid=0; continue; }
        code=((code<<2)|base)&255;
        if (++valid<4) continue;
        int d=indices[code];
        r.whole[d] += 1.f;
        if (p<mid) r.left[d] += 1.f;
        else if (p>=mid+3) r.right[d] += 1.f;
      }
    }
    for (const auto& r:batch) {
      names << n << '\t' << r.name << '\t' << r.sequence.size() << '\n';
      whole.write((const char*)r.whole.data(),sizeof(r.whole));
      const size_t mid=r.sequence.size()/2;
      if (mid>=half_min) {
        for (int h=0; h<2; ++h) {
          halves_names << half_count++ << '\t' << r.name << "/fragment" << h << '\t'
                       << (h?r.sequence.size()-mid:mid) << '\t' << r.name << '\t' << h << '\n';
          const auto& counts=h?r.right:r.left;
          halves.write((const char*)counts.data(),sizeof(counts));
        }
      }
      // 3 kb context covers ordinary marker proteins across window boundaries.
      // Confirmation later extracts the complete original stop-delimited ORF.
      for (size_t begin=0; window && begin<r.sequence.size(); begin+=window) {
        const size_t length=std::min(window+3000,r.sequence.size()-begin);
        screen << '>' << n << '_' << begin << '\n';
        screen.write(r.sequence.data()+begin,length); screen << '\n';
        if (begin+length==r.sequence.size()) break;
      }
      ++n;
    }
    batch.clear(); batch_bp=0;
  };
  Record current;
  auto emit = [&] {
    if (!current.name.empty() && current.sequence.size()>=minimum) {
      batch_bp += current.sequence.size(); batch.push_back(std::move(current));
      if (batch_bp>=32u*1024u*1024u) flush();
    }
    current=Record{};
  };
  rb_fasta_lines(argv[1],[&](const char* line,size_t length) {
    if (length && line[0]=='>') {
      emit();
      size_t end=1;
      while (end<length && line[end]!=' ' && line[end]!='\t') ++end;
      current.name.assign(line+1,end-1);
    } else current.sequence.append(line,length);
  });
  emit(); flush();
  names.flush(); whole.flush(); halves_names.flush(); halves.flush(); screen.flush();
  if (!names || !whole || !halves_names || !halves || !screen)
    throw std::runtime_error("feature I/O failed");
  std::cout << "contigs=" << n << " fragments=" << half_count << '\n';
}
