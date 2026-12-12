#pragma once
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef RB_MARKER_ZLIB
#include <memory>
#include <zlib.h>
#endif

// Bounded buffered line reader. Most wrapped FASTA lines are passed directly
// from the input buffer, without getline's per-line stream setup or a copy to
// a temporary string. The callback sees the same lines (including empty lines)
// as getline followed by removal of one trailing CR. Long/split lines use a
// temporary buffer; the final line need not end in a newline.
template <class Consumer>
void rb_fasta_lines(const char *path, Consumer consume, size_t buffer_bytes = 4u * 1024u * 1024u) {
  if (!buffer_bytes)
    throw std::runtime_error("empty FASTA read buffer");
  std::ifstream input(path, std::ios::binary);
  if (!input)
    throw std::runtime_error("cannot open FASTA input");
#ifdef RB_MARKER_ZLIB
  std::unique_ptr<gzFile_s, decltype(&gzclose)> compressed(nullptr, gzclose);
  if (input.get() == 0x1f && input.get() == 0x8b) {
    input.close();
    compressed.reset(gzopen(path, "rb"));
    if (!compressed)
      throw std::runtime_error("cannot open compressed FASTA input");
  } else {
    input.clear();
    input.seekg(0);
  }
#endif
  std::vector<char> buffer(buffer_bytes);
  std::string pending;
  auto line = [&](const char *data, size_t size) {
    if (size && data[size - 1] == '\r')
      --size;
    consume(data, size);
  };
  for (;;) {
    size_t bytes;
#ifdef RB_MARKER_ZLIB
    if (compressed) {
      int count = gzread(compressed.get(), buffer.data(), buffer.size());
      if (count < 0 || (!count && !gzeof(compressed.get())))
        throw std::runtime_error("compressed FASTA read failed");
      bytes = count;
    } else
#endif
    {
      input.read(buffer.data(), buffer.size());
      bytes = input.gcount();
    }
    if (!bytes)
      break;
    const char *cursor = buffer.data();
    const char *end = cursor + bytes;
    while (cursor < end) {
      const char *newline = static_cast<const char *>(std::memchr(cursor, '\n', end - cursor));
      if (!newline) {
        pending.append(cursor, end - cursor);
        break;
      }
      if (!pending.empty()) {
        pending.append(cursor, newline - cursor);
        line(pending.data(), pending.size());
        pending.clear();
      } else
        line(cursor, newline - cursor);
      cursor = newline + 1;
    }
  }
  if (input.bad())
    throw std::runtime_error("FASTA read failed");
  if (!pending.empty())
    line(pending.data(), pending.size());
}
