#pragma once
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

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
  std::vector<char> buffer(buffer_bytes);
  std::string pending;
  auto line = [&](const char *data, size_t size) {
    if (size && data[size - 1] == '\r')
      --size;
    consume(data, size);
  };
  while (input) {
    input.read(buffer.data(), buffer.size());
    const char *cursor = buffer.data();
    const char *end = cursor + input.gcount();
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
