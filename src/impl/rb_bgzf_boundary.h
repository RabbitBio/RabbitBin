#pragma once
#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <vector>
#include <unistd.h>

// Offset-based discovery permits concurrent reads of one file descriptor.
// Keep the BGZF extra-field and following-block checks unchanged.
inline uint64_t rb_find_next_bgzf_block(int fd, uint64_t from, uint64_t fsize) {
  const uint64_t SCAN = 1u << 16;
  std::vector<uint8_t> buf;
  for (uint64_t base = from; base + 18 <= fsize;) {
    uint64_t chunk = std::min<uint64_t>(SCAN, fsize - base);
    buf.resize(chunk);
    ssize_t read_count;
    do { read_count = pread(fd, buf.data(), chunk, (off_t)base); }
    while (read_count < 0 && errno == EINTR);
    const size_t got = read_count > 0 ? (size_t)read_count : 0;
    if (got < 18)
      return fsize;
    for (uint64_t i = 0; i + 18 <= got; i++) {
      if (buf[i] != 0x1f || buf[i + 1] != 0x8b || buf[i + 2] != 0x08 ||
          !(buf[i + 3] & 0x04))
        continue;
      uint16_t xlen = buf[i + 10] | (buf[i + 11] << 8);
      uint64_t exend = i + 12 + xlen;
      if (exend > got)
        continue;
      int bsize = -1;
      for (uint64_t j = i + 12; j + 4 <= exend;) {
        uint16_t slen = buf[j + 2] | (buf[j + 3] << 8);
        if (buf[j] == 'B' && buf[j + 1] == 'C' && slen == 2 && j + 6 <= exend) {
          bsize = buf[j + 4] | (buf[j + 5] << 8);
          break;
        }
        j += 4 + slen;
      }
      if (bsize <= 0)
        continue;
      uint64_t coff = base + i;
      uint64_t nextc = coff + (uint64_t)bsize + 1;
      if (nextc >= fsize)
        return coff; // last block
      if (nextc + 2 <= base + got) {
        const size_t next = (size_t)(nextc - base);
        if (buf[next] == 0x1f && buf[next + 1] == 0x8b) return coff;
        continue;
      }
      uint8_t m[2];
      ssize_t next_count;
      do { next_count = pread(fd, m, 2, (off_t)nextc); }
      while (next_count < 0 && errno == EINTR);
      if (next_count == 2 &&
          m[0] == 0x1f && m[1] == 0x8b)
        return coff;
    }
    base += chunk - 17; // overlap so a header straddling the chunk edge is seen
  }
  return fsize;
}
