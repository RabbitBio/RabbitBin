#include "../src/impl/rb_bgzf_cursor.h"
#include "../src/impl/rb_bgzf_boundary.h"
#include <cstdio>
#include <random>
#include <stdexcept>
#include <string>
#include <unistd.h>

static void require(bool ok) {
  if (!ok) throw std::runtime_error("BGZF cursor regression");
}
int main() {
  char filename[] = "/tmp/rabbitbin-bgzf-cursor-XXXXXX";
  int fd = mkstemp(filename); require(fd >= 0); close(fd);
  std::vector<uint8_t> data(3*1024*1024+13);
  std::mt19937 rng(91);
  for (auto &x : data) x = (uint8_t)rng();
  BGZF *writer = bgzf_open(filename, "w"); require(writer);
  require(bgzf_write(writer,data.data(),data.size()) == (ssize_t)data.size());
  require(bgzf_close(writer) == 0);
  FILE *raw = fopen(filename,"rb"); require(raw);
  require(fseeko(raw,0,SEEK_END)==0);
  const uint64_t bytes = ftello(raw);
  std::vector<uint64_t> boundaries;
  for (uint64_t offset=0; offset<bytes;) {
    boundaries.push_back(offset);
    uint8_t header[18];
    require(pread(fileno(raw),header,18,offset)==18);
    offset += 1u + uint32_t(header[16]) + (uint32_t(header[17])<<8);
  }
  boundaries.push_back(bytes);
  for (uint64_t offset=0;offset<bytes;offset+=977) {
    const uint64_t expected=*std::lower_bound(boundaries.begin(),boundaries.end(),offset);
    require(rb_find_next_bgzf_block(fileno(raw),offset,bytes)==expected);
  }
  require(fclose(raw)==0);
  for (size_t prefix : {0,1,3,65535,65536,262140,262143,262144,262145,1048576}) {
    BGZF *a = bgzf_open(filename,"r"), *b = bgzf_open(filename,"r");
    require(a && b);
    RbBgzfCursor cursor(a);
    require(cursor.skip(prefix));
    std::vector<uint8_t> expected(prefix);
    require(bgzf_read(b,expected.data(),prefix) == (ssize_t)prefix);
    int32_t got;
    require(cursor.read_i32(got));
    uint8_t bytes[4]; require(bgzf_read(b,bytes,4) == 4);
    uint32_t v = uint32_t(bytes[0]) | uint32_t(bytes[1])<<8 |
                 uint32_t(bytes[2])<<16 | uint32_t(bytes[3])<<24;
    require((uint32_t)got == v);
    require(cursor.restore_position());
    require(bgzf_tell(a) == bgzf_tell(b));
    uint8_t x[113],y[113];
    require(bgzf_read(a,x,113)==113 && bgzf_read(b,y,113)==113);
    require(std::memcmp(x,y,113)==0);
    require(bgzf_close(a)==0 && bgzf_close(b)==0);
  }
  BGZF *a = bgzf_open(filename,"r"); require(a);
  RbBgzfCursor cursor(a);
  require(cursor.skip(data.size()-3));
  int32_t truncated;
  require(!cursor.read_i32(truncated));
  require(bgzf_close(a)==0);
  unlink(filename);
}
