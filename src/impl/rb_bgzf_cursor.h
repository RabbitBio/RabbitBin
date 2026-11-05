#pragma once
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>
#include <htslib/bgzf.h>

// Bounded buffering for small, variable-length fields. Use only public BGZF
// operations, including for restoring the exact virtual offset after read-ahead.
// The final buffer is replayed once; no index or previously parsed header is used.
class RbBgzfCursor {
  BGZF *file_;
  std::vector<uint8_t> buffer_;
  size_t position_ = 0, size_ = 0;
  int64_t start_ = 0;
  bool refill() {
    start_ = bgzf_tell(file_);
    const ssize_t got = bgzf_read(file_, buffer_.data(), buffer_.size());
    position_ = 0;
    size_ = got > 0 ? (size_t)got : 0;
    return got > 0;
  }
public:
  explicit RbBgzfCursor(BGZF *file) : file_(file), buffer_(256 * 1024) {}
  bool read(void *destination, size_t count) {
    auto *out = static_cast<uint8_t *>(destination);
    while (count) {
      if (position_ == size_ && !refill()) return false;
      const size_t take = std::min(count, size_ - position_);
      std::memcpy(out, buffer_.data() + position_, take);
      out += take; position_ += take; count -= take;
    }
    return true;
  }
  bool read_i32(int32_t &value) {
    uint8_t bytes[4];
    if (!read(bytes, sizeof(bytes))) return false;
    value = (int32_t)((uint32_t)bytes[0] | ((uint32_t)bytes[1] << 8) |
                     ((uint32_t)bytes[2] << 16) | ((uint32_t)bytes[3] << 24));
    return true;
  }
  bool skip(uint64_t count) {
    while (count) {
      if (position_ == size_ && !refill()) return false;
      const size_t take = (size_t)std::min<uint64_t>(count, size_ - position_);
      position_ += take; count -= take;
    }
    return true;
  }
  bool restore_position() {
    if (position_ == size_) return true;
    if (bgzf_seek(file_, start_, SEEK_SET) < 0) return false;
    return bgzf_read(file_, buffer_.data(), position_) == (ssize_t)position_;
  }
};
