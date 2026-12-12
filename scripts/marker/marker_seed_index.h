#pragma once
#include <cstdint>
#include <cstddef>
#include <stdexcept>
#include <vector>

// Look up five-residue keys in two steps. The hot negative probe touches
// just the 400 KB bitmap. For a hit, rank within one 32-bit mask plus a
// byte-sized block offset selects the payload. In a 256-key block the last
// offset is at most 224, even when every possible key occurs.
class RbSeedIndex {
  std::vector<uint32_t> masks_, bases_;
  std::vector<uint8_t> offsets_;

public:
  struct Location {
    uint16_t profile, position;
  };
  struct Hits {
    const Location *data;
    uint32_t count;
  };

private:
  struct Range {
    uint32_t begin, count;
  };
  std::vector<uint32_t> entries_;
  std::vector<Range> ranges_;
  std::vector<Location> locations_;

public:
  static constexpr uint32_t space = 3200000;
  template <class Seeds>
  explicit RbSeedIndex(const Seeds &sorted)
      : masks_((space + 31) / 32), bases_((space + 255) / 256), offsets_(masks_.size()) {
    uint32_t previous = space;
    for (uint32_t i = 0; i < sorted.size();) {
      const uint32_t key = sorted[i].key;
      if (key >= space || (i && key < previous))
        throw std::runtime_error("invalid seed index order");
      uint32_t end = i + 1;
      while (end < sorted.size() && sorted[end].key == key)
        ++end;
      uint32_t &mask = masks_[key >> 5];
      if (previous == space || (key >> 8) != (previous >> 8))
        bases_[key >> 8] = entries_.size();
      if (!mask)
        offsets_[key >> 5] = uint8_t(entries_.size() - bases_[key >> 8]);
      mask |= uint32_t(1) << (key & 31);
      if (end - i == 1) {
        if (sorted[i].profile >= 32767)
          throw std::runtime_error("seed profile out of range");
        entries_.push_back(((uint32_t(sorted[i].profile) << 16) | sorted[i].position) + 1);
      } else {
        entries_.push_back(0x80000000u | uint32_t(ranges_.size()));
        ranges_.push_back({uint32_t(locations_.size()), end - i});
        for (uint32_t j = i; j < end; ++j)
          locations_.push_back({sorted[j].profile, sorted[j].position});
      }
      previous = key;
      i = end;
    }
    entries_.shrink_to_fit();
    ranges_.shrink_to_fit();
    locations_.shrink_to_fit();
  }
  bool contains(uint32_t key) const { return (masks_[key >> 5] >> (key & 31)) & 1; }
  const uint32_t *bitmap() const { return masks_.data(); }
  uint32_t present_value(uint32_t key) const {
    const uint32_t lower = (uint32_t(1) << (key & 31)) - 1;
    const uint32_t rank = __builtin_popcount(masks_[key >> 5] & lower);
    return entries_[bases_[key >> 8] + offsets_[key >> 5] + rank];
  }
  uint32_t lookup(uint32_t key) const { return contains(key) ? present_value(key) : 0; }
  Hits hits(uint32_t value, Location &single) const {
    // Precondition: a nonzero value returned by lookup().
    if (value & 0x80000000u) {
      const auto &range = ranges_[value & 0x7fffffffu];
      return {locations_.data() + range.begin, range.count};
    }
    --value;
    single = Location{uint16_t(value >> 16), uint16_t(value)};
    return {&single, 1};
  }
  std::size_t bytes() const {
    return (masks_.capacity() + bases_.capacity()) * sizeof(uint32_t) + offsets_.capacity() +
           entries_.capacity() * sizeof(uint32_t) + ranges_.capacity() * sizeof(Range) +
           locations_.capacity() * sizeof(Location);
  }
};
