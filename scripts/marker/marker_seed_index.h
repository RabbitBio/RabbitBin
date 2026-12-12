#pragma once
#include <cstdint>
#include <cstddef>
#include <stdexcept>
#include <vector>

// Exact sparse index for five-residue words. A bitmap rejects absent words;
// rank within its 64-word bucket locates a compact array of payloads.
// Single hits are stored inline; only multi-hit words need a separate list.
// Unlike a Bloom filter, every lookup returns precisely the original range.
class RbSeedIndex {
  struct Bucket {
    uint64_t present = 0;
    uint32_t first = 0;
  };
  std::vector<Bucket> buckets_;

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
  template <class Seeds> explicit RbSeedIndex(const Seeds &sorted) : buckets_((space + 63) / 64) {
    uint32_t previous = space;
    for (uint32_t i = 0; i < sorted.size();) {
      const uint32_t key = sorted[i].key;
      if (key >= space || (i && key < previous))
        throw std::runtime_error("invalid seed index order");
      uint32_t end = i + 1;
      while (end < sorted.size() && sorted[end].key == key)
        ++end;
      auto &bucket = buckets_[key >> 6];
      if (!bucket.present)
        bucket.first = entries_.size();
      bucket.present |= uint64_t(1) << (key & 63);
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
  uint32_t lookup(uint32_t key) const {
    const auto &bucket = buckets_[key >> 6];
    const uint64_t bit = uint64_t(1) << (key & 63);
    if (!(bucket.present & bit))
      return 0;
    const uint32_t rank = __builtin_popcountll(bucket.present & (bit - 1));
    const uint32_t index = bucket.first + rank;
    return entries_[index];
  }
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
    return buckets_.capacity() * sizeof(Bucket) + entries_.capacity() * sizeof(uint32_t) +
           ranges_.capacity() * sizeof(Range) + locations_.capacity() * sizeof(Location);
  }
};
