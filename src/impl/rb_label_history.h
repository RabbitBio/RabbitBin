#pragma once
#include <cstddef>
#include <limits>
#include <vector>

// Per-node histories are usually short. Store them in a single append-only
// arena instead of allocating a hash table and hash nodes for every vertex.
// Membership checks remain exact, including arbitrary-length label cycles.
class RbLabelHistory {
  static constexpr size_t absent = std::numeric_limits<size_t>::max();
  struct Entry { size_t label, next; };
  std::vector<size_t> heads_;
  std::vector<Entry> entries_;
  void append(size_t node, size_t label) {
    const size_t index = entries_.size();
    entries_.push_back({label,heads_[node]});
    heads_[node] = index;
  }
public:
  explicit RbLabelHistory(size_t nodes) : heads_(nodes,absent) {
    entries_.reserve(nodes);
  }
  // Return true precisely when the new label has previously been visited.
  bool repeated(size_t node, size_t previous, size_t next) {
    if (heads_[node] == absent) append(node,previous);
    for (size_t p = heads_[node]; p != absent; p = entries_[p].next)
      if (entries_[p].label == next) return true;
    append(node,next);
    return false;
  }
};
