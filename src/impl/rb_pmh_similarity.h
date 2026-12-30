#pragma once
#include <algorithm>
#include <cstddef>

namespace rabbit_pmh {
// Subtract counts before conversion so a match at the random-pair median
// scores exactly zero. A full-width median leaves no range to rescale.
inline constexpr double corrected_similarity(std::size_t matches, std::size_t width,
                                             std::size_t baseline_matches) {
  if (baseline_matches == width) baseline_matches = 0;
  if (matches <= baseline_matches) return 0.;
  return std::min(double(matches - baseline_matches) / (width - baseline_matches),
                  1. - 1e-6);
}
} // namespace rabbit_pmh
