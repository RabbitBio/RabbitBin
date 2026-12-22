#pragma once
#include <algorithm>

namespace rabbit_pmh {
// At a median match rate of one, rescaling has zero range. Contig and
// pooled sketches both fall back to the raw fraction with the usual cap.
inline constexpr bool can_correct(double baseline) {
  return baseline > 0. && baseline < 1.;
}

inline constexpr double clip_similarity(double score) {
  return std::clamp(score, 0., 1. - 1e-6);
}
} // namespace rabbit_pmh
