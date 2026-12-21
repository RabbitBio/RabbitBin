#pragma once

#include "rb_coverage.h"
#include <array>
#include <cstdint>
#include <cstring>
#include <limits>
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512F__)
#include <immintrin.h>
#endif

namespace rb_coverage {

// Only screening positions change. All emitted pairs and near-cutoff
// rechecks refer to the original contig IDs.
struct RankOrder {
  std::vector<uint32_t> ids;
  size_t shared = 0;

  size_t operator[](size_t i) const { return ids.empty() ? i : ids[i]; }

  // In the upper triangle, a column in this prefix has only rows with
  // identical channel ranks to its left. One dot then equals their mean.
  size_t channels(size_t stop) const { return stop <= shared ? 1 : 2; }
};

// Both batched screens return 4 x 16 decisions in row-major order.
// Pairs in the rounding interval use both original double dot products.
struct RankMask {
  uint64_t pass, check;

  template<class Emit>
  void visit(const float *rows, size_t samples, size_t first, size_t end,
             size_t base, size_t stop, Emit &emit, const RankOrder &order) const {
    for (auto bits = pass; bits; bits &= bits - 1) {
      const int bit = __builtin_ctzll(bits);
      const size_t r = first + bit / 16, c = base + bit % 16;
      if (r >= end || c <= r || c >= stop) continue;
      const size_t x = order[r], y = order[c];
      if (((check >> bit) & 1) &&
          mean_rank_similarity(rows + x * 2 * samples, rows + y * 2 * samples, samples) < cutoff)
        continue;
      emit(x, y);
    }
  }
};

// Concatenate the two unit-rank vectors only after ranking each channel.
// Their dot product is twice the mean correlation.
class RankTile {
  static constexpr size_t width = 16;
  using Column = std::array<float, width>;
  using Screen = RankMask (*)(const float *, const float *, const float *, const float *,
                               const Column *, size_t, float, float);
  std::vector<Column> columns;
  const RankOrder &order;
  size_t samples, start_col, stop;

  static RankMask screen(const float *a, const float *b, const float *c, const float *d,
                         const Column *block, size_t samples, float low, float high) {
    Column sums[4]{};
    for (size_t k = 0; k < samples; ++k) {
#pragma omp simd
      for (size_t j = 0; j < width; ++j) {
        const float y = block[k][j];
        sums[0][j] += a[k] * y;
        sums[1][j] += b[k] * y;
        sums[2][j] += c[k] * y;
        sums[3][j] += d[k] * y;
      }
    }
    uint64_t pass = 0, sure = 0;
    for (int r = 0; r < 4; ++r) {
      uint32_t mask = 0, certain = 0;
#pragma omp simd reduction(| : mask, certain)
      for (size_t j = 0; j < width; ++j) {
        mask |= uint32_t(sums[r][j] >= low) << j;
        certain |= uint32_t(sums[r][j] >= high) << j;
      }
      pass |= uint64_t(mask) << (16 * r);
      sure |= uint64_t(certain) << (16 * r);
    }
    return {pass, pass ^ sure};
  }

#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512F__)
#ifdef RB_GRAPH_DISPATCH
  __attribute__((target("avx512f")))
#endif
  static RankMask screen512(const float *a, const float *b, const float *c, const float *d,
                            const Column *block, size_t samples, float low, float high) {
    __m512 sums[4]{};
    for (size_t k = 0; k < samples; ++k) {
      const auto y = _mm512_loadu_ps(block[k].data());
      const float x[4] = {a[k], b[k], c[k], d[k]};
      for (int r = 0; r < 4; ++r)
        sums[r] = _mm512_fmadd_ps(_mm512_set1_ps(x[r]), y, sums[r]);
    }
    uint64_t pass = 0, sure = 0;
    for (int r = 0; r < 4; ++r) {
      pass |= uint64_t(_mm512_cmp_ps_mask(sums[r], _mm512_set1_ps(low), _CMP_GE_OQ)) << (16 * r);
      sure |= uint64_t(_mm512_cmp_ps_mask(sums[r], _mm512_set1_ps(high), _CMP_GE_OQ)) << (16 * r);
    }
    return {pass, pass ^ sure};
  }
#endif

  static Screen kernel() {
#ifdef RB_GRAPH_DISPATCH
    if (__builtin_cpu_supports("avx512f")) return screen512;
#elif defined(__AVX512F__)
    return screen512;
#endif
    return screen;
  }

public:
  RankTile(const float *rows, size_t m, size_t left, size_t right, const RankOrder &layout)
      : order(layout), samples(m), start_col(left), stop(right) {
    const size_t d = order.channels(stop) * samples;
    columns.resize(((right - left + width - 1) / width) * d);
    for (size_t j = left; j < right; ++j) {
      const float *rank = rows + order[j] * 2 * samples;
      const size_t col = j - left;
      auto *block = columns.data() + (col / width) * d;
      for (size_t k = 0; k < d; ++k) block[k][col % width] = rank[k];
    }
  }

  template <class Emit>
  void visit(const float *rows, size_t first, size_t end, Emit emit) const {
    const auto test = kernel();
    const size_t channels = order.channels(stop);
    const size_t d = channels * samples;
    // Allow for float accumulation, clamping each dot and rounding both limits.
    const double e = d * double(std::numeric_limits<float>::epsilon());
    const double guard = e < .5 ? 4 * e : std::numeric_limits<double>::infinity();
    const float low = float(channels * cutoff - guard), high = float(channels * cutoff + guard);
    for (size_t i = first; i < end; i += 4) {
      const size_t n = std::min<size_t>(4, end - i);
      const auto rank = [&](size_t r) { return rows + order[i + std::min(r, n - 1)] * 2 * samples; };
      const size_t start_block = (std::max(i + 1, start_col) - start_col) / width;
      size_t base = start_col + start_block * width;
      for (size_t k = start_block * d; k < columns.size(); k += d, base += width) {
        const auto mask = test(rank(0), rank(1), rank(2), rank(3), columns.data() + k, d, low, high);
        mask.visit(rows, samples, i, end, base, stop, emit, order);
      }
    }
  }
};

// Adjacent groups of four signed bytes form one dot-product operand.
// The normalised floats remain authoritative for the graph weights and
// for screening when roundoff could change a threshold decision.
class PackedRanks {
  size_t samples, words;
  std::vector<int32_t> codes;
  std::vector<float> scale;
  RankOrder order;

#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512VNNI__)
  template <size_t channels>
#ifdef RB_GRAPH_DISPATCH
  __attribute__((target("avx512f,avx512vnni")))
#endif
  void screen(size_t first, size_t stop, const int32_t *tile, const float *inv,
              size_t begin, size_t end, RankMask *masks) const {
    // Bias once per query row. Centred right ranks sum to zero, so the
    // extra 128 cancels in every unsigned-by-signed VNNI dot product.
    int32_t biased[4 * channels * 32];
    float sx[4 * channels];
    for (size_t r = 0; r < 4; ++r) {
      const size_t id = order[std::min(first + r, stop - 1)];
      for (size_t c = 0; c < channels; ++c) {
        sx[r * channels + c] = scale[2 * id + c];
        const auto *x = codes.data() + (2 * id + c) * words;
        for (size_t k = 0; k < words; ++k)
          biased[(r * channels + c) * words + k] = x[k] ^ 0x80808080u;
      }
    }
    // Two adjacent panels share each broadcast of the four query rows.
    for (size_t col = begin; col < end; col += 2) {
      __m512 sums[2][4]{};
      for (size_t channel = 0; channel < channels; ++channel) {
        const size_t block = channels * col + channel;
        const auto *y = tile + block * 16 * words;
        __m512i dot[2][4]{};
        for (size_t k = 0; k < words; ++k) {
          const __m512i left = _mm512_loadu_si512(y + 16 * k);
          const __m512i right = _mm512_loadu_si512(y + 16 * (channels * words + k));
          for (int r = 0; r < 4; ++r) {
            const auto a = _mm512_set1_epi32(biased[(channels * r + channel) * words + k]);
            dot[0][r] = _mm512_dpbusd_epi32(dot[0][r], a, left);
            dot[1][r] = _mm512_dpbusd_epi32(dot[1][r], a, right);
          }
        }
        // Ties can give the two channels different norms.
        for (size_t b = 0; b < 2; ++b) {
          const auto right = _mm512_loadu_ps(inv + (block + b * channels) * 16);
          for (int r = 0; r < 4; ++r) {
            const auto norm = _mm512_mul_ps(_mm512_set1_ps(sx[channels * r + channel]), right);
            sums[b][r] = _mm512_fmadd_ps(_mm512_cvtepi32_ps(dot[b][r]), norm, sums[b][r]);
          }
        }
      }
      // Each integer dot is exact (128*127^2 < 2^24). Recheck a band
      // covering the scale factors, products, addition and float rank rounding.
      constexpr double margin = 16 * std::numeric_limits<float>::epsilon();
      const auto lower = _mm512_set1_ps(float(channels * cutoff - margin));
      const auto upper = _mm512_set1_ps(float(channels * cutoff + margin));
      for (size_t b = 0; b < 2; ++b) {
        uint64_t pass = 0, sure = 0;
        for (int r = 0; r < 4; ++r) {
          pass |= uint64_t(_mm512_cmp_ps_mask(sums[b][r], lower, _CMP_GE_OQ)) << (16 * r);
          sure |= uint64_t(_mm512_cmp_ps_mask(sums[b][r], upper, _CMP_GE_OQ)) << (16 * r);
        }
        masks[col + b] = {pass, pass ^ sure};
      }
    }
  }
#endif

public:
  PackedRanks(size_t n, size_t m) : samples(m), words((m + 3) / 4) {
    if (uses_ranks(m)) order.ids.reserve(n);
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512VNNI__)
    if (!uses_ranks(m) || m > 128 || !n) return;
#ifdef RB_GRAPH_DISPATCH
    if (!__builtin_cpu_supports("avx512f") || !__builtin_cpu_supports("avx512vnni")) return;
#endif
    codes.resize(2 * n * words);
    scale.resize(2 * n);
#endif
  }

  void project_row(size_t i, const float *all, const float *mapq, float *out) {
    const float *source[2] = {all, mapq};
    int8_t rank[128];
    for (size_t c = 0; c < 2; ++c) {
      const double inv = project_ranks(source[c], out + c * samples, samples,
                                       codes.empty() ? nullptr : rank);
      if (codes.empty()) continue;
      scale[2 * i + c] = float(.5 * inv);
      std::memcpy(codes.data() + (2 * i + c) * words, rank, samples);
    }
  }

  // Build a logical permutation once. Neither the packed nor the original
  // rank matrix has to be copied, and isolated contigs remain in the graph.
  size_t group_rows(const float *rows, size_t n) {
    if (!uses_ranks(samples)) return n;
    auto &ids = order.ids;
    ids.clear();
    std::vector<uint32_t> distinct;
    for (size_t i = 0; i < n; ++i) {
      const float *a = rows + 2 * i * samples, *u = a + samples;
      // A nonconstant centred rank vector has a positive entry.
      // A constant channel bounds the two-channel mean by 1/2.
      if (cutoff > .5 && (!observed(a, samples) || !observed(u, samples))) continue;
      auto &group = std::equal(a, a + samples, u) ? ids : distinct;
      group.push_back(uint32_t(i));
    }
    order.shared = ids.size();
    ids.insert(ids.end(), distinct.begin(), distinct.end());
    return ids.size();
  }

  template<class Emit>
  void visit(const float *rows, size_t first, size_t end, size_t left, size_t right,
             Emit emit) const {
#if defined(RB_GRAPH_DISPATCH) || defined(__AVX512VNNI__)
    if (!codes.empty()) {
      const size_t channels = order.channels(right);
      // One zero panel covers an odd remaining block count.
      const size_t blocks = (right - left + 15) / 16;
      std::vector<int32_t> tile(channels * (blocks + 1) * words * 16);
      std::vector<float> inv(channels * (blocks + 1) * 16);
      for (size_t j = left; j < right; ++j) {
        const size_t col = j - left, id = order[j];
        for (size_t c = 0; c < channels; ++c) {
          const size_t block = channels * (col / 16) + c;
          inv[block * 16 + col % 16] = scale[2 * id + c];
          for (size_t k = 0; k < words; ++k)
            tile[(block * words + k) * 16 + col % 16] = codes[(2 * id + c) * words + k];
        }
      }
      std::vector<RankMask> masks(blocks + 1);
      for (size_t i = first; i < end; i += 4) {
        const size_t begin = (std::max(i + 1, left) - left) / 16;
        if (channels == 1) screen<1>(i, end, tile.data(), inv.data(), begin, blocks, masks.data());
        else screen<2>(i, end, tile.data(), inv.data(), begin, blocks, masks.data());
        for (size_t b = begin; b < blocks; ++b)
          masks[b].visit(rows, samples, i, end, left + b * 16, right, emit, order);
      }
      return;
    }
#endif
    RankTile tile(rows, samples, left, right, order);
    tile.visit(rows, first, end, emit);
  }
};

} // namespace rb_coverage
