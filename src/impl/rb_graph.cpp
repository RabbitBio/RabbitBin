// RabbitBin module: rb_graph.cpp

#include "rb_winner_bytes.h"
#include "rb_absolute_screen.h"

// Each depth-eligible pair is offered once to both top-N lists. Emit
// reciprocal neighbours in original ID order for subsequent edge scoring.
static rb_coverage::GraphCoverage build_candidate_graph(Graph &g, rb_tasks::InputPool &pool,
                                                        const float *prepared) {
  rb_coverage::GraphCoverage coverage(&depth_matrix(0, 0), prepared, nobs, g_coverage_samples);
  const rb_coverage::AbsoluteScreen screen(coverage, nobs, g_coverage_samples);
  const bool use_ranks = rb_coverage::uses_ranks(g_coverage_samples);
  using rb_winners::WinnerBlock;
  const size_t blocks = rb_winners::blocks_per_row(g_pmh_m);
  // Keep sketch loads contiguous in screen order. With one or two
  // samples the weighting pass still needs sketches in original ID order.
  if (use_ranks) {
    std::vector<WinnerBlock> ordered(g_win8.size());
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < nobs; ++i)
      std::copy_n(g_win8.data() + screen.id(i) * blocks, blocks, ordered.data() + i * blocks);
    ordered.swap(g_win8);
  }
  const auto *packed = g_win8.data();
  numa_interleave_buffer(g_win8.data(), g_win8.size() * sizeof(WinnerBlock));
  const auto count = rb_winners::counter(g_win8_complete);
  // The dense kernel counts equal zero padding. The masked one ignores it.
  const uint32_t padding = g_win8_complete ? uint32_t(64 * blocks - g_pmh_m) : 0;

  // Positive IEEE floats have the same bit and numeric ordering.
  // Complementing the original ID gives smaller IDs priority on ties.
  static_assert(sizeof(StoredDistance) == 4 &&
                    std::numeric_limits<StoredDistance>::is_iec559,
                "packed edge key requires an IEEE-754 32-bit similarity");
  struct Edge32 {
    uint64_t key;
    static uint64_t pack(StoredDistance sv, uint32_t id) noexcept {
      uint32_t bits;
      std::memcpy(&bits, &sv, sizeof(bits));
      return ((uint64_t)bits << 32) | (uint32_t)~id;
    }
    uint32_t id() const noexcept { return ~(uint32_t)key; }
    StoredDistance sv() const noexcept {
      const uint32_t bits = (uint32_t)(key >> 32);
      StoredDistance value;
      std::memcpy(&value, &bits, sizeof(value));
      return value;
    }
  };
  struct CompareEdge32 {
    constexpr bool operator()(Edge32 const &a, Edge32 const &b) const noexcept {
      return a.key > b.key;
    }
  };
  // Keep the weakest retained neighbour at the root of a full heap.
  struct Heap {
    std::vector<Edge32> v;
    size_t size() const noexcept { return v.size(); }
    const Edge32 &top() const noexcept { return v.front(); }
    void push(const Edge32 &e, size_t limit) {
      if (v.size() == v.capacity()) {
        // Grow only as far as the configured top-k. Default vector growth can
        // otherwise keep almost twice as many slots as the heap can ever use.
        // Delay reserving the entire limit until at least a quarter of
        // the row is occupied. Sparse rows often stop after a few inserts.
        size_t next = v.empty() ? std::min<size_t>(4, limit)
                                : v.size() + std::min(v.size(), limit - v.size());
        if (limit <= 256 && v.size() * 4 >= limit) next = limit;
        v.reserve(next);
      }
      v.push_back(e);
      // Before the first eviction all entries survive. Heapify once when
      // the row fills. Sparse mutual rows go straight to the final ID sort.
      if (v.size() == limit) std::make_heap(v.begin(), v.end(), CompareEdge32{});
    }
    void replace_top(const Edge32 &e) {
      static const CompareEdge32 c{};
      const size_t n = v.size();
      size_t k = 0;
      for (;;) {
        size_t l = 2 * k + 1;
        if (l >= n) break;
        size_t r = l + 1;
        size_t m = (r < n && c(v[l], v[r])) ? r : l;
        if (!c(e, v[m])) break;
        v[k] = v[m];
        k = m;
      }
      v[k] = e;
    }
  };

  // Each row owns one cache line. Concurrent tiles check the monotone
  // threshold before locking, then verify the current heap under the lock.
  // Rows follow the depth scan order. The keys inside each heap still
  // refer to original IDs. The best possible zero-score key is the initial
  // threshold, rejecting every nonpositive offer even in an unfilled row.
  struct alignas(64) RowSync {
    Heap heap;
    std::atomic<uint64_t> thresh_key;
    std::atomic<uint8_t>  spin;

    StoredDistance threshold() const {
      return Edge32{thresh_key.load(std::memory_order_relaxed)}.sv();
    }
  };
  std::vector<RowSync> rowsync(nobs);
  for (size_t r = 0; r < nobs; ++r) {
    rowsync[r].thresh_key.store(Edge32::pack(0.f, 0), std::memory_order_relaxed);
    rowsync[r].spin.store(0, std::memory_order_relaxed);
  }

  // Size the right tile for reuse of winner and square-root depth rows
  // across the left tile. Heap updates are sparse cross-graph writes.
  size_t TILE = 10;
  try {
    const size_t winner_row = blocks * sizeof(WinnerBlock);
    const size_t depth_row = num_depth_samples > 1
                                 ? (size_t)num_depth_samples * sizeof(float)
                                 : 0;
    const size_t block_row_bytes = winner_row + depth_row;
    if (block_row_bytes > 0) {
      // The j winner block is *pinned* in L2 for the whole (tall) i-sweep while
      // thousands of transient winner and depth rows stream past it, so it must
      // fit with generous headroom or capacity/conflict misses evict it.  Fill
      // ~45% of L2 with the pinned block; the rest absorbs the streaming churn.
      const size_t usable_l2 = (size_t)(CacheSize() * 1024. * 0.45);
      TILE = usable_l2 / block_row_bytes;
      TILE = std::max((size_t)10, std::min((size_t)1024, TILE));
      // With hundreds of abundance dimensions the depth stream, dynamic
      // work balance, and early heap-threshold formation benefit from more tile
      // pairs than the capacity-only estimate provides.  On this path cap the
      // block at 256 rows; low/medium-dimensional data still use the larger L2
      // block. Lower-dimensional data retain the capacity-derived size.
      if (depth_row > winner_row / 2) TILE = std::min((size_t)256, TILE);
    }
  } catch (...) {}
  // Align the automatic tile to whole screening masks where possible.
  TILE = rb_coverage::AbsoluteScreen::tile_size(TILE);
  if (const char *e = getenv("RABBIT_TILE")) {
    long v = atol(e);
    if (v >= 10) TILE = (size_t)v;
  }

  // Reuse a cache-sized right block while streaming a taller left block.
  size_t J_TILE = TILE;                 // L2-resident winner-block width
  size_t iMul = 32;                     // i-block is iMul × taller than j-block
  if (const char *e = getenv("RABBIT_ITILE_MUL")) {
    long v = atol(e);
    if (v >= 1) iMul = (size_t)v;
  }
  size_t I_TILE = J_TILE * iMul;
  if (const char *e = getenv("RABBIT_JTILE")) {
    long v = atol(e);
    if (v >= 10) J_TILE = (size_t)v;
  }
  bool i_tile_forced = false;
  if (const char *e = getenv("RABBIT_ITILE")) {
    long v = atol(e);
    if (v >= 10) { I_TILE = (size_t)v; i_tile_forced = true; }
  }
  if (I_TILE < J_TILE) I_TILE = J_TILE;
  // Load-balance floor: the auto height is capped only if it would leave too few
  // tile-pairs to keep the thread pool busy.  Because the j-dimension is finely
  // tiled (many j-tiles), this rarely binds — a tall i-block is fine.  An explicit
  // RABBIT_ITILE bypasses the cap for experimentation.
  if (!i_tile_forced) {
    const size_t want_tiles = size_t(numThreads) * 8;
    // A cache-sized square can leave the dense triangle with fewer
    // tasks than workers. Cap its side using the same tile budget as
    // the height below: b blocks per axis give b*(b+1)/2 tasks.
    if (!getenv("RABBIT_TILE") && !getenv("RABBIT_JTILE")) {
      const size_t blocks_per_axis = size_t(std::ceil(std::sqrt(2.0 * want_tiles)));
      const size_t side = (nobs + blocks_per_axis - 1) / blocks_per_axis;
      J_TILE = std::min(J_TILE, std::max<size_t>(10, side));
    }
    const size_t nj_tiles = (nobs + J_TILE - 1) / J_TILE;
    if (nj_tiles > 0) {
      size_t min_i_tiles = (want_tiles + nj_tiles - 1) / nj_tiles;
      if (min_i_tiles < 1) min_i_tiles = 1;
      size_t cap = (nobs + min_i_tiles - 1) / min_i_tiles;
      if (cap < J_TILE) cap = J_TILE;
      if (I_TILE > cap) I_TILE = cap;
    }
  }

  // Keep upper-triangle tiles that overlap the sorted depth band.
  std::vector<std::pair<uint32_t, uint32_t>> tilepairs;
  {
    const size_t ni_tiles = (nobs + I_TILE - 1) / I_TILE;
    const size_t nj_tiles = (nobs + J_TILE - 1) / J_TILE;
    tilepairs.reserve(ni_tiles * nj_tiles);
    // Traverse diagonals so concurrent tiles do not all contend for the same rows.
    for (size_t offset = 0; offset < nj_tiles; ++offset) {
      for (size_t ii = 0; ii < nobs; ii += I_TILE) {
        const size_t jj = ((ii + 1) / J_TILE + offset) * J_TILE;
        if (jj >= nobs) break;
        if (!screen.overlaps(std::min(ii + I_TILE, nobs), jj)) continue;
        tilepairs.emplace_back(uint32_t(ii), uint32_t(jj));
      }
    }
  }

  verbose_message(
      "Fused graph (triangle): nobs=%zu I_TILE=%zu J_TILE=%zu tilepairs=%zu\n",
      nobs, I_TILE, J_TILE, tilepairs.size());

  // Keep the same correction and float tie handling for scores and bounds.
  std::vector<StoredDistance> pmh_count_scores(size_t(g_pmh_m) + 1);
  for (size_t c = 0; c < pmh_count_scores.size(); ++c)
    pmh_count_scores[c] = StoredDistance(pmh_sv_from_count(uint32_t(c)));

  // Ordinary sketches use one SIMD pass. For wide sketches or requested
  // checkpoints, test the upper bound after the first block and then at
  // whole-block intervals. The last block always includes any padding.
  const char *step = getenv("RABBIT_COMP_EE_STEP");
  const bool progressive = (g_pmh_m > 2048 || step) && !getenv("RABBIT_NO_COMP_EE");
  const long interval = step ? atol(step) : 128;
  const size_t step_blocks = interval > 0 ? rb_winners::blocks_per_row(interval) : blocks;

  // Each graph tile can run on the same workers as any remaining input
  // tasks. Once the last such task finishes, every worker can take tiles.
  auto pass = [&](size_t p) {
    static const CompareEdge32 cmp_edge{};
    auto store_thresh = [&](RowSync &rs, const Edge32 &top) {
      rs.thresh_key.store(top.key, std::memory_order_relaxed);
    };
    auto acquire_row = [&](RowSync &rs) {
      if (rs.spin.exchange(1, std::memory_order_acquire)) {
        do {
          while (rs.spin.load(std::memory_order_relaxed)) {
#if defined(__x86_64__) || defined(__i386__)
            __builtin_ia32_pause();
#endif
          }
        } while (rs.spin.exchange(1, std::memory_order_acquire));
      }
    };
    auto update_row = [&](size_t r, size_t other, StoredDistance sv) {
      RowSync &rs = rowsync[r];
      const uint64_t ck = Edge32::pack(sv, (uint32_t)other);
      if (ck <= rs.thresh_key.load(std::memory_order_relaxed)) {
        return;
      }
      acquire_row(rs);
      Heap &h = rs.heap;
      const Edge32 cand{ck};
      if (h.size() < (size_t)maxEdges) {
        h.push(cand, (size_t)maxEdges);
        if (h.size() == (size_t)maxEdges) store_thresh(rs, h.top());
      } else if (cmp_edge(cand, h.top())) {  // cand kept-preferred over weakest
        h.replace_top(cand);
        store_thresh(rs, h.top());
      }
      rs.spin.store(0, std::memory_order_release);  // release spinlock
    };

    auto process_pair = [&](size_t left, size_t right) {
      const size_t i = screen.id(left), j = screen.id(right);
      const auto *a = packed + (use_ranks ? left : i) * blocks;
      const auto *b = packed + (use_ranks ? right : j) * blocks;
      uint32_t matches;
      if (!progressive || blocks == 1) {
        matches = count(a, b, blocks);
      } else {
        const auto threshold = std::min(rowsync[left].threshold(), rowsync[right].threshold());
        matches = count(a, b, 1);
        for (size_t done = 1; done < blocks;) {
          // Even a perfect suffix must still be able to enter one heap.
          if (pmh_count_scores[matches + (g_pmh_m - done * 64)] < threshold) return;
          const size_t n = std::min(step_blocks, blocks - done);
          matches += count(a + done, b + done, n);
          done += n;
        }
      }
      const auto score = pmh_count_scores[matches - padding];
      update_row(left, j, score);
      update_row(right, i, score);
    };

    const size_t ii = tilepairs[p].first;
    const size_t jj = tilepairs[p].second;
    const size_t i_stop = std::min(ii + I_TILE, nobs);
    const size_t j_stop = std::min(jj + J_TILE, nobs);
    // Only absolute depth limits the PMH ranking pool. Even constant
    // profiles can occupy a slot before relative depth is tested.
    screen.visit(ii, std::min(i_stop, j_stop), jj, j_stop, process_pair);
  };
  pool.submit(rb_tasks::InputPool::graph, tilepairs.size(), pass).get();

  // One and two samples still need the full-precision PMH score for edge weights.
  if (use_ranks) std::vector<WinnerBlock>().swap(g_win8);

  // Emit positive-similarity top-k candidates; no absolute PMH cutoff.
  verbose_message("Selecting mutual PMH neighbours. "
                  "nobs=%zu maxEdges=%zu\n", nobs, maxEdges);

  // Every pair was offered symmetrically with the same float score.
  // A full row's final weakest key defines its entire top-k set among
  // those offers, including ties. An unfilled row keeps every positive
  // offer. Gather thresholds by original ID to test the reverse key
  // without touching the other heap or changing the output order.
  std::vector<uint64_t> weakest(nobs);
  for (size_t row = 0; row < nobs; ++row)
    weakest[screen.id(row)] = rowsync[row].thresh_key.load(std::memory_order_relaxed);

  std::vector<size_t> offsets(nobs + 1);
#pragma omp parallel for num_threads(numThreads) schedule(dynamic, 64)
  for (size_t pos = 0; pos < nobs; ++pos) {
    const auto i = screen.id(pos);
    auto &row = rowsync[pos].heap.v;
    row.erase(std::remove_if(row.begin(), row.end(), [&](const Edge32 &edge) {
      const auto j = edge.id();
      if (j <= i) return true;
      return Edge32::pack(edge.sv(), i) < weakest[j];
    }), row.end());
    std::sort(row.begin(), row.end(),
              [](const Edge32 &a, const Edge32 &b) { return a.id() < b.id(); });
    offsets[i + 1] = row.size();
  }

  // Each row now owns a disjoint, deterministic slice of the output.
  std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
  g.from.resize(offsets.back());
  g.to.resize(offsets.back());
  g.sComp.resize(offsets.back());
#pragma omp parallel for num_threads(numThreads) schedule(static)
  for (size_t pos = 0; pos < nobs; ++pos) {
    const auto i = screen.id(pos);
    size_t out = offsets[i];
    for (const auto &edge : rowsync[pos].heap.v) {
      g.from[out] = GraphNodeId(i);
      g.to[out] = edge.id();
      g.sComp[out++] = edge.sv();
    }
  }
  std::vector<RowSync>().swap(rowsync);
  rb_release_scratch_pages();

  verbose_message("Finished Building Similarity Graph (%zu edges) "
                  "[%.1fGb / %.1fGb]                         \n",
                  g.getEdgeCount(), getUsedPhysMem(),
                  getTotalPhysMem() / 1024 / 1024);
  return coverage;
}
