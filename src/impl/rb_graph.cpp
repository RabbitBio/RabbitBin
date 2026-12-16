// RabbitBin module: rb_graph.cpp

#include "rb_winner_bytes.h"

// ── Fused top-k graph build ─────────────────────────────────────────────
// A tiled N²/2 pass accumulates the top-maxEdges PMH neighbours for every
// contig. Candidate pairs must pass the coverage feasibility checks below;
// graph emission subsequently applies the mutual-neighbour rule.
static void build_candidate_graph(Graph &g, rb_tasks::InputPool &pool, const float *profiles) {

  // Per-contig neighbor heap (min-heap of size ≤ maxEdges; top = weakest kept).
  const bool win16 = (g_win_bits == 16);
  const bool comp_ee = g_pmh_m >= 16 &&
                       (!g_win8.empty() || (win16 ? !g_win16.empty() : !g_win_flat.empty())) &&
                       (getenv("RABBIT_NO_COMP_EE") == nullptr);

  using rb_winners::WinnerBlock;
  // The byte path counts the full row in one pass. Keep the progressive
  // path for custom checkpoints, wider sketches and other word sizes.
  std::vector<WinnerBlock> packed = std::move(g_win8);
  bool complete = !packed.empty() && g_win8_complete;
  const size_t blocks = (size_t(g_pmh_m) + 63) / 64;
  if (comp_ee && win16 && g_pmh_k == 4 && g_pmh_m <= 2048 && !getenv("RABBIT_COMP_EE_STEP")) {
    packed = rb_winners::pack_winner_bytes(g_win16, nobs, g_pmh_m, complete);
    if (!packed.empty()) std::vector<uint16_t>().swap(g_win16);
  }
  if (!packed.empty()) {
    numa_interleave_buffer(packed.data(), packed.size() * sizeof(WinnerBlock));
    verbose_message("Lossless PMH byte codes: %zu bytes per row including padding (%s)\n",
                    blocks * sizeof(WinnerBlock), complete ? "dense" : "masked");
  }
  const auto count_bytes = rb_winners::counter(complete);
  // Padding matches only on the dense path, which skips the zero test.
  const uint32_t padding = complete ? uint32_t(64 * blocks - g_pmh_m) : 0;

  // Triangle pass: each unordered pair {i,j} is evaluated exactly once and used
  // to update BOTH endpoints' heaps (graph_sim is symmetric), halving the
  // similarity computations vs the old full-N² scan.  Because every heap can now
  // be touched by multiple threads, each row gets a lock and an atomic threshold.
  // Each threshold mirrors its full heap's weakest entry, so the common
  // low-similarity candidate is rejected with a single relaxed atomic read and
  // never contends for the lock.  Correctness is re-verified inside the lock.
  // Reuse the threshold's packed order in the heap itself. For graph_sim's
  // nonnegative similarities, IEEE float bits have the same order as values;
  // the complemented id retains the original smaller-id-wins tie-break.
  // Sifting therefore needs one integer comparison per level, with no float
  // comparison or second branch for equal scores. Both the kept set and the
  // pop order are unchanged. Each edge still occupies eight bytes.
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
  // Minimal binary min-heap (CompareEdge32 order) with a single-pass
  // replace_top: a kept candidate on a FULL heap used to cost pop()+push()
  // (sift-down then sift-up); overwriting the root and sifting down once does
  // the same job.  Element set and pop order are unchanged (strict total order).
  struct Heap {
    std::vector<Edge32> v;
    size_t size() const noexcept { return v.size(); }
    bool empty() const noexcept { return v.empty(); }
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
    void pop() {
      std::pop_heap(v.begin(), v.end(), CompareEdge32{});
      v.pop_back();
    }
    void replace_top(const Edge32 &e) {
      static const CompareEdge32 c{};
      const size_t n = v.size();
      size_t k = 0;
      for (;;) {
        size_t l = 2 * k + 1;
        if (l >= n) break;
        size_t r = l + 1;
        // child that must move up = the one "kept-preferred" by CompareEdge32
        // (std::push_heap puts the comparator-maximal element at the root).
        size_t m = (r < n && c(v[l], v[r])) ? r : l;
        if (!c(e, v[m])) break;
        v[k] = v[m];
        k = m;
      }
      v[k] = e;
    }
  };

  // Per-row sync state (threshold + spinlock) co-located on its OWN cache line.
  // The triangle tiling makes every row r's heap a target for every thread that
  // processes a tile-pair containing r, so the spinlock's acquire RMW and the
  // threshold store are hammered concurrently.  Packing them as separate 1-byte
  // / 4-byte entries in two flat arrays put 64 locks (or 16 thresholds) per
  // cache line, so an update to row r falsely invalidated the line for up to 63
  // neighbouring rows.  alignas(64) gives each row a private line: a row update
  // touches exactly one line and never false-shares with other rows.  True
  // same-row contention (correct and unavoidable) is unchanged.
  // The critical section is a single heap push/pop, so a futex-backed omp_lock
  // is overkill: a relaxed test-and-test-and-set spinlock keeps the hot path in
  // user space.  Most candidates never reach here (rejected by the threshold
  // fast-path), so contention is brief.
  // thresh holds the packed (similarity, neighbour id) key of the weakest kept
  // edge (heap top). Packing both into one atomic lets the lock-free fast path
  // reject a candidate iff it cannot beat the current top under the SAME total
  // order as the heap — including the equal-similarity id tie-break — so the
  // deterministic tie-break adds zero extra spinlock traffic vs the sv-only
  // threshold. (The two-field sv/id alternative would need either an extra atomic
  // read that can race, or letting every equal-sv candidate take the lock.)
  // thresh_sv: similarity of the weakest kept edge (heap top) — a pure float for
  // the cheap common-case reject (sv strictly below threshold), identical cost to
  // the original sv-only test. thresh_key: the FULL packed (similarity, id) key of
  // that same top, consulted only for the rare near-threshold candidates so the
  // deterministic equal-similarity id tie-break is resolved lock-free too. Both
  // are written together under the lock; both are monotonic so the relaxed reads
  // never reject a true winner.
  struct alignas(64) RowSync {
    // A successful update already owns this line. Keep the vector metadata
    // here as well so adjacent rows no longer share a mutable cache line.
    Heap heap;
    std::atomic<float>    thresh_sv;
    std::atomic<uint64_t> thresh_key;
    std::atomic<uint8_t>  spin;
  };
  std::vector<RowSync> rowsync(nobs);
  for (size_t r = 0; r < nobs; ++r) {
    rowsync[r].thresh_sv.store(std::numeric_limits<float>::lowest(),
                               std::memory_order_relaxed);
    rowsync[r].thresh_key.store(0, std::memory_order_relaxed);
    rowsync[r].spin.store(0, std::memory_order_relaxed);
  }

  // Tile size: keep one tile-pair's *j-block* resident in a core's L2.  The loop
  // structure is `for i in i-tile: screen j-tile; process survivors`, so the data
  // reused across the whole i-loop is the j-tile's winner rows (and, on the
  // abundance-per-pair paths, its depth rows).  The i-side is streamed one row at
  // a time, so only a single block — not two — needs to stay resident.  (The old
  // heuristic charged 2×, which halved the block and left it undersized.)  The
  // production PMH path packs winners to 16 bits, so charging sizeof(uint32_t)
  // here was also too conservative; row heaps are sparse cross-graph writes, not
  // tile-local reuse, so maxEdges is excluded.  We fill ~2/3 of L2 with the
  // j-block and leave the rest for the streamed i-row, the MAPQ
  // filter's own j-block, rowsync lines, and set-associativity headroom (winner
  // rows are ~1 KB-strided, which stresses a set-associative L2).  Everything is
  // derived from CacheSize().
  size_t TILE = 10;
  try {
    size_t winner_row = size_t(g_pmh_m) * (win16 ? sizeof(uint16_t) : sizeof(uint32_t));
    if (!packed.empty()) winner_row = blocks * sizeof(WinnerBlock);
    const size_t depth_row = num_depth_samples > 1
                                 ? (size_t)num_depth_samples * sizeof(float)
                                 : 0;
    const size_t block_row_bytes = winner_row + depth_row;
    if (block_row_bytes > 0) {
      // The j winner block is *pinned* in L2 for the whole (tall) i-sweep while
      // thousands of transient winner and MAPQ rows stream past it, so it must
      // fit with generous headroom or capacity/conflict misses evict it.  Fill
      // ~45% of L2 with the pinned block; the rest absorbs the streaming churn.
      const size_t usable_l2 = (size_t)(CacheSize() * 1024. * 0.45);
      TILE = usable_l2 / block_row_bytes;
      TILE = std::max((size_t)10, std::min((size_t)1024, TILE));
      // With hundreds of abundance dimensions the dot-product stream, dynamic
      // work balance, and early heap-threshold formation benefit from more tile
      // pairs than the capacity-only estimate provides.  On this path cap the
      // block at 256 rows; low/medium-dimensional data still use the larger L2
      // block. Lower-dimensional data retain the capacity-derived size.
      if (depth_row > winner_row / 2) TILE = std::min((size_t)256, TILE);
    }
  } catch (...) {}
  // TILE only affects blocking (never the result), so it is a safe speed knob.
  // The default sizes a tile-pair's j winner block for L2; larger tiles let more
  // i-rows reuse that resident block, but once it no longer fits L2 the reuse
  // spills to DRAM and the pass slows again.  RABBIT_TILE forces an override.
  if (const char *e = getenv("RABBIT_TILE")) {
    long v = atol(e);
    if (v >= 10) TILE = (size_t)v;
  }

  // Asymmetric blocking.  The j-block (winner rows) is what must stay L2-resident
  // across a tile-pair, and it is *reused once per i-row* in the tile.  Survivors
  // of the abundance screen are sparse, so with a square tile a given j winner
  // row is only revisited by a couple of i-rows before eviction — the PMH stage
  // then re-streams winner rows from DRAM and becomes bandwidth-bound.  Keeping
  // the j-block narrow (L2-resident) but making the i-block *tall* multiplies how
  // many i-rows reuse each resident winner row, cutting winner-row DRAM traffic
  // several-fold.  The i-block costs no extra L2 (its rows are streamed one at a
  // time), so its height is bounded only by load-balance granularity, not cache.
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
    const size_t nj_tiles = (nobs + J_TILE - 1) / J_TILE;
    const size_t want_tiles = (size_t)numThreads * 8;
    if (nj_tiles > 0) {
      size_t min_i_tiles = (want_tiles + nj_tiles - 1) / nj_tiles;
      if (min_i_tiles < 1) min_i_tiles = 1;
      size_t cap = (nobs + min_i_tiles - 1) / min_i_tiles;
      if (cap < J_TILE) cap = J_TILE;
      if (I_TILE > cap) I_TILE = cap;
    }
  }

  // Flatten the upper-triangle tile-pairs into a list so dynamic scheduling
  // balances load evenly.  Tiles are I_TILE (rows) × J_TILE (cols); a tile is
  // kept only if it can contain a pair with j>i, i.e. its top-right corner lies
  // above the diagonal.  Straddling tiles clamp j_begin per row to max(jj,i+1).
  std::vector<std::pair<uint32_t, uint32_t>> tilepairs;
  {
    const size_t ni_tiles = (nobs + I_TILE - 1) / I_TILE;
    const size_t nj_tiles = (nobs + J_TILE - 1) / J_TILE;
    tilepairs.reserve(ni_tiles * nj_tiles);
    for (size_t ii = 0; ii < nobs; ii += I_TILE)
      for (size_t jj = 0; jj < nobs; jj += J_TILE) {
        const size_t j_stop = std::min(jj + J_TILE, nobs);
        if (j_stop <= ii + 1) continue;  // entirely below diagonal (no j>i)
        tilepairs.emplace_back((uint32_t)ii, (uint32_t)jj);
      }
  }

  verbose_message(
      "Fused graph (triangle): nobs=%zu I_TILE=%zu J_TILE=%zu tilepairs=%zu\n",
      nobs, I_TILE, J_TILE, tilepairs.size());

  // For the default PMH winners metric a pair can only become an edge if its
  // similarity beats at least one endpoint's current heap threshold.  After
  // matching the first EE_P winners we have an upper bound on the full match
  // fraction (= all remaining winners also match), hence — after the monotone
  // baseline correction — an upper bound on the similarity sv.  If that upper
  // bound is below BOTH endpoints' (monotonically rising) thresholds the pair
  // can never be kept, so the remaining (g_pmh_m − EE_P) winner comparisons are
  // skipped. This is exact with respect to the retained top-k heaps.
  // RABBIT_NO_COMP_EE=1 disables this optimization.
  // A PMH score depends only on an integer match count in [0,m]. Compute the
  // SAME correction/clamp once per count, rather than for every checkpoint
  // of every pair. This table also preserves float ties in the heap bound.
  std::vector<StoredDistance> pmh_count_scores;
  if (comp_ee) {
    pmh_count_scores.resize((size_t)g_pmh_m + 1);
    for (size_t c = 0; c < pmh_count_scores.size(); ++c)
      pmh_count_scores[c] = (StoredDistance)pmh_sv_from_count((uint32_t)c);
  }
  const uint32_t EE_P = (g_pmh_m >= 64) ? 64u : g_pmh_m;
  // Progressive re-check granularity (registers) after the EE_P prefix.
  // RABBIT_COMP_EE_STEP overrides; 0 or >= m restores the single check.
  uint32_t EE_STEP = 128u;
  if (const char *e = getenv("RABBIT_COMP_EE_STEP")) {
    long v = atol(e);
    EE_STEP = (v <= 0 || v >= (long)g_pmh_m) ? g_pmh_m : (uint32_t)v;
  }

  // Spread the large read-mostly winner array over both memory controllers so
  // the all-pairs scan is not bottlenecked on the first-touch socket's DRAM.
  if (win16) {
    if (!g_win16.empty())
      numa_interleave_buffer(g_win16.data(), g_win16.size() * sizeof(uint16_t));
  } else if (!g_win_flat.empty()) {
    numa_interleave_buffer(g_win_flat.data(),
                           g_win_flat.size() * sizeof(uint32_t));
  }

  // Each graph tile can run on the same workers as any remaining input
  // tasks. Once the last such task finishes, every worker can take tiles.
  auto pass = [&](size_t p) {
    const int tid = omp_get_thread_num();

    // Heap keys and atomic thresholds use the same total order. The weakest
    // kept key only increases, so a stale relaxed load cannot reject a winner.
    static const CompareEdge32 cmp_edge{};
    auto store_thresh = [&](RowSync &rs, const Edge32 &top) {
      rs.thresh_sv.store(top.sv(), std::memory_order_relaxed);
      rs.thresh_key.store(top.key, std::memory_order_relaxed);
    };
    auto acquire_row = [&](RowSync &rs) {
      // ── acquire spinlock (test-and-test-and-set) ──
      if (rs.spin.exchange(1, std::memory_order_acquire)) {
        do {
        while (rs.spin.load(std::memory_order_relaxed))
#if defined(__x86_64__) || defined(__i386__)
          __builtin_ia32_pause();
#else
          ;
#endif
        } while (rs.spin.exchange(1, std::memory_order_acquire));
      }
    };
    // t_seen: a threshold value for row r read earlier by the caller.  Row
    // thresholds only ever rise, so rejecting on a stale (lower) snapshot is
    // exact and saves re-touching the contended rowsync line in the common
    // case; the snapshot is refreshed only when the fast test does not reject.
    auto update_row = [&](size_t r, size_t other, StoredDistance sv,
                          float t_seen) {
      RowSync &rs = rowsync[r];
      // Common case: similarity strictly below the kept threshold — rejected with
      // one float compare, identical cost to the original sv-only fast path.
      if (sv < t_seen || sv < rs.thresh_sv.load(std::memory_order_relaxed)) {
        return;
      }
      // Near/at threshold (rare): resolve the deterministic equal-similarity
      // smaller-id-wins tie-break lock-free via the packed key.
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

    auto process_pair = [&](size_t i, size_t j) {
      StoredDistance sv;
      float t_i = std::numeric_limits<float>::lowest();
      float t_j = std::numeric_limits<float>::lowest();
      if (comp_ee) {
        // Partial winner match → exact upper bound on sv; prune if it cannot
        // beat either endpoint's heap threshold.  Result is bit-identical to
        // graph_sim(i,j) on the non-pruned path (same total match count).
        uint32_t cFull;
        if (!packed.empty()) {
          const auto *a = packed.data() + i * blocks;
          const auto *b = packed.data() + j * blocks;
          cFull = count_bytes(a, b, blocks) - padding;
        } else if (win16) {
          // Progressive exact early exit: after p registers with c matches the
          // full count is ≤ c + (m − p), so the baseline-corrected similarity
          // is bounded above; once that bound is below BOTH endpoints' current
          // heap thresholds (monotonically rising, read once) the pair can
          // never be kept and the remaining registers are skipped.  Checked
          // after EE_P, then every EE_STEP registers.
          const uint16_t *aw = g_win16.data() + i * (size_t)g_pmh_m;
          const uint16_t *bw = g_win16.data() + j * (size_t)g_pmh_m;
          const float ti = rowsync[i].thresh_sv.load(std::memory_order_relaxed);
          const float tj = rowsync[j].thresh_sv.load(std::memory_order_relaxed);
          t_i = ti; t_j = tj;
          const float tmin = ti < tj ? ti : tj;
          auto bound_below = [&](uint32_t c, uint32_t p) -> bool {
            return pmh_count_scores[c + (g_pmh_m - p)] < tmin;
          };
          uint32_t c = pmh_match_count16(aw, bw, EE_P);
          uint32_t p = EE_P;
          if (bound_below(c, p)) {
            return;  // exact: unkeepable
          }
          while (p < g_pmh_m) {
            const uint32_t step = std::min<uint32_t>(EE_STEP, g_pmh_m - p);
            c += pmh_match_count16(aw + p, bw + p, step);
            p += step;
            if (p < g_pmh_m && bound_below(c, p)) {
              return;  // exact: unkeepable
            }
          }
          cFull = c;
        } else {
          const uint32_t *aw = g_win_flat.data() + i * (size_t)g_pmh_m;
          const uint32_t *bw = g_win_flat.data() + j * (size_t)g_pmh_m;
          const uint32_t cP = pmh_match_count(aw, bw, EE_P);
          const StoredDistance up = pmh_count_scores[cP + (g_pmh_m - EE_P)];
          const float ti = rowsync[i].thresh_sv.load(std::memory_order_relaxed);
          const float tj = rowsync[j].thresh_sv.load(std::memory_order_relaxed);
          t_i = ti; t_j = tj;
          if (up < (ti < tj ? ti : tj)) {
            return;  // exact: unkeepable
          }
          cFull = cP + pmh_match_count(aw + EE_P, bw + EE_P, g_pmh_m - EE_P);
        }
        sv = pmh_count_scores[cFull];
      } else {
        sv = (StoredDistance)graph_sim(i, j);
      }
      // The emission pass discards non-positive edges. Such an edge
      // cannot displace any positive edge from either heap.
      if (sv <= 0.f) return;
      if (sv < rowsync[i].thresh_sv.load(std::memory_order_relaxed) &&
          sv < rowsync[j].thresh_sv.load(std::memory_order_relaxed)) return;
      // Screen before either endpoint admits this pair to its PMH top-N.
      if (g_coverage_samples >= 3 &&
          rb_coverage::mapq_rank_similarity(profiles + i * num_depth_samples,
                                            profiles + j * num_depth_samples,
                                            g_coverage_samples) < min_edge_weight) return;
      update_row(i, j, sv, t_i);
      update_row(j, i, sv, t_j);
    };

    const size_t ii = tilepairs[p].first;
    const size_t jj = tilepairs[p].second;
    const size_t i_stop = std::min(ii + I_TILE, nobs);
    const size_t j_stop = std::min(jj + J_TILE, nobs);
    for (size_t i = ii; i < i_stop; ++i) {
      // Only j>i: clamp the column start to max(jj, i+1).  For tiles wholly
      // above the diagonal this is just jj; for straddling tiles the early
      // rows may have no work.
      const size_t j_begin = jj > i + 1 ? jj : i + 1;
      if (j_begin >= j_stop) continue;
      for (size_t j = j_begin; j < j_stop; ++j)
        process_pair(i, j);
    }
    if (verbose && tid == 0 && (p & 0x3FFu) == 0)
      verbose_message("Fusion D %zu/%zu\r", p, tilepairs.size());
  };
  pool.submit(rb_tasks::InputPool::graph, tilepairs.size(), pass).get();

  std::vector<WinnerBlock>().swap(packed);

  // Emit positive-similarity top-k candidates; no absolute PMH cutoff.
  verbose_message("Starting Building Similarity Graph (Fusion D). "
                  "nobs=%zu maxEdges=%zu\n", nobs, maxEdges);

  std::vector<GraphNodeId>    &from  = g.from;
  std::vector<GraphNodeId>    &to    = g.to;
  std::vector<StoredDistance> &sComp  = g.sComp;

  {
    // Mutual k-NN keeps an edge only if both
    // j ∈ top-k(i) AND i ∈ top-k(j).
    //
    // Each heap already owns a contiguous array of all its neighbours. Filter
    // and sort that array in place: popping every edge before sorting it again
    // performed an unnecessary O(k log k) heap traversal plus a second buffer
    // allocation and copy for every row. No heap operation is needed after the
    // pair pass. Membership remains a binary search over ascending ids.
#pragma omp parallel for num_threads(numThreads) schedule(dynamic, 64)
    for (size_t i = 0; i < nobs; ++i) {
      std::vector<Edge32> &row = rowsync[i].heap.v;
      row.erase(std::remove_if(row.begin(), row.end(),
                               [](const Edge32 &e) { return !(e.sv() > 0.0f); }),
                row.end());
      std::sort(row.begin(), row.end(),
                [](const Edge32 &a, const Edge32 &b) { return a.id() < b.id(); });
    }

    // Parallel emit: keep (i,j) with i<j iff row j also contains i.
    std::vector<std::vector<GraphNodeId>>    tl_from(numThreads);
    std::vector<std::vector<GraphNodeId>>    tl_to(numThreads);
    std::vector<std::vector<StoredDistance>> tl_sv(numThreads);
#pragma omp parallel num_threads(numThreads)
    {
      const int tid = omp_get_thread_num();
      auto &lf = tl_from[tid]; auto &lt = tl_to[tid]; auto &ls = tl_sv[tid];
#pragma omp for schedule(dynamic, 64)
      for (size_t i = 0; i < nobs; ++i) {
        const std::vector<Edge32> &row = rowsync[i].heap.v;
        for (const Edge32 &nj : row) {
          const uint32_t j = nj.id();
          if ((size_t)j <= i) continue;          // emit each undirected pair once
          const std::vector<Edge32> &rj = rowsync[j].heap.v; // is i a neighbor of j?
          auto it = std::lower_bound(
              rj.begin(), rj.end(), (uint32_t)i,
              [](const Edge32 &p, uint32_t v) { return p.id() < v; });
          if (it != rj.end() && it->id() == (uint32_t)i) {
            lf.push_back(i); lt.push_back((size_t)j); ls.push_back(nj.sv());
          }
        }
      }
    }

    // Release the heaps before allocating the final edge arrays.
    std::vector<RowSync>().swap(rowsync);
    rb_release_scratch_pages();
    // (3) Concatenate per-thread edge lists (deterministic thread order).
    size_t total = 0;
    for (size_t t = 0; t < numThreads; ++t) total += tl_from[t].size();
    from.reserve(total); to.reserve(total); sComp.reserve(total);
    for (size_t t = 0; t < numThreads; ++t) {
      from.insert(from.end(), tl_from[t].begin(), tl_from[t].end());
      to.insert(to.end(),     tl_to[t].begin(),   tl_to[t].end());
      sComp.insert(sComp.end(), tl_sv[t].begin(),   tl_sv[t].end());
      std::vector<GraphNodeId>().swap(tl_from[t]);
      std::vector<GraphNodeId>().swap(tl_to[t]);
      std::vector<StoredDistance>().swap(tl_sv[t]);
    }
  }

  verbose_message("Finished Building Similarity Graph (%zu edges) "
                  "[%.1fGb / %.1fGb]                         \n",
                  g.getEdgeCount(), getUsedPhysMem(),
                  getTotalPhysMem() / 1024 / 1024);
  g.sComp.shrink_to_fit(); g.to.shrink_to_fit(); g.from.shrink_to_fit();
}
