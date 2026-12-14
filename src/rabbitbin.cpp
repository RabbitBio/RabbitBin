/**
 * rabbitbin.cpp
 *
 * RabbitBin: sketch-based metagenome binning.
 * Builds a composition–abundance similarity graph from contig sketches and
 * coverage profiles, then clusters with label propagation.
 *
 * Composition similarity uses weighted ProbMinHash4 on canonical 4-mers.
 *
 * Pipeline: FASTA + sorted BAM → sketch → graph → label propagation →
 *           abundance split → marker merge → calibrated recruitment → output bins.
 */

#ifdef RABBITBIN_FUSE
// Fused build: in-process BAM→depth (defined in rabbit_depth.cpp, linked in).
#include "rabbit_depth_fuse.h"
#include "marker/pipeline.h"
#endif
#include "phmap.h"
#include "probmh.h"
#include "rabbit_pmh_table.h"
#include "impl/rb_winner_bytes.h"
#include <queue>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#include <cstring>
#include <atomic>
#include <limits>
#include <chrono>

// ── libdeflate (fast gzip decompression) ─────────────────────────────────
#include <libdeflate.h>
#include <future>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <omp.h>
#include "impl/rb_threads.h"
#include "impl/rb_tasks.h"
#include "impl/rb_input_pool.h"
// ── mmap parallel FASTA reader ───────────────────────────────────────────
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <cstdio>
#ifdef HAVE_LIBNUMA
#include <numa.h>
#include <numaif.h>   // mbind / MPOL_INTERLEAVE
#endif

#include "rabbitbin.h"
#include <iomanip>
#ifdef RABBITBIN_ENABLE_MAP
#include "rb_map_cli.h"
#endif

// Migrate a large read-mostly buffer to MPOL_INTERLEAVE across all NUMA nodes
// so a multi-socket all-pairs scan spreads DRAM traffic over every memory
// controller instead of saturating the first-touch node.  Page-aligned interior
// only (edge pages stay put); no-op without libnuma, on single-node systems, or
// when RABBIT_NO_NUMA_INTERLEAVE is set.  Pure placement change — bit-identical
// results.
static inline void numa_interleave_buffer(void *ptr, size_t bytes) {
#ifdef HAVE_LIBNUMA
  if (getenv("RABBIT_NO_NUMA_INTERLEAVE")) return;
  if (numa_available() < 0) return;
  const int nnodes = numa_num_configured_nodes();
  if (nnodes < 2) return;
  const size_t pg = (size_t)sysconf(_SC_PAGESIZE);
  uintptr_t base = (uintptr_t)ptr;
  uintptr_t a = (base + pg - 1) & ~(uintptr_t)(pg - 1);   // round up to page
  uintptr_t b = (base + bytes) & ~(uintptr_t)(pg - 1);    // round down to page
  if (b <= a) return;
  unsigned long maxnode = (unsigned long)nnodes + 1;
  std::vector<unsigned long> mask((maxnode + 8 * sizeof(unsigned long) - 1) /
                                      (8 * sizeof(unsigned long)),
                                  0UL);
  for (int n = 0; n < nnodes; ++n)
    mask[n / (8 * sizeof(unsigned long))] |=
        (1UL << (n % (8 * sizeof(unsigned long))));
  // MPOL_MF_MOVE physically migrates already-faulted pages (the winner array is
  // built during the parse, so it is faulted by the time we get here).
  (void)mbind((void *)a, (size_t)(b - a), MPOL_INTERLEAVE, mask.data(),
              maxnode, MPOL_MF_MOVE);
#else
  (void)ptr; (void)bytes;
#endif
}

// ── Sketch global parameters ────────────────────────────────────────────────
static uint32_t sketch_size = 500;  // PMH registers (--sketch-m)

// Representation-level PMH validation.  This is an explicitly gold-aware
// diagnostic that exits before graph construction / clustering; gold labels
// never enter the production binning path.
static std::string g_validate_pmh_gold;
static std::string g_validate_pmh_out;
static size_t      g_validate_pmh_queries = 1000;
static size_t      g_validate_pmh_top     = 400;
// Gold-aware audit of the production candidate and retained graphs.  Like the
// PMH representation diagnostic above, this never contributes to binning.
static std::string g_audit_graph_gold;
static std::string g_audit_graph_out;

static int         splitMaxK        = 6;  // cap on sub-clusters per split bin
static int         splitKmeansRestarts = 10;
static constexpr double g_split_sil = 0.70;
static size_t      g_sil_sample_cap = 600;   // sample cap for O(n^2) silhouette
// Pre-rank depths, shared by the graph, split and marker refinement.
static std::vector<float> g_depth_raw;
static inline const std::vector<float> &large_means() { return g_depth_raw; }
static std::vector<double> g_depth_colnorm;        // num_depth_samples (empty = no norm)
// Per-contig non-negative coverage totals T_i = Σ_s max(0, d̃_is) on the same
// column-normalised scale as cal_depth_wjac. Used only after mutual top-N, to
// drop candidate edges whose Jaccard upper bound min(T_i,T_j)/max(T_i,T_j)
// is already below τ_F. Must not be applied during PMH neighbourhood selection.
static std::vector<double> g_depth_wjac_tot;
static bool g_wjac_bound_on = true;
static double g_wjac_bound_cut_adj = 0.0;  // τ with a conservative float margin
// Independent input samples, before BAM dual-depth or auxiliary columns are
// appended. The ordinary coverage block occupies the first of these columns.
static size_t g_coverage_samples = 0;
static inline bool low_sample_coverage() {
  return g_coverage_samples > 0 && g_coverage_samples <= 2;
}
// Centered + L2-normalised rank vectors (nobs × num_depth_samples).  Pearson on
// ranks == dot product of these unit rows, so the edge-weight corr term becomes a
// single length-S FMA dot product instead of the per-pair Welford (3 divisions /
// sample + 2 sqrt / pair).  Built once after depth_matrix is rank-transformed.
static std::vector<float>  g_depth_unit;           // nobs × num_depth_samples (unit ranks)

// Contig-specific enrichment of canonical 4-mers feeds ProbMinHash4.
static constexpr int g_pmh_k = 4;
static uint32_t g_pmh_m    = 0;           // = sketch_size (registers)
static uint64_t g_pmh_seed = 42;
// Set to true when PMH winners were built on-the-fly during the kseq streaming
// pass (streaming producer-consumer mode).  Signals sketch build loop to skip
// the PMH phase and the sketch setup to skip g_win_flat re-allocation.
static bool     g_pmh_built_streaming = false;
static std::vector<uint32_t> g_win_flat;  // nobs × g_pmh_m winner identities (folded 64→32-bit, for SIMD sim kernel)
// 16-bit packed winners (default kernel input): each 32-bit folded winner is
// XOR-folded to 16 bits.  Halves the (post-seq-drop dominant) winner array and
// lets the SIMD match kernel compare 32 lanes/AVX-512 op.  The extra 1/65536
// chance collision is absorbed by the baseline correction (re-estimated on the
// packed data).  g_win_bits selects which array the similarity kernel reads.
static std::vector<uint16_t> g_win16;
static std::vector<rb_winners::WinnerBlock> g_win8;
static bool g_win8_complete = true;
static int g_win_bits = 32;
static inline uint16_t fold_win16(uint32_t w) { return rabbit_pmh::fold16(w); }

static inline uint32_t pmh_match_bytes(size_t i, size_t j) {
  const size_t blocks = (size_t(g_pmh_m) + 63) / 64;
  // The masked kernel ignores both padding and genuinely empty registers.
  static const auto count = rb_winners::counter(false);
  return count(g_win8.data() + i * blocks, g_win8.data() + j * blocks, blocks);
}

// Baseline-corrected winner-match estimator.  At small k all contigs share
// nearly the same k-mer universe, so unrelated contigs already collide on a
// large fraction b0 of registers (the "globally common" winners).  This packs
// every real composition difference into the narrow band [b0, 1], crushing the
// dynamic range that label propagation needs.  We estimate b0 from the
// median winner-match over random — i.e. mostly unrelated — pairs) and rescale
//   s' = (s - b0) / (1 - b0)
// so the unrelated mode maps to ~0 and identical composition to ~1.
static double g_pmh_baseline = 0.0;       // estimated chance-collision baseline b0
// Precomputed reciprocals to replace per-pair divisions in the O(N²) hot loop
// with multiplications.  g_inv_pmh_m = 1/m (m constant); g_inv_one_minus_b0 =
// 1/(1-b0) (b0 constant after baseline estimation).  Refreshed when either set.
static double g_inv_pmh_m        = 0.0;   // 1.0 / g_pmh_m
static double g_inv_one_minus_b0 = 1.0;   // 1.0 / (1.0 - g_pmh_baseline)

// With >=3 input samples, graph weights use coverage only:
//   w = min(max(Spearman(i,j), 0), weighted_Jaccard_coverage(i,j)).
// Composition similarity selects candidate neighbours; it is not an edge term.
// With 1-2 input samples, average min/max ratios over informative coverage
// features, including both ordinary and MAPQ-filtered depth for BAM input.

// ── Assembly-graph (GFA) integration (feature #1) ───────────────────────────
// The assembler already computed which contigs are physically adjacent in the
// de Bruijn / string graph (GFA `L` links and `P` paths).  That adjacency is a
// very strong same-genome signal — independent of composition/abundance — yet
// almost every binner discards it.  We inject each GFA link as a high-weight
// edge directly into the similarity graph so label propagation can use it to
// rescue short / low-coverage / compositionally-atypical contigs.
//
// Edges are tagged by an out-of-range sComp sentinel (normal composition
// similarity is in [0,1]); the edge-score stage detects the sentinel and
// assigns a fixed weight g_gfa_weight, bypassing the depth-correlation gate
// (adjacent contigs need not co-vary in coverage to belong together).
static std::string g_gfa_file;                    // --gfa PATH ("" = disabled)
static double      g_gfa_weight = 0.90;           // --gfa-weight (0,1)
static constexpr StoredDistance GFA_SENTINEL = 2.0f;  // sComp marker for a GFA edge
static inline bool edge_is_gfa(StoredDistance sComp_v) { return sComp_v > 1.0f; }

// ── Soft assignment + per-contig confidence (feature #8) ────────────────────
// When --confidence is set we (a) add a Confidence column to members.tsv and
// (b) emit <prefix>.confidence.tsv with each large contig's assigned bin, the
// margin over its best alternative bin (0..1), and that runner-up bin — the
// uncertainty signal almost no binner exposes.  Indexed by large-contig id;
// recruited small contigs have no graph node and report NA.
static bool               g_emit_confidence = false;   // --confidence
static std::vector<float> g_node_confidence;           // [nobs]; <0 = N/A
static std::vector<size_t> g_node_second;              // [nobs]; SIZE_MAX = none
static std::vector<float> g_node_second_score;         // [nobs]

// ── MGE awareness (feature #2): circular / DTR contig detection ──────────────
// Plasmids, phages and complete small replicons frequently assemble as a single
// circular contig carrying a Direct Terminal Repeat (the assembler leaves the
// wrap-around overlap at both ends).  Detecting it (prefix[0:W] == suffix[L-W:L])
// flags likely complete mobile genetic elements / replicons — a class most
// binners mis-handle (they bin them into the dominant host bin or drop them).
// We emit <prefix>.mge.tsv (ContigName, Length, Circular, DTRlen, BinNum); host
// association can then be read off BinNum.  FASTA-only, O(window) per contig.
static bool   g_mge_scan    = false;   // --mge-scan
static size_t g_mge_dtr_min = 21;      // --mge-dtr-min : seed / min DTR length
static size_t g_mge_dtr_max = 1000;    // --mge-dtr-max : max DTR / search window
static std::vector<uint32_t> g_mge_dtr; // [nobs]; >0 = circular, value = DTR len

// Dual-coverage: when >0, append a unique-read (MAPQ>=g_dual_q) depth block as
// extra features alongside the all-read block (default --dual-depth=5).
static int    g_dual_q         = 0;
// Environment-variable helpers.
static const char *rb_getenv(const char *key) {
  const char *e = getenv(key);
  return (e && e[0]) ? e : nullptr;
}

// Per-edge coverage scoring has essentially uniform work (fixed sample count).
// Default to dynamic chunks of 256: schedule(dynamic, 1) spent more time in
// the OpenMP runtime than in Jaccard/corr, while static and larger dynamic
// chunks reuse a contig's coverage row. RABBIT_EDGE_SCHED={static,dynamic1,
// dynamic256,dynamic1024} selects omp schedule(runtime). This is NOT the
// Fusion-D tile-pair loop, which remains schedule(dynamic, 1).
static void rb_apply_edge_weight_schedule() {
  const char *e = rb_getenv("RABBIT_EDGE_SCHED");
  omp_sched_t kind = omp_sched_dynamic;
  int chunk = 256;
  if (e) {
    if (!std::strcmp(e, "static")) {
      kind = omp_sched_static;
      chunk = 0;
    } else if (!std::strcmp(e, "dynamic") || !std::strcmp(e, "dynamic1")) {
      kind = omp_sched_dynamic;
      chunk = 1;
    } else if (!std::strcmp(e, "dynamic256")) {
      kind = omp_sched_dynamic;
      chunk = 256;
    } else if (!std::strcmp(e, "dynamic1024")) {
      kind = omp_sched_dynamic;
      chunk = 1024;
    }
  }
  omp_set_schedule(kind, chunk);
}

static bool rb_env_wjac_bound_on() {
  const char *e = rb_getenv("RABBIT_WJAC_BOUND");
  return !e || e[0] != '0';
}

// Weighted-Jaccard abundance similarity on RAW per-sample depths (g_depth_raw),
// returns a value in [0,1] for the coverage edge weight.  Defined here (top
// of TU) so the graph edge-weight loops below can call it; data is filled in the
// sketch loop before the in-place Spearman rank transform.
static inline double cal_depth_wjac(size_t r1, size_t r2) {
  if (g_depth_raw.empty() || num_depth_samples == 0) return 0.0;
  const float *a = g_depth_raw.data() + r1 * num_depth_samples;
  const float *b = g_depth_raw.data() + r2 * num_depth_samples;
  const bool norm = !g_depth_colnorm.empty();
  double mn = 0.0, mx = 0.0;
  for (size_t i = 0; i < num_depth_samples; ++i) {
    double x = a[i], y = b[i];
    if (norm) { const double s = g_depth_colnorm[i]; x *= s; y *= s; }
    if (x < y) { mn += x; mx += y; } else { mn += y; mx += x; }
  }
  if (mx <= 0.0) return 0.0;
  return mn / mx;
}

// T_i on the same non-negative normalised coverage as cal_depth_wjac.
static void rebuild_depth_wjac_totals() {
  g_depth_wjac_tot.clear();
  if (g_depth_raw.empty() || num_depth_samples <= 0) return;
  const size_t S = (size_t)num_depth_samples;
  if (S == 0 || (g_depth_raw.size() % S) != 0) return;
  const size_t n = g_depth_raw.size() / S;
  g_depth_wjac_tot.assign(n, 0.0);
  const bool norm = !g_depth_colnorm.empty();
#pragma omp parallel for schedule(static)
  for (size_t r = 0; r < n; ++r) {
    const float *a = g_depth_raw.data() + r * S;
    double t = 0.0;
    for (size_t s = 0; s < S; ++s) {
      double x = (double)a[s];
      if (norm) x *= g_depth_colnorm[s];
      if (x > 0.0) t += x;
    }
    g_depth_wjac_tot[r] = t;
  }
}

// Jaccard of non-negative vectors satisfies
//   J_ij <= min(T_i, T_j) / max(T_i, T_j).

static inline bool wjac_total_bound_rejects(size_t i, size_t j) {
  if (!g_wjac_bound_on) return false;
  const double ti = g_depth_wjac_tot[i];
  const double tj = g_depth_wjac_tot[j];
  if (!(ti > 0.0) || !(tj > 0.0)) return true;  // all-zero → J = 0
  const double lo = ti < tj ? ti : tj;
  const double hi = ti < tj ? tj : ti;
  // lo/hi < τ_adj  ⇔  lo < hi * τ_adj  (both positive; no per-edge division)
  return lo < hi * g_wjac_bound_cut_adj;
}

static void prepare_coverage_edge_scoring() {
  g_wjac_bound_on = rb_env_wjac_bound_on() && !low_sample_coverage();
  rebuild_depth_wjac_totals();
  if (g_wjac_bound_on && g_depth_wjac_tot.empty()) g_wjac_bound_on = false;
  const double cut = g_wjac_bound_on ? min_edge_weight : 0.0;
  g_wjac_bound_cut_adj = (cut > 0.0) ? (cut * (1.0 - 1e-6) - 1e-12) : 0.0;
  if (!(g_wjac_bound_cut_adj > 0.0)) g_wjac_bound_on = false;
  rb_apply_edge_weight_schedule();
}

#include "impl/rb_coverage.h"

static inline double cal_depth_mean_ratio(size_t r1, size_t r2) {
  if (g_depth_raw.empty()) return 0.0;
  const float *a = g_depth_raw.data() + r1 * num_depth_samples;
  const float *b = g_depth_raw.data() + r2 * num_depth_samples;
  // Per-feature normalization cancels within each min/max ratio. The input
  // sample count selects this path; all available coverage columns contribute.
  return rb_mean_coverage_ratio(num_depth_samples,
      [&](size_t s) { return (double)a[s]; },
      [&](size_t s) { return (double)b[s]; });
}

// Fast Pearson-on-ranks for two LARGE contigs via the precomputed unit vectors:
// corr(i,j) == Σ_k u_i[k]·u_j[k] (g_depth_unit holds centered+L2-normalised rank
// rows).  Pure FMA dot product — no per-element division, no per-pair sqrt — and
// auto-vectorises.  Falls back to the Welford cal_depth_corr when the unit cache
// is absent (e.g. centroid/small-contig variants build their own unit vectors).
static inline double depth_corr_fast(size_t i, size_t j) {
  if (g_depth_unit.empty()) return cal_depth_corr(i, j);
  const float *a = g_depth_unit.data() + i * num_depth_samples;
  const float *b = g_depth_unit.data() + j * num_depth_samples;
  const size_t S = num_depth_samples;
  size_t k = 0;
  double s = 0.0;
#if defined(__AVX512F__)
  // Two float FMA accumulators (16 lanes each) for ILP, then one horizontal
  // reduce — same pattern as k4_cosine_sim.  Unit rows are L2-normalised so the
  // dot lies in [-1,1]; float accumulation error (~S·1e-7) is far below the
  // edge-weight granularity.  S < 16 skips this entirely
  // and uses the scalar double tail below, unchanged.
  __m512 acc0 = _mm512_setzero_ps(), acc1 = _mm512_setzero_ps();
  for (; k + 32 <= S; k += 32) {
    acc0 = _mm512_fmadd_ps(_mm512_loadu_ps(a + k),      _mm512_loadu_ps(b + k),      acc0);
    acc1 = _mm512_fmadd_ps(_mm512_loadu_ps(a + k + 16), _mm512_loadu_ps(b + k + 16), acc1);
  }
  for (; k + 16 <= S; k += 16)
    acc0 = _mm512_fmadd_ps(_mm512_loadu_ps(a + k), _mm512_loadu_ps(b + k), acc0);
  if (k > 0) s = (double)_mm512_reduce_add_ps(_mm512_add_ps(acc0, acc1));
#elif defined(__AVX2__)
  // AVX2 fallback: two 8-lane accumulators (mul+add; no FMA dependency so it
  // works on plain AVX2 hosts).  S < 8 skips this and uses the scalar tail.
  __m256 acc0 = _mm256_setzero_ps(), acc1 = _mm256_setzero_ps();
  for (; k + 16 <= S; k += 16) {
    acc0 = _mm256_add_ps(acc0, _mm256_mul_ps(_mm256_loadu_ps(a + k),     _mm256_loadu_ps(b + k)));
    acc1 = _mm256_add_ps(acc1, _mm256_mul_ps(_mm256_loadu_ps(a + k + 8), _mm256_loadu_ps(b + k + 8)));
  }
  for (; k + 8 <= S; k += 8)
    acc0 = _mm256_add_ps(acc0, _mm256_mul_ps(_mm256_loadu_ps(a + k), _mm256_loadu_ps(b + k)));
  if (k > 0) {
    __m256 v8 = _mm256_add_ps(acc0, acc1);
    __m128 lo = _mm_add_ps(_mm256_castps256_ps128(v8), _mm256_extractf128_ps(v8, 1));
    lo = _mm_add_ps(lo, _mm_movehl_ps(lo, lo));
    lo = _mm_add_ss(lo, _mm_shuffle_ps(lo, lo, 0x1));
    s = (double)_mm_cvtss_f32(lo);
  }
#endif
  for (; k < S; ++k) s += (double)a[k] * (double)b[k];
  return s;
}

// Vectorised float dot of two unit (centered+L2-normalised) rows of length S.
// Used by the abundance-first prune in the O(N²/2) graph pass, evaluated for
// EVERY candidate pair, so vectorising it is the single biggest pair-pass win on
// many-sample data.  Float accumulation differs slightly with SIMD reduction;
// the caller therefore keeps a 1e-4 conservative margin around the exact prune
// bound to absorb that round-off.
static inline float unit_dot_f(const float *__restrict__ a,
                               const float *__restrict__ b, uint32_t S) {
  uint32_t k = 0;
  float r = 0.0f;
#if defined(__AVX512F__)
  __m512 acc0 = _mm512_setzero_ps(), acc1 = _mm512_setzero_ps();
  for (; k + 32 <= S; k += 32) {
    acc0 = _mm512_fmadd_ps(_mm512_loadu_ps(a + k),      _mm512_loadu_ps(b + k),      acc0);
    acc1 = _mm512_fmadd_ps(_mm512_loadu_ps(a + k + 16), _mm512_loadu_ps(b + k + 16), acc1);
  }
  for (; k + 16 <= S; k += 16)
    acc0 = _mm512_fmadd_ps(_mm512_loadu_ps(a + k), _mm512_loadu_ps(b + k), acc0);
  // Keep a non-multiple-of-16 tail in SIMD instead of dropping back to a
  // dependency-chained scalar loop for every candidate pair.  Masked loads do
  // not access beyond the row and zero inactive lanes.
  if (k < S) {
    const uint32_t rem = S - k;  // 1..15 (the full vectors were consumed above)
    const __mmask16 mask = (__mmask16)((1u << rem) - 1u);
    const __m512 va = _mm512_maskz_loadu_ps(mask, a + k);
    const __m512 vb = _mm512_maskz_loadu_ps(mask, b + k);
    acc0 = _mm512_fmadd_ps(va, vb, acc0);
    k = S;
  }
  if (k > 0) r = _mm512_reduce_add_ps(_mm512_add_ps(acc0, acc1));
#elif defined(__AVX2__)
  __m256 acc0 = _mm256_setzero_ps(), acc1 = _mm256_setzero_ps();
  for (; k + 16 <= S; k += 16) {
    acc0 = _mm256_add_ps(acc0, _mm256_mul_ps(_mm256_loadu_ps(a + k),     _mm256_loadu_ps(b + k)));
    acc1 = _mm256_add_ps(acc1, _mm256_mul_ps(_mm256_loadu_ps(a + k + 8), _mm256_loadu_ps(b + k + 8)));
  }
  for (; k + 8 <= S; k += 8)
    acc0 = _mm256_add_ps(acc0, _mm256_mul_ps(_mm256_loadu_ps(a + k), _mm256_loadu_ps(b + k)));
  if (k > 0) {
    __m256 v8 = _mm256_add_ps(acc0, acc1);
    __m128 lo = _mm_add_ps(_mm256_castps256_ps128(v8), _mm256_extractf128_ps(v8, 1));
    lo = _mm_add_ps(lo, _mm_movehl_ps(lo, lo));
    lo = _mm_add_ss(lo, _mm_shuffle_ps(lo, lo, 0x1));
    r = _mm_cvtss_f32(lo);
  }
#endif
  for (; k < S; ++k) r += a[k] * b[k];
  return r;
}

#if defined(__AVX512F__)
// Preloaded left-hand side for the common short abundance rows.  The four
// cases below intentionally reproduce unit_dot_f's accumulator assignment and
// horizontal-reduction order exactly; only the repeated loads of row `a` and
// the generic loop bookkeeping are removed.  Used in small batches so these
// registers are not kept live across the much larger PMH/heap-update kernel.
struct UnitDotLeft64 {
  __m512 a0, a1, a2, a3;
  __mmask16 tail;
  uint8_t kind;  // 1:16..31, 2:32..47, 3:48..63, 4:64
};

static inline bool unit_dot_left64_init(UnitDotLeft64 &p,
                                        const float *__restrict__ a,
                                        uint32_t S) {
  if (S < 16 || S > 64) return false;
  p.a0 = _mm512_loadu_ps(a);
  p.a1 = p.a2 = p.a3 = _mm512_setzero_ps();
  p.tail = 0;
  if (S < 32) {
    p.kind = 1;
    const uint32_t rem = S - 16;
    if (rem) {
      p.tail = (__mmask16)((1u << rem) - 1u);
      p.a1 = _mm512_maskz_loadu_ps(p.tail, a + 16);
    }
  } else if (S < 48) {
    p.kind = 2;
    p.a1 = _mm512_loadu_ps(a + 16);
    const uint32_t rem = S - 32;
    if (rem) {
      p.tail = (__mmask16)((1u << rem) - 1u);
      p.a2 = _mm512_maskz_loadu_ps(p.tail, a + 32);
    }
  } else if (S < 64) {
    p.kind = 3;
    p.a1 = _mm512_loadu_ps(a + 16);
    p.a2 = _mm512_loadu_ps(a + 32);
    const uint32_t rem = S - 48;
    if (rem) {
      p.tail = (__mmask16)((1u << rem) - 1u);
      p.a3 = _mm512_maskz_loadu_ps(p.tail, a + 48);
    }
  } else {
    p.kind = 4;
    p.a1 = _mm512_loadu_ps(a + 16);
    p.a2 = _mm512_loadu_ps(a + 32);
    p.a3 = _mm512_loadu_ps(a + 48);
  }
  return true;
}

static inline float unit_dot_f_left64(const UnitDotLeft64 &p,
                                      const float *__restrict__ b) {
  __m512 acc0 = _mm512_setzero_ps(), acc1 = _mm512_setzero_ps();
  acc0 = _mm512_fmadd_ps(p.a0, _mm512_loadu_ps(b), acc0);
  if (p.kind == 1) {
    if (p.tail)
      acc0 = _mm512_fmadd_ps(
          p.a1, _mm512_maskz_loadu_ps(p.tail, b + 16), acc0);
  } else {
    acc1 = _mm512_fmadd_ps(p.a1, _mm512_loadu_ps(b + 16), acc1);
    if (p.kind == 2) {
      if (p.tail)
        acc0 = _mm512_fmadd_ps(
            p.a2, _mm512_maskz_loadu_ps(p.tail, b + 32), acc0);
    } else {
      acc0 = _mm512_fmadd_ps(p.a2, _mm512_loadu_ps(b + 32), acc0);
      if (p.kind == 3) {
        if (p.tail)
          acc0 = _mm512_fmadd_ps(
              p.a3, _mm512_maskz_loadu_ps(p.tail, b + 48), acc0);
      } else {
        acc1 = _mm512_fmadd_ps(p.a3, _mm512_loadu_ps(b + 48), acc1);
      }
    }
  }
  return _mm512_reduce_add_ps(_mm512_add_ps(acc0, acc1));
}
#endif

#if defined(__AVX512VNNI__) && defined(__AVX512BW__)
// Exact dot product of two signed int8 rows using VNNI's unsigned×signed
// instruction. Biasing the left row by 128 makes it unsigned; subtracting
// 128*sum(right) restores the signed dot. `stride` is padded to 64 bytes.
static inline int32_t unit_dot_q8_vnni(const int8_t *__restrict__ a,
                                       const int8_t *__restrict__ b,
                                       size_t stride, int32_t bsum) {
  __m512i acc = _mm512_setzero_si512();
  const __m512i bias = _mm512_set1_epi8((char)0x80);
  for (size_t k = 0; k < stride; k += 64) {
    const __m512i av = _mm512_loadu_si512((const void *)(a + k));
    const __m512i bv = _mm512_loadu_si512((const void *)(b + k));
    const __m512i au = _mm512_add_epi8(av, bias);
    acc = _mm512_dpbusd_epi32(acc, au, bv);
  }
  const int32_t biased = _mm512_reduce_add_epi32(acc);
  return biased - 128 * bsum;
}
#endif

static inline double depth_edge_term(size_t i, size_t j, bool &ok) {
  ok = true;
  if (low_sample_coverage()) return cal_depth_mean_ratio(i, j);
  const double corr = depth_corr_fast(i, j);
  if (!std::isfinite(corr) || corr < -0.3) { ok = false; return 0.0; }
  const double wj = cal_depth_wjac(i, j);
  return std::isfinite(wj) ? std::min(std::max(corr, 0.0), std::clamp(wj, 0.0, 1.0)) : 0.0;
}

// PMH selects neighbours. Coverage determines the edge weight.
static inline double depth_graph_raw_weight(size_t i, size_t j,
                                           StoredDistance composition) {
  if (num_depth_samples == 0) return (double)composition;
  bool ok;
  const double depth = depth_edge_term(i, j, ok);
  if (!ok) return 0.0;
  return depth;
}

static inline StoredDistance rb_apply_depth_weight(double w) {
  if (num_depth_samples > 0 &&
      (!std::isfinite(w) || w < (double)min_edge_weight)) return 0.0f;
  return (StoredDistance)w;
}

static inline StoredDistance depth_graph_edge_score(size_t i, size_t j,
                                                    StoredDistance composition) {
  // Bound is applied here (post mutual top-N), never during PMH heap selection.
  if (num_depth_samples > 0 && wjac_total_bound_rejects(i, j)) return 0.0f;
  double w = depth_graph_raw_weight(i, j, composition);
  return rb_apply_depth_weight(w);
}

#ifdef RB_TEST_HOOKS
// Edge regression tests inspect weights before the LPA clamp.
static void dump_coverage_edge_scores(const Graph &g) {
  if (num_depth_samples == 0) return;
  const char *path = rb_getenv("RB_PAIR_DUMP");
  if (!path || !*path) return;
  FILE *f = fopen(path, "w");
  if (!f) {
    cerr << "[Warn] RB_PAIR_DUMP: cannot open " << path << "\n";
    return;
  }
  fprintf(f, "name_i\tname_j\tsComp\tdterm\tok\trho\tJcov\tweight\tAmean\n");
  for (size_t e = 0; e < g.from.size(); ++e) {
    if (edge_is_gfa(g.sComp[e])) continue;
    const size_t i = g.from[e], j = g.to[e];
    if (i >= contig_names.size() || j >= contig_names.size()) continue;
    bool ok = true;
    const double undefined = std::numeric_limits<double>::quiet_NaN();
    const double d = depth_edge_term(i, j, ok);
    fprintf(f, "%s\t%s\t%.9g\t%.9g\t%d\t%.9g\t%.9g\t%.9g\t%.9g\n",
            contig_names[i].c_str(), contig_names[j].c_str(),
            (double)g.sComp[e], d, ok ? 1 : 0,
            low_sample_coverage() ? undefined : depth_corr_fast(i, j),
            cal_depth_wjac(i, j), (double)g.edgeScore[e],
            low_sample_coverage() ? cal_depth_mean_ratio(i, j) : undefined);
  }
  fclose(f);
  verbose_message("RB_PAIR_DUMP: wrote %zu candidate pairs to %s\n",
                  g.from.size(), path);
}

#endif

static bool rb_use_win16() {
  const char *bits = getenv("RABBIT_WIN_BITS");
  return !bits || atoi(bits) == 16;
}

static inline void rb_release_scratch_pages() {
#ifdef __GLIBC__
  // Pool workers survive stage transitions. Give unused arena pages back
  // at those boundaries, never from an inner loop or from every worker.
  malloc_trim(0);
#endif
}

// Env-gated coarse phase timer.
static inline void rb_phase(const char *label) {
  static const bool on = (getenv("RB_TIMING") != nullptr);
  if (!on) return;
  static std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  double ms = std::chrono::duration<double, std::milli>(
                  std::chrono::steady_clock::now() - t0).count();
  long rss_mb = 0, hwm_mb = 0;
  if (FILE *f = fopen("/proc/self/status", "r")) {
    char ln[256];
    while (fgets(ln, sizeof(ln), f)) {
      long kb;
      if (sscanf(ln, "VmRSS: %ld kB", &kb) == 1) rss_mb = kb / 1024;
      else if (sscanf(ln, "VmHWM: %ld kB", &kb) == 1) hwm_mb = kb / 1024;
    }
    fclose(f);
  }
  fprintf(stderr, "[RB_TIMING] %-28s %8.1f ms   RSS=%ldMB peak=%ldMB\n",
          label, ms, rss_mb, hwm_mb);
}

static inline uint32_t pmh_match_count(const uint32_t *__restrict__ a,
                                       const uint32_t *__restrict__ b, uint32_t m) {
  uint32_t cnt = 0;
  uint32_t k = 0;
#if defined(__AVX512F__)
  // Count lanes where a==b AND a!=0 (a==0 is the unset-winner sentinel).
  // Four independent vector accumulators: each iteration produces a compare
  // mask and folds it into the accumulator with a single masked vpaddd, so the
  // per-step kmask→GPR(KMOVW)→POPCNT→add dependency chain of the scalar-popcount
  // variant is removed.  Counts stay in vector lanes until one horizontal
  // reduction at the end.  Result is the identical integer match count.
  const __m512i vzero = _mm512_setzero_si512();
  const __m512i vone  = _mm512_set1_epi32(1);
  __m512i acc0 = vzero, acc1 = vzero, acc2 = vzero, acc3 = vzero;
  for (; k + 64 <= m; k += 64) {
    __m512i va0 = _mm512_loadu_si512((const __m512i *)(a + k));
    __m512i vb0 = _mm512_loadu_si512((const __m512i *)(b + k));
    __m512i va1 = _mm512_loadu_si512((const __m512i *)(a + k + 16));
    __m512i vb1 = _mm512_loadu_si512((const __m512i *)(b + k + 16));
    __m512i va2 = _mm512_loadu_si512((const __m512i *)(a + k + 32));
    __m512i vb2 = _mm512_loadu_si512((const __m512i *)(b + k + 32));
    __m512i va3 = _mm512_loadu_si512((const __m512i *)(a + k + 48));
    __m512i vb3 = _mm512_loadu_si512((const __m512i *)(b + k + 48));
    __mmask16 h0 = _mm512_cmpeq_epi32_mask(va0, vb0) & _mm512_cmpneq_epi32_mask(va0, vzero);
    __mmask16 h1 = _mm512_cmpeq_epi32_mask(va1, vb1) & _mm512_cmpneq_epi32_mask(va1, vzero);
    __mmask16 h2 = _mm512_cmpeq_epi32_mask(va2, vb2) & _mm512_cmpneq_epi32_mask(va2, vzero);
    __mmask16 h3 = _mm512_cmpeq_epi32_mask(va3, vb3) & _mm512_cmpneq_epi32_mask(va3, vzero);
    acc0 = _mm512_mask_add_epi32(acc0, h0, acc0, vone);
    acc1 = _mm512_mask_add_epi32(acc1, h1, acc1, vone);
    acc2 = _mm512_mask_add_epi32(acc2, h2, acc2, vone);
    acc3 = _mm512_mask_add_epi32(acc3, h3, acc3, vone);
  }
  for (; k + 16 <= m; k += 16) {
    __m512i va = _mm512_loadu_si512((const __m512i *)(a + k));
    __m512i vb = _mm512_loadu_si512((const __m512i *)(b + k));
    __mmask16 h = _mm512_cmpeq_epi32_mask(va, vb) & _mm512_cmpneq_epi32_mask(va, vzero);
    acc0 = _mm512_mask_add_epi32(acc0, h, acc0, vone);
  }
  acc0 = _mm512_add_epi32(_mm512_add_epi32(acc0, acc1),
                          _mm512_add_epi32(acc2, acc3));
  cnt = (uint32_t)_mm512_reduce_add_epi32(acc0);
#elif defined(__AVX2__)
  // AVX2 fallback: compare 8×uint32 per step.  cmpeq yields 0xFFFFFFFF (= -1) in
  // matching lanes; AND with NOT(a==0) excludes the unset-winner sentinel, then
  // subtract (−(−1)=+1) into an int32 accumulator.  Bit-identical match count.
  const __m256i vzero = _mm256_setzero_si256();
  __m256i acc = vzero;
  for (; k + 8 <= m; k += 8) {
    __m256i va = _mm256_loadu_si256((const __m256i *)(a + k));
    __m256i vb = _mm256_loadu_si256((const __m256i *)(b + k));
    __m256i eq = _mm256_cmpeq_epi32(va, vb);            // -1 where a==b
    __m256i nz = _mm256_cmpeq_epi32(va, vzero);         // -1 where a==0
    acc = _mm256_sub_epi32(acc, _mm256_andnot_si256(nz, eq));
  }
  __m128i s128 = _mm_add_epi32(_mm256_castsi256_si128(acc),
                               _mm256_extracti128_si256(acc, 1));
  s128 = _mm_add_epi32(s128, _mm_shuffle_epi32(s128, _MM_SHUFFLE(1, 0, 3, 2)));
  s128 = _mm_add_epi32(s128, _mm_shuffle_epi32(s128, _MM_SHUFFLE(2, 3, 0, 1)));
  cnt = (uint32_t)_mm_cvtsi128_si32(s128);
#endif
  // Both arrays are valid through m. Evaluate both predicates so a
  // portable build can count independent matches without short-circuiting.
#pragma omp simd reduction(+ : cnt)
  for (uint32_t i = k; i < m; ++i)
    cnt += uint32_t(a[i] != 0) & uint32_t(a[i] == b[i]);
  return cnt;
}

// 16-bit winner-match count (mirrors pmh_match_count for the packed array):
// counts lanes where a==b AND a!=0 (0 = unset-winner sentinel).
static inline uint32_t pmh_match_count16(const uint16_t *__restrict__ a,
                                         const uint16_t *__restrict__ b,
                                         uint32_t m) {
  uint32_t cnt = 0, k = 0;
#if defined(__AVX512BW__)
  const __m512i vz = _mm512_setzero_si512();
  for (; k + 32 <= m; k += 32) {
    __m512i va = _mm512_loadu_si512((const void *)(a + k));
    __m512i vb = _mm512_loadu_si512((const void *)(b + k));
    __mmask32 eq = _mm512_cmpeq_epi16_mask(va, vb);
    __mmask32 nz = _mm512_cmpneq_epi16_mask(va, vz);
    cnt += (uint32_t)__builtin_popcount((unsigned)(eq & nz));
  }
  // Masked tail (m = 500 leaves 20 lanes): one masked compare instead of a
  // 20-iteration scalar loop.  Masked loads never touch bytes beyond m.
  if (k < m) {
    const __mmask32 tail = (__mmask32)((1u << (m - k)) - 1u);
    __m512i va = _mm512_maskz_loadu_epi16(tail, (const void *)(a + k));
    __m512i vb = _mm512_maskz_loadu_epi16(tail, (const void *)(b + k));
    __mmask32 eq = _mm512_mask_cmpeq_epi16_mask(tail, va, vb);
    __mmask32 nz = _mm512_mask_cmpneq_epi16_mask(tail, va, vz);
    cnt += (uint32_t)__builtin_popcount((unsigned)(eq & nz));
    k = m;
  }
#elif defined(__AVX2__)
  const __m256i vz = _mm256_setzero_si256();
  __m256i acc = vz;
  for (; k + 16 <= m; k += 16) {
    __m256i va = _mm256_loadu_si256((const __m256i *)(a + k));
    __m256i vb = _mm256_loadu_si256((const __m256i *)(b + k));
    __m256i eq = _mm256_cmpeq_epi16(va, vb);
    __m256i nz = _mm256_cmpeq_epi16(va, vz);         // -1 where a==0
    acc = _mm256_sub_epi16(acc, _mm256_andnot_si256(nz, eq));
  }
  // horizontal sum of 16 int16 lanes (counts ≤ 16 per lane block, no overflow
  // across the ≤ m/16 iterations because we widen below)
  alignas(32) int16_t tmp[16];
  _mm256_store_si256((__m256i *)tmp, acc);
  for (int t = 0; t < 16; ++t) cnt += (uint32_t)tmp[t];
#endif
  // Both arrays are valid through m. Evaluate both predicates so a
  // portable build can count independent matches without short-circuiting.
#pragma omp simd reduction(+ : cnt)
  for (uint32_t i = k; i < m; ++i)
    cnt += uint32_t(a[i] != 0) & uint32_t(a[i] == b[i]);
  return cnt;
}

// Apply the baseline correction + clamp to a raw winner-match count → sim.
// Shared by the 32-bit and 16-bit similarity paths so both stretch identically.
static inline double pmh_sv_from_count(uint32_t cnt) {
  double j = (double)cnt * g_inv_pmh_m;
  if (g_pmh_baseline > 0.0 && g_pmh_baseline < 1.0) {
    j = (j - g_pmh_baseline) * g_inv_one_minus_b0;
    if (j < 0.0) j = 0.0;
  }
  if (j > 1.0 - 1e-6) j = 1.0 - 1e-6;
  return j;
}

// Winner-match fraction in [0,1].  Kept for callers that want it directly;
// uses the precomputed reciprocal when m matches the global sketch size.
static inline double pmh_match_frac(const uint32_t *__restrict__ a,
                                    const uint32_t *__restrict__ b, uint32_t m) {
  const uint32_t cnt = pmh_match_count(a, b, m);
  return (m == g_pmh_m && g_inv_pmh_m > 0.0) ? (cnt * g_inv_pmh_m)
                                             : (double)cnt / (double)m;
}

static inline double pmh_sim_rows(const uint32_t *__restrict__ a,
                                  const uint32_t *__restrict__ b, uint32_t m) {
  // count→fraction via precomputed 1/m (no division in the hot loop).
  double j = (double)pmh_match_count(a, b, m) * g_inv_pmh_m;
  // Baseline correction: stretch [b0, 1] → [0, 1] so composition differences
  // regain dynamic range (analogous to b-bit MinHash's (p-2^-b)/(1-2^-b)).
  // Multiply by precomputed 1/(1-b0) instead of dividing.
  if (g_pmh_baseline > 0.0 && g_pmh_baseline < 1.0) {
    j = (j - g_pmh_baseline) * g_inv_one_minus_b0;
    if (j < 0.0) j = 0.0;
  }
  // Clamp into (0, 1): downstream label propagation evaluates LOG(1 - sim).
  if (j > 1.0 - 1e-6) j = 1.0 - 1e-6;
  return j;
}

// Estimate the chance-collision baseline b0 = median raw winner-match over
// random (mostly unrelated) contig pairs.  With ~10^3 genomes the chance two
// random contigs share a genome is <1%, so the median is firmly the unrelated
// mode. Cheap (sampled), called once before graph construction.
static double estimate_pmh_baseline(size_t nobs) {
  if (nobs < 4) return 0.0;
  const size_t NP = 30000;
  std::vector<float> vals;
  vals.reserve(NP);
  std::mt19937_64 rng(0x9E3779B97F4A7C15ULL);
  std::uniform_int_distribution<size_t> uni(0, nobs - 1);
  for (size_t s = 0; s < NP; ++s) {
    size_t i = uni(rng), j = uni(rng);
    if (i == j) continue;
    if (g_win_bits == 8) {
      vals.push_back(float(double(pmh_match_bytes(i, j)) * g_inv_pmh_m));
    } else if (g_win_bits == 16) {
      if (g_pmh_m == 0) continue;
      const uint16_t *a = g_win16.data() + i * g_pmh_m;
      const uint16_t *b = g_win16.data() + j * g_pmh_m;
      vals.push_back((float)((double)pmh_match_count16(a, b, g_pmh_m) * g_inv_pmh_m));
    } else {
      if (g_pmh_m == 0) continue;
      const uint32_t *a = g_win_flat.data() + i * g_pmh_m;
      const uint32_t *b = g_win_flat.data() + j * g_pmh_m;
      vals.push_back((float)pmh_match_frac(a, b, g_pmh_m));
    }
  }
  if (vals.empty()) return 0.0;
  std::nth_element(vals.begin(), vals.begin() + vals.size() / 2, vals.end());
  return (double)vals[vals.size() / 2];
}

static inline double graph_sim(size_t i, size_t j) {
  if (g_win_bits == 8)
    return pmh_sv_from_count(pmh_match_bytes(i, j));
  if (g_win_bits == 16) {
    const uint16_t *a = g_win16.data() + (size_t)i * g_pmh_m;
    const uint16_t *b = g_win16.data() + (size_t)j * g_pmh_m;
    return pmh_sv_from_count(pmh_match_count16(a, b, g_pmh_m));
  }
  const uint32_t *a = g_win_flat.data() + (size_t)i * g_pmh_m;
  const uint32_t *b = g_win_flat.data() + (size_t)j * g_pmh_m;
  return pmh_sim_rows(a, b, g_pmh_m);
}

// The sketch and the projection consume exactly the same raw observations.
static size_t collect_fourmers(const char *seq, size_t len, std::vector<uint64_t> &scratch,
                               uint64_t (&base_cnt)[4], rb_marker::Counts &counts) {
  constexpr size_t NB = rabbit_pmh::words;
  scratch.assign(NB, 0);
  size_t total = 0;
  int valid = 0;
  uint8_t word = 0;
  for (size_t i = 0; i < len; ++i) {
    const uint8_t b = rabbit_pmh::RB_BASE_ENC_LUT[(uint8_t)seq[i]];
    if (b == 255) { valid = 0; continue; }
    ++base_cnt[b];
    word = uint8_t((word << 2) | b);
    if (++valid >= 4) { ++scratch[rabbit_pmh::canonical_key[word]]; ++total; }
  }
  size_t i = 0;
  for (size_t key = 0; key < NB; ++key)
    if (rabbit_pmh::canonical_key[key] == key) counts[i++] = float(scratch[key]);
  return total;
}

static rb_marker::CountRow short_counts(const char *seq, size_t len) {
  static thread_local std::vector<uint64_t> scratch;
  uint64_t bases[4] = {};
  auto row = std::make_unique<rb_marker::Counts>();
  collect_fourmers(seq, len, scratch, bases, *row);
  return row;
}

// Build a weighted ProbMinHash4 sketch for one contig and copy its
// winner-identity array into out_winners[0..m). Canonical k-mer frequencies
// are divided by their contig-specific background probabilities by default.
// The resulting sketch represents the weighted small-k composition spectrum.
// `scratch` is a caller
// owned reusable buffer (avoids per-contig reallocation in the parallel loop).
// out_winners32: folded 32-bit winners (for SIMD pmh_match_frac kernel)
static const rabbit_pmh::Table *pmh_table(uint32_t m, uint64_t seed) {
  static const rabbit_pmh::Table unit(m, seed);
  return unit.width == m && unit.seed == seed ? &unit : nullptr;
}

static void build_pmh_winners(const char *seq, size_t len, int k, uint32_t m,
                              uint64_t seed, uint32_t *out_winners32,
                              std::vector<uint64_t> &scratch,
                              rb_marker::Counts &counts, uint8_t *out_codes = nullptr) {
  // Thread-local pooled sketch: reuse one ProbMinHash4 per worker thread across
  // all contigs instead of constructing/destroying one per contig.  This removes
  // the per-contig register/winner/permutation malloc+free (and the allocator
  // contention it causes under OpenMP) on the hot parallel sketch loop — the
  // thread-local-pool pattern RabbitTClust uses for its sketch buffers.  reset()
  // restores the exact fresh-construction state, so results are unchanged.
  static thread_local std::unique_ptr<Sketch::ProbMinHash4> tl_pmh;
  static thread_local uint32_t tl_m = 0;
  static thread_local int      tl_k = 0;
  static thread_local uint64_t tl_seed = 0;
  // Larger sketches use the same generator without a table.
  const auto *table = m <= 2048 ? pmh_table(m, seed) : nullptr;
  rabbit_pmh::Weights weights{};
  if (!table && (!tl_pmh || tl_m != m || tl_k != k || tl_seed != seed)) {
    tl_pmh.reset(new Sketch::ProbMinHash4(m, k, seed));
    tl_m = m; tl_k = k; tl_seed = seed;
  } else if (!table) {
    tl_pmh->reset();
  }
  auto add = [&](uint64_t key, double weight) {
    if (table) weights[key] = weight;
    else tl_pmh->addHash(key, weight);
  };
  if (len >= g_pmh_k) {
    constexpr size_t NB = rabbit_pmh::words;
    uint64_t base_cnt[4] = {};
    const size_t total = collect_fourmers(seq, len, scratch, base_cnt, counts);
    if (total) {
      // E(v) = P(v) + 1_{v != rc(v)} P(rc(v)), matching canonical counts.
      const size_t vb = base_cnt[0]+base_cnt[1]+base_cnt[2]+base_cnt[3];
      double p[4];
      for (int b = 0; b < 4; ++b) p[b] = vb > 0 ? (double)base_cnt[b]/(double)vb : 0.25;
      const double inv = 1.0 / (double)total;
      for (uint64_t v = 0; v < NB; ++v) {
        if (!scratch[v]) continue;
        double p_fwd = 1.0, p_rev = 1.0;
        uint64_t code = v;
        uint64_t rc = 0;
        for (int pos = 0; pos < k; ++pos) {
          const uint8_t b = (uint8_t)(code & 3u);
          p_fwd *= p[b];
          p_rev *= p[3u - b];
          rc = (rc << 2) | (uint64_t)(3u - b);
          code >>= 2;
        }
        const double obs_f = (double)scratch[v] * inv;
        // Canonical counts already collapse x and rc(x) into one bucket.
        // Palindromes (x == rc(x)) must not be charged twice.
        const double exp_f = p_fwd + ((rc == v) ? 0.0 : p_rev);
        const double w = (exp_f > 1e-14) ? obs_f / exp_f : 0.0;
        if (w > 0.0) add(v, w);
      }
    }
  }
  if (table) {
    if (out_codes) table->evaluate_bytes(weights, out_codes);
    else table->evaluate(weights, out_winners32, nullptr);
    return;
  }
  Sketch::ProbMinHash4 &pmh = *tl_pmh;
  const uint64_t *w64 = pmh.getWinners();
  for (uint32_t r = 0; r < m; ++r) {
    uint64_t h = w64[r];
    // Fold 64→32 for the fast SIMD pairwise kernel.
    out_winners32[r] = (uint32_t)(h ^ (h >> 32));
  }
}

// ── OMP reduction operators (must be visible before parallel loops) ───────
#pragma omp declare reduction (merge_size_t : std::vector<size_t> : omp_out.insert(omp_out.end(), omp_in.begin(), omp_in.end()) )
#pragma omp declare reduction (merge_graphnode : std::vector<GraphNodeId> : omp_out.insert(omp_out.end(), omp_in.begin(), omp_in.end()) )
#pragma omp declare reduction (merge_dist : std::vector<Distance> : omp_out.insert(omp_out.end(), omp_in.begin(), omp_in.end()) )
#pragma omp declare reduction (merge_storeddist : std::vector<StoredDistance> : omp_out.insert(omp_out.end(), omp_in.begin(), omp_in.end()) )


// ── GFA assembly-graph edge injection (feature #1) ──────────────────────────
// Parse an assembler GFA (segments S, links L, paths P) and append each contig
// adjacency as a high-weight edge to the similarity graph `g`.  Segment names
// are matched to LARGE-contig indices [0, nobs) via contig_names (links that
// touch a length-filtered / unknown contig are skipped).  Edges are tagged with
// the GFA_SENTINEL sComp so the edge-score stage gives them a fixed weight and
// skips the depth gate.  Streaming line parse, O(links) hash lookups; runs once.
static size_t inject_gfa_edges(Graph &g) {
  if (g_gfa_file.empty()) return 0;
  std::ifstream in(g_gfa_file);
  if (!in) {
    cerr << "[Warn] --gfa: cannot open " << g_gfa_file << " (skipping)\n";
    return 0;
  }
  const size_t nlarge = contig_names.size();
  phmap::flat_hash_map<std::string, uint32_t> name2idx;
  name2idx.reserve(nlarge * 2);
  for (size_t i = 0; i < nlarge; ++i) name2idx.emplace(contig_names[i], (uint32_t)i);

  // Collect unique undirected pairs as packed (lo<<32 | hi), lo<hi.
  std::vector<uint64_t> pairs;
  pairs.reserve(1u << 16);
  auto add_pair = [&](uint32_t a, uint32_t b) {
    if (a == b) return;
    uint32_t lo = a < b ? a : b, hi = a < b ? b : a;
    pairs.push_back(((uint64_t)lo << 32) | (uint64_t)hi);
  };
  auto lookup = [&](const std::string &nm) -> int64_t {
    auto it = name2idx.find(nm);
    return it == name2idx.end() ? -1 : (int64_t)it->second;
  };

  std::string line;
  size_t n_link = 0, n_path = 0;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    const char t = line[0];
    if (t == 'L') {
      // L <tab> from <tab> fromOrient <tab> to <tab> toOrient <tab> overlap
      size_t p0 = line.find('\t');                     if (p0 == std::string::npos) continue;
      size_t p1 = line.find('\t', p0 + 1);             if (p1 == std::string::npos) continue;
      size_t p2 = line.find('\t', p1 + 1);             if (p2 == std::string::npos) continue;
      size_t p3 = line.find('\t', p2 + 1);             if (p3 == std::string::npos) continue;
      std::string from = line.substr(p0 + 1, p1 - p0 - 1);
      std::string to   = line.substr(p2 + 1, p3 - p2 - 1);
      int64_t a = lookup(from), b = lookup(to);
      if (a >= 0 && b >= 0) { add_pair((uint32_t)a, (uint32_t)b); ++n_link; }
    } else if (t == 'P') {
      // P <tab> pathName <tab> seg1±,seg2±,... <tab> overlaps
      size_t p0 = line.find('\t');                     if (p0 == std::string::npos) continue;
      size_t p1 = line.find('\t', p0 + 1);             if (p1 == std::string::npos) continue;
      size_t p2 = line.find('\t', p1 + 1);
      const size_t seg_end = (p2 == std::string::npos) ? line.size() : p2;
      // Walk the comma-separated segment list, stripping the trailing orientation.
      int64_t prev = -1;
      size_t s = p1 + 1;
      while (s < seg_end) {
        size_t comma = line.find(',', s);
        size_t tok_end = (comma == std::string::npos || comma > seg_end) ? seg_end : comma;
        size_t name_end = tok_end;
        if (name_end > s) {
          char last = line[name_end - 1];
          if (last == '+' || last == '-') --name_end;   // drop orientation
        }
        int64_t cur = lookup(line.substr(s, name_end - s));
        if (prev >= 0 && cur >= 0) { add_pair((uint32_t)prev, (uint32_t)cur); ++n_path; }
        if (cur >= 0) prev = cur;
        if (comma == std::string::npos) break;
        s = comma + 1;
      }
    }
  }

  std::sort(pairs.begin(), pairs.end());
  pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());

  for (uint64_t pk : pairs) {
    g.from.push_back((size_t)(pk >> 32));
    g.to.push_back((size_t)(pk & 0xFFFFFFFFu));
    g.sComp.push_back(GFA_SENTINEL);
  }
  verbose_message("GFA: injected %zu unique adjacency edges "
                  "(%zu L-links + %zu P-steps parsed)\n",
                  pairs.size(), n_link, n_path);
  return pairs.size();
}

// ── MGE circular / DTR detection (feature #2) ───────────────────────────────
// Fill g_mge_dtr[i] with the Direct-Terminal-Repeat length of large contig i
// (0 = not circular).  A contig is flagged circular when prefix[0:W] == suffix
// [L-W:L] for some W in [min, max]; we keep the LARGEST such W.  Parallel,
// O(window·seed) per contig with an early seed test before the full compare.
static void mge_detect_circular() {
  const size_t n = seqs.size();
  g_mge_dtr.assign(n, 0u);
  const size_t minD = g_mge_dtr_min < 8 ? 8 : g_mge_dtr_min;
  const size_t maxD = g_mge_dtr_max < minD ? minD : g_mge_dtr_max;
#pragma omp parallel for schedule(dynamic, 64)
  for (size_t i = 0; i < n; ++i) {
    const char *s = seqs[i].data();
    const size_t L = seqs[i].size();
    if (L < 2 * minD) continue;
    const size_t win = std::min(maxD, L / 2);
    const size_t qstart = L - win;          // largest possible W = win
    const size_t qend   = L - minD;         // smallest W = minD
    for (size_t q = qstart; q <= qend; ++q) {
      // Cheap seed test on the first minD bases before the full comparison.
      if (std::memcmp(s + q, s, minD) != 0) continue;
      const size_t W = L - q;
      if (std::memcmp(s, s + q, W) == 0) { g_mge_dtr[i] = (uint32_t)W; break; }
    }
  }
}

// Write <prefix>.mge.tsv.  clsMap maps large-contig id -> output BinNum (raw
// label+1 here is fine as a host-bin grouping key) so each circular element is
// reported alongside the host bin it was placed in (host association).
static void mge_write_table(const std::vector<size_t> &contig_binnum) {
  std::string path = std::string(outFile) + ".mge.tsv";
  std::ofstream os(path.c_str());
  if (!os) { cerr << "[Warn] cannot write " << path << "\n"; return; }
  os << "ContigName\tLength\tCircular\tDTRlen\tBinNum\n";
  size_t ncirc = 0;
  // Iterate the persisted per-contig arrays (sequences are already freed here).
  const size_t n = g_mge_dtr.size();
  for (size_t i = 0; i < n; ++i) {
    const bool circ = (g_mge_dtr[i] > 0);
    if (circ) ++ncirc;
    long bn = (i < contig_binnum.size() && contig_binnum[i] > 0)
                  ? (long)contig_binnum[i] : -1;
    os << contig_names[i] << "\t" << seq_lens[i] << "\t" << (circ ? 1 : 0)
       << "\t" << (circ ? (long)g_mge_dtr[i] : 0L) << "\t" << bn << "\n";
  }
  os.flush(); os.close();
  verbose_message("MGE: %zu circular/DTR contigs flagged -> %s\n", ncirc, path.c_str());
}

// ── Forward declarations for helpers used by build_similarity_graph ────────────────
static void gen_fused_graph(Graph &g, rb_tasks::InputPool *pool);

// ═══════════════════════════════════════════════════════════════════════════
// filesize  (unchanged)
// ═══════════════════════════════════════════════════════════════════════════
std::ifstream::pos_type filesize(const char *filename) {
  std::ifstream in(filename, std::ifstream::ate | std::ifstream::binary);
  return in.tellg();
}

// ═══════════════════════════════════════════════════════════════════════════
// FASTA decompression strategy
//
// Two modes selected automatically based on compressed file size:
//
//  Small file  (compressed < RABBIT_LIBDEFLATE_MAXGB, default 2 GB):
//    libdeflate one-shot — 2× faster than zlib, but loads the entire
//    decompressed buffer into RAM (up to ~4× file size).  Safe when the
//    machine has enough free memory.
//
//  Large file  (compressed ≥ threshold):
//    Streaming zlib (gzread) — zero extra memory overhead, processes the
//    file chunk-by-chunk.  Mandatory for multi-GB assemblies to avoid OOM.
//
// Override threshold: RABBIT_LIBDEFLATE_MAXGB=<N>  (0 = always stream)
// ═══════════════════════════════════════════════════════════════════════════
struct FastaRecord {
  std::string name;  // header up to first whitespace
  const char* seq;   // pointer into the decompressed buffer (NOT NUL-terminated)
  size_t       seq_len;
};

// Parse FASTA in a flat memory buffer.  Calls cb(name, seq_ptr, seq_len) for
// each record.  Uses memchr for fast line scanning and bulk append for
// parse_fasta_buf  –  parse a FASTA in-memory buffer and call cb per record.
// Uses memchr for fast delimiter finding and bulk append per line segment for
// multi-line sequences, avoiding character-by-character iteration.
// cb signature: cb(const std::string& name, const char* seq_ptr, size_t seq_len)
template<typename CB>
static void parse_fasta_buf(const char* buf, size_t len, CB&& cb) {
  const char* p   = buf;
  const char* end = buf + len;

  while (p < end) {
    // Find next record header '>'
    const char* gt = (const char*)memchr(p, '>', (size_t)(end - p));
    if (!gt) break;
    p = gt + 1;

    // Header: name until whitespace, skip rest of line
    const char* name_start = p;
    while (p < end && (uint8_t)*p > ' ') ++p;
    std::string name(name_start, p);
    const char* nl = (const char*)memchr(p, '\n', (size_t)(end - p));
    if (!nl) break;
    p = nl + 1;

    // Sequence region: up to the next '>' or end of buffer
    const char* next_gt = (const char*)memchr(p, '>', (size_t)(end - p));
    const char* seq_end = next_gt ? next_gt : end;

    // Fast path: single-line sequence (no embedded '\n')
    const char* inner_nl = (const char*)memchr(p, '\n', (size_t)(seq_end - p));
    if (!inner_nl) {
      cb(name, p, (size_t)(seq_end - p));
      p = seq_end;
      continue;
    }

    // Multi-line: compact newlines using bulk memcpy per line segment
    std::string seq;
    seq.reserve((size_t)(seq_end - p));
    const char* seg = p;
    while (seg < seq_end) {
      const char* seg_nl = (const char*)memchr(seg, '\n', (size_t)(seq_end - seg));
      const char* seg_end2 = seg_nl ? seg_nl : seq_end;
      size_t seg_len = (size_t)(seg_end2 - seg);
      if (seg_len > 0 && seg[seg_len - 1] == '\r') --seg_len;  // strip \r
      if (seg_len > 0) seq.append(seg, seg_len);
      if (!seg_nl) break;
      seg = seg_nl + 1;
    }
    cb(name, seq.c_str(), seq.size());
    p = seq_end;
  }
}

// ─── Parallel mmap FASTA reader ──────────────────────────────────────────────
// Borrows RabbitFX's producer-consumer spirit but uses mmap instead of
// fread chunks: the OS pages are shared across all threads so there is
// zero per-thread I/O setup cost.
//
// Algorithm (mirrors RabbitTClust's sketchByFile × N threads, but for one file):
//   1. mmap the whole file (MAP_PRIVATE | MAP_POPULATE on small files).
//   2. Find N split positions — scan for '\n>' to align splits to record starts.
//   3. N OMP threads each parse [split[t], split[t+1]) independently into a
//      thread-local ContigRecord vector. For PMH mode winners are also built
//      inline (no alloc per contig — just reuse the thread-local scratch).
//   4. Serial merge: concatenate per-thread vectors in order → stable global
//      index, then populate g_win_flat from the per-thread winner arrays.
//
// Returns true on success.  Falls back transparently (returns false) on mmap
// failure so the caller can use the kseq fallback.

struct ContigRec {
  rb_marker::CountRow counts;
  std::string  name;
  // Sequence location.  Exactly one of:
  //   seq_view_ptr != nullptr        → single-line: zero-copy slice of the mmap
  //   arena_tid    >= 0              → multi-line:  [arena_off,+len) in g_seq_arenas[tid]
  const char  *seq_view_ptr = nullptr;
  int          arena_tid = -1;
  size_t       arena_off = 0;
  size_t       len = 0;
};

// Only long records carry sketch storage.
struct SketchRec : ContigRec {
  std::vector<uint8_t> codes;
  std::vector<uint32_t> winners; // PMH winners (size pmh_m), empty if !stream_pmh
};

static bool parse_fasta_mmap_parallel(
    const std::string   &path,
    int                  nthreads,
    rb_tasks::InputPool *pool,
    size_t               minContig_arg,
    size_t               min_small_contig_arg,
    bool                 fullHeader_arg,
    bool                 stream_pmh_arg,
    bool                 no_store_seqs_arg,
    bool                 collect_tiny_arg,
    uint32_t             pmh_m_arg,
    int                  pmh_k_arg,
    // outputs  ──────────────────────────────────────────────────────────
    std::vector<SketchRec> &large_out,   // large contigs, file order
    std::vector<ContigRec> &small_out,   // small contigs, file order
    std::vector<std::pair<std::string,std::string>> &tiny_out, // <min_small_contig (name,seq)
    size_t               &num_seqs_out
) {
  // Emit the final byte representation at source. Non-default paths
  // needing the original identities continue to use full-width rows.
  const bool byte_rows = stream_pmh_arg && pmh_k_arg == 4 &&
      pmh_m_arg >= 16 && pmh_m_arg <= 2048 && rb_use_win16() &&
      g_validate_pmh_gold.empty() && !getenv("RABBIT_NO_COMP_EE") &&
      !getenv("RABBIT_COMP_EE_STEP") && pmh_table(pmh_m_arg, 42);
  // ── 1. mmap ─────────────────────────────────────────────────────────────
  int fd = ::open(path.c_str(), O_RDONLY);
  if (fd < 0) return false;

  struct stat st{};
  if (fstat(fd, &st) < 0) { ::close(fd); return false; }
  const size_t fsz = (size_t)st.st_size;
  if (fsz == 0) { ::close(fd); return false; }

  // Use MAP_POPULATE only for files < 4 GB to avoid long fault storms on huge files.
  int mflags = MAP_PRIVATE;
  // NOTE: MAP_POPULATE is intentionally NOT used.  The parse reads each page
  // exactly once, sequentially, and (for multi-line records) MADV_DONTNEEDs it
  // immediately afterwards, so prefaulting the whole file would only inflate
  // peak RSS by the full file size before the incremental release can run.
  // MADV_SEQUENTIAL (below) already drives aggressive read-ahead.
  if (const char *ev = getenv("RABBIT_MMAP_POPULATE"))
    if (ev[0] == '1' && fsz < 4ULL * 1024 * 1024 * 1024) mflags |= MAP_POPULATE;
  void *mptr = mmap(nullptr, fsz, PROT_READ, mflags, fd, 0);
  ::close(fd);
  if (mptr == MAP_FAILED) return false;

  // Advise the kernel we'll scan sequentially.
  madvise(mptr, fsz, MADV_SEQUENTIAL);
  rb_phase("  mmap done");

  const char *buf = static_cast<const char *>(mptr);
  // Retain the mapping for the whole run: single-line sequences are stored as
  // zero-copy string_views into this buffer (see ContigRec::seq_view_ptr), so
  // it must NOT be unmapped after parsing.  The OS reclaims it at exit; since
  // the pages are read-only and file-backed they stay shared with the page
  // cache and cost little resident memory.
  g_fasta_mmap     = buf;
  g_fasta_mmap_len = fsz;

  // ── 2. Find N chunk boundaries ──────────────────────────────────────────
  // Each boundary is the offset of the '>' that starts a record.
  // Thread t owns bytes [splits[t], splits[t+1]).
  std::vector<size_t> splits(nthreads + 1);
  splits[0] = 0;
  splits[nthreads] = fsz;

  for (int t = 1; t < nthreads; ++t) {
    size_t approx = (fsz / nthreads) * t;
    // Scan forward to the next '\n>' (record boundary)
    const char *p = buf + approx;
    const char *end = buf + fsz;
    bool found = false;
    while (p < end - 1) {
      if (*p == '\n' && *(p + 1) == '>') {
        splits[t] = (size_t)(p + 1 - buf); // points at '>'
        found = true;
        break;
      }
      ++p;
    }
    if (!found) {
      // No boundary found — collapse remaining threads into last chunk
      for (int tt = t; tt < nthreads; ++tt) splits[tt] = fsz;
      break;
    }
  }

  // Compute actual number of non-empty threads
  int active_threads = 1;
  for (int t = 1; t <= nthreads; ++t)
    if (splits[t] > splits[t - 1]) active_threads = t;

  // ── 3. Parallel parse per chunk ─────────────────────────────────────────
  std::vector<std::vector<SketchRec>> tl_large(nthreads);
  std::vector<std::vector<ContigRec>> tl_small(nthreads);
  std::vector<std::vector<std::pair<std::string,std::string>>> tl_tiny(nthreads);
  std::vector<size_t> tl_numseqs(nthreads, 0);
  std::vector<std::vector<uint64_t>> tl_scratch(nthreads); // PMH scratch
  // Per-thread reusable multi-line compaction scratch, used ONLY when sequences
  // are not retained (no_store_seqs): each record is compacted here, sketched,
  // then overwritten by the next record, so the persistent arena never grows.
  std::vector<std::string> tl_seqbuf(nthreads);
  // Per-thread compacted-sequence arenas (multi-line records).  Each thread
  // appends only to its own arena, so there is no cross-thread contention; the
  // arenas are retained globally so seq views stay valid for the whole run.
  g_seq_arenas.assign(nthreads, std::string());

  auto chunks = [&](auto process) {
    if (pool) {
      pool->submit(rb_tasks::InputPool::assembly, nthreads, process).get();
    } else {
#pragma omp parallel for num_threads(nthreads) schedule(static, 1)
      for (int t = 0; t < nthreads; ++t) process(t);
    }
  };
  chunks([&](int t) {
    if (splits[t] >= splits[t + 1]) return;
    const char *p   = buf + splits[t];
    const char *end = buf + splits[t + 1];
    auto &my_large  = tl_large[t];
    auto &my_small  = tl_small[t];
    auto &my_tiny   = tl_tiny[t];
    auto &my_scratch= tl_scratch[t];
    auto &my_seqbuf = tl_seqbuf[t];
    size_t &my_nseq = tl_numseqs[t];

    // Reserve the arena once to the chunk's byte span: sequence content is the
    // vast majority of a FASTA chunk, so this avoids std::string's doubling
    // growth (which would over-allocate up to ~2× and inflate peak RSS) while
    // never reallocating during the parse.
    if (!no_store_seqs_arg)
      g_seq_arenas[t].reserve((size_t)(splits[t + 1] - splits[t]));

    // Incremental mmap page release: this thread reads its file region exactly
    // once, sequentially.  For multi-line records the bytes are compacted into
    // the arena and the mmap pages are never touched again, so we MADV_DONTNEED
    // the consumed range as we advance.  This collapses the parse-phase peak RSS
    // from "full mmap + arenas" to roughly "arenas only" on multi-line FASTAs
    // on multi-line assemblies. Release is disabled the moment a
    // single-line record retains a zero-copy mmap view (its pages must survive);
    // page-aligned bounds keep the boundary pages shared with neighbour threads
    // intact.  No-op for single-line assemblies (which keep using mmap views and
    // never double-store, so their peak is already just the mmap).
    const long  _pg       = sysconf(_SC_PAGESIZE);
    const size_t REL_GRAN = 2u << 20;        // release in page-aligned spans
    const char  *rel_base = p;               // start of not-yet-released region
    bool         can_release = true;         // false once an mmap view is kept

    // Also release pages when many consecutive short records are skipped.
    while (p < end) {
      if (can_release && size_t(p - rel_base) >= REL_GRAN) {
        uintptr_t a = (uintptr_t(rel_base) + _pg - 1) & ~uintptr_t(_pg - 1);
        uintptr_t b = uintptr_t(p) & ~uintptr_t(_pg - 1);
        if (b > a) madvise((void *)a, b - a, MADV_DONTNEED);
        rel_base = (const char *)b;
      }
      const char *gt = (const char *)memchr(p, '>', (size_t)(end - p));
      if (!gt) break;
      p = gt + 1;

      // Name EXTENT only (no allocation yet): the std::string is materialised
      // after we know the record is kept, so discarded tiny contigs (millions of
      // them on fragmented assemblies) never pay for a name allocation.
      const char *name_start = p;
      while (p < end && (uint8_t)*p > ' ') ++p;
      const char *name_end = p;
      const char *nl = (const char *)memchr(p, '\n', (size_t)(end - p));
      if (!nl) break;
      p = nl + 1;

      // Sequence body (up to next '>' or chunk end)
      const char *next_gt = (const char *)memchr(p, '>', (size_t)(end - p));
      const char *seq_end = next_gt ? next_gt : end;

      // Compact sequence (may be multi-line).
      // Single-line records (the overwhelmingly common case in assembly FASTA)
      // are referenced ZERO-COPY: the sequence is a contiguous slice of the
      // mmap, so we keep only a (ptr,len) view and never allocate/memcpy it.
      // Multi-line records still need newline removal → an owned compacted copy.
      std::string &my_arena = g_seq_arenas[t];
      const char *view_ptr = nullptr;  // non-null ⇒ zero-copy view into mmap
      int         arena_tid = -1;      // >=0 ⇒ compacted copy in my_arena
      size_t      arena_off = 0;
      size_t      seq_len;
      const char *seq_region = p;      // sequence bytes start (single-line view base)

      // Fast tiny-prune: seq_end - seq_region is an UPPER BOUND on seq_len
      // (it includes newlines which only reduce the count after removal).
      // If even the raw byte span is below min_small_contig, the record is
      // definitely tiny — skip the inner_nl scan, multi-line copy, and name
      // materialisation entirely, avoiding work for assemblies dominated by
      // short records.
      if (!collect_tiny_arg &&
          (size_t)(seq_end - seq_region) < (size_t)min_small_contig_arg) {
        p = seq_end;
        ++my_nseq;
        continue;
      }
      // A record is effectively single-line when the only newlines are the
      // trailing one(s) before the next '>'.  In that case the sequence is a
      // contiguous mmap slice and we reference it zero-copy.  (Note: the first
      // '\n' is the END of the sequence line, not evidence of multi-line — the
      // old `!memchr('\n')` test almost never fired since every record but the
      // last ends in a newline.)  Multi-line records are compacted once into
      // the thread arena (no per-contig allocation).
      const char *inner_nl = (const char *)memchr(p, '\n', (size_t)(seq_end - p));
      bool single_line;
      if (!inner_nl) {
        single_line = true;
        seq_len = (size_t)(seq_end - p);
      } else {
        single_line = true;
        for (const char *q = inner_nl + 1; q < seq_end; ++q)
          if (*q != '\n' && *q != '\r') { single_line = false; break; }
        seq_len = (size_t)(inner_nl - p);
      }
      if (single_line) {
        if (seq_len > 0 && p[seq_len - 1] == '\r') --seq_len;
        // view_ptr set below, only once the record is known to be kept.
      } else {
        // Multi-line: compact (strip newlines).  When sequences are not retained
        // (no_store_seqs), compact into a reusable per-thread scratch that is
        // overwritten each record, so the persistent arena never grows — the
        // dominant RAM saving on multi-line assemblies.  Otherwise append to the
        // retained arena so stored views stay valid.
        std::string &dst = no_store_seqs_arg ? my_seqbuf : my_arena;
        if (no_store_seqs_arg) dst.clear();
        arena_off = dst.size();
        const char *seg = p;
        while (seg < seq_end) {
          const char *seg_nl = (const char *)memchr(seg, '\n', (size_t)(seq_end - seg));
          const char *seg_e  = seg_nl ? seg_nl : seq_end;
          size_t slen = (size_t)(seg_e - seg);
          if (slen > 0 && seg[slen - 1] == '\r') --slen;
          if (slen > 0) dst.append(seg, slen);
          if (!seg_nl) break;
          seg = seg_nl + 1;
        }
        seq_len   = dst.size() - arena_off;
        if (!no_store_seqs_arg) arena_tid = t;
      }

      p = seq_end;
      ++my_nseq;

      // Early-skip discarded tiny contigs.  When unbinned output is off the tiny
      // (name,seq) pair is never consumed downstream, so skip the name allocation
      // and the full-sequence copy entirely — the dominant per-record cost on
      // assemblies with millions of sub-min_small_contig fragments.
      const bool is_large = seq_len >= minContig_arg;
      const bool is_small = !is_large && seq_len >= min_small_contig_arg;
      if (!is_large && !is_small && !collect_tiny_arg) {
        if (arena_tid >= 0) my_arena.resize(arena_off);  // undo multi-line tiny copy
        continue;
      }

      // Record is kept: materialise the name and (single-line) the zero-copy view.
      std::string name(name_start, name_end);
      if (!fullHeader_arg) {
        size_t sp = name.find_first_of(" \t");
        if (sp != std::string::npos) name.resize(sp);
      }
      // Single-line records keep a zero-copy mmap view; that pins the mmap pages
      // so page release must stop.  When the view is NOT retained (no_store_seqs)
      // we only read it now for sketching, so pages can still be released.
      if (single_line) { view_ptr = seq_region; if (!no_store_seqs_arg) can_release = false; }
      // Pointer to raw sequence bytes (mmap view, arena slice, or reusable
      // no-store scratch) for the k-mer scan.  Valid here because the chosen
      // buffer is not appended again before this use.
      const char *seq_bytes = view_ptr ? view_ptr
                              : ((no_store_seqs_arg ? my_seqbuf : my_arena).data() + arena_off);

      if (is_large) {
        SketchRec rec;
        rec.counts = std::make_unique<rb_marker::Counts>();
        rec.name = std::move(name);
        rec.len  = seq_len;
        if (byte_rows) {
          rec.codes.resize(pmh_m_arg);
          build_pmh_winners(seq_bytes, seq_len, pmh_k_arg, pmh_m_arg, 42u,
                            nullptr, my_scratch, *rec.counts, rec.codes.data());
        } else if (stream_pmh_arg) {
          rec.winners.resize(pmh_m_arg, 0u);
          build_pmh_winners(seq_bytes, seq_len,
                            pmh_k_arg, pmh_m_arg, /*seed=*/42u,
                            rec.winners.data(), my_scratch, *rec.counts);
        }
        if (!no_store_seqs_arg) {
          rec.seq_view_ptr = view_ptr;   // zero-copy (single-line) or nullptr
          rec.arena_tid    = arena_tid;  // arena slice (multi-line) or -1
          rec.arena_off    = arena_off;
        }
        my_large.push_back(std::move(rec));
      } else if (is_small) {
        ContigRec rec;
        rec.counts = short_counts(seq_bytes, seq_len);
        rec.name = std::move(name);
        rec.len  = seq_len;
        if (!no_store_seqs_arg) {
          rec.seq_view_ptr = view_ptr;
          rec.arena_tid    = arena_tid;
          rec.arena_off    = arena_off;
        }
        my_small.push_back(std::move(rec));
      } else {
        // Tiny contig, kept only because collect_tiny is set (unbinned output):
        // materialise (name, seq) text for emission.
        my_tiny.emplace_back(std::move(name), std::string(seq_bytes, seq_len));
      }

    }

    // Tail release: free this thread's remaining (fully consumed) region.
    if (can_release) {
      uintptr_t a = ((uintptr_t)rel_base + (uintptr_t)_pg - 1) & ~((uintptr_t)_pg - 1);
      uintptr_t b = (uintptr_t)end & ~((uintptr_t)_pg - 1);
      if (b > a) madvise((void *)a, (size_t)(b - a), MADV_DONTNEED);
    }
  });

  rb_phase("  parallel parse loop done");
  // NOTE: do NOT munmap(mptr, fsz) — zero-copy seq views point into it.

  // ── 4. Parallel merge in file order ─────────────────────────────────────
  // Prefix-sum the per-thread record counts to compute each thread's output
  // slice, resize the output vectors once, then move each thread's records into
  // its disjoint slice in parallel.  This yields byte-for-byte the same ordering
  // as a serial concatenation (thread blocks in ascending order, records within
  // a block in file order) while removing the O(total) serial copy.
  num_seqs_out = 0;
  std::vector<size_t> off_large(nthreads + 1, 0);
  std::vector<size_t> off_small(nthreads + 1, 0);
  std::vector<size_t> off_tiny(nthreads + 1, 0);
  for (int t = 0; t < nthreads; ++t) {
    num_seqs_out += tl_numseqs[t];
    off_large[t + 1] = off_large[t] + tl_large[t].size();
    off_small[t + 1] = off_small[t] + tl_small[t].size();
    off_tiny[t + 1]  = off_tiny[t]  + tl_tiny[t].size();
  }
  large_out.resize(off_large[nthreads]);
  small_out.resize(off_small[nthreads]);
  tiny_out.resize(off_tiny[nthreads]);
  chunks([&](int t) {
    std::move(tl_large[t].begin(), tl_large[t].end(), large_out.begin() + off_large[t]);
    std::move(tl_small[t].begin(), tl_small[t].end(), small_out.begin() + off_small[t]);
    std::move(tl_tiny[t].begin(),  tl_tiny[t].end(),  tiny_out.begin()  + off_tiny[t]);
    std::vector<SketchRec>().swap(tl_large[t]);
    std::vector<ContigRec>().swap(tl_small[t]);
  });
  rb_phase("  parse serial merge done");
  return true;
}

// ─── Decompression backend for the streaming reader ─────────────────────────
// A tiny façade over three byte sources, chosen at open() time:
//   • PLAIN  : fopen + fread            (uncompressed input)
//   • ZLIB   : gzopen + gzread          (.gz, default)
//   • IGZIP  : ISA-L streaming inflate  (.gz, when built with USE_IGZIP)
// ISA-L's igzip decompresses a single gzip stream ~2–4× faster than zlib, which
// is the bottleneck on hundred-GB .gz assemblies (a single DEFLATE stream's
// inflate is inherently sequential, so it lives on one producer thread).  When
// ISA-L is not available the class compiles to the zlib path unchanged, so the
// streaming reader's behaviour and results are identical with or without ISA-L.
// read() returns the number of bytes produced (0 = EOF, <0 = error); on a
// corrupt/truncated stream the ISA-L path returns the bytes decoded so far and
// then reports EOF, matching zlib's lenient gzread behaviour.
#if defined(USE_IGZIP)
#include <igzip_lib.h>
#endif
struct RbGzReader {
  enum Mode { PLAIN, ZLIB
#if defined(USE_IGZIP)
            , IGZIP
#endif
  };
  Mode    mode  = PLAIN;
  FILE   *fp    = nullptr;
  gzFile  gz    = nullptr;
  bool    eof_  = false;
#if defined(USE_IGZIP)
  static const size_t   IN_SZ   = 1u << 22;   // 4 MB compressed read granularity
  static const uint32_t HDR_REQ = 1u << 16;   // bytes needed to (re)read a gz header
  unsigned char        *inbuf   = nullptr;
  struct inflate_state  st;
  struct isal_gzip_header hdr;
#endif

  bool open(const char *path, bool is_gz) {
    if (!is_gz) { mode = PLAIN; fp = fopen(path, "rb"); return fp != nullptr; }
#if defined(USE_IGZIP)
    mode = IGZIP;
    fp = fopen(path, "rb");
    if (!fp) return false;
    inbuf = (unsigned char *)malloc(IN_SZ);
    if (!inbuf) { fclose(fp); fp = nullptr; return false; }
    isal_gzip_header_init(&hdr);
    isal_inflate_init(&st);
    st.crc_flag = ISAL_GZIP_NO_HDR_VER;
    st.next_in  = inbuf;
    st.avail_in = (uint32_t)fread(inbuf, 1, IN_SZ, fp);
    if (isal_read_gzip_header(&st, &hdr) != ISAL_DECOMP_OK) return false;
    return true;
#else
    mode = ZLIB;
    gz = gzopen(path, "r");
    if (!gz) return false;
    gzbuffer(gz, 4u << 20);
    return true;
#endif
  }

  int64_t read(char *out, size_t size) {
    if (mode == PLAIN) return (int64_t)fread(out, 1, size, fp);
#if defined(USE_IGZIP)
    if (mode == IGZIP) {
      if (eof_) return 0;
      unsigned char *o = (unsigned char *)out;
      uint64_t off = 0;
      while (off < size) {
        if (st.avail_in == 0) {
          if (feof(fp)) { eof_ = true; break; }
          st.next_in  = inbuf;
          st.avail_in = (uint32_t)fread(inbuf, 1, IN_SZ, fp);
          if (st.avail_in == 0) { eof_ = true; break; }
        }
        st.next_out  = o + off;
        st.avail_out = (uint32_t)(size - off);
        int r = isal_inflate(&st);
        off = (uint64_t)(st.next_out - o);
        if (r != ISAL_DECOMP_OK) { eof_ = true; break; }  // tolerate truncation
        if (st.block_state == ISAL_BLOCK_FINISH) {
          if (feof(fp) && st.avail_in == 0) { eof_ = true; break; }
          // A concatenated gzip member may follow (pigz / cat a.gz b.gz …).
          if (st.avail_in == 0) {
            isal_inflate_reset(&st);
            st.next_in  = inbuf;
            st.avail_in = (uint32_t)fread(inbuf, 1, IN_SZ, fp);
            if (st.avail_in == 0) { eof_ = true; break; }
          } else if (st.avail_in >= HDR_REQ) {
            unsigned char *oni = st.next_in; uint32_t oai = st.avail_in;
            isal_inflate_reset(&st);
            st.next_in = oni; st.avail_in = oai;
          } else {
            uint32_t oai = st.avail_in;
            memmove(inbuf, st.next_in, oai);
            size_t rd = feof(fp) ? 0 : fread(inbuf + oai, 1, IN_SZ - oai, fp);
            isal_inflate_reset(&st);
            st.next_in = inbuf; st.avail_in = oai + (uint32_t)rd;
          }
          if (isal_read_gzip_header(&st, &hdr) != ISAL_DECOMP_OK) { eof_ = true; break; }
        }
      }
      return (int64_t)off;
    }
#endif
    return (int64_t)gzread(gz, out, (unsigned)size);  // ZLIB
  }

  void close() {
    if (gz) { gzclose(gz); gz = nullptr; }
    if (fp) { fclose(fp);  fp = nullptr; }
#if defined(USE_IGZIP)
    if (inbuf) { free(inbuf); inbuf = nullptr; }
#endif
  }
};

// ─── Streaming parallel gzip FASTA reader (large .gz) ────────────────────────
// For .gz assemblies too large for the one-shot libdeflate path, keep inflation
// sequential while parallelising downstream parsing and sketching.
// A single gzip stream's inflate is inherently sequential, so it stays on ONE
// dedicated producer thread; everything else (FASTA parsing, newline removal,
// sequence storage, PMH sketching) moves onto N worker threads.  The producer
// cuts the decompressed byte stream into record-aligned blocks — every block
// both starts and ends on a '>' record boundary, so no record ever straddles
// two blocks — and feeds them through a bounded queue (backpressure caps the
// in-flight decompressed memory).  Workers drain the queue in parallel, parse
// each block into thread-local ContigRec lists (sequences compacted into the
// per-worker arenas, identical storage model to the mmap path) and build the
// PMH sketches inline.  Per-block results are stored by block id and merged in
// file order, so the resulting contig indexing is byte-for-byte identical to
// the serial kseq path — and therefore so is every downstream result.  This
// touches neither the <threshold libdeflate path nor
// the uncompressed mmap path, so their behaviour and results are unchanged.
//
// Output shape mirrors parse_fasta_mmap_parallel() so the caller can share the
// same merge / IDF-rebuild / exact-cosine post-processing.  Returns false (→
// caller uses the kseq fallback) only if the file cannot be opened.
static bool parse_fasta_stream_parallel(
    const std::string   &path,
    int                  nthreads,
    size_t               minContig_arg,
    size_t               min_small_contig_arg,
    bool                 fullHeader_arg,
    bool                 stream_pmh_arg,
    bool                 no_store_seqs_arg,
    bool                 collect_tiny_arg,
    uint32_t             pmh_m_arg,
    int                  pmh_k_arg,
    bool                 input_is_gz,    // .gz → zlib/igzip; else → plain fread
    // outputs  ──────────────────────────────────────────────────────────
    std::vector<SketchRec> &large_out,
    std::vector<ContigRec> &small_out,
    std::vector<std::pair<std::string,std::string>> &tiny_out,
    size_t               &num_seqs_out)
{
  RbGzReader fgz;
  if (!fgz.open(path.c_str(), input_is_gz)) { fgz.close(); return false; }

  // One producer thread (inflate) + the rest parse.  At least one parser.
  const int n_consumers = std::max(1, nthreads - 1);

  // Per-consumer persistent sequence arenas (retained for the whole run; the
  // merged seq views point into them).  Indexed by consumer slot.
  g_seq_arenas.assign(n_consumers, std::string());

  struct Block { std::vector<char> data; size_t id; };
  struct BlockOut {
    std::vector<SketchRec> large;
    std::vector<ContigRec> small;
    std::vector<std::pair<std::string,std::string>> tiny;
    size_t nseq = 0;
  };

  // ── Bounded block queue (producer → consumers) ──────────────────────────
  std::mutex                 qmtx;
  std::condition_variable    q_notempty, q_notfull;
  std::deque<Block>          queue;
  bool                       producer_done = false;
  const size_t MAX_INFLIGHT = (size_t)std::max(4, n_consumers * 3);

  // ── Per-block parsed results (results[id]; file order == block id order) ─
  std::mutex                 rmtx;
  std::deque<BlockOut>       results;

  // ── Producer: inflate, then split on the last "\n>" so every emitted block
  //    is a whole number of records (the trailing partial record is carried
  //    over to the next block). ───────────────────────────────────────────
  std::thread producer([&]() {
    const size_t TARGET = 64u << 20;   // ~64 MB decompressed per block
    const size_t CHUNK  = 4u << 20;    // gzread granularity
    std::vector<char> carry;           // partial trailing record (starts at '>')
    size_t block_id = 0;
    bool   eof = false;

    while (true) {
      std::vector<char> buf;
      buf.swap(carry);                 // begins with '>' (or empty on first pass)
      if (buf.capacity() < TARGET + CHUNK) buf.reserve(TARGET + CHUNK);

      // Accumulate until we have >= TARGET bytes AND a record boundary, or EOF.
      // A single record larger than TARGET simply grows the block until the
      // next boundary appears (or EOF), so no record is ever split.
      for (;;) {
        bool boundary = buf.size() >= TARGET &&
            std::string_view(buf.data(), buf.size())
                .rfind(std::string_view("\n>", 2)) != std::string_view::npos;
        if (boundary || eof) break;
        size_t old = buf.size();
        buf.resize(old + CHUNK);
        int64_t got = fgz.read(buf.data() + old, CHUNK);
        if (got <= 0) { buf.resize(old); eof = true; }  // 0 = EOF, <0 = error
        else          buf.resize(old + (size_t)got);
      }

      if (buf.empty()) break;          // nothing left to emit

      size_t emit_len;
      if (eof) {
        emit_len = buf.size();         // last block: all records are complete
      } else {
        size_t cut = std::string_view(buf.data(), buf.size())
                         .rfind(std::string_view("\n>", 2));
        // Non-EOF exit implies a boundary was found above.
        emit_len = cut + 1;            // keep the '\n'; the next '>' starts carry
        carry.assign(buf.begin() + emit_len, buf.end());
        buf.resize(emit_len);
      }

      Block blk;
      blk.id   = block_id++;
      blk.data = std::move(buf);
      {
        std::unique_lock<std::mutex> lk(qmtx);
        q_notfull.wait(lk, [&] { return queue.size() < MAX_INFLIGHT; });
        queue.push_back(std::move(blk));
      }
      q_notempty.notify_one();

      if (eof) break;
    }

    {
      std::lock_guard<std::mutex> lk(qmtx);
      producer_done = true;
    }
    q_notempty.notify_all();
  });

  // ── Consumers: parse whole-record blocks into thread-local ContigRecs ────
  auto consumer = [&](int cidx) {
    std::string          &arena = g_seq_arenas[cidx];
    std::vector<uint64_t> scratch;   // build_pmh_winners scratch (reused)

    for (;;) {
      Block blk;
      {
        std::unique_lock<std::mutex> lk(qmtx);
        q_notempty.wait(lk, [&] { return !queue.empty() || producer_done; });
        if (queue.empty()) break;    // producer_done && drained
        blk = std::move(queue.front());
        queue.pop_front();
      }
      q_notfull.notify_one();

      BlockOut out;
      const char *p   = blk.data.data();
      const char *end = p + blk.data.size();

      while (p < end) {
        const char *gt = (const char *)memchr(p, '>', (size_t)(end - p));
        if (!gt) break;
        p = gt + 1;

        const char *name_start = p;
        while (p < end && (uint8_t)*p > ' ') ++p;
        const char *name_end = p;
        const char *nl = (const char *)memchr(p, '\n', (size_t)(end - p));
        if (!nl) break;              // header not terminated (block boundary)
        p = nl + 1;

        const char *next_gt = (const char *)memchr(p, '>', (size_t)(end - p));
        const char *seq_end = next_gt ? next_gt : end;

        ++out.nseq;

        // Fast tiny-prune: the raw byte span (incl. newlines) is an upper bound
        // on seq_len, so a sub-threshold span is definitely tiny — skip the
        // compaction + name materialisation entirely (unless tiny output is on).
        if (!collect_tiny_arg &&
            (size_t)(seq_end - p) < (size_t)min_small_contig_arg) {
          p = seq_end;
          continue;
        }

        // Compact the (possibly multi-line) sequence into this worker's arena,
        // stripping '\n' and trailing '\r'.  Recorded as an (arena_tid,off,len)
        // slice; rolled back below if the record turns out to be discarded.
        const size_t off = arena.size();
        const char  *seg = p;
        while (seg < seq_end) {
          const char *seg_nl = (const char *)memchr(seg, '\n', (size_t)(seq_end - seg));
          const char *seg_e  = seg_nl ? seg_nl : seq_end;
          size_t slen = (size_t)(seg_e - seg);
          if (slen > 0 && seg[slen - 1] == '\r') --slen;
          if (slen > 0) arena.append(seg, slen);
          if (!seg_nl) break;
          seg = seg_nl + 1;
        }
        const size_t seq_len = arena.size() - off;
        p = seq_end;

        const bool is_large = seq_len >= minContig_arg;
        const bool is_small = !is_large && seq_len >= min_small_contig_arg;

        if (!is_large && !is_small) {
          if (collect_tiny_arg) {
            std::string name(name_start, name_end);
            if (!fullHeader_arg) {
              size_t sp = name.find_first_of(" \t");
              if (sp != std::string::npos) name.resize(sp);
            }
            out.tiny.emplace_back(std::move(name),
                                  std::string(arena.data() + off, seq_len));
          }
          arena.resize(off);          // discard tiny bytes
          continue;
        }

        std::string name(name_start, name_end);
        if (!fullHeader_arg) {
          size_t sp = name.find_first_of(" \t");
          if (sp != std::string::npos) name.resize(sp);
        }
        const char *seq_bytes = arena.data() + off;  // stable until next append

        if (is_large) {
          SketchRec rec;
          rec.counts = std::make_unique<rb_marker::Counts>();
          rec.name     = std::move(name);
          rec.len      = seq_len;
          if (stream_pmh_arg) {
            rec.winners.resize(pmh_m_arg, 0u);
            build_pmh_winners(seq_bytes, seq_len,
                              pmh_k_arg, pmh_m_arg, /*seed=*/42u,
                              rec.winners.data(), scratch, *rec.counts);
          }
          if (!no_store_seqs_arg) {
            rec.arena_tid = cidx;     // arena slice retained
            rec.arena_off = off;
          } else {
            arena.resize(off);        // sketch built; drop the stored bytes
            rec.arena_tid = -1;
          }
          out.large.push_back(std::move(rec));
        } else {                       // is_small (always stored, matches mmap)
          ContigRec rec;
          rec.counts = short_counts(seq_bytes, seq_len);
          rec.name      = std::move(name);
          rec.len       = seq_len;
          rec.arena_tid = cidx;
          rec.arena_off = off;
          out.small.push_back(std::move(rec));
        }
      }

      {
        std::lock_guard<std::mutex> lk(rmtx);
        if (results.size() <= blk.id) results.resize(blk.id + 1);
        results[blk.id] = std::move(out);
      }
    }
  };

  std::vector<std::thread> workers;
  workers.reserve(n_consumers);
  for (int c = 0; c < n_consumers; ++c) workers.emplace_back(consumer, c);
  producer.join();
  for (auto &w : workers) w.join();
  fgz.close();
  rb_phase("  streaming parallel parse loop done");

  // ── Merge per-block results in file (block id) order ────────────────────
  num_seqs_out = 0;
  size_t n_large = 0, n_small = 0, n_tiny = 0;
  for (auto &b : results) { n_large += b.large.size(); n_small += b.small.size(); n_tiny += b.tiny.size(); }
  large_out.reserve(n_large);
  small_out.reserve(n_small);
  tiny_out.reserve(n_tiny);
  for (auto &b : results) {
    num_seqs_out += b.nseq;
    for (auto &r : b.large) large_out.push_back(std::move(r));
    for (auto &r : b.small) small_out.push_back(std::move(r));
    for (auto &r : b.tiny)  tiny_out.push_back(std::move(r));
  }
  rb_phase("  streaming parse merge done");
  return true;
}

// Decompress a gzip file with libdeflate into out_buf.
// Returns true on success; out_buf is NUL-terminated.
// ── Parallel multi-stream gzip decompression ──────────────────────────────
// A gzip file can contain multiple independent concatenated streams (e.g.,
// files created by `cat a.gz b.gz > ab.gz` or pigz -p1 output).  Each stream
// is independently decompressible, so we can dispatch N streams to N threads
// for an up-to-N× speedup.
//
// Algorithm:
//   1. Scan the compressed buffer for valid gzip magic+header bytes to locate
//      stream boundaries.  A valid header has magic {0x1f,0x8b}, CM=8, and
//      FLG bits 5–7 = 0.  False-positive candidates are accepted here but
//      rejected in step 3.
//   2. Read ISIZE from each stream's footer (last 4 bytes before the next
//      stream starts).  Pre-allocate the output buffer and output offsets.
//   3. Decompress each stream in parallel with OpenMP.  libdeflate validates
//      the CRC32, so any false-positive boundary causes a decompressor error.
//   4. If all streams succeed, compact any gaps caused by ISIZE over-estimates
//      and return.  If any stream fails, fall back to a single-threaded
//      sequential decompress of the entire file.
// ─────────────────────────────────────────────────────────────────────────────
static bool libdeflate_read_gz(const std::string& path,
                                std::vector<char>& out_buf) {
  FILE* f = fopen(path.c_str(), "rb");
  if (!f) return false;
  fseek(f, 0, SEEK_END);
  const size_t csz = (size_t)ftell(f);
  fseek(f, 0, SEEK_SET);
  std::vector<uint8_t> cbuf(csz);
  if (fread(cbuf.data(), 1, csz, f) != csz) { fclose(f); return false; }
  fclose(f);
  if (csz < 18) return false;

  // ── Step 1: Find candidate stream starts ─────────────────────────────
  // Three-byte filter: magic {0x1f,0x8b}, CM=8, valid FLG (bits 5-7 clear).
  // This gives ~1 false positive per 134M bytes in random data.  False
  // positives are safely rejected by the CRC check in step 3.
  std::vector<size_t> starts;
  for (size_t i = 0; i + 10 <= csz; i++) {
    if (cbuf[i]   == 0x1f && cbuf[i+1] == 0x8b &&
        cbuf[i+2] == 0x08 && (cbuf[i+3] & 0xE0) == 0) {
      starts.push_back(i);
    }
  }
  if (starts.empty()) return false;
  const int nstreams = (int)starts.size();

  // ── Step 2: Validate ISIZE for every candidate stream ────────────────
  // ISIZE (uncompressed size mod 2^32) is the last 4 bytes of each stream.
  // For a true stream, ISIZE / in_sz falls in a narrow range: typical FASTA
  // gzip compresses 3–5×, so ISIZE ≈ 3–5 × in_sz.  We allow [0.5×, 12×].
  //
  // If ANY candidate stream fails this check the scan has hit false positives
  // (magic bytes occurring by chance inside compressed data).  In that case
  // we cannot safely determine stream boundaries, so we skip the parallel
  // attempt entirely and fall through to single-threaded decompression.
  // This is the common case for standard single-stream gzip; the parallel
  // path only activates for files genuinely composed of N independent streams
  // (e.g., produced by "cat a.gz b.gz …" or multi-stream pigz output).
  std::vector<size_t> out_sizes(nstreams);
  size_t total_out = 0;
  {
    bool any_bad = (nstreams < 2);      // single-stream: no parallel benefit
    for (int i = 0; i < nstreams && !any_bad; i++) {
      size_t end   = (i + 1 < nstreams) ? starts[i+1] : csz;
      size_t in_sz = end - starts[i];
      uint32_t isize = 0;
      if (end >= 4) std::memcpy(&isize, cbuf.data() + end - 4, 4);
      // Plausible decompression ratio: 0.5× – 12× of compressed size
      const size_t lo = in_sz / 2, hi = in_sz * 12;
      if ((size_t)isize < lo || (size_t)isize > hi) {
        any_bad = true;
      } else {
        out_sizes[i] = (size_t)isize;
        total_out   += out_sizes[i];
      }
    }
    if (any_bad) goto single_thread_fallback;
  }

  {
  std::vector<size_t> out_off(nstreams);
  out_off[0] = 0;
  for (int i = 1; i < nstreams; i++)
    out_off[i] = out_off[i-1] + out_sizes[i-1];

  out_buf.resize(total_out + 1);

  // ── Step 3: Parallel decompress ───────────────────────────────────────
  std::vector<size_t> actual_outs(nstreams, 0);
  std::vector<int>    stream_ok(nstreams, 1);  // int for OMP atomic

  #pragma omp parallel for schedule(static,1) \
      num_threads(std::min(nstreams, omp_get_max_threads()))
  for (int i = 0; i < nstreams; i++) {
    size_t in_start = starts[i];
    size_t in_end   = (i + 1 < nstreams) ? starts[i+1] : csz;
    struct libdeflate_decompressor* dc = libdeflate_alloc_decompressor();
    size_t actual = 0;
    libdeflate_result r = libdeflate_gzip_decompress(
        dc, cbuf.data() + in_start, in_end - in_start,
        out_buf.data() + out_off[i], out_sizes[i], &actual);
    libdeflate_free_decompressor(dc);
    if (r == LIBDEFLATE_SUCCESS) {
      actual_outs[i] = actual;
    } else {
      stream_ok[i] = 0;
    }
  }

  // Check all streams succeeded
  bool all_ok = true;
  for (int i = 0; i < nstreams; i++) if (!stream_ok[i]) { all_ok = false; break; }

  if (all_ok) {
    // ── Step 4: Compact – close gaps from ISIZE over-estimates ──────────
    // Each stream's data is at out_off[i]; actual length is actual_outs[i].
    // We memmove each stream's block backward to pack them contiguously.
    // All moves are backward (src >= dst), valid for memmove.
    size_t write_pos = actual_outs[0];  // stream 0 already at offset 0
    for (int i = 1; i < nstreams; i++) {
      if (out_off[i] != write_pos)
        std::memmove(out_buf.data() + write_pos,
                     out_buf.data() + out_off[i], actual_outs[i]);
      write_pos += actual_outs[i];
    }
    out_buf.resize(write_pos + 1);
    out_buf[write_pos] = '\0';
    return true;
  }
  } // end parallel-path scope

  // ── Fallback: single-threaded sequential decompress ───────────────────
  // Handles: single-stream files, false-positive stream boundaries detected
  // by the ISIZE ratio check or failed CRC validation in parallel step.
  out_buf.clear();
  single_thread_fallback:
  {
    uint32_t isize_field;
    std::memcpy(&isize_field, cbuf.data() + csz - 4, 4);
    size_t out_sz = (size_t)isize_field;
    if (out_sz < csz) out_sz = csz * 5;
    out_buf.resize(out_sz + 1);
    struct libdeflate_decompressor* dc = libdeflate_alloc_decompressor();
    size_t actual = 0;
    libdeflate_result r = libdeflate_gzip_decompress(
        dc, cbuf.data(), csz, out_buf.data(), out_sz, &actual);
    libdeflate_free_decompressor(dc);
    if (r != LIBDEFLATE_SUCCESS) { out_buf.clear(); return false; }
    out_buf.resize(actual + 1);
    out_buf[actual] = '\0';
    return true;
  }
}

// Lightweight dependency-free KMeans (k-means++ init, Lloyd iterations, a few
// restarts, best inertia). Features are small (n ≤ few hundred, dim = num_depth_samples,
// k ≤ splitMaxK) so this is microseconds per bin.
// X is a flat row-major n*d matrix.  It used to be a vector<vector<float>>, i.e.
// one 80-byte heap block per contig scattered across memory, which put a pointer
// chase in front of every distance evaluation and stopped the d-loop from
// vectorising -- and this is the pipeline's second-hottest loop after BGZF
// inflate.  The per-iteration scratch (centroid sums / counts) is hoisted out of
// the Lloyd loop for the same reason: it used to be k+1 fresh allocations per
// iteration, times 10 restarts, times every k in the sweep.  Arithmetic, RNG
// draw order and convergence tests are untouched, so labels are bit-identical.
// Squared Euclidean distance, the innermost operation of the whole split stage.
// The obvious single-accumulator loop is a floating-point reduction, so without
// -ffast-math the compiler must keep it strictly sequential: d dependent double
// adds at ~4 cycles each, latency-bound and unvectorised. Four independent
// partial sums break that chain and let the d-loop vectorise. This reassociates
// the sum, so distances can differ from the sequential version in the last bit;
// see RB_KM_STRICT below for the exact-order fallback.
static const bool g_km_strict = getenv("RB_KM_STRICT") != nullptr;
// Explicit AVX-512 double-accumulation is the production path after passing the
// cross-dataset output/accuracy gate. RABBIT_KM_SCALAR restores the previous
// four-accumulator scalar kernel; RB_KM_STRICT retains the still older exact-order
// single accumulator and always takes precedence below.
static const bool g_km_simd = getenv("RABBIT_KM_SCALAR") == nullptr;
// A megabin is already one outer OpenMP iteration, so its independent K-means
// restarts become tasks that idle outer workers can steal.  Seeding remains serial
// in the established RNG order.  RABBIT_KM_NO_TASKS restores the serial restarts.
static const bool g_km_tasks = getenv("RABBIT_KM_NO_TASKS") == nullptr;
#include "impl/rb_distance.h"

static inline double rb_sqdist(const float *a, const float *b, size_t d) {
  if (__builtin_expect(g_km_strict, 0)) {
    double s = 0;
    for (size_t i = 0; i < d; ++i) { double t = a[i] - b[i]; s += t * t; }
    return s;
  }
#if defined(__AVX512F__)
  if (__builtin_expect(g_km_simd, 1) && d >= 16) {
    // Inputs subtract in float exactly as in the established scalar expression,
    // then widen to double before squaring/accumulating.  Two independent vectors
    // hide FMA latency.  Only the final reduction is reassociated; the scalar
    // and strict fallbacks above remain available for portability/A-B checks.
    __m512d acc0 = _mm512_setzero_pd();
    __m512d acc1 = _mm512_setzero_pd();
    size_t i = 0;
    for (; i + 16 <= d; i += 16) {
      const __m256 df0 = _mm256_sub_ps(_mm256_loadu_ps(a + i),
                                      _mm256_loadu_ps(b + i));
      const __m256 df1 = _mm256_sub_ps(_mm256_loadu_ps(a + i + 8),
                                      _mm256_loadu_ps(b + i + 8));
      const __m512d x0 = _mm512_cvtps_pd(df0);
      const __m512d x1 = _mm512_cvtps_pd(df1);
      acc0 = _mm512_fmadd_pd(x0, x0, acc0);
      acc1 = _mm512_fmadd_pd(x1, x1, acc1);
    }
    const double s = _mm512_reduce_add_pd(_mm512_add_pd(acc0, acc1));
    return rb_distance::squared_tail(a + i, b + i, d - i, s);
  }
#endif
  double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
  size_t i = 0;
  for (; i + 4 <= d; i += 4) {
    double t0 = a[i] - b[i], t1 = a[i+1] - b[i+1];
    double t2 = a[i+2] - b[i+2], t3 = a[i+3] - b[i+3];
    s0 += t0 * t0; s1 += t1 * t1; s2 += t2 * t2; s3 += t3 * t3;
  }
  double s = (s0 + s1) + (s2 + s3);
  for (; i < d; ++i) { double t = a[i] - b[i]; s += t * t; }
  return s;
}

static inline bool rb_assign_clusters(const float *x, size_t n, size_t d,
                                      const float *centers, int k, int *labels) {
#ifdef RB_DISTANCE_DISPATCH
  if (g_km_simd && !g_km_strict && d >= 4 && __builtin_cpu_supports("avx2"))
    return rb_distance::assign(x, n, d, centers, k, labels);
#endif
  bool changed = false;
  for (size_t r = 0; r < n; ++r) {
    double best = std::numeric_limits<double>::infinity();
    int label = 0;
    for (int c = 0; c < k; ++c) {
      const double dist = rb_sqdist(x + r * d, centers + size_t(c) * d, d);
      if (dist < best) { best = dist; label = c; }
    }
    if (labels[r] != label) { labels[r] = label; changed = true; }
  }
  return changed;
}

static std::vector<int> rb_kmeans(const float *X, size_t n, size_t d,
                                    int k, std::mt19937 &rng) {
  std::vector<int> best_labels(n, 0);
  double best_inertia = std::numeric_limits<double>::infinity();
  if (n == 0 || d == 0 || k <= 1) return best_labels;

  // Large-bin two-level path.  K-means++ initialisations consume RNG but Lloyd
  // iterations do not, so generate every restart's initial centroid set first,
  // serially and in the exact historical RNG order.  The independent Lloyd runs
  // can then execute as tasks; selecting their inertias in restart order keeps
  // the same strict-< tie-break and therefore the same final labels.
  const bool use_tasks = g_km_tasks && splitKmeansRestarts > 1 && n >= 1024 &&
                         omp_in_parallel() && omp_get_num_threads() > 1;
  if (use_tasks) {
    const int nr = splitKmeansRestarts;
    const size_t kd = (size_t)k * d;
    std::vector<float> seeded((size_t)nr * kd);
    std::vector<double> d2(n);
    for (int init = 0; init < nr; ++init) {
      float *cent0 = seeded.data() + (size_t)init * kd;
      std::uniform_int_distribution<size_t> u0(0, n - 1);
      std::copy_n(X + u0(rng) * d, d, cent0);
      std::fill(d2.begin(), d2.end(), std::numeric_limits<double>::infinity());
      for (int c = 1; c < k; ++c) {
        const float *prev = cent0 + (size_t)(c - 1) * d;
        for (size_t r = 0; r < n; ++r) {
          double s = rb_sqdist(X + r * d, prev, d);
          if (s < d2[r]) d2[r] = s;
        }
        double sum = 0; for (double v : d2) sum += v;
        size_t pick = n - 1;
        if (sum > 0) {
          std::uniform_real_distribution<double> ur(0, sum);
          double thr = ur(rng), acc = 0;
          for (size_t r = 0; r < n; ++r) {
            acc += d2[r];
            if (acc >= thr) { pick = r; break; }
          }
        } else {
          pick = u0(rng);
        }
        std::copy_n(X + pick * d, d, cent0 + (size_t)c * d);
      }
    }

    std::vector<std::vector<int>> restart_labels(
        (size_t)nr, std::vector<int>(n, 0));
    std::vector<double> restart_inertia((size_t)nr,
                                        std::numeric_limits<double>::infinity());
    auto run_restart = [&](int init) {
      std::vector<float> cent(seeded.begin() + (size_t)init * kd,
                              seeded.begin() + (size_t)(init + 1) * kd);
      std::vector<int> &labels = restart_labels[(size_t)init];
      std::vector<double> csum(kd);
      std::vector<int> ccnt((size_t)k);
      for (int iter = 0; iter < 200; ++iter) {
        const bool changed = rb_assign_clusters(X, n, d, cent.data(), k, labels.data());
        std::fill(csum.begin(), csum.end(), 0.0);
        std::fill(ccnt.begin(), ccnt.end(), 0);
        for (size_t r = 0; r < n; ++r) {
          const float *xr = X + r * d;
          double *sc = csum.data() + (size_t)labels[r] * d;
          ccnt[(size_t)labels[r]]++;
          for (size_t i = 0; i < d; ++i) sc[i] += xr[i];
        }
        for (int c = 0; c < k; ++c)
          if (ccnt[(size_t)c]) {
            float *cc = cent.data() + (size_t)c * d;
            const double *sc = csum.data() + (size_t)c * d;
            for (size_t i = 0; i < d; ++i)
              cc[i] = (float)(sc[i] / ccnt[(size_t)c]);
          }
        if (!changed) break;
      }
      double inertia = 0;
      for (size_t r = 0; r < n; ++r)
        inertia += rb_sqdist(X + r * d,
                            cent.data() + (size_t)labels[r] * d, d);
      restart_inertia[(size_t)init] = inertia;
    };

#pragma omp taskgroup
    {
      for (int init = 0; init < nr; ++init) {
#pragma omp task firstprivate(init) shared(run_restart)
        run_restart(init);
      }
    }
    for (int init = 0; init < nr; ++init) {
      if (restart_inertia[(size_t)init] < best_inertia) {
        best_inertia = restart_inertia[(size_t)init];
        best_labels = std::move(restart_labels[(size_t)init]);
      }
    }
    return best_labels;
  }

  std::vector<float>  cent((size_t)k * d);
  std::vector<double> d2(n);
  std::vector<int>    labels(n);
  std::vector<double> csum((size_t)k * d);
  std::vector<int>    ccnt(k);

  for (int init = 0; init < splitKmeansRestarts; ++init) {
    // ── k-means++ seeding ──
    std::uniform_int_distribution<size_t> u0(0, n - 1);
    std::copy_n(X + u0(rng) * d, d, cent.begin());
    std::fill(d2.begin(), d2.end(), std::numeric_limits<double>::infinity());
    for (int c = 1; c < k; ++c) {
      const float *prev = cent.data() + (size_t)(c - 1) * d;
      for (size_t r = 0; r < n; ++r) {
        double s = rb_sqdist(X + r * d, prev, d);
        if (s < d2[r]) d2[r] = s;
      }
      double sum = 0; for (double v : d2) sum += v;
      size_t pick = n - 1;
      if (sum > 0) {
        std::uniform_real_distribution<double> ur(0, sum);
        double thr = ur(rng), acc = 0;
        for (size_t r = 0; r < n; ++r) { acc += d2[r]; if (acc >= thr) { pick = r; break; } }
      } else {
        pick = u0(rng);
      }
      std::copy_n(X + pick * d, d, cent.begin() + (size_t)c * d);
    }
    // ── Lloyd iterations ──
    std::fill(labels.begin(), labels.end(), 0);
    for (int iter = 0; iter < 200; ++iter) {
      const bool changed = rb_assign_clusters(X, n, d, cent.data(), k, labels.data());
      std::fill(csum.begin(), csum.end(), 0.0);
      std::fill(ccnt.begin(), ccnt.end(), 0);
      for (size_t r = 0; r < n; ++r) {
        const float *xr = X + r * d;
        double *sc = csum.data() + (size_t)labels[r] * d;
        ccnt[labels[r]]++;
        for (size_t i = 0; i < d; ++i) sc[i] += xr[i];
      }
      for (int c = 0; c < k; ++c)
        if (ccnt[c]) {
          float *cc = cent.data() + (size_t)c * d;
          const double *sc = csum.data() + (size_t)c * d;
          for (size_t i = 0; i < d; ++i) cc[i] = (float)(sc[i] / ccnt[c]);
        }
      if (!changed) break;
    }
    double inertia = 0;
    for (size_t r = 0; r < n; ++r)
      inertia += rb_sqdist(X + r * d, cent.data() + (size_t)labels[r] * d, d);
    if (inertia < best_inertia) { best_inertia = inertia; best_labels = labels; }
  }
  return best_labels;
}

// ── split helpers (before main) ──────────────────────────────────────────
#include "impl/rb_split.cpp"

// Gold-aware PMH neighbourhood validation (diagnostic-only, exits pre-graph).
#include "impl/rb_pmh_validate.cpp"

// Gold-aware production candidate/retained-edge audit (diagnostic-only).
#include "impl/rb_graph_audit.cpp"

#include "impl/rb_cluster.cpp"
#include "impl/rb_marker_runner.cpp"

// bin subcommand (also the legacy default entry point)
// ═══════════════════════════════════════════════════════════════════════════
static int rb_cmd_bin(int ac, char *av[]) try {
  po::options_description desc("RabbitBin bin (V6-QU) options", 100, 50);
  desc.add_options()
      ("help,h", "Show help")
      ("assembly,a", po::value<std::string>(&inFile), "Contig FASTA assembly (gzip ok) [required]")
      ("fasta", po::value<std::string>(&inFile), "Alias for --assembly")
      ("output,o", po::value<std::string>(&outFile), "Output path prefix [required]")
      ("min-contig,m", po::value<size_t>(&minContig)->default_value(2500), "Minimum contig length (>=1500)")
      ("min-small-contig", po::value<size_t>(&min_small_contig)->default_value(1000), "Min length for small-contig recruiting")
      ("gfa", po::value<std::string>(&g_gfa_file), "Assembly graph (GFA) whose L-links/P-paths are injected as high-weight same-genome edges")
      ("gfa-weight", po::value<double>(&g_gfa_weight)->default_value(0.90), "Edge weight assigned to GFA links (0,1)")
      ("confidence", po::value<bool>(&g_emit_confidence)->zero_tokens(), "Emit per-contig assignment confidence (members.tsv column + <prefix>.confidence.tsv soft assignment)")
      ("mge-scan", po::value<bool>(&g_mge_scan)->zero_tokens(), "Detect circular/DTR contigs (likely plasmids/phages/replicons) -> <prefix>.mge.tsv")
      ("mge-dtr-min", po::value<size_t>(&g_mge_dtr_min)->default_value(21), "Min direct-terminal-repeat length for circular detection")
      ("mge-dtr-max", po::value<size_t>(&g_mge_dtr_max)->default_value(1000), "Max DTR length / terminal search window")
      ("max-edges", po::value<size_t>(&maxEdges)->default_value(200), "Max neighbors per contig")
      ("sketch-m", po::value<uint32_t>(&sketch_size)->default_value(500), "Sketch size (PMH registers)")
      ("validate-pmh-gold", po::value<std::string>(&g_validate_pmh_gold), "Diagnostic only: evaluate sequence-only PMH top-N neighbourhoods against CAMI gold, then exit")
      ("validate-pmh-out", po::value<std::string>(&g_validate_pmh_out), "[--validate-pmh-gold] Output TSV (default: <output>.pmh_validation.tsv)")
      ("validate-pmh-queries", po::value<size_t>(&g_validate_pmh_queries)->default_value(1000), "[--validate-pmh-gold] Seed-controlled labelled query-contig sample")
      ("validate-pmh-top", po::value<size_t>(&g_validate_pmh_top)->default_value(400), "[--validate-pmh-gold] Largest top-N neighbourhood retained")
      ("audit-graph-gold", po::value<std::string>(&g_audit_graph_gold), "Diagnostic only: audit production candidate/retained edges against CAMI gold without affecting binning")
      ("audit-graph-out", po::value<std::string>(&g_audit_graph_out), "[--audit-graph-gold] Output TSV (default: <output>.graph_audit.tsv)")
      ("full-header", po::value<bool>(&fullHeader)->zero_tokens(), "Keep full FASTA headers")
      ("min-bin-size,s", po::value<size_t>(&min_bin_bp)->default_value(200000), "Min output bin size (bp)")
      ("threads,t", po::value<size_t>(&numThreads)->default_value(0), "Threads (0=all available CPUs)")
      ("labels-only,l", po::value<bool>(&onlyLabel)->zero_tokens(), "Output contig names only")
      ("save-matrix", po::value<bool>(&saveCls)->zero_tokens(), "Save membership matrix")
      ("unbinned", po::value<bool>(&outUnbinned)->zero_tokens(), "Write unbinned FASTA")
      ("no-bin-fasta", po::value<bool>(&noBinOut)->zero_tokens(), "Skip per-bin FASTA output (default)")
      ("bin-fasta", po::value<bool>(&binFastaWanted)->zero_tokens(), "Also write per-bin FASTA files (keeps sequences in RAM)")
      ("seed", po::value<unsigned long long>(&seed)->default_value(42), "Random seed (0=time)")
      ("export-fragment-depth", po::value<std::string>(), "Save the measured half-contig depths to a file prefix")
      ("marker-cache-dir", po::value<std::string>(), "Marker hit cache directory (default: user cache)")
      ("no-marker-cache", "Recompute markers without reading or writing the hit cache")
      ("split-max-k", po::value<int>(&splitMaxK)->default_value(6), "Max sub-clusters per split bin")
      ("split-kmeans-restarts", po::value<int>(&splitKmeansRestarts)->default_value(10), "K-means initializations per candidate K")
      ("markers", po::value<std::string>(&g_markers_file), "Contig->marker map for --qc (from rabbitbin_markers.sh)")
      ("qc", po::value<bool>(&g_qc_annotate)->zero_tokens(), "Annotate bins.tsv with SCG completeness/contamination + MIMAG tier (needs --markers)")
      ("taxonomy", po::value<std::string>(&g_taxonomy_file), "Contig->lineage TSV; annotate each bin with its length-weighted majority lineage")
      ("bioboxes", po::value<bool>(&g_write_bioboxes)->zero_tokens(), "Also write a CAMI bioboxes <prefix>.binning file")
      ("long-read", po::value<bool>(&g_long_read)->zero_tokens(), "Long-read (ONT/PacBio) coverage preset for --bam input")
      ("quiet,q", po::value<bool>(&quiet)->zero_tokens(), "Less verbose")
      ("bam", po::value<std::vector<std::string>>(&fuse_bams)->multitoken(),
       "Coordinate-sorted BAM(s), also accepted positionally. Required unless --bam-list is used.")
      ("bam-list", po::value<std::string>(&fuse_bam_list),
       "File with one sorted-BAM path per line (appended to --bam; sidecar "
       "indexes are ignored)")
      ("percent-identity", po::value<int>(&fuse_pctid)->default_value(97),
       "[--bam] Min mapped-read percent identity")
      ("min-contig-length", po::value<int>(&fuse_min_contig_len)->default_value(1000),
       "[--bam] Minimum length emitted into the dual-depth matrix")
      ("min-contig-depth", po::value<double>(&fuse_min_contig_depth)->default_value(0.0),
       "[--bam] Min contig depth emitted into depth (rabbit_depth default)")
      ("max-edge-bases", po::value<int>(&fuse_max_edge)->default_value(75),
       "[--bam] Max edge bases trimmed per contig end")
      ("dual-depth", po::value<int>(&fuse_dual_depth)->default_value(5),
       "Minimum MAPQ for the unique-read channel (1-255, default 5)")
      ("verbose,v", po::value<bool>(&verbose)->zero_tokens(), "Verbose progress (default ON)");

  po::variables_map vm;
  // Allow `rabbitbin -a asm -o out bam1 bam2 ...` (BAMs positional → fuse path).
  po::positional_options_description pos;
  pos.add("bam", -1);
  // Reject abbreviated options so a retired option cannot turn into a cache flag.
  po::store(po::command_line_parser(ac, av).options(desc).positional(pos)
                .style(po::command_line_style::default_style & ~po::command_line_style::allow_guessing)
                .run(), vm);
  po::notify(vm);

  // --bam-list: append each non-blank line (a BAM path) to the BAM vector so the
  // fuse path treats it identically to repeated --bam / positional args.
  if (!fuse_bam_list.empty()) {
    std::ifstream bl(fuse_bam_list);
    if (!bl) { cerr << "[Error!] cannot open --bam-list file: " << fuse_bam_list << "\n"; return 1; }
    std::string ln;
    while (std::getline(bl, ln)) {
      size_t b = ln.find_first_not_of(" \t\r\n");
      if (b == std::string::npos) continue;
      size_t e = ln.find_last_not_of(" \t\r\n");
      fuse_bams.push_back(ln.substr(b, e - b + 1));
    }
  }

  if (binFastaWanted) noBinOut = false;
  if (vm.count("help") || (inFile.empty()) || outFile.empty()) {
    cerr << "\nRabbitBin: sketch-based metagenome binning "
            "(version " << version << "; " << DATE << ")\n\n";
    cerr << desc << "\n\n";
    if (!vm.count("help")) {
      if (inFile.empty())
        cerr << "[Error!] --assembly is required\n";
      if (outFile.empty()) cerr << "[Error!] --output is required\n";
    }
    return vm.count("help") ? 0 : 1;
  }

  if (fuse_bams.empty())
    throw std::runtime_error("V6-QU requires coordinate-sorted BAMs (--bam or --bam-list) "
                             "to measure dual depths");
  for (const auto &bam : fuse_bams)
    if (bam.size() >= 5 && bam.compare(bam.size() - 5, 5, ".cram") == 0)
      throw std::runtime_error("V6-QU needs sorted BAM input for the native dual-depth reader");
  if (fuse_dual_depth <= 0 || fuse_dual_depth > 255)
    throw std::runtime_error("--dual-depth must be in [1, 255] for V6-QU");
  if (getenv("RABBIT_DEPTH_B2") && atoi(getenv("RABBIT_DEPTH_B2")) == 0)
    throw std::runtime_error("V6-QU requires the B2 dual-depth reader. Unset RABBIT_DEPTH_B2");
  if (vm.count("marker-cache-dir") && vm.count("no-marker-cache"))
    throw std::runtime_error("choose either --no-marker-cache or --marker-cache-dir");
  if (g_qc_annotate && g_markers_file.empty())
    throw std::runtime_error("--qc needs --markers for output annotation");

  verbose = !quiet;

  if (verbose) gettimeofday(&t1, NULL);

  if (seed == 0) seed = time(0);
  srand(seed);

  if (minContig < 1500) {
    cerr << "[Error!] Contig length < 1500 is not allowed.\n"; return 1;
  }
  if (min_small_contig < 1000 || min_small_contig > minContig) {
    cerr << "[Error!] --min-small-contig must be between 1000 and --min-contig.\n"; return 1;
  }
  if (sketch_size < 2) {
    cerr << "[Error!] --sketch-m must be >= 2\n"; return 1;
  }
  if (maxEdges == 0) {
    cerr << "[Error!] --max-edges must be positive\n"; return 1;
  }
  if (!g_validate_pmh_gold.empty()) {
    if (g_validate_pmh_queries < 1 || g_validate_pmh_top < 1) {
      cerr << "[Error!] --validate-pmh-queries and --validate-pmh-top must be >= 1\n";
      return 1;
    }
  }
  if (splitMaxK < 2) {
    cerr << "[Error!] --split-max-k must be >= 2\n"; return 1;
  }
  if (splitKmeansRestarts < 1) {
    cerr << "[Error!] --split-kmeans-restarts must be >= 1\n"; return 1;
  }

  boost::filesystem::path dir(outFile);
  boost::system::error_code ec;
  if (dir.parent_path().string().length() > 0) {
    if (boost::filesystem::is_regular_file(dir.parent_path())) {
      cerr << "Cannot create directory: " << dir.parent_path().string()
           << ", which exists as a regular file.\n";
      return 1;
    }
    if (!boost::filesystem::is_directory(dir.parent_path()) &&
        !boost::filesystem::create_directory(dir.parent_path(), ec)) {
      cerr << "Cannot create directory: " << dir.parent_path().string()
           << ": " << ec << "\n";
      return 1;
    }
  }

  print_message("RabbitBin (%s) V6-QU using minContig %zu, "
                "min_edge_weight %.16g, maxEdges %zu, "
                "min_bin_bp %zu, PMH k=%d, sketch-m %u, seed=%llu\n",
                version.c_str(), minContig, min_edge_weight,
                maxEdges, min_bin_bp, g_pmh_k, sketch_size, seed);

  const bool auto_threads = numThreads == 0;
  numThreads = rb_threads::configure(numThreads);
#ifdef __GLIBC__
  // Large short-lived allocations would otherwise raise glibc's dynamic
  // mmap threshold for the rest of this process. Keep MiB-size worker
  // buffers separately releasable. Respect explicit allocator settings.
  const char *tunables = std::getenv("GLIBC_TUNABLES");
  if (!std::getenv("MALLOC_MMAP_THRESHOLD_") && !std::getenv("MALLOC_MMAP_MAX_") &&
      !std::getenv("MALLOC_TRIM_THRESHOLD_") &&
      !(tunables && std::strstr(tunables, "glibc.malloc.")))
    mallopt(M_MMAP_THRESHOLD, 1 << 20);
#endif
  rb_marker::Pipeline marker(inFile, rb_marker_reference(), rb_marker_cache(vm),
                             numThreads, min_bin_bp);
  auto *input_pool = &marker.pool();
  verbose_message("Executing with %zu threads%s\n", numThreads, auto_threads ? " (auto)" : "");

  // ── (KmerSketch needs no LUT pre-computation) ─

  nobs = 0; nobs1 = 0;

  // Dedup + name→row index maps.  phmap::flat_hash_map (vs std::unordered_map)
  // stores entries in a flat array, so build/lookup/teardown are markedly
  // cheaper for the hundreds-of-thousands of contig keys.  had_dup_names stays
  // false unless the FASTA actually contained a repeated header (the common
  // case); when it is false the depth-merge loop can use the contig's position
  // directly instead of re-looking-up the map (idx == ci by construction).
  phmap::flat_hash_map<std::string, size_t> contigs;
  phmap::flat_hash_map<std::string, size_t> small_contigs;
  bool had_dup_names = false;

  // Marker tasks share the input pool with the single BAM scan and FASTA reader.
  g_coverage_samples = fuse_bams.size();
  g_dual_q = fuse_dual_depth;
  num_depth_samples = 2 * g_coverage_samples;
  {
    std::future<std::unique_ptr<DepthMatrixOut>> depth_future;
    {
      verbose_message("Computing depth in-process from %zu BAM(s) "
                      "(overlaps FASTA parse) [%.1fGb / %.1fGb]\n",
                      fuse_bams.size(), getUsedPhysMem(),
                      getTotalPhysMem() / 1024 / 1024);
      // Compute structured depth on the background thread so BAM decompression
      // runs concurrently with the FASTA decompression + sketch pass below.
      // num_depth_samples is already set.
      std::vector<std::string> bams = fuse_bams;
      if (g_long_read && fuse_pctid == 97) fuse_pctid = 80;   // long-read preset
      float pctid = (float)fuse_pctid / 100.0f;
      // Raising this to min_small_contig arms the compact contig index, letting a
      // shard drop a read before caldepth instead of accumulating depth rows that
      // the prefilter discards moments later.  It is output-identical either way,
      // but it only wins when the assembly really carries sub-kb fragments: on an
      // assembly already filtered at the same threshold, the index removes
      // nothing while adding a per-read indirection. So it stays opt-in.
      int mcl = fuse_min_contig_len;
      double mcd = fuse_min_contig_depth;
      int medge = fuse_max_edge;
      bool fH = fullHeader;
      int nt = (int)numThreads;
      const auto fragment_output = vm.count("export-fragment-depth")
          ? vm["export-fragment-depth"].as<std::string>() : std::string{};
      depth_future = std::async(std::launch::async, [=] {
        using DepthProfileClock = std::chrono::steady_clock;
        const bool depthProfileOn = getenv("RB_DEPTH_PROF") != nullptr;
        const auto depthProfileStart = depthProfileOn
                                           ? DepthProfileClock::now()
                                           : DepthProfileClock::time_point{};
        auto cols = std::make_unique<DepthMatrixOut>();
        cols->fragment_output_prefix = fragment_output;
        cols->fragment_min_length = 2500;
        cols->pool = input_pool;
        // intraDepthVariance=false: the structured fill computes per-sample means
        // directly from the raw depth sums (identical to variance.mean), so the
        // full num_bams × n_targets variance matrix (~1 GB on million-contig
        // assemblies) is never allocated.
        // Dual coverage (g_dual_q>0): a SINGLE BAM scan accumulates both the
        // all-read and the unique-read (MAPQ>=g_dual_q) depth, emitted as
        // [all-read block | unique-read block] columns — no second decode pass.
        compute_depth_tsv_inmem(bams, pctid, mcl, (float)mcd, medge,
                                /*includeEdgeBases=*/false,
                                /*intraDepthVariance=*/false, nt,
                                nullptr, cols.get(),
                                /*minMapQual=*/0, /*dualMapQual=*/g_dual_q);
        // Apply exactly the same FASTA-label normalization as the file parser.
        // Duplicate normalized labels are resolved later by first-row emplace,
        // matching the existing name-map semantics.
        if (!fH)
          for (std::string &name : cols->names) trim_fasta_label(name);
        if (depthProfileOn) {
          const auto now = DepthProfileClock::now();
          const double totalMs = std::chrono::duration<double, std::milli>(
                                     now - depthProfileStart).count();
          fprintf(stderr,
                  "[RB_DEPTH_PROF] stage=depth_matrix_ready rows=%zu "
                  "samples=%zu total_ms=%.1f\n",
                  cols->names.size(), cols->num_samples,
                  totalMs);
        }
        return cols;
      });
    }

    rb_phase("parse start");
    verbose_message("Parsing assembly file [%.1fGb / %.1fGb]\n",
                    getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);
    size_t num_seqs = 0;

    // ── FASTA decompression: libdeflate (small) vs streaming zlib (large) ─
    bool parsed_ok = false;
    const bool is_gz = (inFile.size() >= 3 &&
                        inFile.compare(inFile.size()-3, 3, ".gz") == 0);

    // Threshold: compressed file must be < RABBIT_LIBDEFLATE_MAXGB GB to use
    // libdeflate one-shot.  Larger files use streaming zlib to avoid OOM.
    // Default 2 GB → decompressed peak ≈ 9-12 GB, safe on most servers.
    // Set RABBIT_LIBDEFLATE_MAXGB=0 to always use streaming zlib.
    size_t libdeflate_max_bytes = 2ULL * 1024 * 1024 * 1024;
    if (const char *ev = rb_getenv("RABBIT_LIBDEFLATE_MAXGB"))
      libdeflate_max_bytes = (size_t)(atof(ev) * 1024.0 * 1024 * 1024);
    const size_t gz_file_bytes = is_gz ? (size_t)filesize(inFile.c_str()) : 0;
    const bool use_libdeflate  = is_gz && (gz_file_bytes <= libdeflate_max_bytes);

    std::ofstream *os = NULL;
    std::string filteredFile_cls;
    if (outUnbinned) {
      filteredFile_cls = outFile + ".";
      filteredFile_cls.append("tooShort");
      if (!onlyLabel) filteredFile_cls.append(".fa");
      os = new std::ofstream(filteredFile_cls.c_str());
      if (!os->is_open() || os->fail() || !*os) {
        cerr << "[Error!] can't open the output bin file: "
             << filteredFile_cls << "\n";
        return 1;
      }
    }

    if (use_libdeflate) {
      std::vector<char> fasta_buf;
      verbose_message("Decompressing %s with libdeflate (%.0fMB) [%.1fGb / %.1fGb]\n",
                      inFile.c_str(), gz_file_bytes / 1048576.0,
                      getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);
      if (libdeflate_read_gz(inFile, fasta_buf)) {
        verbose_message("Decompressed to %zuMB, parsing sequences...\n",
                        fasta_buf.size() / 1024 / 1024);
        size_t nskip = 0, nskip1 = 0;
        parse_fasta_buf(fasta_buf.data(), fasta_buf.size() - 1,
          [&](const std::string& raw_name, const char* seq_ptr, size_t seq_len) {
            num_seqs++;
            std::string name = raw_name;
            if (!fullHeader) trim_fasta_label(name);

            if (seq_len >= (size_t)minContig) {
              if (contigs.find(name) != contigs.end()) {
                nskip++; had_dup_names = true;
                return;
              }
              contigs[name] = nobs + nskip;
              contig_names.push_back(name);
              g_seq_store.emplace_back(seq_ptr, seq_len);   // owned (buffer is transient)
              seqs.push_back(std::string_view(g_seq_store.back()));
              seq_lens.push_back(seq_len);
              nobs++;
            } else if (seq_len >= (size_t)min_small_contig) {
              if (small_contigs.find(name) != small_contigs.end()) {
                nskip1++; had_dup_names = true;
                return;
              }
              small_contigs[name] = nobs1 + nskip1;
              small_contig_names.push_back(name);
              g_seq_store.emplace_back(seq_ptr, seq_len);   // owned (buffer is transient)
              small_seqs.push_back(std::string_view(g_seq_store.back()));
              small_seq_lens.push_back(seq_len);
              marker.small.push_back(short_counts(seq_ptr, seq_len));
              nobs1++;
            } else {
              if (outUnbinned && os) {
                if (onlyLabel)
                  *os << name << line_delim;
                else
                  printFasta(*os, name, std::string(seq_ptr, seq_len));
              }
            }
          });
        verbose_message("Parsed %zu sequences from FASTA. nobs=%d nobs1=%d\n",
                        num_seqs, nobs, nobs1);
        parsed_ok = true;
      } else {
        verbose_message("libdeflate decompression failed, falling back to streaming zlib\n");
      }
    } else if (is_gz && !use_libdeflate) {
      verbose_message("Large .gz file (%.0fMB > %.0fMB threshold): using streaming zlib "
                      "[set RABBIT_LIBDEFLATE_MAXGB=<N> to adjust]\n",
                      gz_file_bytes / 1048576.0, libdeflate_max_bytes / 1048576.0);
    }

    // ── Parallel ContigRec path ──────────────────────────────────────────
    // Two producers feed the SAME thread-local-ContigRec → file-order-merge
    // machinery (so the two share all downstream code and behave identically):
    //   • uncompressed FASTA  → parse_fasta_mmap_parallel   (shared mmap, N
    //     threads each parse one chunk; OS prefetches pages).
    //   • large .gz (above the libdeflate one-shot threshold) →
    //     parse_fasta_stream_parallel (1 inflate producer + N parse workers).
    //     This replaces the old single-threaded kseq fallback for big gzip
    //     assemblies while leaving the <threshold libdeflate path
    //     and the uncompressed mmap path untouched.
    if (!parsed_ok) {
      const bool stream_pmh_mmap = true;
      const bool no_store_seqs_mmap = [&]() -> bool {
        if (const char *e = rb_getenv("RABBIT_NOSTORE_SEQS")) return e[0] == '1';
        return stream_pmh_mmap && noBinOut && !outUnbinned &&
               !g_mge_scan;
      }();
      const int pmh_k_mmap = g_pmh_k;
      const uint32_t pmh_m_mmap = sketch_size;
      if (no_store_seqs_mmap) onlyLabel = true;

      // FASTA parsing uses the requested thread count, including while fused
      // BAM-to-depth work runs asynchronously. RABBIT_PARSE_THREADS can cap the
      // parser independently when required by the host.
      int parseThreads = (int)numThreads;
      if (const char *e = rb_getenv("RABBIT_PARSE_THREADS")) {
        int v = atoi(e);
        if (v > 0) parseThreads = v;
      }
      if (parseThreads > (int)numThreads) parseThreads = (int)numThreads;

      verbose_message("Parallel %s FASTA parse (%d threads) [%.1fGb / %.1fGb]\n",
                      is_gz ? "streaming gzip" : "mmap",
                      parseThreads, getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);

      std::vector<SketchRec> mmap_large;
      std::vector<ContigRec> mmap_small;
      std::vector<std::pair<std::string,std::string>> mmap_tiny;

      bool producer_ok;
      bool used_stream_reader = is_gz;  // gz always uses the streaming reader
      if (is_gz) {
        producer_ok = parse_fasta_stream_parallel(
            inFile, parseThreads,
            minContig, min_small_contig,
            fullHeader,
            stream_pmh_mmap, no_store_seqs_mmap,
            /*collect_tiny=*/outUnbinned,
            pmh_m_mmap, pmh_k_mmap,
            /*input_is_gz=*/true,
            mmap_large, mmap_small, mmap_tiny,
            num_seqs);
      } else {
        // Uncompressed.  Prefer the zero-copy mmap reader (fastest — no copy,
        // OS read-ahead, N threads each parse one chunk).  Two escape hatches
        // both route to the PARALLEL streaming reader (never the single-threaded
        // kseq loop), so large uncompressed assemblies always parse on N threads:
        //   • RABBIT_FORCE_STREAM=1  — force streaming (for environments where
        //     mmap behaves poorly, e.g. some network/over-committed file systems).
        //   • automatic             — mmap could not be established (NFS /
        //     restricted-fs / mmap-capped env).
        // gzread reads plain files transparently — the same zlib decode basis the
        // legacy kseq fallback used — so parsed contigs, order and results match
        // the mmap path exactly.
        const bool force_stream = [] {
          const char *e = rb_getenv("RABBIT_FORCE_STREAM"); return e && e[0] == '1';
        }();
        producer_ok = false;
        if (!force_stream) {
          producer_ok = parse_fasta_mmap_parallel(
              inFile, parseThreads, input_pool,
              minContig, min_small_contig,
              fullHeader,
              stream_pmh_mmap, no_store_seqs_mmap,
              /*collect_tiny=*/outUnbinned,
              pmh_m_mmap, pmh_k_mmap,
              mmap_large, mmap_small, mmap_tiny,
              num_seqs);
        }
        if (!producer_ok) {
          verbose_message("Using parallel streaming reader for uncompressed FASTA "
                          "(%s) [%.1fGb / %.1fGb]\n",
                          force_stream ? "RABBIT_FORCE_STREAM=1" : "mmap unavailable",
                          getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);
          mmap_large.clear(); mmap_small.clear(); mmap_tiny.clear();
          used_stream_reader = true;
          producer_ok = parse_fasta_stream_parallel(
              inFile, parseThreads,
              minContig, min_small_contig,
              fullHeader,
              stream_pmh_mmap, no_store_seqs_mmap,
              /*collect_tiny=*/outUnbinned,
              pmh_m_mmap, pmh_k_mmap,
              /*input_is_gz=*/false,
              mmap_large, mmap_small, mmap_tiny,
              num_seqs);
        }
      }

      if (producer_ok) {

        verbose_message("Parallel %s parsed %zu seqs (%zu large, %zu small) "
                        "[%.1fGb / %.1fGb]\n",
                        used_stream_reader ? (is_gz ? "streaming gzip" : "streaming")
                                           : "mmap",
                        num_seqs, mmap_large.size(), mmap_small.size(),
                        getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);

        // Pack during the first copy while BAM input is still in flight.
        // IDF rebuilds the sketch later and needs the original width.
        const bool fold_now = stream_pmh_mmap && rb_use_win16();
        const bool byte_rows = !mmap_large.empty() && !mmap_large.front().codes.empty();
        const size_t blocks_per_row = (size_t(pmh_m_mmap) + 63) / 64;
        if (stream_pmh_mmap) {
          if (byte_rows) {
            g_win8_complete = true;
            g_win8.resize(mmap_large.size() * blocks_per_row);
          } else if (fold_now) g_win16.resize(mmap_large.size() * pmh_m_mmap);
          else g_win_flat.resize(mmap_large.size() * pmh_m_mmap);
        }
        // Merge results into global arrays (serial, but O(nobs) and fast).
        // Sequences become string_views into the retained mmap (single-line) or
        // the per-thread arenas (multi-line); no copy here either.
        bool took_mmap_view = false;
        auto rec_view = [&](const ContigRec &rec) -> std::string_view {
          if (rec.seq_view_ptr) { took_mmap_view = true;
            return std::string_view(rec.seq_view_ptr, rec.len); }
          return std::string_view(g_seq_arenas[rec.arena_tid].data() + rec.arena_off,
                                  rec.len);
        };
        // Reserve once (exact element counts are known) so the per-record
        // push_back never reallocates these large vectors mid-merge.
        contig_names.reserve(contig_names.size() + mmap_large.size());
        seq_lens.reserve(seq_lens.size() + mmap_large.size());
        if (!no_store_seqs_mmap) seqs.reserve(seqs.size() + mmap_large.size());
        small_contig_names.reserve(small_contig_names.size() + mmap_small.size());
        small_seq_lens.reserve(small_seq_lens.size() + mmap_small.size());
        if (!no_store_seqs_mmap) small_seqs.reserve(small_seqs.size() + mmap_small.size());
        {
          contigs.reserve(contigs.size() + mmap_large.size());
          small_contigs.reserve(small_contigs.size() + mmap_small.size());
        }
        size_t nskip = 0, nskip1 = 0;
        for (auto &rec : mmap_large) {
          if (!contigs.try_emplace(rec.name, nobs + nskip).second) {
            ++nskip;
            had_dup_names = true;
            continue;
          }
          const size_t r = nobs++;
          // rec.name is not used past this point → move it into the permanent
          // store instead of copying (the map keeps its own key copy).
          contig_names.push_back(std::move(rec.name));
          seq_lens.push_back(rec.len);
          marker.large.push_back(std::move(rec.counts));
          if (!no_store_seqs_mmap) seqs.push_back(rec_view(rec));
          if (byte_rows) {
            std::memcpy(g_win8.data() + r * blocks_per_row, rec.codes.data(), pmh_m_mmap);
            if (g_win8_complete && std::memchr(rec.codes.data(), 0, pmh_m_mmap))
              g_win8_complete = false;
          } else if (stream_pmh_mmap && !rec.winners.empty()) {
            const size_t offset = r * pmh_m_mmap;
            if (fold_now)
              std::transform(rec.winners.begin(), rec.winners.end(),
                             g_win16.data() + offset, fold_win16);
            else
              std::memcpy(g_win_flat.data() + offset, rec.winners.data(),
                          pmh_m_mmap * sizeof(uint32_t));
          }
        }
        for (auto &rec : mmap_small) {
          if (!small_contigs.try_emplace(rec.name, nobs1 + nskip1).second) {
            ++nskip1;
            had_dup_names = true;
            continue;
          }
          small_contig_names.push_back(std::move(rec.name));
          if (!no_store_seqs_mmap) small_seqs.push_back(rec_view(rec));
          small_seq_lens.push_back(rec.len);
          marker.small.push_back(std::move(rec.counts));
          nobs1++;
        }
        // If no single-line view referenced the mmap (e.g. a fully multi-line
        // assembly, where every sequence lives in an arena), release the
        // mapping now to avoid retaining ~filesize of resident pages.
        if (!took_mmap_view && g_fasta_mmap) {
          munmap((void *)g_fasta_mmap, g_fasta_mmap_len);
          g_fasta_mmap = nullptr; g_fasta_mmap_len = 0;
        }
        if (os) {
          for (auto &p : mmap_tiny) {
            if (onlyLabel) *os << p.first << line_delim;
            else printFasta(*os, p.first, p.second);
          }
        }

        if (stream_pmh_mmap) {
          // Trim to actual nobs (nskip may have reduced it)
          if (byte_rows) {
            g_win8.resize(nobs * blocks_per_row);
            g_win_bits = 8;
          } else if (fold_now) {
            g_win16.resize(nobs * pmh_m_mmap);
            g_win_bits = 16;
          } else {
            g_win_flat.resize(nobs * pmh_m_mmap);
            g_win_flat.shrink_to_fit();
          }
          g_pmh_built_streaming = true;
          verbose_message("Parallel mmap PMH sketch complete (nobs=%zu) "
                          "[%.1fGb / %.1fGb]\n",
                          nobs, getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);
        }

        parsed_ok = true;
      } else {
        verbose_message("parallel %s parse failed, falling back to streaming kseq\n",
                        is_gz ? "streaming gzip" : "mmap");
      }
    }

    // ── streaming zlib fallback (plain FASTA, large .gz, or libdeflate error) ─
    // Borrows RabbitTClust's ThreadPool concept: one kseq reader thread produces
    // records; N-1 OMP task threads build PMH sketches concurrently (overlap
    // decompression with computation).
    if (!parsed_ok) {
      // ── Detect streaming sketch mode early (before kseq loop) ────────────
      // We read env vars here so g_win_flat can be pre-reserved before any
      // task is spawned (prevents reallocation while tasks hold data pointers).
      const bool stream_pmh = true;
      const bool no_store_seqs = [&]() -> bool {
        // RABBIT_NOSTORE_SEQS=1: skip in-RAM sequence storage (saves 100GB+ for
        // huge assemblies); forces label-only output since sequences are gone.
        if (const char *e = rb_getenv("RABBIT_NOSTORE_SEQS")) return e[0] == '1';
        return stream_pmh && noBinOut && !outUnbinned &&
               !g_mge_scan;
      }();
      const uint32_t s_pmh_m = sketch_size;
      const int s_pmh_k = g_pmh_k;
      // Per-thread scratch buffers for build_pmh_winners (reused across tasks
      // on the same thread; tasks on one thread are non-concurrent → safe).
      std::vector<std::vector<uint64_t>> s_pmh_scratch;
      if (stream_pmh) {
        s_pmh_scratch.resize(numThreads);
        // Upper-bound nobs estimate: one contig per (minContig/4) bytes compressed.
        // Capped at 2M to avoid excessive pre-allocation (2M×2048×4B = 16 GB).
        const size_t est_nobs = std::min(
            gz_file_bytes > 0
                ? gz_file_bytes / std::max((size_t)minContig / 4, (size_t)200)
                : (size_t)100000,
            (size_t)2000000);
        g_win_flat.reserve(est_nobs * s_pmh_m);
        verbose_message("Streaming sketch: pre-reserved %.0fMB for ~%zu contigs\n",
                        est_nobs * s_pmh_m * 4.0 / (1 << 20), est_nobs);
        if (no_store_seqs) {
          onlyLabel = true;
          verbose_message("RABBIT_NOSTORE_SEQS=1: sequences not stored; "
                          "output will be label-only (saves ~100GB+ RAM)\n");
        }
      }

      size_t inFileSize = filesize(inFile.c_str());
      if (!is_gz) {
        inFileSize *= 4;
        verbose_message("Estimating uncompressed size of %s as 4x: %ld\n",
                        inFile.c_str(), inFileSize);
      }
      ProgressTracker in_progress(inFileSize);
      gzFile fgz = gzopen(inFile.c_str(), "r");
      if (fgz == NULL) {
        cerr << "[Error!] can't open the sequence fasta file " << inFile << "\n";
        return 1;
      }
      kseq_t *seq = kseq_init(fgz);
      size_t nskip = 0, nskip1 = 0;

      // ── Producer-consumer: kseq in single region, PMH tasks in workers ───
      // When stream_pmh=false the parallel region degenerates to 1 thread
      // (num_threads(1)), so there is zero OMP overhead for the simple path.
#pragma omp parallel num_threads(stream_pmh ? (int)numThreads : 1)
      {
#pragma omp single
        {
          while (kseq_read(seq) >= 0) {
            num_seqs++;
            if (in_progress.isStepMarker())
              verbose_message("Parsing assembly %s [%.1fGb / %.1fGb]             \r",
                              in_progress.getProgress(),
                              getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);
            in_progress.track(seq->seq.l + seq->name.l + 2);
            std::string name(seq->name.s);
            if (!fullHeader) trim_fasta_label(name);
            if (seq->seq.l >= minContig) {
              if (contigs.find(name) != contigs.end()) {
                nskip++; had_dup_names = true;
                continue;
              }
              const size_t r = nobs++;
              contigs[name] = r + nskip;
              contig_names.push_back(name);
              seq_lens.push_back(seq->seq.l);
              if (!no_store_seqs) {
                g_seq_store.emplace_back(seq->seq.s, seq->seq.l);  // kseq buffer is reused
                seqs.push_back(std::string_view(g_seq_store.back()));
              }

              if (stream_pmh) {
                // Grow g_win_flat by one row in the single thread (safe: no
                // concurrent task writes beyond existing rows).
                const size_t need = (r + 1) * s_pmh_m;
                if (need > g_win_flat.capacity()) {
                  // Drain all pending tasks before any reallocation so that
                  // in-flight tasks finish writing to the old buffer first.
#pragma omp taskwait
                  g_win_flat.reserve((r + 65536) * s_pmh_m);
                }
                g_win_flat.resize(need, 0u);

                // Copy sequence for OMP task (freed inside the task).
                char *sc = (char *)malloc(seq->seq.l + 1);
                memcpy(sc, seq->seq.s, seq->seq.l + 1);
                const size_t sl  = seq->seq.l;
                const uint32_t pm = s_pmh_m;
                const int      pk = s_pmh_k;
                const size_t   ri = r;
                auto *raw = marker.large.emplace_back(std::make_unique<rb_marker::Counts>()).get();
#pragma omp task firstprivate(ri, sc, sl, pm, pk, raw)
                {
                  const int tid = omp_get_thread_num();
                  // g_win_flat.data() is read at task execution time; safe
                  // because any reallocation is guarded by taskwait above.
                  uint32_t *wrow = g_win_flat.data() + ri * pm;
                  build_pmh_winners(sc, sl, pk, pm, /*seed=*/42u,
                                    wrow, s_pmh_scratch[tid], *raw);
                  free(sc);
                }
              }
            } else if (seq->seq.l >= min_small_contig) {
              if (small_contigs.find(name) != small_contigs.end()) {
                nskip1++; had_dup_names = true;
                continue;
              }
              small_contigs[name] = nobs1 + nskip1;
              small_contig_names.push_back(name);
              g_seq_store.emplace_back(seq->seq.s, seq->seq.l);  // kseq buffer is reused
              small_seqs.push_back(std::string_view(g_seq_store.back()));
              small_seq_lens.push_back(seq->seq.l);
              marker.small.push_back(short_counts(seq->seq.s, seq->seq.l));
              nobs1++;
            } else {
              if (outUnbinned && os) {
                if (onlyLabel)
                  *os << name << line_delim;
                else
                  printFasta(*os, name, std::string(seq->seq.s, seq->seq.l));
              }
            }
          } // while kseq_read
#pragma omp taskwait // wait for remaining PMH sketch tasks
        } // end omp single
      } // end omp parallel

      kseq_destroy(seq);
      gzclose(fgz);

      if (stream_pmh) {
        // Trim to actual size; shrink_to_fit releases the over-reserved capacity.
        g_win_flat.resize((size_t)nobs * s_pmh_m);
        g_win_flat.shrink_to_fit();
        g_pmh_built_streaming = true;  // signal sketch build loop to skip PMH
        verbose_message("Streaming PMH sketch complete (nobs=%zu) "
                        "[%.1fGb / %.1fGb]\n",
                        nobs, getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);
      }

      verbose_message("Parsed %d sequences from FASTA. nobs=%d nobs1=%d\n",
                      num_seqs, nobs, nobs1);
    }
    if (os) { os->close(); delete os; }

    // ── Merge pre-parsed depth_matrix data (async result) into depth_matrix matrices ───────
    // depth_future was launched before FASTA decompression and should be
    // complete (or nearly so) by the time we reach here.
    {
      // The parser deduplicates large and small contigs separately. Also
      // rule out a name shared across the two classes: the original hash
      // join gives both rows the first BAM occurrence of that name.
      bool unique_names = !had_dup_names &&
          contigs.size() == contig_names.size() &&
          small_contigs.size() == small_contig_names.size();
      if (unique_names && !contig_names.empty() && !small_contig_names.empty()) {
        const bool large_is_smaller = contig_names.size() < small_contig_names.size();
        const auto &names = large_is_smaller ? contig_names : small_contig_names;
        const auto &other = large_is_smaller ? small_contigs : contigs;
        for (const auto &name : names) {
          if (other.find(name) != other.end()) {
            unique_names = false;
            break;
          }
        }
      }
      // The name maps are only needed by the legacy duplicate-row path.
      // Drop both before waiting for the possibly much larger BAM result.
      if (!had_dup_names) {
        decltype(contigs)().swap(contigs);
        decltype(small_contigs)().swap(small_contigs);
      }
      rb_release_scratch_pages();
      rb_phase("fasta parse+sketch done");
      verbose_message("Merging abundance data [%.1fGb / %.1fGb]\n",
                      getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);

      using DepthMergeClock = std::chrono::steady_clock;
      const bool depthProfileOn = getenv("RB_DEPTH_PROF") != nullptr;
      const auto depthWaitStart = depthProfileOn
                                      ? DepthMergeClock::now()
                                      : DepthMergeClock::time_point{};
      auto depth_cols = depth_future.get();
      using DepthRowMap = phmap::flat_hash_map<std::string_view, size_t>;
      DepthRowMap depth_rows;
      std::vector<size_t> ordered_large_rows, ordered_small_rows;
      bool depth_rows_ordered = false;
      if (depth_cols) {
        const bool shape_ok =
            depth_cols->num_samples == (size_t)num_depth_samples &&
            depth_cols->names.size() == depth_cols->lens.size() &&
            (depth_cols->num_samples == 0
                 ? depth_cols->means.empty()
                 : depth_cols->names.size() <=
                       std::numeric_limits<size_t>::max() /
                           depth_cols->num_samples &&
                   depth_cols->means.size() ==
                       depth_cols->names.size() * depth_cols->num_samples);
        if (!shape_ok) {
          cerr << "[Error!] In-process BAM depth matrix has inconsistent "
                  "dimensions.\n";
          return 1;
        }
        // FASTA and BAM references often have the same order. Verify every
        // name against the two retained FASTA subsequences before using that
        // order; neither header order nor matching lengths are assumed. This
        // replaces a string hash table and its random probes with compact row
        // indices. Any mismatch (including an extra/duplicate BAM name) keeps
        // the original name-based join below.
        if (unique_names) {
          ordered_large_rows.resize(contig_names.size());
          ordered_small_rows.resize(small_contig_names.size());
          size_t large_pos = 0, small_pos = 0;
          bool matched = true;
          for (size_t i = 0; i < depth_cols->names.size(); ++i) {
            if ((size_t)depth_cols->lens[i] < min_small_contig) continue;
            const std::string &name = depth_cols->names[i];
            if (large_pos < contig_names.size() &&
                name == contig_names[large_pos]) {
              ordered_large_rows[large_pos++] = i;
            } else if (small_pos < small_contig_names.size() &&
                       name == small_contig_names[small_pos]) {
              ordered_small_rows[small_pos++] = i;
            } else {
              matched = false;
              break;
            }
          }
          depth_rows_ordered = matched && large_pos == contig_names.size() &&
                               small_pos == small_contig_names.size();
        }
        if (!depth_rows_ordered) {
          std::vector<size_t>().swap(ordered_large_rows);
          std::vector<size_t>().swap(ordered_small_rows);
          depth_rows.reserve(depth_cols->names.size());
          for (size_t i = 0; i < depth_cols->names.size(); ++i) {
            // Apply the same length filter to both join paths.
            if ((size_t)depth_cols->lens[i] < min_small_contig) continue;
            depth_rows.emplace(std::string_view(depth_cols->names[i]), i);
          }
        }
      }
      const size_t depth_result_rows = depth_cols->names.size();
      auto depthMergeLast = depthProfileOn ? DepthMergeClock::now()
                                           : DepthMergeClock::time_point{};
      if (depthProfileOn) {
        const double waitMs = std::chrono::duration<double, std::milli>(
                                  depthMergeLast - depthWaitStart).count();
        fprintf(stderr,
                "[RB_DEPTH_PROF] stage=depth_future_wait rows=%zu delta_ms=%.1f\n",
                depth_result_rows, waitMs);
      }
      auto depthMergeMark = [&](const char *stage, size_t rows) {
        if (!depthProfileOn) return;
        const auto now = DepthMergeClock::now();
        const double deltaMs = std::chrono::duration<double, std::milli>(
                                   now - depthMergeLast).count();
        fprintf(stderr,
                "[RB_DEPTH_PROF] stage=%s rows=%zu delta_ms=%.1f\n",
                stage, rows, deltaMs);
        depthMergeLast = now;
      };

      size_t r = 0, r1 = 0;
      size_t num = 0, nskip = 0;
      size_t num1 = 0, nskip1 = 0;
      size_t ignored_too_small = 0;

      depth_matrix.resize(nobs, num_depth_samples, false);
      // depth_var_matrix is intentionally left unallocated: its only reader,
      // cal_depth_dist(), has no live call sites, so allocating + zero-filling
      // nobs×S floats here was pure waste.  Revive both if cal_depth_dist returns.
      small_depth_matrix.resize(nobs1, num_depth_samples, false);
      depthMergeMark("depth_matrix_alloc", nobs + nobs1);

      auto find_depth_means = [&](const std::string &name, size_t ordinal,
                                   bool small) -> const float * {
        if (depth_rows_ordered)
          return depth_cols->row(small ? ordered_small_rows[ordinal]
                                      : ordered_large_rows[ordinal]);
        const DepthRowMap &rows = depth_rows;
        auto it = rows.find(std::string_view(name));
        return it == rows.end() ? nullptr : depth_cols->row(it->second);
      };

      // Iterate large contigs in order (preserves original row semantics).
      // Fast path: when the FASTA had no duplicate headers, contigs[name] == ci
      // by construction (kept order == insertion order, nskip stayed 0), so the
      // per-contig contigs.find() is redundant and is skipped entirely.
      // These rows have independent destinations. Copy complete row-major
      // float rows in parallel, without touching their values. The duplicate
      // path must stay serial because its row index depends on prior skips.
      const size_t mean_bytes = (size_t)num_depth_samples * sizeof(StoredDistance);
#pragma omp parallel for if(!had_dup_names) num_threads(numThreads) schedule(static) \
    reduction(+ : r, num, totalSize, ignored_too_small)
      for (size_t ci = 0; ci < contig_names.size(); ++ci) {
        const std::string& name = contig_names[ci];
        size_t idx, row;
        if (had_dup_names) {
          auto it = contigs.find(name);
          if (it == contigs.end()) { nskip++; continue; }
          idx = it->second;
          row = idx - nskip;
          if (row >= nobs) continue;
        } else {
          idx = ci; row = ci;
        }

        const float *means = find_depth_means(name, ci, false);
        if (!means) { ignored_too_small++; continue; }

        if (mean_bytes)
          std::memcpy(&depth_matrix(row, 0), means, mean_bytes);
        // NOTE: depth_var_matrix is intentionally NOT filled — its only reader,
        // cal_depth_dist(), has no live call sites, so the per-element variance
        // store here was dead work.  Re-add this if cal_depth_dist is revived.
        r++;  num++;  totalSize += seq_lens[idx];
      }
      depthMergeMark("depth_large_copy", r);

      // Iterate small contigs (same fast path as the large-contig loop above)
#pragma omp parallel for if(!had_dup_names) num_threads(numThreads) schedule(static) \
    reduction(+ : r1, num1, totalSize1, ignored_too_small)
      for (size_t ci = 0; ci < small_contig_names.size(); ++ci) {
        const std::string& name = small_contig_names[ci];
        size_t idx, row;
        if (had_dup_names) {
          auto it = small_contigs.find(name);
          if (it == small_contigs.end()) { nskip1++; continue; }
          idx = it->second;
          row = idx - nskip1;
          if (row >= nobs1) continue;
        } else {
          idx = ci; row = ci;
        }

        const float *means = find_depth_means(name, ci, true);
        if (!means) { ignored_too_small++; continue; }

        if (mean_bytes)
          std::memcpy(&small_depth_matrix(row, 0), means, mean_bytes);
        r1++;  num1++;  totalSize1 += small_seq_lens[idx];
      }
      depthMergeMark("depth_small_copy", r1);

      // Release the contiguous matrix before allocating rank and marker
      // features. Only per-name destruction benefits from asynchronous cleanup.
      // The contigs / small_contigs dedup maps are also done being read here;
      // fold their (string-key) teardown into the same detached thread.
      decltype(depth_cols->means)().swap(depth_cols->means);
      decltype(depth_cols->lens)().swap(depth_cols->lens);
      std::thread([matrix = std::move(depth_cols), cm = std::move(contigs),
                   scm = std::move(small_contigs)]() mutable { }).detach();

      nobs  = r;
      nobs1 = r1;

      // Remove any empty-string sentinel entries (legacy compatibility).
      // seq_lens is filtered in sync with seqs/contig_names.
      if (!seqs.empty()) {
        seqs.erase(std::remove(seqs.begin(), seqs.end(), std::string_view{}), seqs.end());
      }
      if (!small_seqs.empty()) {
        small_seqs.erase(std::remove(small_seqs.begin(), small_seqs.end(), std::string_view{}), small_seqs.end());
      }
      contig_names.erase(std::remove(contig_names.begin(), contig_names.end(), ""), contig_names.end());
      small_contig_names.erase(std::remove(small_contig_names.begin(), small_contig_names.end(), ""), small_contig_names.end());

      // uBLAS preserve=true builds a full temporary even for equal shapes.
      if (depth_matrix.size1() != nobs) depth_matrix.resize(nobs, num_depth_samples, true);
      if (small_depth_matrix.size1() != nobs1) small_depth_matrix.resize(nobs1, num_depth_samples, true);

      verbose_message("Merged %d contigs and %d coverages from %s "
                      "[%.1fGb / %.1fGb]. Ignored %d too-small contigs.\n",
                      r, num_depth_samples, "BAM",
                      getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024,
                      ignored_too_small);

    }
  }
  rb_phase("depth merge done");

  verbose_message("Number of target contigs: %d of large (>= %d) and %d of "
                  "small ones (>=%d & <%d). \n",
                  nobs, minContig, nobs1, 1000, minContig);

  if (nobs == 0) {
    cerr << "[Error!] There were no large target contigs. Check --min-contig and the input FASTA.\n";
    return 1;
  }

  // ── Build composition sketches ────────────────────────────────────────
  verbose_message("Building composition sketches%s. nobs=%zd k=%d m=%d\n",
                  (g_coverage_samples >= 3 ? " + abundance ranking" : ""),
                  nobs, g_pmh_k, sketch_size);

  verbose_message("Edge weighting: S=%zu; %s; coverage columns=%zu; "
                    "PMH selects candidate neighbours\n", g_coverage_samples,
                    low_sample_coverage() ? "mean coverage-feature ratio" :
                                            "coverage only",
                    num_depth_samples);
  {
    g_pmh_m    = sketch_size;
    g_inv_pmh_m = (g_pmh_m > 0) ? (1.0 / (double)g_pmh_m) : 0.0;
    g_pmh_seed = 42;
    if (g_pmh_built_streaming) {
      verbose_message("ProbMinHash4 (streaming pre-built): %zu rows of %d-bit winners\n",
                      nobs, g_win_bits);
    } else {
      marker.large.resize(nobs);
      g_win_flat.assign((size_t)nobs * g_pmh_m, 0u);
    }
    verbose_message("ProbMinHash4 (k=%d, m=%u, baseline corrected)\n", g_pmh_k, g_pmh_m);
  }

  // Spearman scratch buffer (one per thread, reused across iterations)
  std::vector<StoredDistance> rowMat_proto(num_depth_samples);
  std::vector<std::vector<StoredDistance>> threadRowMat(numThreads, rowMat_proto);

  // Per-thread reusable k-mer code buffer for the weighted ProbMinHash path.
  std::vector<std::vector<uint64_t>> threadPmhScratch(numThreads);

  // Both the depth split and the marker model need the pre-rank values.
  const auto *first = &depth_matrix(0, 0);
  g_depth_raw.assign(first, first + size_t(nobs) * num_depth_samples);
  // Normalize columns to compensate for different library sizes.
  g_depth_colnorm.assign(num_depth_samples, 1.0);
  for (size_t i = 0; i < (size_t)num_depth_samples; ++i) {
    double s = 0.0;
    for (size_t r = 0; r < nobs; ++r) s += g_depth_raw[r * num_depth_samples + i];
    double mean = s / std::max<size_t>(nobs, 1);
    g_depth_colnorm[i] = (mean > 1e-12) ? 1.0 / mean : 0.0;
  }

  {
    ProgressTracker progress(nobs);
#pragma omp parallel for num_threads(numThreads) schedule(dynamic, 64)
    for (size_t r = 0; r < nobs; ++r) {
      // Skip when g_pmh_built_streaming: winners were already written to
      // g_win_flat during the kseq streaming pass (streaming producer-consumer).
      if (!g_pmh_built_streaming) {
        const int tid = omp_get_thread_num();
        uint32_t *wrow32 = g_win_flat.data() + (size_t)r * g_pmh_m;
        marker.large[r] = std::make_unique<rb_marker::Counts>();
        build_pmh_winners(seqs[r].data(), seqs[r].size(), g_pmh_k, g_pmh_m,
                          g_pmh_seed, wrow32, threadPmhScratch[tid], *marker.large[r]);
      }

      // ── Spearman ranking (Fusion E): rank depth_matrix[r] in-place per thread
      if (g_coverage_samples >= 3) {
        auto &rowMat = threadRowMat[omp_get_thread_num()];
        MatrixRowType rRow(depth_matrix, r);
        std::copy(rRow.begin(), rRow.end(), rowMat.begin());
        rank(rowMat, rowMat);
        std::copy(rowMat.begin(), rowMat.end(), rRow.begin());
      }

      if (verbose) {
        progress.track();
        if (omp_get_thread_num() == 0 && progress.isStepMarker())
          verbose_message("Building sketch %s\r", progress.getProgress());
      }
    }
  }

  rb_phase("comp sketch loop done");
  verbose_message("Composition sketches ready%s. [%.1fGb / %.1fGb]"
                  "                          \n",
                  (g_coverage_samples >= 3 ? " + Spearman" : ""),
                  getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);
  if (g_coverage_samples >= 3) verbose_message("Calculated spearman for large contigs\n");

  rb_phase("parse+sketch done");

  // MGE circular/DTR detection (feature #2) MUST run here while the contig
  // sequences are still resident — they are released later to cap peak RSS.
  // Results (g_mge_dtr) persist and are written at output time alongside the
  // host bin.
  if (g_mge_scan) {
    verbose_message("Scanning for circular / DTR contigs (MGEs)...\n");
    mge_detect_circular();
  }


  // Pack the 32-bit folded winners to 16 bits for the all-pairs kernel.  Must
  // run BEFORE baseline estimation so b0 is measured on the same representation
  // the graph kernel uses.  Default ON; RABBIT_WIN_BITS=32 keeps the exact
  // 32-bit path.  LSH (reads 32-bit winner bands) and exact-cosine paths keep
  // the 32-bit array.
  {
    if (rb_use_win16() && !g_win_flat.empty()) {
      g_win16.resize(g_win_flat.size());
#pragma omp parallel for schedule(static)
      for (size_t t = 0; t < g_win_flat.size(); ++t)
        g_win16[t] = fold_win16(g_win_flat[t]);
      g_win_bits = 16;
      std::vector<uint32_t>().swap(g_win_flat);   // free the 32-bit array
      verbose_message("Winner array packed to 16-bit (%.2f GB freed) "
                      "[%.1fGb / %.1fGb]\n",
                      g_win16.size() * 2.0 / (1ull << 30),
                      getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);
    }
  }

  // Estimate the winner-match baseline b0 before graph construction so that
  // composition similarities use the corrected scale.
  {
    g_pmh_baseline = estimate_pmh_baseline(nobs);
    g_inv_one_minus_b0 = (g_pmh_baseline < 1.0)
                         ? (1.0 / (1.0 - g_pmh_baseline)) : 1.0;
    verbose_message("PMH baseline b0 = %.4f (median winner-match over random "
                    "pairs); similarities rescaled to (s-b0)/(1-b0)\n",
                    g_pmh_baseline);
  }

  // Gold-aware representation validation is a terminal diagnostic.  It uses
  // the same packed winner identities as the production graph kernel, measures
  // pure sequence-only top-N neighbourhoods, writes the requested report, and
  // exits before abundance scoring, graph construction, or clustering.
  if (!g_validate_pmh_gold.empty()) {
    const std::string report = g_validate_pmh_out.empty()
                                   ? outFile + ".pmh_validation.tsv"
                                   : g_validate_pmh_out;
    return rb_validate_pmh_neighbourhoods(
        g_validate_pmh_gold, report, g_validate_pmh_queries,
        g_validate_pmh_top);
  }

  // Precompute centered + L2-normalised rank vectors once (depth_matrix is fully
  // rank-transformed by now).  Lets the O(E·S) edge-weight corr term be a pure
  // dot product (depth_corr_fast) instead of the per-pair Welford (3 div/sample +
  // 2 sqrt/pair).  Cost: one O(N·S) pass.  Identical Pearson-on-ranks value the
  // abdfirst prune already relies on, so edge weights match within float noise.
  if (g_coverage_samples >= 3) {
    const size_t S = num_depth_samples;
    g_depth_unit.assign(nobs * S, 0.0f);
#pragma omp parallel for schedule(static) num_threads(numThreads)
    for (size_t r = 0; r < nobs; ++r) {
      double mean = 0.0;
      for (size_t k = 0; k < S; ++k) mean += depth_matrix(r, k);
      mean /= (double)S;
      double ss = 0.0;
      for (size_t k = 0; k < S; ++k) { double d = (double)depth_matrix(r, k) - mean; ss += d * d; }
      if (ss > 0.0) {
        const double inv = 1.0 / std::sqrt(ss);
        float *u = g_depth_unit.data() + r * S;
        for (size_t k = 0; k < S; ++k)
          u[k] = (float)(((double)depth_matrix(r, k) - mean) * inv);
      }
    }
  }

  BinMap cls;
  {
    Graph g(nobs);
    if (nobs > 25000) {
      gen_fused_graph(g, input_pool);
    } else {
      build_similarity_graph(g);
    }

    // PMH winner arrays fed only graph construction and can be released
    // before edge scoring, clustering, and refinement.
    if (!g_win8.empty()) std::vector<rb_winners::WinnerBlock>().swap(g_win8);
    if (!g_win16.empty()) std::vector<uint16_t>().swap(g_win16);
    if (!g_win_flat.empty()) std::vector<uint32_t>().swap(g_win_flat);
    // Build the marker matrix while scoring and clustering the graph. Its
    // source projections and destination must coexist during the join, so
    // wait until the packed winners and bounded neighbour heaps are gone.
    marker.prepare(rb_marker_inputs());
    if (!g_gfa_file.empty()) inject_gfa_edges(g);

    // Score the shared graph once at the Fisher neutral threshold.
    {
      verbose_message("Calculating depth_matrix graph [%.1fGb / %.1fGb]               "
                      "                           \n",
                      getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);
      size_t ne = g.getEdgeCount();
      g.edgeScore.resize(ne);
      prepare_coverage_edge_scoring();
      rb_phase("edgescore start");

      uint64_t wjac_skipped = 0;
#pragma omp parallel for schedule(runtime) reduction(+:wjac_skipped)
      for (size_t e = 0; e < ne; ++e) {
        size_t i = g.from[e], j = g.to[e];
        if (edge_is_gfa(g.sComp[e])) {
          // GFA adjacency: fixed high weight, bypass the depth-correlation gate.
          g.edgeScore[e] = (StoredDistance)g_gfa_weight;
          continue;
        }
        if (wjac_total_bound_rejects(i, j)) {
          g.edgeScore[e] = 0.0f;
          ++wjac_skipped;
          continue;
        }
        const double w = depth_graph_raw_weight(i, j, g.sComp[e]);
        g.edgeScore[e] = rb_apply_depth_weight(w);
      }
      if (wjac_skipped)
        verbose_message(
            "Coverage Jaccard total-sum bound skipped %llu / %zu "
            "candidate edges (bound < τ_F)\n",
            (unsigned long long)wjac_skipped, ne);
#ifdef RB_TEST_HOOKS
      dump_coverage_edge_scores(g);
#endif
    }

    rb_phase("graph+edgescore done");

    if (!g_audit_graph_gold.empty()) {
      const std::string report = g_audit_graph_out.empty()
                                     ? outFile + ".graph_audit.tsv"
                                     : g_audit_graph_out;
      if (rb_audit_production_graph(g, g_audit_graph_gold, report) != 0)
        return 1;
    }

    std::vector<StoredDistance>().swap(g.sComp);
    std::vector<double>().swap(g_depth_wjac_tot);

    // ── 4. Build incidence list ────────────────────────────────────────
    // Clamp edgeScore to (0, 1-eps): Boost 1.66 cdf(chi_squared, x) throws when
    // x = -2*LOG(1-edgeScore) is non-finite (LOG(0) = -inf when edgeScore >= 1.0).
    static constexpr StoredDistance SSCR_MAX = 1.0f - 1e-6f;
    g.requireCompactEdgeIds();
    g.incs.resize(nobs);
    for (size_t e = 0; e < g.getEdgeCount(); ++e) {
      if (g.edgeScore[e] > 0) {
        if (g.edgeScore[e] > SSCR_MAX) g.edgeScore[e] = SSCR_MAX;
        g.incs[g.from[e]].push_back((GraphEdgeId)e);
        g.incs[g.to[e]].push_back((GraphEdgeId)e);
      }
    }
    // Determinism: the parallel edge build concatenates per-thread lists in a
    // non-reproducible order, so each node's incidence list (and hence the
    // floating-point accumulation order + first-max tie-break inside the
    // serial Gauss-Seidel label propagation) would vary run-to-run. Sorting
    // each incidence list by the neighbouring node id pins a canonical order,
    // making the converged labelling reproducible at a fixed seed/threads.
#pragma omp parallel for schedule(dynamic, 256)
    for (size_t v = 0; v < nobs; ++v) {
      auto &inc = g.incs[v];
      std::sort(inc.begin(), inc.end(), [&](size_t e1, size_t e2) {
        return g.getOtherNode(e1, v) < g.getOtherNode(e2, v);
      });
    }
    // A node is "connected" iff it has ≥1 positive-weight incident edge, i.e.
    // its incidence list is non-empty — so we read that directly instead of
    // maintaining a separate unordered_set (which cost ~2·|E| hash inserts).
    size_t n_connected = 0;
    for (size_t i = 0; i < nobs; ++i) if (!g.incs[i].empty()) ++n_connected;


    // ── 5. Label propagation ───────────────────────────────────────────
    verbose_message("Starting Label Propagation. connected=%zu nobs=%d "
                    "[%.1fGb / %.1fGb]                          \n",
                    n_connected, nobs,
                    getUsedPhysMem(), getTotalPhysMem() / 1024 / 1024);

    std::vector<size_t> membership(nobs), node_order(nobs);
    std::iota(membership.begin(), membership.end(), 0);
    std::iota(node_order.begin(), node_order.end(), 0);
    std::shuffle(node_order.begin(), node_order.end(), std::default_random_engine(seed));

    cluster_by_propagation(g, membership, node_order);
    rb_phase("label propagation done");
    for (size_t i = 0; i < nobs; ++i)
      if (!g.incs[i].empty()) cls[membership[i]].push_back(i);

    // Keep every nonempty split child until the marker merge. The output
    // floor applies to merged cores before the one recruitment pass.
    promote_singleton_bins(cls, 1);
    abundance_guided_split_current(cls);
    rb_phase("depth split done");
    auto labels = marker.refine(rb_split_labels(cls));
    rb_assign_bins(cls, labels);
    rb_phase("marker merge and calibrated recruitment done");
    if (g_emit_confidence) {
      // Final IDs differ from the original propagation labels.
      for (size_t i = 0; i < nobs; ++i)
        membership[i] = labels[i] < 0 ? nobs : size_t(labels[i]);
      compute_node_confidence(g, membership, g_node_confidence,
                              g_node_second, g_node_second_score);
    }
  }

  if (g_qc_annotate) rb_load_markers_unified();
  if (!g_taxonomy_file.empty()) rb_load_taxonomy_unified();

  // ── MGE awareness (feature #2): write the circular/DTR table + host bin ────
  // Detection already ran post-parse (sequences resident); here we only join the
  // flags with the final clustering (raw label+1, matching the matrix ClusterId
  // column; 0 = unbinned) and emit <prefix>.mge.tsv.
  if (g_mge_scan) {
    std::vector<size_t> contig_binnum(g_mge_dtr.size(), 0);
    for (auto &kv : cls)
      for (auto c : kv.second)
        if (c < contig_binnum.size()) contig_binnum[c] = kv.first + 1;
    mge_write_table(contig_binnum);
  }

  verbose_message("Outputting bins\n");
  output_bins(cls);
  rb_phase("output done");

  verbose_message("Finished\n");
  return 0;
} catch (const std::exception &e) {
  cerr << "[Error!] binning failed: " << e.what() << "\n";
  return 1;
}

// ── implementation modules ─────────────────────────────────────────────
#include "impl/rb_graph.cpp"
#include "impl/rb_abundance.cpp"
#include "impl/rb_output.cpp"

// ── depth subcommand ────────────────────────────────────────────────────────
// `rabbitbin depth --bam-list bams.txt --out depth.tsv` (or repeated --bam /
// positional BAMs) computes a MetaBAT/JGI-format depth table in-process, byte-
// identical to the standalone rabbit_depth tool. --fasta is accepted for CLI
// parity but is optional: the depth table derives contig names+lengths from the
// BAM header.
static int rb_cmd_depth(int ac, char *av[]) {
#ifndef RABBITBIN_FUSE
  cerr << "[Error!] this rabbitbin build has no in-process BAM support "
          "(libdeflate missing); use the standalone rabbit_depth tool.\n";
  return 1;
#else
  std::string fasta, out_path, reference;
  std::vector<std::string> bams;
  std::string bam_list;
  int pctid = -1, min_contig_len = 1, max_edge = 75;
  double min_contig_depth = 0.0;
  size_t threads = 0;
  bool no_variance = false, long_read = false;

  po::options_description desc("rabbitbin depth options", 100, 50);
  desc.add_options()
      ("help,h", "Show help")
      ("fasta", po::value<std::string>(&fasta), "Contig FASTA (optional; for CLI parity)")
      ("assembly,a", po::value<std::string>(&fasta), "Alias for --fasta")
      ("bam", po::value<std::vector<std::string>>(&bams)->multitoken(), "Sorted BAM/CRAM(s)")
      ("bam-list", po::value<std::string>(&bam_list), "File with one sorted-BAM/CRAM path per line")
      ("out,o", po::value<std::string>(&out_path), "Output depth TSV (default: stdout)")
      ("output", po::value<std::string>(&out_path), "Alias for --out")
      ("reference", po::value<std::string>(&reference), "Reference FASTA (required for CRAM input)")
      ("long-read", po::value<bool>(&long_read)->zero_tokens(), "Long-read (ONT/PacBio) preset (percent-identity default 80)")
      ("threads,t", po::value<size_t>(&threads)->default_value(0), "Threads (0=all available CPUs)")
      ("percent-identity", po::value<int>(&pctid), "Min mapped-read percent identity (default 97; 80 with --long-read)")
      ("min-contig-length", po::value<int>(&min_contig_len)->default_value(1), "Min contig length emitted")
      ("min-contig-depth", po::value<double>(&min_contig_depth)->default_value(0.0), "Min contig depth emitted")
      ("max-edge-bases", po::value<int>(&max_edge)->default_value(75), "Max edge bases trimmed per contig end")
      ("no-variance", po::value<bool>(&no_variance)->zero_tokens(), "Omit per-sample variance columns");

  po::variables_map vm;
  po::positional_options_description pos;
  pos.add("bam", -1);
  po::store(po::command_line_parser(ac, av).options(desc).positional(pos).run(), vm);
  po::notify(vm);

  if (!bam_list.empty()) {
    std::ifstream bl(bam_list);
    if (!bl) { cerr << "[Error!] cannot open --bam-list file: " << bam_list << "\n"; return 1; }
    std::string ln;
    while (std::getline(bl, ln)) {
      size_t b = ln.find_first_not_of(" \t\r\n");
      if (b == std::string::npos) continue;
      size_t e = ln.find_last_not_of(" \t\r\n");
      bams.push_back(ln.substr(b, e - b + 1));
    }
  }

  if (vm.count("help") || bams.empty()) {
    cerr << "\nrabbitbin depth: BAM(s) -> MetaBAT/JGI depth TSV\n\n"
         << "Usage: rabbitbin depth --bam-list bams.txt --out depth.tsv\n"
         << "       rabbitbin depth --fasta contigs.fa --bam s1.bam s2.bam -o depth.tsv\n\n"
         << desc << "\n";
    if (!vm.count("help") && bams.empty())
      cerr << "[Error!] at least one BAM is required (--bam / --bam-list / positional)\n";
    return vm.count("help") ? 0 : 1;
  }

  threads = rb_threads::configure(threads);
  if (pctid < 0) pctid = long_read ? 80 : 97;          // long-read preset

  // CRAM (or an explicit --reference) routes through the generic htslib path;
  // plain sorted BAM uses the fast sharded raw-BGZF path.
  bool any_cram = !reference.empty();
  for (const auto &p : bams)
    if (p.size() >= 5 && p.compare(p.size() - 5, 5, ".cram") == 0) any_cram = true;

  fprintf(stderr, "[rabbitbin depth] %zu file(s), %zu threads, pctid=%d, "
                  "min-contig-length=%d, max-edge-bases=%d%s%s\n",
          bams.size(), threads, pctid, min_contig_len, max_edge,
          long_read ? ", long-read" : "", any_cram ? ", CRAM/generic" : "");

  std::string tsv;
  try {
    if (any_cram)
      tsv = compute_depth_tsv_generic(bams, (float)pctid / 100.0f, min_contig_len,
                                      (float)min_contig_depth, max_edge,
                                      /*includeEdgeBases=*/false,
                                      /*intraDepthVariance=*/!no_variance,
                                      (int)threads, reference);
    else
      tsv = compute_depth_tsv_inmem(bams, (float)pctid / 100.0f, min_contig_len,
                                    (float)min_contig_depth, max_edge,
                                    /*includeEdgeBases=*/false,
                                    /*intraDepthVariance=*/!no_variance, (int)threads);
  } catch (const std::exception &e) {
    cerr << "[Error!] depth computation failed: " << e.what() << "\n";
    return 1;
  }

  if (out_path.empty() || out_path == "-") {
    fwrite(tsv.data(), 1, tsv.size(), stdout);
  } else {
    FILE *f = fopen(out_path.c_str(), "wb");
    if (!f) { cerr << "[Error!] cannot open output: " << out_path << "\n"; return 1; }
    fwrite(tsv.data(), 1, tsv.size(), f);
    fclose(f);
    fprintf(stderr, "[rabbitbin depth] wrote %s (%zu bytes)\n",
            out_path.c_str(), tsv.size());
  }
  return 0;
#endif
}

// ── amber subcommand (fast, multithreaded genome-binning evaluation) ────────
#include "impl/rb_amber.cpp"
// ── qc subcommand (reference-free SCG completeness/contamination) ───────────
#include "impl/rb_qc.cpp"

// main: subcommand dispatch (bin / depth / amber). A bare `rabbitbin -a ... -o`
// (no recognised subcommand) is treated as the legacy bin invocation so all
// existing scripts keep working.
// ═══════════════════════════════════════════════════════════════════════════
int main(int ac, char *av[]) {
  if (ac >= 2) {
    std::string sub = av[1];
    if (sub == "--version" || sub == "-V") {
      cout << "RabbitBin " << RabbitBin_VERSION
           << " (commit " << RabbitBin_GIT_COMMIT << ")\n";
      return 0;
    }
    if (sub == "bin")   return rb_cmd_bin(ac - 1, av + 1);
    if (sub == "depth") return rb_cmd_depth(ac - 1, av + 1);
    if (sub == "amber") return rb_cmd_amber(ac - 1, av + 1);
    if (sub == "qc")    return rb_cmd_qc(ac - 1, av + 1);
#ifdef RABBITBIN_ENABLE_MAP
    if (sub == "bwa")     return rb_cmd_bwa(ac - 1, av + 1);
    if (sub == "sortbam") return rb_cmd_sortbam(ac - 1, av + 1);
    if (sub == "bai")     return rb_cmd_bai(ac - 1, av + 1);
    if (sub == "map")     return rb_cmd_map(ac - 1, av + 1);
#endif
    if (sub == "--help" || sub == "-h") {
      cout << "RabbitBin " << version << " (commit " << RabbitBin_GIT_COMMIT << ")\n\n"
           << "Sketch-based metagenome binning with V6-QU marker refinement.\n\n"
           << "Usage: rabbitbin <command> [options]\n"
           << "       rabbitbin -a contigs.fa --bam sample.bam -o out\n\n"
           << "Commands:\n"
           << "  bin     V6-QU binning from FASTA and coordinate-sorted BAMs\n"
           << "  depth   BAM/CRAM -> MetaBAT/JGI depth TSV (supports --long-read, --reference)\n"
           << "  qc      Score a binning by SCG completeness/contamination (no gold standard)\n"
           << "  amber   Fast AMBER-compatible genome-binning evaluation (HQ/MQ/LQ)\n"
#ifdef RABBITBIN_ENABLE_MAP
           << "  map     reads -> sorted+indexed BAM in one pass (align|sort|index fused)\n"
           << "  bwa     Align reads to a reference (CPU seed-and-extend) -> SAM/BAM\n"
           << "  sortbam Coordinate-sort a BAM (parallel BGZF write)\n"
           << "  bai     Build a .bai index for a coordinate-sorted BAM\n"
#endif
           << "\n"
           << "Typical workflow:\n"
           << "  rabbitbin bin --fasta contigs.fa --bam-list bams.txt --bioboxes -o mags\n"
           << "  rabbitbin amber -g gold.binning --members mags.members.tsv\n\n"
           << "Run `rabbitbin <command> --help` for command-specific options.\n";
      return 0;
    }
  }
  // Legacy / default: treat all args as bin options.
  return rb_cmd_bin(ac, av);
}
