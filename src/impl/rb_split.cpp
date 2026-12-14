// Depth K-means splitting before the marker merge.
#include "rb_silhouette.h"

static double fkmv_silhouette(const float *X, size_t n, size_t d,
                              const std::vector<int> &labels, int k,
                              std::mt19937 &rng) {
  auto dist = [&](size_t a, size_t b) -> double {
    return std::sqrt(rb_sqdist(X + a * d, X + b * d, d));
  };
  return rb_mean_silhouette(n, labels, k, g_sil_sample_cap, rng, dist);
}

// Split by silhouette, keeping all nonempty pieces for marker merging.
static void abundance_guided_split_current(BinMap &cls) {
  auto depth_at = [&](size_t c, size_t i) -> double {
    if (c < nobs) {
      const size_t off = c * (size_t)num_depth_samples + i;
      if (off < large_means().size()) return (double)large_means()[off];
      return (double)depth_matrix(c, i);
    }
    const size_t s = c - nobs;
    return (double)small_depth_matrix(s, i);
  };
  auto bin_bp = [&](const ContigVector &contigs) -> size_t {
    size_t bp = 0;
    for (size_t c : contigs)
      bp += (c < nobs) ? seq_lens[c] : small_seq_lens[c - nobs];
    return bp;
  };

  const bool audit_splits = getenv("RB_SPLIT_AUDIT") != nullptr;
  struct SplitAudit {
    bool attempted = false, passed = false;
    int best_k = 1;
    double best_sil = -1.0;
  };

  auto split_bin = [&](const ContigVector &items, size_t bi,
                       std::vector<ContigVector> &sub,
                       SplitAudit *audit) -> bool {
    const size_t n = items.size();
    if (audit) audit->attempted = true;
    // No legal k in [2, n-1]. Do not allocate a feature matrix or seed a
    // generator for the many singletons retained for marker merging.
    if (n < 3) return false;

    int best_k = 1;
    double best_sil = -1.;
    std::vector<int> best_labels;
    const size_t sd = (size_t)num_depth_samples;
    std::vector<float> X(n * sd);
    for (size_t r = 0; r < n; ++r)
      for (size_t i = 0; i < sd; ++i)
        X[r * sd + i] = (float)std::log(depth_at(items[r], i) + 1.0);

    const uint64_t rng_seed =
        (seed ? (uint64_t)seed : 1ULL) + bi * 2654435761ULL;
    std::mt19937 rng((unsigned)rng_seed);
    const int kmax = std::min((int)n - 1, splitMaxK);
    for (int k = 2; k <= kmax; ++k) {
      std::vector<int> lab = rb_kmeans(X.data(), n, sd, k, rng);
      std::vector<char> seen((size_t)k, 0);
      int represented = 0;
      for (int label : lab)
        if (!seen[(size_t)label]) {
          seen[(size_t)label] = 1;
          ++represented;
        }
      if (represented < 2) continue;

      const double sil = fkmv_silhouette(X.data(), n, sd, lab, k, rng);
      if (sil > best_sil) {
        best_sil = sil;
        best_k = k;
        best_labels = std::move(lab);
      }
    }

    const bool passed = best_k > 1 && best_sil >= g_split_sil;
    if (audit) {
      audit->best_k = best_k;
      audit->best_sil = best_sil;
      audit->passed = passed;
    }
    if (!passed) return false;

    sub.assign((size_t)best_k, ContigVector());
    for (size_t r = 0; r < n; ++r)
      sub[(size_t)best_labels[r]].push_back(items[r]);
    return true;
  };

  std::vector<const ContigVector *> bins;
  bins.reserve(cls.size());
  for (auto &kv : cls) bins.push_back(&kv.second);
  const size_t nbins = bins.size();

  std::vector<size_t> order(nbins);
  for (size_t i = 0; i < nbins; ++i) order[i] = i;
  std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
    return bins[a]->size() > bins[b]->size();
  });

  struct BinResult {
    std::vector<ContigVector> emit;
    bool split = false;
  };
  std::vector<BinResult> results(nbins);
  std::vector<SplitAudit> audits(audit_splits ? nbins : 0);

  rb_tasks::dynamic(nbins, numThreads, [&](size_t oi) {
    const size_t bi = order[oi];
    const ContigVector &contigs = *bins[bi];

    std::vector<ContigVector> children;
    auto &result = results[bi];
    if (split_bin(contigs, bi, children, audit_splits ? &audits[bi] : nullptr)) {
      for (auto &child : children)
        if (!child.empty()) result.emit.push_back(std::move(child));
      result.split = !result.emit.empty();
    }
    if (!result.split) result.emit.push_back(contigs);
  });

  if (audit_splits) {
    std::ofstream out(outFile + ".split_audit.tsv");
    if (!out) throw std::runtime_error("Cannot write split audit");
    out.precision(17);
    out << "parent_index\tparent_contigs\tparent_bp\tattempted\tbest_k"
           "\tbest_silhouette\tthreshold\tthreshold_pass\tretained_pieces"
           "\tretained_contigs\tretained_bp\n";
    for (size_t bi = 0; bi < nbins; ++bi) {
      size_t retained_contigs = 0, retained_bp = 0;
      for (const auto &piece : results[bi].emit) {
        retained_contigs += piece.size();
        retained_bp += bin_bp(piece);
      }
      const SplitAudit &audit = audits[bi];
      out << bi << '\t' << bins[bi]->size() << '\t' << bin_bp(*bins[bi])
          << '\t' << audit.attempted << '\t' << audit.best_k << '\t'
          << audit.best_sil << '\t' << g_split_sil << '\t' << audit.passed
          << '\t' << results[bi].emit.size() << '\t' << retained_contigs
          << '\t' << retained_bp << '\n';
    }
  }

  BinMap refined;
  int next = 0;
  size_t split = 0;
  for (auto &result : results) {
    if (result.split) ++split;
    for (auto &piece : result.emit)
      refined[next++] = std::move(piece);
  }
  cls.swap(refined);
  verbose_message("Abundance split (sil>=%.2f): %zu split -> %d bins\n",
                  g_split_sil, split, next);
}
