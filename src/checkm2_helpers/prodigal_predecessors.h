/* SPDX-License-Identifier: GPL-3.0-or-later
 * Exact predecessor selection for Prodigal 2.6.3's dprog.c.
 * Nodes arrive in coordinate order. Bits are inserted only after the
 * predecessor's score and traceback are final.
 */
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>

struct rb_predecessors {
  uint64_t forward_starts[3], forward_stops, reverse_starts, reverse_stops[3];
  int last_reverse_stop_end;
  int far_best_plus_one;
  double far_score;
};

static void rb_insert(struct rb_predecessors *block, struct _node *node,
                      int index, double far_delta) {
  uint64_t bit = UINT64_C(1) << (index % 64);
  if (node->strand == 1 && node->type != STOP) {
    block->forward_starts[node->ndx % 3] |= bit;
    return;
  }
  if (node->strand == -1 && node->type == STOP) {
    block->reverse_stops[node->ndx % 3] |= bit;
    if (node->stop_val > block->last_reverse_stop_end)
      block->last_reverse_stop_end = node->stop_val;
    return;
  }
  /* These two classes are explicitly rejected as sources without traceb. */
  if (node->traceb == -1) return;
  if (node->strand == 1) block->forward_stops |= bit;
  else block->reverse_starts |= bit;
  /* Compare the rounded sum, including the intergenic adjustment. Prodigal's
   * >= tie rule chooses the last qualifying predecessor in original order. */
  double score = node->score + far_delta;
  if (!block->far_best_plus_one || score >= block->far_score) {
    block->far_score = score;
    block->far_best_plus_one = index + 1;
  }
}

static void rb_score_predecessors(struct _node *nodes, int first, int dest,
                                  struct _training *training, int flag,
                                  const struct rb_predecessors *blocks) {
  const struct _node *n = &nodes[dest];
  int forward = n->strand == 1, stop = n->type == STOP, frame = n->ndx % 3;
  int triple_begin = INT_MAX;
  if (!forward && stop) {
    for (int k = 0; k < 3; ++k) {
      if (n->star_ptr[k] == -1) continue;
      int begin = nodes[n->star_ptr[k]].stop_val - 4;
      if (begin < triple_begin) triple_begin = begin;
    }
  }
  for (int base = first & ~63; base < dest; base += 64) {
    const struct rb_predecessors *b = &blocks[base / 64];
    int limit = base + 64 < dest ? base + 64 : dest;
    int last = nodes[limit - 1].ndx;
    uint64_t mask;
    if (forward && stop) {
      if (last <= n->stop_val) continue;
      mask = b->forward_starts[frame] | b->forward_stops;
    } else if (!forward && !stop) {
      mask = b->last_reverse_stop_end > n->ndx ? b->reverse_stops[frame] : 0;
      /* For a forward stop, score_connection requires 0 < overlap < MAX_OPP_OVLP. */
      if (last > n->stop_val - 4 && nodes[base].ndx < n->stop_val + MAX_OPP_OVLP - 5)
        mask |= b->forward_stops;
    } else {
      /* Distant ordinary intergenic connections all have the same delta.
       * For reverse stops, first exclude possible same-strand operons and
       * three-gene overlaps. All near/ambiguous cases use the original code. */
      if (base >= first && n->ndx - last > 3 * OPER_DIST &&
          (forward || (last < triple_begin && b->last_reverse_stop_end <= n->ndx))) {
        if (b->far_best_plus_one)
          score_connection(nodes, b->far_best_plus_one - 1, dest, training, flag);
        continue;
      }
      mask = b->forward_stops | b->reverse_starts;
      if (!forward && b->last_reverse_stop_end > n->ndx) {
        for (int k = 0; k < 3; ++k)
          if (n->star_ptr[k] != -1) mask |= b->reverse_stops[k];
      }
    }
    if (base < first) mask &= UINT64_MAX << (first - base);
    while (mask) {
      int j = base + __builtin_ctzll(mask);
      score_connection(nodes, j, dest, training, flag);
      mask &= mask - 1;
    }
  }
}
