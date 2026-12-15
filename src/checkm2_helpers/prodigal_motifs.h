/* SPDX-License-Identifier: GPL-3.0-or-later
 * The two upstream Shine-Dalgarno scorers depend only on six AGGAGG match
 * bits, spacing, and the 28 current training weights. Keep both original
 * scoring functions as the definitions of a missing entry.
 */
#include <string.h>
struct rb_motif_table {
  double weights[28];
  unsigned char scores[15][64][2];
  int valid;
};

static void rb_motif_weights(struct rb_motif_table *table, const double *w) {
  if (!table->valid || memcmp(table->weights, w, sizeof(table->weights))) {
    memcpy(table->weights, w, sizeof(table->weights));
    memset(table->scores, 255, sizeof(table->scores));
    table->valid = 1;
  }
}

static void rb_motif_scores(struct rb_motif_table *table, unsigned char *seq,
                            int pos, int start, double *w, int *scores) {
  /* Caller scans offsets 6..20. The last read base precedes
     start even at the shortest spacing. Collapse two mismatch bits per base. */
  if (pos < 0) {
    scores[0] = shine_dalgarno_exact(seq, pos, start, w);
    scores[1] = shine_dalgarno_mm(seq, pos, start, w);
    return;
  }
  unsigned diff = mer_ndx(6, seq, pos) ^ 0x514u;
  diff = (diff | (diff >> 1)) & 0x555u;
  diff = (diff | (diff >> 1)) & 0x333u;
  diff = (diff | (diff >> 2)) & 0xf0fu;
  diff = (diff | (diff >> 4)) & 0x3fu;
  unsigned char *slot = table->scores[start-pos-6][diff];
  if (slot[0] == 255) {
    slot[0] = shine_dalgarno_exact(seq, pos, start, w);
    slot[1] = shine_dalgarno_mm(seq, pos, start, w);
  }
  scores[0] = slot[0];
  scores[1] = slot[1];
}
