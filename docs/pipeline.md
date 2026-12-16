# Default pipeline and PMH validation

[Back to the README](../README.md)

## Overview

RabbitBin estimates dual-channel depth from the sorted BAMs and sketches the
assembly. It constructs a single sparse graph and runs Fisher-style label
propagation once. Edge scoring and post-clustering share both depth
similarities. Markers can support splits and block merges. The [native marker
scanner](../scripts/marker/README.md) can run concurrently with the graph
work. No reference genome labels are needed.

**Contig partitioning**

Contigs are split by length into three groups:

| Group | Length | Role |
|-------|--------|------|
| large | ≥ `--min-contig` (default 2500) | sketched, graphed, clustered |
| small | ≥ `--min-small-contig` and < `--min-contig` (default 1000–2499) | held back, recruited into finished bins |
| discarded | < `--min-small-contig` | dropped at parse time |

Both bounds are user-settable: `--min-contig` accepts any value ≥ 1500 and
`--min-small-contig` any value ≥ 1000, so the recruitment window is
`[--min-small-contig, --min-contig)` and is 1000–2500 bp at the defaults.

**Graph construction**

1. **4-mer PMH sketching.** Each large contig is represented by a weighted
   ProbMinHash sketch over canonical 4-mers, with `--sketch-m`
   (default 500) registers. The default weight measures enrichment relative
   to the contig's own base composition:

   $$w_c(x)=\frac{f_c(x)/\sum_y f_c(y)}{e_c(x)},
   \qquad
   e_c(x)=P_c(x)+\mathbf{1}_{x\neq\operatorname{rc}(x)}P_c(\operatorname{rc}(x)),
   \qquad
   P_c(x)=\prod_{\ell=1}^{4}\pi_c(x_\ell).$$

   Here `f_c(x)` counts canonical 4-mer occurrences, `pi_c(b)` is the frequency
   of base `b` among the contig's A/C/G/T bases, and `rc(x)` is the reverse
   complement of `x`. Palindromic 4-mers (`x = rc(x)`) are counted once and
   therefore use `e_c(x)=P_c(x)` rather than `2P_c(x)`. A denominator at or
   below `1e-14` gives zero weight.
2. **Bounded candidate graph.** The tiled graph builder uses mutual top-`--max-edges` PMH neighbourhoods
   (default 200). With at least three samples, a positive PMH pair must satisfy $s_U \\ge \\tau$ before it can
   enter either endpoint's top-N heap. Here $s_U$ is the same MAPQ rank
   similarity used for final coverage edge weights.
   Screening before admission can change which pairs fill the available
   slots. With one or two samples the same mutual PMH search runs without
   a rank screen. The candidate rule is independent of assembly size.
3. **Coverage-only edge weighting.** For $m$ samples let $A$ and $U$ denote
   all-read and MAPQ-filtered depths. Let $a_j$ be the mean all-read depth
   among large contigs in sample $j$. Store $x_j=\sqrt{A_j}$ and use the
   same absolute similarity for every sample count.

   $$s_A(x,y)=\max\left(0,1-\frac1m\sum_{j=1}^m
   \frac{|x_j-y_j|}{\sqrt{a_j}}\right).$$

   For **one or two samples**, store raw $U$ as the relative channel.
   Its similarity $s_U$ is the mean of the smaller depth divided by the
   larger, skipping jointly zero entries. If all entries are skipped,
   this channel contributes zero distance and has zero edge weight.
   Average $s_A$ and $s_U$ weighted by the number of samples with a
   nonzero observation on either side in each channel. An edge with
   no observations has weight zero.

   For **three or more samples**, store $\sqrt{U_j/(\lambda+\sum_t U_t)}$,
   where $\lambda$ is the mean MAPQ depth over large contigs and samples.
   A zero denominator gives a zero vector. Use Spearman correlation with
   average ranks for ties as $s_U$, clipping negative values to zero.
   A constant profile gives zero correlation support. The edge weight
   is $\min(s_A,s_U)$.

   Edges below `tau = 0.7153318629591614` are dropped. This fixed cutoff
   is the neutral point at which two equal-weight Fisher supports have the
   same score as one support. It is the unique solution in `(0, 1)` of

   $$(1-\tau)[1-2\ln(1-\tau)]=1.$$

   This adopts the two-term Fisher soft truncation boundary on the weight scale
   ([Zaykin et al., 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2569904/))
   as a local scoring consistency rule.

**Clustering**

4. **Fisher label propagation.** Each contig moves to the label whose incident
   edges carry the most aggregated support, combined by a Fisher-style
   nonlinear transform of the edge weights. Contigs are visited in a fixed
   order. A contig retains its current label when it is tied for the highest
   score; a contig that revisits an earlier label is frozen to break strict-score
   cycles. Propagation stops after a complete round with no label changes.

<a id="marker-constrained-refinement"></a>

## Post-clustering

### Shared abundance distance

Use the same two similarities as edge scoring. Form centres $\mu_B$ by
averaging the stored coordinates with contig length as the weight.
For three or more samples, rank the MAPQ channel after averaging.
For each channel $c$ use the edge cutoff $\tau$ to define its distance.

$$D_c(x,y)=\frac{1-s_c(x,y)}{1-\tau},\qquad D=(D_A+D_U)/2.$$

### A single marker-supported split decision

For each Fisher cluster of $n\ge2$ contigs, measure dispersion in each channel.

$$S_c(B)=\frac{2}{n-1}\sum_{i\in B} D_c(x_i,\mu_B).$$

* If distinct contigs carry the same marker, split when $(S_A+S_U)/2>1$.
* Otherwise, split only with at least three samples and both scores above 1.

A qualifying cluster releases its members as singletons. Other clusters
remain intact. All units enter a single global merge, preserving Fisher
traversal order and member input order. The merge can reunite released
members or group them with members of other clusters.

### Marker-constrained cluster merging

Each cluster carries the union of its members' marker groups. Generate pairs
of clusters with observed depth once, including singletons. Keep pairs with
$D(\mu_A,\mu_B)\le1$ and disjoint marker sets. Sort by distance and then
by the two cluster IDs. Before each join, recheck the current roots, marker
sets and distance. Combine marker sets and update the centre by weighting
each cluster by its total length. The candidate list stays fixed.
Refresh the MAPQ ranks after each join when using Spearman correlation.

### Nearest-centre recruitment

Freeze the centres and marker unions of clusters reaching `--min-bin-size` (default 200,000 bp).
For each unassigned contig, including members of smaller clusters, find
the unique nearest core in each depth channel using that channel's terms
of $D$. Both channels must choose the same core. If the contig has no MAPQ
signal, use the unique minimum of the joint distance instead.

Merging and recruitment share the compatibility test
$D(X,Y)\\le1$ and $M_X\\cap M_Y=\\varnothing$. The radius is mathematically
equivalent to $(s_A+s_U)/2\\ge\\tau$. Both paths use the original mean of
the two normalized distances for the floating-point comparison. Search
all observed centres before testing the chosen core. A tie or a marker
conflict leaves the query unassigned. All-zero dual profiles cannot
establish a match. With at least three samples a constant MAPQ profile
has zero rank similarity and cannot pass the joint radius even at $s_A=1$.

Recruitment reads assembly-wide marker hits for long and short contigs,
including released members. The parallel pass uses frozen core marker
sets throughout, so two recruits may share a marker absent from the core.

### Exact batched search

The search evaluates up to 32 centres together. The block width does
not limit the search. The merge and recruitment radius includes equality.

Recruitment visits centres in increasing ID order. Merging sorts the full
distance and ID keys and processes joins sequentially. Each join rechecks
the current roots because earlier joins can change both centres and markers.

## PMH representation validation

`--validate-pmh-gold` is a terminal, gold-aware diagnostic for testing the PMH
candidate representation independently of abundance and clustering. It samples
large contigs under `--seed`, computes their exact sequence-only PMH top-N lists
from the same packed winner representation used by graph construction, writes a
TSV, and exits before constructing the production graph. Gold labels never enter
the normal binning path.

```bash
rabbitbin bin \
  --assembly contigs.fa \
  --bam-list bams.txt \
  --output validation/run \
  --sketch-m 500 \
  --seed 42 \
  --validate-pmh-gold gold.binning \
  --validate-pmh-queries 1000 \
  --validate-pmh-top 400
```

The report includes candidate precision, recall against all recoverable
same-genome contigs, the fractions of queries with at least 1, 5, and 10
same-genome neighbours, and MRR at N = 50, 100, 200, and 400. This mode is for
controlled evaluation only and requires CAMI/bioboxes-style gold assignments.

`--audit-graph-gold` is the complementary production-path diagnostic. It loads
gold labels only after candidate generation and abundance edge scoring, reports
true/false candidate and retained edges plus per-contig true-neighbour coverage,
and then lets the unchanged binning path continue. The pure-PMH and production
reports must not be conflated: the latter also reflects the abundance-feasibility
gate and mutual-neighbour requirement.
