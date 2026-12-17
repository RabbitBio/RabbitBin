# Default pipeline and PMH validation

[Back to the README](../README.md)

## Overview

RabbitBin estimates dual-channel depth from the sorted BAMs and sketches the
assembly. It constructs a single sparse graph and runs Fisher-style label
propagation once. The graph and post-clustering use the same depth
coordinates. Post-clustering estimates the variation within Fisher clusters
to scale distances for splitting, merging and recruitment. The [native marker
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
   (default 200). With at least three samples, a positive PMH pair must satisfy $s_U \ge \tau$ before it can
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

### A shared distance for refinement

Use the two stored depth channels described above, before the rank projection
used in graph construction. For cluster $B$, contig lengths $L_i$ and
coordinate $j$ in either channel, form the length-weighted centre

$$\mu_{Bj}=\frac{\sum_{i\in B}L_i x_{ij}}{\sum_{i\in B}L_i}.$$

Let $\mathcal F$ contain all Fisher clusters with at least two members.
Estimate each coordinate's scale once, before any split. Each cluster
contributes equally, regardless of how many contigs it contains.

$$v_j = \frac{1}{|\mathcal F|}\sum_{B\in\mathcal F}
\frac{\sum_{i\in B}(x_{ij}-\mu_{Bj})^2}{|B|-1}.$$

Use $10^{-8}$ for a zero estimate or when there are no multi-member clusters.
For $m$ samples, define a distance for each channel $c$ and a joint distance

$$D_c(x,y)=\frac{1}{m}\sum_{j\in c}\frac{(x_j-y_j)^2}{2v_j},
\qquad D(x,y)=\frac{D_A(x,y)+D_U(x,y)}{2}.$$

The implementation stores $1/(2v_j)$ and accumulates the joint sum in
coordinate order over all $2m$ terms. The graph cutoff $\tau$ applies
during graph construction. Refinement uses an inclusive unit radius.

### Marker-supported splitting on the existing graph

For each cluster with $n\ge 2$ members, compute

$$S_c(B)=\frac{2}{n-1}\sum_{i\in B}D_c(x_i,\mu_B).$$

* If distinct contigs carry the same marker group, split when $(S_A+S_U)/2>1$.
* Otherwise, split only with at least three samples and both scores above 1.

Keep other clusters intact. In each cluster selected for splitting,
start with one component per contig. Visit the positive internal edges
of the Fisher graph in decreasing weight order, breaking ties by the pair
of endpoint IDs. For each edge, try to join the current components of its
endpoints. Only these internal edges can propose local joins. Number the
resulting components by first member and pass them to the global merge
with intact clusters and isolated long contigs.

### Marker-constrained joins

Both local and global joins require distinct roots within $D\le 1$ and
disjoint marker sets. With at least three samples, each current centre
must also have a nonconstant MAPQ channel. A successful join updates the
length-weighted centre and unions the marker sets. Recheck the current
roots before each join, since earlier joins can change either condition.

For the global merge, generate candidate pairs once over all observed
eligible centres, including singletons. Keep pairs within the radius
with disjoint marker sets. Process them in increasing distance order,
breaking ties by the pair of component IDs. The blocked search evaluates
up to 32 centres at once and covers the full radius.

### Nearest-centre recruitment

Freeze all cores reaching the minimum output length (default 200,000 bp),
including those with constant MAPQ. Short contigs and members of smaller
components enter one parallel recruitment pass. Queries with no depth
are ineligible. For three or more samples, queries with constant MAPQ
are also ineligible.

1. Search all observed cores. Require the same unique nearest core in
   each channel. With one or two samples and no MAPQ signal in the query,
   use the unique minimum of the joint distance instead.
2. Test only that target. Require $D\le 1$ and disjoint marker groups.
   With three or more samples a core with constant MAPQ still competes
   in the search but cannot accept a recruit.
3. Leave ties, disagreements and vetoed queries unassigned. Never retry a
   different core. Use the assembly-wide marker hits of both long and
   short contigs. Recruits do not change the frozen centres or marker
   sets, so they can share a marker absent from the original core.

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
