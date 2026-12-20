# Default pipeline and PMH validation

[Back to the README](../README.md)

## Overview

RabbitBin estimates dual-channel depth from the sorted BAMs and sketches the
assembly. It constructs a single sparse graph and runs Fisher-style label
propagation once. The [native marker scanner](../scripts/marker/README.md)
can run concurrently with graph construction. Marker groups constrain label
moves, merges and recruitment. The graph and post-clustering use the same
depth coordinates. No reference genome labels are needed.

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

   The portable screen batches dot products of normalized ranks. On CPUs
   supporting AVX-512 VNNI, the program can also use exact integer dot
   products when twice the centered ranks fit in signed bytes. This works
   through 128 samples, including tied ranks. Both paths recheck uncertain
   comparisons in double precision before PMH selection. Edge scoring always
   uses the original normalized ranks. The sample count limit for byte
   encoding places no restriction on the number of worker threads.
3. **Edge weighting.** For $m$ samples let $A$ and $U$ denote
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

   Let $w$ denote this depth score and $p$ the fraction of matching
   nonempty PMH registers (matches divided by sketch width), corrected
   for the median random-pair background $b_0$ on large contigs.
   For $b_0<1$, use $p=\mathrm{clip}((\mathrm{matches}/k-b_0)/(1-b_0),0,1-10^{-6})$
   with $k$ registers. Apply the depth cutoff first. For surviving pairs,
   Fisher receives

   $$w'=\tau+p(w-\tau).$$

   PMH scales the margin above the cutoff, leaving the retained edge set
   unchanged. Compute the PMH support for this step in double precision.
   The single-precision values in the neighbour heaps can round differently.
   Optional GFA links keep their fixed weight.

   For **three or more samples**, store $\sqrt{U_j/(\lambda+\sum_t U_t)}$,
   where $\lambda$ is the mean MAPQ depth over large contigs and samples.
   A zero denominator gives a zero vector. Use Spearman correlation with
   average ranks for ties as $s_U$, clipping negative values to zero.
   A constant profile gives zero correlation support. The edge weight
   is $\min(s_A,s_U)$.

   Edges below `tau = 0.7153318629591614` are dropped. This fixed cutoff
   is the neutral point at which two unadjusted equal-weight Fisher supports have the
   same score as one support. It is the unique solution in `(0, 1)` of

   $$(1-\tau)[1-2\ln(1-\tau)]=1.$$

   This adopts the two-term Fisher soft truncation boundary on the weight scale
   ([Zaykin et al., 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2569904/))
   as a local scoring consistency rule.

## Clustering

4. **Marker-constrained Fisher label propagation.** Each large contig
   starts with its own label. The same rule applies at every sample count.
   Visit contigs in a fixed seeded order. For each candidate label $B$,
   let $k$ be the number of neighbours in $B$. Group those neighbours
   by their exact MAPQ representation from graph construction, using
   unit ranks for three or more samples and raw MAPQ depths otherwise.
   A neighbour with zero MAPQ depth in any sample forms its own group
   so that shared absences cannot establish a repeated observation.

   Let $g$ be the number of groups. Count the cutoff contribution
   $c=-\ln(1-\tau)$ once per group, then include every edge's
   log support above the cutoff. Compute one score per label.

   $$X_{iB}=g c+\sum_{j\in N_i\cap B}\ln\frac{1-\tau}{1-w_{ij}},
   \qquad S_{iB}=F_{\chi^2_{2k}}(2X_{iB}).$$

   This subtracts $(k-g)c$ from the ordinary log sum and retains the
   edge count for the degrees of freedom. With $g=k$ the score reduces
   to the original Fisher transform. Repeated profiles can change the
   winning label, so the two-edge neutrality identity above applies
   only to separate groups. An optional GFA link below the cutoff contributes
   its original log support separately. The score ranks labels and has no
   calibrated significance interpretation. The optional confidence output
   uses the same scores on the final labels.

   Keep the current label if its score is within
   `1e-12` of the best score. Otherwise, select the first label with the
   highest score in neighbour order.

   Check the contig's marker groups against all members of the winning
   label, including non-neighbours. If any group overlaps, keep the
   current label for this sweep without trying another label. A later
   sweep can retry if another member has moved out. An accepted move
   releases the groups in the source label and reserves them in the target.
   The parallel schedule preserves the seeded order for neighbours and
   for contigs sharing any marker group.
   A contig that returns to an earlier label is frozen to break cycles.
   Propagation stops after a complete sweep with no changes.

   Each group may occur on at most one contig per label. Multiple hits of
   the same group on one contig count once. This constraint applies to
   detected groups and does not guarantee genome purity.

<a id="marker-constrained-refinement"></a>

## Post-clustering

### A shared distance for refinement

Use the two stored depth channels described above, before the rank projection
used in graph construction. For cluster $B$, contig lengths $L_i$ and
coordinate $j$ in either channel, form the length-weighted centre

$$\mu_{Bj}=\frac{\sum_{i\in B}L_i x_{ij}}{\sum_{i\in B}L_i}.$$

Let $\mathcal F$ contain all Fisher clusters with at least two members.
Estimate each coordinate's scale once from this partition. Each cluster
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

### Common ranking for merging and recruitment

For one or two samples, pool canonical 4-mer counts and base counts for
each Fisher cluster without counting across contig boundaries. Sketch
the pooled counts with the same background correction and register count
as in graph construction. Repeat for the frozen cores after merging.
Even for label-only output, these runs retain the sequence views for
pooling. With three or more samples, refinement requires no sketches.

Let $P=p$ (the background-corrected PMH similarity) for one or two
samples and $P=1$ otherwise. Depth supplies the margin, and $P$ scales
it. On the graph the margin above the cutoff is $W-\tau$, for depth
weight $W$. After the depth test, the Fisher weight can be written as
$\tau+P(W-\tau)$. For three or more samples this is implemented as $W$
directly, without reading PMH again.

For a refinement distance $d$, rank by decreasing support

$$S(P,d)=P(1-d).$$

Merging uses the joint distance. Recruitment compares the two channel
distances separately when both are observed. The search domains differ.

| Samples | Refinement ranking key (higher wins) | Recruitment search | Score requirement |
|---|---|---|---|
| One or two | $p(1-d)$ | Observed cores within $D\le 1$ | Strictly positive |
| Three or more | $-d$ | All observed cores | No per-channel cutoff |

With PMH, nonpositive scores cannot win, so clipping to zero is unnecessary.
Empty registers never match, and a background of one gives no support in
refinement. For depth alone the implementation drops the constant one from
$1-d$ to avoid rounding distinct distances to a tie. In both modes, the
final joint radius and marker veto still apply. The graph and refinement
use different depth scales.

### Marker-constrained merging

Pass intact Fisher clusters and isolated large contigs to the global merge.
A join requires distinct roots within $D\le 1$ and
disjoint marker sets. With at least three samples, each current centre
must also have a nonconstant MAPQ channel. A successful join updates the
length-weighted centre and unions the marker sets. Recheck the current
roots before each join, since earlier joins can change either condition.

Generate candidate pairs once over all observed
eligible centres, including singletons. Keep pairs within the radius
with disjoint marker sets. With one or two samples, process positive
$S(p,D)$ scores in descending order. With three or more, process distances
in ascending order. Break ties by the pair of component IDs. The order
stays fixed as roots change. The blocked search evaluates
up to 32 centres at once and covers the full radius.

### Marker-constrained recruitment

Freeze all cores reaching the minimum output length (default 200,000 bp),
including those with constant MAPQ. Short contigs and members of smaller
components enter one parallel recruitment pass. Queries with no depth
are ineligible. For three or more samples, queries with constant MAPQ
are also ineligible.

1. With one or two samples, search observed cores within $D\le 1$.
   Require the same unique positive maximum of $S(p,D_A)$ and $S(p,D_U)$.
   For a query without MAPQ signal use the unique positive maximum of
   $S(p,D)$ instead. With three or more samples, search all observed
   cores and require the same unique minimum distance in both channels.
2. Test only that target. Require $D\le 1$ and disjoint marker groups.
   With three or more samples a core with constant MAPQ still competes
   in the search but cannot accept a recruit.
3. Resolve competition among eligible recruits carrying markers in order of
   increasing joint distance, breaking ties by internal contig ID. Accept a
   contig only if all its groups are still free in the target. Reserve all
   its groups together. This includes hits on both long and short contigs.

Ties in the core search, channel disagreements and marker conflicts
leave the query unassigned. Recruitment never retries a different target.
Core centres stay fixed throughout the pass.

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
