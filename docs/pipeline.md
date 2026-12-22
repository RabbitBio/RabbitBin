# Default pipeline and PMH validation

[Back to the README](../README.md)

## Overview

RabbitBin estimates dual-channel depth from the sorted BAMs and sketches the
assembly. It constructs a single sparse graph and runs Fisher-style label
propagation once. The [native marker scanner](../scripts/marker/README.md)
can run concurrently with graph construction. Marker groups constrain label
moves, merges and recruitment. Graph scoring and refinement derive their
features from the same two depth channels. No reference genome labels are needed.

**Contig partitioning**

Contig length determines which stages process each sequence.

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

   The 256 possible 4-mers form 120 reverse-complement pairs and 16
   self-reverse-complementary words. RabbitBin assigns the 136 canonical
   words byte IDs 1–136 in ascending canonical key order. Each register
   stores the winning word's ID directly. Zero denotes an empty register.
   SIMD comparisons count equal nonzero IDs at corresponding positions.
   This encoding distinguishes all canonical words exactly. The empirical
   background correction still accounts for unrelated contigs that share
   genuine winners.
2. **Absolute depth screening.** At every sample count $m$, compute the
   absolute similarity of large contigs $i$ and $j$ in each raw depth channel
   $Z\in\{A,U\}$. Here $A$ denotes all-read depth, $U$ denotes MAPQ-filtered
   depth and $\bar Z_t$ is the mean over large contigs in sample $t$.

   $$Q_Z(i,j)=\max\left(0,1-\frac1m\sum_{t=1}^m
   \frac{|\sqrt{Z_{it}}-\sqrt{Z_{jt}}|}{\sqrt{\bar Z_t}}\right).$$

   A column with $\bar Z_t\le 10^{-12}$ contributes zero to the sum.
   The denominator remains $m$.

   At every sample count, average the two absolute similarities **after**
   clipping each one. Both use raw depths, including the MAPQ channel.

   $$Q_{ij}=\frac{Q_A(i,j)+Q_U(i,j)}{2}.$$

   A pair must satisfy $Q_{ij}\ge\tau$ to enter the PMH neighbour search,
   where $\tau=0.7153318629591614$ is the Fisher cutoff.
3. **Mutual PMH neighbours.** Rank eligible neighbours by background-corrected
   PMH similarity. Keep pairs with positive similarity and reciprocal top-N
   membership (`--max-edges`, default 200). Even a constant profile can occupy
   a slot at this step. Pairs rejected at the next step leave the list shorter,
   so moving relative depth screening before ranking can change the graph.
4. **Edge weighting.** Compute the mean relative similarity $R_{ij}$ for
   mutual neighbours. For **three or more samples**,
   rank each channel separately within each contig. Use raw $A$ and
   the stabilized MAPQ profile $\tilde U_j=\sqrt{U_j/(\lambda+\sum_t U_t)}$,
   where $\lambda$ is the mean MAPQ depth over large contigs and samples.
   A zero denominator gives a zero profile. Average tied ranks and assign
   zero correlation to a comparison involving a constant profile.

   $$R_{ij}=\frac{\rho(A_i,A_j)+\rho(\tilde U_i,\tilde U_j)}{2}.$$

   Here $\rho$ is Spearman correlation. Both correlations keep their signs.

   For **one or two samples**, compute weighted Jaccard on the raw depths
   of each channel $Z\in\{A,U\}$, then average the two similarities.

   $$R_Z(i,j)=
   \frac{\sum_{t=1}^{m}\min(Z_{it},Z_{jt})}
        {\sum_{t=1}^{m}\max(Z_{it},Z_{jt})},
   \qquad R_{ij}=\frac{R_A(i,j)+R_U(i,j)}{2}.$$

   If both profiles are zero throughout a channel, set $R_Z=1$.
   Discard the pair if both contigs have zero depth in both channels.
   At every sample count, require both means to reach the cutoff.

   $$C=\min(Q_{ij},R_{ij}),\qquad C\ge\tau.$$

   For each surviving pair, the Fisher edge weight is

   $$w=\begin{cases}
   \tau+p(C-\tau), & m\in\{1,2\},\\
   C, & m\ge 3.
   \end{cases}$$

   With one or two samples, PMH scales only the margin above the cutoff.
   Here $p$ is the fraction of matching nonempty PMH registers corrected
   for the median random-pair background $b_0$ on large contigs.
   For $b_0<1$, use $p=\mathrm{clip}((\mathrm{matches}/k-b_0)/(1-b_0),0,1-10^{-6})$
   with $k$ registers. At $b_0=1$ the correction has a zero denominator,
   so graph construction, merging and recruitment all use the raw match
   fraction capped at $1-10^{-6}$. Compute this support in double precision.
   The single-precision values in the neighbour heaps can round differently.
   Optional GFA links keep their fixed weight.

   The fixed cutoff $\tau$ is the neutral point at which two equal-weight
   Fisher supports have the same score as one support. It is the unique solution in `(0, 1)` of

   $$(1-\tau)[1-2\ln(1-\tau)]=1.$$

   This adopts the two-term Fisher soft truncation boundary on the weight scale
   ([Zaykin et al., 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2569904/))
   as a local scoring consistency rule.

## Clustering

4. **Marker-constrained Fisher label propagation.** Each large contig
   starts with its own label. The same rule applies at every sample count.
   Visit contigs in a fixed seeded order. For each neighbouring label,
   combine the weights of all edges from the contig to that label using
   the Fisher transform. Keep the current label if its score is within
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

Use $\sqrt{A}$ for all-read depth. The second channel is raw $U$ for
one or two samples and $\tilde U$ for three or more. Graph ranks and
column normalization are used only during graph construction.
For cluster $B$, contig lengths $L_i$ and
coordinate $j$ in either channel, form the length-weighted centre

$$\mu_{Bj}=\frac{\sum_{i\in B}L_i x_{ij}}{\sum_{i\in B}L_i}.$$

Let $\mathcal F$ contain all Fisher clusters with at least two members.
Estimate each coordinate's scale once before splitting. Each cluster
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

### One depth-based split per eligible Fisher cluster

Consider each Fisher cluster with $n\ge 3$ contigs and a total length
of at least `--min-bin-size` (default 200,000 bp). Scale the same
two depth channels using the fixed Fisher dispersions,
$z_{ij}=x_{ij}/\sqrt{2v_j}$. The joint distance is then
$D(i,k)=\|z_i-z_k\|_2^2/(2m)$. K-means and its silhouette use these
coordinates. K-means minimizes squared Euclidean distances, while the
silhouette uses Euclidean distances $\sqrt{2mD(i,k)}$. The common factor
cancels in the silhouette ratio. Merging and recruitment evaluate $D$
using the stored weights. They check MAPQ variation before rescaling.
For each $k=2,\ldots,\min(6,n-1)$, run K-means++ with ten starts and up
to 200 Lloyd iterations per start. Keep the first fit with the smallest
within-cluster sum of squared distances.

For each $k$, score the retained fit by mean Euclidean silhouette on up to
600 randomly sampled members. A singleton contributes zero. Skip samples containing only one
cluster or only singletons. Choose the highest score, preferring smaller
$k$ on ties. Accept the split only if the score reaches **0.70**. Each
parent has its own random stream derived from `--seed` and its original
traversal index, independent of worker scheduling.

Recompute the length-weighted centres and marker sets of the nonempty
children. They enter global merging in parent and cluster order, even if
shorter than `--min-bin-size`. The depth scales remain fixed. There is
no recursive split.

### Common ranking for merging and recruitment

For one or two samples, pool canonical 4-mer counts and base counts for
each merge unit without counting across contig boundaries. Sketch
the pooled counts with the same background correction and register count
as in graph construction. Repeat for the frozen cores after merging.
Even for label-only output, these runs retain the sequence views for
pooling. With three or more samples, refinement requires no sketches.

Let $P=p$ (the background-corrected PMH similarity) for one or two
samples and $P=1$ otherwise. Depth supplies the margin, and $P$ scales
it. On the graph the margin above the cutoff is $C-\tau$. After the depth
test, the Fisher weight can be written as $\tau+P(C-\tau)$. For three or
more samples the implementation uses $C$ directly without reading PMH again.

For a refinement distance $d$, rank by decreasing support

$$S(P,d)=P(1-d).$$

Merging uses the joint distance. Recruitment compares the two channel
distances separately when both are observed. The search domains differ.

| Samples | Refinement ranking key (higher wins) | Recruitment search | Score requirement |
|---|---|---|---|
| One or two | $p(1-d)$ | Observed cores within $D\le 1$ | Strictly positive |
| Three or more | $-d$ | All observed cores | No per-channel cutoff |

Empty registers never match. A nonpositive ranking score $S(P,d)$ cannot
win in the PMH path. For depth alone the implementation drops the constant
one from $1-d$ to avoid rounding distinct distances to a tie. In both modes, the
final joint radius and marker veto still apply. The graph and refinement
use different depth scales.

### Marker-constrained merging

The global merge includes unsplit clusters, split children and isolated large contigs.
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
