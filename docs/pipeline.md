# Default pipeline and PMH validation

[Back to the README](../README.md)

## Overview

RabbitBin estimates dual-channel depth from the sorted BAMs and sketches the
assembly. It constructs a single sparse graph and runs Fisher-style label
propagation once. After depth splitting, the same abundance distance and
marker compatibility rule guide merging and recruitment. The [native marker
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
2. **Bounded candidate graph.** For more than 25,000 large contigs, the
   tiled graph builder uses mutual top-`--max-edges` PMH neighbourhoods
   (default 200). With three or more samples, the Spearman upper bound
   first excludes pairs that cannot reach the fixed edge threshold.
   Small assemblies retain the original direct PMH neighbour scan.
3. **Coverage-only edge weighting.** With one or two input samples, each
   candidate edge receives the mean ratio over informative coverage dimensions:

   $$w_{ij}=A_{ij}=\frac{1}{|\mathcal I_{ij}|}\sum_{\ell\in\mathcal I_{ij}}
   \frac{\min(x_{i\ell},x_{j\ell})}
        {\max(x_{i\ell},x_{j\ell})},\qquad 1\le S\le2.$$

   Here `x_i` contains the available coverage features, including ordinary and
   MAPQ-filtered depth for default BAM inputs. `I_ij` contains dimensions with
   nonzero coverage in at least one contig; its size is the number of valid
   coverage dimensions, not the sample count `S`. A shared zero is omitted; a
   zero on only one side contributes zero. An empty `I_ij` gives zero support.
   Per-feature normalization cancels within each ratio, so every informative
   dimension contributes equally. The same magnitude-based definition applies
   to single- and two-sample inputs, without correlation calculation or gating.

   With `S >= 3`, each candidate edge receives

   $$w_{ij}=\min\{\max(\rho_{ij},0),J^{\mathrm{cov}}_{ij}\}.$$

   Here `rho` is the Spearman correlation of the contigs' coverage feature
   vectors. `Jcov = sum_l min(x_il, x_jl) / sum_l max(x_il, x_jl)` is weighted
   Jaccard over the same dimensions. By default, each feature is divided by its
   mean across the retained large contigs, so library size differences do not
   dominate this magnitude term. Constant rank profiles
   have zero correlation support; an all-zero Jaccard denominator gives zero
   support.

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

5. **Depth splitting.** K-means uses log-transformed raw depth. Keep the
   best split when its silhouette is at least 0.70. Preserve every nonempty
   child and long singleton in the split partition. Transfer the member
   lists directly to the depth model. Split traversal order determines
   the initial cluster IDs, and input row order within each cluster fixes
   the floating-point accumulation order.

<a id="post-clustering"></a>

## Marker-constrained refinement

### Shared abundance distance

For each contig, let $A$ and $U$ be its all-read and MAPQ-filtered mean
depths across $m$ samples. Use the raw measurements before rank conversion.
Let $\lambda$ be the mean of all $U$ entries of long contigs. The $d=2m$
coordinates are

$$
x_i=\left[\sqrt{A_i},\ \sqrt{U_i/(\lambda+\sum_t U_{it})}\right].
$$

The first block preserves abundance magnitude. The second represents the
sample profile and downweights profiles with little MAPQ support. A zero
denominator produces an all-zero second block.

Use equal contig weights for each split cluster's mean $\mu_B$ and population
variance $v_B$. Pool only clusters with at least two members to estimate
the fixed within-cluster scale in coordinate $j$:

$$
s_j = \frac{\sum_{B:n_B\ge2} n_B v_{Bj}}
{\sum_{B:n_B\ge2}\sum_{i\in B} 2500/L_i},
\qquad
D(x,y)=\frac{1}{2d}\sum_{j=1}^{d}\frac{(x_j-y_j)^2}{s_j}.
$$

Here $L_i$ is length in bp. The reference length of 2,500 bp scales the
pooled scatter. It is independent of the contig length options. Clamp
negative roundoff in each variance to zero. If the pooled estimate is
nonpositive or there are no eligible clusters, use $10^{-8}$ for that
coordinate. Positive estimates below this value remain unchanged.

Let $M_X$ be the set of detected single-copy marker groups in a contig
or cluster $X$. Repeated hits in one group count as one presence. A
cluster carries the union of its members' sets. For both operations,
objects are compatible if their distance is at most one and their
marker sets are disjoint. A contig without hits passes the marker check.

### Marker-constrained cluster merging

Generate each pair of nonempty initial clusters once, including singletons.
Keep pairs with $D(\mu_A,\mu_B)\le1$ and disjoint marker group sets. Sort
by distance and then by the two split IDs in ascending order. For each
pair, find its current roots. Skip identical roots and recheck the marker
and distance conditions before joining. Update the centre as
$(n_A\mu_A+n_B\mu_B)/(n_A+n_B)$ and combine member counts, lengths and
marker sets. The candidate list and scale stay fixed throughout.

### Marker-constrained contig recruitment

Clusters reaching `--min-bin-size` (default 200,000 bp) become cores.
Freeze their centres and marker sets. For each unassigned long contig,
eligible short contig or member of a smaller cluster, find the nearest
core $B^*$ by depth alone. The minimum must be unique, even at zero.
Recruit contig $i$ only when

$$
D(x_i,\mu_{B^*})\le1\quad\text{and}\quad M_i\cap M_{B^*}=\varnothing.
$$

A tie or marker conflict leaves the contig unassigned. RabbitBin never
tries a different core. A single core still has to pass both checks.
With no core, all contigs remain unassigned.

Recruitment runs once. Each query is checked independently against the
original core, so two recruits can share a marker absent from that core.
Marker compatibility alone cannot guarantee bin purity.

### Exact batched search

The shared distance is the squared Euclidean distance in coordinates
$z_j(x)=x_j/\sqrt{2d\,s_j}$. Both operations use a unit radius in this
space. Recruitment also requires a unique nearest centre.

To preserve rounding at the radius and at ties, the implementation
subtracts coordinates before scaling, divides each squared difference
by $2s_j$ and averages in input order. It evaluates 32 independent
centres together, one per mask bit. The block width does not limit the
search. Each block passes its computed distances directly to the merge
candidate list or the recruitment search, including equality at the bound.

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
