# Default pipeline and PMH validation

[Back to the README](../README.md)

## V6-QU

RabbitBin estimates dual-channel depth from the sorted BAMs and sketches the
assembly. It constructs a single sparse graph and runs Fisher-style label
propagation once. Depth splitting, marker-constrained merging and one
calibrated recruitment pass operate on that partition. The [native marker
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

## Marker-constrained merging and calibrated recruitment

1. **Depth split.** The original K-means step tests splits in log-depth
   space, retaining the best split if its silhouette is at least 0.70.
   Singleton long contigs and small split children remain available.
   Clusters of at least 20,000 bp enter the merge. Smaller clusters release
   their members for recruitment. This internal floor is independent of the
   default 200,000 bp output minimum.
2. **Shared statistics.** The FASTA reader supplies the same canonical 4-mer
   counts to sketching and refinement. Refinement projects the square roots
   of 136 frequencies onto 32 principal components fitted on large contigs.
   It appends log-transformed, sample-normalized all-read depth. Each cluster
   accumulates one weighted mean and variance per coordinate, using weights
   `min(length / 2500, 20)`. The pooled within-cluster scatter divided by
   the sum of `weight * 2500 / length` gives an empirical scale per coordinate.
3. **Neighbour union (U).** Each cluster looks up eight nearest centres
   in the combined composition and depth space. Skip self matches. An
   unordered pair is considered once if either centre lists the other.
   This avoids losing a one-way relation because of the numerical order
   of the cluster IDs. The clusters must have disjoint marker groups and
   a mean squared centre difference of at most one after division by
   the sum of their per-coordinate uncertainty estimates. Process pairs
   in ascending distance order, checking both conditions again against the
   current merged clusters. Each merge updates the weighted mean and
   variance directly, including the between-cluster variation.
4. **One recruitment pass.** Merged clusters reaching `--min-bin-size`
   become fixed cores. For each unassigned long or short contig, take the
   union of up to six nearest cores by composition and six by depth.
   The Gaussian score uses the core variance plus the empirical scale
   multiplied by `2500 / length`. To calibrate the score on the core's own
   members, assume one additional independent, zero-mean perturbation of
   that length-dependent variance. Add this variance to both the expected
   squared residual and the scoring variance. This gives an expected score
   for each full core member without sampling or refitting the model.
   A proposal must reach the first percentile of these scores across all
   core members and have normalized probability at least 0.90 among its
   candidate cores.
5. **Per-core quality check (Q).** Calculate the following score for each
   of the two overlapping marker panels, using its own size `m`, number
   of present groups `u`, duplicated groups `d` and excess copies `e`.

   $$Q = u/m - 0.5 d / \max(1,u) - 0.5 e/m.$$

   Compare the larger of the two panel scores before and after the
   proposed additions to each core. If the score drops, leave those
   additions unassigned. Otherwise keep them. The original members stay
   fixed. No second assignment pass, alternative partition or bin ranking
   is involved. With no detected markers both scores are zero.

### PMH representation validation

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
