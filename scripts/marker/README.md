# Native marker-guided binning

A standard Linux [source build](../../INSTALL.md) compiles the scanner,
HMMER scoring, depth modelling and marker-constrained refinement
into `rabbitbin`. The [reference files](../../data/marker/README.md)
are installed in `share/rabbitbin/marker/`. The executable resolves them
relative to its own location. An explicit `RABBITBIN_MARKER_HOME` may point
to a copy of that directory. The program checks both hashes before reuse.

## Binning

```bash
mkdir -p results
rabbitbin bin --assembly assembly.fa --bam-list bam.list \
    --threads 16 --output results/out
```

The usual outputs are `results/out.members.tsv` and `results/out.bins.tsv`.
Use `--bin-fasta` to write sequences. The seed defaults to 42 and the
output minimum to 200,000 bp. See [the pipeline](../../docs/pipeline.md)
for the merge and recruitment rules. An external `--markers` table is
only used for optional QC annotation.

### Reusing features

The first run computes hits from this assembly with the HMMs under
`share/rabbitbin/marker/`. RabbitBin stores only the contig-to-marker table and
validation hashes under `$XDG_CACHE_HOME/rabbitbin/markers/` (normally
`~/.cache/rabbitbin/markers/`). Use `--marker-cache-dir DIR` to choose another
location. `--no-marker-cache` bypasses both lookup and saving.

File metadata helps rule out a hit quickly. Reuse requires a full SHA-256
check of the assembly, matching reference and implementation fingerprints,
and an intact table. Replacing a file, moving it to another filesystem,
or rebuilding the backend can trigger a fresh extraction. The cache is
disposable. Every invocation rescans the BAMs and reconstructs the
graph and bin assignments. The log reports `[marker] computed` or
`[marker] hit`. Keep the cache directory private because it contains
contig names.

## What transfers to a new assembly

The external prior consists of 131 fixed profile HMMs, their curated score
cutoffs and their mapping to 120 marker groups. The archaeal and bacterial
panels contain 55 and 104 groups respectively, with overlap. This workflow
computes hits from each new assembly. It does not train on a gold partition,
read CAMI labels during binning or select a profile set by dataset name.

### Ungapped marker screening

The [native scanner](marker_scan.h) screens putative hits before HMM scoring. For an
open reading frame of length `n` and a profile of length `m`, a gapless
match of length `k` has `(n-k+1)(m-k+1)` possible pairs of starts. Summing
over every nonempty length gives

```text
a = min(n, m)
b = max(n, m)
N = a(a+1)(3b-a+1) / 6
```

Giving each placement and length combination equal weight costs `log2(N)`
bits to specify a match. The scanner sends a candidate to HMMER when its
ungapped log-odds score on a seed diagonal covers that cost, including
equality. This applies the [two-part minimum description length
principle](https://arxiv.org/pdf/math/0406077#page=11) to the
[position-specific scores](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1002195).
The count includes all placements even though seeds select only some
diagonals. This heuristic can miss hits. Final confirmation still uses each
profile's curated TC or GA cutoff.

## Implementation

The [pipeline](../../src/marker/pipeline.cpp) connects the scanner and
[dual-depth transform](../../src/marker/prepare.cpp) to the split partition.
The [model](../../src/marker/model.cpp) pools within-cluster variation and
uses the same abundance distance and marker compatibility check for merging
and recruitment. A contig that shares a marker group with its nearest core
stays unassigned. Each query uses the core's marker set at the end of
merging, so recruits are never checked against one another. The installed
`marker.py` is read as reference data.
