# Native marker-guided binning

A standard Linux [source build](../../INSTALL.md) compiles the scanner,
HMMER scoring, composition projection, statistical fitting and selection
into `rabbitbin`. The [reference files](../../data/marker/README.md)
are installed in `share/rabbitbin/marker/`. The executable resolves them
relative to its own location. An explicit `RABBITBIN_MARKER_HOME` may point
to a copy of that directory. The program checks both hashes before reuse.

## Run

Supply a FASTA (plain or gzip) with unique sequence names and coordinate-sorted
BAMs aligned to that assembly. The default build needs no Python environment,
separate helper binaries or network access at runtime.

```bash
rabbitbin bin --assembly assembly.fa --bam-list bam.list \
    --threads 16 --output results/out
```

The usual output writer emits `results/out.members.tsv` with `TotalDepth`
and `results/out.bins.tsv`. Add `--bin-fasta` for sequences or `--bioboxes`
for CAMI output. Marker mode defaults to seed 42, accepts an explicit
`--seed`, and uses a fixed inclusive minimum of **200,000 bp**.

* `--no-marker` runs the ordinary base partition and bypasses the marker cache.
* `--marker` requires compatible inputs and reports an error on conflicting options.
* Automatic mode keeps the base workflow for depth tables, sequence-only runs,
  graph caches, CRAM, SNV mode, disabled dual depth, a different minimum bin
  size, or alternative graph and refinement options. The log gives the reason.
* Calibration uses matched contigs of at least 5,000 bp. If no such pair of
  halves is available, or if no bin has enough marker support, the program
  keeps the native partition and reports this in the log.
* `--markers FILE` supplies a separate contig map for QC or refinement.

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
disposable. Every invocation rescans the BAMs, builds the graph, creates
candidate partitions and reruns selection. The cache contains no bin
assignments or reference genome labels. Keep the directory private because
the table includes contig names.

The log reports whether hits were computed or reused, how much wall time the
stage took, how long selection waited for it, and the time to load the table.
A zero wait can still accompany CPU contention with the BAM scan.

## Optional Python reference implementation

This developer workflow retains intermediate files for comparisons. It
requires Python 3.12, GCC, OpenMP, CMake, GNU patch and GNU time. Use plain
FASTA and at least four CPU threads for this particular runner.

```bash
python3.12 -m venv scripts/marker/venv
PYTHON="$PWD/scripts/marker/venv/bin/python"
"$PYTHON" -m pip install -r scripts/marker/requirements.txt
PYTHON="$PYTHON" bash scripts/marker/build.sh
```

The reference uses the same two files and builds private helper libraries.
The C++ and Python implementations may differ near floating-point decision
boundaries. See the [accuracy comparison](../../docs/marker-performance.md).
Rebuild the helpers after updating. The seed writer now emits `RBSEED03`.
The scanner also reads `RBSEED02` files supplied with `--seeds` and skips
their obsolete per-profile thresholds.

### Retaining the diagnostic files

To keep the intermediate partitions and timing report, run the Python
entry point with a **new** directory. It recomputes hits unless you supply
`--marker-cache-dir DIR`. Use `--rabbitbin PATH` for a nonstandard build.

```bash
scripts/marker/venv/bin/python scripts/marker/run_pipeline.py \
    --assembly assembly.fa --bam-list bam.list \
    --threads 64 --output marker-run
```

* `final.members.tsv` contains the selected bins. The minimum is **200,000 bp**
  inclusive. Selection rechecks the remaining length after overlaps are removed.
* `baseline.members.tsv` is the native partition from the same run. It is useful
  for checking which contigs lacked sufficient marker evidence.
* `markers.tsv` maps contigs with hits to marker indices. `run.json` records
  parameters, tool hashes, commands, stage times and the final membership hash.
  The stages overlap, so their times do not add up to the elapsed time.
* `candidates/` and the other intermediate files belong to that run. Small groups
  may participate in intermediate merges. They do not bypass the output floor.

When ground truth is available, run RabbitBin's own evaluator separately.
Use the same gold file and cutoff for both membership tables.

```bash
build/src/rabbitbin amber --gold gold_len.binning \
    --members marker-run/final.members.tsv --min-bin-size 200000 \
    --threads 64 --output marker-run/metrics_per_bin.tsv
```

## What transfers to a new assembly

The external prior consists of 131 fixed profile HMMs, their curated score
cutoffs and their mapping to 120 marker groups. The archaeal and bacterial
panels contain 55 and 104 groups respectively, with overlap. This workflow
computes hits from each new assembly. It does not train on a gold partition,
read CAMI labels during binning or select a profile set by dataset name.

### Ungapped marker screening

The native and diagnostic paths share a [scanner](marker_scan.h). For an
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

### Bin selection

Marker conflicts constrain merges. The final selector favors bins with many
distinct markers and few duplicate markers. It rejects candidates with marker
recall below 20% in the selected panel or a nonpositive score. This can exclude
fragmented genomes, populations poorly represented by the panels, viruses and
eukaryotes. Marker recall is a selection heuristic. AMBER completeness and purity
require separate ground truth. The measured changes include the entire ensemble
and cannot be attributed to marker hits alone.

## Performance and checks

See the [current measurements](../../docs/marker-performance.md) for fresh and
repeated runs. The [initial benchmark](../../docs/marker-benchmark.md) also
compares the original marker branch and describes a transfer check on CAMI3.

One BAM scan provides both whole-contig and half-contig depth. The native
input workers take ready work from FASTA parsing, BAM shards, composition,
marker screening, HMM confirmation and graph tiles. When a source runs
out of work, its workers can immediately serve another source. The candidate
partitions share the graph and recruitment profiles. Independent label sweeps,
splitting, recruitment and model fits share an OpenMP team. Each ordered
label sweep and the final overlap decisions still run in sequence.
With `RB_TIMING=1`, the logged thread count is the available budget.
I/O waits, ordered updates and short final batches can leave workers idle.

For large inputs the graph can screen pairs using sums of correlated
coverage columns and a bound on the omitted differences. The bound follows
from Cauchy–Schwarz. A sample estimates whether screening saves work.
Every survivor still goes through the original dot-product test.

Composition counts grow in blocks. Rows used to fit the covariance retain
their full precision. A row needed only for projection can wait in byte
storage when all its integer counts fit. Overflow rows use the original
floating-point representation. Both paths normalize in the same order.

The statistical models share their first iteration, keep marker hits in
sparse rows and compute probabilities in bounded blocks. The selector
uses each partition's existing labels to find overlapping bins. A compact
bitmap rejects absent five-residue words before reading their positions.
HMM scoring overlaps the first delete
recurrence with match and insert calculations. It keeps one rolling backward
row for posterior expectations and reuses completed forward rows. Repeated
trace cells cache cumulative probabilities within a single region. Every
sample still draws its own random numbers.

The sequence-score backend skips unused alignment displays. On x86, its default
scoring mode flushes subnormal floating-point values to zero on HMM workers and
restores the previous floating-point mode on return. Add `--strict-hmm` to the Python runner to keep
the original subnormal handling when checking a new sample. Scores close to a
cutoff could give different decisions. Use separate output directories to
compare `markers.tsv` and `final.members.tsv`.

```bash
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    scripts/marker/venv/bin/python -m unittest discover -s scripts/marker -v
```

The native CTest suite includes comparisons against separately computed
partitions and a synthetic per-base depth check for both halves. The latter
requires samtools. Configure the native build with `-DNO_TESTING=OFF` and run
`ctest --test-dir build --output-on-failure`.
