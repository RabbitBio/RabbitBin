# Optional marker-guided binning

This workflow combines the native RabbitBin partition with nine other partitions
derived from the same assembly and alignments. It uses one set of parameters for
every dataset. The ordinary `rabbitbin bin` command keeps its existing behavior
and dependencies.

## Build once

Start in the repository root with a [source build](../../README.md#installation)
of the current branch. The helper programs were tested on Linux x86-64 with
Python 3.12, GCC, OpenMP, CMake, GNU patch and GNU time at `/usr/bin/time`.
The default build uses portable compiler flags. On x86-64 the HMM backend
uses SSE2. The scanner checks for AVX2 and AVX-512 at runtime and supplies
a scalar implementation. The native bin command also works without the
marker environment when the flag is absent.

```bash
python3.12 -m venv scripts/marker/venv
PYTHON="$PWD/scripts/marker/venv/bin/python"
"$PYTHON" -m pip install -r scripts/marker/requirements.txt
PYTHON="$PYTHON" bash scripts/marker/build.sh
```

The build fetches the pinned PyHMMER source and two
[MetaCAT reference files](https://github.com/liu-congcong/MetaCAT/tree/5de573fbce0a6549010b07002e278620a7da22b9/MetaCAT).
The builders verify SHA-256 checksums. The private HMMER libraries, reference
files and native helpers stay under `scripts/marker/bin/`. No system HMMER
installation is changed. The installed reference works offline.

The executable in `build/src/` finds this directory relative to its own
location. For a different build layout or an installed binary, set
`RABBITBIN_MARKER_HOME` to the absolute path of this built `scripts/marker`
directory. The launcher looks for `venv/bin/python` there and otherwise
uses `python3` from the environment.

## Run

Use the usual output prefix and either `--bam-list` or `--bam`. Supply an
uncompressed FASTA with unique sequence names and one coordinate-sorted
BAM per sample aligned against that assembly. See the
[RabbitBin input format](../../README.md#input-requirements). At least
one matched contig must be 5,000 bp or longer for estimating noise from
its halves. Use four or more threads.

```bash
build/src/rabbitbin bin --assembly assembly.fa --bam-list bam.list \
    --threads 16 --output results/out --marker
```

The selector sends one integer label per contig back to the same native
process. Its regular writer emits `results/out.members.tsv` (including
`TotalDepth`) and `results/out.bins.tsv`. Add `--bin-fasta` for sequences
or `--bioboxes` for CAMI output. The temporary working directory is removed
afterward. Marker mode defaults to seed 42, accepts an explicit `--seed`,
and uses a fixed inclusive minimum of **200,000 bp**. The separate
`--markers FILE` option is for the existing QC and refinement modes.

### Reusing features

The first run computes hits from this assembly with the HMMs under
`bin/reference/`. RabbitBin stores only the contig-to-marker table and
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
stage took, how long the merge waited for it, and the time to load the table.
A zero wait can still accompany CPU contention with the BAM scan.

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
partitions share a graph and recruitment profiles. Screening and HMM confirmation
overlap with BAM processing, and the scan can use idle HMM workers between
shards. The statistical models share their first iteration and compute
probabilities in bounded blocks. A compact bitmap rejects absent five-residue
words before reading their positions. HMM scoring overlaps the first delete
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
