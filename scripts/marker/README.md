# Optional marker-guided binning

This workflow combines the native RabbitBin partition with nine other partitions
derived from the same assembly and alignments. It uses one set of parameters for
every dataset. The ordinary `rabbitbin bin` command keeps its existing behavior
and dependencies.

## Build once

Start in the repository root with a [source build](../../README.md#installation)
of the current branch. Use `--rabbitbin PATH` if the executable is outside
`build/src/rabbitbin`. The helper programs were tested on Linux x86-64 with
Python 3.12, GCC, OpenMP, CMake, GNU patch and GNU time at `/usr/bin/time`.
Build on the target CPU because the helpers use `-march=native`.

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

## Run

Supply an uncompressed FASTA with unique sequence names, one coordinate-sorted
BAM per sample mapped against that assembly, and a **new** output directory.
Use the [RabbitBin BAM list format](../../README.md#input-requirements).
The model needs at least one matched contig of 5,000 bp or longer to estimate
noise from its two halves. The thread setting must be at least four.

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

The [benchmark report](../../docs/marker-benchmark.md) gives timings against
both original branches, RabbitBin AMBER scores and the limits of the transfer
check on CAMI3 Toy Human Gut.

One BAM scan provides both whole-contig and half-contig depth. The native
partitions share a graph and recruitment profiles. Screening and HMM confirmation
overlap with BAM processing, and the scan can use idle HMM workers between
shards. The statistical models share their first iteration and compute
probabilities in bounded blocks. Each new invocation recomputes the marker map
and candidate partitions.

The sequence-score backend skips unused alignment displays. On x86, its default
scoring mode flushes subnormal floating-point values to zero on HMM workers and
restores the previous floating-point mode on return. Add `--strict-hmm` to keep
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
