# RabbitBin

RabbitBin groups assembled metagenomic contigs into genome bins using sequence
composition, coverage and marker genes. `rabbitbin bin` reads
an assembly FASTA and coordinate-sorted BAMs. It builds one sparse graph
from ProbMinHash sketches and dual-channel depth. Each PMH register stores
the winning canonical 4-mer's one-byte identifier. At every sample count,
RabbitBin screens pairs by the mean absolute similarity of square-root depths
across both channels before selecting mutual PMH neighbours. It then computes
relative similarity in each channel using weighted Jaccard for one or two samples
and Spearman correlation for three or more. The [coverage score](docs/pipeline.md)
is the smaller of the mean absolute and mean relative similarities.

[Fisher label propagation](docs/pipeline.md#clustering) combines all incident
edges by label. A contig moves only when the winning label has higher support
than its current label and shares no marker group with the contig.
[Post-clustering](docs/pipeline.md#post-clustering)
estimates depth variation from the Fisher clusters and uses the same
standardized depth space for splitting, merging and recruitment. A single K-means pass
splits eligible clusters when the best mean silhouette reaches 0.70.
RabbitBin then merges compatible groups and recruits unassigned contigs
into fixed cores. With one or two samples, PMH similarity also weights
graph edges and ranks merge and recruitment candidates. With three or more
samples, depth alone determines these weights and rankings. Both observed
channels must agree on a unique target. Marker groups remain exclusive
across contigs, including those recruited in the same pass.
Binning works offline without Python or external `samtools`.

[Install](#installation) · [Prepare inputs](#input-requirements) ·
[Run](#quick-start) · [Outputs](#outputs) · [Troubleshooting](INSTALL.md#troubleshooting)

## Installation

Choose **one** of the following routes. Linux is the tested platform.

Build from this checkout to reproduce the current pipeline. Record the
revision reported by `rabbitbin --version`. Previously published archives
retain the behavior of their original revisions.

### Option A: precompiled binary (no compilation)

For Linux x86-64 with glibc 2.28 or newer, download the binary archive and its
matching `.sha256` file from
[GitHub Releases](https://github.com/RabbitBio/RabbitBin/releases).
For v1.0.0:

```bash
curl -fLO https://github.com/RabbitBio/RabbitBin/releases/download/v1.0.0/rabbitbin-1.0.0-linux-x86_64-glibc2.28.tar.gz
curl -fLO https://github.com/RabbitBio/RabbitBin/releases/download/v1.0.0/rabbitbin-1.0.0-linux-x86_64-glibc2.28.tar.gz.sha256
sha256sum -c rabbitbin-1.0.0-linux-x86_64-glibc2.28.tar.gz.sha256
tar -xzf rabbitbin-1.0.0-linux-x86_64-glibc2.28.tar.gz
cd rabbitbin-1.0.0-linux-x86_64-glibc2.28
./bin/rabbitbin --version
export PATH="$PWD/bin:$PATH"
```

Keep the extracted `bin/`, `lib/` and any `share/` directory together. This route needs no
compiler, Conda, Python, or external `samtools`. An optional offline check is:

```bash
bash test/binary_smoke.sh
```

The `export` applies to the current shell; in later sessions, use the full
path to `bin/rabbitbin` or add that directory to your shell's `PATH`.
See [binary details and limitations](packaging/README.binary.md).

### Option B: build the latest source using Conda

Use this route for the current GitHub version. You need Git and an existing
Conda/Miniforge installation; no administrator access is needed.

```bash
git clone https://github.com/RabbitBio/RabbitBin.git
cd RabbitBin
CONDA_CHANNEL_PRIORITY=strict conda env create -f environment.yml
conda activate rabbitbin
cmake -S . -B build-conda -DCMAKE_BUILD_TYPE=Release -DNO_TESTING=ON \
  -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" -DCMAKE_INSTALL_PREFIX="$CONDA_PREFIX"
cmake --build build-conda --parallel 4
cmake --install build-conda
rabbitbin --version
```

The environment contains the compiler and libraries needed to build RabbitBin;
it does not request Python or `samtools` for testing. HTSlib is a required
library for reading alignments, and is **not** the external `samtools` command.
Activate `rabbitbin` again in a new shell before running the program.
An optional check using only Bash and the small supplied inputs is:

```bash
bash test/core_smoke.sh "$CONDA_PREFIX/bin/rabbitbin"
```

### Option C: build without Conda, or use Docker

See [INSTALL.md](INSTALL.md) for system packages, Docker, source archives,
and troubleshooting. Full regression tests and their optional dependencies
are documented in [docs/testing.md](docs/testing.md), not required for installation.

## Input requirements

### Contig assembly

Supply assembled contigs in FASTA format (`.fa`, `.fna`, or gzip-compressed
FASTA), not raw FASTQ reads. Contig IDs must be unique. By default, RabbitBin
uses the first whitespace-delimited word of each FASTA header as the ID:
`>contig_1 description` is identified as `contig_1`.

### Coordinate-sorted BAMs

- Map each sample's reads to the **same assembly** supplied to RabbitBin.
  BAM reference names and lengths must match that assembly.
- Supply one **coordinate-sorted** BAM per sample. Paired-end mates belong
  in the same sample BAM, not in two separate sample files.
- A `.bai` index is not required. RabbitBin reads BAMs directly; no external
  `samtools` is needed when the sorted BAMs already exist.
- Map and sort reads before running `rabbitbin bin`. The native reader
  computes both depth channels. Merging and recruitment use whole contigs.
  The optional `--export-fragment-depth` diagnostic has no effect on binning.
  The standalone `rabbitbin depth` command remains available for TSV export.

For several samples, `bams.txt` is a plain-text file with one path per line:

```text
/data/project/sample1.sorted.bam
/data/project/sample2.sorted.bam
```

Do not add a header, comments, or shell quotation marks to the list. Absolute
paths are easiest to reuse; relative paths are resolved from the directory
where you run RabbitBin, **not** the directory containing `bams.txt`.
Alternatively, pass paths directly with `--bam sample1.bam sample2.bam`.

## Quick start

The [two reference files](data/marker/README.md) are bundled and installed
automatically. No separate marker command or version selector is needed.
The default seed is 42. The minimum output size is 200,000 bp, inclusive.

RabbitBin can reuse verified marker hits for the same assembly. Use
`--no-marker-cache` to recompute hits without reading or writing the cache.
Each run computes depth, the graph and assignments from the specified inputs.

Omit `--threads` or use `--threads 0` to use all available logical CPUs.
On Linux, RabbitBin accounts for CPU affinity and cgroup CPU quotas, rounding
fractional quotas up to a whole worker. It also respects `OMP_THREAD_LIMIT`.
Use `--threads 8` to request a smaller team.

### From one BAM

```bash
mkdir -p results
rabbitbin bin --assembly contigs.fa --bam sample1.sorted.bam \
  --output results/out --threads 8 --seed 42 --bin-fasta
```

### From several BAMs

```bash
mkdir -p results
rabbitbin bin --assembly contigs.fa --bam-list bams.txt \
  --output results/out --threads 8 --seed 42 --bin-fasta
```

## Outputs

`--output results/out` is a **filename prefix**, not a directory of bins.

| Output | Contents |
|--------|----------|
| `results/out.members.tsv` | Contig-to-bin assignments |
| `results/out.bins.tsv` | Per-bin statistics |
| `results/out_bin_001.fa`, etc. | Bin FASTA files, only with `--bin-fasta` |
| `results/out.unbinned.fa` | Unbinned contigs, only with `--unbinned` |

Without `--bin-fasta`, the membership and statistics tables are still written.
Singletons participate in the global merge. A cluster must reach
`--min-bin-size` (default 200,000 bp) to become a core.
If none does, both tables contain only their headers.

For reproducibility, save the command, `rabbitbin --version`, compiler and
build options, ordered BAM list, input checksums and console output.

## Optional CheckM2 quality estimates

With a CheckM2 1.1.0 environment and its database available, score the FASTAs
from `--bin-fasta` in a separate step. The glob selects only the bins.

```bash
rabbitbin checkm2 --python /path/to/checkm2/env/bin/python \
  -i results/out_bin_*.fa -o results/quality -t 8
```

Read `results/quality/quality_report.tsv` for completeness and contamination.
See [CheckM2 setup and acceleration](docs/checkm2.md) for the optional
optimized Prodigal and DIAMOND builds, runtime selection and verification.

## Further documentation

- [Installation, dependencies, and troubleshooting](INSTALL.md)
- [Optional tests](docs/testing.md)
- [Additional commands and options](docs/usage.md): depth, AMBER evaluation,
  markers, and the convenience wrapper
- [Default pipeline and PMH validation](docs/pipeline.md)
- [Performance diagnostics and optimization checks](docs/performance.md)
- [Historical marker benchmarks](docs/marker-performance.md)

Run `rabbitbin bin --help` or `rabbitbin <command> --help` for the full options.
`--markers FILE` supplies a contig map for optional QC annotations only.
RabbitBin extracts its own marker features from the assembly.
RabbitBin uses [RabbitBAM](https://github.com/RabbitBio/RabbitBAM/tree/sortedbam)
for parallel BAM I/O.

## License

RabbitBin is distributed under the [BSD 3-Clause license](LICENSE). Attribution
and third-party notices are recorded in [license.txt](license.txt).

The [bundled marker reference](data/marker/README.md) uses TIGRFAMs 15.0
under CC BY-SA 4.0. See also the [HMMER source and license notes](thirdparty/README.md).
