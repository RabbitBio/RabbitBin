# Additional commands and options

For installation and a first run, see the [README](../README.md).
The [pipeline description](pipeline.md) covers the graph and marker rules.

## Commands

| Command | What it does |
|---------|--------------|
| `rabbitbin bin`    | Bin contigs into genomes (the main pipeline) |
| `rabbitbin depth`  | Turn sorted BAM(s)/CRAM into a MetaBAT/JGI depth TSV |
| `rabbitbin qc`     | Score a binning by SCG completeness/contamination (no gold standard) |
| [`rabbitbin checkm2`](checkm2.md) | Predict completeness and contamination using CheckM2 1.1.0 models |
| `rabbitbin amber`  | Fast, multithreaded AMBER-compatible binning evaluation |

Use `rabbitbin bin -a contigs.fa --bam sample.bam -o out` for a single BAM.
Read-mapping subcommands (`map`, `bwa`, `sortbam`, `bai`) exist only in builds
configured with `-DRABBITBIN_ENABLE_MAP=ON`.

## Dual-channel coverage

Each sample contributes an all-read channel and a MAPQ-filtered channel.
The graph uses the smaller of two channel means, one for absolute depth
and one for relative coverage. For one or two samples, RabbitBin computes
weighted Jaccard on raw depths separately for each channel. For three or
more samples, it computes Spearman correlations.

During Fisher propagation, a shared marker blocks a move to the winning
label. [Post-clustering](pipeline.md#post-clustering) estimates depth
variation before testing eligible clusters for a single K-means split.
Global merging and recruitment share the same distance. With one or two
samples, PMH similarity also affects both rankings. The two channels must
select the same unique core when the query has MAPQ signal. With one or
two samples and no MAPQ signal, the query uses the joint score. With three
or more samples, constant MAPQ profiles cannot form new links. A shared
marker vetoes recruitment after the target is chosen. Core centres stay
fixed. Recruits with markers reserve their groups in increasing distance
order, with internal contig ID breaking ties.

Binning requires sorted BAMs, including when marker hits are cached. A depth
TSV can still be exported for use by other tools.

## Generate a depth table

```bash
rabbitbin depth --bam-list bams.txt --out depth.tsv --threads 8
```

## Evaluate against a gold standard (AMBER-compatible)

```bash
# CAMI bioboxes gold mapping; the gold file must provide _LENGTH.
# Use --binning preds.binning instead of --members for a two-column prediction.
rabbitbin amber \
  --gold gsa_mapping.binning \
  --members results/out.members.tsv \
  --output metrics_per_bin.tsv \
  --threads 64
```

## Key options (`bin`)

| Option | Default | Meaning |
|--------|---------|---------|
| `-a, --assembly` / `--fasta` | — | Input contig FASTA (gzip ok) |
| `-o, --output` | — | Output path prefix |
| `--bam` / `--bam-list` | — | Sorted BAM input (compute depth in-process) |
| `-t, --threads` | 0 (all) | Use available CPUs by default. An explicit request is capped by CPU affinity, CPU quota and the OpenMP thread limit. |
| `-m, --min-contig` | 2500 | Minimum length of a clustered contig (must be ≥1500) |
| `--min-small-contig` | 1000 | Minimum length of a recruitable short contig (must be ≥1000); shorter contigs are discarded |
| `-s, --min-bin-size` | 200000 | Minimum Fisher cluster length for splitting and merged core length for recruitment (bp) |
| `--max-edges` | 200 | Maximum PMH neighbours per contig among production-feasible pairs, before mutual filtering |
| `--sketch-m` | 500 | Number of ProbMinHash registers |
| `--validate-pmh-gold` | — | Evaluate sequence-only PMH top-N neighbourhoods against CAMI gold, write TSV, and exit |
| `--validate-pmh-queries` | 1000 | Seed-controlled labelled queries used by PMH validation |
| `--validate-pmh-top` | 400 | Largest neighbourhood retained by PMH validation |
| `--audit-graph-gold` | — | Audit production candidate and abundance-retained edges against CAMI gold without changing binning |
| `--seed` | 42 | Random seed for binning. Use 0 for a time-based seed |
| `--dual-depth` | 5 | MAPQ threshold for the second depth channel, from 1 to 255 |
| `--export-fragment-depth` | — | Optional diagnostic prefix for half-contig depths. This export does not affect binning. |
| `--bin-fasta` | off | Write one FASTA file per bin |
| `--unbinned` | off | Write unassigned contigs to a FASTA file |
| `--bioboxes` | off | Write CAMI binning format |
| `--marker-cache-dir` | user cache | Directory for verified per-assembly hits |
| `--no-marker-cache` | off | Recompute all hits and bypass the cache |
| `--markers` | — | Contig-to-marker map for optional `--qc` annotations |

The edge cutoff is fixed at `0.7153318629591614`. Marker extraction uses
the installed profiles regardless of cache use or optional QC annotations.
The separate `rabbitbin_markers.sh` helper can generate an external QC map.

## Key options (`depth`)

| Option | Default | Meaning |
|--------|---------|---------|
| `--bam` / `--bam-list` | — | Sorted BAM input (required) |
| `-o, --out` | stdout | Output depth TSV |
| `--percent-identity` | 97 | Min mapped-read percent identity |
| `--min-contig-length` | 1 | Min contig length emitted |
| `--max-edge-bases` | 75 | Bases trimmed per contig end |
| `--no-variance` | off | Omit per-sample variance columns |
| `--long-read` | off | Long-read preset (percent-identity default 80) |
| `--reference` | — | Reference FASTA (required for CRAM input) |

## Key options (`amber`)

| Option | Default | Meaning |
|--------|---------|---------|
| `-g, --gold` | — | Gold-standard binning (CAMI bioboxes, needs `_LENGTH`) |
| `-i, --binning` | — | Predicted binning (bioboxes or 2-col `SEQ<TAB>BIN`) |
| `--members` | — | Predicted binning as rabbitbin `members.tsv` |
| `-o, --output` | — | Per-bin metrics TSV (optional) |
| `--min-length` | 0 | Ignore GS contigs shorter than this |
| `-q, --quiet` | off | Print only the summary |

## Pipeline wrapper

`run_rabbitbin.sh` passes sorted BAMs directly to `rabbitbin bin`.
It accepts bin options before the assembly and creates a timestamped output
directory. Existing depth tables are left untouched.

```bash
run_rabbitbin.sh assembly.fa sample1.bam sample2.bam
```
