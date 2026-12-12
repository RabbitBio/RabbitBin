# Marker performance and accuracy

## Native default on CAMI2

A relocated Linux installation ran the ordinary BAM command, with no
Python environment. For each input, we ran the control, a fresh extraction,
two cache hits, a second fresh extraction and a second control. The table
shows mean elapsed seconds for each pair. We read the FASTA and BAMs before
each group. **Fresh means no marker cache**. Operating system page residency
varied, as the read-block counts in the [raw results](marker-native.tsv)
show. These numbers do not measure cold storage.

| CAMI2 | `--no-marker` | Fresh | Verified reuse | Control HQ | Default HQ | Smallest default bin (bp) |
|---|---:|---:|---:|---:|---:|---:|
| Marine | 7.684 | 14.044 | 10.920 | 286 | 341 | 209,753 |
| Plant Associated | 11.145 | 13.167 | 11.967 | 84 | 96 | 1,074,479 |
| Strain Madness | 21.543 | 24.519 | 23.455 | 33 | 51 | 200,721 |
| Total | 40.372 | 51.730 | 46.342 | 403 | 488 | |

Fresh overhead was 28.1% in elapsed time and 15.9% in CPU time. With verified
reuse those figures were 14.8% and 3.1%. The corresponding sums of CPU times
were 2,212.26, 2,563.82 and 2,281.66 core-seconds. All 12 default runs had
hits ready at selection. HMM work still shares cores with the input scan,
and the additional candidate partitions cost time even with cached hits.

We used the same portable toolchain, data, seed, size floor and AMBER criteria
as the earlier measurements below. Each control matched the previous portable
control byte for byte. Each default membership file was identical across its
four runs. All three native marker tables matched the Python reference.
Plant Associated and Strain Madness also had identical final assignments.
Of the 246,338 Marine contigs previously assigned, three were unassigned
and one changed bins. The native fitting and projection use different
floating-point implementations. HQ counts stayed the same in all three cases.

These are regression measurements on datasets used during development.
The [marker method](../scripts/marker/README.md) explains the limits of
the fixed bacterial and archaeal panels.

## Earlier Python-coordinated build at `5bb9c7c`

These measurements use the Python-coordinated implementation and the same
portable executable for both arms. The marker option includes ten candidate
partitions, calibration and selection. The control uses one native partition.
The [raw measurements](marker-performance.tsv) include the AMBER metrics and
membership hashes. Each time is the arithmetic mean of two runs in seconds.

| CAMI2 | Control | Fresh hits | Verified hits | Control HQ | Marker HQ |
|---|---:|---:|---:|---:|---:|
| Marine | 7.559 | 13.594 | 11.757 | 286 | 341 |
| Plant Associated | 10.883 | 17.361 | 14.835 | 84 | 96 |
| Strain Madness | 21.392 | 26.778 | 24.011 | 33 | 51 |
| Total | 39.834 | 57.732 | 50.603 | 403 | 488 |

All runs used 64 threads, seed 42 and a 200,000 bp inclusive cutoff. HQ
means completeness above 90% and purity above 95% in `rabbitbin amber`.
The membership files matched across both fresh runs and both cache hits
within each dataset. The control matched the previous portable main build.

We read the FASTA and BAM files before each dataset and ran control, fresh,
verified, verified, fresh, control in that order. A fresh run started with
an empty marker cache. File-system cache residency varied, especially on the
100-sample input. The times include process startup and writing the usual
membership and bin tables. AMBER ran separately.

Hits were ready by the first point that required them on all 12 marker runs.
The wall-time overhead was still 44.9% fresh and 27.0% on reuse. The sum of
mean CPU times was 2,205.03 core-seconds for the control, 2,563.96 fresh and
2,285.34 on reuse. Screening shares resources with the BAM scan. Multiple
partitions and statistical fitting also add work on cache hits.

## Marker extraction on its own

Both versions ran `seed_markers.py` with a budget of 24 workers, without an
assembly cache, in the order previous, current, current, previous. The previous
implementation is `f089401`. Both used portable compilation flags and the SSE2
backend on x86-64. These measurements include seed creation, FASTA screening,
profile scoring and table output. Each entry averages two launches.

| CAMI2 | Previous (s) | Current (s) | Previous CPU (core-s) | Current CPU (core-s) | Previous peak RSS (MiB) | Current peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| Marine | 12.820 | 7.950 | 251.75 | 155.62 | 1,139 | 640 |
| Plant Associated | 7.380 | 4.755 | 84.11 | 55.21 | 951 | 574 |
| Strain Madness | 5.535 | 3.855 | 65.55 | 45.33 | 838 | 504 |
| Sum of times | 25.735 | 16.560 | 401.41 | 256.16 | | |

Elapsed time fell **35.7%**. CPU time fell **36.2%**. Peak RSS fell by
39.7–43.8% per dataset. GNU time reports the largest resident set in the
process tree, so the RSS values exclude simultaneous allocations in other
processes. Across the three inputs, Linux perf recorded 29.0% fewer retired
instructions and 65.7% fewer cache misses in user space. The
[extraction measurements](marker-extraction.tsv) include cycles, L1 data
load misses and full table checksums. Hardware events depend on the CPU.

The compact lookup index occupied 1,826,008 bytes, down from 2,076,008.
The scanner streams complete FASTA records to workers, retaining output
order. The fast SSE scorer keeps the forward matrix and one backward row,
with linear storage for special states. It reuses consumed forward rows
for products, preserving the order of the posterior sums. A small cache
inside each stochastic region stores cumulative probabilities for repeated
matrix cells. The random draws still occur in order.

Every seed file and marker table matched the previous implementation byte
for byte on the three CAMI2 inputs. A separate Marine replay held the 86,113
screened candidate records fixed. All 43,916 HMM hits had identical profile
and target IDs, float32 score bits and reporting flags. This check covers
the measured inputs. It does not guarantee equivalence of floating-point
results on every platform. The diagnostic runner offers `--strict-hmm` to
retain subnormal numbers during verification.

## Reproducing the native comparison

The machine had 64 online CPUs (Intel Xeon Platinum 8375C). We used GCC 8.5,
Python 3.12.9, the [pinned dependencies](../scripts/marker/requirements.txt)
and a Release build with `RABBITBIN_NATIVE_ARCH=OFF`. Neither marker build
used host-specific compiler tuning. The scanner selects a supported instruction
set at runtime. These are measurements on one host. Wider hardware coverage
would be needed to predict a speedup on another system.

The [initial integration measurements](marker-benchmark.md) used a different
compiler configuration. Native graph arithmetic can change individual
assignments across those builds. Use the same-build controls above for
comparisons. The samples were the CAMI2 gold-standard assemblies and their
10, 21 and 100 remapped, sorted BAMs. Only the AMBER evaluation read the gold
binning file. CAMI2 was used during development, so these accuracy checks
are regression tests on familiar benchmarks.

After a standard [source build](../INSTALL.md), change the output prefix
between runs. Use an empty marker cache directory for fresh extraction and
the same directory for a repeat. For the control, replace `--marker-cache-dir
results/marker-cache` with `--no-marker`.

```bash
build/src/rabbitbin bin -a assembly.fa --bam-list bam.list -o results/fresh \
  --seed 42 --threads 64 --min-bin-size 200000 --no-bin-fasta \
  --sketch-m 500 --max-edges 200 --dual-depth 5 --min-contig-length 1000 \
  --marker-cache-dir results/marker-cache

build/src/rabbitbin amber --gold gold_len.binning \
  --members results/fresh.members.tsv --min-bin-size 200000 \
  --threads 64 --output results/fresh.metrics.tsv
```
