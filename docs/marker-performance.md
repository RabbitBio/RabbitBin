# Marker performance and accuracy

> **Historical results.** This page covers earlier implementations.
> Its commands and measurements predate V6-QU. See the
> [current instructions](../README.md#quick-start) for the supported pipeline.

## Length-dependent ungapped screen

We compared the [description length screen](https://github.com/RabbitBio/RabbitBin/blob/f46695201803138950725b8471128588e25ea00b/scripts/marker/README.md#ungapped-marker-screening)
with the fixed per-profile screen in `46981d8`. All six assemblies used the
same rule, 72 CPU threads and fresh marker extraction. A third run bypassed
only the ungapped score check, keeping seed search, window selection, HMM
confirmation and marker grouping. We counted distinct (contig, marker group)
pairs in this third run as the reference. Each missed count is the number
of reference pairs absent from that screen's output.

| Assembly | Reference pairs | Missed, fixed | Missed, length-dependent | HMM targets, fixed | HMM targets, length-dependent |
|---|---:|---:|---:|---:|---:|
| CAMI1 Low | 3,629 | 11 | 2 | 5,822 | 7,069 |
| CAMI1 Medium | 12,333 | 42 | 35 | 17,641 | 22,098 |
| CAMI2 Marine | 50,762 | 161 | 109 | 73,914 | 92,176 |
| CAMI2 Plant Associated | 12,006 | 27 | 23 | 21,214 | 31,260 |
| CAMI2 Strain Madness | 41,765 | 181 | 177 | 9,226 | 12,164 |
| MiDAS | 219,656 | 1,155 | 815 | 463,886 | 576,639 |

The new screen recovered more reference pairs on each assembly and sent
more distinct targets for HMM scoring. On MiDAS it gained 355 pairs and
lost 17 relative to the fixed screen. Two fixed-screen pairs were absent
from the bypass run. Window selection and deduplication can change the set
of hits, so this comparison measures agreement with a pipeline control.
It provides no guarantee of biological sensitivity or fixed error rate.

We also ran complete binning with seed 42 on CAMI1 Low, CAMI1 Medium and
CAMI2 Marine. RabbitBin AMBER reported the same HQ counts for both screens
(32, 98 and 341 respectively). Bin membership was identical on both CAMI1
assemblies. On Marine, 549 of 551 bins had identical members. Weighted
purity changed from 92.87% to 92.86% and mean completeness per genome
from 49.07% to 49.12%. The earlier benchmarks below used the fixed screen.

## Interleaved BAM reads on CAMI2

Build `cec5c08` schedules byte ranges from different BAM files together.
It keeps the boundaries and the merge order within each file. This spreads
concurrent reads across files without assigning a fixed worker count to a BAM.

The times below are the mean of two end-to-end cold-input runs in seconds.
The default includes fresh marker extraction. All builds used 64 threads,
seed 42, a 1,000 bp input floor and a 200,000 bp inclusive bin floor.
The build used GCC 8.5, Release mode and `RABBITBIN_NATIVE_ARCH=OFF`.

| CAMI2 | Control | Default | Default overhead | Control HQ | Default HQ |
|---|---:|---:|---:|---:|---:|
| Marine | 7.656 | 10.817 | +41.3% | 286 | 341 |
| Plant Associated | 10.904 | 12.241 | +12.3% | 84 | 96 |
| Strain Madness | 21.214 | 22.397 | +5.6% | 33 | 51 |
| Total | 39.774 | 45.454 | +14.3% | 403 | 488 |

Compared with the shared-worker build (`bf65a14`), the combined default
time changed from 50.263 to 45.454 seconds (-9.6%). On Plant Associated
the default's mean kernel CPU time changed from 221.9 to 32.9 CPU seconds.
These timings depend on filesystem and storage behaviour. The sample is small.

The [individual runs](marker-cold.tsv) started with zero resident FASTA
and BAM pages and a separate empty marker cache. Per mode, membership
and AMBER per-bin tables matched `72ab079` and `bf65a14` byte for byte.
The bin summaries matched after excluding file paths. Marker hits matched
after excluding the executable-specific cache header.

## Earlier shared-worker measurements on CAMI2

The portable build of `bf65a14` uses a shared input queue and OpenMP tasks
for independent partitions and model fits. Each time is the mean of two
cold-input runs in seconds. The control uses `--no-marker`. The default
includes fresh marker extraction. We used the same inputs, 64 threads,
seed 42, 1,000 bp input floor, 200,000 bp bin floor, GCC 8.5 Release
build and page residency checks as in the previous comparison.

| CAMI2 | Control | Default | Default overhead | Control HQ | Default HQ |
|---|---:|---:|---:|---:|---:|
| Marine | 9.570 | 12.442 | +30.0% | 286 | 341 |
| Plant Associated | 14.046 | 15.184 | +8.1% | 84 | 96 |
| Strain Madness | 21.230 | 22.636 | +6.6% | 33 | 51 |
| Total | 44.846 | 50.263 | +12.1% | 403 | 488 |

The previous portable build (`72ab079`) took 44.914 seconds for the
three controls and 49.340 seconds for the three defaults. The new
defaults took 0.923 seconds longer in total (+1.9%). Plant Associated
accounted for the increase. Its mean time through depth merge rose
from 12.909 to 14.080 seconds. The two builds ran at different times.
With two repetitions, storage and scheduling variation can affect the
comparison. Each run started with zero resident FASTA and BAM pages
and a separate empty marker cache.

The [per-run observations](marker-cold.tsv) include both repetitions. Within
each mode, membership and per-bin AMBER files matched the earlier results
byte for byte. Bin summaries matched after excluding the output path. Hit
tables matched after excluding the executable-specific cache header.
The minimum default bin was 200,721 bp.

## Previous cold-input comparisons on CAMI2

We compared the portable builds of `963908f` (old) and `72ab079` (new).
The control uses `--no-marker`. Each time is the mean of two end-to-end
`rabbitbin bin` runs in seconds. Both builds
used GCC 8.5, Release mode and `RABBITBIN_NATIVE_ARCH=OFF` with the same
HTSlib and libdeflate libraries. Each pair used 64 threads, seed 42, a
1,000 bp input floor and a 200,000 bp inclusive bin floor. The default run
includes fresh marker extraction and all ten candidate partitions. AMBER
evaluation ran separately after each timed command.

| CAMI2 | Old control | Old default | New control | New default | New overhead | Control HQ | Default HQ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Marine | 9.865 | 15.063 | 9.707 | 12.542 | +29.2% | 286 | 341 |
| Plant Associated | 14.492 | 14.699 | 14.124 | 14.072 | -0.4% | 84 | 96 |
| Strain Madness | 21.315 | 24.809 | 21.084 | 22.727 | +7.8% | 33 | 51 |
| Total | 45.672 | 54.572 | 44.914 | 49.340 | +9.9% | 403 | 488 |

The sum of mean times with markers fell by **5.231 seconds (9.6%)**.
The gap between default and control fell by **50.3%**, from 8.899 to 4.426
seconds (19.5% to 9.9% of the respective controls). From the end of native label propagation to
the end of output, the default spent 2.935 seconds across the three
datasets, down from 8.054 seconds. That interval includes candidate
refinement, model completion, selection and writing. Some graph work now
starts earlier. All six new default runs reported less than 1 ms waiting for
the hit table at selection. Extraction still competes with BAM processing
for CPU time.

Marine accounts for the largest remaining gap. Its mean elapsed time
through the depth merge was 9.365 seconds with markers and 7.603 seconds
without them. The corresponding Strain Madness times were 19.882 and
18.765 seconds. Plant Associated was within 0.1 seconds end to end. The
phase timestamps cover overlapping work, including FASTA parsing and HMM
scoring. They cannot isolate decompression time.

The new control consumed 2,525.9 CPU seconds and the default consumed
2,673.4 CPU seconds (+5.8%). Peak RSS across the runs reached
1.15 GiB for the new control and 2.39 GiB for the new default.
The previous default peaked at 2.27 GiB. Concurrent candidates and
HMM workers trade memory for elapsed time.

The new controls also matched the portable pre-marker `f003fe9` membership
files for all three inputs. For each dataset and mode, all membership and
AMBER per-bin tables matched byte for byte across the two builds and both
repetitions. All marker hit tables also matched. The default retained **488 HQ bins**,
compared with 403 for the control. No bin fell below 200,000 bp.

### What the comparison measures

Before every run, we advised the kernel to evict the assembly and all listed
BAMs with `POSIX_FADV_DONTNEED`. We checked each mapping with `mincore`.
All 24 runs started with zero resident pages for those files. The filesystem,
SSD controller, executable and small reference files may still have warm
caches. Every invocation had a new private marker cache. For each build and
dataset, the order was control, default, default, control. Timings cover
process startup through exit. With two repeats per condition, small
differences can reflect I/O variation.

The [individual observations](marker-cold.tsv) include CPU time, peak RSS,
I/O counts, elapsed phase timestamps, membership hashes, marker hit hashes
and scores from RabbitBin's own `amber` command. The hit hash excludes the
cache header, which fingerprints the executable. HQ uses completeness above
90% and purity above 95%. The gold file is passed only to `amber`. CAMI2 was
used during development, so these are regression checks.

### Reproduce one dataset

Use a new output directory on an idle Linux machine with Python 3.8 or later,
GNU time and read access to the inputs. The optional test driver evicts input
pages and may affect concurrent readers. Use absolute paths in the BAM list.

```bash
python3 test/benchmark_marker_cold.py \
  --binary build/src/rabbitbin --dataset marine \
  --assembly /data/assembly.fasta --bam-list /data/bam.list \
  --gold /data/gold_len.binning --threads 64 --output cold-marine
```

The driver checks input residency, creates separate logs, cache directories
and membership files, and writes `times.tsv`. It fails if the marker run
skips extraction or if repeated membership hashes disagree.

## Earlier native runs with pre-read inputs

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
The [marker method](https://github.com/RabbitBio/RabbitBin/blob/f46695201803138950725b8471128588e25ea00b/scripts/marker/README.md) explains the limits of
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
Python 3.12.9, the [pinned dependencies](https://github.com/RabbitBio/RabbitBin/blob/f46695201803138950725b8471128588e25ea00b/scripts/marker/requirements.txt)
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
