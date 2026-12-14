# Initial marker ensemble benchmark on CAMI2 and CAMI3 Toy

> **Historical results.** This page covers earlier implementations.
> Its commands and measurements predate V6-QU. See the
> [current instructions](../README.md#quick-start) for the supported pipeline.

These results describe the initial integration at `f089401`. See the
[later CLI measurements](marker-performance.md) for the portable build,
fresh marker extraction and validated reuse.

The integrated [marker runner](https://github.com/RabbitBio/RabbitBin/blob/f46695201803138950725b8471128588e25ea00b/scripts/marker/README.md) yielded **488 HQ bins**
across three CAMI2 datasets. The original main branch yielded **403**. The original
marker branch also yielded **488** on this machine. The integrated runner reduced
the extra time on all three datasets. Marine still had the largest relative
overhead compared with ordinary binning.

## End-to-end time

Times are seconds from process launch through process exit, averaged over two
runs. All three methods used the same alignments.
All marker runs recomputed the hits and candidate partitions. Setup, mapping
and evaluation are outside these times.

| CAMI2 dataset | Main | Original marker | Integrated | Time saved vs original marker | Extra time vs main |
|---|---:|---:|---:|---:|---:|
| Marine | 7.02 | 31.86 | 14.69 | 53.9% | +109.3% |
| Plant Associated | 10.78 | 21.29 | 15.37 | 27.8% | +42.6% |
| Strain Madness | 20.29 | 37.69 | 23.86 | 36.7% | +17.6% |
| Sum | 38.08 | 90.85 | 53.92 | 40.6% | +41.6% |

Relative to main, the total extra time across these datasets fell from 52.77 s
to 15.84 s, a reduction of **70.0%**. Overall elapsed time fell by 40.6% relative
to the original marker branch and remained 41.6% above main. The sums use the
unrounded measurements.

The [measurements](marker-benchmark.tsv) include both timing repetitions,
mean CPU consumption, membership hashes, output sizes and AMBER summaries.
The method named `upstream` in the table refers to the original marker branch.
The CAMI3 check covers accuracy only.

The next table separates aggregate CPU consumption in core-seconds from the
elapsed time of marker extraction. Extraction overlaps the BAM scan and other
work. Adding those stage times would count some intervals more than once.

| Dataset | Main CPU | Original marker CPU | Integrated CPU | Original extraction (s) | Integrated extraction (s) |
|---|---:|---:|---:|---:|---:|
| Marine | 353.4 | 1003.6 | 654.9 | 30.84 | 13.71 |
| Plant Associated | 584.9 | 762.7 | 677.2 | 11.32 | 7.71 |
| Strain Madness | 1168.8 | 1275.4 | 1222.7 | 10.20 | 6.80 |

## Accuracy

RabbitBin's own `amber` evaluator from `f003fe9` supplied all scores. Each
count uses strict thresholds on completeness and purity, respectively. HQ uses
90% and 95%, MQ uses 70% and 90%, and LQ uses 50% and 90%. Counts are
cumulative. Every output already passed the inclusive 200,000 bp floor.
Evaluation found zero unknown contigs and zero conflicting bin assignments.

| Dataset | Method | Bins | HQ | MQ | LQ | Mean purity | Weighted purity | Mean completeness per genome | Smallest bin (bp) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Marine | Main | 535 | 286 | 353 | 394 | 96.08% | 92.64% | 45.55% | 203,441 |
| Marine | Integrated | 551 | 341 | 414 | 441 | 91.16% | 92.84% | 49.05% | 209,753 |
| Plant Associated | Main | 151 | 84 | 94 | 103 | 97.58% | 97.98% | 12.68% | 237,318 |
| Plant Associated | Integrated | 125 | 96 | 106 | 113 | 97.05% | 96.91% | 13.70% | 1,074,479 |
| Strain Madness | Main | 1019 | 33 | 38 | 44 | 52.20% | 40.38% | 36.90% | 200,402 |
| Strain Madness | Integrated | 218 | 51 | 67 | 81 | 77.33% | 75.86% | 32.22% | 200,721 |
| CAMI3 Toy Human Gut | Main | 664 | 136 | 202 | 257 | 94.18% | 81.63% | 16.28% | 200,465 |
| CAMI3 Toy Human Gut | Integrated | 420 | 161 | 238 | 283 | 90.28% | 90.33% | 17.20% | 402,356 |

The integrated runner increased HQ counts by 55, 12 and 18 on CAMI2. It also
reduced mean purity on Marine and Plant Associated. Plant Associated lost 1.07
percentage points of weighted purity and Strain Madness lost 4.68 percentage
points of mean completeness per genome. The two methods return different
numbers of bins and assign different sets of contigs.

The three CAMI2 datasets were used during development of the marker branch.
CAMI3 Toy Human Gut is an additional transfer check under the same parameters.
It gained 25 HQ bins and 8.70 percentage points of weighted purity while mean
purity fell by 3.90 percentage points. This is limited evidence for transfer
beyond CAMI2. It does not establish performance on arbitrary communities. The
comparison covers the combined candidate generators, statistical models and
marker selector. An isolated marker ablation would be needed to attribute the
full change to marker information.

## Reproduction and consistency

* Original main was `f003fe9`. Original marker was `305272a` with its
  `experiments/performance_20261031/run_pipeline.py` entry point. The integrated
  runner uses the main branch's splitting rule and the same reference and model
  settings on all datasets. Gold assignments entered only the post-run evaluator.
* The host had 64 online CPUs on Intel Xeon Platinum 8375C, GCC 8.5 and Python
  3.12.9. Native builds used Release with local CPU tuning and the same HTSlib
  and libdeflate. Both Python environments used the same pinned versions of
  NumPy, SciPy, FAISS, PyHMMER and threadpoolctl.
* Inputs were CAMI2 gold-standard assemblies and 10, 21 and 100 sorted remapped
  BAMs, respectively. The additional CAMI3 short-read toy case used the pooled
  assembly and 20 sorted BAMs. For each method the requested thread count was
  64, the seed was 42 and the minimum bin size was 200,000 bp. All methods wrote
  membership tables without per-bin FASTAs.
* Each CAMI2 input set was read once for warm-up. Runs were sequential in the
  order main, original marker, integrated, then the reverse order. Filesystem
  cache residency varied, especially on Strain Madness (221 GB of inputs).
  Measurements are indicative for this host. Two repetitions do not characterize
  run-to-run variance across machines.
* The optimized and original marker tables matched byte for byte on all three
  CAMI2 inputs. So did the integrated runner's baseline membership and the
  standalone main membership. The optimized final membership matched the
  initial port before the speed changes in all three cases. Relative to the
  original marker branch, the only membership difference was one additional
  contig, `PC27626`, in Strain Madness bin 103. Retaining the main branch's
  removal of the minimum contig count for splits (`cfb106f`) explains that
  difference. Reinstating the old gate in a separate control reproduced the
  marker branch's membership exactly. All three tier counts stayed the same.
* The two timings per method produced identical membership checksums within
  each dataset. A separate regression test compared scores and reporting
  decisions on synthetic targets for all 131 profiles using the fast, strict
  and full-alignment backends. All matched on that test set.
* The native runner used the following options in addition to the assembly,
  BAM list and output paths.

```bash
--threads 64 --seed 42 --min-bin-size 200000 --no-bin-fasta \
--sketch-m 500 --max-edges 200 --dual-depth 5 --min-contig-length 1000
```
