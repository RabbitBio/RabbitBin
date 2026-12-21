# Performance diagnostics

[Back to the README](../README.md)

Measure wall-clock time and peak memory for the whole process, for example
with `/usr/bin/time -v rabbitbin bin ...` on Linux. Record the thread count
and input and marker cache state. FASTA parsing, sketch construction, BAM
processing and marker extraction can overlap.

Build with `-DNO_TESTING=OFF` and run `ctest --test-dir build` for the
edge and depth regression checks. Only the uninstalled test driver exports
the internal edge scores and depth matrices used by these tests.

With three or more samples, the graph builder ranks the all-read and
MAPQ-filtered channels independently. Each worker transposes the right
tile and tests four rows against 16 neighbours before loading PMH winners.
The floating-point kernel sums the two normalized dot products. The
AVX-512 VNNI kernel computes integer dots and scales each channel by its
own rank norms. Both compare the sum with twice the cutoff. Near the
boundary they recompute both correlations in double precision using the
same normalized ranks as final scoring. A rejected pair cannot enter
either top-N heap. With one or two samples the same PMH search runs
without rank screening.

For coordinate-sorted BAM input, byte-range workers write complete interior
contigs directly to their depth column and retain only boundary contigs for
merging. Integer depth sums and per-sample floating-point normalization are
unchanged. Matrix merging verifies names before reusing reference order and
copies independent rows in parallel; duplicate names retain the original
name-based handling. The graph heap reuses its packed threshold key for
comparisons, caps allocation at the configured top-k, and sorts its existing
storage for mutual-neighbour lookup without popping and copying every edge.

BAM scan streams use a bounded 1 MiB compressed-input buffer to batch reads
across BGZF blocks. HTSlib still performs seeks, decompression, CRC checks and
record decoding. NM lookup traverses ordinary scalar/string tags in one loop;
arrays, unknown types, missing tags and malformed data use HTSlib's lookup.
Neither optimization assumes a particular tag order, dataset or storage device.
Measured results, cache conditions and equivalence checks are documented in
[the optimization validation note](performance-20260919.md).

## Native marker execution

The [historical cold-input measurements](marker-performance.md) cover
earlier versions of the binning pipeline.

* Four-base PMH sketches up to 2,048 registers share a table generated from
  the configured width and seed. Each register checks possible arrivals in
  time order, using the maximum input weight for a conservative stopping
  bound. Equal times retain the original ascending word order. Larger
  sketch widths use the direct generator.
* Canonical 4-mer counts are local to sketch construction for large
  contigs. Post-clustering uses whole-contig depth. Only
  `--export-fragment-depth` requests half-contig measurements from the BAM reader.
* Marker scanning can overlap BAM reading and sketch construction. The
  dual-depth transform precedes candidate selection so screening and edge
  weighting read the same projections. Refinement joins the marker scan after
  label propagation. Measure elapsed time for the full
  process to account for this overlap.

## Ordered merge checks

The sorted merge list is consumed once. After an initial direct pass over
the first block, workers read the current roots and evaluate the next block
of compatibility decisions in parallel. The read phase uses no path
compression. Only the ordered writer can join roots or update centres and
marker sets. Each surviving root records the block in which it changed.
When either endpoint resolves to a root changed in the current block, the
writer recomputes compatibility before applying the candidate. This also
covers changes propagated through chains of joins. A cached rejection is
invalidated by the same rule as a cached acceptance.

The temporary decision array uses at most 4,096 bytes per worker. This
bounds scratch storage and changes no distance or biological threshold.
