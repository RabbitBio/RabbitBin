# Performance diagnostics

[Back to the README](../README.md)

Measure wall-clock time and peak memory for the whole process, for example
with `/usr/bin/time -v rabbitbin bin ...` on Linux. Record the thread count
and input and marker cache state. FASTA parsing, sketch construction, BAM
processing and marker extraction can overlap.

Build with `-DNO_TESTING=OFF` and run `ctest --test-dir build` for the
edge and depth regression checks. Only the uninstalled test driver exports
the internal edge scores and depth matrices used by these tests.

The fused graph's portable abundance filter batches dot products over a
transposed copy of the rank vectors. It rejects a pair only outside a
conservative floating-point error bound; every survivor still uses the
original dot calculation before PMH and top-k selection. Set
`RABBIT_NO_ABD_BATCH=1` for a differential run with the original dot path.
Existing integer/VNNI filters retain precedence when enabled. PMH score
conversion is cached for each possible integer winner-match count using the
same correction and clamp as the direct calculation. These optimizations do
not change thresholds, sample handling, random seeds or neighbour tie-breaking.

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
  dual-depth transform can overlap graph scoring and clustering. The split decision
  uses both results after label propagation. Measure elapsed time for the full
  process to account for this overlap.
