# CheckM2 quality estimates

`rabbitbin checkm2` (alias `rabbitbin --checkm2`) scores finished bins on CPU.
The command leaves assignments unchanged. Ordinary binning, marker extraction,
`qc` and `amber` work independently of the CheckM2 environment.

## Run

Use an existing [CheckM2](https://github.com/chklovski/CheckM2) 1.1.0
installation with Python 3.9 or newer, its models, DIAMOND database and
executables. RabbitBin never downloads these at runtime.

```bash
export RABBITBIN_CHECKM2_PYTHON=/path/to/checkm2/env/bin/python
export CHECKM2DB=/path/to/CheckM2_database/uniref100.KO.1.dmnd
rabbitbin checkm2 -i results/out_bin_*.fa -o results/quality -t 72
```

For a directory containing only bins, use `-i bins -x fa`. The default
extension is `fna`. Use `-x fa.gz` for compressed FASTAs. Each bin needs a
unique basename without whitespace or `Ω`. Empty files and bins without
predicted proteins are skipped. Use `--genes` for protein FASTAs.

- `--python` takes priority over `RABBITBIN_CHECKM2_PYTHON`, then `python3`
  on the current path. An activated CheckM2 environment usually suffices.
- `--database-path` takes priority over `CHECKM2DB`, then CheckM2's database
  configuration. The database must remain unchanged during the run.
- `-t` specifies a positive thread count. The default is one, matching
  CheckM2 1.1.0. Specify the same count when comparing implementations.
- `quality_report.tsv` includes completeness, contamination and model choice.
  `rabbitbin_checkm2.json` records the actual programs, SHA-256 digests,
  version information, database identity, stage timings and completion status.

## Build the optimized tools

A normal RabbitBin build includes the native feature code and Python driver.
To add the optimized external tools on Linux x86-64, use the source trees
below and the `info/recipe` directory of the Bioconda Prodigal
`2.6.3-h577a1d6_11` package. Build with GCC, G++, CMake, Git, patch and
the development headers for zlib. Run from the RabbitBin source directory
after configuring the RabbitBin build.

```bash
git clone --depth 1 --branch v2.6.3 https://github.com/hyattpd/Prodigal.git ../Prodigal
git clone --depth 1 --branch v2.1.11 https://github.com/bbuchfink/diamond.git ../diamond
python3 scripts/build_checkm2_helpers.py \
  --prodigal-source ../Prodigal \
  --prodigal-recipe /path/to/prodigal-2.6.3-h577a1d6_11/info/recipe \
  --diamond-source ../diamond --output build/src/checkm2_helpers -j 8
cmake --install build
```

Replace both occurrences of `build` with your CMake build directory if it
differs. The builder checks out pinned revisions in a temporary directory,
verifies four recipe patches, applies the patches in `src/checkm2_helpers`
and runs supported self-tests. The build tree uses `src/checkm2_helpers`
under the build directory. Installation places the tools and their upstream
license files under `libexec/rabbitbin/checkm2`. Keep that directory and
`share/rabbitbin` alongside `bin` when relocating an installation.

The driver checks executables next to the selected Python, then on `PATH`.
Automatic selection requires the matching Bioconda reference hashes for
Prodigal `2.6.3-h577a1d6_11` and DIAMOND `2.1.11-h5ca1c30_2`, plus the
required CPU features for DIAMOND. The checks apply to each tool separately.
Look for `Using optimized prodigal` and `Using optimized diamond` on stderr.
An absent helper or unmatched reference build uses the environment's tool.
An installed helper with a bad digest fails validation. Use `--prodigal`
or `--diamond` to select a specific executable directly.

## Computation and memory

RabbitBin schedules larger bins first, computes length-weighted N50 and coding
interval unions, streams protein queries, and builds a contiguous feature
matrix in C++. The optimized Prodigal groups predecessor candidates and reuses
motif scores. The DIAMOND patch accelerates seed filtering and banded alignment,
and reuses extensions after checking protein bytes and sorted seed records.
Inference and model selection use the installed CheckM2 numerical APIs.

DIAMOND queries retain the 250-bin batch limit. The driver passes the original
thread count to each process because it affects seed partitioning. On Linux,
affinity partitions the CPU budget between concurrent batches. By default
the driver schedules one job per 24 available worker CPUs, with at least
one job and at most one per batch. Independent searches each load a database
and use scratch space. Use `--diamond-jobs 1` to run them sequentially,
`--lowmem` for CheckM2's smaller block size, or `--tmpdir` for scratch space.

## Reuse and verification

Use a new output directory for each run. `--resume` accepts a completed
RabbitBin CheckM2 run with matching inputs, driver, executables, models,
thread count and retained intermediates. It checks the database by path, size,
modification time, device and inode. It rebuilds features and predictions.
`--remove-intermediates` disables later reuse. `--force` replaces an existing
RabbitBin-owned output directory and deletes its prior contents.

To compare a fresh run against the official implementation, activate the same
CheckM2 environment, use the same database and inputs, and choose new output
directories. For example, with the same set of `.fa` bins in `bins/`, run

```bash
checkm2 predict -i bins -x fa -o reference -t 72 --allmodels --dbg_cos --dbg_vectors
rabbitbin checkm2 -i bins -x fa -o native -t 72 --allmodels --dbg_cos --dbg_vectors
python test/checkm2_compare.py reference native --json comparison.json
```

The comparator checks report and feature values exactly, compares proteins
and annotations, and verifies the query order and raw alignment bytes.
Tool versions, runtime libraries and filesystem iteration order can affect
the results. For additional tests without the database, configure the build
with `-DRABBITBIN_CHECKM2_TEST_PYTHON=/path/to/checkm2/env/bin/python`
and run `ctest --test-dir build -R checkm2 --output-on-failure`.
