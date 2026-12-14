#!/usr/bin/env bash
# Optional installed-binary check: Bash/coreutils/awk/gzip only, no Python/samtools.
set -euo pipefail
if [[ $# != 1 || ! -x "$1" ]]; then
  printf 'Usage: bash %s /path/to/rabbitbin\n' "$0" >&2
  exit 2
fi
binary=$(cd -- "$(dirname -- "$1")" && pwd)/${1##*/}
fixtures=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
while IFS='=' read -r key value; do
  case "$key" in
    RB_*|RABBIT_*|OMP_*|BADMAP|PCTID|MINDEPTH|LD_LIBRARY_PATH|LD_PRELOAD|DYLD_LIBRARY_PATH) unset "$key" ;;
  esac
done < <(env)
work=$(mktemp -d "${TMPDIR:-/tmp}/rabbitbin-core-smoke.XXXXXXXX")
trap 'printf "Smoke-test files retained at: %s\n" "$work"' EXIT
cd -- "$work"
"$binary" --version
"$binary" --help >/dev/null
cp "$fixtures/contigs.fa" 'assembly space.fa'
cp "$fixtures/contigs-1000.fastq.bam" 'sample one.bam'
cp "$fixtures/contigs-1000.fastq.bam" 'sample two.bam'
gzip -c 'assembly space.fa' > 'assembly space.fa.gz'
printf '%s\n' "$work/sample one.bam" "$work/sample two.bam" > 'bams list.txt'

# The 5.4 kb fixture is below the default output threshold. Verify all input
# routes preserve that decision and the sequence is reported as unbinned.
common=(--threads 2 --seed 42 --unbinned)
"$binary" bin --assembly 'assembly space.fa' --bam 'sample one.bam' \
  --output bam "${common[@]}"
"$binary" bin --assembly 'assembly space.fa' --bam-list 'bams list.txt' \
  --output bam-list "${common[@]}"
"$binary" bin --assembly 'assembly space.fa.gz' --bam 'sample one.bam' \
  --output compressed "${common[@]}"
"$binary" depth --bam-list 'bams list.txt' --out generated.depth.tsv --threads 2
test "$(wc -l < generated.depth.tsv)" -eq 2
for prefix in bam bam-list compressed; do
  test "$(wc -l < "$prefix.members.tsv")" -eq 1
  grep -F $'BinNum\tSequenceName\tTotalDepth' "$prefix.members.tsv"
  test -s "$prefix.bins.tsv"
  grep -q '^>' "$prefix.unbinned.fa"
done
echo "Core smoke tests passed"
