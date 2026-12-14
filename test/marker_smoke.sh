#!/usr/bin/env bash
# Exercise the installed marker path without a Python environment or network.
set -euo pipefail
binary=$(cd -- "$(dirname -- "$1")" && pwd)/${1##*/}
fixtures=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
work=$(mktemp -d "${TMPDIR:-/tmp}/rabbitbin-marker.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
cd -- "$work"
export XDG_CACHE_HOME="$work/cache with spaces"
unset PYTHONPATH VIRTUAL_ENV RABBITBIN_MARKER_HOME
cp "$fixtures/contigs.fa" 'assembly space.fa'
cp "$fixtures/contigs-1000.fastq.bam" 'sample one.bam'
printf '%s\n' "$work/sample one.bam" >bam.list
args=(bin -a 'assembly space.fa' --bam-list bam.list --threads 2 --seed 42)
"$binary" "${args[@]}" -o first >first.log 2>&1 || { cat first.log; exit 1; }
grep -F '[marker] computed' first.log
# A 5.4 kb assembly is below the merge floor. Never emit a fallback bin.
grep -F '(V6-QU)' first.log
test "$(wc -l < first.members.tsv)" -eq 1
test "$(wc -l < first.bins.tsv)" -eq 1
"$binary" "${args[@]}" -o repeat >repeat.log 2>&1
grep -F '[marker] hit' repeat.log
test "$(cat first.members.tsv)" = "$(cat repeat.members.tsv)"
cache=("$XDG_CACHE_HOME"/rabbitbin/markers/*.hits)
test -s "${cache[0]}"
printf 'truncated\n' >"${cache[0]}"
"$binary" "${args[@]}" -o repaired >repaired.log 2>&1
grep -F '[marker] computed' repaired.log
gzip -c 'assembly space.fa' > compressed.fa.gz
"$binary" bin -a compressed.fa.gz --bam 'sample one.bam' -o compressed \
  --threads 1 --no-marker-cache >compressed.log 2>&1
grep -F '[marker] computed' compressed.log
test "$(cat first.members.tsv)" = "$(cat compressed.members.tsv)"
for flag in --marker --no-marker --ensemble --auto --autotune --export-candidates \
            --no-recruit --no-split --no_gold --certify --v6 --marker-seed \
            --min-edge-score --load-cache --depth --sketch-k --sketch-b; do
  if "$binary" "${args[@]}" "$flag" -o retired >retired.log 2>&1; then exit 1; fi
  grep -F "unrecognised option" retired.log
done
test ! -e retired.members.tsv
if "$binary" bin -a 'assembly space.fa' -o missing-bam >missing-bam.log 2>&1; then exit 1; fi
grep -F 'requires coordinate-sorted BAMs' missing-bam.log
export RABBITBIN_MARKER_HOME="$work/missing"
if "$binary" "${args[@]}" -o missing >missing.log 2>&1; then exit 1; fi
grep -F 'missing marker files' missing.log
test ! -e missing.members.tsv
echo "V6-QU marker smoke tests passed"
