#!/usr/bin/env bash
# Exercise the installed marker path without a Python environment or network.
set -euo pipefail
binary=$(cd -- "$(dirname -- "$1")" && pwd)/${1##*/}
fixtures=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
work=$(mktemp -d "${TMPDIR:-/tmp}/rabbitbin-marker.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
cd -- "$work"
export XDG_CACHE_HOME="$work/cache with spaces"
unset PYTHONPATH VIRTUAL_ENV RABBITBIN_MARKER_HOME RABBITBIN_MARKER_PIPE
cp "$fixtures/contigs.fa" 'assembly space.fa'
cp "$fixtures/contigs-1000.fastq.bam" 'sample one.bam'
printf '%s\n' "$work/sample one.bam" >bam.list
args=(bin -a 'assembly space.fa' --bam-list bam.list --threads 2 --seed 42)
"$binary" "${args[@]}" -o first >first.log 2>&1 || { cat first.log; exit 1; }
grep -F '[marker] computed' first.log
# The tiny fixture has too little evidence for the ensemble. Keep the normal
# output format and size floor even when falling back to the native partition.
test -f first.members.tsv && test -f first.bins.tsv
grep -F 'retaining native partition' first.log
"$binary" "${args[@]}" --marker -o repeat >repeat.log 2>&1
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
export RABBITBIN_MARKER_HOME="$work/missing"
"$binary" "${args[@]}" -o off --no-marker >off.log 2>&1
test "$(cat first.members.tsv)" = "$(cat off.members.tsv)"
if "$binary" "${args[@]}" -o missing >missing.log 2>&1; then exit 1; fi
grep -F 'missing marker files' missing.log
if "$binary" "${args[@]}" -o conflict --marker --no-marker >conflict.log 2>&1; then exit 1; fi
grep -F 'conflicts' conflict.log
echo "Native marker smoke tests passed"
