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
# The only contig is below the default output threshold.
test "$(wc -l < first.members.tsv)" -eq 1
test "$(wc -l < first.bins.tsv)" -eq 1
# The same test runs in minimal runtime images without diffutils.
members_sha=$(sha256sum < first.members.tsv)
"$binary" "${args[@]}" -o repeat >repeat.log 2>&1
grep -F '[marker] hit' repeat.log
test "$members_sha" = "$(sha256sum < repeat.members.tsv)"
# The output threshold alone determines whether this singleton survives.
"$binary" "${args[@]}" -o singleton --min-bin-size 5404 >singleton.log 2>&1
test "$(wc -l < singleton.members.tsv)" -eq 2
grep -F $'1\tNODE_1_length_5374_cov_8.558988\t' singleton.members.tsv
"$binary" "${args[@]}" -o below --min-bin-size 5405 >below.log 2>&1
test "$members_sha" = "$(sha256sum < below.members.tsv)"
cache=("$XDG_CACHE_HOME"/rabbitbin/markers/*.hits)
test -s "${cache[0]}"
printf 'truncated\n' >"${cache[0]}"
"$binary" "${args[@]}" -o repaired >repaired.log 2>&1
grep -F '[marker] computed' repaired.log
test "$members_sha" = "$(sha256sum < repaired.members.tsv)"
gzip -c 'assembly space.fa' > compressed.fa.gz
"$binary" bin -a compressed.fa.gz --bam 'sample one.bam' -o compressed \
  --threads 1 --no-marker-cache >compressed.log 2>&1
grep -F '[marker] computed' compressed.log
test "$members_sha" = "$(sha256sum < compressed.members.tsv)"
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
echo "Native marker smoke tests passed"
