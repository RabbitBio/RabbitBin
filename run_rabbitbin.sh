#!/usr/bin/env bash
# Pass BAMs directly so V6-QU sees the same whole and half-contig depths.
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "$0")" && pwd -P)
export PATH="$script_dir:$PATH"
if (( $# < 2 )); then
  echo "Usage: $0 [bin options] assembly.fa sample1.bam [sample2.bam ...]" >&2
  exit 1
fi
options=()
identity=${PCTID:-}
min_depth=${MINDEPTH:-}
while (( $# )) && [[ ! -f "$1" ]]; do
  case $1 in
    --percent-identity|--percent-identity=*) identity= ;;
    --min-contig-depth|--min-contig-depth=*) min_depth= ;;
    --gfa|--taxonomy|--markers|--marker-cache-dir|--export-fragment-depth)
      # Option values may themselves be existing files.
      options+=("$1")
      shift
      if (( ! $# )); then
        echo "Missing value for ${options[-1]}" >&2
        exit 1
      fi ;;
  esac
  options+=("$1")
  shift
done
if [[ -n $identity ]]; then options+=(--percent-identity "$identity"); fi
if [[ -n $min_depth ]]; then options+=(--min-contig-depth "$min_depth"); fi
if (( $# < 2 )); then
  echo "Provide an existing assembly followed by at least one sorted BAM." >&2
  exit 1
fi
assembly=$1
shift
for bam in "$@"; do
  if [[ ! -f "$bam" ]]; then
    echo "BAM not found: $bam" >&2
    exit 1
  fi
done
output=$(basename -- "$assembly").rabbitbin-${RB_LABEL:-bins}-$(date '+%Y%m%d_%H%M%S')/out
exec rabbitbin bin "${options[@]}" --assembly "$assembly" --output "$output" --bam "$@"
