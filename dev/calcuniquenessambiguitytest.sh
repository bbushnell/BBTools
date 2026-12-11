#!/usr/bin/env bash
# Exercise fixed, random and pair samples with ambiguous and unambiguous bases.
set -euo pipefail
export LC_ALL=C
root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
for seq in ACN ACA ACR ACU ACT; do printf '>%s\n%s\n' "$seq" "$seq"; done > reads.fa
printf '>r1/1\nTTTTTTTTTTNNN\n>r2/1\nTTTTTTTTTTAAA\n' > left.fa
printf '>r1/2\nCCCCCCCCCCGGG\n>r2/2\nCCCCCCCCCCGGG\n' > right.fa
for mode in default strict legacy; do
  args=()
  case "$mode" in
    strict) args+=(skipambiguous=t);;
    legacy) args+=(skipambiguous=f);;
  esac
  base=(-Xmx320m -Xms64m k=3 interval=1 count=t percent=f t=1)
  bash "$root/bbcountunique.sh" "${base[@]}" in=reads.fa "out=$mode.tsv" "${args[@]}" > "$mode.log" 2>&1
  awk '!/^#/{print $1,$2,$3}' "$mode.tsv" > "$mode.counts"
  if [[ $mode == legacy ]]; then
    printf '1 1 1\n2 0 0\n3 0 0\n4 1 1\n5 0 0\n'
  else
    printf '1 0 0\n2 1 1\n3 0 0\n4 1 1\n5 0 0\n'
  fi | cmp - "$mode.counts"
  for side in left right; do
    other=right
    [[ $side == left ]] || other=left
    bash "$root/bbcountunique.sh" "${base[@]}" offset=10 "in=$side.fa" "in2=$other.fa" \
      "out=$mode-$side.tsv" "${args[@]}" > "$mode-$side.log" 2>&1
    awk '!/^#/{print $1,$8}' "$mode-$side.tsv" > "$mode-$side.pairs"
    if [[ $mode == legacy ]]; then printf '1 1\n2 0\n'; else printf '1 0\n2 1\n'; fi | cmp - "$mode-$side.pairs"
  done
  printf '%s fixed, random and paired samples passed\n' "$mode"
done
