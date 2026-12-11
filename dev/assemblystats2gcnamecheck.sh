#!/usr/bin/env bash
# Check that tabs in descriptions have the same effect as spaces in the GC report and statistics.
set -euo pipefail
export LC_ALL=C
root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
for type in fa fq; do
  marker='>'
  [[ $type == fa ]] || marker='@'
  for ending in lf crlf; do
    eol=$'\n'
    [[ $ending == lf ]] || eol=$'\r\n'
    input="tab.$type"
    # The consecutive tabs straddle the 32768-byte input buffer boundary.
    prefix=$(awk 'BEGIN{for(i=0;i<32766;i++)printf "a"}')
    {
      printf '%s%s\t\tGG A\t%sAC%s' "$marker" "$prefix" "$eol" "$eol"
      if [[ $type == fq ]]; then printf '+%sII%s' "$eol" "$eol"; fi
      printf '%ssecond\tTT%sGG%s' "$marker" "$eol" "$eol"
      if [[ $type == fq ]]; then printf '+%sII%s' "$eol" "$eol"; fi
    } > "$input"
    tr '\t' ' ' < "$input" > "space.$type"
    for label in tab space; do
      for report in off on; do
        opts=()
        if [[ $report == on ]]; then opts+=("gc=$label.gc"); fi
        bash "$root/stats.sh" "in=$label.$type" format=3 gcformat=1 addname=f phs=t \
          overwrite=t "${opts[@]}" > "$label.$report.stats" 2> "$label.$report.log"
      done
      cmp "$label.off.stats" "$label.on.stats"
    done
    cmp tab.gc space.gc
    cmp tab.off.stats space.off.stats
    # The existing FASTQ name field includes its leading @.
    namePrefix=''
    [[ $type == fa ]] || namePrefix='@'
    awk -F '\t' -v first="$namePrefix$prefix  GG A " -v second="${namePrefix}second TT" '
      NR==1{if(NF!=10)exit 1}
      NR==2{if(NF!=10 || $1!=first || $2!=2 || $3!=0.5 || $4!=0.5 || $10!=0.5)exit 1}
      NR==3{if(NF!=10 || $1!=second || $2!=2 || $5!=1 || $10!=1)exit 1}
      END{if(NR!=3)exit 1}' tab.gc
    printf '%s %s: counts, full names and GC columns passed\n' "$type" "$ending"
  done
done
