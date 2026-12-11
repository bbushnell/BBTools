#!/usr/bin/env bash
# Compare complete count tables across worker counts, including multiword k-mers.
set -euo pipefail
export LC_ALL=C
root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
for mate in 1 2; do
  awk -v mate="$mate" 'BEGIN{
    state=781+mate
    for(r=1;r<=8192;r++){
      seq=""; for(i=0;i<72;i++){state=state*16807%2147483647;seq=seq substr("ACGT",1+int(state/536870912),1)}
      if(r%7==0)seq=substr(seq,1,34)"N"substr(seq,36)
      print ">r"r"/"mate"\n"seq
    }
  }' > "reads$mate.fa"
done
for type in default LogLog; do
  args=()
  [[ $type == default ]] || args+=(loglogtype=LogLog)
  for t in 1 2 4; do
    bash "$root/kmercountmulti.sh" -Xmx256m -Xms64m in=reads1.fa in2=reads2.fa k=7,15,34,7 ways=3 seed=17 buckets=2048 stdev=t t="$t" "out=$type-$t.tsv" "${args[@]}" > "$type-$t.log" 2>&1
    cmp "$type-1.tsv" "$type-$t.tsv"
  done
  awk '!/^#/{if(NF!=3 || $2<=0)exit 1; seen[$1]++; n++} END{if(n!=3 || seen[7]!=1 || seen[15]!=1 || seen[34]!=1)exit 1}' "$type-1.tsv"
  printf '%s: complete count and standard deviation tables agree for 1, 2 and 4 threads\n' "$type"
done
printf '>only\nAAAAAA\n' > one.fa
for type in default LogLog; do
  args=(); [[ $type == default ]] || args+=(loglogtype=LogLog)
  for t in 1 4; do
    bash "$root/kmercountmulti.sh" -Xmx128m -Xms32m in=one.fa k=3 seed=1 t="$t" "out=tiny-$type-$t.tsv" "${args[@]}" >tiny.log 2>&1
    cmp "tiny-$type-1.tsv" "tiny-$type-$t.tsv"
  done
  awk '!/^#/{if($1!=3 || $2<0)exit 1; n++} END{if(n!=1)exit 1}' "tiny-$type-1.tsv"
done
printf '#K\tCount      \n3\t4          \n' | cmp - tiny-LogLog-1.tsv
printf 'Single-read controls match with 1 and 4 threads\n'
