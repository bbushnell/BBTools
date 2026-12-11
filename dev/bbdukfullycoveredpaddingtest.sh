#!/usr/bin/env bash
# Check exact unpadded masks, then independently expand them by coordinate.
set -euo pipefail
export LC_ALL=C
root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
cat > cases <<'CASES'
interior CCCCCCCAAAAAAAAAACCCCCC 10-15
left AAAAAACCCCC 1-4 2-4
right CCCCCAAAAAA 8-11 8-10
both AAAAA 1-5 2-4
two CCAAAAAACAAAAAACC 5-6,12-13
isolated CCCAAACCC none
absent CCCCCCCC none
CASES
awk '{q=$2;gsub(/./,"I",q);print "@"$1"\n"$2"\n+\n"q}' cases > in.fq
for launcher in bbduk.sh bbdukOld.sh; do
  for mink in -1 2; do
    for pad in 0 2 3 100; do
      for symbol in N X lowercase; do
        awk -v pad="$pad" -v sym="$symbol" -v mink="$mink" '{
          intervals=(mink==2 && NF==4 ? $4 : $3); n=split(intervals,r,",");seq="";qual=""
          for(i=1;i<=length($2);i++){
            hit=0
            for(j=1;j<=n;j++){if(r[j]!="none"){split(r[j],b,"-");if(i>=b[1]-pad && i<=b[2]+pad)hit=1}}
            base=substr($2,i,1); seq=seq (hit ? (sym=="lowercase"?tolower(base):sym) : base)
            qual=qual (hit && sym=="N"?"!":"I")
          }
          print "@"$1"\n"seq"\n+\n"qual
        }' cases > expected.fq
        bash "$root/$launcher" -Xmx200m -Xms64m in=in.fq out=actual.fq literal=AAA k=3 "mink=$mink" maskmiddle=f rcomp=f \
          "kmask=$symbol" mfc=t "trimpad=$pad" t=1 minlen=1 ordered=t qin=33 qout=33 overwrite=t > run.log 2>&1
        cmp expected.fq actual.fq
        expectedCount=$(awk 'NR==FNR{if(NR%4==2)original[NR]=$0;next} FNR%4==2{for(i=1;i<=length($0);i++)n+=(substr($0,i,1)!=substr(original[FNR],i,1))}END{print n+0}' in.fq expected.fq)
        awk -v count="$expectedCount" '$1=="KMasked:"{seen++;if($5!=count)exit 1}END{if(seen!=1)exit 1}' run.log
      done
    done
  done
printf '%s: complete sequences, qualities and masked-base counts passed\n' "$launcher"
done
printf 'Seven reads, four pad lengths, three masking modes, with and without short k-mers: all FASTQ sequences and qualities match.\n'
