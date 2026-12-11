#!/usr/bin/env bash
# One low-depth substitution surrounded by high-depth sequence; both scan directions mark the same site.
set -euo pipefail
export LC_ALL=C
root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
original=GCTAGTCAACGTGCTTCGAAGGCTACTACAGGTCCACGTCGAATCGGTAGTCGACCTATAG
pos=31
mutant="${original:0:pos}T${original:pos+1}"
test "${original:pos:1}" != T
for ext in fa fq; do
  for ((i=0;i<=64;i++)); do
    name="ref$i"; seq="$original"
    if [[ $i == 64 ]]; then name=query; seq="$mutant"; fi
    if [[ $ext == fa ]]; then
      printf '>%s\n%s\n' "$name" "$seq"
    else
      quality=${seq//?/I}
      printf '@%s\n%s\n+\n%s\n' "$name" "$seq" "$quality"
    fi
  done > "input.$ext"
  for mode in default quality quality1 lowercase N R; do
    args=(); expected="$mutant"; quality=${mutant//?/I}
    case "$mode" in
      default|quality|quality1)
        [[ $mode == default ]] || args+=(markmode=quality)
        if [[ $ext == fa ]]; then expected="${mutant:0:pos}N${mutant:pos+1}"
        else
          char=2 # Q17 after reducing Q40
          if [[ $mode == quality1 ]]; then char='"'; fi
          quality="${quality:0:pos}$char${quality:pos+1}"
        fi
        [[ $mode != quality1 ]] || args+=(mw1=t);;
      lowercase) args+=(markmode=lowercase); expected="${mutant:0:pos}t${mutant:pos+1}";;
      N|R) args+=("markmode=$mode"); expected="${mutant:0:pos}$mode${mutant:pos+1}";;
    esac
    bash "$root/bbnorm.sh" -Xmx256m -Xms64m "in=input.$ext" "out=out.$ext" passes=1 meo=t keepall=t \
      k=11 cells=65536 hashes=2 t=1 ecco=f prefilter=f minprob=0 minq=0 ecr=6 \
      eclt=3 echt=12 qin=33 qout=33 overwrite=t "${args[@]}" > run.log 2>&1
    awk -v expected="$expected" 'substr($0,2)=="query"{getline; if($0!=expected)exit 1;seen++} END{if(seen!=1)exit 1}' "out.$ext"
    if [[ $ext == fq ]]; then
      awk -v expected="$quality" '$0=="@query"{getline;getline;getline;if($0!=expected)exit 1;seen++} END{if(seen!=1)exit 1}' out.fq
    fi
    awk '$1=="Errors" && $2=="Marked:"{if($3!=1)exit 1;seen++}END{if(seen!=1)exit 1}' run.log
  done
  printf '%s: default, quality, Q1, lowercase, N, and R passed\n' "$ext"
done

opts=(-Xmx256m -Xms64m keepall=t k=11 cells=65536 hashes=2 t=1 ecco=f prefilter=f minprob=0 minq=0 ecr=6 eclt=3 echt=12 qin=33 qout=33 overwrite=t)
for ext in fa fq; do
  for mode in quality lowercase N; do
    bash "$root/bbnorm.sh" "${opts[@]}" "in=input.$ext" out=fallback.fq passes=1 ecc=t eccmaxqual=0 mue=t "markmode=$mode" > fallback.log 2>&1
    base=$(awk '$0=="@query"{getline; print substr($0,32,1)}' fallback.fq)
    case $mode in
      lowercase) test "$base" = t;;
      N) test "$base" = N;;
      quality) if [[ $ext == fa ]]; then test "$base" = N; else test "$base" = T; fi;;
    esac
    awk '$1=="Errors" && $2=="Marked:"{if($3!=1)exit 1;seen++} END{if(seen!=1)exit 1}' fallback.log
  done
done
bash "$root/bbnorm.sh" "${opts[@]}" in=input.fa out=from-fasta.fq passes=2 ecc1=f eccf=t meo=t > multipass.log 2>&1
awk '$0=="@query"{getline; if(substr($0,32,1)!="N")exit 1; seen++} END{if(seen!=1)exit 1}' from-fasta.fq
if bash "$root/bbnorm.sh" "${opts[@]}" in=input.fa out=invalid.fa meo=t markmode=invalid > invalid.log 2>&1; then exit 1; fi
grep -q 'markmode must be' invalid.log
test ! -e invalid.fa
printf 'Failed-correction fallback, two-pass FASTA through FASTQ, and invalid mode checks passed.\n'
for mate in 1 2; do
  awk -v mate="$mate" 'NR%4==1{print $0"/"mate; next}{print}' input.fq > "r$mate.fq"
done
bash "$root/bbnorm.sh" "${opts[@]}" in=r1.fq in2=r2.fq out=p1.fq out2=p2.fq passes=1 meo=t markmode=lowercase > paired.log 2>&1
for mate in 1 2; do
  awk -v h="@query/$mate" '$0==h{getline;if(substr($0,32,1)!="t")exit 1;seen++}END{if(seen!=1)exit 1}' "p$mate.fq"
done
awk '$1=="Errors" && $2=="Marked:"{if($3!=2)exit 1;seen++}END{if(seen!=1)exit 1}' paired.log
printf 'Paired control: one mark per mate passed.\n'
