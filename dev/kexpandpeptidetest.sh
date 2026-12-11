#!/usr/bin/env bash
# Check observed peptide windows and alphabet validation through the public launcher.
set -euo pipefail
export LC_ALL=C
root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d); trap 'rm -rf -- "$work"' EXIT
cd "$work"
printf '>standard\nACDEFGHIKLMNPQRSTVWY*\n' > protein.fa
printf '@forward\nWQHXef*\n+\nIIIIIII\n' > short.fq
launch(){
  bash "$root/kmutate.sh" -Xmx160m -Xms32m t=1 overwrite=t "$@" >stdout.log 2>stderr.log
}
launch in=protein.fa out=single.fa amino=t k=1
awk '!/^>/' single.fa | sort > single.got
printf '%s' 'ACDEFGHIKLMNPQRSTVWY*' | fold -w1 | sort > single.want
cmp single.want single.got
launch in=short.fq out=short.fa k=2 amino=t
awk '!/^>/' short.fa | sort > short.got
printf '%s\n' WQ QH EF 'F*' | sort > short.want
cmp short.want short.got
launch in=protein.fa out=default.fa amino=t
awk '!/^>/{for(i=1;i+11<=length;i++)print substr($0,i,12)}' protein.fa | sort -u > default.want
awk '!/^>/' default.fa | sort > default.got
cmp default.want default.got
launch amino=t k=12 in=protein.fa out=explicit.fa
cmp default.fa explicit.fa
for option in amino8=t k=0 k=13 edist=1; do
  if launch in=protein.fa out=rejected.fa amino=t "$option"; then exit 1; fi
  grep -q IllegalArgumentException stderr.log; test ! -e rejected.fa
done
printf 'All 20 residues and stop, lowercase FASTQ, unknown-residue window break, forward orientation, default k=12, and option rejection passed.\n'
