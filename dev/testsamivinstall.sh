#!/usr/bin/env bash
# Run from the qualified BBTools build with the approved SAM-IV-positive fixture.
set -euo pipefail

input_arg=
root_arg=
output_arg=
for arg in "$@"; do
  case "$arg" in
    in=*) input_arg=${arg#*=} ;;
    samivroot=*) root_arg=${arg#*=} ;;
    out=*) output_arg=${arg#*=} ;;
    *)
      printf 'Unknown option: %s\n' "$arg" >&2
      exit 2
      ;;
  esac
done
if [[ -z $input_arg || -z $root_arg || -z $output_arg ]]; then
  printf 'Usage: %s in=fixture.fa samivroot=alternate-directory out=new-output-directory\n' "$0" >&2
  exit 2
fi
input=$(realpath -e -- "$input_arg")
alternate=$(realpath -e -- "$root_arg")
installed=$(realpath -e -- resources/callgenes_SAM_IV)
fmn_root=$(realpath -e -- resources/callgenes_FMN)
[[ -f $input && -f $alternate/manifest.tsv && -f $fmn_root/manifest.tsv && $alternate != "$installed" ]]
mkdir -- "$output_arg"
output=$(realpath -e -- "$output_arg")
mkdir -- "$output/bad_manifest"
printf 'Invalid manifest header\n' > "$output/bad_manifest/manifest.tsv"

run_caller() {
  local name=$1
  shift
  bash callgenes.sh "in=$input" "out=$output/$name.gff" taxonomy=f gffinputordinal=t t=1 -ea -eoom -Xmx4g "$@" \
    > "$output/$name.stdout" 2> "$output/$name.stderr"
}

check_enabled() {
  local log=$output/$1.stderr
  grep -Fxq 'ncRNA DDL controls: family=samiv bins=512 minHits=6 topN=32 patience=4 consensusOnly=true nativeModelIndex=false' "$log"
  grep -Fxq 'ncRNA DDL hash mask: family=samiv mask=12345' "$log"
  grep -Fxq 'ncRNA DDL relative admission: family=samiv topFraction=0.25' "$log"
  grep -Eq '^SAM-IV native mapper defaults: models=47 seedK=17 seedKeys=1740 seedMinHits=1 .*scoreA=0\.0 scoreB=12\.0$' "$log"
}

check_disabled() {
  if grep -Eq '^(SAM-IV (native mapper defaults|controls):|ncRNA DDL controls: family=samiv )' "$output/$1.stderr"; then
    printf 'SAM-IV loaded in the %s case\n' "$1" >&2
    exit 1
  fi
}

check_rejected() {
  local name=$1
  local diagnostic=$2
  shift 2
  if run_caller "$name" "$@"; then
    printf 'CallGenes accepted the %s case\n' "$name" >&2
    exit 1
  fi
  grep -Fq -- "$diagnostic" "$output/$name.stderr"
}

run_caller installed
check_enabled installed
run_caller alternate "samivroot=$alternate" \
  "ncrnaboundarytrace=$output/endpoints.tsv.gz" ncrnaboundarytracefamily=samiv
check_enabled alternate
cmp -- "$output/installed.gff" "$output/alternate.gff"
gzip -cd -- "$output/endpoints.tsv.gz" |
  awk -F '\t' '$1=="S"{count++} END{if(!count)exit 1; print count}' > "$output/endpoint_score_rows.txt"

fmn_options=(ncrnafamily=fmn "ncrnafamilyroot=$fmn_root" ncrnascoreb=4)
run_caller independent_roots "${fmn_options[@]}" "samivroot=$alternate"
grep -Eq '^FMN native mapper defaults: models=[1-9][0-9]* .*scoreA=0\.0 scoreB=4\.0$' "$output/independent_roots.stderr"
check_enabled independent_roots

missing_root="samivroot=$output/absent"
run_caller family_off samiv=f "$missing_root"
check_disabled family_off
run_caller umbrella_off ncrna=f "$missing_root"
check_disabled umbrella_off
run_caller cds_only cdsonly=t "$missing_root"
check_disabled cds_only

check_rejected missing_root "Missing required samiv manifest: $output/absent/manifest.tsv" \
  "${fmn_options[@]}" "$missing_root"
check_rejected malformed_root "Unexpected header: $output/bad_manifest/manifest.tsv" \
  "samivroot=$output/bad_manifest"
check_rejected conflicting_roots 'Do not combine ncrnafamilyroot with the typed resource root for samiv' \
  ncrnafamily=samiv "ncrnafamilyroot=$installed" "samivroot=$alternate"

printf 'SAM-IV installation fixture passed\n'
