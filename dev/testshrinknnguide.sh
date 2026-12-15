#!/usr/bin/env bash
# Guide state transitions, paired gates, global ranking and the documented CLI.
set -eo pipefail
if [[ $# == 0 || ${1:-} == --help ]]; then
    printf '%s\n' 'Usage: dev/testshrinknnguide.sh out=fresh_directory ow=f -Xmx1g'
    exit 0
fi
fixture_root=
for arg in "$@"; do
    case "$arg" in
        out=*) fixture_root=${arg#out=};;
    esac
done
[[ -n $fixture_root && ! -e $fixture_root ]]
DIR=$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)
source "$DIR/javasetup.sh"
parseJavaArgs --xmx=1g --xms=64m --mode=fixed "$@"
setEnvironment
java $EA $EOOM $SIMD $XMX $XMS $XSS -cp "$DIR/current/" test.ml.ShrinkNNGuideTest "bbtools=$DIR" "$@"

cd "$fixture_root/free_pair"
bash "$DIR/shrinknn.sh" --help > shrinknn.help.txt
example=$(awk '/^  shrinknn\.sh guide=t / { print }' shrinknn.help.txt)
[[ -n $example && $example != *$'\n'* ]]
read -r -a command <<< "$example"
[[ ${command[0]} == shrinknn.sh ]]
bash "$DIR/${command[0]}" "${command[@]:1}" -Xmx512m "$EA" > launcher.stdout 2> launcher.stderr
gzip -t shrunk.bbnet.gz
grep -Fxq $'accepted_generations\t1' shrunk.bbnet.gz.work/selection.tsv
grep -Fxq 'NATIVE_SHRINK_CHAIN_COMPLETE_CALLER_ASSESSMENT_PENDING' shrunk.bbnet.gz.work/complete.txt

reject_network(){
    local input=$1
    local message=$2
    local output=${input%.bbnet}.selected.bbnet
    if bash "$DIR/shrinknn.sh" guide=t "in=$input" "out=$output" train=train.tsv \
        validate=monitor.tsv trainerconfig=recovery.config -Xmx512m "$EA" > "$output.log" 2>&1; then
        printf 'ShrinkNN unexpectedly accepted %s\n' "$input" >&2
        return 1
    fi
    grep -Fq "$message" "$output.log"
    [[ ! -e $output && ! -e $output.work ]]
}
reject_network no_hidden.bbnet 'Guide node folding requires at least one hidden layer'
reject_network unsupported_activation.bbnet 'Unsupported guide activation'
reject_network partitioned.bbnet 'Partitioned networks require partition-aware degree rules'
reject_network blocked.bbnet 'ShrinkNN currently requires edgeblocksize=1'
printf '%s\n' SHRINK_GUIDE_DOCUMENTED_LAUNCHER_PASS > ../launcher.complete.txt

# The edge-only report must keep this small, positive loss in plain decimal.
printf '#dims\t1\t1\t0\n0\t1\n1\t1\n2\t1.000001\n' > small_loss.tsv
bash "$DIR/shrinknn.sh" in=parent.bbnet out=small_loss.bbnet train=train.tsv \
    validate=small_loss.tsv trainertype=train ranking=magnitude epochs=1 maxrounds=1 \
    -Xmx512m "$EA" > small_loss.stdout 2> small_loss.stderr
dense_loss=$(awk -F '\t' '$1=="dense_loss" {print $2}' small_loss.bbnet.work/selection.tsv)
[[ $dense_loss =~ ^0\.[0-9]*[1-9][0-9]*$ ]]
printf '%s\n' SHRINKNN_LEGACY_PLAIN_LOSS_PASS > ../legacy_plain_loss.complete.txt
