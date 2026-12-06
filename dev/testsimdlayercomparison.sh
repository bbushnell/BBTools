#!/bin/bash
# Exact-output fixtures, capability guards and fixed-work SIMD relocation comparison.
set -eo pipefail
if [[ $# == 0 || ${1:-} == --help ]];then
	printf '%s\n' 'Usage: testsimdlayercomparison.sh mode=golden|guards|benchmark out=result.tsv'
	printf '%s\n' 'Benchmark options: kernel=banded|active|diagonal length=512 loops=1000 warmup=100 minseconds=10'
	printf '%s\n' 'Use minseconds=0 only for sizing pilots; keep fixed work identical between timed arms.'
	printf '%s\n' 'Reporting only: mode=summary in=completed_timing_directory out=fresh_prefix'
	printf '%s\n' 'Writes fresh_prefix.raw.tsv and .summary.tsv; validates all 30 original clocks/results/diagnostics.'
	printf '%s\n' 'Reporting fixtures: mode=summarytest out=fresh_result.tsv'
	exit 0
fi
pushd . > /dev/null
SCRIPT="${BASH_SOURCE[0]}"
while [ -h "$SCRIPT" ];do
	cd "$(dirname "$SCRIPT")"
	nextScript="$(readlink "$(basename "$SCRIPT")")"
	SCRIPT="$nextScript"
done
cd "$(dirname "$SCRIPT")/.."
DIR="$(pwd)/"
popd > /dev/null
if [ -f "${DIR}bbtools.jar" ];then
	CP="${DIR}bbtools.jar"
else
	CP="${DIR}current/"
fi
source "${DIR}javasetup.sh"
parseJavaArgs --xmx=512m --xms=512m --mode=fixed "$@"
setEnvironment
exec java $EA $EOOM $SIMD $XMX $XMS $XSS -XX:+ExitOnOutOfMemoryError -cp "$CP" test.idaligner.SimdLayerComparison "$@"
