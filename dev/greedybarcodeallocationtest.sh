#!/usr/bin/env bash
# GreedyBarCodeFinder allocation baseline/fixed fixture; no production compilation.
set -eo pipefail
DIR="$(cd "$(dirname "$0")/.." && pwd)"
. "$DIR/javasetup.sh"
parseJavaArgs --xmx=256m --xms=256m --mode=fixed -ea simd=f eoom "$@"
setEnvironment
APP_ARGS=()
for arg in "$@"; do
	case "$arg" in
		-Xmx*|Xmx*|-Xms*|Xms*|--xmx=*|--xms=*|--mem=*|--percent=*|--mode=*|-ea|-da|eoom|-eoom|simd=*) ;;
		*) APP_ARGS+=("$arg") ;;
	esac
done
exec java -Dfile.encoding=UTF-8 -XX:ActiveProcessorCount=1 $EA $EOOM $SIMD $XMX $XMS -cp "$DIR/current/" test.jgi.GreedyBarCodeFinderAllocationTest "${APP_ARGS[@]}"
