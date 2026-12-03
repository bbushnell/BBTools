#!/usr/bin/env bash
# Orf equals/offline contract fixture launcher.
set -eo pipefail
DIR="$(cd "$(dirname "$0")/.." && pwd)"
. "$DIR/javasetup.sh"
ARGS=(); JVM_ARGS=()
for arg in "$@"; do
	case "${arg,,}" in
	--xmx=*|--xms=*|--mem=*|--percent=*|--mode=*|-xmx[0-9]*|xmx[0-9]*|-xmx=*|xmx=*|\
	-xms[0-9]*|xms[0-9]*|-xms=*|xms=*|\
	-ea|-da|ea|da|-eoom|eoom|-exitonoutofmemoryerror|exitonoutofmemoryerror|\
	simd|simd=t|simd=true|simd=f|simd=false|nosimd) JVM_ARGS+=("${arg,,}");;
	*) ARGS+=("$arg");;
	esac
done
parseJavaArgs --xmx=64m --xms=32m --mode=fixed simd=f "${JVM_ARGS[@]}"
setEnvironment
exec java -Dfile.encoding=UTF-8 -XX:ActiveProcessorCount=1 $EA $EOOM $SIMD $XMX $XMS -cp "$DIR/current/" test.jgi.OrfEqualsTest "${ARGS[@]}"
