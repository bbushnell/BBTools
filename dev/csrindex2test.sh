#!/usr/bin/env bash
# Exact scalar and matrix tests for packed sketch-index construction.
set -eo pipefail
SCRIPT=$(readlink -f -- "${BASH_SOURCE[0]}")
DIR=$(cd "$(dirname "$SCRIPT")/.." && pwd)
if [[ -f $DIR/bbtools.jar ]]; then CP=$DIR/bbtools.jar; else CP=$DIR/current; fi
source "$DIR/javasetup.sh"
JVM_ARGS=()
TOOL_ARGS=()
for arg in "$@"; do
    case ${arg,,} in
        -xmx*|-xms*|-ea|-da|eoom|simd=t|simd=f) JVM_ARGS+=("$arg");;
        in=*|t=*|buckets=*) TOOL_ARGS+=("$arg");;
        *) echo "Unexpected fixture argument: $arg" >&2; exit 2;;
    esac
done
parseJavaArgs --xmx=512m --xms=64m --mode=fixed "${JVM_ARGS[@]}"
setEnvironment
exec java $EA $EOOM $SIMD $XMX $XMS $PROXY -cp "$CP" test.ddl.CSRIndex2Test "${TOOL_ARGS[@]}"
