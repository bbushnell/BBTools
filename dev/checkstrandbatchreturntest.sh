#!/usr/bin/env bash
# Check finite CheckStrand batch returns in one fresh JVM.
# Supply mode=baseline|fixed and resourceRoot=/absolute/path/to/BBTools.
set -eo pipefail
DIR="$(cd "$(dirname "$0")/.." && pwd)"
. "$DIR/javasetup.sh"
parseJavaArgs --xmx=128m --xms=128m --mode=fixed -ea simd=f "$@"
setEnvironment
exec java -Dfile.encoding=UTF-8 -Duser.language=en -Duser.country=US -XX:ActiveProcessorCount=1 $EA $EOOM $SIMD $XMX $XMS -cp "$DIR/current/" test.jgi.CheckStrandBatchReturnTest "$@"
