#!/usr/bin/env bash
# Exercise KmerCountShort stdout writer completion in one fresh JVM.
set -eo pipefail
DIR="$(cd "$(dirname "$0")/.." && pwd)"
. "$DIR/javasetup.sh"
parseJavaArgs --xmx=128m --xms=128m --mode=fixed -ea simd=f "$@"
setEnvironment
exec java -Dfile.encoding=UTF-8 -Duser.language=en -Duser.country=US -XX:ActiveProcessorCount=2 $EA $EOOM $SIMD $XMX $XMS -cp "$DIR/current/" test.jgi.KmerCountShortWriterCompletionTest "$@"
