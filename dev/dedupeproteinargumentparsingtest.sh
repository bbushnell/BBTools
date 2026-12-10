#!/usr/bin/env bash
# DedupeProtein constructor-only filename parsing fixture launcher.
set -eo pipefail
DIR="$(cd "$(dirname "$0")/.." && pwd)"
. "$DIR/javasetup.sh"
parseJavaArgs --xmx=128m --xms=32m --mode=fixed simd=f "$@"
setEnvironment
exec java -Dfile.encoding=UTF-8 $EA $EOOM $SIMD $XMX $XMS -cp "$DIR/current/" test.jgi.DedupeProteinArgumentParsingTest "$@"
