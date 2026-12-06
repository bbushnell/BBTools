#!/usr/bin/env bash
set -eo pipefail
if [[ $# == 0 || $1 == --help ]];then
 cat <<'HELP'
Usage: dev/testncrnaddladmission.sh t=1 -Xmx1g -eoom

Finite in-place native-OR-DDL admission and unchanged serving-order fixtures.
Covers earlier-ID overwrite, scratch reset, native fallback retention, zero-native
admission at the inclusive raw-hit threshold, original-ID ties, unchanged caps
and constructor errors before workers. No genome, resource, caller or alignment.

HELP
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
source "${DIR}javasetup.sh"
parseJavaArgs --xmx=1g --xms=128m --mode=fixed "$@"
setEnvironment
exec java $EA $EOOM $SIMD $XMX $XMS $XSS -XX:+ExitOnOutOfMemoryError \
 -cp "${DIR}current/" test.prok.NcrnaDdlAdmissionTest "$@"
