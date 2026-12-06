#!/usr/bin/env bash
set -eo pipefail
if [[ $# == 0 || $1 == --help ]];then
 cat <<'HELP'
Usage: dev/testncrnaconsensusddlselection.sh t=1 -Xmx1g -eoom

Finite per-family consensus selection and retained-policy guards. Checks CLI
aliases, comma/repeated entries, duplicates, invalid widths/admissions, loaded
settings, native cap/patience and stale retained consensus policies. Loads shipped
consensus/seed resources; no genomes, calling, grading or alignment.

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
 -cp "${DIR}current/" test.prok.NcrnaConsensusDdlSelectionTest "$@"
