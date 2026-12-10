#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
test_classpath="${BBTOOLS_TEST_CLASSPATH:-$root/current}"
exec java -ea --add-modules jdk.incubator.vector -Xmx1g -cp "$test_classpath" test.jgi.TestFormatHistogramOptionsTest "$@"
