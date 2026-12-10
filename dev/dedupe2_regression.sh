#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
# Select a recorded isolated test build when supplied; otherwise use this checkout.
test_classpath="${BBTOOLS_TEST_CLASSPATH:-$root/current}"
exec java -ea --add-modules jdk.incubator.vector -Xmx1g -cp "$test_classpath" test.jgi.Dedupe2RegressionTest "$@"
