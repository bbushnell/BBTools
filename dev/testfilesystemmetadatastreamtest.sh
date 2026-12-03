#!/usr/bin/env bash
# Check finite TestFilesystem metadata stream ownership in one fresh Epsilon JVM.
set -eo pipefail
DIR="$(cd "$(dirname "$0")/.." && pwd)"
. "$DIR/javasetup.sh"
if [ "$#" -ne 1 ]; then
	echo "Usage: $(basename "$0") mode=baseline|mode=fixed" >&2
	exit 1
fi
case "$1" in
	mode=baseline)
		MODE=baseline
		;;
	mode=fixed)
		MODE=fixed
		;;
	*)
		echo "Usage: $(basename "$0") mode=baseline|mode=fixed" >&2
		exit 1
		;;
esac
parseJavaArgs --xmx=128m --xms=128m --mode=fixed -ea simd=f
setEnvironment
JGI338_SCRATCH="$(mktemp -d "${TMPDIR:-/tmp}/testfilesystemmetadata.XXXXXX")"
cleanup(){
	rm -rf "$JGI338_SCRATCH"
}
trap cleanup EXIT
cd "$JGI338_SCRATCH"
java -Dfile.encoding=UTF-8 -Duser.language=en -Duser.country=US \
	-XX:ActiveProcessorCount=1 -XX:+UnlockExperimentalVMOptions \
	-XX:+UseEpsilonGC -Xlog:gc $EA $EOOM $SIMD $XMX $XMS \
	-cp "$DIR/current/" test.jgi.TestFilesystemMetadataStreamTest mode="$MODE"
