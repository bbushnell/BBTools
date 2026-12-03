#!/bin/bash

usage(){
echo "
Written by Brian Bushnell
Last modified November 26, 2026

Description:  Merges multiple SAM or BAM files into one, keeping only the header
from the first file.  Reads and writes BAM natively.  This is a concatenation,
not a coordinate-sorted merge, so the output header is marked SO:unsorted.

Usage:  mergesam2.sh <files> out=<file>
   or:  mergesam2.sh in=a.bam,b.bam,c.bam out=merged.bam

Parameters:
reads=-1        Maximum total alignment records to merge across all inputs.
                Alias: maxreads. Negative is unlimited; zero merges no records.
                Headers do not count. Mates and secondary/supplementary
                alignments count separately; the limit may split a pair or group.
                Header loading and buffering may read ahead of the logical limit.

Java Parameters:
-da             Disable assertions.

Please contact Brian Bushnell at bbushnell@lbl.gov if you encounter any problems.
For documentation and the latest version, visit: https://bbmap.org
"
}

if [ -z "$1" ] || [ "$1" = "-h" ] || [ "$1" = "--help" ]; then
	usage
	exit
fi

resolveSymlinks(){
	SCRIPT="$(cd "$(dirname "$0")" && pwd)/$(basename "$0")"
	while [ -h "$SCRIPT" ]; do
		DIR="$(dirname "$SCRIPT")"
		SCRIPT="$(readlink "$SCRIPT")"
		[ "${SCRIPT#/}" = "$SCRIPT" ] && SCRIPT="$DIR/$SCRIPT"
	done
	DIR="$(cd "$(dirname "$SCRIPT")" && pwd)"
	if [ -f "$DIR/bbtools.jar" ]; then
		CP="$DIR/bbtools.jar"
	else
		CP="$DIR/current/"
	fi
}

setEnv(){
	. "$DIR/javasetup.sh"
	. "$DIR/memdetect.sh"

	parseJavaArgs "--xmx=400m" "--xms=400m" "--mode=fixed" "$@"
	setEnvironment
}

launch() {
	CMD="java $EA $EOOM $SIMD $XMX $XMS -cp $CP jgi.MergeSam2 $@"
	echo "$CMD" >&2
	java $EA $EOOM $SIMD $XMX $XMS -cp "$CP" jgi.MergeSam2 "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
