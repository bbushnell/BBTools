#!/bin/bash

usage(){
echo "
Written by Brian Bushnell
Last modified February 9, 2015

Description:  Splits a SAM file into plus-mapped, minus-mapped,
and unmapped records.  Mapped records with flag 0x10 clear route to
plus; mapped records with flag 0x10 set route to minus; unmapped
records have flag 0x4 set.  Headers and empty lines are not counted.

Usage:  splitsam.sh <input> [plus output] [minus output] [unmapped output]
        splitsam.sh <input> <plus output> <minus output> <unmapped output> header

Records for omitted trailing outputs are discarded but still counted.
With all three output positions supplied, a fifth header token
(case-insensitive) copies each encountered SAM header to every
present writer.  Later arguments are ignored.

Input may be stdin or a SAM file, raw or gzipped.
Outputs must be SAM files, and may be gzipped.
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

	parseJavaArgs "--xmx=128m" "--xms=128m" "--mode=fixed" "$@"
	setEnvironment
}

launch() {
	CMD="java $EA $EOOM $SIMD $XMX $XMS -cp $CP jgi.SplitSamFile $@"
	echo "$CMD" >&2
	java $EA $EOOM $SIMD $XMX $XMS -cp "$CP" jgi.SplitSamFile "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
