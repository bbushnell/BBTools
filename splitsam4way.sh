#!/bin/bash

usage(){
echo "
Written by Brian Bushnell
Last modified January 21, 2015

Description:  Splits SAM records into plus-strand, minus-strand, chimeric,
              and unmapped output files by flag and reference/strand relationships.

Usage:  splitsam4way.sh <input> <outplus> <outminus> <outchimeric> <outunmapped>

Use the case-insensitive literal path null to suppress only that output file.
SAM headers are copied to every enabled output as they are encountered.

Routes:
  unmapped:  unmapped, mate-unmapped, unpaired, or secondary records
  chimeric:  mapped paired non-secondary records on different references,
             or with the same observed strands
  plus/minus: remaining records by first-fragment strand, or mate strand for
              non-first fragments

Read and bucket counts include records whose selected writer is suppressed.
Missing SEQ contributes zero stored bases without CIGAR inference.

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

	parseJavaArgs "--xmx=128m" "--xms=128m" "--mode=fixed" "$@"
	setEnvironment
}

launch() {
	CMD="java $EA $EOOM $SIMD $XMX $XMS -cp $CP jgi.SplitSam4Way $@"
	echo "$CMD" >&2
	java $EA $EOOM $SIMD $XMX $XMS -cp "$CP" jgi.SplitSam4Way "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
