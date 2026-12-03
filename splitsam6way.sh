#!/bin/bash

usage(){
echo "
Written by Brian Bushnell
Last modified June 15, 2017

Description:  Splits SAM records into 6 output files by read side,
mapped strand, and mapping status.  First-in-template records, including records
also marked last, and records marked as neither first nor last route as R1;
last-only records route as R2.

Usage:  splitsam6way.sh <input> <r1plus> <r1minus> <r1unmapped> <r2plus> <r2minus> <r2unmapped> [maxReads]

Routes:
  r1plus      first/neither/both, mapped, plus strand
  r1minus     first/neither/both, mapped, non-plus strand
  r1unmapped  first/neither/both, unmapped
  r2plus      last-only R2, mapped, plus strand
  r2minus     last-only R2, mapped, non-plus strand
  r2unmapped  last-only R2, unmapped

Use case-insensitive 'null' to suppress any output.
Header lines encountered before termination go to every non-null output.
maxReads limits processed alignments, excluding headers; omit it to process all alignments.
Counts include reads for null outputs; SAM '*' sequences add zero stored bases.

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
	CMD="java $EA $EOOM $SIMD $XMX $XMS -cp $CP jgi.SplitSam6Way $@"
	echo "$CMD" >&2
	java $EA $EOOM $SIMD $XMX $XMS -cp "$CP" jgi.SplitSam6Way "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
