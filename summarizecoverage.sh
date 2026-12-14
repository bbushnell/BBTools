#!/bin/bash

usage(){
echo "
Written by Brian Bushnell
Last modified April 5, 2020

Description:  Summarizes pileup.sh basecov files with one row per reported
              position. Use delta=f. Headers must start with # or be omitted.

Usage:        summarizecoverage.sh *basecov.txt out=<output file>

Parameters:
in=<file>           'in=' is not necessary.  Any filename used as a
                    parameter will be assumed to be an input basecov file.
out=<file>          Write the summary here.  Default is stdout.
reflen=-1           If positive, use this as the total reference length.
                    Set it for sparse inputs that omit zero-depth positions.
                    Otherwise, the denominator is the number of data rows.
lines=-1            Global limit on nonempty input lines, including headers.
                    Later inputs still receive a row after the limit is reached.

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

	parseJavaArgs "--xmx=200m" "--xms=200m" "--mode=fixed" "$@"
	setEnvironment
}

launch() {
	CMD="java $EA $EOOM $SIMD $XMX $XMS -cp $CP covid.SummarizeCoverage $@"
	java $EA $EOOM $SIMD $XMX $XMS -cp "$CP" covid.SummarizeCoverage "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
