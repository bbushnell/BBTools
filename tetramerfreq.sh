#!/bin/bash

usage(){
echo "
Written by Shijie Yao and Brian Bushnell
Last modified April 25, 2025

Description: DNA canonical k-mer window analysis.
By default, canonical DNA tetramers are counted for each window in a sequence.
The window slides along the sequence by the step length.
Reverse-complement pairs share one column. U is treated as T.
K-mers spanning N or other ambiguous bases are ignored; those bases are
excluded from the GC denominator.

Usage: tetramerfreq.sh in=<input file> out=<output file> step=500 window=2000

Input may be fasta or fastq, compressed or uncompressed.

Standard parameters:
in=<file>           DNA sequence input file
out/freq=<file>     Output file name
step/s=INT          Step size; must be positive (default 500)
window/w=INT        Window size; <=0 uses one whole-sequence row (default 2kb)
                    For positive sizes, a final partial window is omitted
short/keepshort=T/F Print rows for sequences shorter than the window (default F)
dropshort=T/F       Suppress rows for sequences shorter than the window (default T)
k=INT               Kmer length (default 4)
gc=T/F              Print a GC column in the output
float/floats/fraction=T/F
                    Output fractions instead of counts
comp/gccomp/compensate=T/F
                    GC-compensate k-mer values

Output modes:
float=F comp=F      Raw counts
float=T comp=F      Raw fractions
float=F comp=T      Rounded GC-compensated counts
float=T comp=T      GC-compensated fractions
                    GC-compensated fractions may not sum to 1

Java Parameters:
-Xmx            This will set Java's memory usage, overriding autodetection.
                -Xmx20g will specify 20 gigs of RAM, and -Xmx200m will
                specify 200 megs. The max is typically 85% of physical memory.
-eoom           This flag will cause the process to exit if an out-of-memory
                exception occurs.  Requires Java 8u92+.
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

	parseJavaArgs "--xmx=1000m" "--xms=1000m" "--percent=42" "--mode=auto" "$@"
	setEnvironment
}

launch() {
	CMD="java $EA $EOOM $SIMD $XMX $XMS -cp $CP jgi.TetramerFrequencies $@"
	echo "$CMD" >&2
	java $EA $EOOM $SIMD $XMX $XMS -cp "$CP" jgi.TetramerFrequencies "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
