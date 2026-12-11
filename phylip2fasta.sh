#!/bin/bash

usage(){
echo "
Written by Brian Bushnell
Last modified October 3, 2014

Description:  Converts one PHYLIP sequence alignment to FASTA.

Usage:   phylip2fasta.sh in=<input> out=<output>

Reads files or stdin, compressed or uncompressed. The header gives the number
of taxa and aligned sites. An optional I or S selects the input layout.

Input Parameters:
in=<file>       The input phylip file; this is the only required parameter.
layout=auto     Detect sequential or interleaved records. Set either explicitly
                if both interpretations fit the header.
names=auto      Detect strict (10-column) or relaxed (whitespace-delimited)
                taxon names. Strict names may contain spaces. Interleaved
                continuation blocks may omit names or consistently repeat them.
dot=keep        Preserve dots. Use match to copy the first taxon's character
                at that site, or gap to write a hyphen. Gaps (-), missing sites
                (?), stops (*), and case are preserved. Site numbers are ignored.
unpigz=true     Decompress with pigz for faster decompression.

Output Parameters:
out=<file>      Fasta output destination.

Java Parameters:
-Xmx            This will set Java's memory usage, overriding autodetection.
                -Xmx20g will specify 20 gigs of RAM, and -Xmx200m will specify 200 megs.
                    The max is typically 85% of physical memory.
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

	parseJavaArgs "--xmx=800m" "--xms=800m" "--percent=82" "--mode=auto" "$@"
	setEnvironment
}

launch() {
	CMD="java $EA $EOOM $SIMD $XMX $XMS -cp $CP jgi.PhylipToFasta $@"
	echo "$CMD" >&2
	java $EA $EOOM $SIMD $XMX $XMS -cp "$CP" jgi.PhylipToFasta "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
