#!/bin/bash

usage(){
echo "
Written by Brian Bushnell
Last modified November 13, 2025

Description:  Summarizes how completely ESTs (expressed sequence tags) align to reference scaffolds.
Existing SAM/BAM input is consumed directly.  FASTA/FASTQ input is first mapped
to a temporary SAM file with BBMap and these flags:
k=13 maxindel=100000 customtag ordered nodisk

Usage:          bbest.sh in=<input file> out=<stats file>

Parameters:
in=<file>       Specify a SAM/BAM file or stdin containing EST alignments.
                FASTA/FASTQ input is mapped with BBMap, then temporary output
                deletion is attempted after processing.
out=<file>      Specify the output stats file (default is stdout).
ref=<file>      Reference file for FASTA/FASTQ mapping; report metadata for
                SAM/BAM input.
est=<file>      Report metadata only.
fraction=0.98   Minimum matching-base fraction of the group query length
                for the 'all' bucket.
ow=t            Set overwrite mode.
append=f        Parsed (alias app), but not applied to the main report writer.

Output counts contiguous groups of non-secondary SAM records.  Names ending
with '_part_' followed by 1-5 digits and a nonempty prefix are grouped
under that prefix.
Leading @SQ header lines provide n_ref_scaffolds and n_ref_bases.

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

	parseJavaArgs "--xmx=120m" "--xms=120m" "--mode=fixed" "$@"
	setEnvironment
}

launch() {
	CMD="java $EA $EOOM $SIMD $XMX $XMS -cp $CP jgi.SamToEst $@"
	echo "$CMD" >&2
	java $EA $EOOM $SIMD $XMX $XMS -cp "$CP" jgi.SamToEst "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
