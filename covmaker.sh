#!/bin/bash

usage(){
echo "
Written by Brian Bushnell
Last modified February 18, 2026

Description:  Makes cov files for QuickBin.
Notes: This program can use a lot of memory when there are many contigs.
Sam files use less memory than bam.  

Usage:
covmaker.sh *.sam out=cov.txt
or
covmaker.sh in=sample1.bam,sample2.bam out=cov.txt
or
covmaker.sh cov.txt out=cov7.txt condense=7 reorder

File parameters:
ref=<file>      Assembly FASTA. A positional FASTA also supplies the assembly.
covstats=<files>  BBMap coverage statistics tables, one per sample. Supply
                the assembly or a SAM/BAM reference header for contig lengths.
in=<file>       Input.  Properly named files (*.sam, etc) do not need 'in='.
                Sam, bam, and cov files are supported as input;
		bam uses the most memory, and cov the least.
out=<file>      Write one coverage profile. With overwrite=f or append=t,
                use a new filename. Each profile has its own contig IDs.
out=<file>      Output coverage file.

Other parameters
condense=<int>  When there are more than this many samples (sam/bam files),
                combine some into the same logical sample to save memory.
condense=auto   Estimate the number of logical samples from depth
                correlations (merge-distance elbow) and condense to that.
                Useful when many libraries are highly correlated, which
                inflates evidence and harms binning; groups are chosen
                by depth similarity.
gapratio=3.0    For condense=auto, use the largest relative jump in merge
                distance exceeding this ratio to estimate the target count.
alwaysmerge=0.95  Count correlation links at or above this threshold toward
                the minimum number of estimated merges.
nevermerge=0.70   Only links above this correlation count toward the maximum.
                A separate merge cost determines which columns are summed.
reorder=t       Order sample columns by decreasing sum of log(1 + depth).
                Score the first 100,000 contigs that are read, skipping those
                shorter than minseed. Tied samples keep their input order.
mincontig=100   Ignore contigs shorter than this.  Saves memory.
readthreads=4   Load up to this many sam/bam files concurrently.
                Lower uses less memory (when there are more samples).
minseed=2.5k    Minimum contig length used to rank samples for reorder.
magnitude=t     Use magnitude (total sample volume) in merge decisions -
                prioritize low-volume samples.
cosine=t        Use cosine similarity in merge decisions - 
                prioritize similar samples.
entropy=f       Use depth entropy in merge decisions - 
                prioritize low-entropy samples.
negcos=f        Invert the cosine function to prioritize dissimilar samples.
magpower=1.0    Raise sample volume to this power to alter its strength.
entpower=0.25   Raise entropy to this power.
compare=100k    Maximum number of the largest contigs to use for pairwise
                depth comparisons. Must be positive.
lognorm=f       Use logs of normalized depth, instead of raw depth,
                for pairwise similarity.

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

	parseJavaArgs "--xmx=4000m" "--xms=4000m" "--percent=84" "--mode=auto" "$@"
	setEnvironment
}

launch() {
	CMD="java $EA $EOOM $SIMD $XMX $XMS -cp $CP bin.CovMaker $@"
	echo "$CMD" >&2
	java $EA $EOOM $SIMD $XMX $XMS -cp "$CP" bin.CovMaker "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
