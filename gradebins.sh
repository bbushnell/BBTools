#!/bin/bash

usage(){
echo "
Written by Brian Bushnell
Last modified February 26, 2026

Description:  Grades metagenome bins for completeness and contamination.
The contigs can be labeled with their taxID; in which case the header should
contain 'tid_X' somewhere where X is a number unique to their proper genome.
Alternately, CheckM2 or ProkCC reports can be supplied, optionally with EukCC.
Do not include a 'chaff' file (for unbinned contigs) when grading.
Completeness Score is (sum of completeness*size)/(total size) for all bins.
Contamination Score is (sum of contam*size)/(total size) for all bins.
Total Score is (sum of (completeness-5*contam)^2) for all bins.
Bin Definitions:
UHQ: >=99% complete and <=1% contam (subset of VHQ)
VHQ: >=95% complete and <=2% contam (subset of HQ)
HQ:  >90% complete and <5% contam
MQ:  >=50% complete and <10% contam, but not HQ
LQ:  <50% complete and <10% contam
VLQ: <20% complete and <10% contam    (subset of LQ)
HCN: >=10% contam (High CoNtam, contains everything not in other sets)

Usage:  gradebins.sh ref=assembly bin*.fa
or
gradebins.sh ref=assembly.fa in=bin_directory
or
gradebins.sh taxin=tax.txt in=bins

Input parameters:
ref=<file>      The original assembly that was binned.
noref=f         Missing reference sizes or zero-length sequences stop grading.
                Set noref=t to warn and report NA for undefined scores while
                retaining scores with known denominators and imported estimates.
in=<directory>  Location of bin fastas.
checkm=<file>   Optional CheckM2 quality_report.tsv file or directory.
prokcc         Runs ProkCC on the input bins and imports its temporary report.
                Use the flag alone, without '='. Requires installed ProkCC models.
                The temporary report is removed unless keeptemp=t or verbose=t.
prokcc=<file>   Optional existing ProkCC TSV report, or directory/prokcc.tsv.
                Reads bin_id, gene_completeness, and gene_contamination from
                the #columns header. Scores are fractions, not percentages.
                Cannot be combined with checkm/checkm2. With eukcc, the result
                with higher completeness wins (ties favor ProkCC).
                Matches bin filename cores; duplicate cores keep the last row.
                Extra rows are ignored; missing bins use the usual fallback.
                Imports r16/r23/r5/trna gene counts when available. Bins with
                all four counts skip calling even with callgenes=t; missing
                counts retain the normal calling path. Known imported counts
                are preserved. Missing/NA 18S alone never triggers calling.
                Unavailable counts and CDS length are printed as NA.
                This imports predictions; it does not run ProkCC.
eukcc=<file>    Optional EukCC eukcc.csv file or directory.
cami=<file>     Optional binning file from CAMI which indicates contig TaxIDs.
taxin=<file>    Read reference totals from a tab-delimited table with taxID,
                size in bases, and contig count in the first three columns.
                Rows with the same taxID are added together. See taxout.
                Use a nonpositive taxID (such as -1) for an unlabeled row.
gtdb=<path>     GTDB-Tk summary table, or a directory containing
                gtdbtk.bac120.summary.tsv, gtdbtk.ar53.summary.tsv, or both.
tree=f          Supply tree=<file> to grade against that taxonomy for this run,
                or tree=t to use the shared/default tree. A GTDB-Tk summary
                also enables tree use.
gff=<file>      Optional gff file.
imgmap=<file>   Optional IMG map file, for renamed IMG gff input.
spectra=<file>  Use a local QuickClade index. An explicit server setting
                takes precedence regardless of argument order.
server=         When classifying, server=f requires a readable local index. With
                server=t, use the QuickClade server. When server and spectra
                are both omitted, classification uses the server.
cov=<file>      Optional path to QuickBin coverage file.
loadmt=t        Load bins multithreaded.
ignoreunknown=f Exclude contigs without positive taxID labels from truth counts.
                Bins containing no labeled bases fail rather than inventing truth.

Output parameters:
report=<file>   Report on bin size, quality, and taxonomy.
taxout=<file>   Generate a tax file from the reference (for use with taxin).
hist=<file>     Cumulative bin size and contamination histogram.
ccplot=<file>   Per-bin completeness/contam data.
contamhist=<file> Histogram plotting #bins or bases vs %contam.
swapnl          Swap L50/N50 so N indicates a length, and L a number.
                A threshold is printed only when the cumulative bin sizes
                reach that percentage of the reference assembly.

Processing parameters:
userna=f        Require rRNAs and tRNAs for HQ genomes.  This needs either
                a gff file or the callgenes flag.  Specifically, HQ and
                subtypes require at least 1 16S, 23S, and 5S, plus 18 tRNAs.
callgenes=f     Call rRNAs and tRNAs.  Suboptimal for some RNA types.
pgm=<file>      Base gene model for this invocation with callgenes=t.
                Omit for the shipped default. A recognized positional .pgm
                file also selects the base model.
taxaware=t      Use a packaged model for a known phylum when available.
                Otherwise use pgm= or the shipped default. Set taxaware=f
                to use that base model for every bin. A custom model with different
                k-mer lengths or offsets also runs alone.
aligner=quantum Aligner for gene calling.
clade=          Assign taxonomy using QuickClade. Enabled by default with
                report= or spectra=. Set clade=f to skip classification.

Proxy Parameters:
proxyhost=<addr>  HTTPS proxy hostname for environments requiring a proxy
                to reach external servers.  Sets -Dhttps.proxyHost for Java.
proxyport=<num>   HTTPS proxy port number.  Sets -Dhttps.proxyPort for Java.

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

	parseJavaArgs "--xmx=4g" "--xms=4g" "--mode=fixed" "$@"
	setEnvironment
}

launch() {
	CMD="java $EA $EOOM $SIMD $PROXY $XMX $XMS -cp $CP bin.GradeBins $@"
	echo "$CMD" >&2
	java $EA $EOOM $SIMD $PROXY $XMX $XMS -cp "$CP" bin.GradeBins "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
