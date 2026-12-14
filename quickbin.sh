#!/bin/bash

usage(){
echo "
Written by Brian Bushnell
Last modified February 26, 2026

Description:  Bins contigs using coverage and kmer frequencies.
If reads or covstats are provided, coverage will be calculated from those;
otherwise, it will be parsed from contig headers.  Coverage can be parsed
from Spades or Tadpole contig headers; alternatively, renamebymapping.sh
can be used to annotate the headers with coverage from multiple sam files.
Any number of sam files may be used (from different samples of the same
environment, usually).  The more sam files, the more accurate.  Ideally,
sam files will be generated from paired reads like this:
bbmap.sh ref=contigs.fa in=reads.fq ambig=random mateqtag minid=0.9 maxindel=10 out=mapped.sam
For PacBio-only metagenomes, it is best to generate synthetic paired
reads from the PacBio CCS reads and align them:
randomreadsmg.sh in=ccs.fa out=synth.fq depth=10 variance=0 paired length=250 avginsert=600

Usage:
quickbin.sh in=contigs.fa out=bins *.sam covout=cov.txt report=report.tsv
or
quickbin.sh in=contigs.fa out=bins cov=cov.txt
or
quickbin.sh contigs.fa out=bins *.sam

File parameters:
in=<file>       Assembly input.  A file named *.fa does not need 'in='.
reads=<file>    Read input (sam or bam).  Multiple sam files may be used,
                comma-delimited, or as plain arguments without 'reads='.
                Multiple files will be assumed to be independent samples.
covout=<file>   Coverage file summarizing sam files; allows rerunning
                QuickBin much faster. With overwrite=f or append=t, use a
                new coverage filename. Each profile has its own contig IDs.
cov=<file>      Coverage profile from QuickBin covout or CovMaker.
                Files named cov*.txt do not need 'cov='.
covstats=<files>  Comma-separated BBMap coverage statistics tables, one per
                sample. A positional .txt, .tsv or .cov file is recognized
                by its #ID and Avg_fold header fields.
                For both cov and covstats, each file must include every
                retained contig. Rows for discarded contigs are optional.
                With -da, missing rows contribute zero depth in all sample
                columns supplied by that file.
out=<pattern>   A % in the filename, as in bin%.fa, selects per-bin files.
                A filename with an extension, as in combined.fa, collects
                all contigs in one file. A directory such as out=bins uses
                bins/bin_%.fa. Markers in parent directories are literal.
chaff           Enable to write small clusters to a shared file.
chaffnums=f     Append cluster number to contigs in chaff.
report=<file>   Report on bin size, quality, and taxonomy.
maxsamples=8    When there are more than this many samples (sam/bam files),
                combine some into the same logical sample to save memory.
		It is likely better done manually by combining samples from
		the same depth or environment.
readthreads=4   Load up to this many sam/bam files concurrently.
                Lower uses less memory (when there are more samples).
writethreads=4  Write up to this many bins concurrently.
gzip=f          Gzip output fastas (if output is a directory).

Size parameters:
mincluster=50k  (mcs) Minimum output cluster size in base pairs; smaller
                clusters will share a residual file if chaff=t.
mincontig=100   Don't load contigs smaller than this; reduces memory usage.
maxnrate=0.75   Discard contigs where more than this fraction of the bases are
                undefined (N), and thus carry too little signal to bin.
                Contigs with fewer valid tetramers than half of mincontig are
                also discarded.  Real assemblies contain no such contigs, but
                shredded synthetic references (e.g. CAMI) can.
minseed=2500    Minimum contig length to create a new cluster; reducing this
                can increase speed dramatically for large metagenomes,
                increase sensitivity for small contigs, and slightly increase
                contamination.  In particular, large metagenomes with only
                1 sample will run slowly if this is below 2000; with
                at least 3 samples the speed should not be affected much.
minresidue=200  Minimum length for a residual bin to search for a match by
                similarity. Shorter contigs can still join a cluster through
                reciprocal links. Unmatched contigs remain eligible for output.
dumpsequence    (TODO) Discard sequence to reduce memory usage.
dumpheaders     (TODO) Discard headers to reduce memory usage.
minpentamersize=2k  Increase this to reduce memory usage.

Stringency parameters:
normal          Default preset. Aims at under 1% contamination. Stricter
                settings reduce both completeness and contamination.
                Pass the preset name or shorthand as a flag, e.g. vstrict or vs.
                Presets in order from strictest to loosest (name/shorthand=value):
                istrict/is=0.25    zstrict/zs=0.4     ystrict/ys=0.5
                xstrict/xs=0.6     hstrict/hs=0.65    ustrict/us=0.7
                vstrict/vs=0.8     strict/s=0.9       normal/n=1.0
                loose/l=1.125      vloose/vl=1.25     uloose/ul=1.375
                hloose/hl=1.44     xloose/xl=1.5      yloose/yl=2.0
                zloose/zl=2.5      iloose/il=5.0
strictness=1.0  Cutoff multiplier. Lower is stricter. Accepts a number, preset
                name, or shorthand (e.g. strictness=0.8 or stringency=vs).

Depth parameters:
flat            Ignore depth; may still be used with bam files for e.g. MDA.
                Required flag if there is no coverage information.
autocondense=f  Condense correlated samples into logical samples at load time
                by summing their depth columns (same machinery as CovMaker
                condense=auto).  Correlated libraries (technical replicates,
                resequenced samples) otherwise inflate coverage evidence and
                loosen cutoffs.  autocondense=N keeps at most N sample columns.
condensetarget=auto  Target logical sample count for autocondense;
                'auto' estimates it from depth correlations.
gapratio=3.0    Estimate the target count from the largest relative jump in
                merge distance exceeding this ratio.
alwaysmerge=0.95  Count correlation links at or above this threshold toward
                the minimum number of estimated merges.
nevermerge=0.70   Only links above this correlation count toward the maximum.
                A separate merge cost determines which columns are summed.
sampleestimator=legacy  'cluster' estimates the effective sample count
                (which sets cutoff stringency) from depth correlation
                clustering instead of the distinct-log-bin heuristic.
                Estimation alone preserves all depth columns. With multiple
                columns the effective count is at least 2. Autocondense runs
                first and can reduce the data to a single column.
covlr=f         Coverage likelihood-ratio triage veto: reject a merge when a
                calibrated length-aware statistical test (see CovLR.java,
                math adapted with citation from NeLLi-team/warpbin) says the
                depth profiles are confidently from different genomes.
                Assumes independent samples - combine with autocondense=t
                if samples may be correlated.
covlrheur=f     Also scale the heuristic merge score by the coverage LR.
covlrreplace=f  With covlr=t, use the LR INSTEAD OF the hand depth-ratio,
                covariance, and product cutoffs (their threshold comparisons
                are skipped; the values still feed the merge score and nets).
depthoracle=legacy  Depth decision mode: 'legacy' is the original cutoffs
                (bitwise-identical old behavior), 'lr' substitutes the
                coverage LR for them (same as covlr=t covlrreplace=t), and
                'fused' combines depth ratio, covariance, and the LR into
                one calibrated log-odds score thresholded once (weights
                depend on sample count up to 9; experimental, under tuning).
fusedthresh=0   Acceptance threshold for depthoracle=fused, in log-odds
                units; higher is more conservative with merges.  Scales
                with stringency like the covlr gate. A score equal to the
                adjusted threshold passes this check.
fusedskipproduct=f  With depthoracle=fused, drop the downstream product
                (composition x depth) veto as in 'lr' mode. If covlr=t is
                also set, its separate LR veto still applies. Experimental.
covlrmratio=1   Term multipliers for the fused score (on ln(depthRatio),
covlrmcov=1     covariance, and the coverage LR respectively).  Default 1
covlrmlr=1      reproduces the fitted fusion; for tuning the constants.
depthvectors=<file>  Training only: emit sampled raw depth predictors with
                ground-truth labels for fitting the fused mode's constants.
                Use validate=t and tid-labeled contigs. The legacy depth
                ratio can reject a pair before sampling. Use a non-legacy
                depthoracle to include pairs that exceed that ratio.
dvprob=0.2      Per-comparison emission probability for depthvectors.
covlrthresh=-3.0  Veto threshold in nats at normal stringency; lower values
                veto less.  Scales with stringency and edge support.
covlrslope=8.0  Stringency-scaling slope for covlrthresh, in nats per
                natural-log unit of stringency.
covlrk=350      Read-sampling noise constant of the LR model.
covlrsigma=0.12 Relative biological depth dispersion of the LR model.
covlrdet=0.5    Depth below which a sample counts as absent.

Taxonomy parameters
clade=          Assign taxonomy using QuickClade. Enabled by default with
                report= or spectra=. Set clade=f to skip classification.
tocladefast=t   Reuse available k-mer counts when preparing a QuickClade
                query. GC then uses total bin length. Set to f to rescan
                each contig. GC then uses defined bases and all members
                contribute their pentamers.
sketch=f        Use SendSketch to determine taxonomy of output bins.
spectra=<file>  Use a local QuickClade index. An explicit server setting
                takes precedence regardless of argument order.
server=         When classifying, server=f requires a readable local index. With
                server=t, use the QuickClade server. When server and spectra
                are both omitted, classification uses the server.
                Reference is optional and available at:
		https://sourceforge.net/projects/bbmap/files/Resources/

Neural network parameters:
net=auto        Specify a neural network file to use; default is
                bbmap/resources/quickbin1D_all.bbnet
cutoff=0.52     Neural network output threshold; higher increases specificity,
                lower increases sensitivity.  This is a soft cutoff that
                moderates other stringency settings, so increasing it would
                make 'strict' mode stricter.

Training vector parameters:
These emit feature vectors for the contig pairs QuickBin actually compared,
for use as neural network training data. Use validate=t and contig headers
with labels such as 'tid_1234'. The outcome flags use the comparison score
before the final merge decision. A positive score recommends a merge.
vectorout=<file>  Destination for feature vectors.  Nothing is emitted
                unless this is set; the emit flags below have no effect
                on their own.
emitTP=t        Emit same-taxon pairs with a positive score.
emitFP=t        Emit different-taxon pairs with a positive score.
emitFN=t        Emit same-taxon pairs with a zero or negative score after
                initial bin-map construction.
emitTN=t        Emit different-taxon pairs with a zero or negative score.
minEmitSize=0   Ignore pairs whose smaller contig is below this length.
maxEmitSize=2g  Ignore pairs whose smaller contig is above this length.
negativeEmitProb=1  Emit different-taxon pairs at this rate, to reduce
                the fraction of negative examples.
banbadmerges=f  Veto merges that would create an impure cluster, so
                emitted labels stay reliable.  Merges are still chosen
                normally, so the vectors reflect real binning behavior;
                this is the flag to use when generating training data.
perfectoracle=f Decide every merge from the labels instead of by
                comparison.  This is a diagnostic, not a training mode:
                it measures how well the rest of the pipeline performs
                given hypothetically perfect merge decisions.

Edge-processing parameters:
e1=0            Edge-first clustering passes; may increase speed
                at the cost of purity.
e2=5            Later edge-based clustering passes.
maxEdges=2      Follow up to this many edges per contig.
minmapq=20      When loading sam files, do not make edges from reads
                with map lower than this.  Setting it to 0 will allow
                ambigiously-mapped reads and may improve completeness.
                Reads below minmapq are still used for depth.
minid=0.96      When loading sam files, ignore reads aligned with
                identity below this, both for edges and coverage.
edgeStringency1=0.25  Stringency for edge-first clustering;
                      lower is more stringent.
edgeStringency2=1.1    Stringency for later edge-based clustering.
minEdgeWeight=2       Ignore edges made from fewer read pairs.
minEdgeRatio=0.4      Ignore edges under this fraction of max edge weight.
goodEdgeMult=1.35     Merge stringency multiplier for contigs joined by
                      an edge; lower is more stringent.

Quantization parameters:
gcwidth=0.02    Width of GC matrix gridlines.  Smaller is faster.
depthwidth=0.5  Width of depth matrix gridlines.  Smaller is faster.  This
                is on a log2 scale so 0.5 would mean 2 gridlines per power
                of 2 depth - lines at 0.707, 1, 1.414, 2, 2.818, 4, etc.
Note: Halving either quantization parameter can roughly double speed,
but may decrease recovery of shorter contigs.

Other parameters:
validate=f            If contig headers have a term such as 'tid_1234', this
                      will be parsed and used to evaluate correctness.
printcc=f             Print completeness/contam after each step.
callgenes=f           Call genes when grading the final bins.
pgm=<file>            Base gene model for bin grading (default: shipped model).
taxaware=t            Use a packaged phylum model when available. Set to f to
                      use the base model for every bin. Custom models with different k-mer
                      settings run alone.
callssu=f             Call 16S and 18S genes; do not merge clusters with
                      incompatible SSU sequence.
minssuid=0.96         SSUs with identity below this are incompatible.
aligner=quantum       Options include ssa2, glocal, drifting, banded, crosscut.
threads=auto          Number of threads; default is logical cores.
fuselowerlimit=5k     Reduce stringency for merging clusters as small as this.
fuseupperlimit=900k   Reduce stringency for merging clusters as big as this.
fuseupperlimit2=9m    Don't fuse small clusters into clusters bigger than this.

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

	parseJavaArgs "--xmx=4000m" "--xms=4000m" "--percent=84" "--mode=auto" "$@"
	setEnvironment
}

launch() {
	CMD="java $EA $EOOM $SIMD $PROXY $XMX $XMS -cp $CP bin.QuickBin $@"
	echo "$CMD" >&2
	java $EA $EOOM $SIMD $PROXY $XMX $XMS -cp "$CP" bin.QuickBin "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
