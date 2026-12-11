#!/bin/bash

usage(){
echo "
Written by Brian Bushnell
Last modified October 14, 2026

Description:  RQCFilter does raw Illumina read trimming and artifact removal.
The dependencies are available at http://portal.nersc.gov/dna/microbial/assembly/bushnell/RQCFilterData.tar

Performs quality-trimming, artifact removal, linker-trimming, adapter trimming, and spike-in removal using BBDuk.
Performs human/cat/dog/mouse/microbe removal using BBMap.
It requires 40 GB RAM for mousecatdoghuman, but only 1GB or so without them.

Usage:  rqcfilter.sh in=<input file> path=<output directory> rqcfilterdata=<path to RQCFilterData directory>

Primary I/O parameters:
in=<file>           Input reads.
in2=<file>          Use this if 2nd read of pairs are in a different file.
pairedtosingle=f    In the first BBDuk filtering step, discard read 2 of each pair and process read 1 as single-end.
out=<file>          Primary filtered-read output filename. Defaults to a name derived from in=.
out2=<file>         Optional separate output filename for the second read of each pair.
                    With nexteralmp=t, final reads are split into category files.
path=null           Directory for final output files.
                    For log=, reproduceName= and filelist=, the directory (with a trailing slash)
                    is prepended unless the filename already starts with it. For example, with path=out/,
                    log=/tmp/run.log becomes out//tmp/run.log.

Reference file path parameters:
rqcfilterdata=      Path to unzipped RQCFilterData directory.  Default is /global/projectb/sandbox/gaag/bbtools/RQCFilterData
ref=<file,file>     Comma-delimited list of additional reference files for filtering via BBDuk.

Output parameters:
scafstats=scaffoldStats1.txt Scaffold stats file name (how many reads matched each reference scaffold).
kmerstats=kmerStats1.txt     Kmer stats file name (duk-like output).
log=status.log               Progress log filename. With a .tmp suffix, the log keeps that name during the run.
                             On success RQCFilter removes the suffix before writing the completion marker.
donefile=RQCFilter_finished.txt  Completion marker file name.
filelist=file-list.txt       List of output files.
stats=filterStats.txt        Overall stats file name.
stats2=filterStats2.txt      Better overall stats file name.
ihist=ihist_merge.txt        Insert-size histogram filename. Set merge=f to skip insert-size estimation.
outribo=ribo.fq.gz           Output for ribosomal reads, if removeribo=t.
reproduceName=reproduce.sh   Shell script containing the pipeline commands. Defaults to reproduce.sh in the output directory.
dryrun=f                     Record commands and skip most pipeline tools. Reference data is still required.
                             The run can write logs and reports, replace the completion marker, and run taxonomic reference filtering.
usetmpdir=t                  For intermediate files, use SLURM_TMP, then TMPDIR, then tmpdir= if set.
                             If none is set, or usetmpdir=f, use the output directory.
tmpdir=<directory>           Directory for intermediate files when usetmpdir=t and both environment variables are unset.
deletetemp=t                 (delete) Remove intermediate read files and temporary tax-filtered references after use.
                             Set deletetemp=f to keep them. If the final tile-filter stage is skipped, RQCFilter
                             still copies the reads to the requested output and keeps the intermediate files.

Adapter trimming parameters:
trimhdist=1         Hamming distance used for trimming.
trimhdist2=         Hamming distance used for trimming with short kmers.  If unset, trimhdist will be used.
trimk=23            Kmer length for trimming stage.
mink=11             Minimum kmer length for short kmers when trimming.
trimfragadapter=t   Trim all known Illumina adapter sequences, including TruSeq and Nextera.
trimrnaadapter=f    Trim Illumina TruSeq-RNA adapters.
bisulfite=f         Currently, this trims the last 1bp from all reads after the adapter-trimming phase.
findadapters=t      For paired-end files, attempt to discover the adapter sequence with BBMerge and use that rather than a set of known adapters.
swift=f             Trim Swift sequences: Trailing C/T/N R1, leading G/A/N R2.

Quality trimming parameters:
qtrim=f             Quality-trim read ends after k-mer matching in the first artifact filter.
                    Use f for off, l for left, r for right, or rl for both. Bare qtrim selects the right end.
                    A numeric value such as qtrim=15 trims both ends using that quality threshold.
trimq=10            Quality threshold for qtrim. If both trimq and numeric qtrim are set, the last threshold wins.
minlength=45        (ml) Reads shorter than this after trimming will be discarded.  Pairs will be discarded only if both are shorter.
mlf=0.333           (minlengthfraction) Reads shorter than this fraction of original length after trimming will be discarded.
maq=5               Minimum average quality in the first artifact-filtering stage, checked after quality trimming.
                    Use maq=10,20 to check up to the first 20 remaining bases. The default base count of 0 uses the whole read.
minavgquality=      Set this threshold for adapter trimming, both artifact filters, and ribosomal k-mer filtering when enabled.
                    Accepts quality or quality,bases. In the first filter it overrides the maq threshold in either argument order.
                    A threshold alone keeps the current base count. Use maqb=N (minavgqualitybases=N) to set the count separately.
maxns=0             Maximum ambiguous bases per read in the first artifact filter (e.g., N, R, or Y).
                    By default, a pair is discarded if either mate exceeds the limit. Set maxns=-1 to disable this check.
forcetrimmod=5      (ftm) If positive, right-trim length to be equal to zero, modulo this number.
forcetrimleft=-1    (ftl) If positive, trim bases to the left of this position
                    (exclusive, 0-based).
forcetrimright=-1   (ftr) If positive, trim bases to the right of this position
                    (exclusive, 0-based).
forcetrimright2=-1  (ftr2) If positive, trim this many bases on the right end.

Mapping parameters (for vertebrate contaminants):
mapk=14             Kmer length for mapping stage (9-15; longer is faster).
removehuman=f       (human) Remove human reads via mapping.
keephuman=f         Keep reads that map to human (or cat, dog, mouse) rather than removing them.
removedog=f         (dog) Remove dog reads via mapping.
removecat=f         (cat) Remove cat reads via mapping.
removemouse=f       (mouse) Remove mouse reads via mapping.
aggressivehuman=f   Aggressively remove human reads (and cat/dog/mouse) using unmasked references.
aggressivemicrobe=f Aggressively microbial contaminant reads using unmasked references.
aggressive=f        Set both aggressivehuman and aggressivemicrobe at once.
mapref=             (maprefs) Remove contaminants by mapping to each supplied FASTA reference in a separate BBMap step.
                    Comma-separated and repeated values run in the order given. An empty mapref= clears earlier entries.

Bloom filter parameters (for vertebrate mapping):
bloom=t             Use a Bloom filter to accelerate mapping.
bloomminreads=4m   Disable Bloom filter if there are fewer than this many reads.
bloomk=29           Kmer length for Bloom filter
bloomhashes=1       Number of hashes for the Bloom filter.
bloomminhits=6      Minimum consecutive hits to consider a read as matching.
bloomserial=t       Use the serialized Bloom filter for greater loading speed.
                    This will use the default Bloom filter parameters.

Microbial contaminant removal parameters:
detectmicrobes=f    Detect common microbes, but don't remove them.  Use this OR removemicrobes, not both.
removemicrobes=f    (microbes) Remove common contaminant microbial reads via mapping, and place them in a separate file.
taxlist=            (tax) Remove these taxa from the database before filtering.  Typically, this would be the organism name or NCBI ID, or a comma-delimited list.  Organism names should have underscores instead of spaces, such as Escherichia_coli.
taxlevel=order      (level) Level to remove.  For example, 'phylum' would remove everything in the same phylum as entries in the taxlist.
taxtree=auto        (tree) Override location of the TaxTree file.
gitable=auto        Override location of the gitable file.
loadgitable=f       Controls whether gi numbers may be used for taxonomy.
microberef=         Path to fasta file of microbes.
microbebuild=1      Chooses which masking was used.  1 is most stringent and should be used for bacteria.  Eukaryotes should use 3.

Extended microbial contaminant parameters:
detectmicrobes2=f   (detectothermicrobes) Detect an extended set of microbes that are currently being screened.  This can be used in conjunction with removemicrobes.

Filtering parameters (for artificial and genomic contaminants):
skipfilter=f        Skip this phase.  Not recommended.
filterpolya=f       Remove reads containing poly-A sequence (for RNA-seq).
trimpolya=f         Trim runs of A or T from either end of a read.
filterpolyg=0       Remove reads that start with a G polymer at least this long (0 disables).
trimpolyg=6         Trim reads that start or end with a G polymer at least this long (0 disables).
trimpolygleft=6     Set the poly-G trimming threshold for the left end only (0 disables).
trimpolygright=6    Set the poly-G trimming threshold for the right end only (0 disables).
phix=t              Remove reads containing phiX kmers.
lambda=f            Remove reads containing Lambda phage kmers.
pjet=t              Remove reads containing PJET kmers.
sip=f               Remove SIP spikeins.
maskmiddle=t        (mm) Treat the middle base of a kmer as a wildcard, to increase sensitivity in the presence of errors.
maxbadkmers=0       (mbk) Reads with more than this many contaminant kmers will be discarded.
filterhdist=1       Hamming distance used for filtering.
filterqhdist=1      Query hamming distance used for filtering.
copyundefined=f     (cu) Match all possible bases for sequences containing degerate IUPAC symbols.
entropy=f           Remove low-complexity reads.  The threshold can be specified by e.g entropy=0.4; default is 0.42 if enabled.
entropyk=2          Kmer length to use for entropy calculation.
entropywindow=40    Window size to use for entropy calculation.

Spikein removal/quantification parameters:
mtst=f              Remove mtst.
kapa=t              Remove and quantify kapa.
spikeink=31         Kmer length for spikein removal.
spikeinhdist=0      Hamming distance for spikein removal.
spikeinref=         Additional references for spikein removal (comma-delimited list).

Ribosomal filtering parameters:
ribohdist=1         Hamming distance used for rRNA removal.
riboedist=0         Edit distance used for rRNA removal.
removeribo=f        (ribo) Remove ribosomal reads via kmer-matching, and place them in a separate file.

Organelle filtering parameters:
chloromap=f         Remove chloroplast reads by mapping to this organism's chloroplast.
mitomap=f           Remove mitochondrial reads by mapping to this organism's mitochondria.
ribomap=f           Remove ribosomal reads by mapping to this organism's ribosomes.
NOTE: organism TaxID should be specified in taxlist, and taxlevel should be set to genus or species.

FilterByTile parameters:
filterbytile=t      (fbt) Remove reads from low-quality parts of the flowcell. Without a tile dump, skip this step
                    if a previous stage reported fewer than 400,000 reads. An unknown count allows the step to run.
                    With dryrun=t, the enabled step is recorded in the command script regardless of read count.
                    Use filterbytile=f for reads whose headers lack flowcell tile coordinates.
tiledump=           Supply a precomputed full-lane tile dump to use when filtering, including for small inputs.

Recalibration parameters:
recalibrate=t       Recalibrate quality scores based on PhiX alignment.
phixsam=            Set this to the aligned PhiX data for the lane (required).
quantize=2          Quantize the quality scores to reduce file size, using this divisor.
                    2 reduces size by roughly 25%.  Disabled if recalibrate=f.
                    Quantization happens AFTER all the quality-related steps.

Polyfilter parameters:
polyfilter=GC       Remove reads with homopolymers of these subunits.
                    Set polyfilter=null to disable.

Clumpify parameters:
clumpify=f          Run clumpify; all deduplication flags require this.
ordered=f           Preserve read order in filtering and mapping stages that support it. Clumpify reorders reads
                    and enables ordered output for those downstream stages. Human-only and combined vertebrate mapping run unordered.
dedupe=f            Remove duplicate reads; all deduplication flags require this.
alldupes=f          With deduplication enabled, remove every copy in each duplicate set.
opticaldupes=f      Remove optical duplicates (Clumpify optical flag).
edgedupes=f         Remove tile-edge duplicates (Clumpify spany and adjacent flags).
dpasses=1           Number of passes. Values below 1 use the Clumpify default of one pass.
dsubs=2             Allow this many substitutions between duplicates.
ddist=40            Remove optical/edge duplicates within this distance.
lowcomplexity=f     Set to true for low-complexity libraries such as RNA-seq to improve estimation of memory requirements.
clumpifytmpdir=f    Use TMPDIR for clumpify temp files.
clumpifygroups=-1   If positive, force Clumpify to use this many groups.
*** For NextSeq, the recommended deduplication flags are: clumpify dedupe edgedupes
*** For NovaSeq, the recommended deduplication flags are: clumpify dedupe opticaldupes ddist=12000
*** For HiSeq, the recommended deduplication flags are: clumpify dedupe opticaldupes

Sketch parameters:
sketch=t            Run SendSketch on the first input (in1).
                    Filtering continues after a sketch lookup fails. If all
                    requested databases fail, the program exits nonzero after
                    writing the filter outputs and omits the completion marker.
silvalocal=t        Use the local flag for Silva (requires running RQCFilter on NERSC).
sketchreads=2000000 Maximum to sketch per database. For single-file FASTQ, counts individual reads for
                    single-end input or pairs for interleaved input. Specify the limit as a decimal integer.
sketchsamplerate=1  Samplerate for SendSketch.
sketchminprob=0.6   Minprob for SendSketch.
sketchdb=nt,refseq,silva  Servers to use for SendSketch.

Other processing parameters:
threads=auto        (t) Set number of threads to use; default is number of logical processors.
library=frag        Set to 'frag', 'clip', 'lfpe', or 'clrs'.
filterk=31          Kmer length for filtering stage.
rcomp=t             Look for reverse-complements of kmers in addition to forward kmers.
nexteralmp=f        Split into different files based on Nextera LMP junction sequence.  Only for Nextera LMP, not normal Nextera.
extendauto=t        Automatically extend reads for insert-size estimation when the estimated distinct
                    k-mer count is positive and below 40% of the calculated k-mer capacity.
extend=<t/f>        Override automatic selection. Use t to extend reads for non-overlapping pairs or f to disable
                    extension. A later extendauto=t restores automatic selection.
pigz=t              Use pigz for compression.
unpigz=t            Use pigz for decompression.
khist=f             Set to true to generate a kmer-frequency histogram of the output data.
merge=t             Estimate insert sizes with the BBMerge loose preset and write the histogram to ihist.

Header-specific parameters:  (NOTE - Be sure to disable these if the reads have improper headers, like SRA data.)
chastityfilter=t    Remove reads failing chastity filter.
barcodefilter=f     (badbarcodes) Check the first read header in the first artifact filter. With t, discard
                    the read or pair for an invalid barcode. With crash or fail, stop on an invalid barcode.
barcodes=           (barcode) Comma-separated allowed barcodes or files of barcodes. A nonempty set
                    enables filtering even with barcodefilter=f. Without a set, f leaves filtering off.
failnobarcode=f     When barcode filtering is active, set to t to treat a missing barcode as invalid.

Proxy Parameters:
proxyhost=<addr>  HTTPS proxy hostname for environments requiring a proxy
                to reach external servers.  Sets -Dhttps.proxyHost for Java.
proxyport=<num>   HTTPS proxy port number.  Sets -Dhttps.proxyPort for Java.

Java Parameters:
-Xmx                This will set Java's memory usage, overriding autodetection.
                    -Xmx20g will specify 20 gigs of RAM, and -Xmx200m will specify 200 megs.
                    The max is typically 85% of physical memory.
-eoom               This flag will cause the process to exit if an
                    out-of-memory exception occurs.  Requires Java 8u92+.
-da                 Disable assertions.

*****   All additional parameters supported by BBDuk may also be used, and will be passed directly to BBDuk   *****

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
	JNI="-Djava.library.path=$DIR/jni/"
	JNI=""
}

setEnv(){
	. "$DIR/javasetup.sh"
	. "$DIR/memdetect.sh"

	parseJavaArgs "--xmx=42g" "--xms=42g" "--percent=84" "--mode=auto" "$@"
	setEnvironment

	export TZ="America/Los_Angeles"
}

launch() {
	if [[ $SHIFTER_RUNTIME == 1 ]]; then
		#Ignore NERSC_HOST
		shifter=1
	fi
	CMD="java --enable-native-access=ALL-UNNAMED $EA $EOOM $SIMD $PROXY $XMX $XMS -cp $CP jgi.RQCFilter3 $@"
	echo "$CMD" >&2
	java --enable-native-access=ALL-UNNAMED $EA $EOOM $SIMD $PROXY $XMX $XMS -cp "$CP" jgi.RQCFilter3 "$@"
}

resolveSymlinks
setEnv "$@"
launch "$@"
