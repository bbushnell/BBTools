package bin;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.io.UncheckedIOException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.Map.Entry;
import java.util.function.Consumer;

import bloom.BloomFilter;
import bloom.KmerCountAbstract;
import dna.Data;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import fileIO.TextFile;
import map.IntHashMap2;
import map.IntLongHashMap;
import map.ObjectDoubleMap;
import map.ObjectIntMap;
import map.ObjectSet;
import ml.CellNet;
import ml.CellNetParser;
import parse.LineParser1;
import parse.LineParser2;
import parse.LineParser4;
import parse.LineParserS1;
import parse.LineParserS4;
import parse.Parse;
import shared.KillSwitch;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.FastaReadInputStream;
import stream.Read;
import stream.SamLine;
import stream.Streamer;
import stream.StreamerFactory;
import structures.ByteBuilder;
import structures.FloatList;
import structures.ListNum;
import ukmer.Kmer;

/**
 * Loads and processes assembly contigs and alignment data for binning analysis.
 * Handles multiple data sources including FASTA assemblies, SAM/BAM alignments,
 * coverage files, and coverage statistics. Calculates depth profiles across samples
 * and builds contig graphs for downstream binning.
 *
 * @author Brian Bushnell
 */
public class DataLoader extends BinObject {
	//REVIEW (Eru 2026-06-19): I/O orchestration for binning (contigs + depth from cov/covstats/sam/header/bloom).
	//NN feature COMPUTATION lives in SpectraCounter/Oracle, not here; loading correct depth is a normal correctness
	//concern (not NN-frozen). Finding: #001 covstats loop bound (658). Dead: loadCovFileOld (1263).
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Constructs DataLoader with specified output stream.
	 * @param outstream_ Output stream for logging and status messages */
	DataLoader(PrintStream outstream_){outstream=outstream_;}
	
	/**
	 * Parses command-line arguments and configuration options.
	 * Handles numerous parameters including file paths, thresholds, network settings,
	 * and coverage calculation options.
	 *
	 * @param arg Full argument string
	 * @param a Parameter name (key)
	 * @param b Parameter value
	 * @return true if argument was recognized and parsed, false otherwise
	 */
	boolean parse(String arg, String a, String b) {
	
		if(a.equals("tree")){
			if(b==null || b.equalsIgnoreCase("t") || b.equalsIgnoreCase("true")) {
				treePath="auto";
			}else if(b.equalsIgnoreCase("f") || b.equalsIgnoreCase("false")) {
				treePath=null;
			}else {
				treePath=b;
			}
		}else if(a.equals("maxdepths") || a.equals("maxdepthcount") || a.equals("samples")){
			MAX_DEPTH_COUNT=Parse.parseIntKMG(b);
		}else if(a.equals("maxedgestoprint")){
			MAX_EDGES_TO_PRINT=Parse.parseIntKMG(b);
		}else if(a.equals("maxreads")){
			maxReads=Parse.parseKMG(b);
		}else if(a.equals("mincontig") || a.equals("minsizetoload")){
			minContigToLoad=Parse.parseIntKMG(b);
		}else if(a.equals("mapq") || a.equals("minmapq")){
			minMapq=Integer.parseInt(b);
		}else if(a.equals("maxsubs")){
			maxSubs=Integer.parseInt(b);
		}else if(a.equalsIgnoreCase("tipLimit")){
			tipLimit=Integer.parseInt(b);
		}else if(a.equals("minid")){
			minID=Float.parseFloat(b);
			if(minID>1) {minID/=100;}
			assert(minID>=0 && minID<=1) : minID;
		}else if(a.equals("minmateid")){
			minMateID=Float.parseFloat(b);
			if(minMateID>1) {minMateID/=100;}
			assert(minMateID>=0 && minMateID<=1) : minMateID;
		}else if(a.equals("minentropy")){
			minEntropy=Float.parseFloat(b);
			assert(minEntropy>=0 && minEntropy<=1);
		}else if(a.equals("minalignedbases")){
			minAlignedBases=Integer.parseInt(b);
		}
		
		else if(a.equalsIgnoreCase("depthBoost")){
			depthBoost=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("depthRatioMethod") || a.equalsIgnoreCase("drMethod")){
			depthRatioMethod=Integer.parseInt(b);
		}

		else if(a.equalsIgnoreCase("autocondense")){
			//autocondense=t/f/auto/N: t or auto -> estimate the target; N -> condense to N.
			//Condenses correlated samples into logical samples at load time; see SampleCondenser.
			if(b==null || b.equalsIgnoreCase("auto")){autoCondense=true; condenseTarget=-1;}
			else if(Tools.startsWithLetter(b)){autoCondense=Parse.parseBoolean(b);}
			else{autoCondense=true; condenseTarget=Integer.parseInt(b);}
		}else if(a.equalsIgnoreCase("condensetarget")){
			condenseTarget=(b==null || b.equalsIgnoreCase("auto") ? -1 : Integer.parseInt(b));
		}else if(a.equalsIgnoreCase("condensegapratio") || a.equalsIgnoreCase("gapratio")){
			condenseGapRatio=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("condensealwaysmerge") || a.equalsIgnoreCase("alwaysmerge")){
			condenseAlwaysMergeR=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("condensenevermerge") || a.equalsIgnoreCase("nevermerge")){
			condenseNeverMergeR=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("sampleestimator")){
			//legacy (default): distinct-log-bin count; cluster: SampleCondenser correlation
			//clustering (exact on 32/32 ground-truth grids where legacy misread jittered
			//near-duplicates, qbwb_bench 2026-09-09).  Feeds setSamples cutoffs and NN
			//features 19-21, hence flag-gated.
			sampleEstimatorCluster=(b!=null &&
				(b.equalsIgnoreCase("cluster") || b.equalsIgnoreCase("clusters")));
		}
		
		else if(a.equalsIgnoreCase("flat") || a.equalsIgnoreCase("flatMode")){
			flatMode=Parse.parseBoolean(b);
		}
		
		else if(a.equalsIgnoreCase("addEuclidian")){
			addEuclidian=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("addHellinger") || a.equalsIgnoreCase("addHell") || a.equals("addhel")){
			addHellinger=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("addHellinger3") || a.equalsIgnoreCase("addHell3") || a.equals("addhel3")){
			addHellinger3=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("addHellinger5") || a.equalsIgnoreCase("addHell5") || a.equals("addhel5")){
			addHellinger5=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("addAbsDif")){
			addAbsDif=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("addJsDiv") || a.equalsIgnoreCase("addJSD")){
			addJsDiv=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("vectorSmallNumberMult") || a.equalsIgnoreCase("netSmallNumberMult")){
			vectorSmallNumberMult=Float.parseFloat(b);
		}else if(a.equalsIgnoreCase("vectorSmallNumberRoot") || a.equalsIgnoreCase("netSmallNumberRoot")){
			vectorSmallNumberRoot=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("addEntropy")){
			addEntropy=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("addStrandedness")){
			addStrandedness=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("addGCComp")){
			addGCComp=Parse.parseBoolean(b);
		}
		
		else if(a.equals("bloomk") || a.equals("kbloom")){
			bloomkbig=Integer.parseInt(b);
			bloomkbig=Kmer.getKbig(bloomkbig);
		}else if(a.equals("bits") || a.equals("cbits")){
			cbits=Integer.parseInt(b);
		}else if(a.equals("ignoremissingcontigs")){
			ignoreMissingContigs=Parse.parseBoolean(b);
		}else if(a.equals("hashes")){
			hashes=Integer.parseInt(b);
		}
		
		else if(a.equals("makegraph") || a.equals("makepairgraph")
				 || a.equals("pairmap") || a.equals("makepairmap")){
			makePairGraph=Parse.parseBoolean(b);
		}
		
		else if(a.equalsIgnoreCase("streamContigs")){
			streamContigs=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("weights") || a.equalsIgnoreCase("weighted")){
			if(Tools.isNumeric(b)) {
				Oracle.printWeightInVector=Integer.parseInt(b);
			}else {
				Oracle.printWeightInVector=Parse.parseBoolean(b) ? 1 : 0;
			}
		}
		
		else if(a.equals("network") || a.equals("netfile") || a.equals("net") || a.equals("nn")){
			if(b==null || b.equalsIgnoreCase("f") || b.equalsIgnoreCase("false")) {b=null;}
			else if(b.equalsIgnoreCase("t") || b.equalsIgnoreCase("true")) {b="auto";}
			netFileSmall=netFileMid=netFileLarge=b;
		}else if(a.equals("netsmall") || a.equals("smallnet") || a.equals("nnsmall") || a.equals("smallnn")){
			if(b==null || b.equalsIgnoreCase("f") || b.equalsIgnoreCase("false")) {b=null;}
			else if(b.equalsIgnoreCase("t") || b.equalsIgnoreCase("true")) {b="auto";}
			netFileSmall=b;
		}else if(a.equals("netmid") || a.equals("midnet") || a.equals("nnmid") || a.equals("midnn")){
			if(b==null || b.equalsIgnoreCase("f") || b.equalsIgnoreCase("false")) {b=null;}
			else if(b.equalsIgnoreCase("t") || b.equalsIgnoreCase("true")) {b="auto";}
			netFileMid=b;
		}else if(a.equals("netlarge") || a.equals("largenet") || a.equals("nnlarge") || a.equals("largenn")){
			if(b==null || b.equalsIgnoreCase("f") || b.equalsIgnoreCase("false")) {b=null;}
			else if(b.equalsIgnoreCase("t") || b.equalsIgnoreCase("true")) {b="auto";}
			netFileLarge=b;
		}
		
		else if(a.equals("samloaderthreads")){
			SamLoader3.MAX_SAM_LOADER_THREADS_PER_FILE=Tools.max(1, Float.parseFloat(b));
		}else if(a.equals("samserial") || a.equals("loadsamserial")){
			loadSamSerial=Parse.parseBoolean(b);
		}else if(a.equals("samparallel") || a.equals("loadsamparallel")){
			loadSamSerial=!Parse.parseBoolean(b);
		}else if(a.equals("counttrimers") || a.equals("trimers")){
			countTrimers=Parse.parseBoolean(b);
		}else if(a.equals("pentamers")){
			countPentamers=Parse.parseBoolean(b);
		}else if(a.equals("minpentamersize")){
			minPentamerSizeCount=minPentamerSizeCompare=Parse.parseIntKMG(b);
		}else if(a.equals("minpentamersizecount")){
			minPentamerSizeCount=Parse.parseIntKMG(b);
		}else if(a.equals("minpentamersizecompare")){
			minPentamerSizeCompare=Parse.parseIntKMG(b);
		}
		
		else if(a.equals("ref") || a.equals("contigs") || a.equals("scaffolds") || a.equals("in")){
			ref=b;
		}else if(a.equals("readsin") || a.equals("reads1") || a.equals("read1") || a.equals("reads") || a.equals("sam") || a.equals("bam")){
			readFiles.clear();
			Tools.getFileOrFiles(b, readFiles, false, true, true, false);
		}else if(a.equals("covstats")){
			covstats.clear();
			Tools.getFileOrFiles(b, covstats, true, true, true, true);
		}else if(a.equals("cov") || a.equals("covin")){
			covIn=b;
		}else if(new File(arg).isFile()) {
			CoverageTable table=coverageTableType(arg);
			if(table==CoverageTable.STATS) {
				outstream.println("Adding covstats file "+ReadWrite.stripPath(arg));
				covstats.add(arg);
			}else if(table==CoverageTable.PROFILE) {
				outstream.println("Adding cov file "+ReadWrite.stripPath(arg));
				covIn=arg;
			}else {
				FileFormat ff=FileFormat.testInput(arg, FileFormat.SAM, null, false, false);
				if(ff.samOrBam() || ff.fastq()) {
					System.err.println("Adding reads file "+ff.simpleName());
					readFiles.add(arg);
				}else if(ff.fasta()) {
					System.err.println("Adding ref file "+ff.simpleName());
					ref=arg;
				}else if(ff.bbnet()){
					System.err.println("Adding network file "+ff.simpleName());
					netFileSmall=netFileMid=netFileLarge=arg;
				}else {
					return false;
				}
			}
		}
		
		else {return false;}
		
		return true;
	}
	
	/**
	 * Determines if a file path appears to be a coverage file.
	 * Checks file extension and filename patterns for coverage indicators.
	 * @param s File path to examine
	 * @return true if file appears to be a coverage file
	 */
	static boolean looksLikeCovFile(String s) {
		return coverageTableType(s)==CoverageTable.PROFILE;
	}

	private enum CoverageTable {PROFILE, STATS, OTHER}

	/** Recognizes BBMap stats and QuickBin profiles before falling back to a coverage filename. */
	private static CoverageTable coverageTableType(String s) {
		if(s==null || FileFormat.isSequence(s)){return CoverageTable.OTHER;}
		String ext=ReadWrite.rawExtension(s);
		if(!"txt".equals(ext) && !"tsv".equals(ext) && !"cov".equals(ext)){return CoverageTable.OTHER;}
		if(new File(s).isFile()){
			String[] lines=TextFile.toStringLines(s, 2);
			if(lines.length>0){
				String header=lines[0];
				if(header.equals("#ID\tAvg_fold") || header.startsWith("#ID\tAvg_fold\t")){return CoverageTable.STATS;}
				if(lines.length>1 && header.startsWith("#Contigs")){return CoverageTable.PROFILE;}
			}
		}
		return ReadWrite.stripPath(s).contains("cov") ? CoverageTable.PROFILE : CoverageTable.OTHER;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------          Validation          ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Adjust file-related static fields as needed for this program */
	private static void checkStatics(){
		//Adjust the number of threads for input file reading
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
			ByteFile.FORCE_MODE_BF2=true;
		}
		
		assert(FastaReadInputStream.settingsOK());
	}
	
	/** Checks for a source of contigs. CovMaker can also use a profile or alignment header. */
	void checkInput(boolean requireAssembly) {
		if(ref==null){
			if(requireAssembly){throw new IllegalArgumentException("An assembly FASTA is required (in=<assembly.fa>).");}
			if(covIn==null && readFiles.isEmpty()){
				throw new IllegalArgumentException("Supply an assembly (ref=<assembly.fa>), a QuickBin coverage profile, "+
						"or a SAM/BAM file with a reference header.");
			}
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Wrapper           ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Main data loading workflow that orchestrates all loading operations.
	 * Loads contigs, validates edges, sketches contigs if requested, loads networks,
	 * and sets up depth calculations.
	 * @return List of loaded contigs with calculated depth profiles
	 */
	ArrayList<Contig> loadData() {
		ArrayList<Contig> contigs=loadContigs(ref);

		//		sizeMap=sc.sizeMap;
//		phaseTimer.stopAndPrint();

		if(validation && makePairGraph) {
			validateEdges(contigs);
		}

		if(sketchContigs) {
			System.err.println("Sketching contigs. ");
			sketcher.sketch(contigs, true);
		}

		//Reset read validation
		Read.VALIDATE_IN_CONSTRUCTOR=true;//should be adjusted for many threads
		numDepths=(contigs.isEmpty()) ? 0 : contigs.get(0).numDepths();
		assert(numDepths>0 || flatMode) : "At least one depth is required.";

		net0small=loadNetwork(netFileSmall, "all", Binner.netCutoff_small, numDepths);
		net0mid=loadNetwork(netFileMid, "all", Binner.netCutoff_mid, numDepths);
		net0large=loadNetwork(netFileLarge, "all", Binner.netCutoff_large, numDepths);
		
		if(net0small==null && net0mid==null && net0large==null && !collectFeatureVectors) {
			Binner.cutoffMultA=Binner.cutoffMultB=Binner.cutoffMultC=Binner.cutoffMultD=1;
		}

		allContigs=contigs;
		return contigs;
	}

	/**
	 * Removes invalid edges from contig pair map that reference non-existent contigs.
	 * Cleans up edge data after contig filtering operations.
	 *
	 * @param c Contig whose edges need fixing
	 * @param numContigs Total number of valid contigs
	 * @return Number of edges removed
	 */
	int fixEdges(final Contig c, final int numContigs) {
		if(c.pairMap==null) {return 0;}
		int removed=0, seen=0;
		assert(c.pairMap!=null);
		ArrayList<KeyValue> list=KeyValue.toList(c.pairMap);
		if(list!=null) {
			for(KeyValue kv : list) {
				assert(kv!=null);
				seen++;
				if(kv.key>=numContigs) {
					c.pairMap.remove(kv.key);
					removed++;
				}
			}
		}
		if(removed>=seen) {c.pairMap=null;}
		return removed;
	}

	/**
	 * Loads contigs from FASTA file and calculates depth profiles.
	 * Handles both single-threaded and multi-threaded loading modes.
	 * Calculates depth from coverage files, SAM alignments, or headers.
	 *
	 * @param fname Path to FASTA assembly file
	 * @return List of loaded contigs with depth information
	 */
	public ArrayList<Contig> loadContigs(String fname){
		
		final boolean vic=Read.VALIDATE_IN_CONSTRUCTOR;
		Read.VALIDATE_IN_CONSTRUCTOR=Shared.threads()<4;
		final boolean parseCov=(covIn==null && readFiles.isEmpty() && covstats.isEmpty() && !flatMode);
		final ArrayList<Contig> contigs;
		try{
			contigs=loadAndProcessContigs(fname, parseCov);
		}finally{
			Read.VALIDATE_IN_CONSTRUCTOR=vic;
		}
		if(errorState){throw new IllegalStateException("Error loading assembly "+fname);}

		//Everything downstream indexes contigs.get(0), so an empty list dies with a bare
		//IndexOutOfBoundsException.  Reachable whenever a filter removes every contig.
		if(contigs.isEmpty()) {
			KillSwitch.kill("No contigs were retained from "+fname+
					"\nAll contigs were discarded as too short (mincontig="+minContigToLoad+
					") or as junk with too few defined bases (maxnrate="+SpectraCounter.maxNRate+").");
		}

		loadDepth(contigs, parseCov, true);

		return contigs;
	}
	
	public ArrayList<Contig> loadContigsFromSam(String fname){
		ArrayList<Contig> contigs=new ArrayList<Contig>();
		ArrayList<byte[]> header=StreamerFactory.loadSharedHeader(fname);
		LineParser4 lp=new LineParser4("\t:\t:\t");//Last tab is for extra fields, may not be needed
		for(byte[] line : header) {
			if(Tools.startsWith(line, "@SQ")) {
				lp.set(line);
				assert(lp.terms()>=5) : "'"+new String(line)+"'";
				assert(lp.termEquals("SN", 1));
				assert(lp.termEquals("LN", 3));
				final int len=lp.parseInt(4);
				if(len>=minContigToLoad) {
					Contig c=new Contig(lp.parseString(2), len, contigs.size());
					contigs.add(c);
				}
			}
		}
		return contigs;
	}
	
	public ArrayList<Contig> loadDepth(ArrayList<Contig> contigs, boolean parseCov, boolean assertValid){
		
		final boolean vic=Read.VALIDATE_IN_CONSTRUCTOR;
		Read.VALIDATE_IN_CONSTRUCTOR=Shared.threads()<4;

		final boolean loadContigs=(contigs==null);
		if(parseCov) {
			depthCalculated=true;
			numDepths=1;
		}else {
			contigs=calculateDepth(contigs);
			if(covIn!=null && contigs.isEmpty()){
				//The profile header supplies the sample count even when length filtering removes every row.
				Read.VALIDATE_IN_CONSTRUCTOR=vic;
				return contigs;
			}
			numDepths=contigs.isEmpty() ? 0 : contigs.get(0).numDepths();
		}
		double entropy=calcDepthSum(contigs);
		System.err.println("Depth Entropy:      \t"+entropy);
		System.err.println("Samples Equivalent: \t"+samplesEquivalent);
		System.err.println("Samples:            \t"+numDepths);

		//In-pipeline sample condensation (autocondense flag, default off): correlated
		//samples inflate coverage evidence (near-duplicate libraries count one signal
		//N times), which loosens setSamples cutoffs and violates the independence
		//assumption of per-sample statistics.  Runs AFTER calcDepthSum (needs
		//invSampleDepthSum) and re-runs it on the condensed columns, so normDepth,
		//covariance, setSamples, and the NN sample-count features all see the
		//corrected structure.  Measured on the correlation-trap benchmark
		//(qbwb_bench 2026-09-09): trap arm 873.02 -> 888.34 Total via condense-to-2.
		if(autoCondense && numDepths>1){
			SampleCondenser sc=new SampleCondenser(this, System.err);
			if(condenseGapRatio>0){sc.gapRatio=condenseGapRatio;}
			if(condenseAlwaysMergeR>0){sc.alwaysMergeR=condenseAlwaysMergeR;}
			if(condenseNeverMergeR>0){sc.neverMergeR=condenseNeverMergeR;}
			final int target=(condenseTarget>0 ? Tools.min(condenseTarget, numDepths) :
				sc.chooseTarget(contigs));
			if(target<numDepths){
				sc.condense(contigs, target);//Re-runs calcDepthSum and prints condensed stats
			}else{
				System.err.println("Autocondense: samples look independent ("+target+" of "+
					numDepths+"); nothing condensed.");
			}
		}

		//Optional replacement for the distinct-log-bin samplesEquivalent (sampleestimator=cluster):
		//correlation-cluster count, clamped like the legacy formula.  Runs on the live
		//(post-condense) columns; after condensation the two estimators usually agree.
		if(sampleEstimatorCluster && numDepths>1){
			SampleCondenser sc=new SampleCondenser(this, System.err);
			final int est=Tools.mid(2, sc.chooseTarget(contigs), numDepths);
			if(est!=samplesEquivalent){
				System.err.println("Cluster sample estimator: samplesEquivalent "+
					samplesEquivalent+" -> "+est);
				samplesEquivalent=est;
			}
		}

		//covlr support: calibrate the co-absence terms on the LIVE columns (post-condense),
		//and warn when the gate is asked to run on columns that look correlated - its
		//per-sample sum assumes independence, and correlated columns over-count evidence
		//(Brian's ruling 2026-09-09: warn+document rather than per-sample weights).
		//depthoracle=lr/fused also consume the LR, so they calibrate too.
		if(collectDepthVectors || Binner.useCovLRGate || Binner.useCovLRHeuristic ||
				Binner.depthOracleMode!=Binner.DEPTH_LEGACY){
			CovLR.calibrate(contigs, numDepths);
			if(!autoCondense && numDepths>1){
				SampleCondenser sc=new SampleCondenser(this, System.err);
				final int est=sc.chooseTarget(contigs);
				if(est<numDepths){
					System.err.println("WARNING: Samples appear correlated ("+est+" logical of "+
						numDepths+" nominal); covlr statistics assume independent samples."+
						"  Consider autocondense=t.");
				}
			}
		}

		if(streamContigs && contigs.get(0).numDepths()>1) {//Normally handled by SpectraCounter
			for(Contig c : contigs) {
				synchronized(c) {
					float[] f=c.normDepth();
					assert(f!=null);
					assert(f.length==c.numDepths()) : f.length+", "+c.numDepths();
				}
			}
		}
		assert(depthCalculated);
		assert(loadContigs || !assertValid || isValid(contigs, false)) : parseCov;

		long removedEdges=0;
		phaseTimer.start();
		for(Contig c : contigs) {
			removedEdges+=fixEdges(c, contigs.size());
		}
		if(removedEdges>0) {
			phaseTimer.stop("Removed "+removedEdges+" edges: \t");
		}
		
		Read.VALIDATE_IN_CONSTRUCTOR=vic;
		
		return contigs;
	}
	
	ArrayList<Contig> loadContigSubsetFromCov(String fasta, String cov, int minSize){
		ObjectIntMap<String> fastaMap=loadMapFromFasta(fasta, minSize);
		ArrayList<Contig> rawContigs=loadCovFile(cov, null, Integer.MAX_VALUE);
		System.err.println("Using a "+fastaMap.size()+" contig subset of "+rawContigs.size()+" total.");

		int maxOldID=0;
		for(Contig c : rawContigs){maxOldID=Math.max(maxOldID, c.id());}
		int[] oldToNew=new int[maxOldID+1];
		Arrays.fill(oldToNew, -1);

		Contig[] finalContigsArray=new Contig[fastaMap.size()];
		int matched=0;

		for(Contig c : rawContigs){
			String name=c.shortName;
			int newID=fastaMap.get(name);
			if(newID>=0){
				oldToNew[c.id()]=newID;
				c.setID(newID);
				finalContigsArray[newID]=c;
				matched++;
			}
		}
		assert(matched==fastaMap.size()) : "Mismatch: "+matched+" vs "+fastaMap.size();

		for(Contig c : finalContigsArray){
			if(c!=null && c.pairMap!=null && !c.pairMap.isEmpty()){
				IntHashMap2 oldPairs=c.pairMap;
				IntHashMap2 newPairs=new IntHashMap2((int)(oldPairs.size()*1.5f));
				int[] keys=oldPairs.keys();
				int[] values=oldPairs.values();

				for(int i=0; i<keys.length; i++){
					int oldDest=keys[i];
					if(oldDest<0){continue;}

					if(oldDest<oldToNew.length){
						int newDest=oldToNew[oldDest];
						if(newDest!=-1){
							newPairs.put(newDest, values[i]); 
						}
					}
				}
				c.pairMap=newPairs;
			}
		}

		ArrayList<Contig> result=new ArrayList<Contig>(finalContigsArray.length);
		for(Contig c : finalContigsArray){result.add(c);}
		System.err.println("Resulting subset size: "+result.size());
		if(result.isEmpty()){return result;}
		Collections.sort(result); //Ensures they are in length-descending order, tiebroken by fasta order.

		numDepths=result.get(0).numDepths();
		double entropy=calcDepthSum(result);
		System.err.println("Depth Entropy:      \t"+entropy);
		System.err.println("Samples Equivalent: \t"+samplesEquivalent);
		System.err.println("Samples:            \t"+numDepths);
		
		return result;
	}
	
	static ObjectIntMap<String> loadMapFromFasta(String fname, int minSize){
		ObjectIntMap<String> map=new ObjectIntMap<String>(String.class);
		readFasta(fname, minSize, r -> {
			int old=map.put(Tools.trimToWhitespace(r.id), map.size());
			assert(old<0) : "Duplicate contig "+r.id+", rid="+r.numericID+", msize="+map.size()+", old="+old;
		});
		return map;
	}
	
	static ObjectSet<String> loadSetFromFasta(String fname, int minSize){
		ObjectSet<String> set=new ObjectSet<String>(String.class);
		readFasta(fname, minSize, r -> {
			boolean added=set.add(Tools.trimToWhitespace(r.id));
			assert(added) : "Duplicate contig "+r.id;
		});
		return set;
	}
	
	static ArrayList<Contig> loadContigsFromFasta(String fname, int minSize, boolean keepSequence){
		ArrayList<Contig> contigs=new ArrayList<Contig>();
		readFasta(fname, minSize, r -> contigs.add(keepSequence ? new Contig(r.id, r.bases, contigs.size()) :
				new Contig(r.id, r.length(), contigs.size())));
		return contigs;
	}

	/** Streams qualifying records and checks the reader before returning any reference data to the caller. */
	private static void readFasta(String fname, int minSize, Consumer<Read> consumer){
		FileFormat ff=FileFormat.testInput(fname, FileFormat.FA, null, false, true, false);
		Streamer st=StreamerFactory.makeStreamer(ff, null, true, -1);
		try{
			st.start();
			for(ListNum<Read> ln=st.nextList(); ln!=null; ln=st.nextList()){
				for(Read r : ln){
					if(r.length()>=minSize){consumer.accept(r);}
				}
			}
		}catch(RuntimeException | Error failure){
			try{st.close();}catch(RuntimeException | Error closing){
				if(closing!=failure){failure.addSuppressed(closing);}
			}
			throw failure;
		}
		st.close();
		if(st.errorState()){throw new IllegalStateException("Error reading reference FASTA "+fname);}
	}
	
	/**
	 * Loads and processes contigs using either single-threaded or multi-threaded mode.
	 * @param fname Path to assembly file
	 * @param parseCov Whether to parse coverage from contig headers
	 * @return List of processed contigs
	 */
	public ArrayList<Contig> loadAndProcessContigs(String fname, boolean parseCov) {
		return streamContigs ? loadAndProcessContigsMT(fname, parseCov) : 
			loadAndProcessContigsST(fname, parseCov);
	}
	
	/**
	 * Multi-threaded contig loading with concurrent stream processing.
	 * Uses SpectraCounter for parallel kmer frequency analysis and depth calculation.
	 *
	 * @param fname Path to assembly file
	 * @param parseCov Whether to parse coverage from headers
	 * @return List of loaded contigs sorted by size
	 */
	public ArrayList<Contig> loadAndProcessContigsMT(String fname, boolean parseCov) {
		final ArrayList<Contig> contigs=new ArrayList<Contig>();
		boolean parseTID=validation;
		sizeMap=new IntLongHashMap(1023);

		FileFormat ff=FileFormat.testInput(fname, FileFormat.FASTA, null, true, true);
		Streamer cris=StreamerFactory.getReadInputStream(maxReads, true, ff, null, 1);
		SpectraCounter sc=new SpectraCounter(outstream, parseCov, parseTID, sizeMap);
		cris.start();
		try{
			if(verbose){outstream.println("Started cris");}
			outstream.print("Loading contigs:\t");
			phaseTimer.start();
			sc.makeSpectra(contigs, cris, minContigToLoad);
		}finally{errorState|=ReadWrite.closeStream(cris);}
		errorState|=sc.errorState;
		contigsLoaded+=sc.contigsLoaded;
		basesLoaded+=sc.basesLoaded;
		contigsRetained+=sc.contigsRetained;
		basesRetained+=sc.basesRetained;
		phaseTimer.stopAndPrint();
		Collections.sort(contigs);//Size descending, then input order for equal lengths.
		for(int i=0; i<contigs.size(); i++) {contigs.get(i).setID(i);}
		return contigs;
	}
	
	/**
	 * Single-threaded contig loading and processing.
	 * Loads contigs sequentially then calculates spectra using SpectraCounter.
	 *
	 * @param fname Path to assembly file
	 * @param parseCov Whether to parse coverage from headers
	 * @return List of processed contigs
	 */
	public ArrayList<Contig> loadAndProcessContigsST(String fname, boolean parseCov) {
		final ArrayList<Contig> contigs=loadContigsST(fname, minContigToLoad);
		boolean parseTID=false;
		outstream.print("Calculating kmer frequency spectra: \t");
		SpectraCounter sc=new SpectraCounter(outstream, parseCov, parseTID, sizeMap);
		sc.makeSpectra(contigs, null, minContigToLoad);
		errorState|=sc.errorState;
		//loadContigsST counted length-qualified records before their spectra were checked.
		contigsRetained-=sc.contigsDiscarded;
		basesRetained-=sc.basesDiscarded;
		//loadContigsST assigned IDs, but makeSpectra may have evicted junk contigs, so renumber.
		//IDs must stay dense and equal to the list position; cov files index contigs by ID.
		for(int i=0; i<contigs.size(); i++) {contigs.get(i).setID(i);}
		phaseTimer.stopAndPrint();
		return contigs;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Data Loading         ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Loads neural network model for binning classification.
	 * Handles auto-detection of appropriate network files based on sample count.
	 *
	 * @param fname Network file path or "auto" for automatic selection
	 * @param size Network size category ("small", "mid", or "large")
	 * @param cutoff Classification cutoff threshold
	 * @param samples Number of samples for network dimensionality
	 * @return Loaded neural network or null if unavailable
	 */
	CellNet loadNetwork(String fname, String size, float cutoff, int samples) {
		if(fname==null) {return null;}
		String d=(samples<2 ? "1" : "N");
		if(fname.equals("auto")) {
			//E.G. "?quickbin1D_small.bbnet" or "?quickbinND_small.bbnet"
			fname=Data.findPath("?quickbin"+d+"D_"+size+".bbnet", false);
		}
		CellNet net0=CellNetParser.load(fname);
		if(cutoff!=-9999) {net0.cutoff=cutoff;}
		return net0;
	}
	
	/**
	 * Calculates depth profiles for all contigs from various data sources.
	 * Supports coverage files, coverage statistics, SAM/BAM alignments,
	 * contig headers, and Bloom filters.
	 *
	 * @param contigs List of contigs to calculate depth for
	 * @return New or modified contigs list
	 */
	ArrayList<Contig> calculateDepth(ArrayList<Contig> contigs) {
		final boolean sam=(!readFiles.isEmpty() && FileFormat.isSamOrBamFile(readFiles.get(0)));

		if(covIn!=null) {
			contigs=loadCovFile(covIn, contigs, MAX_DEPTH_COUNT);
		}else if(covstats.size()>0) {
			HashMap<String, Contig> contigMap=toMap(contigs, false);
			for(int i=0; i<covstats.size(); i++) {
				calcDepthFromCovStats(covstats.get(i), i, contigMap, contigs);
			}
		}else if(sam) {
			Timer t=new Timer(outstream);
			HashMap<String, Contig> contigMap=toMap(contigs, false);
			long readsUsed=0;
			if(loadSamSerial) {
				for(int i=0; i<readFiles.size(); i++) {
					FileFormat ff=FileFormat.testInput(readFiles.get(i), FileFormat.SAM, null, true, false);
					calcDepthFromSam(ff, i, contigMap);
				}
			}else {
				if(makePairGraph) {graph=new IntHashMap2[contigMap.size()];}

				SamLine.PARSE_0=false;
				SamLine.PARSE_7=false;
				SamLine.PARSE_8=false;
				SamLine.PARSE_10=false;
				SamLine.PARSE_OPTIONAL_MATEQ_ONLY=true;
//				public static boolean PARSE_OPTIONAL=true;
//				public static boolean PARSE_OPTIONAL_MD_ONLY=false;
				//QuickBin needs coverage, not identity: permit ambiguous M-only cigars (e.g. minimap2) instead of
				//crashing in calcIdentity()/countSubs(). M reads are processed (counted as match) rather than dropped.
				SamLine.M_CIGARS_OK=true;

				SamLoader3 samLoader=new SamLoader3(outstream);
				samLoader.minMapq=minMapq;
				samLoader.minMateq=minMapq;

				samLoader.minID=minID;
				samLoader.minMateID=minMateID;
				samLoader.maxSubs=maxSubs;
				samLoader.tipLimit=tipLimit;
				samLoader.minEntropy=minEntropy;
				samLoader.minAlignedBases=minAlignedBases;
				
				samLoader.load(readFiles, contigMap, contigs, graph);
				readsUsed=samLoader.readsUsed;
				if(makePairGraph) {
					synchronized(graph) {
						for(int i=0; i<contigs.size(); i++) {
							Contig c=contigs.get(i);
							IntHashMap2 pairMap=graph[i];
							if(pairMap!=null) {
								synchronized(c) {
									synchronized(pairMap) {c.pairMap=pairMap;}
								}
							}
						}
					}
				}
				depthCalculated=true;
			}
			t.stop("Loaded "+Tools.plural("file", readFiles.size())+" and "+readsUsed+" reads: ");
		}
		
		if(flatMode) {
			depthCalculated=true;
			for(Contig c : contigs) {
				c.clearDepth();
				c.setDepth(8, 0);
			}
		}
		
		if(readFiles.isEmpty() && !depthCalculated) {
			calcDepthFromHeader(contigs);
		}else if(!readFiles.isEmpty() && !sam) {
			for(int i=0; i<readFiles.size(); i++) {
				BloomFilter bloomFilter=makeBloomFilter(readFiles.get(i), null);
				calcDepthFromBloomFilter(contigs, bloomFilter, 0);
			}
		}
		return contigs;
	}
	
	/**
	 * Calculates depth sum statistics and sample entropy across all contigs.
	 * Computes total sequenced bases, inverse depth weightings, and entropy measures
	 * for multi-sample depth normalization.
	 *
	 * @param contigs List of contigs with depth information
	 * @return Sample entropy measure indicating depth profile diversity
	 */
	public double calcDepthSum(ArrayList<Contig> contigs) {
		assert(numDepths==contigs.get(0).numDepths());
		if(numDepths<2){
			// Restore the single-sample defaults after any previous run or condensation.
			sampleDepthSum=invSampleDepthSum=null;
			sampleEntropy=1;
			samplesEquivalent=1;
			return numDepths;
		}
		BinObject.sampleDepthSum=new double[numDepths];
		for(Contig c : contigs) {
			for(int i=0; i<numDepths; i++) {
				BinObject.sampleDepthSum[i]+=(c.depth(i)*c.size());
			}
		}
		BinObject.invSampleDepthSum=new double[numDepths];
		double minInv=1;
		for(int i=0; i<numDepths; i++) {
			double d=1/Tools.max(1, BinObject.sampleDepthSum[i]);
			BinObject.invSampleDepthSum[i]=d;
			minInv=Math.min(minInv, d);
		}
		for(int i=0; i<numDepths; i++) {
			BinObject.invSampleDepthSum[i]/=minInv;
		}
		
		
		long distinctSampleSum=0;
		for(Contig c : contigs) {
			distinctSampleSum+=calculateDistinctValues(c.depthList());
		}
		sampleEntropy=(float)(distinctSampleSum/(double)contigs.size());
		samplesEquivalent=(int)Tools.mid(2, Math.round(1+(sampleEntropy-1)*1.125), numDepths);
		return sampleEntropy;
	}
	
	/**
	 * Validates contig pairing edges against known taxonomy for quality assessment.
	 * Analyzes edge accuracy by comparing taxonomic assignments of linked contigs.
	 * Reports statistics on good, bad, and reciprocal edges for debugging.
	 * @param contigs List of contigs with edge information and taxonomy labels
	 */
	void validateEdges(ArrayList<Contig> contigs) {
		//TODO: add cov file only flag to quickbin
		//TODO: have BBMap suppress ambig or low-Q alignments
		//TODO: track good/bad rates of first, second, 3rd, and nth edges
		//TODO: suppress edges not near contig ends
		//TODO: Track good/bad rate as a function of relative weight to top edge.
		//TODO: Track good/bad rate as a function of edge weight.
		outstream.println("Validating edges: ");
		phaseTimer.start();
		long goodEdges=0, badEdges=0, otherEdges=0;
		long goodWeight=0, badWeight=0, otherWeight=0;
		long reciprocalGood=0, reciprocalBad=0, reciprocalOther=0;
		long sizeSumGood=0;
		long sizeSumBad=0;
		final int max=4;
		long[] edgeCount=new long[max+1];
		long[] weightCount=new long[max+1];
		for(Contig c : contigs) {
			IntHashMap2 pairMap=c.pairMap;
			if(pairMap==null) {
				edgeCount[0]++;
			}else {
				final int[] keys=pairMap.keys(), values=pairMap.values();
				final int invalid=pairMap.invalid();
				edgeCount[Tools.min(max, pairMap.size())]++;
				for(int kpos=0; kpos<keys.length; kpos++) {
					int dest=keys[kpos], weight=values[kpos];
					if(dest!=invalid) {
						weightCount[Tools.min(max, weight)]++;
						Contig c2=contigs.get(dest);
						boolean reciprocal=(c2.pairMap!=null && c2.pairMap.contains(c.id()));
						if(c.labelTaxid<1 || c2.labelTaxid<1) {
							otherEdges++;
							otherWeight+=weight;
							if(reciprocal) {reciprocalOther++;}
//							assert(false) : "\n"+c+"\n"+c2+"\n";
						}else if(c.labelTaxid==c2.labelTaxid) {
							goodEdges++;
							goodWeight+=weight;
							if(reciprocal) {reciprocalGood++;}
							sizeSumGood+=Tools.min(c.size(), c2.size());
						}else {
							badEdges++;
							badWeight+=weight;
							if(reciprocal) {reciprocalBad++;}
							sizeSumBad+=Tools.min(c.size(), c2.size());
						}
					}
				}
			}
		}
		phaseTimer.stopAndPrint();
		if(!loud) {return;}
		outstream.println("Type:       \tGood\tBad\tOther");
		outstream.println("Edges:      \t"+goodEdges+"\t"+badEdges+"\t"+otherEdges);
		outstream.println("Reciprocal: \t"+reciprocalGood+"\t"+reciprocalBad+"\t"+reciprocalOther);
		float w1=goodWeight*1f/goodEdges;
		float w2=badWeight*1f/badEdges;
		float w3=otherWeight*1f/otherEdges;
		outstream.println(String.format("Weights:    \t%.2f\t%.2f\t%.2f", w1, w2, w3));
		float s1=sizeSumGood*1f/goodEdges;
		float s2=sizeSumBad*1f/badEdges;
		outstream.println(String.format("Sizes:       \t%.2f\t%.2f", s1, s2));
		outstream.println("Counts:     \t0\t1\t2\t3\t4+");
		outstream.println("Edges:      \t"+Arrays.toString(edgeCount));
		outstream.println("Weights:    \t"+Arrays.toString(weightCount));
	}
	
	/**
	 * Converts contig collection to name-keyed map for efficient lookups.
	 * @param list Collection of contigs to index
	 * @return HashMap mapping short names to contigs
	 */
	HashMap<String, Contig> toMap(Collection<Contig> list, boolean renumber){
		HashMap<String, Contig> map=new HashMap<String, Contig>(list.size());
		int i=0;
		for(Contig c : list) {
			if(renumber) {c.setID(i);}
			assert(c.id()==i) : "Bad contig id: "+i+" -> "+c.id()+", "+c.shortName;
			map.put(c.shortName, c);
			i++;
		}
		return map;
	}
	
	/**
	 * Single-threaded contig loading from FASTA file with size filtering.
	 * Reads contigs sequentially and filters by minimum length requirement.
	 *
	 * @param fname Path to FASTA assembly file
	 * @param minlen Minimum contig length to retain
	 * @return List of loaded contigs sorted by size
	 */
	ArrayList<Contig> loadContigsST(String fname, int minlen){
		//Turn off read validation in the input threads to increase speed
		assert(fname!=null) : "No contigs specified.";
		outstream.print("Loading contigs:\t");
		phaseTimer.start();
		sizeMap=new IntLongHashMap(1023);
		FileFormat ff=FileFormat.testInput(fname, FileFormat.FASTA, null, true, true);
		ArrayList<Contig> list=new ArrayList<Contig>();

		Streamer cris=StreamerFactory.getReadInputStream(maxReads, true, ff, null, -1);
		cris.start(); //Start the stream
		if(verbose){outstream.println("Started cris");}
		
		//Grab the first ListNum of reads
		ListNum<Read> ln=cris.nextList();

		//Check to ensure pairing is as expected
		if(ln!=null && !ln.isEmpty()){
			Read r=ln.get(0);
			assert(r.mate==null);
		}

		//As long as there is a nonempty read list...
		while(ln!=null && ln.size()>0){
			
			for(Read r : ln) {
				Contig c=loadContig(r, minlen);
				if(c!=null) {list.add(c);}
			}
			
			//Fetch a new list
			ln=cris.nextList();
		}
		errorState|=ReadWrite.closeStream(cris);
		phaseTimer.stopAndPrint();
		Collections.sort(list);
		for(int i=0; i<list.size(); i++) {list.get(i).setID(i);}
		return list;
	}
	
	/**
	 * Creates a Contig object from a Read with optional taxonomy parsing.
	 * Tracks loading statistics and applies length filtering.
	 *
	 * @param r Read containing contig sequence and metadata
	 * @param minlen Minimum length requirement for retention
	 * @return Contig object or null if too short
	 */
	Contig loadContig(Read r, int minlen) {
		contigsLoaded++;
		basesLoaded+=r.length();
		int tid=-1;
		if(validation) {
			tid=parseTaxID(r.name());
			if(tid>0) {sizeMap.increment(tid, r.length());}
		}
		if(r.length()<minlen) {return null;}
		contigsRetained++;
		basesRetained+=r.length();
		Contig c=new Contig(r.name(), r.bases, (int)contigsRetained);
		c.labelTaxid=tid;
//		if(tid>0) {
//			c.labelTaxid=tid;
//			if(!validation) {c.taxid=tid;}
//		}
		return c;
	}
	
	/**
	 * Creates Bloom filter from sequence files for kmer-based depth estimation.
	 * Configures filter parameters and builds kmer database from reads.
	 *
	 * @param in1 Primary input file path
	 * @param in2 Secondary input file path (may be null)
	 * @return Configured Bloom filter containing kmers from input sequences
	 */
	BloomFilter makeBloomFilter(String in1, String in2) {
//		if(ffin1.samOrBam()) {return null;}
		outstream.print("Making Bloom filter: \t");
		KmerCountAbstract.CANONICAL=true;
		bloomkbig=Kmer.getKbig(bloomkbig);
		int bloomk=Kmer.getK(bloomkbig);
		BloomFilter filter=new BloomFilter(in1, in2, null, bloomk, bloomkbig, cbits, hashes, 1,
				true, false, false, 0.5f);
		phaseTimer.stopAndPrint();
		outstream.println(filter.filter.toShortString());
		return filter;
	}
	
	/**
	 * Calculates contig depths from BBMap coverage statistics file.
	 * Parses tab-delimited coverage data and assigns depths to matching contigs.
	 *
	 * @param fname Path to coverage statistics file
	 * @param sample Sample index for multi-sample data
	 * @param contigMap Map of contig names to objects
	 * @param retained Contigs remaining after filtering, indexed by ID
	 */
	private void calcDepthFromCovStats(String fname, int sample, HashMap<String, Contig> contigMap, ArrayList<Contig> retained) {
		ByteFile bf=ByteFile.makeByteFile(fname, true);
		outstream.print("Loading covstats file ("+fname+"): \t");
		LineParser2 lp=new LineParser2('\t');
		BitSet seen=new BitSet(retained.size());
		int found=0;
		boolean readError;
		try {
			for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
				if(Tools.startsWith(line, '#')) {
					assert(Tools.startsWith(line, "#ID\tAvg_fold")) : new String(line);
					continue;
				}
				lp.set(line);
				Contig c=contigMap.get(ContigRenamer.toShortName(lp.parseString()));
				if(c!=null) {
					c.setDepth(lp.parseFloat(), sample);
					seen.set(c.id());
					found++;
				}
			}
		}finally {
			readError=bf.close();
		}
		if(readError){throw new RuntimeException("Error reading covstats file "+fname);}
		int missing=seen.nextClearBit(0);
		assert(missing>=retained.size()) : KillSwitch.assertDie("Missing retained contig '"+retained.get(missing).shortName+
				"' in covstats file "+fname+". Regenerate covstats from the corresponding SAM file(s).");
		for(; missing<retained.size(); missing=seen.nextClearBit(missing+1)){
			retained.get(missing).setDepth(0, sample);
		}
		assert(found<=contigMap.size()) : "Duplicate entries found in covstats file.";
		depthCalculated=true;
		phaseTimer.stopAndPrint();
	}
	
	/**
	 * Calculates depth from SAM/BAM alignment file using streaming parser.
	 * Processes alignments sequentially and accumulates coverage per contig.
	 *
	 * @param ff File format specification for SAM/BAM input
	 * @param sample Sample index for depth assignment
	 * @param contigMap Map of reference names to contig objects
	 */
	@Deprecated
	void calcDepthFromSam(FileFormat ff, final int sample, HashMap<String, Contig> contigMap) {
		Streamer ss=null;
		outstream.print("Loading sam file: \t");
		phaseTimer.start();
		final int streamerThreads=Tools.min(4, Shared.threads());
		ss=StreamerFactory.makeSamOrBamStreamer(ff, streamerThreads, false, false, maxReads, false);
		ss.start();
		processSam(ss, sample, contigMap);
		for(Entry<String, Contig> e : contigMap.entrySet()) {
			Contig c=e.getValue();
			c.setDepth(c.depthSum/(Tools.max(1f, c.bases.length)), sample);
			c.depthSum=0;
		}
		depthCalculated=true;
		phaseTimer.stopAndPrint();
	}

	@Deprecated
	private void processSam(Streamer ss, final int sample, HashMap<String, Contig> contigMap) {
		ListNum<SamLine> ln=ss.nextLines();
		ArrayList<SamLine> reads=(ln==null ? null : ln.list);

		while(ln!=null && reads!=null && reads.size()>0){

			for(int idx=0; idx<reads.size(); idx++){
				SamLine sl=reads.get(idx);
				if(sl.mapped()) {
					String rname=ContigRenamer.toShortName(sl.rname());
					Contig c=contigMap.get(rname);
					assert(c!=null || minContigToLoad>0 || ignoreMissingContigs) : 
						"Can't find contig for rname "+rname+"\nsize="+contigMap.size()
						+"\n[0]="+contigMap.keySet().toArray(new String[0])[0];
					if(c!=null) {
						c.depthSum+=sl.length();
					}
				}
			}
			ln=ss.nextLines();
			reads=(ln==null ? null : ln.list);
		}
	}
	
	/**
	 * Parses depth information directly from contig headers.
	 * Supports multiple assembly formats including SPAdes, Tadpole, and generic patterns.
	 * Handles multi-sample coverage data embedded in sequence names.
	 * @param list Collection of contigs to parse depth information for
	 */
	public void calcDepthFromHeader(Collection<Contig> list) {
		outstream.print("Parsing depth from contig headers: \t");
		phaseTimer.start();
		LineParserS1 lps=new LineParserS1('_');
		LineParserS4 lpt=new LineParserS4("=,=,");
		for(Contig c : list) {
			boolean b=parseAndSetDepth(c, lps, lpt);
			assert(b) : "Could not parse depth from "+c.name;
//			c.depthepth=parseDepth(c.name, lps, lpt);
		}
		depthCalculated=true;
		phaseTimer.stopAndPrint();
	}
	
	/**
	 * Parses and sets depth information from contig name using multiple formats.
	 * Recognizes SPAdes, Tadpole, and generic coverage patterns in sequence headers.
	 *
	 * @param c Contig to set depth information for
	 * @param lps Line parser for underscore-delimited fields
	 * @param lpt Line parser for comma/equals-delimited fields
	 * @return true if depth was successfully parsed and set
	 */
	public static boolean parseAndSetDepth(Contig c, LineParserS1 lps, LineParserS4 lpt) {
		String name=c.name;
		c.clearDepth();
		if(name.contains(" cov_")) {//Multiple coverage
			String[] array=Tools.whitespacePlus.split(name);
			for(String s : array) {
				lps.set(s);
				if(lps.terms()==2 && lps.termEquals("cov", 0)) {
					float depth=lps.parseFloat(1);
					c.appendDepth(depth);
					if(c.numDepths()>=MAX_DEPTH_COUNT) {break;}
				}
			}
		}else if(name.startsWith("NODE_") && name.contains("_cov_")) {//Spades
			lps.set(name);
			float depth=lps.parseFloat(5);
			c.setDepth(depth, 0);
		}else if(name.startsWith("contig_") && name.contains(",cov=")) {//Tadpole
			lpt.set(name);
			float depth=lpt.parseFloat(3);
			c.setDepth(depth, 0);
		}else if(name.contains("_cov_")) {//Generic
			lps.set(name);
			for(int i=0; i<lps.terms()-1; i++) {
				if(lps.termEquals("cov", i)) {
					i++;
					c.appendDepth(lps.parseFloat(i));
				}
			}
		}else {
			return false;
		}
		return true;
	}
	
	/**
	 * Parses and sets depth information from contig name using multiple formats.
	 * Recognizes SPAdes, Tadpole, and generic coverage patterns in sequence headers.
	 *
	 * @param name Name parse
	 * @param lps Line parser for underscore-delimited fields
	 * @param lpt Line parser for comma/equals-delimited fields
	 * @return >=0 if depth was successfully parsed
	 */
	public static float parseDepth(String name, LineParserS1 lps, LineParserS4 lpt) {
		if(name.startsWith("NODE_") && name.contains("_cov_")) {//Spades
			lps.set(name);
			float depth=lps.parseFloat(5);
			return depth;
		}else if(name.startsWith("contig_") && name.contains(",cov=")) {//Tadpole
			lpt.set(name);
			float depth=lpt.parseFloat(3);
			return depth;
		}else if(name.contains("_cov_")) {//Generic
			lps.set(name);
			for(int i=0; i<lps.terms()-1; i++) {
				if(lps.termEquals("cov=", i)) {//do something
					i++;
					return lps.parseFloat(i);
				}else if(lps.termEquals("cov", i)) {
					i++;
					return lps.parseFloat(i);
				}
			}
		}
		return -1;
	}
	
	/**
	 * Calculates depth for contigs using kmer frequencies from Bloom filter.
	 * Estimates average coverage by querying contig kmers against filter.
	 *
	 * @param list Collection of contigs to calculate depth for
	 * @param bf Bloom filter containing kmer frequencies from reads
	 * @param sample Sample index for depth assignment
	 */
	public void calcDepthFromBloomFilter(Collection<Contig> list, BloomFilter bf, int sample) {
		outstream.print("Calculating depth from Bloom filter: \t");
		for(Contig c : list) {c.setDepth(bf.averageCount(c.bases), sample);}
		depthCalculated=true;
		phaseTimer.stopAndPrint();
	}
	
	/**
	 * Loads coverage data from file into name-indexed map.
	 * Parses header information and creates depth profiles for each contig.
	 * @param fname Path to coverage file
	 * @return Map of contig names to depth profile lists
	 */
	public static HashMap<String, FloatList> loadCovFile(String fname) {
		System.err.print("Loading coverage from "+fname+": ");
		Timer t=new Timer(System.err, false);
		LineParser1 lp=new LineParser1('\t');
		HashMap<String, FloatList> map=new HashMap<String, FloatList>();
		try(CoverageReader bf=new CoverageReader(fname)){
			byte[] line=bf.nextLine();
			int numDepths=0;
			boolean looksLikeCovstats=false;
			for(; Tools.startsWith(line, '#'); line=bf.nextLine()) {
				if(Tools.startsWith(line, "#Depths")) {
					numDepths=lp.set(line).parseInt(1);
				}else if(Tools.startsWith(line, "#ID")) {
					looksLikeCovstats=true;//e.g. pileup.sh/bbmap.sh covstats= output; wrong flag, not this method's format
				}
			}
			assert(numDepths>0) : KillSwitch.assertDie("Coverage file "+fname+" is missing the required '#Depths' header line."+
				(looksLikeCovstats ?
					"\nThis looks like a covstats file (from pileup.sh/bbmap.sh covstats=); use covstats= "+
					"instead of cov=/covin= for this file." :
					"\nExpected the multi-sample format written by DataLoader.writeCov, not a generic coverage file."));
			final int samples=numDepths;

			for(; line!=null; line=bf.nextLine()) {
				lp.set(line);
				String name=lp.parseString(0);
				int id=lp.parseInt(1);
				int size=lp.parseInt(2);
				FloatList list=new FloatList(samples);
				for(int i=0; i<samples; i++) {
					float f=lp.parseFloat(i+3);
					list.add(f);
				}
				map.put(name, list);
			}
		}
		t.stopAndPrint();
		return map;
	}
	
	/**
	 * Loads coverage data from file into name-indexed map.
	 * Collapses samples to a single depth per contig.
	 * Closes its owned reader and propagates read or close failures.
	 * @param fname Path to coverage file
	 * @return Map of contig names to total depth
	 */
	public static ObjectDoubleMap<String> loadCovFile2(String fname) {
		System.err.print("Loading coverage from "+fname+": ");
		Timer t=new Timer(System.err, false);
		LineParser1 lp=new LineParser1('\t');
		try(CoverageReader bf=new CoverageReader(fname)){
			byte[] line=bf.nextLine();
			int numDepths=0;
			boolean looksLikeCovstats=false;
			for(; Tools.startsWith(line, '#'); line=bf.nextLine()) {
				if(Tools.startsWith(line, "#Depths")) {
					numDepths=lp.set(line).parseInt(1);
				}else if(Tools.startsWith(line, "#ID")) {
					looksLikeCovstats=true;//e.g. pileup.sh/bbmap.sh covstats= output; wrong flag, not this method's format
				}
			}
			assert(numDepths>0) : KillSwitch.assertDie("Coverage file "+fname+" is missing the required '#Depths' header line."+
				(looksLikeCovstats ?
					"\nThis looks like a covstats file (from pileup.sh/bbmap.sh covstats=); use covstats= "+
					"instead of cov=/covin= for this file." :
					"\nExpected the multi-sample format written by DataLoader.writeCov, not a generic coverage file."));
			final int edgeStart=3+numDepths;
			final int samples=numDepths;
			int loaded=0;

			ObjectDoubleMap<String> map=new ObjectDoubleMap<String>(String.class);
			for(; line!=null; line=bf.nextLine()) {
				lp.set(line);
				String name=lp.parseString(0);
				int id=lp.parseInt(1);
				int size=lp.parseInt(2);
				int edges=(lp.terms()-edgeStart)/2;
				double depth=0;
				for(int i=0; i<samples; i++) {
					float f=lp.parseFloat(i+3);
					depth+=f;
				}
				map.put(name, depth);
				loaded++;
			}
			t.stopAndPrint();
			return map;
		}
	}

	/** Checks the latched read and close status before a coverage profile can be used. */
	private static final class CoverageReader implements AutoCloseable {
		CoverageReader(String fname){file=ByteFile.makeByteFile(fname, true);}

		byte[] nextLine(){return file.nextLine();}

		@Override
		public void close(){
			if(file.close()){throw new IllegalStateException("Error reading coverage from "+file.name());}
		}

		private final ByteFile file;
	}

	/**
	 * Loads coverage file and assigns depth profiles to existing contigs.
	 * Parses multi-sample coverage data with optional edge information.
	 * Validates contig ordering and size consistency.
	 *
	 * @param fname Path to coverage file
	 * @param contigs List of contigs to assign coverage data to
	 * @param maxSamples Maximum number of samples to load from file
	 */
	//DEAD: no callers (superseded by loadCovFile at 1329, the single-read 2-pass FileID->RefID remap). Deletion candidate.
	public ArrayList<Contig> loadCovFileOld(String fname, ArrayList<Contig> contigs, final int maxSamples) {
		outstream.print("Loading coverage from "+fname+": \t");
		phaseTimer.start();
		LineParser1 lp=new LineParser1('\t');
		ByteFile bf=ByteFile.makeByteFile(fname, true);
		
		byte[] line=bf.nextLine();
		int numDepths=0;
		for(; Tools.startsWith(line, '#'); line=bf.nextLine()) {
			if(Tools.startsWith(line, "#Depths")) {
				numDepths=lp.set(line).parseInt(1);
			}
		}
		assert(numDepths>0) : numDepths;
		final int edgeStart=3+numDepths;
		final int samples=Tools.min(numDepths, maxSamples);
		final boolean makeContigs=(contigs==null);
		if(makeContigs) {contigs=new ArrayList<Contig>();}
		
		int loaded=0;
		for(; line!=null; line=bf.nextLine()) {
			lp.set(line);
			int id=lp.parseInt(1);
			if(id>=contigs.size() && !makeContigs) {break;}//Presumably small contigs that were not loaded
			int size=lp.parseInt(2);
			int edges=(lp.terms()-edgeStart)/2;
			final Contig c;
			if(makeContigs) {
				if(size<minContigToLoad) {continue;}
				c=new Contig(lp.parseString(0), size, id);
				contigs.add(c);
			}else {
				c=contigs.get(id);
			}
			assert(c.id()==id);
			assert(c.size()==size) : c.name()+", "+c.size()+", "+size+"\n"+new String(line);
			assert(lp.termEquals(c.shortName, 0)) : c.shortName+", "+new String(line);
			assert(c.numDepths()==0);
			for(int i=0; i<samples; i++) {
				float f=lp.parseFloat(i+3);
				c.setDepth(f, i);
			}
			if(lp.terms()>edgeStart && makePairGraph) {
				c.pairMap=new IntHashMap2((1+(edges*4)/3)|1);
				for(int term=edgeStart; term<lp.terms(); term+=2) {
					int dest=lp.parseInt(term);
					int weight=lp.parseInt(term+1);
					c.pairMap.put(dest, weight);
				}
			}
			loaded++;
		}
		bf.close();
		assert(loaded==contigs.size()) : loaded+", "+contigs.size();
		depthCalculated=true;
		phaseTimer.stopAndPrint();
		return contigs;
	}
	
	/**
	 * Loads coverage file.
	 * If contigs is null, creates new contigs (Creation Mode).
	 * If contigs is not null, maps data to existing contigs by name (Injection Mode).
	 * Robust to file order, ID scrambling, and subsets.
	 * Reads file ONLY ONCE.
	 */
	//CLEVER [verified in-file]: single-file-read 2-pass cov loader. Pass 1 stores RAW file IDs as edge keys and builds
	//fileToRef (fileID->refID); Pass 2 (fixEdgesInMemory, memory-only) remaps edge keys and drops edges to missing/
	//subsetted contigs. Robust to file order, ID scramble, and subsets without re-reading the file.
	public ArrayList<Contig> loadCovFile(String fname, ArrayList<Contig> contigs, final int maxSamples) {
		outstream.print("Loading coverage from "+fname+": \t");
		phaseTimer.start();

		final boolean creationMode=(contigs==null);
		if(creationMode){contigs=new ArrayList<Contig>();}
		
		//Map for Name -> Contig (Injection Mode)
		HashMap<String, Contig> nameMap=creationMode ? null : toMap(contigs, false);
		BitSet seen=creationMode ? null : new BitSet(contigs.size());
		
		//Map for FileID -> RefID (For fixing edges later)
		//Note: IntHashMap2 returns -1 for missing keys
		IntHashMap2 fileToRef=new IntHashMap2();
		
		final int loadedSamples;
		int matched=0, lines=0, dif=0;
		try(CoverageReader bf=new CoverageReader(fname)){
			LineParser1 lp=new LineParser1('\t');
			byte[] line=bf.nextLine();

			//Header parsing
			int numDepths=0;
			boolean looksLikeCovstats=false;
			for(; Tools.startsWith(line, '#'); line=bf.nextLine()) {
				if(Tools.startsWith(line, "#Depths")) {
					numDepths=lp.set(line).parseInt(1);
				}else if(Tools.startsWith(line, "#ID")) {
					looksLikeCovstats=true;//e.g. pileup.sh/bbmap.sh covstats= output; wrong flag, not this method's format
				}
			}
			assert(numDepths>0) : KillSwitch.assertDie("Coverage file "+fname+" is missing the required '#Depths' header line."+
				(looksLikeCovstats ?
					"\nThis looks like a covstats file (from pileup.sh/bbmap.sh covstats=); use covstats= "+
					"instead of cov=/covin= for this file." :
					"\nExpected the multi-sample format written by DataLoader.writeCov (QuickBin's own "+
					"covout= output), not a generic coverage file."));
			final int edgeStart=3+numDepths;
			loadedSamples=Tools.min(numDepths, maxSamples);

			for(; line!=null; line=bf.nextLine()) {
				lines++;
				lp.set(line);
				String name=lp.parseString(0);
				int fileID=lp.parseInt(1);
				int size=lp.parseInt(2);

				Contig c=null;
				if(creationMode){
					if(size>=minContigToLoad){
						c=new Contig(name, size, contigs.size());
						contigs.add(c);
					}
				}else{
					//Removes fasta symbol if present
					if(name.length()>0 && name.charAt(0)=='>'){name=name.substring(1);}
					String shortName=ContigRenamer.toShortName(name);
					c=nameMap.get(shortName);
					if(c!=null){seen.set(c.id());}
				}

				if(c!=null){
					assert(c.size()==size) : "Size mismatch: "+c.name+", "+c.size+", "+size+"\n"+new String(line);
					matched++;
					//Register ID mapping: FileID -> RealID
					fileToRef.put(fileID, c.id());
					if(fileID!=c.id()) {dif++;}

					//Load Depths
					for(int i=0; i<loadedSamples; i++){
						c.setDepth(lp.parseFloat(i+3), i);
					}

					//Load Edges (Raw FileIDs)
					int edgesInLine=(lp.terms()-edgeStart)/2;
					if(edgesInLine>0 && makePairGraph) {
						if(c.pairMap==null) {
							c.pairMap=new IntHashMap2((1+(edgesInLine*4)/3)|1);
						}
						for(int term=edgeStart; term<lp.terms(); term+=2) {
							int destFileID=lp.parseInt(term);
							int weight=lp.parseInt(term+1);
							//Store raw FileID as key. Will be fixed in Pass 2.
							c.pairMap.put(destFileID, weight);
						}
					}
				}
			}
		}

		final int firstMissing=creationMode ? contigs.size() : seen.nextClearBit(0);
		assert(firstMissing>=contigs.size()) : KillSwitch.assertDie("Missing retained contig '"+contigs.get(firstMissing).shortName+
				"' in coverage profile "+fname+". Regenerate the profile from the corresponding SAM/BAM files.");
		for(int i=firstMissing; i<contigs.size(); i=seen.nextClearBit(i+1)){
			Contig c=contigs.get(i);
			c.clearDepth();
			for(int sample=0; sample<loadedSamples; sample++){c.appendDepth(0);}
		}

		//Pass 2 (Memory Only): Fix Edges
		//Missing profile rows also leave some destination IDs without a mapping.
		if(dif>0 || matched<lines || firstMissing<contigs.size()){
			fixEdgesInMemory(contigs, fileToRef);
		}
		
		this.numDepths=loadedSamples;
		depthCalculated=true;
		phaseTimer.stopAndPrint();
		return contigs;
	}
	
	/**
	 * Translates edge keys from FileIDs to ReferenceIDs.
	 * Removes edges pointing to missing/subsetted contigs.
	 */
	private void fixEdgesInMemory(ArrayList<Contig> contigs, IntHashMap2 fileToRef) {
		for(Contig c : contigs){
			if(c.pairMap!=null && !c.pairMap.isEmpty()){
				IntHashMap2 oldEdges=c.pairMap;
				IntHashMap2 newEdges=new IntHashMap2(oldEdges.size());
				
				int[] keys=oldEdges.keys();
				int[] values=oldEdges.values();
				
				for(int i=0; i<keys.length; i++){
					int fileID=keys[i];
					if(fileID>=0){ //Standard IntHashMap2 check, ignoring invalid keys
						//Mapped reference ID, or -1 for a destination outside the retained set.
						int refID=fileToRef.get(fileID);
						
						if(refID>=0){
							int weight=values[i];
							newEdges.put(refID, weight);
						}
					}
				}
				c.pairMap=newEdges;
			}
		}
	}
	
	/**
	 * Trims contig pair graph edges based on weight and reciprocity criteria.
	 * Performs multiple passes to reduce edge density while preserving strong connections.
	 *
	 * @param contigs List of contigs with edge information
	 * @param maxEdges Maximum edges per contig to retain
	 * @param minWeight Minimum edge weight threshold
	 * @param reciprocal Whether to require reciprocal edges
	 * @return Number of edges removed during trimming
	 */
	public long trimEdges(ArrayList<Contig> contigs, int maxEdges, int minWeight, boolean reciprocal) {
		phaseTimer.start();
		long trimmed=trimEdgesPass(contigs, maxEdges, minWeight, reciprocal);
		// Check reciprocity again after every contig has applied its edge cap.
		if(reciprocal){trimmed+=trimEdgesPass(contigs, maxEdges, minWeight, true);}
		phaseTimer.stop("Trimmed "+trimmed+" edges: ");
		return trimmed;
	}
	
	/**
	 * Single pass of edge trimming with specified criteria.
	 * Sorts edges by weight and retains only the highest-weight connections.
	 *
	 * @param contigs List of contigs to trim edges for
	 * @param maxEdges Maximum edges per contig
	 * @param minWeight Minimum edge weight threshold
	 * @param reciprocal Whether to require reciprocal edges
	 * @return Number of edges removed in this pass
	 */
	public long trimEdgesPass(ArrayList<Contig> contigs, int maxEdges, int minWeight, boolean reciprocal) {
//		Timer t=new Timer(outstream);
		long trimmed=0;
		for(int i=0; i<contigs.size(); i++) {
			Contig c=contigs.get(i);
			assert(c.id()==i);
			if(c.pairMap!=null) {
				if(c.pairMap.isEmpty()){c.pairMap=null; continue;}
				trimmed+=c.pairMap.size();
				ArrayList<KeyValue> list=KeyValue.toList(c.pairMap);
				c.pairMap.clear();
				for(KeyValue kv : list) {
					if(c.pairMap.size()>=maxEdges) {break;}
					if(kv.value>=minWeight && kv.key<contigs.size()) {
						if(!reciprocal || contigs.get(kv.key).countEdgesTo(c)>minWeight) {
							c.pairMap.put(kv.key, kv.value);
						}
					}
				}
				trimmed-=c.pairMap.size();
				if(c.pairMap.isEmpty()) {c.pairMap=null;}
			}
		}
		return trimmed;
	}
	
	/**
	 * Writes coverage file with depth profiles and edge information.
	 * Outputs tab-delimited format with contig metadata and multi-sample depths.
	 *
	 * @param fname Output file path
	 * @param contigs Collection of contigs to write
	 * @param numDepths Number of depth profiles per contig
	 * @param outstream Output stream for status messages
	 */
	public static void writeCov(String fname, Collection<Contig> contigs, int numDepths, PrintStream outstream) {
		writeCov(fname, contigs, numDepths, outstream, true, false);
	}

	/** A profile has a single header and ID dictionary. Append mode can create a new profile. */
	static void writeCov(String fname, Collection<Contig> contigs, int numDepths, PrintStream outstream,
			boolean overwrite, boolean append){
		if(!overwrite || append){fname=reserveCovOutput(fname, append);}
		outstream.print("Writing coverage to "+fname+": ");
		Timer t=new Timer(outstream);
		ByteStreamWriter bsw=new ByteStreamWriter(fname, true, false, true);
		bsw.start();
		ByteBuilder bb=new ByteBuilder();
		bb.append("#Contigs\t").append(contigs.size()).nl();
		bb.append("#Depths\t").append(numDepths).nl();
		bb.append("#ShortName\tID\tSize");
		for(int i=0; i<numDepths; i++) {bb.tab().append("Cov_"+i);}
		bb.tab().append("Edge\tWeight");
		bsw.println(bb);
		for(Contig c : contigs) {
			c.toCov(bb.clear());
			bsw.print(bb.nl());
		}
		if(bsw.poisonAndWait()){throw new IllegalStateException("Error writing coverage table "+fname);}
		t.stopAndPrint();
	}

	/** Claims a new output before the compression backend opens it. Concurrent creators cannot both succeed. */
	private static String reserveCovOutput(String fname, boolean append){
		String name=fname.trim().replace('\\', '/');
		if(name.equals("stdout") || name.startsWith("stdout.") || name.equals("stderr") || name.equals("/dev/null")){return name;}
		if(name.startsWith("stderr.")){
			if(!ReadWrite.isCompressed(name)){return name;}
			// External compressors can treat this alias as a disk file while the raw stream uses stderr.
			throw new IllegalArgumentException("Use stdout or an explicit file path for protected compressed coverage output: "+name);
		}
		// The raw writer maps bars to underscores. Use one spelling for both reservation and writing.
		Path path=Paths.get(name.replace('|', '_'));
		try{
			if(name.indexOf('|')>=0 && Files.exists(Paths.get(name), LinkOption.NOFOLLOW_LINKS)){
				throw new FileAlreadyExistsException(name);
			}
			if(path.getParent()!=null){Files.createDirectories(path.getParent());}
			Files.createFile(path);
		}catch(FileAlreadyExistsException e){
			String reason=append ? "Cannot append to an existing coverage profile" : "Coverage output exists and overwrite=f";
			throw new IllegalArgumentException(reason+": "+e.getFile(), e);
		}catch(IOException e){
			throw new UncheckedIOException("Cannot create coverage output "+path, e);
		}
		return path.toString();
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Assembly path */
	String ref=null;
	/** Coverage input file path */
	String covIn=null;

	/** Neural network file path for small contigs */
	String netFileSmall="auto";
	/** Neural network file path for medium contigs */
	String netFileMid="auto";
	/** Neural network file path for large contigs */
	String netFileLarge="auto";
	
	/** List of coverage statistics file paths */
	private final ArrayList<String> covstats=new ArrayList<String>();
	
	/** Primary read input file path */
	final ArrayList<String> readFiles=new ArrayList<String>();
	
//	/** Primary read input file */
//	FileFormat ffin1;
	
	/** Whether depth profiles have been calculated for contigs */
	boolean depthCalculated=false;
	/**
	 * Whether to ignore contigs referenced in coverage files but missing from assembly
	 */
	boolean ignoreMissingContigs=false;
	
	/** Total number of contigs loaded from assembly file */
	long contigsLoaded=0;
	/** Total number of bases loaded from assembly file */
	long basesLoaded=0;
	
	/** Number of contigs retained after length and sequence-content filtering */
	long contigsRetained=0;
	/** Number of bases in contigs retained after length and sequence-content filtering */
	long basesRetained=0;
	
	/** Kmer length for Bloom filter construction */
	private int bloomkbig=31;
	/** Bits per kmer counter in Bloom filter */
	private int cbits=16;
	/** Number of hash functions for Bloom filter */
	private int hashes=3;
	
	/** Sketcher for generating contig fingerprints */
	BinSketcher sketcher;
	boolean collectDepthVectors, collectFeatureVectors;

	/** Minimum contig length to load from assembly */
	int minContigToLoad=100;
	/** Minimum mapping quality for SAM/BAM alignments */
	int minMapq=20;
	/** Minimum alignment identity for depth calculation */
	float minID=0.96f;//Optimal results so far are from 0.98 but that is pretty high
	/** Minimum mate alignment identity for paired-end reads */
	float minMateID=0.97f;
	/** Maximum substitutions allowed in alignments */
	int maxSubs=999;
	/** Minimum sequence entropy filter for alignments */
	float minEntropy=0;
	/** Maximum tip length for contig graph edge validation */
	int tipLimit=100;
	/** Minimum aligned bases required for depth contribution */
	int minAlignedBases=1;
	/** Gap parameter for alignment operations */
	int gap=0;
	
	/** Quit after processing this many input reads; -1 means no limit */
	private long maxReads=-1;
	
	/** Map tracking contig sizes by taxonomy ID for validation */
	IntLongHashMap sizeMap;
	/** Array of adjacency maps for contig pair graph construction */
	IntHashMap2[] graph;
	
	/** Maximum number of depth samples to load per contig */
	static int MAX_DEPTH_COUNT=999;
	/** Maximum number of edges to include in coverage output */
	static int MAX_EDGES_TO_PRINT=8;
	/** Whether to load SAM/BAM files serially instead of parallel */
	static boolean loadSamSerial=false;
	/**
	 * Whether to use flat depth mode (uniform coverage) instead of calculated depth
	 */
	static boolean flatMode=false;
	/** Whether to construct contig pair graph from alignments */
	boolean makePairGraph=true;
	/** Number of depth profiles per contig */
	int numDepths=0;
	/** Condense correlated samples into logical samples at load time (default off) */
	boolean autoCondense=false;
	/** Manual autocondense target; <1 means estimate via SampleCondenser.chooseTarget */
	int condenseTarget=-1;
	/** Optional SampleCondenser knob overrides; <=0 keeps the condenser's defaults */
	private float condenseGapRatio=-1, condenseAlwaysMergeR=-1, condenseNeverMergeR=-1;
	/** sampleestimator=cluster: derive samplesEquivalent from correlation clustering (default legacy) */
	private boolean sampleEstimatorCluster=false;
	/** Whether to use streaming mode for contig processing */
	static boolean streamContigs=true;
	/** Flag indicating whether errors occurred during processing */
	boolean errorState=false;
	
	/** Static reference to all loaded contigs for global access */
	static ArrayList<Contig> allContigs;
	
	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Timer for tracking execution phases */
	final Timer phaseTimer=new Timer();
	/** Output stream for logging and status messages */
	final PrintStream outstream;
//	static final Pattern covPattern=Pattern.compile(" cov_");
	
}
