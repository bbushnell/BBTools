package bin;

import java.io.File;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.concurrent.locks.ReadWriteLock;
import java.util.function.Consumer;

import clade.Clade;
import clade.CladeIndex;
import clade.CladeSearcher;
import clade.SendClade;
import dna.AminoAcid;
import dna.Data;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import gff.GffLine;
import map.IntHashMap2;
import map.IntLongHashMap;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import prok.CallGenes;
import prok.GeneCaller;
import prok.GeneModel;
import prok.Orf;
import prok.ProkCC;
import prok.ProkObject;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.ConcurrentReadInputStream;
import stream.Read;
import structures.ByteBuilder;
import structures.FloatList;
import structures.ListNum;
import structures.LongList;
import tax.Lineage;
import tax.TaxNode;
import tax.TaxTree;
import template.Accumulator;
import template.ThreadWaiter;

/**
 * Grades bins.
 * @author Brian Bushnell
 * @date Feb 8, 2025
 *
 */
public class GradeBins {

	/** Program entry point for bin grading analysis.
	 * @param args Command-line arguments specifying input files and analysis parameters */
	public static void main(String[] args){
		//Start a timer immediately upon code entrance.
		Timer t=new Timer();
		
		//Create an instance of this class
		GradeBins x=new GradeBins(args);
		
		//Run the object and close the print stream if it was redirected.
		try{x.process(t);}
		finally{Shared.closeStream(x.outstream);}
	}
	
	/**
	 * Constructs a GradeBins instance and parses command-line arguments.
	 * Configures input files, output options, reference data, and analysis parameters.
	 * @param args Command-line arguments array
	 */
	public GradeBins(String[] args){
		ignoreUnknown=false;
		
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		
		Parser parser=new Parser();
		String pgmFile=null;
		boolean requestedTree=false;
		String explicitTree=null;
		CladeOptions cladeOptions=new CladeOptions();
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(b!=null && b.equalsIgnoreCase("null")){b=null;}

			if(a.equals("noref")){
				allowMissingReference=Parse.parseBoolean(b);
			}else if(a.equals("taxaware")){
				taxAware=Parse.parseBoolean(b);
			}else if(a.equals("in")){
				Tools.getFileOrFiles(b, in, true, false, false, false);
			}else if(a.equals("size")){
				totalSize=Parse.parseKMG(b);
				explicitSize=(totalSize>0);
			}else if(a.equals("minsize")){
				minSize=Parse.parseIntKMG(b);
			}else if(a.equals("ignoreunknown")){
				ignoreUnknown=Parse.parseBoolean(b);
			}else if(a.equals("ref") || a.equals("contigs") || a.equals("assembly")){
				ref=b;
			}else if(a.equals("hist")){
				hist=b;
			}else if(a.equalsIgnoreCase("contamHist")){
				contamHist=b;
			}else if(a.equals("ccplot")){
				ccplot=b;
			}
			
			else if(a.equals("report") || a.equals("out") || a.equals("result") || a.equals("results")){
				report=b;
			}else if(a.equals("taxin")){
				taxIn=b;
			}else if(a.equals("taxout")){
				taxOut=b;
			}else if(a.equals("tax") || a.equals("size")){
				tax=b;
			}else if(a.equals("cov")){
				cov=b;
			}else if(a.equals("loadmt")){
				loadMT=Parse.parseBoolean(b);
			}else if(a.equals("tree") || a.equals("usetree")){
				if(b==null || Parse.isBoolean(b)){
					requestedTree=Parse.parseBoolean(b);
					explicitTree=null;
				}else if(new File(b).isFile()) {
					explicitTree=b;
					requestedTree=true;
				}else {
					throw new IllegalArgumentException("Cannot read taxonomy tree: "+b);
				}
			}
			
			else if(a.equalsIgnoreCase("checkm") || a.equalsIgnoreCase("checkm2")){
				checkMFile=b;
			}else if(a.equals("prokcc")){
				//PreParser normalizes literal null to an empty value; only a bare flag enables it.
				if(b==null && arg.indexOf('=')>=0){runProkCC=false; prokCCFile=null;}
				else if(b==null || Parse.isBoolean(b)){runProkCC=Parse.parseBoolean(b);}
				else{prokCCFile=b;}
			}else if(a.equals("keeptemp")){
				keepTemp=Parse.parseBoolean(b);
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("eukcc")){
				eukCCFile=b;
			}else if(a.equalsIgnoreCase("cami")){
				camiFile=b;
			}else if(a.equalsIgnoreCase("gtdb") || a.equalsIgnoreCase("gtdbtk")){
				gtdbFile=b;
			}else if(a.equalsIgnoreCase("pgm")){
				pgmFile=b;
			}else if(a.equalsIgnoreCase("gff")){
				gffFile=b;
			}else if(a.equalsIgnoreCase("imgmap")){
				imgMapFile=b;
			}else if(cladeOptions.parse(a, b)){
				// Applied after parsing so server selection is independent of argument order.
			}else if(a.equalsIgnoreCase("callgenes")){
				callGenes=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("userna") || a.equals("rna") || a.equals("ribo")){
				useRNA=Parse.parseBoolean(b);
			}else if(a.equals("aligner") || a.equals("idaligner")){
				GeneCaller.useIDAligner=(b==null || !("f".equals(b) || "false".equals(b)));
				if(GeneCaller.useIDAligner) {idaligner.Factory.setType(b);}
			}else if(a.equalsIgnoreCase("swapnl") || a.equalsIgnoreCase("swapln")){
				swapNL=Parse.parseBoolean(b);
			}else if(b==null && new File(arg).isFile()){
//				System.err.println("Examining "+arg);
//				FileFormat.PRINT_WARNING=false;
				FileFormat ff=FileFormat.testInput(arg, FileFormat.TXT, null, false, false);
//				FileFormat.PRINT_WARNING=true;
				String lc=arg.toLowerCase();
				if(ff.fasta()) {
					in.add(arg);
				}else if(ff.pgm()) {
					pgmFile=arg;
				}else if(ff.gff()) {
					gffFile=arg;
				}else if(ff.clade()) {
					cladeOptions.spectra=arg;
				}else if(lc.contains("checkm") && checkMFile==null) {
					checkMFile=arg;
				}else if(lc.contains("cami") && camiFile==null) {
					camiFile=arg;
				}else if(lc.contains("gtdb") && gtdbFile==null) {
					gtdbFile=arg;
				}else if(lc.contains("eukcc") && eukCCFile==null) {
					eukCCFile=arg;
				}else if(lc.equals("tax.txt") && taxIn==null) {
//					System.err.println("Adding tax "+arg);
					taxIn=arg;
				}else if(DataLoader.looksLikeCovFile(arg) && cov==null) {
//					System.err.println("Adding cov "+arg);
					cov=arg;
				}else {
//					System.err.println("Adding bin "+arg);
					in.add(arg);
				}
			}else if(b==null && new File(arg).isDirectory()){
				Tools.getFileOrFiles(arg, in, true, false, false, false);
			}else if(parser.parse(arg, a, b)){
				//do nothing
			}else{
				assert(false) : "Unknown parameter "+args[i];
				outstream.println("Unknown parameter "+args[i]);
			}
		}
		
		if((runProkCC || prokCCFile!=null) && checkMFile!=null){
			throw new IllegalArgumentException("prokcc and checkm/checkm2 cannot be combined: two prokaryote completeness sources are ambiguous.");
		}
		{//Process parser fields
			Parser.processQuality();
			
			maxReads=parser.maxReads;
//			out1=parser.out1;
		}
		
		baseModel=gradingModel(pgmFile);
		loadGradingResources(cladeOptions, report!=null);
		if(explicitTree!=null){gradingTree=TaxTree.loadTaxTreeFile(explicitTree);}
		else if(requestedTree || gtdbFile!=null){
			gradingTree=(BinObject.tree!=null ? BinObject.tree : TaxTree.loadTaxTree("auto", System.err, false, false));
		}
		else{gradingTree=null;}
		if(gradingTree!=null){makeLevelMaps();}
	}
	
	/** Initializes global data structures for bin grading.
	 * Loads GFF annotations, spectra index, coverage data, and taxonomic tree. */
	static void loadStuff(CladeOptions options, boolean hasReport) {
		loadGradingResources(options, hasReport);
		if(useTree && BinObject.tree==null) {BinObject.loadTree();}
	}

	private static void loadGradingResources(CladeOptions options, boolean hasReport){
		loadGff();
		loadSpectra(options, hasReport);
		if(runQuickClade==1) {AdjustEntropy.load();}
		loadCov();
	}
	
	/** Initializes taxonomic level counting maps for total, medium quality, and high quality bins.
	 * Creates IntHashMap2 arrays indexed by taxonomic level from domain to species. */
	private void makeLevelMaps() {
		levelMaps=new IntHashMap2[TaxTree.LIFE+1];
		levelMapsMQ=new IntHashMap2[TaxTree.LIFE+1];
		levelMapsHQ=new IntHashMap2[TaxTree.LIFE+1];
		for(int i=0; i<levelMaps.length; i++) {
			levelMaps[i]=new IntHashMap2();
			levelMapsMQ[i]=new IntHashMap2();
			levelMapsHQ[i]=new IntHashMap2();
		}
	}
	
	/** Loads coverage data from file into covMap if not already loaded.
	 * Uses DataLoader to parse coverage file format. */
	static synchronized void loadCov() {
		if(cov==null || covMap!=null) {return;}
		covMap=DataLoader.loadCovFile(cov);
	}
	
	/** Loads GFF annotation file and builds contig-to-annotations mapping.
	 * Filters for rRNA and tRNA features, applies IMG mapping if available. */
	static synchronized void loadGff() {
		if(gffFile==null || gffMap!=null) {return;}
		HashMap<String, String> imgMap=loadImgMap(imgMapFile);
		System.err.println("Loading "+gffFile);
		ArrayList<GffLine> lines=GffLine.loadGffFile(gffFile, "rRNA,tRNA", callGenes);
		gffMap=new HashMap<String, ArrayList<GffLine>>();
		for(GffLine line : lines) {
			if(imgMap!=null) {
				String key=line.seqid;
				String value=imgMap.get(key);
				if(value!=null) {line.seqid=value;}
			}
			ArrayList<GffLine> value=gffMap.get(line.seqid());
			if(value==null) {gffMap.put(line.seqid(), value=new ArrayList<GffLine>(2));}
			value.add(line);
		}
//		assert(false) : gffMap;
	}
	
	/**
	 * Loads bidirectional IMG contig name mapping from tab-delimited file.
	 * Creates mapping for both directions (a->b and b->a) for contig renaming.
	 * @param fname Path to IMG mapping file, or null to skip
	 * @return HashMap with bidirectional contig name mappings, or null if no file
	 */
	static HashMap<String, String> loadImgMap(String fname){
		if(fname==null) {return null;}
		HashMap<String,String> map=new HashMap<String,String>();
		ByteFile bf=ByteFile.makeByteFile(fname, true);
		LineParser1 lp=new LineParser1('\t');
		for(ListNum<byte[]> ln=bf.nextList(); ln!=null; ln=bf.nextList()) {
			for(byte[] line : ln) {
				lp.set(line);
				String a=lp.parseString(0);
				String b=lp.parseString(1);
				String old=map.put(a, b);
				String old2=map.put(b, a);
				assert(old==null) : "Evicted "+old+" for "+a+" -> "+b;
			}
		}
		return map;
	}
	
	/** QuickClade options for a single GradeBins or QuickBin invocation. */
	static final class CladeOptions {
		String spectra;
		Boolean enabled, server;
		boolean parse(String a, String b){
			if(a.equals("spectra")){spectra=b;}
			else if(a.equals("server")){server=Parse.parseBoolean(b);}
			else if(a.equals("quickclade") || a.equals("clade")){enabled=Parse.parseBoolean(b);}
			else{return false;}
			return true;
		}
	}

	private static void loadSpectra(CladeOptions options, boolean hasReport) {
		runQuickClade=(options.enabled!=null ? options.enabled : hasReport || options.spectra!=null) ? 1 : 0;
		cladeServer=(options.server!=null ? options.server : options.spectra==null);
		// Each invocation loads its own reference; a file may have changed at the same path.
		cladeIndex=null;
		if(runQuickClade==0 || cladeServer){return;}
		String path=options.spectra!=null ? options.spectra : CladeSearcher.defaultRef();
		File file=(path==null ? null : new File(path));
		if(file==null || !file.isFile() || !file.canRead()){
			throw new IllegalArgumentException("Local QuickClade classification requires a readable spectra file; "+
					"use spectra=<file>. Requested: "+path);
		}
		Timer t=new Timer();
		CladeIndex index=CladeIndex.loadIndex(path);
		if(index.size()==0){throw new IllegalArgumentException("No QuickClade references in "+path);}
		cladeIndex=index;
		t.stopAndPrint();
	}
	
	/** Prepare the base PGM and restore all grading gene types after an SSU-only pass. */
	static GeneModel gradingModel(String path){
		if(!callGenes){return null;}
		GeneModel model=GeneTools.gradingModel(path);
		GeneTools.setMode(true, true, true, true, true, true);
		return model;
	}

	/**
	 * Main processing method that performs bin grading analysis.
	 * Loads reference data, processes bins, and generates comprehensive reports.
	 * @param t Timer for tracking execution time
	 */
	void process(Timer t){
		final boolean grading=BinObject.grading, fillDepth=BinObject.FILL_NORM_DEPTH;
		try{
			BinObject.grading=true;
			BinObject.FILL_NORM_DEPTH=false;
			grade(t);
		}finally{
			BinObject.grading=grading;
			BinObject.FILL_NORM_DEPTH=fillDepth;
		}
	}

	private void grade(Timer t){
		if(tax!=null && taxIn==null && taxOut==null) {
			boolean taxExists=(tax==null ? false : new File(tax).canRead());
			if(taxExists && ref==null) {taxIn=tax;}
			else {taxOut=tax;}
//			assert(false) : taxExists+", "+ref+", "+taxIn;
		}
		
		String reference=(taxIn!=null ? taxIn : ref);
		if(reference==null || (!FileFormat.isStdin(reference) && !new File(reference).exists())){
			referenceProblem(reference==null ? "No reference assembly or taxin table supplied" : "Reference file does not exist: "+reference, true, true, true);
			sizeMap=new IntLongHashMap();
			countMap=new IntHashMap2();
		}else if(taxIn!=null) {
			if(ref!=null) {
				System.err.println("Reading from "+taxIn+" instead of "+ref);
			}
			sizeMap=loadTaxIn(taxIn);
		}else{
			sizeMap=makeSizeMap(ref);
		}
		if(reference!=null && sizeMap.size()==0){referenceProblem("No reference records in "+reference, true, true, true);}
		System.err.println("Made size map.");
		checkMMap=loadCheckM(checkMFile);
		prokCCMap=loadProkCCReport();
		eukCCMap=loadEukCC(eukCCFile);
		camiMap=loadCami(camiFile);
		gtdbMap=loadGTDBDir(gtdbFile, gradingTree);
		Timer t2=new Timer(System.err, false);
		System.err.print("Loading bins: ");
//		ArrayList<BinStats> bins=(loadMT ? toBinStats(in, null) : loadST(in));
		ArrayList<BinStats> bins=toBinStats(in, null, 0, true, true, true, baseModel, gradingTree, taxAware, this);
		t2.stopAndPrint();
		if(taxOut!=null){writeTaxOut(taxOut, sizeMap, countMap);}
		// An incomplete assembly total cannot normalize all bins. A caller-supplied
		// size is independent of the individual taxon lengths used for completeness.
		if(missingBases && !explicitSize){totalSize=0;}
		if(missingCounts){totalContigs=0;}
		if(missingTaxa){taxIDsIn=0;}
		printResults(bins);
		
		t.stop();
		outstream.println();
		outstream.println(Tools.timeReadsBasesProcessed(t, readsProcessed, basesProcessed, 8));
	}
	
	/**
	 * Adds bin taxonomic information to level counting maps.
	 * Uses GTDB lineage if available, otherwise creates lineage from taxid.
	 * @param bin The bin statistics to add to taxonomic counts
	 */
	private void addTaxLevels(BinStats bin) {
		Lineage lineage=null;
		if(gtdbMap!=null) {
			lineage=gtdbMap.get(bin.name);
			if(lineage!=null) {
				bin.lineage=lineage.line;
			}
		}
		if(lineage==null) {
			final int tid=(bin.taxid<1 ? TaxTree.LIFE_ID : bin.taxid);
			lineage=new Lineage(tid, gradingTree);
		}
		addTaxLevels(bin, lineage);
	}
	
	/**
	 * Increments taxonomic level counters for the given bin and lineage.
	 * Updates total counts and quality-specific counts based on bin quality metrics.
	 * @param bin The bin statistics containing quality information
	 * @param lineage The taxonomic lineage to increment counts for
	 */
	private void addTaxLevels(BinStats bin, Lineage lineage) {
		boolean hq=bin.hq(useRNA);
		boolean mq=bin.mq(useRNA);
//		System.err.println("Incrementing lineage for "+bin.taxid);
		for(TaxNode node : lineage.nodes) {
			if(node!=null) {
//				System.err.print('.');
				levelMaps[node.level].increment(node.id);
				if(mq) {levelMapsMQ[node.level].increment(node.id);}
				if(hq) {levelMapsHQ[node.level].increment(node.id);}
			}
		}
//		assert(false);
	}
	
	/**
	 * Generates comprehensive output reports from processed bin statistics.
	 * Prints quality summaries, L90 statistics, contamination reports, and optional charts.
	 * @param bins List of processed bin statistics to report on
	 */
	void printResults(ArrayList<BinStats> bins) {
		for(BinStats bin : bins) {
			readsProcessed+=bin.contigs;
			basesProcessed+=bin.size;
			sizes.add(bin.size);
			if(gradingTree!=null) {addTaxLevels(bin);}
		}
		
		if(verbose){outstream.println("Finished.");}

		outstream.println();
		printCleanDirty(bins);
		
		outstream.println();
		printL90(sizes, totalSize);

		outstream.println();
		printScore(bins, totalSize, totalContigs, taxIDsIn, true);
		
		outstream.println();
		printBinQuality(bins, minSize, useRNA, outstream);
		
		if(gradingTree!=null) {
			outstream.println();
			printTaxLevels(bins, outstream);
		}
		
		ChartMaker.writeCharts(bins, hist, ccplot, contamHist);
		if(report!=null) {
			printClusterReport(bins, minSize, report, null, 1, false, gradingTree);
		}
	}
	
	/**
	 * Calculates and prints overall binning performance scores.
	 * Reports sequence recovery, completeness, contamination, and total quality scores.
	 *
	 * @param bins List of bin statistics to score
	 * @param totalSize Total assembly size in bases
	 * @param totalContigs Total number of contigs in assembly
	 * @param taxIDsIn Number of unique taxa in input
	 * @param validation Whether to include validation-specific metrics
	 */
	public static void printScore(ArrayList<BinStats> bins, 
			long totalSize, long totalContigs, long taxIDsIn, boolean validation) {
		long cleanContigs=0, contamContigs=0;
		long cleanSize=0, contamSize=0;
		long badContigs=0;
		double compltScore=0, contamScore=0;
		double totalScore=0, totalScore2=0;
		IntHashMap2 tidBins=new IntHashMap2();
		int labels=0;
		for(BinStats bin : bins) {
			if(bin.taxid>0) {
				tidBins.increment(bin.taxid);
				labels++;
			}
			long contam=Math.round((double)bin.contam*bin.size);
			contamScore+=contam;
			if(Float.isNaN(bin.complt)){compltScore=Double.NaN;}
			else{compltScore+=Math.round((double)bin.complt*(bin.size-contam));}
			//per-bin score: completeness penalized 5x by contamination, floored at 0. The printed "Total Score" is the sum of SQUARES (totalScore2, L505); the linear sum totalScore is computed but its print is commented out (L502-503).
			double score=Math.max(0, bin.complt-5*bin.contam);
			totalScore+=score;
			totalScore2+=score*score;
			badContigs+=bin.badContigs;
			if(contam<1) {
				cleanSize+=bin.size;
				cleanContigs+=bin.contigs;
			}else {
				contamSize+=bin.size;
				contamContigs+=bin.contigs;
			}
		}

		outstream.println("Sequence Recovery:           \t"+
				(totalSize>0 ? String.format("%.3f", (cleanSize+contamSize)*100.0/totalSize) : "NA"));
		outstream.println("Contig Recovery:             \t"+
				(totalContigs>0 ? String.format("%.3f", (cleanContigs+contamContigs)*100.0/totalContigs) : "NA"));
		outstream.println("Bad Contigs:                 \t"+
				badContigRate(bins, badContigs, cleanContigs+contamContigs));
		//Keep report positions stable when an unlabeled reference has no taxon denominator.
		outstream.println("Genomes Represented:         \t"+
				(taxIDsIn>0 ? String.format("%.3f", tidBins.size()*100.0/taxIDsIn) : "NA"));
		if(validation) {
			outstream.println("Completeness Score:          \t"+
					(totalSize>0 && Double.isFinite(compltScore) ? String.format("%.3f", 100*compltScore/totalSize) : "NA"));
			outstream.println("Contamination Score:         \t"+
					(totalSize>0 ? String.format("%.4f", 100*contamScore/totalSize) : "NA"));
//			outstream.println("Total Score:                 \t"+
//					String.format("%.2f", totalScore));
			outstream.println("Total Score:               \t"+
					(Double.isFinite(totalScore2) ? String.format("%.2f", totalScore2) : "NA"));
		}
	}
	
	/**
	 * Converts bin collection to score string after calculating contamination.
	 * Filters bins by minimum size and computes quality scores.
	 *
	 * @param bins Collection of bins to score
	 * @param minSize Minimum bin size to include in scoring
	 * @param sizeMap Size mapping for contamination calculation
	 * @return Formatted string with completeness, contamination, and total scores
	 */
	static String toScoreString(ArrayList<? extends Bin> bins, int minSize, IntLongHashMap sizeMap){
		for(Bin b : bins) {
			if(b.size()>=minSize) {b.calcContam(sizeMap);}
		}
		return toScoreString(toBinStats(null, bins, minSize, false, false, false), sizeMap.sum());
	}
	
	/**
	 * Formats bin statistics into a score summary string.
	 * Calculates completeness, contamination, and total quality scores.
	 *
	 * @param bins List of bin statistics to summarize
	 * @param totalSize Total assembly size for percentage calculations
	 * @return Tab-delimited string with score metrics
	 */
	private static String toScoreString(ArrayList<BinStats> bins, long totalSize){
		double compltScore=0, contamScore=0;
		double totalScore2=0;
		IntHashMap2 tidBins=new IntHashMap2();
		for(BinStats bin : bins) {
			if(bin.taxid>0) {
				tidBins.increment(bin.taxid);
			}
			long contam=Math.round((double)bin.contam*bin.size);
			contamScore+=contam;
			compltScore+=Math.round((double)bin.complt*(bin.size-contam));
			double score=Math.max(0, bin.complt-5*bin.contam);
			totalScore2+=score*score;
		}
		String compS=String.format("%.3f", 100*compltScore/totalSize);
		String contamS=String.format("%.4f", 100*contamScore/totalSize);
		String totalS=String.format("%.2f", totalScore2);
		return "Complt:\t"+compS+"\tContam:\t"+contamS+"\tTotal:\t"+totalS;
	}
	
	/** Reports statistics on clean versus contaminated bins.
	 * Categorizes bins as clean (no contamination) or dirty (some contamination). */
	public static void printCleanDirty(ArrayList<BinStats> bins) {
		long cleanBins=0, contamBins=0;
		long cleanContigs=0, contamContigs=0;
		long cleanSize=0, contamSize=0;
		long partialCleanSize=0, partialContamSize=0;
		long badContigs=0;
		for(BinStats bin : bins) {
			long contam=Math.round((double)bin.contam*bin.size);
			badContigs+=bin.badContigs;
			if(contam<1) {
				cleanBins++;
				cleanSize+=bin.size;
				cleanContigs+=bin.contigs;
			}else {
				contamBins++;
				contamSize+=bin.size;
				contamContigs+=bin.contigs;
				partialCleanSize+=(bin.size-contam);
				partialContamSize+=contam;
			}
		}
		outstream.println(QuickBin.formatString("Clean Bins", 29, cleanBins, contamBins));
		outstream.println(QuickBin.formatString("Dirty Bins", 29, contamBins, cleanBins));
		outstream.println(QuickBin.formatString("Clean Bin Bases", 29, cleanSize, contamSize));
		outstream.println(QuickBin.formatString("Dirty Bin Bases", 29, contamSize, cleanSize));
		outstream.println(QuickBin.formatString("Tainted Bases", 29, 
				partialCleanSize, cleanSize+contamSize-partialCleanSize));
		outstream.println(QuickBin.formatString("Contam Bases", 29, 
				partialContamSize, cleanSize+contamSize-partialContamSize));
		outstream.println("Bad Contigs:                 \t"+
				badContigRate(bins, badContigs, cleanContigs+contamContigs));
	}

	/** Only Bin.calcContam's per-contig labels establish a contaminated-contig count. */
	private static String badContigRate(ArrayList<BinStats> bins, long bad, long contigs){
		assert(bins!=null && bad>=0 && bad<=contigs) : "Summary counts must conserve the completed bin contigs";
		if(contigs==0){return "NA";}
		for(BinStats bin : bins){
			if(bin.truthSource!=BinObject.LABEL){return "NA";}
		}
		return String.format("%.3f", bad*100.0/contigs);
	}
	
	/**
	 * Converts bins or bin files to BinStats list with multi-threaded processing.
	 * Handles taxonomic classification, gene calling, and annotation based on flags.
	 *
	 * @param fnames List of input bin file paths, or null if using bins parameter
	 * @param bins List of Bin objects to process, or null if using fnames parameter
	 * @param minSize Minimum bin size to include
	 * @param qclade Whether to perform clade-based taxonomic classification
	 * @param call Whether to call genes on sequences
	 * @param annot Whether to apply GFF annotations
	 * @return List of BinStats objects for all processed bins
	 */
	public static ArrayList<BinStats> toBinStats(ArrayList<String> fnames, List<? extends Bin> bins,
		int minSize, boolean qclade, boolean call, boolean annot){
		return toBinStats(fnames, bins, minSize, qclade, call, annot, null, BinObject.tree, true, null);
	}

	static ArrayList<BinStats> toBinStats(ArrayList<String> fnames, List<? extends Bin> bins,
		int minSize, boolean qclade, boolean call, boolean annot, GeneModel model, TaxTree tree, boolean taxAware, GradeBins grader){
		
		if(fnames!=null) {
			for(int i=0; i<fnames.size(); i++) {
				String s=fnames.get(i);
				if("foosta".equalsIgnoreCase(FileFormat.rawExtension(s))) {fnames.set(i, null);}
			}
			Tools.condenseStrict(fnames);
		}
		
		//Do anything necessary prior to processing
		final int count=(fnames==null ? bins.size() : fnames.size());
		ArrayList<BinStats> binStats=new ArrayList<BinStats>(count);
		
		// Model k-mer sizes and offsets are process-wide. An explicit base with
		// different settings must keep those settings for every grading worker.
		if(taxAware && call && callGenes && model!=null && model!=GeneTools.pgm){
			String generic=Data.findPath("?model.pgm", false);
			try{taxAware=(generic!=null && model.hasSameGeometry(CallGenes.getPhylumPGM(null)));}
			finally{model.setStatics();}
			if(!taxAware){outstream.println("Using the supplied PGM for all bins because compatible packaged model settings are unavailable.");}
		}
		//Determine how many threads may be used
		int threads=Shared.threads();
		if(threads>16) {threads=Tools.mid(16, threads/2, 32);}
		
		//Fill a list with ProcessThreads
		ArrayList<ProcessThread> alpt=new ArrayList<ProcessThread>(threads);
		for(int i=0; i<threads; i++){
			alpt.add(new ProcessThread(fnames, bins, binStats, i, threads, minSize, qclade, call, annot, model, tree, taxAware, grader));
		}
		
		//Start the threads and wait for them to finish
		PTAccumulator pta=new PTAccumulator();
		boolean success=ThreadWaiter.startAndWait(alpt, pta);
//		assert(false) : alpt.size()+", "+binStats.size();
		if(!success){
			for(ProcessThread thread : alpt){
				if(thread.failure!=null){throw new IllegalStateException("Bin grading worker failed: "+thread.failure.getMessage(), thread.failure);}
			}
			throw new IllegalStateException("Bin grading worker failed; refusing to publish partial truth");
		}
		if(prokCCMap!=null){outstream.println("Gene-calling bins: "+pta.geneCallingBins);}
		Tools.condenseStrict(binStats);//Not really necessary, perhaps...
		
		if(runQuickClade==1 && qclade && binStats.size()>0) {
			if(cladeServer && !(taxAware && callGenes && call)) {
				System.err.print("Assigning taxonomy to "+binStats.size()+" bins with QuickClade:\t");
				Timer t=new Timer();
				ArrayList<Clade> clades=new ArrayList<Clade>(binStats.size());
				for(BinStats bs : binStats) {
					if(bs.clade!=null) {clades.add(bs.clade);}
				}
				if(!SendClade.sendAndLabel(clades)){
					throw new IllegalStateException("QuickClade classification failed. Check the server or supply a local spectra file.");
				}
				t.stopAndPrint();
			}
			for(BinStats bs : binStats) {
				if(bs.clade!=null) {
					bs.taxid=bs.clade.taxID;
					bs.lineage=bs.clade.lineage;
				}
			}
		}
		
		//Do anything necessary after processing
		return binStats;
	}

	/**
	 * Loads a single bin file as a Cluster object with constituent contigs.
	 * Parses FASTA format, calculates GC content, assigns taxonomic IDs, and applies coverage data.
	 * @param fname Path to the bin file in FASTA format
	 * @return Cluster object containing all contigs from the bin
	 */
	static Cluster loadCluster(String fname) {
		Cluster c=new Cluster(0);
		// File grading collects bases and GC here. The empty array skips tetramer
		// accumulation in Cluster.add; a QuickClade query rescans the saved bases.
		c.tetramers=new int[0];
		readFasta(fname, r -> {
			Contig a=new Contig(r.name(), r.bases, (int)r.numericID);
			for(byte b : a.bases) {
				int x=AminoAcid.baseToNumber[b];
				a.gcSum+=(x==1 || x==2) ? 1 : 0;
			}
			a.taxid=a.labelTaxid=BinObject.parseTaxID(a.name);
			String key=ContigRenamer.toShortName(a.name);
			if(camiMap!=null) {
				Integer camiTid=camiMap.get(key);
				a.labelTaxid=(camiTid==null ? 0 : camiTid.intValue());
			}
			if(covMap!=null) {
				FloatList fl=covMap.get(key);
				if(fl!=null) {
					for(int i=0; i<fl.size; i++){a.setDepth(fl.get(i), i);}
				}
			}
			c.add(a);
		});
		return c;
	}

	/** Processes the first read of each record, honoring maxReads, and checks for
	 * errors detected by the producer or decompressor before accepting the file. */
	private static void readFasta(String fname, Consumer<Read> consume){
		FileFormat ff=FileFormat.testInput(fname, FileFormat.FASTA, null, true, true);
		ConcurrentReadInputStream cris=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ff, null);
		try{
			cris.start();
			for(ListNum<Read> ln=cris.nextList(); ln!=null; ln=cris.nextList()){
				try{
					if(ln.isEmpty()){break;}
					if(verbose){outstream.println("Fetched "+ln.size()+" reads.");}
					for(Read r : ln){consume.accept(r);}
				}finally{
					cris.returnList(ln);
				}
				if(verbose){outstream.println("Returned a list.");}
			}
		}catch(RuntimeException | Error failure){
			try{closeFasta(cris, fname);}catch(RuntimeException | Error closing){
				if(closing!=failure){failure.addSuppressed(closing);}
			}
			throw failure;
		}
		closeFasta(cris, fname);
	}

	private static void closeFasta(ConcurrentReadInputStream cris, String fname){
		if(ReadWrite.closeStream(cris)){throw new IllegalStateException("Error reading FASTA input "+fname);}
	}

	/**
	 * Calculates contamination for a cluster using external quality assessment tools.
	 * Prioritizes imported prokaryote and EukCC estimates over label-based calculation.
	 * @param fname Bin filename used for lookup in quality assessment maps
	 * @param c Cluster to calculate contamination for
	 */
	static void calcContam(String fname, Cluster c) {
		fname=new File(fname).getName();
		String core=ReadWrite.stripToCore(fname);
		CCLine dummy=new CCLine(0, 0);
		final boolean useProkCC=(prokCCMap!=null);
		CCLine checkm=(useProkCC ? prokCCMap.get(core) : checkMMap==null ? null : checkMMap.get(core));
		CCLine eukcc=(eukCCMap==null ? null : eukCCMap.get(core));
//		assert((checkMMap==null) == (checkm==null)) : checkm; //Can fail, maybe bins are too small
		if(checkm==null && eukcc==null) {
			c.calcContam(sizeMap, ignoreUnknown);
			return;
		}
		if(useProkCC && checkm==null){
			//A missing ProkCC row cannot tie a real zero-completeness EukCC result.
			c.completeness=eukcc.completeness; c.contam=eukcc.contam;
			c.truthSource=BinObject.EUKCC;
			return;
		}
		if(checkm==null) {checkm=dummy;}
		if(eukcc==null) {eukcc=dummy;}
		CCLine best=(checkm.completeness>=eukcc.completeness ? checkm : eukcc);
		c.completeness=best.completeness;
		c.contam=best.contam;
		c.truthSource=checkm.completeness>=eukcc.completeness ?
			(useProkCC ? BinObject.PROKCC : BinObject.CHECKM2) : BinObject.EUKCC;
	}
	
//	static ArrayList<BinStats> toStatsST(Collection<? extends Bin> bins, int minSize) {
//		ArrayList<BinStats> list=new ArrayList<BinStats>();
//		for(Bin b : bins) {
//			if(b.size()>=minSize) {
//				BinStats bs=new BinStats(b, b.name());
//				if(runQuickClade) {
//					bs.taxid=callTax(b);
//					bs.lineage=b.lineage;
//				}
//				if(callGenes) {
//					callGenes(b, GeneTools.gCaller, bs);
//				}else if(gffMap!=null) {
//					annotate(b, gffMap, bs);
//				}
//				list.add(bs);asdf
//			}
//		}
//		return list;
//	}
	
//	static void printClusterReport(List<? extends Bin> bins, int minSize, String fname) {
//		ArrayList<BinStats> list=toBinStats(null, bins, minSize, true, true, true);
//		printClusterReport(list, minSize, fname);
//	}
	
	/**
	 * Writes comprehensive bin statistics report to tab-delimited file.
	 * All truth sources use the same columns; unavailable gene counts are NA.
	 * Bins are sorted size-descending; Num is 0-based position in that order.
	 *
	 * @param bins List of bin statistics to report
	 * @param minSize Minimum bin size threshold for inclusion
	 * @param fname Output file path, or null to skip report generation
	 * @param outPattern Output pattern used to generate bin filenames (e.g. "bins/bin_%.fa"),
	 *                   or null if bins were loaded from files (filename taken from b.filename)
	 */
	static void printClusterReport(ArrayList<BinStats> bins, int minSize, String fname, String outPattern) {
		printClusterReport(bins, minSize, fname, outPattern, 1, false);
	}

	static void printClusterReport(ArrayList<BinStats> bins, int minSize, String fname, String outPattern,
			int minContigs, boolean writeChaff) {
		printClusterReport(bins, minSize, fname, outPattern, minContigs, writeChaff, BinObject.tree==null ? null : Clade.tree);
	}

	private static void printClusterReport(ArrayList<BinStats> bins, int minSize, String fname, String outPattern,
			int minContigs, boolean writeChaff, TaxTree tree){
		if(fname==null) {return;}
		final BinOutputPaths paths=new BinOutputPaths(outPattern);
		Collections.sort(bins);
		ByteStreamWriter bsw=new ByteStreamWriter(fname, true, false, false);
		bsw.start();
		final boolean geneCountsAvailable=(callGenes || gffFile!=null || prokCCMap!=null);
		final String header="#Num\tFile\tSize\tContigs\tGC\tDepth\tMinDepth\tMaxDepth\tTaxID"
				+"\tCompleteness\tContam\tType\tSource\t16S\t18S\t23S\t5S\ttRNA\tCDS\tCDSLen\tLineage\tContig";

		bsw.println(header);
		int i=0;
		for(BinStats b : bins) {
			if(b.size>=minSize) {
				// Determine the short filename for this bin
				String file;
				if(b.filename!=null) {
					file=b.filename;
				} else if(outPattern!=null) {
					if(paths.perBin() && b.contigs<minContigs){
						file=writeChaff ? paths.chaffName() : "NA";
					}else{
						file=paths.binName(b.outputIndex>=0 ? b.outputIndex : i, b.contam, b.complt);
					}
				} else {
					file=b.name;
				}
				bsw.printt(i).printt(file).printt(b.size).printt(b.contigs);
				bsw.printt(b.gc, 3).printt(b.depth, 2);
				bsw.printt(b.minDepth, 2).printt(b.maxDepth, 2);
				bsw.printt(b.taxid);
				if(Float.isFinite(b.complt)){bsw.printt(b.complt, 5);}else{bsw.printt("NA");}
				bsw.printt(b.contam, 5).printt(b.type(useRNA));
				bsw.printt(BinObject.TRUTH_SOURCE[b.truthSource]);

				if(geneCountsAvailable) {
					printGeneCount(bsw, b.r16Scount); printGeneCount(bsw, b.r18Scount);
					printGeneCount(bsw, b.r23Scount); printGeneCount(bsw, b.r5Scount);
					printGeneCount(bsw, b.trnaCount);
					printGeneCount(bsw, b.cdsCount); printGeneCount(bsw, b.cdsLength);
				}else{bsw.print("NA\tNA\tNA\tNA\tNA\tNA\tNA\t");}

				Object lineage=(b.lineage!=null ? b.lineage : Clade.lineage(b.taxid, tree));
				bsw.printt(lineage.toString());
				bsw.println(b.contigName!=null ? b.contigName : b.name);
				i++;
			}
		}
		if(bsw.poisonAndWait()){throw new IllegalStateException("Error writing bin report "+fname);}
	}

	/** A missing imported count is unknown, not evidence that no gene was found. */
	private static void printGeneCount(ByteStreamWriter out, long count){
		if(count<0){out.printt("NA");}else{out.printt(count);}
	}
	
	/**
	 * Prints counts of unique taxa represented at each taxonomic level.
	 * Shows total, medium quality, and high quality bin counts by level.
	 * @param bins List of bin statistics (unused in current implementation)
	 * @param outstream Output stream for printing results
	 */
	private void printTaxLevels(ArrayList<BinStats> bins, PrintStream outstream) {
		outstream.println("Unique Taxa Counts:");
		outstream.println("Level         \tTotal\tMQ\tHQ");
		for(int i=TaxTree.DOMAIN; i>=TaxTree.SPECIES; i--) {
			outstream.print(Tools.padRight(TaxTree.levelToString(i), 14));
			outstream.print("\t"+levelMaps[i].size());
			outstream.print("\t"+levelMapsMQ[i].size());
			outstream.print("\t"+levelMapsHQ[i].size());
			outstream.println();
		}
	}
	
//	static void printBinQuality(List<? extends Bin> bins, int minSize, boolean useRNA, 
//			PrintStream outstream) {
//		ArrayList<BinStats> list=toBinStats(null, bins, minSize, false, useRNA, useRNA);
//		printBinQuality(list, minSize, useRNA, outstream);
//	}
	
	/**
	 * Categorizes and reports bins by quality levels (UHQ, VHQ, HQ, MQ, LQ, VLQ, HCN).
	 * Quality determination based on completeness, contamination, and optional RNA gene presence.
	 *
	 * @param bins List of bin statistics to categorize
	 * @param minSize Minimum bin size for inclusion in quality assessment
	 * @param useRNA Whether RNA gene presence is required for high quality bins
	 * @param outstream Output stream for printing quality distribution
	 */
	static void printBinQuality(ArrayList<BinStats> bins, int minSize, boolean useRNA, 
			PrintStream outstream) {
		long uhq=0, uhqINC=0, uhqCON=0;
		long vhq=0, vhqINC=0, vhqCON=0;
		long hq=0, hqINC=0, hqCON=0;
		long mq=0, mqINC=0, mqCON=0;
		long lq=0, lqINC=0, lqCON=0;
		long vlq=0, vlqINC=0, vlqCON=0;
		long hcn=0, hcnINC=0, hcnCON=0;

		long uhqSize=0;
		long vhqSize=0;
		long hqSize=0;
		long mqSize=0;
		long lqSize=0;
		long vlqSize=0;
		long hcnSize=0, unknownSize=0, unknownBins=0;
		
		for(BinStats b : bins) {
			final long size=b.size;
			final float comp=b.complt, contam=b.contam;
			final boolean rnaOK=!useRNA || (b.r16Scount>0 && b.r5Scount>0 && b.r23Scount>0 && b.trnaCount>=18);
			if(size>=minSize && !Float.isFinite(comp)){unknownBins++; unknownSize+=size; continue;}
			if(size>=minSize) {
				if(contam<0.05f && comp>0.9f && rnaOK) {
					hq++;
					hqSize+=size;
					if(comp>=0.99f && contam<=0.01f) {
						uhq++;
						uhqSize+=size;
						if(comp<1) {uhqINC++;}
						if(contam>0) {uhqCON++;}
					}else if(comp>=0.95f && contam<=0.02f) {
						vhq++;
						vhqSize+=size;
						if(comp<.99f) {vhqINC++;}
						if(contam>0.01f) {vhqCON++;}
					}else {
						if(comp<.95f) {hqINC++;}
						if(contam>0.02f) {hqCON++;}
					}
				}else if(contam<0.10f && comp>=0.5f) {
					mq++;
					mqSize+=size;
					//<= and >= (not < and >) so these exactly complement the HQ gate above, which is
					//STRICT per MIMAG (>90% complete, <5% contam).  An MQ bin at comp==0.90 or
					//contam==0.05 IS held back from HQ, but was previously flagged by neither reason.
					if(comp<=.90f) {mqINC++;}
					if(contam>=0.05f) {mqCON++;}
				}else if(contam<0.1f && comp<0.5f){
					lq++;
					lqSize+=size;
					if(comp<0.20f) {//vlq
						vlq++;
						vlqSize+=size;
						vlqINC++;
					}else {//lq, not vlq
						lqINC++;
					}
				}else {
					hcn++;
					hcnSize+=size;
					hcnCON++;
				}
			}
		}
		//Make sets inclusive
		vhq+=uhq;
		vhqSize+=uhqSize;
		
		outstream.println("Quality\tBins\tIncomp\tContam\tBases");
		outstream.println("UHQ\t"+uhq+"\t"+uhqINC+"\t"+uhqCON+"\t"+uhqSize);
		outstream.println("VHQ\t"+vhq+"\t"+vhqINC+"\t"+vhqCON+"\t"+vhqSize);
		outstream.println("HQ\t"+hq+"\t"+hqINC+"\t"+hqCON+"\t"+hqSize);
		outstream.println("MQ\t"+mq+"\t"+mqINC+"\t"+mqCON+"\t"+mqSize);
		outstream.println("LQ\t"+lq+"\t"+lqINC+"\t"+lqCON+"\t"+lqSize);
		outstream.println("VLQ\t"+vlq+"\t"+vlqINC+"\t"+vlqCON+"\t"+vlqSize);
		outstream.println("HCN\t"+hcn+"\t"+hcnINC+"\t"+hcnCON+"\t"+hcnSize);
		if(unknownBins>0){outstream.println("NA\t"+unknownBins+"\tNA\tNA\t"+unknownSize);}
		String hqm4=""+(hq+mq/4f);
		if(hqm4.endsWith(".0")) {hqm4=hqm4.substring(0, hqm4.length()-2);}
		outstream.println("HQ+MQ/4\t"+hqm4+"\t\t\t"+(hqSize+mqSize/4));
		outstream.println("HQ+MQ\t"+(hq+mq)+"\t\t\t"+(hqSize+mqSize));
	}
	
	/**
	 * Prints L90 statistics from a collection of bins.
	 * @param bins Collection of bins to analyze
	 * @param basesLoaded Total bases loaded for percentage calculations
	 */
	static void printL90FromBins(Collection<? extends Bin> bins, long basesLoaded) {
		LongList sizes=new LongList(bins.size());
		for(Bin b : bins) {
			sizes.add(b.size());
		}
		GradeBins.printL90(sizes, basesLoaded);
	}
	
	/**
	 * Prints L90 statistics from BinStats collection.
	 * @param bins Collection of bin statistics to analyze
	 * @param basesLoaded Total bases loaded for percentage calculations
	 */
	static void printL90(Collection<BinStats> bins, long basesLoaded) {
		LongList sizes=new LongList(bins.size());
		for(BinStats b : bins) {
			sizes.add(b.size);
		}
		GradeBins.printL90(sizes, basesLoaded);
	}
	
	/**
	 * Calculates and prints L/N statistics at various percentage thresholds.
	 * Reports the length and count of bins at each percentage reached, in descending size order.
	 * @param list List of sizes to analyze
	 * @param basesLoaded Total bases for percentage threshold calculations
	 */
	static void printL90(LongList list, long basesLoaded){
		final int[] pcts={1, 2, 5, 10, 15, 20, 25, 30, 40, 50, 90};
		if(basesLoaded<=0){
			for(int pct : pcts){outstream.printf("L%02d: NA\tN%02d: NA%n", pct, pct);}
			return;
		}
		final long[] cuts=new long[pcts.length];
		// Round up to the first whole base that reaches the percentage, without overflowing the product.
		final long hundreds=basesLoaded/100, remainder=basesLoaded%100;
		for(int j=0; j<pcts.length; j++){
			cuts[j]=hundreds*pcts[j]+(remainder*pcts[j]+99)/100;
		}

		list.sort();
		list.reverse();
		long prev=0, sum2=0;
		ByteBuilder bb=new ByteBuilder();

		for(int i=0; i<list.size(); i++){
			final long size=list.get(i);
			prev=sum2;
			sum2+=size;
			final int num=i+1;
			for(int j=0; j<pcts.length; j++){
				// Only the first bin whose cumulative size reaches this cutoff supplies L and N.
				if(sum2>=cuts[j] && prev<cuts[j]){
					final String label=String.format("%02d", pcts[j]);
					bb.append('L').append(label).append(": ").append(size).tab();
					bb.append('N').append(label).append(": ").append(num).nl();
				}
			}
		}

		if(swapNL){
			final char[] chars=bb.toString().toCharArray();
			for(int i=0; i<chars.length; i++){
				if(chars[i]=='L'){chars[i]='N';}
				else if(chars[i]=='N'){chars[i]='L';}
			}
			outstream.print(new String(chars));
		}else{
			outstream.print(bb);
		}
	}

	/**
	 * Creates size mapping from reference assembly file.
	 * Parses FASTA sequences, extracts taxonomic IDs, and builds taxid-to-size mapping.
	 * @param fname Path to reference assembly file in FASTA format
	 * @return IntLongHashMap mapping taxonomic IDs to total sequence lengths
	 */
	IntLongHashMap makeSizeMap(String fname) {
		IntLongHashMap map=new IntLongHashMap();
		countMap=new IntHashMap2();
		long previousReads=readsProcessed, previousBases=basesProcessed;
		FileFormat ff=FileFormat.testInput(fname, FileFormat.FASTA, null, true, true);
		if(ff.fasta()){readReferenceLengths(ff, map);}
		else{readFasta(fname, r -> addReferenceLength(map, r.id, r.length()));}
		if(totalSize==0){totalSize=basesProcessed-previousBases;}
		if(totalContigs==0){totalContigs=readsProcessed-previousReads;}
		return map;
	}

	/** The ordinary read stream filters empty FASTA records. Keep their headers
	 * so an empty sequence cannot disappear inside a nonempty assembly. */
	private void readReferenceLengths(FileFormat ff, IntLongHashMap map){
		ByteFile file=ByteFile.makeByteFile(ff);
		String header=null;
		long length=0, records=0;
		try{
			for(byte[] line=file.nextLine(); line!=null; line=file.nextLine()){
				if(line.length==0){continue;}
				if(line[0]=='>'){
					if(header!=null){addReferenceLength(map, header, length); records++;}
					if(maxReads>=0 && records>=maxReads){header=null; break;}
					int stop=line.length;
					if(Shared.TRIM_READ_DESCRIPTION){
						for(int i=1; i<stop; i++){if(Character.isWhitespace(line[i])){stop=i; break;}}
					}
					header=new String(line, 1, stop-1, java.nio.charset.StandardCharsets.ISO_8859_1);
					length=0;
				}else if(header!=null){
					for(byte base : line){if(base>' '){length++;}}
				}else if(line[0]!=';'){
					throw new IllegalArgumentException("Expected a FASTA header in "+ff.name());
				}
			}
			if(header!=null){addReferenceLength(map, header, length);}
		}finally{
			if(file.close()){throw new IllegalStateException("Error reading reference "+ff.name());}
		}
	}

	private void addReferenceLength(IntLongHashMap map, String name, long length){
		if(length==0){referenceProblem("Zero-length reference sequence "+name+" in "+ref, true, false, false);}
		readsProcessed++;
		basesProcessed+=length;
		int tid=BinObject.parseTaxID(name);
		if(tid>0 && !map.contains(tid)){taxIDsIn++;}
		map.increment(tid, length);
		countMap.increment(tid);
	}

	private synchronized void referenceProblem(String detail, boolean basesUnavailable, boolean countsUnavailable, boolean taxaUnavailable){
		missingBases|=basesUnavailable;
		missingCounts|=countsUnavailable;
		missingTaxa|=taxaUnavailable;
		String message=detail+". Supply a valid ref= or taxin=, or use noref=t to report NA for unavailable scores.";
		if(!allowMissingReference){throw new IllegalArgumentException(message);}
		if(!warnedReference){outstream.println("Warning: "+message); warnedReference=true;}
	}

	/**
	 * Loads pre-computed taxonomic size mapping from tab-delimited file.
	 * Expected format: taxID, size, contig_count per line.
	 * @param fname Path to taxonomic mapping file
	 * @return IntLongHashMap with taxonomic ID to size mappings
	 */
	private IntLongHashMap loadTaxIn(String fname) {
		LineParser1 lp=new LineParser1('\t');
		IntLongHashMap map=new IntLongHashMap();
		IntHashMap2 counts=new IntHashMap2();
		long sizeSum=0, contigSum=0, taxa=0, lineNumber=0;
		ByteFile bf=ByteFile.makeByteFile(fname, true);
		try{
			for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
				lineNumber++;
				if(line.length==0 || line[0]=='#'){continue;}
				lp.set(line);
				try{
					if(lp.terms()<3){throw new IllegalArgumentException("Expected taxID, size and contig count");}
					int tid=Integer.parseInt(lp.parseString(0));
					long size=Long.parseLong(lp.parseString(1));
					int contigs=Integer.parseInt(lp.parseString(2));
					if(size<0 || contigs<0){throw new IllegalArgumentException("Negative size or contig count");}
					if(size==0 || contigs==0){referenceProblem("Zero reference size or contig count for taxID "+tid+" in "+fname+" at line "+lineNumber, size==0, contigs==0, false);}
					sizeSum=Math.addExact(sizeSum, size);
					contigSum=Math.addExact(contigSum, contigs);
					int previous=counts.get(tid);
					counts.put(tid, previous<0 ? contigs : Math.addExact(previous, contigs));
					map.increment(tid, size);
					if(previous<0 && tid>0){taxa++;}
				}catch(IllegalArgumentException | ArithmeticException e){
					throw new IllegalArgumentException("Malformed taxin table "+fname+" at line "+lineNumber+": "+e.getMessage(), e);
				}
			}
		}catch(RuntimeException | Error failure){
			try{closeTaxIn(bf);}catch(RuntimeException | Error closing){
				if(closing!=failure){failure.addSuppressed(closing);}
			}
			throw failure;
		}
		closeTaxIn(bf);
		countMap=counts;
		taxIDsIn+=taxa;
		if(totalSize==0) {totalSize=sizeSum;}
		if(totalContigs==0) {totalContigs=contigSum;}
		return map;
	}

	private static void closeTaxIn(ByteFile bf){
		if(bf.close()){throw new IllegalStateException("Error reading taxin table "+bf.name());}
	}
	
	/**
	 * Writes taxonomic size and count mapping to tab-delimited output file.
	 * @param fname Output file path
	 * @param sizeMap Mapping of taxonomic IDs to total sizes
	 * @param countMap Mapping of taxonomic IDs to contig counts
	 */
	private void writeTaxOut(String fname, IntLongHashMap sizeMap, IntHashMap2 countMap) {
		ByteStreamWriter bsw=ByteStreamWriter.makeBSW(fname, overwrite, false, false);
		bsw.print("#taxID\tSize\tContigs\n");
		int[] tids=sizeMap.toArray();
		Arrays.sort(tids);
		for(int tid : tids) {
			bsw.print(tid).tab().print(sizeMap.get(tid)).tab().println(countMap.get(tid));
		}
		if(bsw.poisonAndWait()){throw new IllegalStateException("Error writing taxonomic size table "+fname);}
	}
	
	/*--------------------------------------------------------------*/
	
	/**
	 * Loads CheckM completeness and contamination results from file or directory.
	 * Parses quality_report.tsv file format with bin names and percentage values.
	 * @param fname Path to CheckM file or directory containing quality_report.tsv
	 * @return HashMap mapping bin names to CCLine objects with completeness/contamination data
	 */
	public static HashMap<String, CCLine> loadCheckM(String fname){
		if(fname==null) {return null;}
		File f=new File(fname);
		if(f.isDirectory()) {
			if(!fname.endsWith("/")) {fname=fname+"/";}
			fname=fname+"quality_report.tsv";
		}
		ArrayList<byte[]> lines=ByteFile.toLines(fname);
		HashMap<String, CCLine> map=new HashMap<String, CCLine>(lines.size());
		LineParser1 lp=new LineParser1('\t');
		for(byte[] line : lines) {
			lp.set(line);
			if(!lp.startsWith("Name\t")) {
				String name=ReadWrite.stripToCore(lp.parseString(0));
				float comp=lp.parseFloat(1)/100;
				float contam=lp.parseFloat(2)/100;
				comp=Tools.mid(0, 1, comp);
				contam=Tools.mid(0, 1, contam);
				assert(comp>=0 && comp<=1) : new String(line);
//				assert(contam>=0 && contam<=1) : new String(line);
//				long size=//unavailable
				CCLine cc=new CCLine(comp, contam);
				map.put(name, cc);
			}
		}
		return map;
	}

	/**
	 * Runs the shipped ProkCC client only when requested without an existing report.
	 * Its entry point returns normally and joins the report writer before parsing.
	 * A private temporary directory prevents collisions; keeptemp or verbose retains
	 * the report for inspection. The ordinary file-import path remains unchanged.
	 */
	private HashMap<String, CCLine> loadProkCCReport(){
		if(!runProkCC || prokCCFile!=null){return loadProkCC(prokCCFile);}
		if(in.isEmpty()){throw new IllegalArgumentException("prokcc requires input bins");}
		final String config=Paths.get(Data.RESOURCES(), "prokcc", "release.config").toString();
		final boolean oldVerbose=ProkObject.verbose;
		final boolean oldFma=Shared.SIMD_FMA, oldFeedForward=Shared.SIMD_FEED_FORWARD;
		Path directory=null, reportPath=null;
		try{
			final String tmp=Shared.tmpdir();
			directory=tmp==null ? Files.createTempDirectory("gradebins-prokcc-") :
				Files.createTempDirectory(Paths.get(tmp), "gradebins-prokcc-");
			reportPath=directory.resolve("prokcc.tsv");
			final String[] args={"config="+config, "in="+String.join(",", in),
				"out="+reportPath, "t="+Shared.threads(), "ow=f"};
			ProkCC.main(args);
			return loadProkCC(reportPath.toString());
		}catch(Exception e){
			throw new RuntimeException("Could not generate or import the ProkCC report for these bins", e);
		}finally{
			ProkObject.verbose=oldVerbose;
			Shared.SIMD_FMA=oldFma; Shared.SIMD_FEED_FORWARD=oldFeedForward;
			if(directory!=null){
				if(keepTemp || verbose){outstream.println("Retained ProkCC temporary directory: "+directory);}
				else{
					try{
						if(reportPath!=null){Files.deleteIfExists(reportPath);}
						Files.delete(directory);
					}catch(java.io.IOException e){
						outstream.println("Warning: could not delete ProkCC temporary directory "+directory+": "+e);
					}
				}
			}
		}
	}
	
	/**
	 * Imports fraction-valued ProkCC predictions, not reference truth or error heads.
	 * Column names come from ProkCC's #columns header; bin_id paths use the same
	 * stripToCore normalization as CheckM. Duplicate cores keep the last row;
	 * extra rows are unused and missing bins retain calcContam's ordinary fallback.
	 * A directory means prokcc.tsv. No ProkCC code or model resources are loaded.
	 */
	public static HashMap<String, CCLine> loadProkCC(String fname){
		if(fname==null){return null;}
		if(new File(fname).isDirectory()){fname=new File(fname, "prokcc.tsv").getPath();}
		final HashMap<String, CCLine> map=new HashMap<String, CCLine>();
		final ByteFile bf=ByteFile.makeByteFile(fname, true);
		final LineParser1 lp=new LineParser1('\t');
		int columns=-1, nameColumn=-1, compColumn=-1, contamColumn=-1;
		final String[] geneNames={"r16", "r18", "r23", "r5", "trna", "cds"};
		final int[] geneColumns={-1, -1, -1, -1, -1, -1};
		long lineNumber=0;
		try{
			for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
				lineNumber++;
				if(line.length==0){continue;}
				lp.set(line);
				if(line[0]=='#'){
					if(!lp.termEquals("#columns", 0)){continue;}
					if(columns>=0){throw new IllegalArgumentException("Duplicate ProkCC #columns header");}
					columns=lp.terms()-1;//The #columns token is absent from data rows.
					for(int i=1; i<lp.terms(); i++){
						for(int g=0; g<geneNames.length; g++){
							if(lp.termEquals(geneNames[g], i)){
								if(geneColumns[g]>=0){throw new IllegalArgumentException("Duplicate ProkCC count column: "+geneNames[g]);}
								geneColumns[g]=i-1;
							}
						}
						if(lp.termEquals("bin_id", i)){
							if(nameColumn>=0){throw new IllegalArgumentException("Duplicate bin_id column");}
							nameColumn=i-1;
						}else if(lp.termEquals("gene_completeness", i)){
							if(compColumn>=0){throw new IllegalArgumentException("Duplicate gene_completeness column");}
							compColumn=i-1;
						}else if(lp.termEquals("gene_contamination", i)){
							if(contamColumn>=0){throw new IllegalArgumentException("Duplicate gene_contamination column");}
							contamColumn=i-1;
						}
					}
					if(nameColumn<0 || compColumn<0 || contamColumn<0){
						throw new IllegalArgumentException("ProkCC requires bin_id, gene_completeness and gene_contamination columns");
					}
					continue;
				}
				if(columns<0 || lp.terms()!=columns){
					throw new IllegalArgumentException("ProkCC row width differs from its required #columns header");
				}
				final String name=ReadWrite.stripToCore(lp.parseString(nameColumn));
				if(name==null || name.isEmpty()){throw new IllegalArgumentException("Empty ProkCC bin_id core");}
				final float comp=prokCCFraction(lp, compColumn), contam=prokCCFraction(lp, contamColumn);
				final CCLine cc=new CCLine(comp, contam);
				cc.r16=prokCCCount(lp, geneColumns[0]); cc.r18=prokCCCount(lp, geneColumns[1]);
				cc.r23=prokCCCount(lp, geneColumns[2]); cc.r5=prokCCCount(lp, geneColumns[3]);
				cc.trna=prokCCCount(lp, geneColumns[4]); cc.cds=prokCCCount(lp, geneColumns[5]);
				map.put(name, cc);
			}
			if(columns<0){throw new IllegalArgumentException("Missing ProkCC #columns header");}
		}catch(RuntimeException e){
			throw new IllegalArgumentException("Malformed ProkCC report "+fname+" at line "+lineNumber+": "+e.getMessage(), e);
		}finally{
			if(bf.close()){throw new IllegalStateException("Error closing ProkCC report "+fname);}
		}
		return map;
	}

	/** Optional report counts are nonnegative integers; absent/NA is represented by -1. */
	private static int prokCCCount(final LineParser1 lp, final int column){
		if(column<0 || lp.termEquals("NA", column)){return -1;}
		lp.setBounds(column);
		if(lp.a()==lp.b()){throw new IllegalArgumentException("Empty ProkCC gene count");}
		int value=0;
		for(int i=lp.a(); i<lp.b(); i++){
			final int digit=lp.line()[i]-'0';
			if(digit<0 || digit>9 || value>(Integer.MAX_VALUE-digit)/10){
				throw new IllegalArgumentException("ProkCC gene counts must be nonnegative integers");
			}
			value=value*10+digit;
		}
		return value;
	}

	/** ProkCC emits decimal/scientific fractions; percentages and nonfinite values are invalid. */
	private static float prokCCFraction(final LineParser1 lp, final int column){
		assert(column>=0 && column<lp.terms()) : "The named ProkCC column must belong to the validated report row";
		lp.setBounds(column);
		//The fast byte parser does not support scientific notation and validates digits only under -ea.
		final double value=Parse.parseDoubleSlow(lp.line(), lp.a(), lp.b());
		if(!Double.isFinite(value) || value<0 || value>1){
			throw new IllegalArgumentException("ProkCC completeness/contamination must be finite fractions in [0,1]: "+value);
		}
		return (float)value;
	}

	/**
	 * Loads EukCC completeness and contamination results from file or directory.
	 * Parses eukcc.csv file format with bin names and percentage values.
	 * @param fname Path to EukCC file or directory containing eukcc.csv
	 * @return HashMap mapping bin names to CCLine objects with completeness/contamination data
	 */
	public static HashMap<String, CCLine> loadEukCC(String fname){
		if(fname==null) {return null;}
		File f=new File(fname);
		if(f.isDirectory()) {
			if(!fname.endsWith("/")) {fname=fname+"/";}
			fname=fname+"eukcc.csv";
		}
		ArrayList<byte[]> lines=ByteFile.toLines(fname);
		HashMap<String, CCLine> map=new HashMap<String, CCLine>(lines.size());
		LineParser1 lp=new LineParser1('\t');
		for(byte[] line : lines) {
			lp.set(line);
			if(!lp.startsWith("bin\tcompleteness")) {
				String name=ReadWrite.stripToCore(lp.parseString(0));
				float comp=lp.parseFloat(1)/100;
				float contam=lp.parseFloat(2)/100;
				comp=Tools.mid(0, 1, comp);
				contam=Tools.mid(0, 1, contam);
				assert(comp>=0 && comp<=1) : new String(line);
//				assert(contam>=0 && contam<=1) : new String(line);
//				long size=//unavailable
				CCLine cc=new CCLine(comp, contam);
				map.put(name, cc);
			}
		}
		return map;
	}
	
	/**
	 * Loads CAMI format taxonomic assignments from tab-delimited file.
	 * Parses contig names and taxonomic IDs while skipping comment lines.
	 * @param fname Path to CAMI format file
	 * @return HashMap mapping contig names to taxonomic IDs
	 */
	public static HashMap<String, Integer> loadCami(String fname) {
		if(fname==null) {return null;}
		LineParser1 lp=new LineParser1('\t');
		ArrayList<byte[]> lines=ByteFile.toLines(fname);
		HashMap<String, Integer> map=new HashMap<String, Integer>();
		for(byte[] line : lines) {
			if(!Tools.startsWith(line, '@')){
				lp.set(line);
				String name=lp.parseString(0);
				int taxID=lp.parseInt(2);
				map.put(name, taxID);
			}
		}
		return map;
	}
	
	/**
	 * Loads GTDB taxonomic classifications from directory or file.
	 * Looks for gtdbtk.bac120.summary.tsv and gtdbtk.ar53.summary.tsv files.
	 * @param fname Path to GTDB directory or specific summary file
	 * @return HashMap mapping genome names to Lineage objects
	 */
	public static HashMap<String, Lineage> loadGTDBDir(String fname) {
		return loadGTDBDir(fname, TaxTree.getTree());
	}

	private static HashMap<String, Lineage> loadGTDBDir(String fname, TaxTree tree){
		if(fname==null) {return null;}
		HashMap<String, Lineage> map=new HashMap<String, Lineage>();
		File f=new File(fname);
		if(f.isDirectory()) {
			if(!fname.endsWith("/") && !fname.endsWith("\\")) {fname=fname+"/";}
			String bac=fname+"gtdbtk.bac120.summary.tsv";
			String ar=fname+"gtdbtk.ar53.summary.tsv";
			int loaded=0;
			if(loadGTDBFile(bac, map, tree)) {loaded++;}
			if(loadGTDBFile(ar, map, tree)) {loaded++;}
			if(loaded==0){throw new IllegalArgumentException("Could not read either GTDB summary: "+bac+" or "+ar);}
		}else if(!loadGTDBFile(fname, map, tree)){
			throw new IllegalArgumentException("Could not read GTDB summary: "+fname);
		}
		return map;
	}
	
	/**
	 * Loads individual GTDB summary file and parses taxonomic classifications.
	 * Processes bacterial or archaeal classification results into lineage objects.
	 *
	 * @param fname Path to GTDB summary file
	 * @param map Map to populate with genome name to lineage mappings
	 * @return true if file was successfully loaded, false otherwise
	 */
	public static boolean loadGTDBFile(String fname, HashMap<String, Lineage> map) {
		return loadGTDBFile(fname, map, TaxTree.getTree());
	}

	private static boolean loadGTDBFile(String fname, HashMap<String, Lineage> map, TaxTree tree){
		if(fname==null || !new File(fname).canRead()) {return false;}
		ByteFile bf=ByteFile.makeByteFile(fname, true);
		LineParser1 lptab=new LineParser1('\t');
		LineParser1 lpsemi=new LineParser1(';');
		long lineNumber=0;
		boolean readError;
		try{
			for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()) {
				lineNumber++;
				if(line.length==0 || Tools.startsWith(line, "user_genome\tclassification")){continue;}
				GTDBLine gline=new GTDBLine(lptab.set(line), lpsemi);
				if(!map.containsKey(gline.name)){
					map.put(gline.name, gtdbLineage(gline.classification, tree));
				}
			}
		}catch(RuntimeException e){
			throw new IllegalArgumentException("Error parsing GTDB summary "+fname+" at line "+lineNumber, e);
		}finally{
			readError=bf.close();
		}
		if(readError){throw new IllegalStateException("Error reading GTDB summary "+fname);}
		return true;
	}

	/** Keeps GTDB-Tk's unclassified label in the report and counts only its stated domain, if any. */
	private static Lineage gtdbLineage(String classification, TaxTree tree){
		Lineage lineage;
		if("Unclassified".equals(classification)){lineage=new Lineage(-1, tree);}
		else if("Unclassified Bacteria".equals(classification)){lineage=new Lineage("d__Bacteria", tree);}
		else if("Unclassified Archaea".equals(classification)){lineage=new Lineage("d__Archaea", tree);}
		else{return new Lineage(classification, tree);}
		lineage.line=classification;
		return lineage;
	}
	
	
	/*--------------------------------------------------------------*/
	/*----------------          Accumulator         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Accumulator for collecting results from ProcessThread workers.
	 * Tracks overall success status across all parallel bin processing threads. */
	private static class PTAccumulator implements Accumulator<GradeBins.ProcessThread> {

		@Override
		public void accumulate(ProcessThread t) {
			success=(success && t.success);
			geneCallingBins+=t.geneCallingBins;
		}

		@Override
		public ReadWriteLock rwlock() {
			return null;
		}

		@Override
		public boolean success() {
			return success;
		}
		
		/** Flag indicating overall success of all threads */
		boolean success=true;
		long geneCallingBins=0;
	}
	
	/**
	 * Performs gene calling on bin sequences and updates statistics.
	 * Counts rRNA, tRNA, and CDS genes using the provided gene caller.
	 *
	 * @param b Bin containing sequences to analyze
	 * @param gcall GeneCaller instance for gene prediction
	 * @param bs BinStats object to update with gene counts
	 */
	static void callGenes(Bin b, GeneCaller gcall, BinStats bs) {
		ArrayList<Read> reads=new ArrayList<Read>(b.numContigs());
		for(Contig c : b) {
			reads.add(new Read(c.bases, null, c.name, c.id()));
		}
		ArrayList<Orf> orfs=gcall.callGenes(reads);
		for(Orf o : orfs) {
			if(o.is16S()) {bs.r16Scount++;}
			if(o.is18S()) {bs.r18Scount++;}
			if(o.is23S()) {bs.r23Scount++;}
			if(o.is5S()) {bs.r5Scount++;}
			if(o.isTRNA()) {bs.trnaCount++;}
			if(o.isCDS()) {
				bs.cdsCount++;
				bs.cdsLength+=o.length();
			}
		}
	}
	
	/**
	 * Annotates bin using pre-loaded GFF data to count gene features.
	 * Matches contig names to GFF entries and tallies different gene types.
	 *
	 * @param b Bin containing contigs to annotate
	 * @param map HashMap mapping contig names to GFF annotation lines
	 * @param bs BinStats object to update with annotation counts
	 */
	static void annotate(Bin b, HashMap<String, ArrayList<GffLine>> map, BinStats bs) {
//		System.err.println("Annotating "+b.name());
		for(Contig c : b) {
			String name=c.name;
			ArrayList<GffLine> lines=map.get(name);
			if(lines==null) {lines=map.get(ContigRenamer.toShortName(name));}
//			System.err.println("Found "+(lines==null ? 0 : lines.size())+" lines for "+b.name());
			if(lines==null) {continue;}
			for(GffLine line : lines) {
				final int type=line.prokType();
//				System.err.println("Type="+type);
				if(type==ProkObject.r16S) {bs.r16Scount++;}
				else if(type==ProkObject.r18S) {bs.r18Scount++;}
				else if(type==ProkObject.r23S) {bs.r23Scount++;}
				else if(type==ProkObject.r5S) {bs.r5Scount++;}
				else if(type==ProkObject.tRNA) {bs.trnaCount++;}
				else if(type==ProkObject.CDS) {
					bs.cdsCount++;
					bs.cdsLength+=line.length();
				}else {
					System.err.println("No match for "+line);
				}
			}
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** This class is static to prevent accidental writing to shared variables.
	 * It is safe to remove the static modifier. */
	static class ProcessThread extends Thread {
		
		/**
		 * Constructs ProcessThread for parallel bin processing.
		 *
		 * @param fnames_ List of all input filenames, or null if using bins_
		 * @param bins_ List of Bin objects to process, or null if using fnames_
		 * @param binStats_ Shared list to store processed bin statistics
		 * @param tid_ Thread ID for this worker
		 * @param threads_ Total number of worker threads
		 * @param minSize_ Minimum bin size for inclusion
		 * @param qclade_ Whether to perform clade classification
		 * @param call_ Whether to call genes
		 * @param annot_ Whether to apply annotations
		 */
		ProcessThread(List<String> fnames_, List<? extends Bin> bins_,
			ArrayList<BinStats> binStats_, int tid_, int threads_,
				int minSize_, boolean qclade_, boolean call_, boolean annot_, GeneModel model){
			this(fnames_, bins_, binStats_, tid_, threads_, minSize_, qclade_, call_, annot_, model, BinObject.tree, true, null);
		}

		private ProcessThread(List<String> fnames_, List<? extends Bin> bins_, ArrayList<BinStats> binStats_,
				int tid_, int threads_, int minSize_, boolean qclade_, boolean call_, boolean annot_,
				GeneModel model, TaxTree tree, boolean taxAware_, GradeBins grader_){
			gradingTree=tree;
			taxAware=taxAware_;
			grader=grader_;
			fnames=fnames_;
			bins=bins_;
			binStats=binStats_;
			tid=tid_;
			threads=threads_;
			
			minSize=minSize_;
			qclade=qclade_;
			call=call_;
			annot=annot_;
			
			if(callGenes && model==null){model=GeneTools.gradingModel(null);}
			baseModelT=model;
			gCallerT=(callGenes ? CallGenes.makeGeneCaller(baseModelT) : null);
		}
		
		@Override
		public void run(){
			try{gradeBins(); success=true;}
			catch(RuntimeException | Error e){failure=e;}
		}

		private void gradeBins(){
			final int count=(fnames==null ? bins.size() : fnames.size());
			if(classifyBeforeCalling()){
				// Keep a bounded batch of bases per worker while the classifier supplies
				// the phyla. Each bin is loaded and classified once.
				ArrayList<Bin> batch=new ArrayList<Bin>();
				int first=tid;
				long bases=0;
				for(int i=tid; i<count; i+=threads){
					Bin b=loadBin(i);
					batch.add(b);
					bases+=b.size();
					if(batch.size()>=32 || bases>=4000000){
						gradeServerBatch(first, batch);
						batch.clear();
						bases=0;
						first=i+threads;
					}
				}
				if(!batch.isEmpty()){gradeServerBatch(first, batch);}
			}else{
				for(int i=tid; i<count; i+=threads){gradeBin(i, loadBin(i));}
			}
		}

		private boolean classifyBeforeCalling(){
			return runQuickClade==1 && qclade && cladeServer && taxAware && callGenes && call;
		}

		private Bin loadBin(int index){
			return fnames==null ? bins.get(index) : loadCluster(fnames.get(index));
		}

		private void gradeServerBatch(int first, ArrayList<Bin> batch){
			ArrayList<Clade> queries=new ArrayList<Clade>(batch.size());
			for(Bin b : batch){
				if(b.size()>=minSize){queries.add(b.toClade());}
			}
			if(!queries.isEmpty() && !SendClade.sendAndLabel(queries)){
				throw new IllegalStateException("QuickClade classification failed. Check the server or supply a local spectra file.");
			}
			for(int i=0; i<batch.size(); i++){gradeBin(first+i*threads, batch.get(i));}
		}

		private void gradeBin(int i, Bin b){
			BinStats bs=processBin(fnames==null ? null : fnames.get(i), b);
			if(bs==null){return;}
			if(fnames==null){bs.outputIndex=i;}
			// Workers write disjoint indices. The lock protects growth of the shared list.
			synchronized(binStats){
				while(binStats.size()<=i){binStats.add(null);}
				binStats.set(i, bs);
			}
		}

		private BinStats processBin(String fname, Bin b) {
			if(fname!=null) {
				calcContam(fname, (Cluster)b);
				if(grader!=null && (b.truthSource==BinObject.LABEL || b.truthSource==BinObject.NONE) && sizeMap.get(b.taxid)<=0){
					boolean absent=!sizeMap.contains(b.taxid);
					grader.referenceProblem("No positive reference length for taxID "+b.taxid+" in bin "+fname, true, absent, absent);
					b.completeness=Float.NaN;
				}
			}
			if(b.size()<minSize) {return null;}
			processed++;
			if(runQuickClade==1 && qclade && !classifyBeforeCalling()) {
				b.toClade();
				if(cladeIndex!=null) {cladeIndex.setFromBest(b.clade);}
			}
//			assert(false) : runQuickClade+", "+qclade+", "+b.clade;
			BinStats bs=new BinStats(b, fname==null ? b.name() : ReadWrite.stripToCore(fname));
			bs.contigName=b.name();
			if(fname!=null) {bs.filename=new java.io.File(fname).getName();}

			final CCLine imported=(prokCCMap==null ? null : prokCCMap.get(ReadWrite.stripToCore(fname==null ? b.name() : fname)));
			final boolean covered=(imported!=null && imported.hasMimagCounts());
			boolean annotated=false;
			if(callGenes && call && !covered) {
				setPhylumPGM(b, bs.name);
				callGenes(b, gCallerT, bs);
				geneCallingBins++; annotated=true;
			}
			else if(!covered && gffMap!=null && annot) {annotate(b, gffMap, bs); annotated=true;}
			if(imported!=null){imported.copyGeneCounts(bs, annotated);}
			else if(prokCCMap!=null && !annotated){
				bs.r16Scount=bs.r18Scount=bs.r23Scount=bs.r5Scount=bs.trnaCount=bs.cdsCount=-1;
				bs.cdsLength=-1;
			}
			return bs;
		}

		/**
		 * Switches this thread's GeneCaller to the bin's phylum-specific PGM when
		 * taxonomy is available (clade from QuickClade, or a labeled taxid), for
		 * more accurate gene calling, especially tRNAs. A bin without a resolved
		 * taxon uses the base model with which this worker started.
		 */
		private void setPhylumPGM(Bin b, String binName) {
			if(!taxAware || gCallerT==null){return;}
			final int tid=(b.clade!=null && b.clade.taxID>0 ? b.clade.taxID : b.taxid>0 ? b.taxid : b.labelTaxid);
			TaxNode pn=(tid>0 && gradingTree!=null ? gradingTree.getNodeAtLevel(tid, TaxTree.PHYLUM) : null);
			String phylum=(pn!=null && pn.level==TaxTree.PHYLUM ? pn.name : null);
			Lineage lineage=(grader==null || grader.gtdbMap==null ? null : grader.gtdbMap.get(binName));
			if(b.clade!=null && b.clade.lineage!=null){
				String name=phylumName(b.clade.lineage);
				if(name!=null){phylum=name;}
			}
			if(lineage!=null){
				TaxNode node=lineage.nodes[TaxTree.PHYLUM];
				String name=(node==null ? phylumName(lineage.line) : node.name);
				if(name!=null){phylum=name;}
			}
			if(java.util.Objects.equals(phylum, lastPhylum)){return;}
			GeneModel selected=baseModelT;
			String path=(phylum==null ? null : Data.findPath("?pgm_"+phylum+".pgm", false));
			if(path!=null && new File(path).isFile()){
				selected=CallGenes.getPhylumPGM(phylum);
				if(!baseModelT.hasSameGeometry(selected)){
					throw new IllegalArgumentException("The phylum model and base PGM use different k-mer settings. Use taxaware=f to grade with the base model alone.");
				}
			}
			gCallerT.setPGM(selected);
			lastPhylum=phylum;
		}

		private static String phylumName(String lineage){
			if(lineage==null){return null;}
			for(String field : lineage.split(";")){
				field=field.trim();
				if(field.startsWith("p__") && field.length()>3){return field.substring(3);}
			}
			return null;
		}

		/** Phylum of the PGM currently loaded in gCallerT */
		private String lastPhylum=null;
		
		/** List of input filenames to process */
		private final List<String> fnames;
		/** List of Bin objects to process */
		private final List<? extends Bin> bins;
		/** Shared list for storing processed bin statistics */
		private final ArrayList<BinStats> binStats;
		/** Thread ID for stride-based file assignment */
		private final int tid;
		/** Total number of processing threads */
		private final int threads;
		/** Thread-local GeneCaller instance for gene annotation */
		private final GeneCaller gCallerT;
		private final GeneModel baseModelT;
		private final boolean taxAware;
		private final GradeBins grader;
		private final TaxTree gradingTree;
		
		/** Minimum bin size for inclusion */
		private final int minSize;
		/** Whether to perform clade classification */
		private final boolean qclade;
		/** Whether to call genes */
		private final boolean call;
		/** Whether to apply annotations */
		private final boolean annot;
		
		/** Count of bins processed by this thread */
		int processed=0;
		/** Bin-level calls actually made; imported complete MIMAG counts must bypass this path. */
		long geneCallingBins=0;
		Throwable failure;
		boolean success=false;
		
	}
	
	/*--------------------------------------------------------------*/
	
	/** Container for completeness and contamination values from quality assessment tools.
	 * Used to store results from CheckM, EukCC, and similar bin quality evaluators. */
	private static class CCLine {
		
		/**
		 * Creates CCLine with completeness and contamination values.
		 * @param completeness_ Completeness fraction (0.0-1.0)
		 * @param contam_ Contamination fraction (0.0-1.0)
		 */
		CCLine(float completeness_, float contam_) {
			this(completeness_, contam_, -1);
		}
		
		/**
		 * Creates CCLine with completeness, contamination, and size values.
		 * @param completeness_ Completeness fraction (0.0-1.0)
		 * @param contam_ Contamination fraction (0.0-1.0)
		 * @param size_ Bin size in bases, or -1 if unknown
		 */
		CCLine(float completeness_, float contam_, long size_) {
			completeness=completeness_;
			contam=contam_;
			size=size_;
			assert(completeness>=0 && completeness<=1) : completeness;
			assert(contam>=0 && contam<=1) : contam;
			assert(size>0 || size==-1);
		}
		
		/** Returns string representation of size, completeness, and contamination.
		 * @return Comma-separated values string */
		public String toString() {return size+", "+completeness+", "+contam;}
		
		/** Bin size in bases, or -1 if not specified */
		long size=-1;
		/** Completeness fraction from 0.0 to 1.0 */
		float completeness=-1;
		/** Contamination fraction from 0.0 to 1.0 */
		float contam=-1;
		/** Optional imported gene counts; -1 means absent or explicitly unavailable. */
		int r16=-1, r18=-1, r23=-1, r5=-1, trna=-1, cds=-1;

		boolean hasMimagCounts(){return r16>=0 && r23>=0 && r5>=0 && trna>=0;}

		/** Import only known quantities over real annotations; otherwise preserve unknown values. */
		void copyGeneCounts(BinStats bs, boolean annotated){
			if(r16>=0 || !annotated){bs.r16Scount=r16;}
			if(r18>=0 || !annotated){bs.r18Scount=r18;}
			if(r23>=0 || !annotated){bs.r23Scount=r23;}
			if(r5>=0 || !annotated){bs.r5Scount=r5;}
			if(trna>=0 || !annotated){bs.trnaCount=trna;}
			if(cds>=0 || !annotated){bs.cdsCount=cds; bs.cdsLength=-1;}
			//No exact CDS-length column exists: never pair imported CDS counts with another caller's lengths.
		}
		
	}
	
	/*--------------------------------------------------------------*/
	
	/** List of input bin file paths */
	private ArrayList<String> in=new ArrayList<String>();
	/** Path to input taxonomic mapping file */
	private String taxIn=null;
	private boolean allowMissingReference=false, warnedReference=false;
	private boolean explicitSize=false, missingBases=false, missingCounts=false, missingTaxa=false;
	private boolean taxAware=true;
	/** Path to output taxonomic mapping file */
	private String taxOut=null;
	/** Path to taxonomic data file (input or output) */
	private String tax=null;
	/** Path to reference assembly file */
	private String ref=null;
	/** Base model for this invocation's gene-calling workers. */
	private final GeneModel baseModel;
	/** Tree used by this standalone grading invocation for counts, lineage and worker phylum lookup. */
	private final TaxTree gradingTree;
	/** Path for bin size histogram output */
	private String hist=null;
	/** Path for contamination histogram output */
	private String contamHist=null;
	/** Path for completeness vs contamination plot output */
	private String ccplot=null;
	/** Path to CheckM results file or directory */
	private String checkMFile=null;
	/** Path to an existing ProkCC fraction-valued report; does not invoke gene calling. */
	private String prokCCFile=null;
	/** Invoke ProkCC on these bins when no report path was supplied. */
	private boolean runProkCC=false;
	/** Retain an internally generated ProkCC report for inspection. */
	private boolean keepTemp=false;
	/** Path to EukCC results file or directory */
	private String eukCCFile=null;
	/** Path to CAMI format taxonomic assignments file */
	private String camiFile=null;
	/** Path to GTDB taxonomic classification file or directory */
	private String gtdbFile=null;
	/** Path to coverage data file */
	private static String cov=null;
	/** Path to GFF annotation file */
	private static String gffFile=null;
	/** Path to IMG contig mapping file */
	private static String imgMapFile=null;
	/** Whether to use clade server for taxonomic classification */
	static boolean cladeServer=true;
	/** Map from contig names to GFF annotation lines */
	private static HashMap<String, ArrayList<GffLine>> gffMap;
	/** Map from contig names to coverage values */
	private static HashMap<String, FloatList> covMap;
	
	/** Path for detailed cluster report output */
	private String report=null;
	/** List of bin sizes for L90 calculations */
	private LongList sizes=new LongList();
	/** List of processed bin statistics */
	private ArrayList<BinStats> bins=new ArrayList<BinStats>();
	/** Total contamination score across all bins */
	private double contamScore=0;
	/** Total completeness score across all bins */
	private double compltScore=0;
	/** Minimum bin size threshold for inclusion in analysis */
	private int minSize=1;
	/** Exclude unlabeled sequence from label-based truth, without removing it from bins. */
	private static boolean ignoreUnknown=false;
	/** Whether to use multi-threaded loading */
	private boolean loadMT=true;

	/** Map from taxonomic IDs to total sequence sizes */
	private	static IntLongHashMap sizeMap;
	/** Map from taxonomic IDs to contig counts */
	private	static IntHashMap2 countMap;
	/** Map from bin names to CheckM completeness/contamination results */
	private static HashMap<String, CCLine> checkMMap;
	/** Imported ProkCC predictions keyed by bin filename core, independent of caller state. */
	private static HashMap<String, CCLine> prokCCMap;
	/** Map from bin names to EukCC completeness/contamination results */
	private static HashMap<String, CCLine> eukCCMap;
	/** Map from contig names to CAMI taxonomic assignments */
	private static HashMap<String, Integer> camiMap;
//	private static HashMap<String, GTDBLine> gtdbMap;
	/** Map from genome names to GTDB taxonomic lineages */
	private HashMap<String, Lineage> gtdbMap;

	/** Arrays of maps counting taxa at each taxonomic level */
	private IntHashMap2[] levelMaps;
	/** Arrays of maps counting high-quality taxa at each taxonomic level */
	private IntHashMap2[] levelMapsHQ;
	/** Arrays of maps counting medium-quality taxa at each taxonomic level */
	private IntHashMap2[] levelMapsMQ;

	/** Whether to perform taxonomic classification using clade analysis
	 * 1=true, 0=false, -1=unset */
	static int runQuickClade=-1;
	/** Index for clade-based taxonomic classification */
	private static CladeIndex cladeIndex=null;
	/** Whether to use taxonomic tree for lineage analysis */
	static boolean useTree=false;
	
	/** Whether to perform gene calling on bin sequences */
	static boolean callGenes=false;
	/** Whether RNA genes are required for high-quality bin designation */
	static boolean useRNA=false;
	/** Swap N50/L50 */
	static boolean swapNL=false;
	
	/*--------------------------------------------------------------*/
	
	/** Maximum number of reads/contigs to process, or -1 for unlimited */
	private static long maxReads=-1;
	/** Count of contigs processed */
	private long readsProcessed=0, basesProcessed=0;
	/** Total size of all sequences in the assembly */
	private long totalSize=0, totalContigs=0;
	/** Number of unique taxonomic IDs in input data */
	private long taxIDsIn=0;
	/** Whether to overwrite existing output files */
	boolean overwrite=true;
	/** Whether processing completed successfully */
	static boolean success=true;
	
	/*--------------------------------------------------------------*/
	
	/** Output stream for printing results */
	private static java.io.PrintStream outstream=System.err;
	/** Whether to print verbose debugging information */
	public static boolean verbose=false;
	
}
