package bin;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.util.ArrayList;
import java.util.Collections;
import java.util.concurrent.locks.ReadWriteLock;
import java.util.concurrent.locks.ReentrantReadWriteLock;

import bin.binmap.BinMap2;
import bin.binmap.Key;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import map.IntHashMap2;
import map.IntLongHashMap;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import prok.GeneCaller;
import shared.KillSwitch;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import sketch.DisplayParams;
import sketch.Sketch;
import stream.ConcurrentReadInputStream;
import stream.ConcurrentReadOutputStream;
import stream.Read;
import structures.ListNum;
import tax.TaxTree;
import template.Accumulator;
import template.ThreadWaiter;
import tracker.ReadStats;

/**
 * Prototype for metagenome contig binning.
 * 
 * @author Brian Bushnell
 * @date December 6, 2024
 *
 */
public class QuickBin extends BinObject implements Accumulator<QuickBin.ProcessThread> {
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Code entrance from the command line.
	 * @param args Command line arguments
	 */
	public static void main(String[] args){
		try{
			//Start a timer immediately upon code entrance.
			Timer t=new Timer();

			//Create an instance of this class
			QuickBin x=new QuickBin(args);

			//Run the object.  An uncaught exception on this (main) thread only kills
			//main; a background producer thread (e.g. ByteFile2's async reader) can
			//outlive it, blocked forever on a full queue since nothing calls close()
			//on it, silently hanging the JVM for the rest of the walltime limit
			//(JGI incident, 2026-08-31: AssertionError in DataLoader.loadCovFile hung
			//3 days). Force a hard VM exit on any escaping Throwable so a crash is
			//always loud and immediate, never a multi-day hang.
			x.process(t);

			//Close the print stream if it was redirected
			Shared.closeStream(BinObject.outstream);
		}catch(Throwable e){
			KillSwitch.throwableKill(e);
		}
	}
	
	/**
	 * Constructor.
	 * @param args Command line arguments
	 */
	public QuickBin(String[] args){
		
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		
		//Set shared static variables prior to parsing
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());
		
		GradeBins.CladeOptions cladeOptions=new GradeBins.CladeOptions();
		{//Parse the arguments
			Binner.resetSampleSettings();
			Oracle.emitTP=Oracle.emitTN=Oracle.emitFP=Oracle.emitFN=true;
			loader=new DataLoader(outstream);
			binner=new Binner(outstream);
			final Parser parser=parse(args, cladeOptions);
			loader.collectDepthVectors=depthVectorsOut!=null;
			loader.collectFeatureVectors=vectorOut!=null;
			Parser.processQuality();
			
			overwrite=ReadStats.overwrite=parser.overwrite;
			append=ReadStats.append=parser.append;

			outPattern=parser.out1;
			extout=parser.extout;
		}

		printStepwiseCC&=validation;
		GeneTools.quiet=true;
		loader.checkInput(true);
		checkFileExistence(); //Ensure files can be read and written
		
		BinObject.tree=(sketchContigs || sketchClusters || sketchOutput || GradeBins.useTree) ? BinObject.loadTree() : null;
		final int minSketchSize=(sketchContigs || sketchClusters ? 2000 : 50000);
		sketcher=(sketchContigs || sketchClusters || sketchOutput) ? new BinSketcher(16, minClusterSize) : null;
		binner.sketcher=loader.sketcher=sketcher;
		Sketch.defaultParams.format=DisplayParams.FORMAT_JSON;
		KmerProb.load();
		
		GradeBins.loadStuff(cladeOptions, report!=null);
	}
	
	/*--------------------------------------------------------------*/
	/*----------------    Initialization Helpers    ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Parse arguments from the command line */
	private Parser parse(String[] args, GradeBins.CladeOptions cladeOptions){
		originalArgs=args.clone();
		
		//Create a parser object
		Parser parser=new Parser();
		
		//Set any necessary Parser defaults here
		//parser.foo=bar;
		GeneCaller.useIDAligner=true;
		
		//Parse each argument
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			
			//Break arguments into their constituent parts, in the form of "a=b"
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(b!=null && b.equalsIgnoreCase("null")){b=null;}
			
			if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(a.equals("loud")){
				loud=Parse.parseBoolean(b);
			}
			
			else if(a.equals("vectorout")){
				vectorOut=b;
			}else if(a.equals("depthvectors") || a.equals("depthvectorsout")){
				depthVectorsOut=b;
			}else if(a.equals("dvprob") || a.equals("depthvectorprob")){
				depthVectorProbability=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("emitTP")){
				Oracle.emitTP=parseEmitFlag(a, b);
			}else if(a.equalsIgnoreCase("emitTN")){
				Oracle.emitTN=parseEmitFlag(a, b);
			}else if(a.equalsIgnoreCase("emitFP")){
				Oracle.emitFP=parseEmitFlag(a, b);
			}else if(a.equalsIgnoreCase("emitFN")){
				Oracle.emitFN=parseEmitFlag(a, b);
			}else if(a.equalsIgnoreCase("minEmitSize")){
				Oracle.minEmitSize=Parse.parseIntKMG(b);
			}else if(a.equalsIgnoreCase("maxEmitSize")){
				Oracle.maxEmitSize=Parse.parseIntKMG(b);
			}else if(a.equalsIgnoreCase("negativeEmitProb")){
				Oracle.negativeEmitProb=Double.parseDouble(b);
			}
			
			else if(a.equals("sizehist")){
				sizeHist=b;
			}else if(a.equals("report") || a.equals("result") || a.equals("results")){
				report=b;
			}else if(a.equalsIgnoreCase("writeChaff") || a.equalsIgnoreCase("chaff")){
				writeChaff=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("chaffext")){
				if(b!=null && b.endsWith(".gz")) {
					b=b.substring(0, b.length()-3);
					BinOutputPaths.gzipChaff=true;
				}
				BinOutputPaths.chaffExt=b;
			}else if(a.equalsIgnoreCase("writethreads")) {
				writeThreads=Integer.parseInt(b);
			}else if(a.equals("gz") || a.equals("gzip")) {
				BinOutputPaths.gzipBins=BinOutputPaths.gzipChaff=Parse.parseBoolean(b);
			}else if(a.equals("gzipbins") || a.equals("gzipclusters")) {
				BinOutputPaths.gzipBins=Parse.parseBoolean(b);
			}else if(a.equals("gzipchaff")) {
				BinOutputPaths.gzipChaff=Parse.parseBoolean(b);
			}else if(a.equals("appendcluster") || a.equals("chaffnums")) {
				APPEND_CLUSTER_NUMBER=Parse.parseBoolean(b);
			}
			
			else if(a.equalsIgnoreCase("maxsamples")) {
				SamLoader3.MAX_SAMPLES=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("maxconcurrentfiles") || a.equalsIgnoreCase("concurrentfiles")
					|| a.equalsIgnoreCase("readthreads")) {
				SamLoader3.MAX_CONCURRENT_FILES=Integer.parseInt(b);
			}
			
			else if(a.equals("clusterbytax") || a.equals("clusterbytaxid")){
				clusterByTaxid=Parse.parseBoolean(b);
			}else if(a.equals("refine") || a.equals("refineclusters")){
				refineClusters=Parse.parseBoolean(b);
			}else if(a.equals("residue") || a.equals("processresidue")){
				processResidue=Parse.parseBoolean(b);
			}else if(a.equals("recluster") || a.equalsIgnoreCase("reclusterClusters")){
			    reclusterClusters=Parse.parseBoolean(b);
			}else if(a.equals("purify") || a.equalsIgnoreCase("purifyClusters")){
				purifyClusters=Parse.parseBoolean(b);
			}else if(a.equals("fuse") || a.equalsIgnoreCase("fuseclusters")){
				fuseClusters=Parse.parseBoolean(b);
			}else if(a.equals("entropy") || a.equals("calcentropy")){
				SpectraCounter.calcEntropy=Parse.parseBoolean(b);
			}else if(a.equals("fastentropy") || a.equals("calcentropyfast")){
				SpectraCounter.calcEntropyFast=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("16S") || a.equalsIgnoreCase("call16S")){
				SpectraCounter.call16S=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("18S") || a.equalsIgnoreCase("call18S")){
				SpectraCounter.call18S=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("ssu") || a.equalsIgnoreCase("callssu")){
				SpectraCounter.call16S=SpectraCounter.call18S=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("ssuid") || a.equalsIgnoreCase("minssuid")){
				Oracle.minSSUID=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("hhmult")){
				Oracle.hhMult=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("cagamult")){
				Oracle.cagaMult=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("loadthreads")){
				SpectraCounter.loadThreadsOverride=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("comparethreads")){
				Binner.compareThreadsOverride=Integer.parseInt(b);
			}else if(a.equals("strandedness") || a.equals("calcstrandedness")){
				SpectraCounter.calcStrandedness=Parse.parseBoolean(b);
			}else if(a.equals("entropyk")){
				SpectraCounter.entropyK=Integer.parseInt(b);
			}else if(a.equals("entropywindow")){
				SpectraCounter.entropyWindow=Integer.parseInt(b);
			}else if(a.equals("aligner") || a.equals("idaligner")){
				GeneCaller.useIDAligner=(b==null || !("f".equals(b) || "false".equals(b)));
				if(GeneCaller.useIDAligner) {idaligner.Factory.setType(b);}
			}
			
			else if(cladeOptions.parse(a, b)){
				// Applied after parsing by GradeBins.loadStuff.
			}else if(a.equalsIgnoreCase("tocladefast")){
				Bin.TO_CLADE_FAST=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("taxaware")){
				taxAware=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("pgm")){
				pgmFile=b;
			}else if(a.equalsIgnoreCase("callgenes")){
				GradeBins.callGenes=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("usetree")){
				GradeBins.useTree=Parse.parseBoolean(b);
			}
			
			else if(a.equalsIgnoreCase("sketchcontigs")){
				sketchContigs=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("sketchclusters") || a.equalsIgnoreCase("sketchbins")){
				sketchClusters=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("sketchoutput") || a.equalsIgnoreCase("sketch")){
				sketchOutput=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("sketchall")){
				sketchClusters=sketchContigs=sketchOutput=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("density")){
				float f=Float.parseFloat(b);
				if(f<1) {sketchDensity=f;}
				else {sketchDensity=1/f;}
				
			}else if(a.equals("sketchbulk") || a.equalsIgnoreCase("sketchinbulk") || a.equals("bulk")){
				sketchInBulk=Parse.parseBoolean(b);
			}else if(a.equals("sketchsectionsize")){
				BinSketcher.sectionSize=Tools.mid(1, Integer.parseInt(b), 10000);
			}else if(a.equals("quant") || a.equals("quantize") || a.equals("quantizer")){
				BinObject.setQuant(Tools.max(1, Integer.parseInt(b)));
			}
			
			else if(a.equals("mincluster") || a.equals("minclustersize") || a.equals("mcs")){
				minClusterSize=Parse.parseIntKMG(b);
			}else if(a.equals("mincontigs")){
				minContigsPerCluster=Parse.parseIntKMG(b);
			}else if(a.equals("validate") || a.equals("validation")){
				validation=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("printStepwiseCC") || a.equals("printcc")){
				printStepwiseCC=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("followEdges1") || a.equals("e1")){
				followEdge1Passes=(Tools.startsWithDigit(b) ? Integer.parseInt(b) :
					Parse.parseBoolean(b) ? 4 : 0);
			}else if(a.equalsIgnoreCase("followEdges2") || a.equals("e2") || a.equals("followEdges")){
				followEdge2Passes=(Tools.startsWithDigit(b) ? Integer.parseInt(b) :
					Parse.parseBoolean(b) ? 4 : 0);
			}else if(a.equalsIgnoreCase("edgestringency1")){
				edgeStringency1=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("edgestringency2") || a.equalsIgnoreCase("edgestringency")){
				edgeStringency2=Float.parseFloat(b);
			}else if(Strictness.parseStrictness(arg, a, b)>=0){
				strictnessMult=Strictness.parseStrictness(arg, a, b);
			}
			
			else if(a.equals("covout") || a.equals("outcov")) {
				covOut=b;
			}
			
			else if(a.equals("parse_flag_goes_here")){
				long fake_variable=Parse.parseKMG(b);
				//Set a variable here
			}else if(binner.parse(arg, a, b)){
				//do nothing
			}else if(Key.parse(arg, a, b)){
				//do nothing
			}else if(SimilarityMeasures.parse(arg, a, b)){
				//do nothing
			}else if(loader.parse(arg, a, b)){
				//do nothing
			}else if(parser.parse(arg, a, b)){//Parse standard flags in the parser
				//do nothing
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
			}
		}

		//maxnrate is a shared flag with a tool-specific default; unset (negative) keeps QuickBin's 0.75.
		//Read tools default to 1 (no-op), but poly-N contigs carry no binning signal, so QuickBin drops them.
		SpectraCounter.maxNRate=(parser.maxNRate>=0 ? parser.maxNRate : SpectraCounter.maxNRate);

		return parser;
	}
	
	/**
	 * Parses an emit flag, rejecting a filename passed where a boolean belongs.
	 * These select which comparison types are emitted; the destination is 'vectorout'.
	 * Without this guard, 'emitfp=fp.tsv' reaches Boolean.parseBoolean, which returns
	 * false for anything but "true", so it silently DISABLES the emission it was meant
	 * to enable - no vectors, no error, exit 0.
	 *
	 * @param a Flag name, for the message
	 * @param b Flag value
	 * @return The parsed boolean
	 */
	private static boolean parseEmitFlag(String a, String b){
		assert(b==null || b.indexOf('.')<0) : "The "+a+" flag is a boolean, not a filename; "
			+"emitted vectors are written to vectorout=.  Saw "+a+"="+b;
		return Parse.parseBoolean(b);
	}

	/**
	 * Reprocesses original arguments to update binner and loader configurations.
	 * Updates network cutoff thresholds and prints final threshold settings.
	 * Called after initial binning setup to apply dynamic parameter adjustments.
	 */
	private void reprocessArgs() {
		for(int i=0; i<originalArgs.length; i++){
			String arg=originalArgs[i];
			
			//Break arguments into their constituent parts, in the form of "a=b"
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(b!=null){
				binner.parse(arg, a, b);
				loader.parse(arg, a, b);
			}
		}
		//Nets load independently (DataLoader:319-321), so any can be null alone; guard each (cf Oracle:51-53).
		if(net0small!=null) {net0small.cutoff=Binner.netCutoff_small;}
		if(net0mid!=null) {net0mid.cutoff=Binner.netCutoff_mid;}//[bin/QuickBin#001] FIXED: guard was net0small
		if(net0large!=null) {net0large.cutoff=Binner.netCutoff_large;}//[bin/QuickBin#001] FIXED: guard was net0small
		binner.printThresholds();
	}
	
	/** Checks overwrite permission for a combined output file. */
	private void checkFileExistence(){
		//Ensure output files can be written
		BinOutputPaths paths=new BinOutputPaths(outPattern);
		String o=paths.perBin() ? null : paths.pattern;
		if(!Tools.testOutputFiles(overwrite, append, false, o)){
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output file "+o+"\n");
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Runs the clustering phases that collect training vectors. */
	private BinMap2 clusterContigs(Timer t2, IntLongHashMap sizeMap){
		ArrayList<Bin> binList=null;
		if(followEdge1Passes>0 && loader.makePairGraph) {
			t2.start();
			outstream.println("Following Edges:");
			assert(isValid(contigList, false));
			int sum=0;
			Oracle oracle=new Oracle(edgeStringency1, 2);
			long merges=binner.followEdges(contigList, contigList, oracle);
			sum+=merges;
			for(int i=1; i<followEdge1Passes && merges>0; i++) {
				binList=Binner.toBinList(contigList, 0);
				merges=binner.followEdges(contigList, binList, oracle);
				sum+=merges;
			}
			assert(binList==null ? isValid(contigList, true) : isValid(binList, false));
			if(merges>0) {
				binList=Binner.toBinList(contigList, 0);
			}
			t2.stop("Merged "+sum+" bins:   ");
			fastComparisonsEdge+=oracle.fastComparisons;
			midComparisonsEdge+=oracle.trimerComparisons;
			slowComparisonsEdge+=oracle.slowComparisons;
			netComparisonsEdge+=oracle.netComparisons;
		}
		
		long fastComp=0, slowComp=0;
		BinMap2 binMap=binner.makeBinMap(contigList, binList);
		assert(binMap.isValid());
		binList=null;
		fastComparisonsCreate+=(binner.fastComparisons.get()-fastComp);
		slowComparisonsCreate+=(binner.slowComparisons.get()-slowComp);
		if(printStepwiseCC) {printCC(binMap.contigList, 10000, sizeMap);}
		if(loud) {outstream.println("Clusters: "+binMap.countClusters());}
		
		if(refineClusters) {
			fastComp=binner.fastComparisons.get();
			slowComp=binner.slowComparisons.get();
			binner.refineBinMap(binMap);
			assert(binMap.isValid());
			fastComparisonsRefine+=(binner.fastComparisons.get()-fastComp);
			slowComparisonsRefine+=(binner.slowComparisons.get()-slowComp);
			if(printStepwiseCC) {printCC(binMap.contigList, 10000, sizeMap);}
			if(loud) {outstream.println("Clusters: "+binMap.countClusters());}
		}
		
		if(followEdge2Passes>0 && loader.makePairGraph) {
			fastComp=(binner.fastComparisons.get());
			slowComp=(binner.slowComparisons.get());
			t2.start();
			outstream.println("Following Edges:");
			long merges=100, sum=0;
			assert(isValid(contigList, true));
			Oracle oracle=new Oracle(edgeStringency2, 2);
			for(int i=0; i<followEdge2Passes && merges>1; i++) {
//				assert(isValid(contigList, true));
				binList=Binner.toBinList(contigList, 0);
//				assert(isValid(binList, false));
				merges=binner.followEdges(contigList, binList, oracle);
				sum+=merges;
			}
			t2.stop("Merged "+sum+" bins:   ");
			if(sum>0) {
				binMap.clear(true);
				binList=Binner.toBinList(contigList, 0);
				assert(isValid(binList, false));
				binMap.addAll(binList, Binner.minSizeToMerge);
			}
			fastComparisonsEdge+=oracle.fastComparisons;
			midComparisonsEdge+=oracle.trimerComparisons;
			slowComparisonsEdge+=oracle.slowComparisons;
			netComparisonsEdge+=oracle.netComparisons;
			if(printStepwiseCC) {printCC(binMap.contigList, 10000, sizeMap);}
			if(loud) {outstream.println("Clusters: "+binMap.countClusters());}
		}
		
		if(processResidue) { 
			fastComp=(binner.fastComparisons.get());
			slowComp=(binner.slowComparisons.get());
			int removedResidue=binner.processResidue(binMap, Binner.residueStringency, 
					TaxTree.SPECIES, true, true, binner.residueRange);
			fastComparisonsResidue+=(binner.fastComparisons.get()-fastComp);
			slowComparisonsResidue+=(binner.slowComparisons.get()-slowComp);
			if(removedResidue>1) {
				fastComp=binner.fastComparisons.get();
				slowComp=binner.slowComparisons.get();
				//it would be best to have a bigger compare size limit for residue prior to this
				//Possibly do this in 2 passes, with range +0 and +2
				//Cross-class [verified by grep]: QuickBin:481/485 are the ONLY read-sites of Binner.runPassF/runPassG
				//(Binner merely parses+declares them). So F (default false) + G (default true) ARE functional post-residue
				//refine toggles, NOT vestigial — only runPassC is truly never-read. removedThisPhase is intentionally
				//discarded (F/G are terminal refine phases; nothing downstream gates on their count).
				if(binner.runPassF) {
					int removedThisPhase=binner.refinePhase(binMap, 
							"f", 0.9f, -1, true, true, binner.baseRange, Binner.minSizeToMerge, binner.basePasses+0);
				}
				if(binner.runPassG) {
					int removedThisPhase=binner.refinePhase(binMap, 
							"g", 1.0f, -1, true, true, binner.baseRange+2, Binner.minSizeToMerge, binner.basePasses+1);
				}
			}
			fastComparisonsRefine+=(binner.fastComparisons.get()-fastComp);
			slowComparisonsRefine+=(binner.slowComparisons.get()-slowComp);
			if(printStepwiseCC) {printCC(binMap.contigList, 10000, sizeMap);}
			if(loud) {outstream.println("Clusters: "+binMap.countClusters());}
		}
		
//		if(fuseClusters) {
//			long fused=99999, total=0;
//			for(int i=0; i<4 && fused>1; i++) {
//				ArrayList<Bin> bins=Binner.toBinList(contigList, Binner.fuseLowerLimit);
//				Collections.sort(bins);
//				fused=binner.fuse(contigList, bins, Binner.fuseStringency);
//				total+=fused;
//			}
//			if(total>0) {
//				binMap.clear(true);
//				binList=Binner.toBinList(contigList, 0);
//				assert(isValid(binList, false));
//				binMap.addAll(binList, Binner.minSizeToMerge);
//			}
//			System.err.println("Fused "+total+" clusters.");
//			if(printStepwiseCC) {printCC(binMap.contigList, 10000, sizeMap);}
//		}
		
		if(fuseClusters) {
			long fused=99999, total=0;
			for(int i=0; i<4 && fused>1; i++) {
				binMap.clear(false);
				ArrayList<Bin> bins=Binner.toBinList(contigList, Binner.fuseLowerLimit);
				for(int j=0; j<bins.size(); j++) {
					if(bins.get(j).size()>Binner.fuseUpperLimit2) {bins.set(j, null);}
				}
				Tools.condense(bins);
				Collections.sort(bins);
				binMap.addAll(bins, Binner.fuseLowerLimit);
				fused=binner.fuse(contigList, binMap, bins, Binner.fuseStringency, (5+i)/2);//2,3,3,4
				total+=fused;
			}
//			if(total>0) {//No!  Always needs restoration!
				binMap.clear(true);
				binList=Binner.toBinList(contigList, 0);
				assert(isValid(binList, false));
				binMap.addAll(binList, Binner.minSizeToMerge);
//			}
			System.err.println("Fused "+total+" clusters.");
			if(printStepwiseCC) {printCC(binMap.contigList, 10000, sizeMap);}
			if(loud) {outstream.println("Clusters: "+binMap.countClusters());}
		}
		
		return binMap;
	}

	/** Loads input, clusters contigs and writes the requested outputs. */
	void process(Timer t){

		Timer t2=new Timer();

		//CLEVER [verified in-file]: a coarse-to-fine binning cascade — load -> followEdges1 -> makeBinMap ->
		//refineBinMap -> followEdges2 -> processResidue(+F/G) -> fuse -> recluster -> purify. Flags gate the optional stages.
		//The comparison counters for refinement, residue and purification use a before-snapshot
		//and an (after-before) delta. The edge phases in clusterContigs use a fresh local Oracle so their counts
		//stay separate from binner's. (the ProcessThread read-loop below is unused.)
		contigList=loader.loadData();
		assert(isValid(contigList, false));
		if(covOut!=null){DataLoader.writeCov(covOut, contigList, loader.numDepths, outstream, overwrite, append);}
		loader.trimEdges(contigList, Binner.maxEdges, Binner.minEdgeWeight, Binner.reciprocalEdges);
//		System.err.println("Thresholds:");
//		binner.printThresholds();
//		binner.setSamples(loader.numDepths, strictnessMult);
		binner.setSamples(samplesEquivalent, strictnessMult);
		Key.setType(DataLoader.flatMode ? 0 : Math.min(loader.numDepths, samplesEquivalent), contigList.size());
//		System.err.println("Thresholds:");
//		binner.printThresholds();
		reprocessArgs();
//		System.err.println("Thresholds:");
//		binner.printThresholds();
//		assert(false);

		IntLongHashMap sizeMap=loader.sizeMap;
//		@SuppressWarnings("unchecked")
//		ArrayList<? extends Bin> bins=(ArrayList<Contig>) contigList.clone();
//		if(clusterByTaxid) {
//			bins=binner.clusterByTaxid(bins);
//		}

		Timer ct=new Timer(outstream);
		BinMap2 binMap;
		Oracle.dvProb=depthVectorProbability;
		FileFormat depthFormat=trainingFormat(depthVectorsOut);
		if(append && depthFormat!=null && depthFormat.name().indexOf('|')>=0){
			if(!depthFormat.raw()){
				throw new IllegalArgumentException("Cannot append compressed depth vectors with '|' in the path: "+depthFormat.name());
			}
			// Raw output writes this spelling regardless of the name supplied by the caller.
			depthFormat=trainingFormat(depthFormat.name().replace('|', '_'));
		}
		Oracle.dvHeaderWritten=append && hasDepthVectorData(depthFormat);
		// Oracle.emitVector writes #dims with the first vector, when the width is known.
		// Reset the flag so another run in this JVM writes its own header.
		Oracle.dimsHeaderWritten=false;
		try(TrainingOutput depth=new TrainingOutput(depthFormat);
			TrainingOutput features=new TrainingOutput(trainingFormat(vectorOut))){
			Oracle.dvWriter=depth.writer;
			Oracle.bsw=features.writer;
			binMap=clusterContigs(t2, sizeMap);
		}finally{
			Oracle.dvWriter=null;
			Oracle.bsw=null;
		}

		long fastComp, slowComp;
		if(reclusterClusters) {
			t2.start();
			outstream.println("Reclustering clusters:");
			fastComp=(binner.fastComparisons.get());
			slowComp=(binner.slowComparisons.get());
			int split=binner.recluster(binMap, 
					Binner.purifyStringency, 10000);
			fastComparisonsPurify+=(binner.fastComparisons.get()-fastComp);
			slowComparisonsPurify+=(binner.slowComparisons.get()-slowComp);
			
//			if(split>0) {
//				binMap.clear(true);
//				binList=Binner.toBinList(contigList, 0);
//				assert(isValid(binList, false));
//				binMap.addAll(binList, Binner.minSizeToMerge);
//			}
			
			t2.stop("Split "+split+" clusters:   ");
			if(printStepwiseCC) {printCC(binMap.contigList, 10000, sizeMap);}
			if(loud) {outstream.println("Clusters: "+binMap.countClusters());}
		}
		
		if(purifyClusters) {
			t2.start();
			outstream.println("Purifying clusters:");
			fastComp=(binner.fastComparisons.get());
			slowComp=(binner.slowComparisons.get());
			int purified=binner.purify(binMap, 
					Binner.purifyStringency, binner.baseRange+4, minClusterSize, Tools.min(minClusterSize/2, 20000));
			fastComparisonsPurify+=(binner.fastComparisons.get()-fastComp);
			slowComparisonsPurify+=(binner.slowComparisons.get()-slowComp);
			t2.stop("Removed "+purified+" contigs:   ");
			if(printStepwiseCC) {printCC(binMap.contigList, 10000, sizeMap);}
			if(loud) {outstream.println("Clusters: "+binMap.countClusters());}
		}
		ct.stop();
		
		t2.stop();
		ArrayList<Cluster> bins=binMap.toList(true);
		Collections.sort(bins);
//		assert(isValid(bins, false));
		
		if(sketchOutput) {
			System.err.println("Sketching output.");
			sketcher.sketch(bins, true);
		}
		
		long cleanBins=0, cleanSize=0, partialCleanSize=0;
		long contamBins=0, contamSize=0, partialContamSize=0;
		double contamScore=0;
		double compltScore=0;
		long sizeOverLimit=0, binsOverLimit=0;
		long contigsOverLimit=0, badContigsOverLimit=0;
		IntHashMap2 tidBins=new IntHashMap2();
		
//		t2.start();
//		System.err.print("Calculating statistics.");
		for(Bin b : bins) {
			if(b.size()<minClusterSize) {continue;}
			if(validation) {b.calcContam(sizeMap);}
			long contam=(int)(b.size()*b.contam);
			compltScore+=((b.size()-contam)*b.completeness);
			contamScore+=(b.size()*b.contam);
			if(contam>0) {
				contamBins++;
				contamSize+=b.size();
				partialContamSize+=contam;
				partialCleanSize+=(b.size()-contam);
			}else {
				cleanBins++;
				cleanSize+=b.size();
			}
			if(b.size()>=minClusterSize) {
				sizeOverLimit+=b.size();
				binsOverLimit++;
				contigsOverLimit+=b.numContigs();
				if(b.labelTaxid>0) {tidBins.increment(b.labelTaxid);}
				badContigsOverLimit+=b.badContigs;
			}
		}
//		t2.stopAndPrint();
		
//		System.err.println("\nFinal clusters:");
//		for(int i=0; i<bins.size(); i++) {
//			Bin a=bins.get(i);
//			if(a.size()>=4000 || a.numContigs()>1){
//				System.out.println(a.toBytes());
//			}
//			if(a.size()<1000 || i>=4) {break;}
//		}
		
		t2.start();
		ArrayList<BinStats> stats=GradeBins.toBinStats(null, bins, minClusterSize, true, true, true,
				GradeBins.gradingModel(pgmFile), BinObject.tree, taxAware, null);
		if(loud) {outstream.println("Bins: "+stats.size());}
		t2.stop("Analyzing bins:");
		if(report!=null) {GradeBins.printClusterReport(stats, minClusterSize, report, outPattern, minContigsPerCluster, writeChaff);}
		
		if(writeThreads<2) {
			ClusterWriter cw=new ClusterWriter(outstream, writeChaff, loud, overwrite, append);
			cw.outputClusters(outPattern, sizeHist, bins, minClusterSize, minContigsPerCluster, binner, loader);
		}else {
			ClusterWriter2 cw=new ClusterWriter2(outstream, writeChaff, loud, 
				overwrite, append, writeThreads, true);
			cw.outputClusters(outPattern, sizeHist, bins, minClusterSize, minContigsPerCluster, binner, loader);
		}
		
		if(verbose){outstream.println("Finished; closing streams.");}
		
		//Report timing and results
		outstream.println();
		t.stop("Total Time:");

		long totalComp=binner.slowComparisons.get();
		fastComp=binner.fastComparisons.get();
		long midComp=binner.trimerComparisons.get();
		long tetComp=binner.tetramerComparisons.get();
		long netComp=binner.netComparisons.get();
		float scps=(totalComp/(float)ct.elapsed)*1000000000;
		float fcps=(fastComp/(float)ct.elapsed)*1000000000;
		float mcps=(midComp/(float)ct.elapsed)*1000000000;
		float tcps=(tetComp/(float)ct.elapsed)*1000000000;
		float ncps=(netComp/(float)ct.elapsed)*1000000000;
		if(loud) {
			outstream.println("Initial Fast Comparisons: \t"+fastComparisonsCreate);
			outstream.println("Initial Slow Comparisons: \t"+slowComparisonsCreate);
			outstream.println("Grid Fast Comparisons:    \t"+fastComparisonsRefine);
			outstream.println("Grid Slow Comparisons:    \t"+slowComparisonsRefine);
			outstream.println("Edge Fast Comparisons:    \t"+fastComparisonsEdge);
			outstream.println("Edge Slow Comparisons:    \t"+slowComparisonsEdge);
			outstream.println("Residue Fast Comparisons: \t"+fastComparisonsResidue);
			outstream.println("Residue Slow Comparisons: \t"+slowComparisonsResidue);
			outstream.println("Purify Fast Comparisons:  \t"+fastComparisonsPurify);
			outstream.println("Purify Slow Comparisons:  \t"+slowComparisonsPurify);
		}
		outstream.println("Total Fast Comparisons:   \t"+fastComp+" \t"+Tools.padKMB((long)fcps, 0)+" cps");
		outstream.println("Total Mid Comparisons:    \t"+midComp+" \t"+Tools.padKMB((long)mcps, 0)+" cps");
		outstream.println("Total Slow Comparisons:   \t"+tetComp+" \t"+Tools.padKMB((long)tcps, 0)+" cps");
		outstream.println("Total Net Comparisons:    \t"+netComp+" \t"+Tools.padKMB((long)ncps, 0)+" cps");
		outstream.println("Total Index Lookups:      \t"+binMap.hashLookups()+" \t"+
			binMap.hashLookupsValid()+" valid");
		outstream.println();

		if(validation && loud) {
			outstream.println(formatString("Good Merges Follow", 29, binner.goodMergesFollow, binner.badMergesFollow));
			outstream.println(formatString("Bad Merges Follow", 29, binner.badMergesFollow, binner.goodMergesFollow));
			outstream.println(formatString("Bad Merge Size Follow", 29, binner.badMergeSizeFollow, binner.goodMergeSizeFollow));
			outstream.println(formatString("Good Merges Create", 29, binner.goodMergesCreate, binner.badMergesCreate));
			outstream.println(formatString("Bad Merges Create", 29, binner.badMergesCreate, binner.goodMergesCreate));
			outstream.println(formatString("Bad Merge Size Create", 29, binner.badMergeSizeCreate, binner.goodMergeSizeCreate));
			outstream.println(formatString("Good Merges Refine", 29, binner.goodMergesRefine, binner.badMergesRefine));
			outstream.println(formatString("Bad Merges Refine", 29, binner.badMergesRefine, binner.goodMergesRefine));
			outstream.println(formatString("Bad Merge Size Refine", 29, binner.badMergeSizeRefine, binner.goodMergeSizeRefine));
			outstream.println(formatString("Good Merges Residue", 29, binner.goodMergesResidue, binner.badMergesResidue));
			outstream.println(formatString("Bad Merges Residue", 29, binner.badMergesResidue, binner.goodMergesResidue));
			outstream.println(formatString("Bad Merge Size Residue", 29, binner.badMergeSizeResidue, binner.goodMergeSizeResidue));
			outstream.println();
			outstream.println(formatString("Clean Bins", 29, cleanBins, contamBins));
			outstream.println(formatString("Dirty Bins", 29, contamBins, cleanBins));
			outstream.println(formatString("Clean Bin Bases", 29, cleanSize, contamSize));
			outstream.println(formatString("Dirty Bin Bases", 29, contamSize, cleanSize));
			outstream.println(formatString("Tainted Bases", 29, partialCleanSize, cleanSize+contamSize-partialCleanSize));
			outstream.println(formatString("Contam Bases", 29, partialContamSize, cleanSize+contamSize-partialContamSize));
			outstream.println();
		}

//		outstream.println("Sequence Recovery:           \t"+
//				String.format("%.3f", sizeOverLimit*100.0/loader.basesLoaded));
//		outstream.println("Contig Recovery:             \t"+
//				String.format("%.3f", contigsOverLimit*100.0/loader.contigsLoaded));
//
//		if(validation) {
//			outstream.println("Bad Contigs:                 \t"+
//					String.format("%.3f", badContigsOverLimit*100.0/contigsOverLimit));
//			outstream.println("Genomes Represented:         \t"+
//					String.format("%.3f", (tidBins.size())*100.0/sizeMap.size()));
//			outstream.println("Completeness Score:          \t"+
//					String.format("%.3f", 100*compltScore/loader.basesLoaded));
//			outstream.println("Contamination Score:         \t"+
//					String.format("%.4f", 100*contamScore/loader.basesLoaded));
//		}
//		outstream.println();
//		
		
		if(loud && validation) {
			outstream.println();
			GradeBins.printCleanDirty(stats);
		}
		
		GradeBins.printL90(stats, loader.basesLoaded);
		
		outstream.println();
		GradeBins.printScore(stats, loader.basesLoaded, loader.contigsLoaded, sizeMap.size(), validation);
		
		if(validation) {
			outstream.println();
			GradeBins.printBinQuality(stats, minClusterSize, false, outstream);
		}
		
		//Throw an exception of there was an error in a thread
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}
	
	private FileFormat trainingFormat(String path){
		return FileFormat.testOutput(path, FileFormat.TEXT, 0, 0, true, overwrite, append, false);
	}

	/** Check the decoded content so appending to an empty gzip member writes a header. */
	private static boolean hasDepthVectorData(FileFormat format){
		if(format==null || format.stdio()){return false;}
		final String path=format.name();
		File file=new File(path);
		if(!file.isFile() || file.length()==0){return false;}
		if(format.raw()){return true;}
		try(InputStream in=ReadWrite.getInputStream(path, false, false)){
			return in.read()!=-1;
		}catch(IOException e){
			throw new RuntimeException("Could not read depth-vector output before appending: "+path, e);
		}
	}

	/** Start an optional training writer and surface buffered write failures on close. */
	private static final class TrainingOutput implements AutoCloseable {
		TrainingOutput(FileFormat format){
			writer=ByteStreamWriter.makeBSW(format);
		}
		@Override
		public void close(){
			if(writer!=null && writer.poisonAndWait()){
				throw new RuntimeException("Error writing training vectors to "+writer.fname);
			}
		}
		final ByteStreamWriter writer;
	}

	/**
	 * Prints clustering completeness and contamination statistics.
	 * Converts contigs to bins and calculates quality scores for validation.
	 *
	 * @param contigs List of contigs to analyze
	 * @param minSize Minimum size threshold for bin inclusion
	 * @param sizeMap Mapping of taxonomic IDs to genome sizes
	 */
	static void printCC(ArrayList<Contig> contigs, int minSize, IntLongHashMap sizeMap) {
		ArrayList<Bin> bins=Binner.toBinList(contigs, minSize);
		String s=GradeBins.toScoreString(bins, minSize, sizeMap);
		outstream.println(s);
	}
	
	/**
	 * Formats statistics strings with consistent padding and percentages.
	 * Creates aligned output for comparison statistics display.
	 *
	 * @param term Description label for the statistic
	 * @param len Minimum length for term padding
	 * @param a Primary count value
	 * @param b Secondary count value for percentage calculation
	 * @return Formatted string with term, count, and percentage
	 */
	static String formatString(String term, int len, long a, long b) {
		float pct=a*100f/(a+b);
		while(term.length()<len) {term=term+" ";}
		String apad=Long.toString(a);
		while(apad.length()<12) {apad+=" ";}
		return(term+"\t"+apad+"\t"+String.format("%.3f%%", pct));
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	
	
	/*--------------------------------------------------------------*/
	/*----------------       Thread Management      ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Spawn process threads.
	 * NOTE [verified]: dead template scaffolding (forked from A_SampleByteFileMT). process() does all work directly via
	 * loader/binner and never calls spawnThreads(); the ProcessThread read-loop and processReadPair()'s TODO-throw (937)
	 * are unreachable. accumulate()/success() (819,824) are the CORRECT Accumulator convention but unused. Cleanup-only. */
	private void spawnThreads(final ConcurrentReadInputStream cris, final ConcurrentReadOutputStream ros){
		
		//Do anything necessary prior to processing
		
		//Determine how many threads may be used
		final int threads=Shared.threads();
		
		//Fill a list with ProcessThreads
		ArrayList<ProcessThread> alpt=new ArrayList<ProcessThread>(threads);
		for(int i=0; i<threads; i++){
			alpt.add(new ProcessThread(cris, ros, i));
		}
		
		//Start the threads and wait for them to finish
		boolean success=ThreadWaiter.startAndWait(alpt, this);
		errorState|=!success;
		
		//Do anything necessary after processing
		
	}
	
	@Override
	public final void accumulate(ProcessThread pt){
		synchronized(pt) {
//			readsProcessed+=pt.readsProcessedT;
//			basesProcessed+=pt.basesProcessedT;
//			readsOut+=pt.readsOutT;
//			basesOut+=pt.basesOutT;
			errorState|=(!pt.success);
		}
	}
	
	@Override
	public final boolean success(){return !errorState;}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** This class is static to prevent accidental writing to shared variables.
	 * It is safe to remove the static modifier. */
	static class ProcessThread extends Thread {
		
		//Constructor
		/**
		 * Constructs a ProcessThread for parallel read processing.
		 * @param cris_ Input stream for reading data
		 * @param ros_ Output stream for writing results
		 * @param tid_ Unique thread identifier
		 */
		ProcessThread(final ConcurrentReadInputStream cris_, final ConcurrentReadOutputStream ros_, final int tid_){
			cris=cris_;
			ros=ros_;
			tid=tid_;
		}
		
		//Called by start()
		@Override
		public void run(){
			//Do anything necessary prior to processing
			
			//Process the reads
			processInner();
			
			//Do anything necessary after processing
			
			//Indicate successful exit status
			success=true;
		}
		
		/** Iterate through the reads */
		void processInner(){
			
			//Grab the first ListNum of reads
			ListNum<Read> ln=cris.nextList();

			//As long as there is a nonempty read list...
			while(ln!=null && ln.size()>0){
//				if(verbose){outstream.println("Fetched "+reads.size()+" reads.");} //Disabled due to non-static access
				
				processList(ln);
				
				//Notify the input stream that the list was used
				cris.returnList(ln);
//				if(verbose){outstream.println("Returned a list.");} //Disabled due to non-static access
				
				//Fetch a new list
				ln=cris.nextList();
			}

			//Notify the input stream that the final list was used
			if(ln!=null){
				cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
			}
		}
		
		/**
		 * Processes a batch of reads from the input stream.
		 * Validates reads, tracks statistics, and filters based on processing results.
		 * @param ln List container holding reads to process
		 */
		void processList(ListNum<Read> ln){

			//Grab the actual read list from the ListNum
			final ArrayList<Read> reads=ln.list;
			
			//Loop through each read in the list
			for(int idx=0; idx<reads.size(); idx++){
				final Read r1=reads.get(idx);
				final Read r2=r1.mate;
				
				//Validate reads in worker threads
				if(!r1.validated()){r1.validate(true);}
				if(r2!=null && !r2.validated()){r2.validate(true);}

				//Track the initial length for statistics
				final int initialLength1=r1.length();
				final int initialLength2=r1.mateLength();

				//Increment counters
				readsProcessedT+=r1.pairCount();
				basesProcessedT+=initialLength1+initialLength2;
				
				{
					//Reads are processed in this block.
					boolean keep=processReadPair(r1, r2);
					
					if(!keep){reads.set(idx, null);}
					else{
						readsOutT+=r1.pairCount();
						basesOutT+=r1.pairLength();
					}
				}
			}

			//Output reads to the output stream
			if(ros!=null){ros.add(reads, ln.id);}
		}
		
		/**
		 * Process a read or a read pair.
		 * @param r1 Read 1
		 * @param r2 Read 2 (may be null)
		 * @return True if the reads should be kept, false if they should be discarded.
		 */
		boolean processReadPair(final Read r1, final Read r2){
			throw new RuntimeException("TODO: Implement this method."); //TODO
//			return true;
		}

		/** Number of reads processed by this thread */
		protected long readsProcessedT=0;
		/** Number of bases processed by this thread */
		protected long basesProcessedT=0;
		
		/** Number of reads retained by this thread */
		protected long readsOutT=0;
		/** Number of bases retained by this thread */
		protected long basesOutT=0;
		
		/** True only if this thread has completed successfully */
		boolean success=false;
		
		/** Shared input stream */
		private final ConcurrentReadInputStream cris;
		/** Shared output stream */
		private final ConcurrentReadOutputStream ros;
		/** Thread ID */
		final int tid;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Primary output file path; should contain % symbol for bins */
	private String outPattern=null;
	/** Whether to write small clusters to a separate chaff file */
	private boolean writeChaff=false;
	private int writeThreads=4;
	
	/** Override output file extension */
	private String extout=null;
	
	/** Output file path for coverage data */
	private String covOut=null;
	/** Output file path for feature vectors */
	private String vectorOut=null;
	/** Depth-predictor instrumentation output (depthvectors=); corpus for fitting the fused depth sub-oracle */
	private String depthVectorsOut=null;
	private float depthVectorProbability=0.2f;
	/** Output file path for bin size histogram */
	private String sizeHist=null;
	/** Output file path for cluster quality report */
	private String report=null;
	private String pgmFile=null;
	private boolean taxAware=true;
	
	/** List of loaded contigs for binning */
	private ArrayList<Contig> contigList;
	
	/** Whether to perform initial clustering by taxonomic ID */
	boolean clusterByTaxid=false;
	/** Whether to perform grid-based cluster refinement */
	boolean refineClusters=true;
	/** Whether to process residual unclustered contigs */
	boolean processResidue=true;
	/** Whether to recluster existing clusters for improvement */
	boolean reclusterClusters=false;
	/** Whether to remove contaminating contigs from clusters */
	boolean purifyClusters=true;
	/** Whether to merge compatible clusters together */
	boolean fuseClusters=true;
	/** Number of passes for initial edge-following clustering */
	int followEdge1Passes=0;
	/** Number of passes for secondary edge-following clustering */
	int followEdge2Passes=5;
	/** Stringency threshold for initial edge-following phase */
	float edgeStringency1=0.25f;
	/** Stringency threshold for secondary edge-following phase */
	float edgeStringency2=1.1f;
	
	/** Multiplier for clustering strictness (lower values = more strict) */
	float strictnessMult=1f;
	
	/*--------------------------------------------------------------*/

//	/** Number of reads processed */
//	protected long readsProcessed=0;
//	/** Number of bases processed */
//	protected long basesProcessed=0;
//
//	/** Number of reads retained */
//	protected long readsOut=0;
//	/** Number of bases retained */
//	protected long basesOut=0;

	/** Count of clusters written to output */
	private long clustersWritten=0;
	/** Count of contigs written to output */
	private long contigsWritten=0;
	/** Count of bases written to output */
	private long basesWritten=0;
	
	/** Data loader for reading input contigs and coverage information */
	private DataLoader loader;
	/** Clustering engine for binning contigs into genome-level groups */
	private Binner binner;
	

	/** Count of fast comparisons during initial clustering */
	private long fastComparisonsCreate=0, slowComparisonsCreate=0;
	/** Count of fast comparisons during cluster refinement */
	private long fastComparisonsRefine=0, slowComparisonsRefine=0, netComparisonsRefine=0;
	/** Count of fast comparisons during edge-following phases */
	private long fastComparisonsEdge=0, midComparisonsEdge=0, slowComparisonsEdge=0, netComparisonsEdge=0;
	/** Count of fast comparisons during residue processing */
	private long fastComparisonsResidue=0, slowComparisonsResidue=0;
	/** Count of fast comparisons during cluster purification */
	private long fastComparisonsPurify=0, slowComparisonsPurify=0;
	
	
	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/

//	private final Timer phaseTimer=new Timer();
	
	/** Sketching engine for MinHash signatures of contigs and clusters */
	private final BinSketcher sketcher;
	
	@Override
	public final ReadWriteLock rwlock() {return rwlock;}
	/** Read-write lock for thread-safe operations */
	private final ReadWriteLock rwlock=new ReentrantReadWriteLock();
	/** Original command-line arguments for reprocessing */
	private String[] originalArgs;
	
	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Print verbose messages */
	public static boolean verbose=false;
	/** True if an error was encountered */
	public boolean errorState=false;
	/** Overwrite existing output files */
	private boolean overwrite=true;
	/** Append to existing output files */
	private boolean append=false;
	
}
