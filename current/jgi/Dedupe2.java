package jgi;

import java.io.File;
import java.io.PrintStream;
import java.io.Serializable;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.PriorityQueue;
import shared.Random;
import java.util.concurrent.atomic.AtomicIntegerArray;

import align2.BandedAligner;
import dna.AminoAcid;
import fileIO.ByteFile1;
import fileIO.ByteFile2;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import fileIO.TextStreamWriter;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.KillSwitch;
import shared.Timer;
import shared.Tools;
import shared.TrimRead;
import sort.ReadComparator;
import sort.ReadComparatorID;
import sort.ReadComparatorName;
import sort.ReadLengthComparator;
import sort.ReadQualityComparator;
import stream.ConcurrentCollectionReadInputStream;
import stream.ConcurrentGenericReadInputStream;
import stream.ConcurrentReadInputStream;
import stream.ConcurrentReadOutputStream;
import stream.FASTQ;
import stream.FastaReadInputStream;
import stream.FastqReadInputStream;
import stream.Read;
import structures.ListNum;
import structures.LongM;
import tracker.ReadStats;

/** Deduplicates DNA sequences and optionally detects containments and overlap clusters.
 * For nucleotide mode, {@link Dedupe#main(String[])} selects this implementation
 * when raw {@code nam}/{@code numaffixmaps} arguments request more than two affix maps.
 * Sequence-merging hooks are unfinished. Configuration changes process-wide settings.
 * @author Brian Bushnell
 * @date Jul 18, 2013
 */
public final class Dedupe2{
	
	/** Program entry point for sequence deduplication.
	 * @param args Command-line arguments */
	public static void main(String[] args){
		int rbl0=Shared.bufferLen();
		Shared.setBufferLen(16);
		
		Dedupe2 dd=new Dedupe2(args);
		dd.process();
		
		Shared.setBufferLen(rbl0);
		
		//Close the print stream if it was redirected
		Shared.closeStream(outstream);
	}
	
	/**
	 * Constructs a Dedupe2 instance with command-line arguments.
	 * Parses parameters for input/output files, clustering options,
	 * similarity thresholds, and processing modes.
	 * @param args Command-line arguments array
	 */
	public Dedupe2(String[] args){

		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), true);
			args=pp.args;
			outstream=pp.outstream;
		}
		
		ReadWrite.ZIPLEVEL=2;
		ReadWrite.USE_UNPIGZ=ReadWrite.USE_PIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());
		Read.TO_UPPER_CASE=true;
		
		boolean setMcsfs=false;
		int bandwidth_=-1;
		int k_=31;
		int subset_=0, subsetCount_=1;
		boolean ascending=false;
		Parser parser=new Parser();
		
		for(int i=0; i<args.length; i++){

			final String arg=args[i];
			String[] split=arg.split("=");
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			
			if(Parser.parseZip(arg, a, b)){
				//do nothing
			}else if(Parser.parseCommonStatic(arg, a, b)){
				//do nothing
			}else if(Parser.parseQuality(arg, a, b)){
				//do nothing
			}else if(Parser.parseFasta(arg, a, b)){
				//do nothing
			}else if(parser.parseQTrim(arg, a, b)){
				//do nothing
			}else if(parser.parseInterleaved(arg, a, b)){
				//do nothing
			}else if(a.equals("in") || a.equals("in1")){
				assert(b!=null) : "Bad parameter: "+arg;
				if(b.indexOf(',')>=0 && !new File(b).exists()){
					in1=b.split(",");
				}else{
					in1=new String[]{b};
				}
			}else if(a.equals("in2")){
				assert(b!=null) : "Bad parameter: "+arg;
				if(b.indexOf(',')>=0 && !new File(b).exists()){
					in2=b.split(",");
				}else{
					in2=new String[]{b};
				}
			}else if(a.equals("out")){
				out=b;
			}else if(a.equals("clusterfilepattern") || a.equals("pattern")){
				clusterFilePattern=b;
				assert(clusterFilePattern==null || clusterFilePattern.contains("%")) : "pattern must contain the % symbol.";
			}else if(a.equals("outbest")){
				outbest=b;
			}else if(a.equals("outd") || a.equals("outduplicate")){
				outdupe=b;
			}else if(a.equals("csf") || a.equals("clusterstatsfile")){
				outcsf=b;
			}else if(a.equals("dot") || a.equals("graph") || a.equals("outdot") || a.equals("outgraph")){
				outgraph=b;
			}else if(a.equals("mcsfs") || a.equals("minclustersizeforstats")){
				minClusterSizeForStats=Integer.parseInt(b);
			}else if(a.equals("mcs") || a.equals("minclustersize")){
				minClusterSize=Integer.parseInt(b);
				if(!setMcsfs){
					minClusterSizeForStats=minClusterSize;
				}
			}else if(a.equals("append") || a.equals("app")){
				append=ReadStats.append=Parse.parseBoolean(b);
			}else if(a.equals("overwrite") || a.equals("ow")){
				overwrite=Parse.parseBoolean(b);
			}else if(a.equals("sort")){
				if(b==null){sort=true;}
				else if(b.equalsIgnoreCase("a") || b.equalsIgnoreCase("ascending")){
					sort=true;
					ascending=true;
				}else if(b.equalsIgnoreCase("d") || b.equalsIgnoreCase("descending")){
					sort=true;
					ascending=false;
				}else if(b.equalsIgnoreCase("length")){
					sort=true;
					comparator=ReadLengthComparator.comparator;
				}else if(b.equalsIgnoreCase("quality")){
					sort=true;
					comparator=ReadQualityComparator.comparator;
				}else if(b.equalsIgnoreCase("name")){
					sort=true;
					comparator=ReadComparatorName.comparator;
				}else if(b.equalsIgnoreCase("id")){
					sort=true;
					comparator=ReadComparatorID.comparator;
				}else{
					sort=Parse.parseBoolean(b);
				}
			}else if(a.equals("ascending")){
				ascending=Parse.parseBoolean(b);
			}else if(a.equals("ordered")){
				boolean x=Parse.parseBoolean(b);
				if(x){
					ascending=true;
					sort=true;
					comparator=ReadComparatorID.comparator;
				}else{
					//do nothing
				}
			}else if(a.equals("arc") || a.equals("absorbrc") || a.equals("trc") || a.equals("testrc")){
				ignoreReverseComplement=!Parse.parseBoolean(b);
			}else if(a.equals("ac") || a.equals("absorbcontainment") || a.equals("absorbcontainments") || a.equals("tc") || a.equals("testcontainment") || a.equals("containment")){
				absorbContainment=Parse.parseBoolean(b);
			}else if(a.equals("am") || a.equals("absorbmatch") || a.equals("absorbmatches") || a.equals("tm") || a.equals("testmatch")){
				absorbMatch=Parse.parseBoolean(b);
			}else if(a.equals("ao") || a.equals("absorboverlap") || a.equals("absorboverlaps") || a.equals("to") || a.equals("testoverlap")){
				absorbOverlap=Parse.parseBoolean(b);
			}else if(a.equals("fo") || a.equals("findoverlap") || a.equals("findoverlaps")){
				findOverlaps=Parse.parseBoolean(b);
			}else if(a.equals("c") || a.equals("cluster") || a.equals("clusters")){
				makeClusters=Parse.parseBoolean(b);
			}else if(a.equals("fmj") || a.equals("fixmultijoin") || a.equals("fixmultijoins")){
				fixMultiJoins=Parse.parseBoolean(b);
			}else if(a.equals("fcc") || a.equals("fixcanoncontradiction") || a.equals("fixcanoncontradictions")){
				fixCanonContradictions=Parse.parseBoolean(b);
			}else if(a.equals("foc") || a.equals("fixoffsetcontradiction") || a.equals("fixoffsetcontradictions")){
				fixOffsetContradictions=Parse.parseBoolean(b);
			}else if(a.equals("pto") || a.equals("preventtransitiveoverlap") || a.equals("preventtransitiveoverlaps")){
				preventTransitiveOverlaps=Parse.parseBoolean(b);
			}else if(a.equals("pbr") || a.equals("pickbestrepresentative")){
				pickBestRepresentativePerCluster=Parse.parseBoolean(b);
			}else if(a.equals("mst") || a.equals("maxspanningtree")){
				maxSpanningTree=Parse.parseBoolean(b);
			}else if(a.equals("cc") || a.equals("canonicizecluster") || a.equals("canonicizeclusters")){
				canonicizeClusters=Parse.parseBoolean(b);
			}else if(a.equals("pc") || a.equals("processcluster") || a.equals("processclusters")){
				processClusters=Parse.parseBoolean(b);
			}else if(a.equals("rnc") || a.equals("renamecluster") || a.equals("renameclusters")){
				renameClusters=Parse.parseBoolean(b);
				if(renameClusters){storeName=false;}
			}else if(a.equals("rc") || a.equals("removecycles") || a.equals("removecycle")){
				removeCycles=Parse.parseBoolean(b);
			}else if(a.equals("uo") || a.equals("uniqueonly")){
				UNIQUE_ONLY=Parse.parseBoolean(b);
			}else if(a.equals("rmn") || a.equals("requirematchingnames")){
				REQUIRE_MATCHING_NAMES=Parse.parseBoolean(b);
			}else if(a.equals("ngn") || a.equals("numbergraphnodes")){
				NUMBER_GRAPH_NODES=Parse.parseBoolean(b);
			}else if(a.equals("addpairnum")){
				ADD_PAIRNUM_TO_NAME=Parse.parseBoolean(b);
			}else if(a.equals("hashns")){
				HASH_NS=Parse.parseBoolean(b);
			}else if(a.equals("pn") || a.equals("prefixname")){
//				PREFIX_NAME=Parse.parseBoolean(b);
			}else if(a.equals("k")){
				k_=Integer.parseInt(b);
				assert(k_>0 && k_<32) : "k must be between 1 and 31; default is 31, and lower values are slower.";
			}else if(a.equals("minscaf") || a.equals("ms")){
				MINSCAF=FastaReadInputStream.MIN_READ_LEN=Integer.parseInt(b);
			}else if(a.equals("mlp") || a.equals("minlengthpercent")){
				minLengthPercent=Float.parseFloat(b);
			}else if(a.equals("mop") || a.equals("minoverlappercent")){
				minOverlapPercentCluster=minOverlapPercentMerge=Float.parseFloat(b);
			}else if(a.equals("mopc") || a.equals("minoverlappercentcluster")){
				minOverlapPercentCluster=Float.parseFloat(b);
			}else if(a.equals("mopm") || a.equals("minoverlappercentmerge")){
				minOverlapPercentMerge=Float.parseFloat(b);
			}else if(a.equals("mo") || a.equals("minoverlap")){
				minOverlapCluster=minOverlapMerge=Integer.parseInt(b);
			}else if(a.equals("moc") || a.equals("minoverlapcluster")){
				minOverlapCluster=Integer.parseInt(b);
			}else if(a.equals("mom") || a.equals("minoverlapmerge")){
				minOverlapMerge=Integer.parseInt(b);
			}else if(a.equals("rt") || a.equals("rigoroustransitive")){
				rigorousTransitive=Parse.parseBoolean(b);
			}else if(a.equals("e") || a.equals("maxedits") || a.equals("edits") || a.equals("edist")){
				maxEdits=Integer.parseInt(b);
			}else if(a.equals("s") || a.equals("maxsubs") || a.equals("maxsubstitutions") || a.equals("hdist")){
				maxSubs=Integer.parseInt(b);
			}else if(a.equals("bw") || a.equals("bandwidth")){
				bandwidth_=Integer.parseInt(b);
			}else if(a.equals("mid") || a.equals("minidentity")){
				minIdentity=Float.parseFloat(b);
				minIdentityMult=(minIdentity==100f ? 0 : (100f-minIdentity)/100f);
			}else if(a.equals("showspeed") || a.equals("ss")){
				showSpeed=Parse.parseBoolean(b);
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
//				BandedAligner.verbose=verbose;
			}else if(a.equals("contigbreak") || (arg.contains("=") && (a.equals("n") || a.equals("-n")))){
				maxNs=Integer.parseInt(b);
			}else if(a.equals("reads") || a.startsWith("maxreads")){
				maxReads=Parse.parseKMG(b);
			}else if(a.equals("sn") || a.equals("storename") || a.equals("storenames") || a.equals("keepnames")){
				storeName=Parse.parseBoolean(b);
			}else if(a.equals("ssx") || a.equals("storesuffix") || a.equals("storesuffixes")){
				storeSuffix=Parse.parseBoolean(b);
			}else if(a.equals("numaffixmaps") || a.equals("nam")){
				numAffixMaps=Integer.parseInt(b);
			}else if(a.equals("mac") || a.equals("maxaffixcopies")){
				maxAffixCopies=Integer.parseInt(b);
			}else if(a.equals("me") || a.equals("maxedges")){
				maxEdges=Integer.parseInt(b);
				maxEdges2=maxEdges*2;
				if(maxEdges2<1){maxEdges2=Integer.MAX_VALUE-1;}
			}else if(a.equals("ignoreaffix1") || a.equals("ia1")){
				ignoreAffix1=Parse.parseBoolean(b);
			}else if(a.equals("parsedepth") || a.equals("pd")){
				parseDepth=Parse.parseBoolean(b);
			}else if(a.equals("printlengthinedges") || a.equals("ple")){
				printLengthInEdges=Parse.parseBoolean(b);
			}else if(a.equals("depthmult") || a.equals("depthratio") || a.equals("dr")){
				depthRatio=Float.parseFloat(b);
				if(depthRatio<=0){
					parseDepth=false;
				}else{
					parseDepth=true;
					assert(depthRatio>0);
					if(depthRatio<1){depthRatio=1/depthRatio;}
				}
			}else if(a.equals("storequality") || a.equals("sq")){
				storeQuality=Parse.parseBoolean(b);
			}else if(a.equals("exact") || a.equals("ex")){
				exact=Parse.parseBoolean(b);
			}else if(a.equals("uniquenames") || a.equals("un")){
				uniqueNames=Parse.parseBoolean(b);
			}else if(a.equals("ftl") || a.equals("forcetrimleft")){
				forceTrimLeft=Integer.parseInt(b);
			}else if(a.equals("ftr") || a.equals("forcetrimright")){
				forceTrimRight=Integer.parseInt(b);
			}else if(a.equals("subset") || a.equals("sst")){
				subset_=Integer.parseInt(b);
			}else if(a.equals("subsets") || a.equals("subsetcount") || a.equals("sstc")){
				subsetCount_=Integer.parseInt(b);
			}else if(i==0 && in1==null && arg.indexOf('=')<0 && arg.lastIndexOf('.')>0){
				String c=args[i];
				if(c.indexOf(',')>=0 && !new File(c).exists()){
					in1=c.split(",");
				}else{
					in1=new String[]{c};
				}
			}else if(i==1 && out==null && arg.indexOf('=')<0 && arg.lastIndexOf('.')>0){
				out=args[i];
			}else{
				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}
		
		//All legacy worker stages use this field; common parsing sets Shared (JGI-356).
		THREADS=Shared.threads();

		comparator=comparator.getComparator(ascending);
		
		{//Process parser fields
			Parser.processQuality();
			qTrimLeft=parser.qtrimLeft;
			qTrimRight=parser.qtrimRight;
			trimQ=parser.trimq;
			trimE=parser.trimE();
		}
		
		if(verbose){
			ReadWrite.verbose=ConcurrentGenericReadInputStream.verbose=ConcurrentReadOutputStream.verbose=ByteFile1.verbose=ByteFile2.verbose=FastqReadInputStream.verbose=true;
		}
//		verbose=false;
		
		k=k_;
		k2=k-1;
		subset=subset_;
		subsetCount=subsetCount_;
		subsetMode=subsetCount>1;
		assert(subset>=0 && subset<subsetCount) : "subset="+subset+", subsetCount="+subsetCount;
		
		BandedAligner.penalizeOffCenter=true;

		if(maxSpanningTree){removeCycles=fixMultiJoins=false;}
		if(absorbOverlap){processClusters=true;}
		if(processClusters || renameClusters || maxSpanningTree){makeClusters=true;}
		if(makeClusters){findOverlaps=true;}
		if(renameClusters){uniqueNames=/*storeName=*/false;}
		
		if(bandwidth_>-1){
			bandwidth=Tools.min(bandwidth_, 2*maxEdits+1);
			customBandwidth=(bandwidth<2*maxEdits+1);
		}else{
			bandwidth=2*maxEdits+1;
			customBandwidth=false;
		}
		maxSubs=Tools.max(maxSubs, maxEdits);
		if(maxSubs>0 || minIdentity<100 || findOverlaps){storeSuffix=true;}
		
		assert(FastaReadInputStream.settingsOK());
		
		if(in1==null){throw new RuntimeException("Error - at least one input file is required.");}
		
		for(int i=0; i<in1.length; i++){
			if(in1[i].equalsIgnoreCase("stdin") && !new File(in1[i]).exists()){in1[i]="stdin.fa";}
		}
		
//		assert(false) : Arrays.toString(in1);
		
//		if(!setOut && clusterFilePattern==null){out="stdout.fa";}
//		else
//			if("stdout".equalsIgnoreCase(out) || "standarddout".equalsIgnoreCase(out)){
//			out="stdout.fa";
//			outstream=System.err;
//		}
		if(!Tools.canWrite(out, overwrite)){throw new RuntimeException("Output file "+out+" already exists, and overwrite="+overwrite);}
		
		for(int i=0; i<in1.length; i++){
			assert(!in1[i].equalsIgnoreCase(out));
		}
//		assert(false) : "\nabsorbContainment="+absorbContainment+", findOverlaps="+findOverlaps+", absorbOverlap="+absorbOverlap+"\n"+
//			"processClusters="+processClusters+", renameClusters="+renameClusters+", makeClusters="+makeClusters+", uniqueNames="+uniqueNames+", storeName="+storeName;
		if(absorbContainment || findOverlaps){
			affixMaps=new HashMap[numAffixMaps];
			for(int i=0; i<numAffixMaps; i++){
				affixMaps[i]=new HashMap<LongM, ArrayList<Unit>>(4000000);
			}
		}
//		assert(false) : absorbContainment+", "+(affixMaps==null);
		
		if(outdupe==null){
			dupeWriter=null;
		}else{
			FileFormat ff=FileFormat.testOutput(outdupe, FileFormat.FASTA, null, true, overwrite, append, false);
			dupeWriter=new ByteStreamWriter(ff);
		}
	}
	
	/**
	 * Main processing method that coordinates the complete deduplication pipeline.
	 * Executes exact matching, containment detection, overlap finding, and
	 * clustering phases based on configured parameters.
	 */
	public void process(){
		
		Timer t=new Timer();
		
		boolean dq0=FASTQ.DETECT_QUALITY;
		boolean ti0=FASTQ.TEST_INTERLEAVED;
		
		process2();
		
		FASTQ.DETECT_QUALITY=dq0;
		FASTQ.TEST_INTERLEAVED=ti0;
		
		t.stop();
		
		if(showSpeed){
			outstream.println(Tools.timeReadsBasesProcessed(t, readsProcessed, basesProcessed, 8));
		}
		
		if(errorState){
			throw new RuntimeException("Dedupe2 terminated in an error state; the output may be corrupt.");
		}
	}
	
	/**
	 * Core processing implementation that handles multi-threaded deduplication.
	 * Processes exact matches first, then containments, overlaps, and clustering
	 * in sequential phases with progress reporting and memory management.
	 */
	public void process2(){
		if(dupeWriter!=null){dupeWriter.start();}
//		assert(false) : out;
		Timer t=new Timer();
		
		if(DISPLAY_PROGRESS){
			outstream.println("Initial:");
			Shared.printMemory();
			outstream.println();
		}
		
		processMatches(t);
		
		forceTrimLeft=forceTrimRight=-1;
		qTrimLeft=qTrimRight=false;
		
		if(absorbContainment){
			processContainments(t);
		}
		
		if(dupeWriter!=null){dupeWriter.poisonAndWait();}
		
		if(findOverlaps){
			findOverlaps(t);
			
			killAffixMaps();
			
			if(processClusters || renameClusters || maxSpanningTree){codeMap=null;}
			
			if(maxSpanningTree){
				processMst(t);
			}
			
			if(processClusters){
				processClusters(t, absorbOverlap);
			}
//			if(renameClusters){
//				renameClusters(t);
//			}
//			assert(false) : (codeMap==null)+", "+(affixMaps==null || affixMaps.length==0 || affixMaps[0]==null)+", "+processedClusters;
		}
		
		outstream.println("Input:                  \t"+readsProcessed+" reads \t\t"+basesProcessed+" bases.");

		if(absorbMatch){
			outstream.println("Duplicates:             \t"+matches+" reads ("+Tools.format("%.2f", matches*100.0/readsProcessed)+"%) \t"+
					baseMatches+" bases ("+Tools.format("%.2f", baseMatches*100.0/basesProcessed)+"%)     \t"+collisions+" collisions.");
		}
		if(absorbContainment){
			outstream.println("Containments:           \t"+containments+" reads ("+Tools.format("%.2f", containments*100.0/readsProcessed)+"%) \t"+
					baseContainments+" bases ("+Tools.format("%.2f", baseContainments*100.0/basesProcessed)+"%)    \t"+containmentCollisions+" collisions.");
		}
		if(findOverlaps){
			outstream.println("Overlaps:               \t"+overlaps+" reads ("+Tools.format("%.2f", overlaps*100.0/readsProcessed)+"%) \t"+
					baseOverlaps+" bases ("+Tools.format("%.2f", baseOverlaps*100.0/basesProcessed)+"%)    \t"+overlapCollisions+" collisions.");
		}
		
		long outReads=(addedToMain-containments);
		if(UNIQUE_ONLY){outReads=readsProcessed-matches-containments;}
		long outBases=(basesProcessed-baseMatches-baseContainments);
		outstream.println("Result:                 \t"+outReads+" reads ("+Tools.format("%.2f", outReads*100.0/readsProcessed)+"%) \t"+
				outBases+" bases ("+Tools.format("%.2f", outBases*100.0/basesProcessed)+"%)");
		
		outstream.println("");
		
		if(out!=null || clusterFilePattern!=null || outbest!=null || outgraph!=null || outcsf!=null){
			writeOutput(outcsf, t);
		}
		
	}
	
	/**
	 * Clears the affix maps and drops the array reference. The containment pass
	 * releases them when overlap discovery is disabled. When discovery is enabled,
	 * process2 clears the maps after findOverlaps returns. Calls with no affix-map
	 * array return immediately.
	 */
	private void killAffixMaps(){
		if(affixMaps==null){return;}
		for(int i=0; i<numAffixMaps; i++){
			if(affixMaps[i]!=null){affixMaps[i].clear();}
			affixMaps[i]=null;
		}
		affixMaps=null;
	}
	
	/**
	 * Starts one stream over the supplied list with no read limit. For file input,
	 * starts one stream per primary file with its optional mate file and passes
	 * maxReads to each stream. If a file stream reports paired reads, Dedupe2
	 * uses one worker and disables containment absorption.
	 * @param list Reads for the collection stream, or null to open the configured files
	 * @return Started input streams for the caller to close after the processing pass
	 */
	private ConcurrentReadInputStream[] makeCrisArray(ArrayList<Read> list){
		final ConcurrentReadInputStream[] array;
		
		if(list!=null){
			array=new ConcurrentReadInputStream[]{new ConcurrentCollectionReadInputStream(list, null, -1)};
			array[0].start(); //This deadlocks if ConcurrentReadInputStream extends Thread rather than spawning a new thread.
		}else{
			array=new ConcurrentReadInputStream[in1.length];
			multipleInputFiles=array.length>1;
			for(int i=0; i<in1.length; i++){
				if(verbose){System.err.println("Creating cris for "+in1[i]);}

				final ConcurrentReadInputStream cris;
				{
					FileFormat ff1=FileFormat.testInput(in1[i], FileFormat.FASTA, null, !multipleInputFiles || ReadWrite.USE_UNPIGZ, true);
					FileFormat ff2=(in2==null || in2.length<=i ? null : FileFormat.testInput(in2[i], FileFormat.FASTA, null, !multipleInputFiles || ReadWrite.USE_UNPIGZ, true));
					cris=ConcurrentReadInputStream.getReadInputStream(maxReads, ff1.samOrBam(), ff1, ff2);
					cris.start();
					if(cris.paired()){
						THREADS=1;//Temp fix for losing reads when multithreaded and paired
						if(absorbContainment){
							System.err.println("Set absorbContainment to false because it is not currently supported for paired reads.");
							absorbContainment=false;
						}
					}
				}
				array[i]=cris;
			}
		}
		return array;
	}
	
	/**
	 * Processes exact sequence matches using multi-threaded hash-based comparison.
	 * Identifies identical sequences and builds initial data structures for
	 * subsequent containment and overlap detection phases.
	 * @param t Timer for performance monitoring
	 */
	private void processMatches(Timer t){
		crisa=makeCrisArray(null);
		
		ArrayList<HashThread> alht=new ArrayList<HashThread>(THREADS);
		for(int i=0; i<THREADS; i++){alht.add(new HashThread(true, (absorbContainment|findOverlaps), absorbMatch, false, false));}
		for(HashThread ht : alht){ht.start();}
		for(HashThread ht : alht){
			while(ht.getState()!=Thread.State.TERMINATED){
				try{
					ht.join();
				}catch(InterruptedException e){
					// TODO Auto-generated catch block
					e.printStackTrace();
				}
			}
			matches+=ht.matchesT;
			collisions+=ht.collisionsT;
			containments+=ht.containmentsT;
			containmentCollisions+=ht.containmentCollisionsT;
			baseContainments+=ht.baseContainmentsT;
			baseMatches+=ht.baseMatchesT;
			addedToMain+=ht.addedToMainT;
			readsProcessed+=ht.readsProcessedT;
			basesProcessed+=ht.basesProcessedT;
		}
		alht.clear();
		
		if(verbose){System.err.println("Attempting to close input streams (1).");}
		for(ConcurrentReadInputStream cris : crisa){
			errorState|=ReadWrite.closeStream(cris);
		}
		crisa=null;
		
		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Found "+matches+" duplicates.");
			outstream.println("Finished exact matches.    Time: "+t);
			Shared.printMemory();
			if(verbose){outstream.println(affixMaps[0]);}
			outstream.println();
			t.start();
		}
	}
	
	/**
	 * Detects sequence containment relationships where one sequence is completely
	 * contained within another with allowed edit distance. Uses k-mer indexing
	 * and banded alignment for efficient containment detection.
	 * @param t Timer for performance monitoring
	 */
	private void processContainments(Timer t){
		ArrayList<Read> list=new ArrayList<Read>((int)addedToMain);
		for(ArrayList<Unit> alu : codeMap.values()){
			for(Unit u : alu){
				assert(u.r.mate==null) : "Containments are not currently supported with paired reads.";
				if(u.valid() && u.r.pairnum()==0){list.add(u.r);}
			}
		}

		//	if(minLengthPercent>0){
		//		if(verbose){System.err.println("Sorting.");}
		//		Shared.sort(list, ReadLengthComparator.comparator);
		//		Collections.reverse(list);
		//		assert(list.isEmpty() || list.get(0).length()<=list.get(list.size()-1).length()) :
		//			list.get(0).length()+", "+list.get(list.size()-1).length();
		//	}
		
		crisa=makeCrisArray(subsetMode ? null : list);

		ArrayList<HashThread> alht=new ArrayList<HashThread>(THREADS);
		for(int i=0; i<THREADS; i++){alht.add(new HashThread(false, false, false, true, false));}

		for(HashThread ht : alht){ht.start();}
		for(HashThread ht : alht){
			while(ht.getState()!=Thread.State.TERMINATED){
				try{
					ht.join();
				}catch(InterruptedException e){
					// TODO Auto-generated catch block
					e.printStackTrace();
				}
			}
			assert(ht.matchesT==0);
			assert(ht.collisionsT==0);
			assert(ht.baseMatchesT==0);
			assert(ht.addedToMainT==0);
//			assert(ht.readsProcessedT==0);
//			assert(ht.basesProcessedT==0);
			//		matches+=ht.matchesT;
			//		collisions+=ht.collisionsT;
			containments+=ht.containmentsT;
			containmentCollisions+=ht.containmentCollisionsT;
			baseContainments+=ht.baseContainmentsT;
			//		baseMatches+=ht.baseMatchesT;
			//		addedToMain+=ht.addedToMainT;
			//		readsProcessed+=ht.readsProcessedT;
			//		basesProcessed+=ht.basesProcessedT;
		}
		alht.clear();
		if(verbose){System.err.println("Attempting to close input streams (2).");}
		for(ConcurrentReadInputStream cris : crisa){
			errorState|=ReadWrite.closeStream(cris);
		}

		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Found "+containments+" contained sequences.");
			outstream.println("Finished containment.      Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
		crisa=null;
		if(!findOverlaps){
			killAffixMaps();
		}

		long x=removeInvalid(list);
		list.clear();

		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Removed "+x+" invalid entries.");
			outstream.println("Finished invalid removal.  Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
	}
	
	/**
	 * Identifies sequence overlaps for clustering and assembly purposes.
	 * Uses k-mer matching followed by banded alignment to verify overlaps
	 * within specified similarity and length thresholds.
	 * @param t Timer for performance monitoring
	 */
	private void findOverlaps(Timer t){
		//HashThread terminates the JVM on failure, so terminated workers cannot
		//silently contribute partial counters or let this method publish partial groups.
		
		ArrayList<Read> list=new ArrayList<Read>((int)addedToMain);
		for(ArrayList<Unit> alu : codeMap.values()){
			for(Unit u : alu){
				if(u.valid() && u.r.pairnum()==0){
					u.unitID=list.size();
					list.add(u.r);
					if(u.r.mate!=null){
						Unit u2=(Unit)u.r.mate.obj;
						u2.unitID=u.unitID;
					}
				}else{
					u.unitID=Integer.MAX_VALUE; //TODO: Probable bug (JGI-378) - may overwrite a mate's assigned ID before cluster-parent lookup; not yet reproduced.
				}
			}
		}
		
		if(preventTransitiveOverlaps){
			clusterNumbers=new AtomicIntegerArray(list.size());
			for(int i=0; i<clusterNumbers.length(); i++){
				clusterNumbers.set(i, i);
			}
		}
		
		crisa=makeCrisArray(subsetMode ? null : list);
		
		ArrayList<HashThread> alht=new ArrayList<HashThread>(THREADS);
		for(int i=0; i<THREADS; i++){alht.add(new HashThread(false, false, false, false, true));}
		
		for(HashThread ht : alht){ht.start();}
		for(HashThread ht : alht){
			while(ht.getState()!=Thread.State.TERMINATED){
				try{
					ht.join();
				}catch(InterruptedException e){
					// TODO Auto-generated catch block
					e.printStackTrace();
				}
			}
			assert(ht.matchesT==0);
			assert(ht.collisionsT==0);
			assert(ht.baseMatchesT==0);
			assert(ht.addedToMainT==0);
			
			overlaps+=ht.overlapsT;
			baseOverlaps+=ht.baseOverlapsT;
			overlapCollisions+=ht.overlapCollisionsT;
		}
		alht.clear();
		if(verbose){System.err.println("Attempting to close input streams (3).");}
		for(ConcurrentReadInputStream cris : crisa){
			errorState|=ReadWrite.closeStream(cris);
		}
		
		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Found "+overlaps+" overlaps.");
			outstream.println("Finished finding overlaps. Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
		
		crisa=null;
		
		if(makeClusters){
			int intransitive=0, redundant=0;
			assert((intransitive=countIntransitive(t, list, rigorousTransitive))==0);
			assert((redundant=countRedundant(t, list))==0);
			long overlaps=countOverlaps(t, list);
			assert(intransitive==0);
			assert(redundant==0);
//			makeTransitive(t, list, rigorousTransitive);
			if(clusterQueue==null){
				clusterQueue=new ArrayDeque<ArrayList<Unit>>(list.size()/4+1);
				processedClusters=new ArrayList<ArrayList<Unit>>();
			}else{
				assert(clusterQueue.isEmpty());
			}
			makeClusters(t, list);
		}
		
		list.clear();
	}
	
	/**
	 * Dormant reciprocal-overlap backfill helper, rejected when assertions are enabled.
	 * The retained body adds missing overlap references to the other unit's list.
	 * @param t Timer used for progress reporting
	 * @param list Reads with attached units and initialized overlap endpoints
	 * @param rigorous Use overlap equality rather than an endpoint match to find existing links
	 * @return Recorded additions to existing lists; newly created lists are not counted
	 */
	private long makeTransitive(Timer t, ArrayList<Read> list, boolean rigorous){
		assert(false) : "No longer needed.";
		long added=0;
		for(Read r : list){
			assert(r!=null);
			Unit u=(Unit) r.obj;
			assert(u!=null);
			assert(u.valid());
//			outstream.println("Considering "+r.id+"; valid="+u.valid()+", overlaps="+(u.overlapList==null ? "null" : u.overlapList.size()));
			if(u.valid()){

				if(u.overlapList!=null){
					for(Overlap o : u.overlapList){
						Unit u2=(o.u1==u ? o.u2 : o.u1);
						assert(u2!=u);
						if(u2.overlapList==null){
							u2.overlapList=new ArrayList<Overlap>(2);
							u2.overlapList.add(o);
						}else{
							boolean found=false;
							if(rigorous){
								found=u2.overlapList.contains(o);
							}else{
								for(Overlap o2 : u2.overlapList){
									if(o2.u1==u || o2.u2==u){found=true; break;}
								}
							}
							if(!found){
								added++;
								u2.overlapList.add(o);
							}
						}
					}
				}
			}
		}
		
		for(Read r : list){
			Unit u=(Unit) r.obj;
			if(u.valid()){
				assert(u.isTransitive());
			}
		}
		
		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Added overlaps: "+added);
			outstream.println("Made overlaps transitive.  Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
		return added;
	}
	
	/**
	 * Counts valid units with at least one overlap missing a reciprocal link.
	 * @param t Timer used for progress reporting
	 * @param list Reads whose units are checked before clustering
	 * @param rigorous Require the same overlap object at both endpoints.
	 * Otherwise any link back to the unit suffices.
	 * @return Number of failing units, or zero when countTransitive is disabled
	 */
	private int countIntransitive(Timer t, ArrayList<Read> list, boolean rigorous){
		if(!countTransitive){return 0;}
		int transitive=0, intransitive=0;
		for(Read r : list){
			assert(r!=null);
			Unit u=(Unit) r.obj;
			assert(u!=null);
			assert(u.valid());
//			outstream.println("Considering "+r.id+"; valid="+u.valid()+", overlaps="+(u.overlapList==null ? "null" : u.overlapList.size()));
			if(u.valid()){
				if(rigorous ? u.isPerfectlyTransitive() : u.isTransitive()){
					transitive++;
				}else{
					intransitive++;
				}
			}
		}
		
		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Intransitive:   "+intransitive+", \ttransitive: "+transitive);
			outstream.println("Checked transitivity.      Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
		
		return intransitive;
	}
	
	/**
	 * Counts valid units whose overlap list contains equal entries at distinct
	 * positions. Each failing unit contributes one to the count.
	 * @param t Timer used for progress reporting
	 * @param list Reads whose units are checked before clustering
	 * @return Number of failing units, or zero when countRedundant is disabled
	 */
	private int countRedundant(Timer t, ArrayList<Read> list){
		if(!countRedundant){return 0;}
		int redundant=0, nonredundant=0;
		for(Read r : list){
			assert(r!=null);
			Unit u=(Unit) r.obj;
			assert(u!=null);
			assert(u.valid());
//			outstream.println("Considering "+r.id+"; valid="+u.valid()+", overlaps="+(u.overlapList==null ? "null" : u.overlapList.size()));
			if(u.valid()){
				if(u.isNonRedundant()){
					nonredundant++;
				}else{
					redundant++;
				}
			}
		}
		
		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Redundant:      "+redundant+",  \tnonredundant: "+nonredundant);
			outstream.println("Checked redundancy.        Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
		return redundant;
	}
	
	/**
	 * Counts overlap-list entries before clustering. Each entry contributes one
	 * to the count and its stored overlap length to the length sum. An overlap
	 * encountered at both endpoints contributes twice to both totals.
	 * @param t Timer stopped and restarted when reporting progress
	 * @param list Reads whose valid units supply the overlap lists to scan
	 * @return Total number of overlap-list entries encountered
	 */
	private long countOverlaps(Timer t, ArrayList<Read> list){
		
		long overlaps=0, length=0;
		for(Read r : list){
			assert(r!=null);
			Unit u=(Unit) r.obj;
			assert(u!=null);
			assert(u.valid());
//			outstream.println("Considering "+r.id+"; valid="+u.valid()+", overlaps="+(u.overlapList==null ? "null" : u.overlapList.size()));
			if(u.valid() && u.overlapList!=null){
				for(Overlap o : u.overlapList){
					overlaps++;
					length+=o.overlapLen;
				}
			}
		}
		
		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Overlaps:       "+overlaps+",  \tlength: "+length);
			outstream.println("Counted overlaps.          Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
		return overlaps;
	}
	
	/**
	 * Accumulates cluster, unit and stored-base totals in rows 0, 1 and 2 without
	 * clearing existing values. Caps only the size-bin index at the last column;
	 * counts and the returned maximum retain their original values.
	 * @param clusters Groups whose units and stored lengths are counted
	 * @param clusterSize Accumulator with three equally sized, nonempty rows
	 * @return Largest original cluster size, or 0 when clusters is empty
	 */
	private long fillClusterSizeMatrix(ArrayList<ArrayList<Unit>> clusters, long[][] clusterSize){
		int max=0;
		for(ArrayList<Unit> cluster : clusters){
			final int cs=Tools.min(clusterSize[0].length-1, cluster.size());
			{
				long reads=0, bases=0;
				for(Unit u2 : cluster){
					reads++;
					bases+=u2.length();
				}
				clusterSize[0][cs]++;
				clusterSize[1][cs]+=reads;
				clusterSize[2][cs]+=bases;
			}
			max=Tools.max(max, cluster.size());
		}
		return max;
	}
	
	/**
	 * Builds components using mate and overlap links and counts clusters, reads
	 * and bases by cluster size. Singletons go directly to processedClusters.
	 * Larger components are queued if cluster processing or spanning-tree construction
	 * is enabled, and otherwise go directly to processedClusters.
	 *
	 * @param t Timer for performance monitoring
	 * @param list List of reads to cluster
	 */
	private void makeClusters(Timer t, ArrayList<Read> list){
		
		final int clusterlen=70000;
		long[][] clusterSize=new long[3][clusterlen];
		int max=0;
		for(Read r : list){
			Unit u=(Unit) r.obj;

			if(!u.clustered()){
				ArrayList<Unit> cluster=u.makeCluster();
				if(cluster.size()>2){cluster.trimToSize();}
				if(cluster.size()==1 || (!processClusters && !maxSpanningTree)){processedClusters.add(cluster);}
				else{clusterQueue.add(cluster);}
				final int cs=Tools.min(clusterlen-1, cluster.size());
				{
					long reads=0, bases=0;
					for(Unit u2 : cluster){
						reads++;
						bases+=u2.length();
					}
					clusterSize[0][cs]++;
					clusterSize[1][cs]+=reads;
					clusterSize[2][cs]+=bases;
				}
				max=Tools.max(max, cluster.size());
			}
		}
		
		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println(toClusterSizeString(clusterSize));
			outstream.println("\nLargest:          "+max);
			outstream.println("Finished making clusters.  Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
		
		
		long x=removeInvalid(list);
		
		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Removed "+x+" invalid entries.");
			outstream.println("Finished invalid removal.  Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
	}
	
	/**
	 * Formats the binned cluster, unit and base totals without modifying them.
	 * Counts all bins in the cluster total and bins at least minClusterSize in
	 * the large-cluster total. Prints size bins 1 and 2 individually when present,
	 * then nonempty inclusive doubling ranges, using an open-ended label when a
	 * range extends beyond the matrix. Bin 0 contributes only to the totals.
	 * @param clusterSizeMatrix Cluster, unit and base totals in three equally sized rows
	 * @return Newly constructed cluster-size report
	 */
	private String toClusterSizeString(long[][] clusterSizeMatrix){
		
		long[] clusterSize=clusterSizeMatrix[0];
		long[] clusterReads=clusterSizeMatrix[1];
		long[] clusterBases=clusterSizeMatrix[2];
		
		long totalClusters=simd.Vector.sum(clusterSize);
		
		long bigClusters=0;
		for(int i=minClusterSize; i<clusterSize.length; i++){
			bigClusters+=clusterSize[i];
		}
		
		final int spaces=18;
		final int spaces2=spaces*2, spaces3=spaces*3;

		final StringBuilder sb=new StringBuilder(100), sb2=new StringBuilder(1000);
		sb2.append("Clusters:");
		while(sb2.length()<spaces){sb2.append(' ');}
		sb2.append(totalClusters+(minClusterSize<2 ? "" : " ("+bigClusters+" of at least size "+minClusterSize+")")+"\n");
		
		sb.append("Size Range");
		while(sb.length()<spaces){sb.append(' ');}
		sb.append("Clusters");
		while(sb.length()<spaces2){sb.append(' ');}
		sb.append("Reads");
		while(sb.length()<spaces3){sb.append(' ');}
		sb.append("Bases");
		
		sb2.append('\n');
		sb2.append(sb);
		sb.setLength(0);
		
		for(int i=0; i<clusterSize.length-1; i=Tools.max(i+1, i*2)){
			int a=i+1, b=i*2;
			if(i<2){
				sb.append(a);
				while(sb.length()<spaces){sb.append(' ');}
				sb.append(clusterSize[a]);
				while(sb.length()<spaces2){sb.append(' ');}
				sb.append(clusterReads[a]);
				while(sb.length()<spaces3){sb.append(' ');}
				sb.append(clusterBases[a]);
			}else if(b>=clusterSize.length){
				long x=simd.Vector.sum(clusterSize, a, clusterSize.length-1);
				long y=simd.Vector.sum(clusterReads, a, clusterSize.length-1);
				long z=simd.Vector.sum(clusterBases, a, clusterSize.length-1);
				if(x>0){
					sb.append(a+"+");
					while(sb.length()<spaces){sb.append(' ');}
					sb.append(x);
					while(sb.length()<spaces2){sb.append(' ');}
					sb.append(y);
					while(sb.length()<spaces3){sb.append(' ');}
					sb.append(z);
				}
			}else{
				long x=simd.Vector.sum(clusterSize, a, b);
				long y=simd.Vector.sum(clusterReads, a, b);
				long z=simd.Vector.sum(clusterBases, a, b);
				if(x>0){
					sb.append(a+"-"+b);
					while(sb.length()<spaces){sb.append(' ');}
					sb.append(x);
					while(sb.length()<spaces2){sb.append(' ');}
					sb.append(y);
					while(sb.length()<spaces3){sb.append(' ');}
					sb.append(z);
				}
			}
			if(sb.length()>0){
				sb2.append('\n');
				sb2.append(sb);
				sb.setLength(0);
			}
		}
		return sb2.toString();
	}
	
	/**
	 * Dormant in-place read-name rewrite, rejected when assertions are enabled.
	 * Cluster names are now assigned while writing output instead.
	 * @param t Timer used for progress reporting in the retained body
	 */
	private void renameClusters(Timer t){
		assert(false) : "This is now unused; renaming is done at output time.";
		int cnum=0;
		final StringBuilder sb=new StringBuilder(64);
		for(ArrayList<Unit> alu : processedClusters){
			for(int i=0; i<alu.size(); i++){
				Unit u=alu.get(i);
				Read r=u.r;
				sb.append("Cluster ");
				sb.append(cnum);
				sb.append(",contig ");
				sb.append(i);
				if(u.offsetValid()){
					sb.append(",pos ");
					sb.append(u.offset());
				}
				r.id=sb.toString();
				sb.setLength(0);
			}
		}
		
		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Finished cluster renaming. Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
	}
	
	/**
	 * Converts queued overlap clusters to maximum spanning trees. After the workers
	 * finish, requeues their clusters if further cluster processing is enabled.
	 * Otherwise adds them to processedClusters and releases the queue.
	 * @param t Timer for performance monitoring
	 */
	private void processMst(Timer t){
		
		if(DISPLAY_PROGRESS){outstream.println("Converting to Maximum Spanning Tree.");}
		
		ArrayList<MstThread> alct=new ArrayList<MstThread>(THREADS);
		for(int i=0; i<THREADS; i++){
			alct.add(new MstThread());
		}
		
		long overlapsRemoved=0;
		long overlapBasesRemoved=0;
		long overlapsRetained=0;
		long overlapBasesRetained=0;
		
		for(MstThread ct : alct){ct.start();}
		for(MstThread ct : alct){
			while(ct.getState()!=Thread.State.TERMINATED){
				try{
					ct.join();
				}catch(InterruptedException e){
					e.printStackTrace();
				}
			}
			
			overlapsRemoved+=ct.overlapsRemovedT;
			overlapBasesRemoved+=ct.overlapBasesRemovedT;
			overlapsRetained+=ct.overlapsRetainedT;
			overlapBasesRetained+=ct.overlapBasesRetainedT;
		}
		assert(clusterQueue.isEmpty());
		if(processClusters){
			for(MstThread ct : alct){
				clusterQueue.addAll(ct.processedT);
				ct.processedT.clear();
				ct.processedT=null;
			}
		}else{
			for(MstThread ct : alct){
				processedClusters.addAll(ct.processedT);
				ct.processedT.clear();
				ct.processedT=null;
			}
			clusterQueue=null;
		}
		alct.clear();
		
		assert(affixMaps==null);
		killAffixMaps();
		
		
		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Removed "+(overlapsRemoved)+" edges ("+overlapBasesRemoved+" bases).");
			outstream.println("Retained "+(overlapsRetained)+" edges ("+overlapBasesRetained+" bases).");
			
//			outstream.println("\nAfter conversion to Maximum Spanning Tree:");
//			final int[] clusterSize=new int[8200];
//			int max=0;
//			for(ArrayList<Unit> cluster : processedClusters){
//				clusterSize[Tools.min(clusterSize.length-1, cluster.size())]++;
//				max=Tools.max(max, cluster.size());
//			}
//			outstream.println(toClusterSizeString(clusterSize));
//			outstream.println("Largest:          "+max);

			outstream.println("Finished MST conversion.   Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
	}
	
	/**
	 * Processes clusters using orientation, offset and cycle checks.
	 * Workers can reorient units and remove cyclic overlaps when configured.
	 * The optional sequence-merging path dispatches to unfinished helpers.
	 *
	 * @param t Timer for performance monitoring
	 * @param mergeClusters Enable the worker's leaf and internal merge switches.
	 * A worker calls mergeCluster when absorbOverlap is enabled and cluster processing
	 * leaves its ok flag true.
	 */
	private void processClusters(Timer t, boolean mergeClusters){
		
		ArrayList<ClusterThread> alct=new ArrayList<ClusterThread>(THREADS);
		for(int i=0; i<THREADS; i++){
			alct.add(new ClusterThread(fixMultiJoins, canonicizeClusters, removeCycles, fixCanonContradictions, fixOffsetContradictions,
					mergeClusters, mergeClusters, mergeClusters));
		}
		
		long leafMerges=0;
		long innerMerges=0;
		long leafBaseMerges=0;
		long innerBaseMerges=0;
		
		long multiJoinFailures=0;
		long multiJoinsFound=0;
		long multiJoinBasesFound=0;
		long unitsFlipped=0;
		long overlapsFlipped=0;
		long canonContradictoryOverlaps=0;
		long canonContradictoryClusters=0;
		long offsetContradictoryOverlaps=0;
		long offsetContradictoryClusters=0;
		long cycleOverlaps=0;
		long cycleClusters=0;
		
		// ClusterThread halts on failure before these joins can permit incomplete output (JGI-355).
		for(ClusterThread ct : alct){ct.start();}
		for(ClusterThread ct : alct){
			while(ct.getState()!=Thread.State.TERMINATED){
				try{
					ct.join();
				}catch(InterruptedException e){
					e.printStackTrace();
				}
			}
			
			leafMerges+=ct.leafMergesT;
			innerMerges+=ct.innerMergesT;
			leafBaseMerges+=ct.leafBaseMergesT;
			innerBaseMerges+=ct.innerBaseMergesT;
			
			multiJoinFailures+=ct.multiJoinFailuresT;
			multiJoinsFound+=ct.multiJoinsFoundT;
			multiJoinBasesFound+=ct.multiJoinBasesFoundT;
			unitsFlipped+=ct.unitsFlippedT;
			overlapsFlipped+=ct.overlapsFlippedT;
			canonContradictoryOverlaps+=ct.canonContradictoryOverlapsT;
			canonContradictoryClusters+=ct.canonContradictoryClustersT;
			offsetContradictoryOverlaps+=ct.offsetContradictoryOverlapsT;
			offsetContradictoryClusters+=ct.offsetContradictoryClustersT;
			cycleOverlaps+=ct.cycleOverlapsT;
			cycleClusters+=ct.cycleClustersT;
		}
		alct.clear();
		
		assert(affixMaps==null);
		killAffixMaps();
		
		assert(clusterQueue.isEmpty());
		clusterQueue=null;
		
		if(DISPLAY_PROGRESS){
			t.stop();
			if(fixMultiJoins){
				outstream.println("Found "+(multiJoinsFound)+" multijoins ("+multiJoinBasesFound+" bases).");
				outstream.println("Experienced "+(multiJoinFailures)+" multijoin removal failures.");
			}
			if(canonicizeClusters){
				outstream.println("Flipped "+(unitsFlipped)+" reads and "+overlapsFlipped+" overlaps.");
				outstream.println("Found "+(canonContradictoryClusters)+" clusters ("+canonContradictoryOverlaps+" overlaps) with contradictory orientation cycles.");
			}
			if(fixOffsetContradictions){
				outstream.println("Found "+(offsetContradictoryClusters)+" clusters ("+offsetContradictoryOverlaps+" overlaps) with contradictory offset cycles.");
			}
			outstream.println("Found "+(cycleClusters)+" clusters ("+cycleOverlaps+" overlaps) with remaining cycles.");
			if(absorbOverlap){
				outstream.println("Merged "+(leafMerges)+" leaves ("+leafBaseMerges+" bases).");
				outstream.println("Merged "+(innerMerges)+" nonleaves ("+innerBaseMerges+" bases).");
			}
			
			outstream.println("\nAfter processing clusters:");
			final long[][] clusterSize=new long[3][70000];
			final long max=fillClusterSizeMatrix(processedClusters, clusterSize);
			outstream.println(toClusterSizeString(clusterSize));
			outstream.println("\nLargest:          "+max);

			outstream.println("Finished processing.       Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
	}
	
	/**
	 * Removes reads with invalid units and preserves the order of the remaining reads.
	 * For each invalid unit, cleans its existing code and affix buckets, including
	 * suffix buckets when suffix storage is enabled. Drops null and invalid entries
	 * from those buckets and removes keys whose buckets become empty.
	 * @param list Reads to compact in place, each with its Unit in the obj field
	 * @return Number of read list entries removed
	 */
	private long removeInvalid(ArrayList<Read> list){
		final LongM keym=new LongM();
		long removedC=0, removedP=0, removedS=0, invalid=0;
		
		for(int j=0, lim=list.size(); j<lim; j++){
			final Read r=list.get(j);
			final Unit u=(Unit)r.obj;
			
			if(!u.valid()){
				
				invalid++;
				
				if(codeMap!=null && !codeMap.isEmpty()){
					Long key=u.code1;
					ArrayList<Unit> alu=codeMap.get(key);
					if(alu!=null){
						int valid=0;
						for(int i=alu.size()-1; i>=0; i--){
							Unit u2=alu.get(i);
							if(u2==null || !u2.valid()){
								alu.remove(i);
								removedC++;
							}
							else{valid++;}
						}
						if(valid==0){codeMap.remove(key);}
					}
				}
				
				for(int num=0; num<numAffixMaps && affixMaps!=null; num++){
					HashMap<LongM, ArrayList<Unit>> map=affixMaps[num];
					if(map!=null && !map.isEmpty()){
						if(u.prefixes[num]!=-1){
							keym.set(u.prefixes[num]);
							ArrayList<Unit> alu=map.get(keym);
							if(alu!=null){
								int valid=0;
								for(int i=alu.size()-1; i>=0; i--){
									Unit u2=alu.get(i);
									if(u2==null || !u2.valid()){
										alu.remove(i);
										removedP++;
									}
									else{valid++;}
								}
								if(valid==0){map.remove(keym);}
							}
						}
						if(storeSuffix && u.suffixes[num]!=-1){
							keym.set(u.suffixes[num]);
							ArrayList<Unit> alu=map.get(keym);
							if(alu!=null){
								int valid=0;
								for(int i=alu.size()-1; i>=0; i--){
									Unit u2=alu.get(i);
									if(u2==null || !u2.valid()){
										alu.remove(i);
										removedS++;
									}
									else{valid++;}
								}
								if(valid==0){map.remove(keym);}
							}
						}
					}
				}
				list.set(j, null);
			}
		}
		
		if(invalid>0){
			Tools.condenseStrict(list);
		}
		if(verbose){
			outstream.println("Removed invalids: "+removedC+", "+removedP+", "+removedS);
		}
		return invalid;
	}
	
	
	/**
	 * Collects reads from valid units whose pair number is zero. Paired reads
	 * are represented by their first mate in the returned list.
	 * @param codeMap Buckets of units to scan
	 * @param sort Sort the output using the configured read comparator
	 * @param clear Empty each bucket after scanning it, then empty the map after the last bucket
	 * @param outNum Expected number of individual reads, counting mates separately.
	 * Sets the initial list capacity. With assertions enabled and UNIQUE_ONLY off,
	 * this count must equal the returned list size or twice that size.
	 * @return New list of references to the selected reads
	 */
	private static ArrayList<Read> addToArray(HashMap<Long, ArrayList<Unit>> codeMap, boolean sort, boolean clear, long outNum){
		assert(outNum<=Integer.MAX_VALUE);
		if(verbose){System.err.println("Making list.");}
		ArrayList<Read> list=new ArrayList<Read>((int)outNum);
		if(verbose){System.err.println("Adding.");}
		for(ArrayList<Unit> alu : codeMap.values()){
			for(Unit u : alu){
				if(u.valid() && u.r.pairnum()==0){list.add(u.r);}
			}
			if(clear){alu.clear();}
		}
		if(clear){codeMap.clear();}
		
		if(sort){
			if(verbose){System.err.println("Sorting.");}
			Shared.sort(list, comparator);
//			if(ascending){
//				Collections.reverse(list);
//				assert(list.isEmpty() || list.get(0).length()<=list.get(list.size()-1).length()) :
//					list.get(0).length()+", "+list.get(list.size()-1).length();
//			}else{
//				assert(list.isEmpty() || list.get(0).length()>=list.get(list.size()-1).length()) :
//					list.get(0).length()+", "+list.get(list.size()-1).length();
//			}
		}
		assert(list.size()==outNum || list.size()*2L==outNum || UNIQUE_ONLY) : list.size()+", "+outNum;
		return list;
	}
	
	/**
	 * Writes deduplicated sequences and cluster information to output files.
	 * Handles multiple output formats including individual cluster files
	 * and statistics reports.
	 *
	 * @param clusterStatsFile Path for cluster statistics output
	 * @param t Timer for performance monitoring
	 */
	private void writeOutput(String clusterStatsFile, Timer t){
//		verbose=true;
//		assert(false) : (processedClusters==null)+", "+(processedClusters.isEmpty())+", "+outgraph+", "+out+", "+clusterFilePattern;
		if(processedClusters==null || processedClusters.isEmpty()){
			
			if(out!=null || clusterFilePattern!=null){

				ArrayList<Read> list=addToArray(codeMap, sort, true, addedToMain-containments);
				codeMap=null;

				if(sort){
					if(DISPLAY_PROGRESS){
						t.stop();
						outstream.println("Sorted output.             Time: "+t);
						Shared.printMemory();
						outstream.println();
						t.start();
					}
				}

				writeOutput(list);
			}
		}else{
			if(outgraph!=null){
				writeGraph(outgraph, processedClusters);
			}
			if(out!=null || clusterFilePattern!=null || clusterStatsFile!=null || outbest!=null){
				writeOutputClusters(clusterStatsFile, processedClusters);
			}
		}

		if(DISPLAY_PROGRESS){
			t.stop();
			outstream.println("Printed output.            Time: "+t);
			Shared.printMemory();
			outstream.println();
			t.start();
		}
	}
	

	
	/**
	 * Writes unclustered reads to the configured output file. For a pair, the first
	 * mate's discard flag determines whether both mates are written, first mate first.
	 * Marks each emitted read discarded. With multiple primary input files, assigns one
	 * numeric ID per emitted fragment, shared by its mates.
	 * @param list Reads in output order. Each entry is set to null as it is visited.
	 */
	private void writeOutput(ArrayList<Read> list){
		
		final ByteStreamWriter tsw=(out==null ? null : new ByteStreamWriter(out, overwrite, append, true));
		//TODO: Probable bug (JGI-377) - pattern-only fallback can leave out null, so tsw.start() dereferences null; not yet reproduced.
		if(verbose){System.err.println("Writing from array.");}
		tsw.start();
		
		HashSet<String> names=((uniqueNames && storeName) ?
				new HashSet<String>(Tools.min(Integer.MAX_VALUE, Tools.max((int)addedToMain, (int)(addedToMain*1.35)))) : null);
		long rid=0;
		for(int x=0; x<list.size(); x++){
			Read r=list.get(x);
			list.set(x, null);
			
			if(r.mate!=null && r.pairnum()!=0){r=r.mate;}
			
			if(!r.discarded()){
				rid++;
				
				for(int i=0; r!=null && i<2; i++){
					if(multipleInputFiles){r.numericID=rid;}
					if(names!=null){
						String name=(r.id==null ? ""+r.numericID : r.id);
						if(names.contains(name)){
							for(long j=0; j<Integer.MAX_VALUE; j++){
								String name2=name+"_dd"+j;
								if(r.mate!=null){name2+=(" /"+(i+1));}
								if(!names.contains(name2)){
									r.id=name2;
									names.add(name2);
									break;
								}
							}
						}else{
							names.add(name);
						}
					}
					tsw.println(r);
					r.setDiscarded(true);
					r=r.mate;
				}
			}
		}
		if(verbose){System.err.println("Shutting down tsw "+tsw.fname);}
		tsw.poisonAndWait();
	}
	

	/**
	 * Writes the configured cluster outputs. Statistics use the full cluster before
	 * representative selection and have their own minimum cluster size.
	 * @param clusterStatsFile Optional destination for cluster sizes and tetramer frequencies
	 * @param clist Clusters sorted in place. The sequence-output loop clears each unit
	 *        reference it visits and marks processed reads discarded.
	 */
	private void writeOutputClusters(String clusterStatsFile, ArrayList<ArrayList<Unit>> clist){
		
//		Shared.sort(clist, CLUSTER_LENGTH_COMPARATOR);
		clist.sort(CLUSTER_LENGTH_COMPARATOR);
		
		if(verbose){System.err.println("Writing clusters.");}
		
		final ByteStreamWriter tswAll=(out==null ? null : new ByteStreamWriter(out, overwrite, append, true));
		if(tswAll!=null){tswAll.start();}
		ByteStreamWriter tswCluster=null;
		ByteStreamWriter tswBest=null;
		
		if(outbest!=null){
			tswBest=new ByteStreamWriter(outbest, overwrite, append, true);
			tswBest.start();
		}
		
		TextStreamWriter csf=null;
		if(clusterStatsFile!=null){
			csf=new TextStreamWriter(clusterStatsFile, overwrite, false, false);
			csf.start();
			csf.print("#Name\tsize\t"+nmerLength+"-mer frequencies\n");
		}
		
		HashSet<String> names=((uniqueNames && storeName) ?
				new HashSet<String>(Tools.min(Integer.MAX_VALUE, Tools.max((int)addedToMain, (int)(addedToMain*1.35)))) : null);
		long rid=0;
		final long[] nmerCounts=new long[maxNmer+1];
		
		final StringBuilder sb=new StringBuilder(64);
		
		for(int cnum=0; cnum<clist.size(); cnum++){
			final ArrayList<Unit> alu=clist.get(cnum);
//			clist.set(cnum, null); //This breaks subsequent output processing
			
			if(alu.size()<minClusterSize){
				if(verbose){System.err.println("Ignoring small cluster "+cnum+", size "+alu.size());}

				if(csf!=null && alu.size()>=minClusterSizeForStats){
					float[] profile=makeNmerProfile(alu, nmerCounts);
					sb.append("Cluster_");
					sb.append(cnum);
					sb.append('\t');
					sb.append(alu.size());
					sb.append('\t');
					for(float f : profile){
						sb.append(Tools.format("%.5f ", f));
					}
					sb.setCharAt(sb.length()-1, '\n');
					csf.print(sb.toString());
					sb.setLength(0);
				}
			}else{
				if(verbose){System.err.println("Writing cluster "+cnum+", size "+alu.size());}
				
				if(clusterFilePattern!=null){
					if(tswCluster!=null){
						if(verbose){System.err.println("Shutting down tswCluster "+tswCluster.fname);}
						tswCluster.poisonAndWait();
						tswCluster=null;
					}
					tswCluster=new ByteStreamWriter(clusterFilePattern.replaceFirst("%", ""+cnum), overwrite, append, true);
					if(verbose){System.err.println("Starting tswCluster "+tswCluster.fname);}
					tswCluster.start();
				}

				if(csf!=null && alu.size()>=minClusterSizeForStats){
					float[] profile=makeNmerProfile(alu, nmerCounts);
					sb.append("Cluster_");
					sb.append(cnum);
					sb.append('\t');
					sb.append(alu.size());
					sb.append('\t');
					for(float f : profile){
						sb.append(Tools.format("%.5f ", f));
					}
					sb.setCharAt(sb.length()-1, '\n');
					csf.print(sb.toString());
					sb.setLength(0);
				}
				
				if(pickBestRepresentativePerCluster){
					pickBestRepresenative(alu, true);
				}
				
				if(outbest!=null){
					Unit u=pickBestRepresenative((ArrayList<Unit>)alu.clone(), false);
					tswBest.println(u.r);
					if(u.r.mate!=null){tswBest.println(u.r.mate);}
				}

				for(int contig=0; contig<alu.size(); contig++){
					final Unit u0=alu.get(contig);
					alu.set(contig, null);
					Read r=u0.r;
					if(r.mate!=null && r.pairnum()!=0){r=r.mate;}

					if(!r.discarded()){
						rid++;

						for(int i=0; r!=null && i<2; i++){
							assert(r.pairnum()==i) : i+", "+r.pairnum()+", "+(r.mate==null ? 9 : r.mate.pairnum());
							Unit u=(Unit)r.obj;
							if(verbose){System.err.println("Writing read "+r.id);}
							r.numericID=rid;
							if(renameClusters){
								sb.append("Cluster_");
								sb.append(cnum);
								sb.append(",contig_");
								sb.append(contig);
								if(u.offsetValid()){
									sb.append(",pos_");
									sb.append(u.offset());
								}
								if(r.mate!=null){sb.append(" /"+(i+1));}
								r.id=(r.id==null ? sb.toString() : r.id+"\t"+sb);
								sb.setLength(0);
							}else if(names!=null){
								String name=(r.id==null ? ""+r.numericID : r.id);
								if(names.contains(name)){
									for(long j=0; j<Integer.MAX_VALUE; j++){
										String name2=name+"_dd"+j;
										if(!names.contains(name2)){
											r.id=name2;
											names.add(name2);
											break;
										}
									}
								}else{
									names.add(name);
								}
							}
							if(tswAll!=null){tswAll.println(r);}
							if(tswCluster!=null){tswCluster.println(r);}
							r.setDiscarded(true);
							r=r.mate;
						}
					}
				}
			}
		}
		if(csf!=null){
			if(verbose){System.err.println("Shutting down csf "+csf.fname);}
			csf.poisonAndWait();
		}
		if(tswBest!=null){
			if(verbose){System.err.println("Shutting down tswBest "+tswBest.fname);}
			tswBest.poisonAndWait();
		}
		if(tswAll!=null){
			if(verbose){System.err.println("Shutting down tswAll "+tswAll.fname);}
			tswAll.poisonAndWait();
		}
		if(tswCluster!=null){
			if(verbose){System.err.println("Shutting down tswCluster "+tswCluster.fname);}
			tswCluster.poisonAndWait();
		}
	}
	

	/**
	 * Writes a directed DOT graph for clusters meeting the minimum cluster size.
	 * Mate edges run from the first read to its mate. Overlap edges run from u1 to u2.
	 * @param graphFile Graph output path, or null to skip writing
	 * @param clist Cluster list, sorted in place by the cluster length comparator
	 */
	private void writeGraph(String graphFile, ArrayList<ArrayList<Unit>> clist){
//		Shared.sort(clist, CLUSTER_LENGTH_COMPARATOR);
		clist.sort(CLUSTER_LENGTH_COMPARATOR);
		
		if(verbose){System.err.println("Writing overlap graph.");}
		
		final TextStreamWriter tsw=(graphFile==null ? null : new TextStreamWriter(graphFile, overwrite, append, true));
		if(tsw!=null){
			tsw.start();
			tsw.print("digraph G {\n");
		}

		for(int cnum=0; cnum<clist.size(); cnum++){
			final ArrayList<Unit> alu=clist.get(cnum);
//			clist.set(cnum, null); //This breaks subsequent output processing
//			Shared.sort(alu); //TODO: Remove

			if(alu.size()<minClusterSize){
				if(verbose){System.err.println("Ignoring small cluster "+cnum+", size "+alu.size());}
			}else{
				if(verbose){System.err.println("Processing cluster "+cnum+", size "+alu.size());}

				for(int contig=0; contig<alu.size(); contig++){
					final Unit u0=alu.get(contig);
//					alu.set(contig, null); //This breaks subsequent output processing
					Read r=u0.r;
					if(r.mate!=null && r.pairnum()!=0){r=r.mate;}
					
					{
						for(int i=0; r!=null && i<2; i++){
							assert(r.pairnum()==i) : i+", "+r.pairnum()+", "+(r.mate==null ? 9 : r.mate.pairnum());
							Unit u=(Unit)r.obj;
							if(verbose){System.err.println("Writing read "+r.id);}
							
							if(tsw!=null){
								tsw.print("\t"+toGraphName(r)+"\n");
								if(r.mate!=null && r.pairnum()==0){
									Read r2=r.mate;
									tsw.print(toGraphName(r)+" -> "+toGraphName(r2)+" [label=mate]");
								}
								if(u.overlapList!=null){
									for(Overlap o : u.overlapList){
										if(u==o.u1){
											Read r2=o.u2.r;
											tsw.print("\t"+toGraphName(r)+" -> "+toGraphName(r2)+" [label=\""+o.toLabel()+"\"]\n");
										}
									}
								}
							}
							r=r.mate;
						}
					}
				}
			}
		}
		
		if(tsw!=null){
			tsw.print("}\n");
			if(verbose){System.err.println("Shutting down tswAll "+tsw.fname);}
			tsw.poisonAndWait();
		}
	}
	
	/** Uses the numeric ID when graph nodes are numbered or the read has no name.
	 * Numeric IDs include a one-based pair suffix for paired reads or when requested.
	 * For a named node, replaces spaces and tabs in the read ID with underscores. */
	private static String toGraphName(Read r){
		if(NUMBER_GRAPH_NODES || r.id==null){
			return r.numericID+((ADD_PAIRNUM_TO_NAME || r.mate!=null) ? "."+(r.pairnum()+1) : "");
		}else{
			return r.id.replace(' ', '_').replace('\t', '_');
		}
	}
	
	/**
	 * Selects a representative near the upper median read length. The absolute length
	 * difference divided by (medianLength+1) must be less than 0.05. Among eligible
	 * reads, minimizes (expected errors per base + 0.001) times (1 + 10 * deviation),
	 * where deviation is that length fraction. Equal scores keep the first candidate.
	 * @param alu Cluster in candidate order
	 * @param clearList Replace the contents of a nonempty cluster with its selected unit
	 * @return Selected unit, or null for a null or empty cluster
	 */
	private Unit pickBestRepresenative(ArrayList<Unit> alu, boolean clearList){
		if(alu==null || alu.isEmpty()){return null;}
		float[] quality=new float[alu.size()];
		int[] lengths=new int[alu.size()];
		for(int i=0; i<alu.size(); i++){
			Unit u=alu.get(i);
			int len=u.r.length();
			quality[i]=u.r.expectedErrors(true, 0)/len;
			lengths[i]=len;
		}
		Arrays.sort(quality);
		Arrays.sort(lengths);
		int medianLength=lengths[lengths.length/2];
		float bestQuality=quality[0];
		
		float currentBestQuality=9999999;
		Unit best=null;
		for(int i=0; i<alu.size(); i++){
			Unit u=alu.get(i);
			int len=u.r.length();
			float deviation=Tools.absdif(len, medianLength)*1f/(medianLength+1);
			if(deviation<0.05){
				float qual=u.r.expectedErrors(true, 0)/len;
				qual=(qual+.001f)*(1+10*deviation);
				if(qual<currentBestQuality || best==null){
					currentBestQuality=qual;
					best=u;
				}
			}
		}
		if(clearList){
			alu.clear();
			alu.add(best);
		}
		return best;
	}
	
	/**
	 * Hashes the sequence in forward order. A Unit stores the minimum and
	 * maximum of the forward and reverse-complement hashes.
	 * @param bases DNA sequence as byte array
	 * @return 64-bit hash value
	 */
	public static long hash(byte[] bases){
		long code=bases.length;
		for(int i=0; i<bases.length; i++){
			byte b=bases[i];
			int mode=(int)(code&31);
			assert(hashcodes[b]!=null) : "Invalid sequence character: '"+(char)b+"'";
			code=code^hashcodes[b][mode];
			code=Long.rotateLeft(code, 1);
		}
		return code;
	}
	
	
	/**
	 * Computes hash code for reverse complement of DNA sequence.
	 * Used for canonical sequence comparison regardless of strand orientation.
	 * @param bases DNA sequence as byte array
	 * @return 64-bit hash value of reverse complement
	 */
	public static long hashReversed(byte[] bases){
		long code=bases.length;
		for(int i=bases.length-1; i>=0; i--){
			byte b=bases[i];
			assert(hashcodes[b]!=null) : "Invalid sequence character: '"+(char)b+"'";
			b=baseToComplementExtended[b];
			int mode=(int)(code&31);
			code=code^hashcodes[b][mode];
			code=Long.rotateLeft(code, 1);
		}
		return code;
	}
	
	
	/**
	 * Compares bases from the left with complemented bases from the right
	 * through the midpoint. The first unequal pair determines the result.
	 * @param bases DNA sequence as byte array
	 * @return True if the forward byte is smaller or all compared pairs tie.
	 * Also returns true for null or empty input or when reverse complements are ignored.
	 */
	public static boolean isCanonical(byte[] bases){
		if(ignoreReverseComplement || bases==null || bases.length==0){return true;}
		final int lim=(bases.length+1)/2;
		for(int i=0, j=bases.length-1; i<lim; i++, j--){
			byte a=bases[i], b=baseToComplementExtended[bases[j]];
			if(a<b){return true;}
			if(b<a){return false;}
		}
		assert((bases.length&1)==0 || bases[lim-1]==baseToComplementExtended[bases[lim-1]]) :
			bases.length+", "+lim+", "+bases[lim-1]+", "+(char)bases[lim-1]+(bases.length<1000 ? "\n'"+new String(bases)+"'\n" : ""); //palindrome absorb
		return true; //palindrome
	}
	
	
	/**
	 * Fills one row per symbol with successive 64-bit values from a generator seeded with 1.
	 * @param symbols Number of symbol rows
	 * @param modes Number of hash modes per row
	 * @return New table indexed first by symbol and then by mode
	 */
	private static synchronized long[][] makeCodes(int symbols, int modes){
		Random randy=shared.Shared.random(1);
		long[][] r=new long[symbols][modes];
		for(int i=0; i<symbols; i++){
			for(int j=0; j<modes; j++){
				r[i][j]=randy.nextLong();
			}
		}
		return r;
	}
	
//	/** Handles IUPAC codes */
//	private static synchronized long[][] makeCodes2(int modes){
//		long[][] r0=makeCodes(26, modes);
//		long[][] r=new long[Tools.max('Z','z')+1][];
//		for(int i=0; i<26; i++){
//			char c=(char)('A'+i);
//			r[c]=r[Tools.toLowerCase(c)]=r0[i];
//		}
//		return r;
//	}
	
	/**
	 * Builds the hash table for all 128 ASCII codes. Each lowercase letter
	 * shares its uppercase letter's row. Other ASCII codes keep their own rows.
	 * @param modes Number of hash modes per row
	 * @return New table indexed by ASCII code and hash mode
	 */
	private static synchronized long[][] makeCodes2(int modes){
		long[][] r=makeCodes(128, modes);
		
		for(int i=0; i<26; i++){
			char c=(char)('A'+i);
			r[Tools.toLowerCase(c)]=r[c];
		}
		return r;
	}
	
	/**
	 * Writes a read to the optional duplicate output. An unpaired read is written alone.
	 * For a pair, only a call on the first mate writes output. It writes both mates
	 * in first-to-second order while holding the writer lock.
	 * @param r Read selected for duplicate output by the caller
	 */
	private void addDupe(Read r){
		if(dupeWriter==null){return;}
		if(r.mate==null || r.pairnum()==0){
			synchronized(dupeWriter){
				dupeWriter.println(r);
				if(r.mate!=null){
					dupeWriter.println(r.mate);
				}
			}
		}
	}
	
	
	/** Worker thread for maximum spanning tree conversion of overlap clusters.
	 * Processes clusters to remove redundant edges while preserving connectivity. */
	private final class MstThread extends Thread{

		public MstThread(){}
		
		@Override
		public void run(){
			
			ArrayList<Unit> cluster=null;
			while((cluster=nextCluster())!=null){
				makeMst(cluster);
				processedT.add(cluster);
			}
				
		}
		
		/**
		 * Grows a spanning tree from the first unit. Polls overlaps in their natural
		 * order and retains a valid edge when it reaches an unvisited endpoint.
		 * @param cluster Overlap-connected units whose adjacency lists are updated in place
		 */
		public void makeMst(ArrayList<Unit> cluster){
			assert(heap.isEmpty());
			unvisit(cluster);
			for(Unit u : cluster){
				u.flags&=~Unit.VISIT_MASK;
				Shared.sort(u.overlapList);
			}
			{
				Unit u=cluster.get(0);
				u.setVisited(true);
				heap.addAll(u.overlapList);
			}
//			assert(false) : cluster.size();
			while(!heap.isEmpty()){
				Overlap o=heap.poll();
				assert(!o.mst());
				if(!o.invalid()){
//					assert(o.u1.overlapList.contains(o)); //slow
//					assert(o.u2.overlapList.contains(o)); //slow
					assert(o.u1.visited() || o.u2.visited());
					final Unit u=(!o.u1.visited() ? o.u1 : !o.u2.visited() ? o.u2 : null);
					if(u!=null){
						o.setMst(true);
						u.setVisited(true);
						overlapsRetainedT++;
						overlapBasesRetainedT+=o.overlapLen;
						for(Overlap o2 : u.overlapList){
							if(o2.mst()){
								//do nothing
							}else if(!o2.u1.visited() || !o2.u2.visited()){
								if(heap.size()>=Integer.MAX_VALUE){
									removeInvalid(heap);
								}
								heap.add(o2);
							}else if(!o2.invalid()){
								o2.setInvalid(true);
								overlapsRemovedT++;
								overlapBasesRemovedT+=o2.overlapLen;
							}
						}
					}
				}
			}
			for(Unit u : cluster){
				ArrayList<Overlap> alo=u.overlapList;
				int removed=0;
				for(int i=0; i<alo.size(); i++){
					Overlap o=alo.get(i);
					if(o.invalid()){
						assert(!o.mst());
						alo.set(i, null);
						removed++;
					}else{
						assert(o.mst());
					}
				}
				if(removed>0){
					Tools.condenseStrict(alo);
					alo.trimToSize();
				}
			}
		}
		
		/** Rebuilds the worker's priority queue with only the overlaps whose invalid
		 * flag is clear. Called when the queue reaches its size limit. */
		private void removeInvalid(PriorityQueue<Overlap> heap){
			ArrayList<Overlap> valid=new ArrayList<Overlap>(heap.size());
			for(Overlap o : heap){
				if(!o.invalid()){
					assert(!o.u1.visited() || !o.u2.visited());
					valid.add(o);
				}
			}
			heap.clear();
			heap.addAll(valid);
		}


		/** Non-tree overlap objects newly invalidated after both endpoints were visited. */
		public long overlapsRemovedT=0;
		/** Sum of stored overlap lengths for objects counted by overlapsRemovedT. */
		public long overlapBasesRemovedT=0;
		/** Overlap objects marked as tree edges when they reach an unvisited endpoint. */
		public long overlapsRetainedT=0;
		/** Sum of stored overlap lengths for objects counted by overlapsRetainedT. */
		public long overlapBasesRetainedT=0;
		
		/** Worker-owned priority queue for the current spanning-tree traversal. */
		private final PriorityQueue<Overlap> heap=new PriorityQueue<Overlap>((1<<16)-1);
		/** Clusters processed by this worker; main transfers them after joining the worker. */
		private ArrayList<ArrayList<Unit>> processedT=new ArrayList<ArrayList<Unit>>();
	}
	
	
	/**
	 * Processes clustered sets of reads.
	 * @author Brian Bushnell
	 * @date Aug 9, 2013
	 *
	 */
	private final class ClusterThread extends Thread{
		
		/**
		 * Creates a cluster-processing worker and its optional private aligner.
		 * The outer removeCycles and absorbOverlap settings control cycle removal
		 * and merge dispatch; their constructor counterparts do not select those paths.
		 * @param fixMultiJoins_ Remove duplicate connections to the same neighbor
		 * @param canonicize_ Assign orientations relative to the first unit
		 * @param removeCycles_ Unused argument; processing reads the outer removeCycles field
		 * @param fixCanonContradictions_ Prune and split groups after orientation contradictions
		 * @param fixOffsetContradictions_ Generate offsets and prune contradictory connections
		 * @param mergeClusters_ Value stored in the currently unused mergeClustersT flag
		 * @param mergeLeaves_ Enable the unfinished leaf-merge hook when merging is requested
		 * @param mergeInner_ Enable the unfinished internal-merge hook when merging is requested
		 */
		public ClusterThread(boolean fixMultiJoins_, boolean canonicize_, boolean removeCycles_,
				boolean fixCanonContradictions_, boolean fixOffsetContradictions_, boolean mergeClusters_, boolean mergeLeaves_, boolean mergeInner_){
			fixMultiJoinsT=fixMultiJoins_;
			canonicizeT=canonicize_;
			fixCanonContradictionsT=fixCanonContradictions_;
			fixOffsetContradictionsT=fixOffsetContradictions_;
			mergeClustersT=mergeClusters_;
			mergeLeavesT=mergeLeaves_;
			mergeInnerT=mergeInner_;
			
//			assert(false) : fixMultiJoinsT+", "+canonicizeT+", "+fixCanonContradictionsT+", "+mergeLeavesT+", "+mergeInnerT;
			bandy=(maxEdits>0 ? BandedAligner.makeBandedAligner(bandwidth) : null);
//			assert(false) : fixMultiJoinsT+", "+canonicizeT+", "+fixCanonContradictionsT+", "+fixOffsetContradictionsT+", "+mergeClustersT+", "+removeCycles_;
		}
		
		@Override
		public void run(){
			try{
				runInner();
			}catch(Throwable failure){
				//Main joins these workers before output; a failed cluster must not look complete.
				KillSwitch.throwableKill(failure);
			}
		}

		/**
		 * Drains the cluster queue, ordering each group breadth-first before the
		 * configured connection, orientation, cycle, offset and merge passes.
		 * A failed consistency check can skip later passes without discarding the
		 * group. Pruning can publish singleton components and requeue larger ones.
		 * Buffers processed groups, publishing under the shared output-list lock
		 * at the buffer threshold and again when the queue is exhausted.
		 * Requires unpaired units for processing; run handles worker failures.
		 */
		private void runInner(){
			
			final ArrayList<Unit> temp=new ArrayList<Unit>(1000);
			
			ArrayList<Unit> cluster=null;
			while((cluster=nextCluster())!=null){
				
				if(EA){
					for(Unit u : cluster){assert(u.r.mate==null) : "Cluster processing/merging is not supported for paired reads, only cluster generation.";}
				}
				
//				for(Unit u : cluster){assert(!u.visited());}
				unvisit(cluster);
				
				reorderClusterBreadthFirst(cluster);
				int multiJoinCount=findMultiJoinsInCluster(cluster, fixMultiJoinsT);
				
				if(EA){
					for(Unit u : cluster){assert(!u.visited());}
				}
				
				boolean ok=true;
				if(multiJoinCount!=0){
					assert(multiJoinCount>0);
					multiJoinsFoundT+=multiJoinCount;
					if(!fixMultiJoinsT){
						multiJoinFailuresT++;
						ok=false;
					}
				}
				
				int canonContradictions=0;
				if(ok && canonicizeT){
					if(EA){
						for(Unit u : cluster){
							assert(!u.visited());
							assert(!u.canonContradiction());
							assert(!u.canonicized());
							if(u.overlapList!=null){
								for(Overlap o : u.overlapList){
									assert(!o.invalid());
									assert(!o.canonContradiction()) :
										o.u1.canonContradiction()+", "+o.u2.canonContradiction()+", "+cluster.contains(o.u1)+", "+cluster.contains(o.u2);
								}
							}
						}
					}
					canonContradictions=canonicizeClusterBreadthFirst(cluster, temp);
//					System.err.println("Canonicized cluster of size "+cluster.size()+"; contradictions = "+canonContradictions+"; canonicized = "+temp.size());
					temp.clear();
					for(Unit u : cluster){assert(!u.visited());}
					if(canonContradictions>0){
						canonContradictoryOverlapsT+=canonContradictions;
						canonContradictoryClustersT++;
						if(fixCanonContradictionsT){
							if(verbose){System.err.println("Pruning cluster to remove canonization contradictions.");}
							fullyPruneCluster(cluster, temp);
							if(verbose){System.err.println("Resulting size: "+cluster.size());}
							if(EA){
								for(Unit u : cluster){
									assert(!u.visited());
									assert(!u.canonContradiction());
									assert(u.canonicized());
									if(u.overlapList!=null){
										for(Overlap o : u.overlapList){
											assert(!o.invalid());
											assert(!o.canonContradiction());
											assert(o.type==FORWARD) : "\n"+o+"\n"+
											o.u1.canonContradiction()+", "+o.u2.canonContradiction()+", "+o.u1.canonicized()+", "+o.u2.canonicized()+
											"\n"+cluster.contains(o.u1)+", "+cluster.contains(o.u2)+", "+cluster.size();
										}
									}
								}
							}
						}else{
							ok=false;
						}
					}
				}
				
				int cycleOverlaps=0;
				if(ok){
					cycleOverlaps=findCycles(cluster, removeCycles);
					for(Unit u : cluster){assert(!u.visited());}
					if(cycleOverlaps>0){
						cycleOverlapsT+=cycleOverlaps;
						cycleClustersT++;
					}
				}
				
				int offsetContradictions=0;
				if(ok && fixOffsetContradictionsT){
					if(EA){
						for(Unit u : cluster){
							assert(!u.visited());
							assert(!u.offsetContradiction());
							assert(!u.offsetValid());
							assert(u.canonicized());
							if(u.overlapList!=null){
								for(Overlap o : u.overlapList){
									assert(!o.invalid());
									assert(!o.offsetContradiction());
									assert(o.type==FORWARD) : o;
								}
							}
						}
					}
					offsetContradictions=generateOffsetsBreadthFirst(cluster, temp);
//					System.err.println("Made offsets for cluster of size "+cluster.size()+"; contradictions = "+offsetContradictions+"; set = "+temp.size());
					temp.clear();
					for(Unit u : cluster){assert(!u.visited());}
					if(offsetContradictions>0){
						offsetContradictoryOverlapsT+=offsetContradictions;
						offsetContradictoryClustersT++;
						if(fixOffsetContradictionsT){
							if(verbose){System.err.println("Pruning cluster to remove offset contradictions.");}
							fullyPruneCluster(cluster, temp);
							if(verbose){System.err.println("Resulting size: "+cluster.size());}
							if(EA){
								for(Unit u : cluster){
									assert(!u.visited());
									assert(!u.offsetContradiction());
									assert(u.offsetValid());
									if(u.overlapList!=null){
										for(Overlap o : u.overlapList){
											assert(!o.invalid());
											assert(!o.offsetContradiction());
											assert(o.type==FORWARD) : o;
										}
									}
								}
							}
						}else{
							ok=false;
						}
					}
					if(ok){Shared.sort(cluster, UNIT_OFFSET_COMPARATOR);}
				}
				
				if(ok && absorbOverlap){
					mergeCluster(cluster);
				}
				
				processedClustersT.add(cluster);
				if(processedClustersT.size()>=threadMaxReadsToBuffer){
					synchronized(processedClusters){
						processedClusters.addAll(processedClustersT);
						processedClustersT.clear();
					}
				}
			}
			synchronized(processedClusters){
				processedClusters.addAll(processedClustersT);
				processedClustersT.clear();
			}
		}
		
		/**
		 * Keeps the first unit's component in the caller's cluster after pruning
		 * contradictory connections. Splits the remaining units into connected
		 * components, records singletons as processed, and queues larger components.
		 * @param cluster Cluster of at least two units, updated in place
		 * @param temp Empty traversal buffer, cleared before return
		 */
		private void fullyPruneCluster(ArrayList<Unit> cluster, ArrayList<Unit> temp){
			assert(cluster.size()>1) : cluster.size();
			ArrayList<Unit> pruned=pruneCluster(cluster, true, true, temp);
			assert(temp.isEmpty());
			assert(pruned==null || pruned.size()>0);
			while(pruned!=null){
				ArrayList<Unit> subcluster=pruned;
				for(Unit u : subcluster){
					u.clearVolatileFlags();
					if(u.overlapList!=null){
						for(Overlap o : u.overlapList){
							o.clearVolatileFlags();
						}
					}
				}
				assert(subcluster.size()>0);
				pruned=pruneCluster(subcluster, false, false, temp);
				assert(temp.isEmpty());
				assert(pruned==null || pruned.size()>0);
				assert(subcluster.size()>0);
				if(subcluster.size()==1){
					processedClustersT.add(subcluster);
				}else{
					assert(subcluster.size()>1);
					synchronized(clusterQueue){
						clusterQueue.add(subcluster);
					}
				}
			}
		}
		
		/**
		 * Returns for a singleton cluster. Otherwise dispatches to the enabled
		 * leaf and internal merge helpers in that order. Both helpers are unfinished.
		 * @param cluster Units selected for a merge attempt after cluster processing
		 */
		private void mergeCluster(ArrayList<Unit> cluster){
			if(cluster.size()==1){return;}
			if(mergeLeavesT){
				mergeLeaves(cluster);
			}
			if(mergeInnerT){
				mergeInner(cluster);
			}
		}
		
		/**
		 * Sorts each unit's overlap list and marks entries after the first for each neighbor.
		 * @param cluster Units whose overlap lists are scanned
		 * @param resolveProblems Remove the marked duplicates from each list as it is scanned
		 * @return Total duplicate entries encountered across the per-unit lists
		 */
		private int findMultiJoinsInCluster(ArrayList<Unit> cluster, boolean resolveProblems){
			if(cluster.size()<2){return 0;}
			int totalMultiJoins=0;
			for(Unit ua : cluster){
				ArrayList<Overlap> list=ua.overlapList;
				assert(list!=null);
				if(list.size()>1){
					Shared.sort(list);
					
					int multiJoins=0;
					for(int i=0; i<list.size(); i++){
						Overlap o=list.get(i);
						Unit ub=(o.u1==ua ? o.u2 : o.u1);
						assert(ua!=ub);
						assert(ua==o.u1 || ua==o.u2);
						if(ub.visited()){
							multiJoins++;
							multiJoinBasesFoundT+=o.overlapLen;
							if(!o.multiJoin()){o.setMultiJoin(true);}
							if(resolveProblems){list.set(i, null);}
						}else{
							ub.setVisited(true);
						}
					}
					
					if(multiJoins>0){
						totalMultiJoins+=multiJoins;
						if(resolveProblems){Tools.condenseStrict(list);}
					}
					
					//Retained duplicate entries share their neighbor's visit bit.
					for(int i=0; i<list.size(); i++){
						Overlap o=list.get(i);
						Unit ub=(o.u1==ua ? o.u2 : o.u1);
						assert(ua!=ub);
						assert(ua==o.u1 || ua==o.u2);
						assert(ub.visited() || (!resolveProblems && o.multiJoin())) :
							"Only retained duplicates may revisit a cleared neighbor (JGI-349); repair="+resolveProblems+
							", visited="+ub.visited()+", multiJoin="+o.multiJoin();
						if(ub.visited()){ub.setVisited(false);}
					}
				}
				
			}
			
			return totalMultiJoins;
		}
		
		/**
		 * Retains the component reachable from the first unit after pruning overlaps.
		 * @param cluster Nonempty cluster, replaced in place with the retained units
		 * @param pruneContradictoryNodes Cut connections to neighbors marked contradictory.
		 *        Requires pruning contradictory overlaps as well.
		 * @param pruneContradictoryOverlaps Cut overlaps marked contradictory
		 * @param visited Empty traversal buffer, cleared before return
		 * @return Units separated from the retained component, or null if all were reached
		 */
		private ArrayList<Unit> pruneCluster(ArrayList<Unit> cluster, boolean pruneContradictoryNodes, boolean pruneContradictoryOverlaps, ArrayList<Unit> visited){
			if(verbose){System.err.println("pruneCluster(size="+cluster.size()+", "+pruneContradictoryNodes+", "+pruneContradictoryOverlaps+")");}
			
			//pruneContradictoryOverlaps is less strict than pruneContradictoryNodes
			assert(pruneContradictoryOverlaps || !pruneContradictoryNodes);
			
			for(Unit ua : cluster){
				assert(!ua.visited());
				assert(ua.isPerfectlyTransitive()) : ua;
				if(ua.visited()){ua.setVisited(false);}
			}
			
			int prunedOverlaps=0;
			int visits=1;
			
			{
				final Unit root=cluster.get(0);
				assert(!root.contradiction());
				root.setVisited(true);
				visited.add(root);
			}
			
			for(int i=0; i<visited.size(); i++){
				Unit ua=visited.get(i);
				
				if(ua.visited() && (!ua.contradiction() || !pruneContradictoryNodes)){
					ArrayList<Overlap> list=ua.overlapList;
					if(list!=null){
						int removed=0;
						for(int j=0; j<list.size(); j++){
							Overlap o=list.get(j);
							Unit ub=(o.u1==ua ? o.u2 : o.u1);
							assert(o.u1==ua || o.u2==ua);
							assert(ua!=ub);
							assert(ub.valid());

							assert(!o.canonContradiction() || (ua.canonContradiction() || ub.canonContradiction())) :
								"\n"+o.canonContradiction()+", "+ua.canonContradiction()+", "+ub.canonContradiction();

							assert(!o.offsetContradiction() || (ua.offsetContradiction() || ub.offsetContradiction())) :
								"\n"+o.offsetContradiction()+", "+ua.offsetContradiction()+", "+ub.offsetContradiction();

//							assert(o.contradiction()==(ua.contradiction() && ub.contradiction())) :
//								"\n"+o.canonContradiction()+", "+o.offsetContradiction()+
//								"\n"+ua.canonContradiction()+", "+ua.offsetContradiction()+
//								"\n"+ub.canonContradiction()+", "+ub.offsetContradiction();

							final boolean remove=(pruneContradictoryNodes && ub.contradiction() || (pruneContradictoryOverlaps && o.contradiction()));
							if(!remove && !ub.visited()){
								ub.setVisited(true);
								visited.add(ub);
								visits++;
							}

							if(remove){
								if(!o.invalid()){o.setInvalid(true);}
								list.set(j, null);
								removed++;
								prunedOverlaps++;
							}else{
								assert(!o.invalid());
							}
						}
						if(removed>0){Tools.condenseStrict(list);}
					}
				}
			}
			
			if(verbose){System.err.println("cluster.size()="+cluster.size()+", visits="+visits+", visited.size()="+visited.size());}
			
//			if(visited.size()==11486){ //TODO: For testing. Remove.
//				for(int i=0; i<visited.size(); i++){
//					Unit u=visited.get(i);
//					assert(u.visited());
//					assert(!u.canonContradiction());
//					assert(u.canonicized());
//					for(Overlap o : u.overlapList){
//						assert(!o.canonContradiction());
//						assert(o.type==FORWARD) : "\n\no="+o+"\ni="+i+", u.overlapList.size="+u.overlapList.size()+"\n"+
//						o.u1.canonContradiction()+", "+o.u2.canonContradiction()+", "+o.u1.canonicized()+", "+o.u2.canonicized()+
//						"\n"+visited.contains(o.u1)+", "+visited.contains(o.u2)+", "+visited.size()+
//						"\n"+u.overlapList;
//					}
//				}
//			}
			
			final int numUnvisited=cluster.size()-visits;
			ArrayList<Unit> pruned=(numUnvisited==0 ? null : new ArrayList<Unit>(numUnvisited));
			assert(visits==visited.size());
			assert(visits>=1 && visits<=cluster.size());
			
			if(visits<cluster.size()){
				pruned=new ArrayList<Unit>(cluster.size()-visits);
				for(Unit ua : cluster){
					if(!ua.visited()){
						pruned.add(ua);
						ArrayList<Overlap> list=ua.overlapList;
						if(list!=null){
							int removed=0;
							for(int j=0; j<list.size(); j++){
								Overlap o=list.get(j);
								Unit ub=(o.u1==ua ? o.u2 : o.u1);
								assert(o.u1==ua || o.u2==ua);
								assert(ua!=ub);
								assert(ub.valid());

								if(ub.visited() || o.invalid()){
									assert(ub.visited()==o.invalid()) : "\n"+o+"\n"+ub;
									list.set(j, null);
									removed++;
								}
							}
							if(removed>0){Tools.condenseStrict(list);}
						}
					}
				}
				assert(pruned.size()==numUnvisited);
			}else{
				assert(prunedOverlaps==0) : "If this fails then I may need to mark overlaps to remove.";
			}
			for(Unit u : cluster){
				assert(u.isPerfectlyTransitive()) : u;
				if(EA){
					if(u.overlapList!=null){
						for(Overlap o : u.overlapList){assert(!o.invalid());}
					}
				}
				if(u.visited()){u.setVisited(false);}
			}
			cluster.clear();
			cluster.addAll(visited);
			cluster.trimToSize();
			
//			for(Unit u : cluster){
////				assert(u.canonicized());
//				for(Overlap o : u.overlapList){
//					assert(pruned==null || !pruned.contains(o.u1));
//					assert(pruned==null || !pruned.contains(o.u2));
//					assert(cluster.contains(o.u1));
//					assert(cluster.contains(o.u2));
//				}
//			}
//			if(pruned!=null){
//				for(Unit u : pruned){
//					for(Overlap o : u.overlapList){
//						assert(pruned.contains(o.u1));
//						assert(pruned.contains(o.u2));
//						assert(!cluster.contains(o.u1));
//						assert(!cluster.contains(o.u2));
//					}
//				}
//			}
			
			visited.clear();
			return pruned;
		}
		
		/**
		 * Marks a previously unexamined overlap as cyclic if its other endpoint
		 * has already been reached. Each unit must be reached by its turn in the scan.
		 * Cluster should already be ordered breadth-first. With assertions enabled,
		 * encountering an unreached unit fails the scan.
		 * @param cluster Nonempty cluster in breadth-first order
		 * @param remove Remove entries for cyclic overlaps from the units' overlap lists
		 * @return Number of overlaps newly marked cyclic during this scan
		 */
		private int findCycles(ArrayList<Unit> cluster, boolean remove){
			
			{
				final Unit root=cluster.get(0);
				assert(root.length()>=cluster.get(cluster.size()-1).length());
				root.setVisited(true);
			}
			int cycles=0;
			
			for(Unit ua : cluster){
				assert(ua.visited());
				ArrayList<Overlap> list=ua.overlapList;
				if(list!=null){
					int removed=0;
					for(int i=0; i<list.size(); i++){
						Overlap o=list.get(i);
						Unit ub=(o.u1==ua ? o.u2 : o.u1);
						assert(o.u1==ua || o.u2==ua);
						assert(ua!=ub);
						assert(ub.valid());

						if(!o.visited()){
							o.setVisited(true);
							if(ub.visited()){
								if(!o.cyclic()){
									o.setCyclic(true);
									cycles++;
								}
							}else{
								ub.setVisited(true);
							}
						}
						if(remove && o.cyclic()){
							list.set(i, null);
							removed++;
						}
					}
					if(removed>0){Tools.condenseStrict(list);}
				}
			}
			
			for(Unit u : cluster){
				if(u.visited()){u.setVisited(false);}
				if(u.overlapList!=null){
					for(Overlap o : u.overlapList){
						if(o.visited()){o.setVisited(false);}
					}
				}
			}
			
			return cycles;
		}
		
		/**
		 * Propagates offsets from the first unit, initially at zero. Finds the minimum
		 * of zero and the valid offsets without an offset contradiction. Subtracts
		 * that minimum from every valid offset in the traversal list.
		 * @param cluster Cluster already in breadth-first order
		 * @param temp Empty traversal list, populated with the units reached
		 * @return Number of offset contradictions reported during traversal
		 */
		private int generateOffsetsBreadthFirst(ArrayList<Unit> cluster, ArrayList<Unit> temp){


			assert(temp!=null);
			assert(temp.isEmpty());
			{
				final Unit root=cluster.get(0);
				assert(root.length()>=cluster.get(cluster.size()-1).length());
				root.setOffset(0);
				temp.add(root);
			}
			
			int contradictions=0;
			for(int i=0; i<temp.size(); i++){
				Unit u=temp.get(i);
				assert(!u.visited()) : i;
				assert(u.offsetValid() || contradictions>0) : i+", "+temp.size()+", "+contradictions+"\n"+toString(temp);
				if(u.offsetValid() && !u.offsetContradiction()){
					contradictions+=setOffsetsNeighbors(u, temp);
					assert(contradictions==0 || (i>0 && temp.size()>2));
				}
			}
			
			normalizeClusterOffsets(temp);
			return contradictions;
		}

		/** Clears traversal visits and shifts valid coordinates by the noncontradictory minimum.
		 * The minimum includes zero and excludes invalid or contradictory offsets;
		 * the shift still includes valid contradictory offsets, which may remain negative.
		 * @param temp Nonnull list of units reached by the offset traversal
		 * @throws ArithmeticException If a shifted valid coordinate cannot be stored as a signed int */
		private void normalizeClusterOffsets(final ArrayList<Unit> temp){
			assert(temp!=null) : "Offset normalization requires the traversal list for visit cleanup and coordinate shifting";
			int min=0;
			for(Unit u : temp){
				if(u.visited()){u.setVisited(false);}
				if(u.overlapList!=null){
					for(Overlap o : u.overlapList){
						if(o.visited()){o.setVisited(false);}
					}
				}
				if(u.offsetValid() && !u.offsetContradiction()){
					min=Tools.min(min, u.offset());
				}
			}
			
			if(verbose){
				System.err.println("min offset = "+min);
			}
			
			for(Unit u : temp){
				if(u.offsetValid()){
					if(verbose){System.err.println("Set "+u.name()+" offset from "+u.offset+" to "+((long)u.offset-min));}
					//JGI-354: Reject an unrepresentable shift rather than store a wrapped valid coordinate.
					u.offset=Math.toIntExact((long)u.offset-min);
				}
			}
		}
		
		/**
		 * Visits the root and checks existing neighbor offsets for contradictions.
		 * Processes each unvisited overlap unless it has an offset contradiction.
		 * A neighbor with an offset contradiction is skipped.
		 * @param root Unvisited unit with a valid, noncontradictory offset
		 * @param temp Traversal list to which neighbors needing their first offset are appended
		 * @return Contradictions counted in the initial check of the root's overlaps
		 */
		private int setOffsetsNeighbors(final Unit root, final ArrayList<Unit> temp){
			if(verbose){System.err.println("\nsetOffsetsNeighbors("+root.name()+")\nroot.code1="+root.code1+"\n");}
			assert(root.valid());
			assert(!root.visited());
			assert(root.offsetValid());
			assert(!root.offsetContradiction());
			root.setVisited(true);
			if(root.overlapList==null){return 0;}
			final int contradictions=countOffsetContradictions(root, false);
			if(verbose){System.err.println("\ncontradictions="+contradictions);}
			for(Overlap o : root.overlapList){
				Unit u=(o.u1==root ? o.u2 : o.u1);
				assert(o.u1==root || o.u2==root);
				assert(root!=u);
				assert(u.valid());
				
				if(verbose){System.err.println("\nProcessing Overlap "+o);}
				if(!o.visited() && !o.offsetContradiction()){
					o.setVisited(true);
					if(!u.offsetContradiction()){
						if(verbose){System.err.println("Calling setOffset:  "+o);}
						if(!u.offsetValid()){temp.add(u);}
						boolean b=setOffset(root, u, o);
						if(verbose){System.err.println("Finished setOffset: "+o);}
						
//						if(x>0){
//							if(verbose){System.err.println("\n*********************************************");}
//							if(verbose){System.err.println("Problem detected with contig "+u.name());}
//							if(verbose){System.err.println("*********************************************\n");}
//							verbose=true;
//							int y2=countOffsetContradictions(root, false);
//							assert(contradictions==y2);
//						}
						
						assert(b) : "\n"+contradictions+", "+o.offsetContradiction()+", "+root.offsetContradiction()+", "+u.offsetContradiction()+"\n"
							+root.offsetValid()+", "+u.offsetValid()+", "+OVERLAP_TYPE_NAMES[o.type]+"\n"+b
							+fixMultiJoins; //This assertion can fail if a multijoin is present
						assert(u.offsetValid());
					}
				}
			}
			return contradictions;
		}
		
		/** Flags the overlap and neighbor when the neighbor's valid offset disagrees
		 * with the position implied by the overlap. Counts the disagreement and flags
		 * the root if includeKnown is true or the neighbor had no offset contradiction. */
		private int countOffsetContradictions(Unit root, boolean includeKnown){
			if(verbose){System.err.println("\ncountContradictions("+root.name()+", "+includeKnown+")\nroot.code1="+root.code1+"\n");}
			assert(root.valid());
			assert(root.visited());
			assert(root.offsetValid());
//			assert(!root.offsetContradiction());
			if(root.overlapList==null){return 0;}
			int contradictions=0;
			for(Overlap o : root.overlapList){
				Unit u=(o.u1==root ? o.u2 : o.u1);
				assert(o.u1==root || o.u2==root);
				assert(root!=u);
				assert(u.valid());

				if(verbose){System.err.println("\nOverlap "+o+"\nu="+u.name()+", offsetValid="+u.offsetValid());}
				
				boolean contradictory=(u.offsetValid() && u.offset()!=calcOffset(root, u, o));
				if(verbose){System.err.println("contradictory=            \t"+contradictory);}
				if(contradictory){
					if(includeKnown || !u.offsetContradiction()){
						contradictions++;
						if(!root.offsetContradiction()){root.setOffsetContradiction(true);}
					}
					if(!o.offsetContradiction()){o.setOffsetContradiction(true);}
					if(!u.offsetContradiction()){u.setOffsetContradiction(true);}
				}
				assert(contradictory==o.offsetContradiction()) : contradictory+", "+o.offsetContradiction();
				if(verbose){
					System.err.println("root.offsetContradiction()=\t"+root.offsetContradiction());
					System.err.println("u.offsetContradiction()=   \t"+u.offsetContradiction());
					System.err.println("o.offsetContradiction()=   \t"+o.offsetContradiction());
					System.err.println("contradictions=           \t"+contradictions);
				}
			}
			if(verbose){System.err.println("Final contradictions="+contradictions+"\n");}
			return contradictions;
		}
		
		/**
		 * Orients connected units relative to the first unit, keeping its orientation.
		 * @param cluster Nonempty cluster in breadth-first order
		 * @param temp Empty traversal list. On return it contains the discovered units
		 *        with their visit flags cleared.
		 * @return Sum of the orientation contradictions counted during the traversal
		 */
		private int canonicizeClusterBreadthFirst(ArrayList<Unit> cluster, ArrayList<Unit> temp){

			assert(temp!=null);
			assert(temp.isEmpty());
			{
				final Unit root=cluster.get(0);
				assert(root.length()>=cluster.get(cluster.size()-1).length());
				root.setCanonicized(true);
				temp.add(root);
			}
			
			int contradictions=0;
			for(int i=0; i<temp.size(); i++){
				final Unit u=temp.get(i);
				assert(!u.visited()) : i;
				assert(u.canonicized() || contradictions>0) : i+", "+temp.size()+", "+contradictions+"\n"+toString(temp);
				if(u.canonicized() && !u.canonContradiction()){
					contradictions+=canonicizeNeighbors(u, temp);
					assert(contradictions==0 || (i>0 && temp.size()>2));

					if(u.overlapList!=null){
						for(Overlap o : u.overlapList){
							assert(o.type==FORWARD || o.canonContradiction() || o.u1.canonContradiction() || o.u2.canonContradiction()) :
								o+"\n"+contradictions+", "+o.canonContradiction()+", "+o.u1.canonContradiction()+", "+o.u2.canonContradiction()+
								"\n"+o.u1.canonicized()+", "+o.u2.canonicized()+", "+o.u1.visited()+", "+o.u2.visited();
						}
					}
				}
				
//				if(u.r.numericID==59462 || u.r.numericID==56439){ //TODO: remove
//					System.err.println("\nid="+u.r.numericID+", canonicized="+u.canonicized()+", contradiction="+u.canonContradiction()+", visited="+u.visited());
//					for(Overlap o : u.overlapList){
//						Unit u2=(o.u1==u ? o.u2 : o.u1);
//						assert(o.u1==u || o.u2==u);
//						assert(u2!=u);
//						assert(u2.valid());
//						System.err.println("o = "+o);
//						System.err.println("o.contradiction="+o.canonContradiction());
//						System.err.println("u2.id="+u2.r.numericID+", canonicized="+u2.canonicized()+", contradiction="+u2.canonContradiction()+", visited="+u.visited());
//					}
//				}
			}

			for(Unit u : temp){
				if(u.visited()){u.setVisited(false);}
				if(EA){
					if(u.overlapList!=null){
						for(Overlap o : u.overlapList){assert(!o.visited());}
					}
				}
			}
			
			return contradictions;
		}
		
		/**
		 * Checks for orientation conflicts before orienting neighbors. Skips overlaps
		 * and neighbors marked with an orientation contradiction.
		 * @param root Oriented unit to visit
		 * @param canonicized Traversal list to which newly oriented neighbors are appended
		 * @return Contradictions counted by the initial check of this unit's overlaps
		 */
		private int canonicizeNeighbors(Unit root, ArrayList<Unit> canonicized){
			if(verbose){System.err.println("\ncanonicizeNeighbors("+root.name()+")\nroot.code1="+root.code1+"\n");}
			assert(root.valid());
			assert(!root.visited());
			assert(root.canonicized());
			assert(!root.canonContradiction());
			root.setVisited(true);
			if(root.overlapList==null){return 0;}
			final int contradictions=countCanonContradictions(root, false);
			if(verbose){System.err.println("\ncontradictions="+contradictions);}
			for(Overlap o : root.overlapList){
				Unit u=(o.u1==root ? o.u2 : o.u1);
				assert(o.u1==root || o.u2==root);
				assert(root!=u);
				assert(u.valid());
				
				if(verbose){System.err.println("\nProcessing Overlap "+o);}
				if(!o.canonContradiction()){
					if(!u.canonContradiction()){
						boolean b=u.canonicized();
						int dir=o.type;
						if(verbose){System.err.println("Calling canonicize:  "+o);}
						int x=canonicize(root, u, o);
						if(verbose){System.err.println("Finished canonicize: "+o);}
						
//						if(x>0){
//							if(verbose){System.err.println("\n*********************************************");}
//							if(verbose){System.err.println("Problem detected with contig "+u.name());}
//							if(verbose){System.err.println("*********************************************\n");}
//							verbose=true;
//							int y2=countCanonContradictions(root, false);
//							assert(contradictions==y2);
//						}
						
						assert(x==0 || (u.canonicized() && (o.type==FORWARDRC || o.type==REVERSERC)));
						assert(x==0) : "\n"+x+", "+contradictions+", "+o.canonContradiction()+", "+root.canonContradiction()+", "+u.canonContradiction()+"\n"
							+root.canonicized()+", "+u.canonicized()+", "+OVERLAP_TYPE_NAMES[o.type]+"\n"+b+", "+dir
							+fixMultiJoins; //This assertion can fail if a multijoin is present
						if(!u.canonicized()){
							u.setCanonicized(true);
							canonicized.add(u);
						}
						assert(u.canonicized());
					}
				}
			}
			if(EA){
				for(Overlap o : root.overlapList){
					assert(o.type==FORWARD || o.canonContradiction() || o.u1.canonContradiction() || o.u2.canonContradiction()) :
						o+"\n"+contradictions+", "+o.canonContradiction()+", "+o.u1.canonContradiction()+", "+o.u2.canonContradiction()+", "+root.canonContradiction()+
						"\n"+o.u1.canonicized()+", "+o.u2.canonicized()+", "+o.u1.visited()+", "+o.u2.visited();
				}
			}
			return contradictions;
		}
		
		/** Marks reverse-complement overlaps to neighbors that already have an assigned orientation.
		 * Counts each such overlap if includeKnown is true or its neighbor has no recorded
		 * orientation contradiction yet. Marks both endpoints when counting a contradiction. */
		private int countCanonContradictions(Unit root, boolean includeKnown){
			if(verbose){System.err.println("\ncountContradictions("+root.name()+", "+includeKnown+")\nroot.code1="+root.code1+"\n");}
			assert(root.valid());
			assert(root.visited());
			assert(root.canonicized());
//			assert(!root.canonContradiction());
			if(root.overlapList==null){return 0;}
			int contradictions=0;
			for(Overlap o : root.overlapList){
				Unit ub=(o.u1==root ? o.u2 : o.u1);
				assert(o.u1==root || o.u2==root);
				assert(root!=ub);
				assert(ub.valid());

				if(verbose){System.err.println("\nOverlap "+o+"\nu="+ub.name()+", canonicized="+ub.canonicized());}
				
				boolean contradictory=(ub.canonicized() && (o.type==FORWARDRC || o.type==REVERSERC));
				if(verbose){System.err.println("contradictory=            \t"+contradictory);}
				if(contradictory){
					if(!o.canonContradiction()){o.setCanonContradiction(true);}
					if(includeKnown || !ub.canonContradiction()){
						contradictions++;
						if(!root.canonContradiction()){root.setCanonContradiction(true);}
						if(!ub.canonContradiction()){ub.setCanonContradiction(true);}
					}
				}

				assert(!o.canonContradiction() || (root.canonContradiction() || ub.canonContradiction())) :
					"\n"+contradictory+", "+o.canonContradiction()+", "+root.canonContradiction()+", "+ub.canonContradiction();
				
				assert(contradictory==o.canonContradiction()) : contradictory+", "+o.canonContradiction();
				if(verbose){
					System.err.println("root.canonContradiction()=\t"+root.canonContradiction());
					System.err.println("u.canonContradiction()=   \t"+ub.canonContradiction());
					System.err.println("o.canonContradiction()=   \t"+o.canonContradiction());
					System.err.println("contradictions=           \t"+contradictions);
				}
			}
			if(verbose){System.err.println("Final contradictions="+contradictions+"\n");}
			return contradictions;
		}
		
		/**
		 * Formats a cluster for assertion diagnostics. Before formatting, replaces
		 * each read's ID in place with its zero-based position in the supplied list.
		 * @param cluster Units in display order
		 * @return Named sequences followed by each unit's list of overlap neighbors
		 */
		private String toString(ArrayList<Unit> cluster){
			for(int i=0; i<cluster.size(); i++){
				Unit u=cluster.get(i);
				u.r.id=""+i;
			}
			StringBuilder sb=new StringBuilder(1000);
			for(Unit u : cluster){
				sb.append(">"+u.name()+"\n");
				sb.append(new String(u.bases()));
				sb.append("\n");
			}
			sb.append("\n*****\n");
			for(Unit u : cluster){
				sb.append("\n"+u.name()+":");
				if(u.overlapList!=null){
					for(Overlap o : u.overlapList){
						Unit ub=(o.u1==u ? o.u2 : o.u1);
						sb.append(" "+ub.name());
					}
				}
			}
			sb.append("\n");
			return sb.toString();
		}
		
		/**
		 * Formats the cluster's overlap neighbors for debugging. Replaces each
		 * read's ID in place with its zero-based position in the supplied list.
		 * @param cluster Units in display order
		 * @return One adjacency list per unit, with neighbor names in overlap-list order
		 */
		private String toShortString(ArrayList<Unit> cluster){
			for(int i=0; i<cluster.size(); i++){
				Unit u=cluster.get(i);
				u.r.id=""+i;
			}
			StringBuilder sb=new StringBuilder(1000);
			for(Unit u : cluster){
				sb.append("\n"+u.name()+":");
				if(u.overlapList!=null){
					for(Overlap o : u.overlapList){
						Unit ub=(o.u1==u ? o.u2 : o.u1);
						sb.append(" "+ub.name());
					}
				}
			}
			sb.append("\n");
			return sb.toString();
		}
		
		
		/**
		 * Converts the connecting overlap to forward traversal on success. When it flips
		 * the neighbor, it updates each of that unit's incident overlaps.
		 * @param root Unit from which the neighbor was reached
		 * @param u2 Neighbor whose orientation may change
		 * @param o Overlap connecting the two units
		 * @return One if the required flip conflicts with an already assigned orientation,
		 *         otherwise zero
		 */
		private int canonicize(final Unit root, final Unit u2, final Overlap o){
			if(o.type==FORWARD){return 0;}
			if(o.type==FORWARDRC || o.type==REVERSERC){
				if(u2.canonicized()){return 1;}
				u2.reverseComplement();
				unitsFlippedT++;
				for(Overlap o2 : u2.overlapList){
					overlapsFlippedT++;
					o2.flip(u2, bandy);
				}
				assert(o.type==FORWARD || o.type==REVERSE) : OVERLAP_TYPE_NAMES[o.type];
			}
			if(o.type==REVERSE){o.reverseDirection();}
			assert(o.type==FORWARD);
			assert(o.test(bandy, o.edits+maxEdits));
			return 0;
		}
		
		
		/**
		 * Assigns the implied position to a neighbor with no valid offset. If the
		 * neighbor already has a valid offset, compares it with the implied position.
		 * @param root Positioned unit from which to propagate
		 * @param u2 Neighbor at the other endpoint
		 * @param o Forward overlap connecting the units
		 * @return True if the offset was assigned or the existing position agrees
		 */
		private boolean setOffset(final Unit root, final Unit u2, final Overlap o){
			assert(root.offsetValid());
			assert(!root.offsetContradiction());
			int offset=calcOffset(root, u2, o);
			
			if(u2.offsetValid()){return u2.offset()==offset;}
			u2.setOffset(offset);
			
			if(verbose){
				System.err.println("\nroot = "+(root.name()==null ? root.r.numericID+"" : root.name())+", u2 = "+(u2.name()==null ? u2.r.numericID+"" : u2.name())
						+"\no = "+o
						+"\nroot.offset = "+root.offset()
						+"\nu2.offset = "+u2.offset());
			}
			
			return true;
		}
		
		
		/** For a forward overlap, returns the root offset plus the overlap start
		 * on the root minus the overlap start on the neighbor, in bases.
		 * @throws ArithmeticException If the implied coordinate cannot be stored as a signed int */
		private int calcOffset(final Unit root, final Unit ub, final Overlap o){
			assert(root.offsetValid());
			//JGI-354: Widen both operations before range checking, including during contradiction checks.
			if(o.type==FORWARD){
				if(root==o.u1){
					final long dif=(long)o.start1-o.start2;
					if(verbose){System.err.println("root==o.u1=="+root.name()+", start1="+o.start1+"; u2==o.u2=="+ub.name()+", start2="+o.start2+", dif="+dif);}
					return Math.toIntExact(root.offset+dif);
				}else{
					final long dif=(long)o.start2-o.start1;
					if(verbose){System.err.println("root==o.u2=="+root.name()+", start2="+o.start2+"; u2==o.u1=="+ub.name()+", start1="+o.start1+", dif="+dif);}
					return Math.toIntExact(root.offset+dif);
				}
			}else{
				assert(false) : o;
				throw new RuntimeException("TODO");
			}
		}
		
		
		/**
		 * Unfinished leaf-merging hook. Its body contains a failing assertion
		 * followed by an empty per-unit loop.
		 * @param cluster Units reserved for leaf merging
		 */
		private void mergeLeaves(ArrayList<Unit> cluster){
			assert(false) : "TODO";
			for(Unit u : cluster){
				
			}
		}
		
		/**
		 * Unfinished internal-unit merging hook. Its body contains a failing
		 * assertion followed by an empty per-unit loop.
		 * @param cluster Units reserved for internal merging
		 */
		private void mergeInner(ArrayList<Unit> cluster){
			assert(false) : "TODO";
			for(Unit u : cluster){
				
			}
		}

		/** Completed components buffered before synchronized publication to processedClusters.
		 * Contradiction pruning also adds singleton components here. */
		private ArrayList<ArrayList<Unit>> processedClustersT=new ArrayList<ArrayList<Unit>>(threadMaxReadsToBuffer);

		/** Reserved leaf-merge count; the unfinished merge helpers do not update it. */
		long leafMergesT=0;
		/** Reserved internal-merge count; the unfinished merge helpers do not update it. */
		long innerMergesT=0;
		/** Reserved leaf-merge base total; the unfinished merge helpers do not update it. */
		long leafBaseMergesT=0;
		/** Reserved internal-merge base total; the unfinished merge helpers do not update it. */
		long innerBaseMergesT=0;
		
		/** Cluster iterations that found duplicate-neighbor entries while repair was disabled. */
		long multiJoinFailuresT=0;
		/** Duplicate-neighbor entries reported across per-unit overlap lists. */
		long multiJoinsFoundT=0;
		/** Sum of stored overlap lengths for duplicate-neighbor entries. */
		long multiJoinBasesFoundT=0;
		/** Unit reverse-complement operations performed during orientation repair. */
		long unitsFlippedT=0;
		/** Incident-overlap flip operations performed when reversing units. */
		long overlapsFlippedT=0;
		/** Sum of orientation contradictions returned by cluster traversals. */
		long canonContradictoryOverlapsT=0;
		/** Cluster-processing iterations with one or more orientation contradictions. */
		long canonContradictoryClustersT=0;
		/** Sum of offset contradictions returned by offset propagation. */
		long offsetContradictoryOverlapsT=0;
		/** Cluster-processing iterations with one or more offset contradictions. */
		long offsetContradictoryClustersT=0;
		/** Overlap objects newly marked cyclic by findCycles. */
		long cycleOverlapsT=0;
		/** Cluster iterations that newly marked at least one cyclic overlap. */
		long cycleClustersT=0;
		
		/** Removes duplicate-neighbor entries during this worker's cluster processing. */
		private final boolean fixMultiJoinsT;
		/** Enables orientation traversal relative to the first unit in each cluster. */
		private final boolean canonicizeT;
		/** Enables pruning and component splitting after orientation contradictions. */
		private final boolean fixCanonContradictionsT;
		/** Enables offset generation and pruning of contradictory components. */
		private final boolean fixOffsetContradictionsT;
		/** Stored constructor request; currently not consulted by worker processing. */
		private final boolean mergeClustersT;
		/** Dispatches to the unfinished leaf-merging helper when mergeCluster is called. */
		private final boolean mergeLeavesT;
		/** Dispatches to the unfinished internal-merging helper when mergeCluster is called. */
		private final boolean mergeInnerT;
		/** Worker-owned aligner allocated for positive maxEdits, used by overlap flips and their assertions. */
		private final BandedAligner bandy;
	}

	
	/**
	 * Clears the visited flag on each marked unit before a new cluster traversal.
	 * @param cluster Units to prepare for spanning-tree construction or breadth-first ordering
	 */
	private void unvisit(ArrayList<Unit> cluster){
		for(Unit u : cluster){
			if(u.visited()){u.setVisited(false);}
		}
	}
	
	/**
	 * Starts at the first unit in natural order and follows overlaps breadth-first.
	 * Each reached unit's overlap list is sorted before its neighbors are visited.
	 * @param cluster Nonempty, overlap-connected cluster to reorder in place
	 */
	private void reorderClusterBreadthFirst(ArrayList<Unit> cluster){
		if(verbose){System.err.println("reorderClusterBreadthFirst");}
		
		final int size=cluster.size();
		Shared.sort(cluster); //Now it is in descending length
		final Unit root=cluster.get(0);
		assert(root.length()>=cluster.get(size-1).length()) : root.length()+", "+cluster.get(size-1).length()+", "+root.compareTo(cluster.get(size-1));
		
		ArrayList<Unit> breadthFirst=new ArrayList<Unit>(cluster.size());
		root.setVisited(true);
//		System.err.println("root="+root.name());
		breadthFirst.add(root);
		for(int i=0; i<breadthFirst.size(); i++){
			Unit u=breadthFirst.get(i);
			Shared.sort(u.overlapList); //Use Overlap.compareTo to order neighbors within this traversal step.
			if(u.overlapList!=null){
				for(Overlap o : u.overlapList){
					if(!o.u1.visited()){
						//					System.err.println("Visiting "+o.u1.name());
						o.u1.setVisited(true);
						breadthFirst.add(o.u1);
					}
					if(!o.u2.visited()){
						//					System.err.println("Visiting "+o.u2.name());
						o.u2.setVisited(true);
						breadthFirst.add(o.u2);
					}
				}
			}
		}
		for(Unit u : cluster){
			assert(u.visited());
			if(u.visited()){u.setVisited(false);}
			if(EA){
				if(u.overlapList!=null){
					for(Overlap o : u.overlapList){assert(!o.visited());}
				}
			}
		}
		assert(cluster.size()==breadthFirst.size());
		cluster.clear();
		cluster.addAll(breadthFirst);
	}
	

	
	/** Polls the shared queue under its lock. Returns the next cluster or null
	 * when the queue is empty. Each queued cluster must contain at least two units. */
	private ArrayList<Unit> nextCluster(){
		synchronized(clusterQueue){
			ArrayList<Unit> cluster=clusterQueue.poll();
			assert(cluster==null || cluster.size()>1);
//			while(cluster!=null && cluster.size()<2){
////				unmark(cluster);
//				processedClustersT.add(cluster);
//				cluster=clusterQueue.poll();
//			}
			return cluster;
		}
	}
	
	
	/**
	 * Creates Unit objects or uses ones already attached to reads.
	 * Places them in local storage and percolates them to shared storage (codeMap), removing exact duplicates.
	 * Also hashes tips and places these in shared affixMap.
	 * Looks for containments in the affix map.
	 * @author Brian Bushnell
	 * @date Jul 24, 2013
	 *
	 */
	private final class HashThread extends Thread{
		
		/**
		 * Creates a worker with a private queue over the already-created shared input streams,
		 * rotated by its assigned worker ID. Main retains responsibility for stream closure.
		 * Allocates a private aligner only for positive maxEdits with containment or overlap scanning.
		 * @param addToCodeMap_ Buffer subset-selected units in local whole-read hash buckets
		 * @param addToAffixMap_ Index new shared-map units when local buckets are merged
		 * @param findMatches_ Enable duplicate absorption during bucket insertion and merging
		 * @param findContainments_ Scan processed units for containments
		 * @param findOverlaps_ Scan processed units for overlaps
		 */
		public HashThread(boolean addToCodeMap_, boolean addToAffixMap_, boolean findMatches_, boolean findContainments_, boolean findOverlaps_){
			addToCodeMapT=addToCodeMap_;
			addToAffixMapT=addToAffixMap_;
			findContainmentsT=findContainments_;
			findOverlapsT=findOverlaps_;
			findMatchesT=findMatches_;
			tid=getTid();
			crisq=new ArrayDeque<ConcurrentReadInputStream>(crisa.length);
			for(int i=0; i<crisa.length; i++){
//				if(verbose){System.err.println("Adding to crisq.");}
				crisq.add(crisa[(i+tid)%crisa.length]);
			}
			bandy=(maxEdits>0 && (findOverlapsT || findContainmentsT) ? BandedAligner.makeBandedAligner(bandwidth) : null);
			
//			assert(addToCodeMapT) : "addToCodeMapT="+addToCodeMapT+", addToAffixMapT="+addToAffixMapT+", findContainmentsT="+findContainmentsT+
//			", findOverlapsT="+findOverlapsT+", findMatchesT="+findMatchesT+", convertToUpperCaseT="+convertToUpperCaseT+", numAffixMaps="+numAffixMaps;
		}
		
		@Override
		public void run(){
			try{
				runInner();
			}catch(Throwable failure){
				//Main joins these workers before output. A bare worker assertion used
				//to look like successful termination and publish incomplete groups.
				KillSwitch.throwableKill(failure);
			}
		}

		/**
		 * Processes batches from each queued shared stream and returns its list buffers.
		 * After each batch, merges local buckets if their key count or stored-base total exceeds
		 * its threshold; also flushes remaining buckets after each stream is exhausted.
		 * Clears references to the local map and conflict buffers at the end; main closes the shared streams.
		 */
		private void runInner(){
			
			ConcurrentReadInputStream cris=crisq.poll();
			
			while(cris!=null){
				ListNum<Read> ln=cris.nextList();
				ArrayList<Read> reads=(ln!=null ? ln.list : null);
				//			long xx=0;
				while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning
					
					for(Read r : reads){
						processReadOuter(r);
					}
					
					if(codeMapT!=null && (codeMapT.size()>threadMaxReadsToBuffer || basesStoredT>threadMaxBasesToBuffer)){
						assert(addToCodeMapT);
						long added=mergeMaps();
						addedToMainT+=added;
					}
					
					cris.returnList(ln);
					ln=cris.nextList();
					reads=(ln!=null ? ln.list : null);
				}
				cris.returnList(ln);
				if(codeMapT!=null && !codeMapT.isEmpty()){
					long added=mergeMaps();
					addedToMainT+=added;
				}
				cris=crisq.poll();
			}
			
			codeMapT=null;
			localConflictList=null;
			sharedConflictList=null;
		}
		
		/**
		 * Processes the first read and then its mate, if present. Skips the pair
		 * if the first read is too short on entry or a required lookup finds no
		 * matching unit in the code-map bucket.
		 * @return False if the pair was skipped, otherwise the first read's processRead result
		 */
		private boolean processReadOuter(Read r1){
			if(r1.length()<MINSCAF){return false;}
			Read r2=r1.mate;
			
			assert(r1.pairnum()==0);
			assert(r2==null || r2.pairnum()==1);
			
			if(!addToCodeMapT && r1.obj==null){
				if(r1.bases!=null && r1.length()>=MINSCAF){
					final Unit u=(r1.obj!=null ? (Unit)r1.obj : new Unit(r1));
					assert(u.r==r1 && (r1.obj==u || r1.obj==null));
					final long code=u.code1;
					r1.obj=u;
					assert(u.r==r1 && r1.obj==u);
					if(r2!=null && r2.obj==null){r2.obj=new Unit(r2);}
					
					//Check for subset membership
					final boolean inSet=u.inSet();
					if(inSet){
						final Long codeL=code;
						ArrayList<Unit> list=codeMap.get(codeL);
						boolean found=false;
						for(Unit u0 : list){
							//Replace with existing read
							if(u0.equals(u) && u0.r.numericID==r1.numericID){
								r1=u0.r;
								r2=r1.mate;
								found=true;
								break;
							}
						}
						assert(list!=null);
						if(!found){
							return false;
						}
					}
				}
			}
			boolean b=processRead(r1);
			if(r2!=null){processRead(r2);}
			return b;
		}
		
		/**
		 * Counts the read and its post-trim bases after both length checks pass,
		 * before checking subset membership.
		 * @return True if the read meets the minimum length before and after trimming
		 * and its unit belongs to the current subset
		 */
		private boolean processRead(Read r){
			if(r.length()<MINSCAF){return false;}

			final boolean inSet;
			if(!storeName){r.id=null;}
			if(!storeQuality){r.quality=null;}

			if(forceTrimLeft>0 || forceTrimRight>0){//Added at request of RQC team
				if(r!=null && r.length()>0){
					TrimRead.trimToPosition(r, forceTrimLeft>0 ? forceTrimLeft : 0, forceTrimRight>0 ? forceTrimRight : r.length(), 1);
				}
			}
			if(qTrimLeft || qTrimRight){
				TrimRead.trimFast(r, qTrimLeft, qTrimRight, trimQ, trimE, 0);
			}
			if(r.length()<MINSCAF){return false;}

			readsProcessedT++;
			basesProcessedT+=r.length();

			final Unit u=(r.obj!=null ? (Unit)r.obj : new Unit(r));
			assert(u.r==r && (r.obj==u || r.obj==null));
			final long code=u.code1;

			//Check for subset membership
			inSet=u.inSet();

			r.obj=u;
			assert(u.r==r && r.obj==u);
			if(r.mate!=null && r.mate.obj==null){r.mate.obj=new Unit(r.mate);}

			if(verbose){System.err.println("Generated "+code+" for sequence "+u.name()+"\t"+new String(r.bases, 0, Tools.min(40, r.length())));}

			if(addToCodeMapT && inSet){
				final Long codeL=code;
				ArrayList<Unit> list=codeMapT.get(codeL);
				if(list==null){
					if(verbose){System.err.println("Unique.");}
					list=new ArrayList<Unit>(1);
					list.add(u);
					basesStoredT+=r.length();
					codeMapT.put(codeL, list);
				}else{
					if(verbose){System.err.println("Exists.");}
					boolean match=false;
					if(findMatchesT){
						for(Unit u2 : list){
							if(pairedEqualsRC(u, u2)){
//								if(verbose && u.r.mate!=null && u2.r!=null && u2.r.mate!=null
//										&& u.r.mate.obj instanceof Unit && u2.r.mate.obj instanceof Unit){
//									Unit um=(Unit)u.r.mate.obj;
//									Unit u2m=(Unit)u2.r.mate.obj;
//									System.err.println("********");
//									System.err.println(u.r.toFastq());
//									System.err.println(u.r.mate.toFastq());
//									System.err.println("********");
//									System.err.println(u2.r.toFastq());
//									System.err.println(u2.r.mate.toFastq());
//									System.err.println("********");
//									System.err.println(u);
//									System.err.println(u2);
//									System.err.println(um);
//									System.err.println(u2m);
//									System.err.println("********");
//									System.err.println(u.equals(u2));
//									System.err.println(u.compareTo(u2));
//									System.err.println("********");
//									System.err.println(um.equals(u2m));
//									System.err.println(um.compareTo(u2m));
//									System.err.println("********");
//								}
								assert(u.r.mate==null || pairedEqualsRC((Unit)u.r.mate.obj, (Unit)u2.r.mate.obj)) :
									u.r.toFastq()+"\n"+u2.r.toFastq()+"\n"+u.r.mate.toFastq()+"\n"+u2.r.mate.toFastq()+
									"\n"+u+"\n"+u2+"\n"+u.r.mate.obj+"\n"+u2.r.mate.obj;
								match=true;
								u2.absorbMatch(u);
								if(UNIQUE_ONLY){
									synchronized(u2){
										if(u2.valid()){
											matchesT++;
											baseMatchesT+=u2.length();
											u2.setValid(false);
											addDupe(u2.r);
										}
									}
								}
								break;
							}
						}
					}
					if(match){
						addDupe(r);
						matchesT++;
						baseMatchesT+=r.length();
						//							if(verbose){System.err.println("matchesT="+matchesT+", baseMatchesT="+baseMatchesT);}
					}else{
						collisionsT++;
						if(verbose){System.err.println("False collision; count = "+collisionsT);}
						list.add(u);
						basesStoredT+=r.length();
					}
				}
			}

			if(findContainmentsT){
				int x=findContainments(u);
			}

			if(findOverlapsT){
				int x=findOverlaps(u);
			}

			return inSet;
		}
		
		/**
		 * Scans canonical k-mer keys through the affix maps for valid, unequal candidates.
		 * Accepted containments invalidate candidates under their unit locks; UNIQUE_ONLY
		 * also invalidates the scanned unit. Newly invalidated reads are offered to addDupe.
		 * Accumulates removed-unit/base counts and candidate hits minus removals as collisions.
		 * An invalid scanned unit is skipped when the length-percentage floor and substitution
		 * allowance are nonpositive and required identity is at least 100 percent.
		 * @param u Unit whose bases are scanned as the containing sequence
		 * @return Candidate encounters, not distinct units; 0 on the initial validity shortcut,
		 * or -1 on the null-base or shorter-than-k shortcut
		 */
		private int findContainments(final Unit u){
			if(minLengthPercent<=0 && maxSubs<=0 && minIdentity>=100 && !u.valid()){return 0;}
			final byte[] bases=u.bases();
			final int shift=2*k;
			final int shift2=shift-2;
			final long mask=(shift>63 ? -1L : ~((-1L)<<shift));
			long kmer=0;
			long rkmer=0;
			int hits=0;
			int currentContainments=0;
			int len=0;
			
			if(bases==null || bases.length<k){return -1;}
			final LongM key=new LongM();
			
			for(int i=0; i<bases.length; i++){
				byte b=bases[i];
				long x=baseToNumber[b];
				long x2=baseToComplementNumber[b];
				kmer=((kmer<<2)|x)&mask;
				rkmer=((rkmer>>>2)|(x2<<shift2))&mask;
				if(HASH_NS || AminoAcid.isFullyDefined(b)){len++;}
				else{len=0; rkmer=0;}
//				if(verbose){System.err.println("Scanning i="+i+", kmer="+kmer+", rkmer="+rkmer+", bases="+new String(bases, Tools.max(0, i-k2), Tools.min(i+1, k)));}
				if(len>=k){
					key.set(Tools.max(kmer, rkmer)); //Canonical
					for(int am=0; am<affixMaps.length; am++){
						ArrayList<Unit> list=affixMaps[am].get(key);
						if(list!=null){
							for(Unit u2 : list){
								if(u!=u2 && !u.equals(u2)){
									if(u2.valid()){
										hits++;
										if(verbose){
											System.err.println("\nFound potential containment at am="+am+", i="+i+", key="+key.value()+
													", pre="+Arrays.toString(u2.prefixes)+", suf="+Arrays.toString(u2.suffixes)+
													", bases="+new String(bases, Tools.max(0, i-k2), Tools.min(i, k)));
										}
										if(u.contains(u2, i, key, bandy, am)){
											synchronized(u2){
												if(u2.valid()){
													currentContainments++;
													baseContainmentsT+=u2.length();
													u2.setValid(false);
													addDupe(u2.r);
												}
											}
											if(UNIQUE_ONLY){
												synchronized(u){
													if(u.valid()){
														currentContainments++;
														baseContainmentsT+=u.length();
														u.setValid(false);
														addDupe(u.r);
													}
												}
											}

											if(verbose){System.err.println("Added containment "+u2);}
										}
									}
								}
							}
						}
					}
				}
			}
//			assert(false) : hits+", "+currentContainments+", "+baseContainments+"\n"+containmentMapT+"\n";
			
			containmentCollisionsT+=(hits-currentContainments);
//			outstream.println("hits="+hits+", currentContainments="+currentContainments);
			containmentsT+=currentContainments;
			return hits;
		}
		
		/**
		 * Scans affix-map keys for valid, unequal, non-mate candidate encounters.
		 * When preventTransitiveOverlaps is enabled, skips same-cluster candidates and merges
		 * cluster IDs for accepted overlaps before the stored-duplicate check.
		 * Applies the configured edge-limit conditions before asking makeOverlap to accept an encounter.
		 * Adds a non-duplicate Overlap object to both endpoint lists under their respective unit locks,
		 * counting its stored length once. Duplicate comparison is on the Overlap, not just its endpoints.
		 * Removes already-recorded overlap encounters from hits before accumulating collision counts.
		 * @param u Unit whose bases supply the scanned k-mer windows
		 * @return Candidate hits after subtracting stored duplicates, or -1 for null bases or length below k
		 */
		private int findOverlaps(final Unit u){
//			if(minLengthPercent<=0 && maxSubs<=0 && minIdentity>=100 && !u.valid()){return 0;}
//			if(u.overlapList!=null){u.overlapList.clear();}
			final byte[] bases=u.bases();
			final int shift=2*k;
			final int shift2=shift-2;
			final long mask=(shift>63 ? -1L : ~((-1L)<<shift));
			long kmer=0;
			long rkmer=0;
			int hits=0;
			int currentOverlaps=0;
			int len=0;
			
			if(bases==null || bases.length<k){return -1;}
			final LongM key=new LongM();
			
			boolean quit=false;
			
			for(int i=0; i<bases.length && !quit; i++){
				byte b=bases[i];
				long x=baseToNumber[b];
				long x2=baseToComplementNumber[b];
				kmer=((kmer<<2)|x)&mask;
				rkmer=((rkmer>>>2)|(x2<<shift2))&mask;
				if(HASH_NS || AminoAcid.isFullyDefined(b)){len++;}
				else{len=0; rkmer=0;}
//				if(verbose){System.err.println("Scanning i="+i+", kmer="+kmer+", rkmer="+rkmer+", bases="+new String(bases, Tools.max(0, i-k2), Tools.min(i+1, k)));}
				if(len>=k){//valid key
					key.set(Tools.max(kmer, rkmer)); //Canonical key
					for(int am=0; am<affixMaps.length; am++){
						ArrayList<Unit> list=affixMaps[am].get(key);
						if(list!=null){//found a key collision
							for(Unit u2 : list){
								if(quit){break;}//too many edges
								int u1cluster=-1, u2cluster=-2;
								if(preventTransitiveOverlaps && u!=u2){
									u1cluster=u.determineCluster();
									u2cluster=u2.determineCluster();
								}
								if(u1cluster!=u2cluster && u!=u2 && !u.equals(u2) && u2.r!=u.r.mate){//TODO:  Not sure why identical things are banned...  possibly relates to avoiding inter-pair edges?
									if(u2.valid()){
										hits++;
										
//										boolean flag=(u.code1==-3676200394282040623L && u2.code1==-7034423913727372751L) ||
//												(u2.code1==-3676200394282040623L && u.code1==-7034423913727372751L);
										final boolean flag=false;
										if(verbose || flag){
											System.err.println("\nFound potential overlap at am="+am+", i="+i+", key="+key.value()+
													", pre="+Arrays.toString(u2.prefixes)+", suf="+Arrays.toString(u2.suffixes)+
													", bases="+new String(bases, Tools.max(0, i-k2), Tools.min(i, k)));
										}
										
										final Overlap o;
										if(maxEdges>1000000000 || u.overlapList==null || u2.overlapList==null ||
												(u.overlapList.size()<maxEdges && u2.overlapList.size()<maxEdges2)){
											 o=u.makeOverlap(u2, i, key, bandy, am);

										}else{
											o=null;
											if(u.overlapList.size()>maxEdges){quit=true;}
										}
										if(o!=null){
											
											if(preventTransitiveOverlaps){
												 mergeClusterIds(u1cluster, u2cluster);
											}
											
											assert(o.test(bandy, o.edits+maxEdits)) : o;
											if(verbose || flag){System.err.println("Created overlap "+o);}

											long comp=u.length()-u2.length();
											if(comp==0){comp=u.code1-u2.code1;}
											if(comp==0){comp=u.code2-u2.code2;}
											if(comp==0){comp=u.prefixes[0]-u2.prefixes[0];}
											if(comp==0){comp=u.suffixes[0]-u2.suffixes[0];}
											if(comp==0){comp=(u.r.numericID-u2.r.numericID);}
											assert(comp!=0) : u+", "+u2;
											Unit ua=(comp<0 ? u : u2);
											Unit ub=(comp<0 ? u2 : u);
											assert(ua!=ub);
											if(verbose || flag){
												System.err.println("ua="+ua.code1);
												System.err.println("ub="+ub.code1);
												System.err.println("u ="+u.code1);
												System.err.println("u2="+u2.code1);
												System.err.println("u.r ="+u.r.numericID);
												System.err.println("u2.r="+u2.r.numericID);
												System.err.println("ua contains o? "+ua.alreadyHas(o));
												System.err.println("ub contains o? "+ub.alreadyHas(o));
												System.err.println("ua.list="+ua.overlapList);
												System.err.println("ub.list="+ub.overlapList);
											}
											
//											assert(ua.alreadyHas(o)==ub.alreadyHas(o));
											
											final boolean uaContainedOverlap;
											
											synchronized(ua){
												if(ua.overlapList==null){ua.overlapList=new ArrayList<Overlap>(2);}
												if(!ua.overlapList.contains(o)){
													if(EA){
														synchronized(ub){
															assert(ub.overlapList==null || !ub.overlapList.contains(o)) :
																ua.alreadyHas(o)+", "+ub.alreadyHas(o)+"\n"+o+"\n"+ub.overlapList.get(ub.overlapList.indexOf(o))+
																"\nua.list="+ua.overlapList+"\nub.list="+ub.overlapList+"\nu.code1="+u.code1+"\nu2.code1="+u2.code1;
														}
													}
													currentOverlaps++;
													baseOverlapsT+=o.overlapLen;
													ua.overlapList.add(o);
													if(verbose || flag){System.err.println("Added overlap "+o);}
													uaContainedOverlap=false;
												}else{
													if(verbose || flag){System.err.println("Already contained overlap "+o);}
													hits--;
													uaContainedOverlap=true;
												}
											}
											
											if(!uaContainedOverlap){
												synchronized(ub){
													if(ub.overlapList==null){ub.overlapList=new ArrayList<Overlap>(2);}
													assert(!ub.overlapList.contains(o));
													ub.overlapList.add(o);
													if(verbose || flag){System.err.println("Added overlap "+o);}
												}
											}else{
												if(verbose || flag){System.err.println("Already contained overlap "+o);}
											}
											

//											assert(ua.alreadyHas(o));
//											assert(ub.alreadyHas(o));
//											assert(ua.overlapList.contains(o));
//											assert(ub.overlapList.contains(o));
											if(verbose || flag){
												System.err.println("ua contains o? "+ua.alreadyHas(o));
												System.err.println("ub contains o? "+ub.alreadyHas(o));
												System.err.println("ua.list="+ua.overlapList);
												System.err.println("ub.list="+ub.overlapList);
											}
										}
									}
								}
							}
						}
					}
				}
			}
			if(EA){
				synchronized(u){
					if(u.overlapList!=null && u.overlapList.isEmpty()){
						assert(false) : "Why would this happen?";
						u.overlapList=null;
					}
				}
			}
			
//			assert(hits==currentOverlaps) : hits+", "+currentOverlaps;
			
			overlapCollisionsT+=(hits-currentOverlaps);
//			outstream.println("hits="+hits+", currentOverlaps="+currentOverlaps);
			overlapsT+=currentOverlaps;
			return hits;
		}
		
		/**
		 * Merges the worker's subset-filtered units into the shared code map.
		 * New keys take the worker's entire list. For an existing key, appends each
		 * unit unless match detection is enabled and it matches an existing unit.
		 * Added units are eligible for indexing in the enabled affix maps.
		 * @return Number of units added to the shared code map across new and existing keys
		 */
		private long mergeMaps(){
			if(verbose){System.err.println("Merging maps.");}
			long novelReads=0, novelKeys=0;
			long collisionReads=0;
			long mergedReads=0;

			assert(localConflictList.isEmpty());
			assert(sharedConflictList.isEmpty());
			
			synchronized(codeMap){
				for(Long key : codeMapT.keySet()){
					if(codeMap.containsKey(key)){
						localConflictList.add(codeMapT.get(key));
						sharedConflictList.add(codeMap.get(key));
					}else{
						ArrayList<Unit> list=codeMapT.get(key);
						codeMap.put(key, list);
						addedList.addAll(list);
						novelReads+=list.size();
						novelKeys++;
					}
				}
			}
			
			if(verbose){System.err.println("Novel reads = "+novelReads+", conflicts = "+localConflictList.size());}
			
			for(int i=0; i<localConflictList.size(); i++){
				ArrayList<Unit> listT=localConflictList.get(i);
				ArrayList<Unit> list=sharedConflictList.get(i);
				synchronized(list){
					for(Unit u : listT){
						if(verbose){System.err.println("Processing novel unit "+u.name());}
						boolean match=false;
						if(findMatchesT){
							for(Unit u2 : list){
								if(pairedEqualsRC(u, u2)){
									u2.absorbMatch(u);
									if(UNIQUE_ONLY){
										synchronized(u2){
											if(u2.valid()){
												mergedReads++;
												baseMatchesT+=u2.length();
												u2.setValid(false);
												addDupe(u2.r);
											}
										}
									}
									match=true;
									break;
								}
							}
						}
						if(match){
							addDupe(u.r);
							mergedReads++;
							baseMatchesT+=u.length();
							if(verbose){System.err.println("matchesT="+matchesT+", baseMatchesT="+baseMatchesT);}
						}else{
							collisionReads++;
							if(verbose){System.err.println("False collision; count = "+collisionReads);}
							list.add(u);
							addedList.add(u);
						}
					}
				}
			}
			matchesT+=mergedReads;
			collisionsT+=collisionReads;
			if(verbose){System.err.println("Done Merging.");}
			if(verbose){System.err.println("mapT.size="+codeMapT.size()+", basesStoredT="+basesStoredT);}
			
			codeMapT.clear();
			localConflictList.clear();
			sharedConflictList.clear();
			
			if(!addedList.isEmpty()){
				if(addToAffixMapT){
					final LongM p=new LongM(-1, true);
					assert(affixMaps!=null);
					assert(affixMaps[0]!=null || (affixMaps.length>1 && affixMaps[1]!=null));
					
					for(int i=0; i<numAffixMaps; i++){
						HashMap<LongM, ArrayList<Unit>> map=affixMaps[i];
						if(map!=null && (i>0 || !ignoreAffix1)){
							synchronized(map){
								for(Unit u : addedList){
									final long prefix=u.prefixes[i], suffix=u.suffixes[i];
									if(verbose){System.err.println("Processing affixes for "+u.name());}
									if(prefix!=-1 || prefix!=suffix){
										if(verbose){System.err.println("Using prefix "+prefix);}
										p.set(prefix);
										ArrayList<Unit> alu=map.get(p);
										if(alu==null){
											if(verbose){System.err.println("Made new alu for "+p);}
											alu=new ArrayList<Unit>(2);
											map.put(p.iCopy(), alu);
										}
										if(alu.size()<maxAffixCopies){
											if(verbose){System.err.println("Added "+u.name());}
											alu.add(u);
										}
										if(verbose){System.err.println(map.get(p));}
									}
									if(storeSuffix && prefix!=suffix){
										if(verbose){System.err.println("Using suffix "+suffix);}
										p.set(suffix);
										ArrayList<Unit> alu=map.get(p);
										if(alu==null){
											if(verbose){System.err.println("Made new alu for "+p);}
											alu=new ArrayList<Unit>(2);
											map.put(p.iCopy(), alu);
										}
										if(alu.size()<maxAffixCopies){
											if(verbose){System.err.println("Added "+u.name());}
											alu.add(u);
										}
										if(verbose){System.err.println(map.get(p));}
									}
								}
							}
						}
					}
				}
			}
			
			addedList.clear();
			basesStoredT=0;
			return collisionReads+novelReads;
		}
		
		/**
		 * Assigns a worker ID under the HashThread class lock. Each worker queues
		 * every input stream, starting at its ID modulo the number of streams.
		 * @return Value of the shared worker counter before incrementing it
		 */
		private int getTid(){
			synchronized(HashThread.class){
				int x=tcount;
				tcount++;
				return x;
			}
		}
		
		/** Local whole-read hash buckets; new bucket lists transfer by reference to the shared map. */
		private LinkedHashMap<Long, ArrayList<Unit>> codeMapT=new LinkedHashMap<Long, ArrayList<Unit>>(threadMaxReadsToBuffer*8);
		/** Units newly added to the shared map, buffered for optional affix indexing before this list is cleared. */
		private ArrayList<Unit> addedList=new ArrayList<Unit>(threadMaxReadsToBuffer);
		/** Local bucket references whose keys already exist in the shared map. */
		private ArrayList<ArrayList<Unit>> localConflictList=new ArrayList<ArrayList<Unit>>(threadMaxReadsToBuffer);
		/** Shared buckets paired with local conflicts; each bucket is updated under its own lock.
		 * This reference-list container belongs to the worker. */
		private ArrayList<ArrayList<Unit>> sharedConflictList=new ArrayList<ArrayList<Unit>>(threadMaxReadsToBuffer);
		
		/** Absorbed duplicate units plus representatives invalidated by UNIQUE_ONLY. */
		long matchesT=0;
		/** Sum of lengths counted by matchesT. */
		long baseMatchesT=0;
		/** Sum of lengths of units invalidated by this worker's containment scans. */
		long baseContainmentsT=0;
		/** Insertions into existing local or shared code buckets that were not absorbed as matches. */
		long collisionsT=0;
		/** Units invalidated by containment, including containing units under UNIQUE_ONLY. */
		long containmentsT=0;
		/** Containment candidate hits minus invalidated units, accumulated across scans. */
		long containmentCollisionsT=0;
		/** Post-trim bases inserted into local code buckets since the last mergeMaps flush. */
		long basesStoredT=0;
		/** Cumulative units inserted into the shared code map by this worker. */
		long addedToMainT=0;
		/** Individual reads passing both length checks, counted before subset membership is tested. */
		long readsProcessedT=0;
		/** Post-trim length sum for reads counted by readsProcessedT. */
		long basesProcessedT=0;
		/** New overlap objects accepted by this worker. */
		long overlapsT=0;
		/** Sum of stored overlap lengths for newly accepted objects. */
		long baseOverlapsT=0;
		/** Candidate hits, excluding already stored overlaps, minus newly accepted overlaps. */
		long overlapCollisionsT=0;
		
		/** Adds subset-accepted units to this worker's local code buckets. */
		private final boolean addToCodeMapT;
		/** Indexes newly merged shared-map units in the enabled affix maps. */
		private final boolean addToAffixMapT;
		/** Enables containment scans for processed units. */
		private final boolean findContainmentsT;
		/** Enables overlap scans for processed units. */
		private final boolean findOverlapsT;
		/** Enables duplicate comparison and absorption in local buckets and shared-bucket merges. */
		private final boolean findMatchesT;
//		private final boolean convertToUpperCaseT;
		/** Worker ID used to rotate visitation of the shared input streams. */
		private final int tid;
		/** Worker-owned visitation queue containing references to all shared input streams.
		 * Main closes the streams after the workers finish. */
		private final ArrayDeque<ConcurrentReadInputStream> crisq;
		/** Nullable worker-owned aligner, allocated for positive maxEdits when containment
		 * or overlap scanning is enabled. */
		private final BandedAligner bandy;
	}
	
	/**
	 * Tests equal-length base arrays for equality in the configured strand mode.
	 * With ignoreReverseComplement set, compares stored bytes. Otherwise compares
	 * b in reverse-complement order when the arrays have different canonical orientations.
	 * @param a First DNA sequence
	 * @param b Second DNA sequence
	 * @return True for identical references, including two nulls, or matching sequences.
	 * Returns false for one null array or unequal lengths.
	 */
	public static boolean equalsRC(byte[] a, byte[] b){
		if(a==b){return true;}
		if(a==null || b==null){return false;}
		if(a.length!=b.length){return false;}

		boolean ca=isCanonical(a);
		boolean cb=isCanonical(b);
		
		if(ca==cb){
			for(int i=0; i<a.length; i++){
				final byte aa=a[i], bb=b[i];
				if(aa!=bb){return false;}
			}
		}else{
			for(int i=0, j=b.length-1; i<a.length; i++, j--){
				final byte aa=a[i], bb=baseToComplementExtended[b[j]];
				if(aa!=bb){return false;}
			}
		}
		return true;
	}
	
	/**
	 * After equalsRC succeeds, if both reads are present, asserts that either
	 * both have mates or neither does. Reads with mates must also have
	 * the same canonical flag and pair number, and equal mate bases in stored order.
	 * @param ua First unit to test
	 * @param ub Second unit to test
	 * @return True if the units and any paired-read checks match
	 */
	public static boolean pairedEqualsRC(Unit ua, Unit ub){
		if(verbose){System.err.println("pairedEqualsRC("+ua.name()+", "+ub.name()+")");}
		if(verbose){System.err.println("ea");}
		boolean b=equalsRC(ua, ub);
		if(verbose){System.err.println("eb");}
		if(!b){return false;}
		if(verbose){System.err.println("ec");}
		
		if(ua.r!=null && ub.r!=null){
			if(verbose){System.err.println("ed");}
			assert((ua.r.mate==null)==(ub.r.mate==null));
			if(verbose){System.err.println("ee");}
			if(ua.r.mate!=null && ub.r.mate!=null){
				if(verbose){System.err.println("ef");}
				return ua.canonical()==ub.canonical() && ua.r.pairnum()==ub.r.pairnum() && Tools.compare(ua.r.mate.bases, ub.r.mate.bases)==0;
			}
			if(verbose){System.err.println("eg");}
		}
		if(verbose){System.err.println("eh");}
		return true;
	}
	
	/**
	 * Requires matching code1 and code2 values and matching first prefix and suffix
	 * hashes in corresponding canonical orientations, followed by a zero compareRC result.
	 * @param ua First unit to test
	 * @param ub Second unit to test
	 * @return True if the hashes, affixes and unit comparison all match
	 */
	private static boolean equalsRC(Unit ua, Unit ub){
		if(verbose){System.err.println("equalsRC("+ua.name()+", "+ub.name()+")");}
		return ua.code1==ub.code1 && ua.code2==ub.code2 && (ua.canonical()==ub.canonical() ? (ua.prefixes[0]==ub.prefixes[0] && ua.suffixes[0]==ub.suffixes[0]) :
			 (ua.prefixes[0]==ub.suffixes[0] && ua.suffixes[0]==ub.prefixes[0])) && compareRC(ua, ub)==0;
	}
	
	/**
	 * Compares the supplied units with compareRC. If they tie and both reads
	 * have mates, compares pair numbers in ascending order, then uses compareRC
	 * on the mate units to break a remaining tie.
	 * @param ua First unit to order
	 * @param ub Second unit to order
	 * @return Negative if ua sorts first, positive if ub sorts first, or zero for a tie
	 */
	public static int comparePairedRC(Unit ua, Unit ub){
		if(verbose){System.err.println("comparePairedRC("+ua.name()+", "+ub.name()+")");}
		int x=compareRC(ua, ub);
		if(x!=0){return x;}
		
		if(ua.r!=null && ub.r!=null && ua.r.mate!=null && ub.r.mate!=null){
			if(ua.r.pairnum()!=ub.r.pairnum()){return ua.r.pairnum()-ub.r.pairnum();}
			return compareRC((Unit)ua.r.mate.obj, (Unit)ub.r.mate.obj);
		}
		return 0;
	}
	
	//TODO
	//This is really for sorting by length.
	/**
	 * Orders units by decreasing length, then by name when REQUIRE_MATCHING_NAMES
	 * is enabled and both names are present. With two Read objects, compares base
	 * arrays in the orientations indicated by their canonical flags. Identical
	 * array references tie immediately, and a null array sorts first. Otherwise
	 * matching base sequences are ordered by pair number.
	 * If either Read is absent, compares the first prefix and suffix hashes in
	 * canonical order, then code1, code2 and pair number in increasing order.
	 * @param ua First unit to order
	 * @param ub Second unit to order
	 * @return Negative if ua sorts first, positive if ub sorts first, or zero for a tie.
	 * Identical unit references return zero immediately.
	 */
	private static int compareRC(Unit ua, Unit ub){
		if(verbose){System.err.println("compareRC("+ua.name()+", "+ub.name()+")");}
		if(ua==ub){return 0;}
		if(verbose){System.err.println("a");}
		if(verbose){System.err.println("a1");}
		if(ua.length()!=ub.length()){return ub.length()-ua.length();}
		if(verbose){System.err.println("a2");}
		
		if(REQUIRE_MATCHING_NAMES){
			if(ua.name()!=null && ub.name()!=null){
				int x=ua.name().compareTo(ub.name());
				if(x!=0){return x;}
			}
		}
		if(verbose){System.err.println("a3");}
		
		if(ua.r==null || ub.r==null){
			if(verbose){System.err.println("b");}
			if(verbose){System.err.println("b1");}
			if(ua.canonical()){
				if(verbose){System.err.println("c");}
				if(ub.canonical()){
					if(ua.prefixes[0]!=ub.prefixes[0]){return ua.prefixes[0]>ub.prefixes[0] ? 1 : -1;}
					if(ua.suffixes[0]!=ub.suffixes[0]){return ua.suffixes[0]>ub.suffixes[0] ? 1 : -1;}
				}else{
					if(ua.prefixes[0]!=ub.suffixes[0]){return ua.prefixes[0]>ub.suffixes[0] ? 1 : -1;}
					if(ua.suffixes[0]!=ub.prefixes[0]){return ua.suffixes[0]>ub.prefixes[0] ? 1 : -1;}
				}
			}else{
				if(verbose){System.err.println("d");}
				if(ub.canonical()){
					if(ua.suffixes[0]!=ub.prefixes[0]){return ua.suffixes[0]>ub.prefixes[0] ? 1 : -1;}
					if(ua.prefixes[0]!=ub.suffixes[0]){return ua.prefixes[0]>ub.suffixes[0] ? 1 : -1;}
				}else{
					if(ua.suffixes[0]!=ub.suffixes[0]){return ua.suffixes[0]>ub.suffixes[0] ? 1 : -1;}
					if(ua.prefixes[0]!=ub.prefixes[0]){return ua.prefixes[0]>ub.prefixes[0] ? 1 : -1;}
				}
			}
			if(verbose){System.err.println("e");}
			if(ua.code1!=ub.code1){return ua.code1>ub.code1 ? 1 : -1;}
			if(ua.code2!=ub.code2){return ua.code2>ub.code2 ? 1 : -1;}
			
			return ua.pairnum()-ub.pairnum();
		}
		if(verbose){System.err.println("f");}
		final byte[] a=ua.r.bases, b=ub.r.bases;
		if(a==b){return 0;}
		if(a==null || b==null){return a==null ? -1 : 1;}
		if(verbose){System.err.println("g");}
		
		if(ua.canonical()==ub.canonical()){
			if(verbose){System.err.println("h");}
			if(ua.canonical() && ub.canonical()){
				for(int i=0; i<a.length; i++){
					final byte aa=a[i], bb=b[i];
					if(aa!=bb){return aa-bb;}
				}
			}else{
				for(int i=a.length-1; i>=0; i--){
					final byte aa=baseToComplementExtended[a[i]], bb=baseToComplementExtended[b[i]];
					if(aa!=bb){return aa-bb;}
				}
			}
		}else{
			if(verbose){System.err.println("i");}
			if(ua.canonical()){
				for(int i=0, j=b.length-1; i<a.length; i++, j--){
					final byte aa=a[i], bb=baseToComplementExtended[b[j]];
					if(aa!=bb){return aa-bb;}
				}
			}else{
				for(int i=a.length-1, j=0; i>=0; i--, j++){
					final byte aa=baseToComplementExtended[a[i]], bb=b[j];
					if(aa!=bb){return aa-bb;}
				}
			}
		}
		
		if(verbose){System.err.println("j");}
		return ua.pairnum()-ub.pairnum();
	}
	
	/**
	 * Encodes a k-mer at the specified distance from either end of the sequence.
	 *
	 * @param bases DNA sequence
	 * @param prefix true for prefix hash, false for suffix hash
	 * @param k K-mer length for hashing
	 * @param skipInitialBases Number of bases between the selected end and the k-mer.
	 * For a sequence of at least k bases, the whole window must fit.
	 * @return Larger of the forward and reverse-complement encodings, or -1
	 * if the sequence is null or has fewer than k bases
	 */
	private static long hashTip(byte[] bases, boolean prefix, int k, int skipInitialBases){
		if(bases==null || bases.length<k){return -1;}

		final int shift=2*k;
		final int shift2=shift-2;
		final long mask=(shift>63 ? -1L : ~((-1L)<<shift));
		long kmer=0;
		long rkmer=0;
		int len=0;
		
		final int start=(prefix ? 0+skipInitialBases : bases.length-k-skipInitialBases);
		final int stop=start+k;

//		if(verbose){
//			System.err.println("\n"+new String(bases));
//			System.err.println("prefix="+prefix+", start="+start+", stop="+stop);
////			System.err.print(new String(bases));
//		}
		for(int i=start; i<stop; i++){
			byte b=bases[i];
//			if(verbose){System.err.print((char)b);}
			long x=baseToNumber[b];
			long x2=baseToComplementNumber[b];
			kmer=((kmer<<2)|x)&mask;
			rkmer=((rkmer>>>2)|(x2<<shift2))&mask;
			len++;
		}
		if(verbose){System.err.println(new String(bases, start, k)+" = "+Tools.max(kmer, rkmer));}
		assert(len==k) : len+","+k;
		return Tools.max(kmer, rkmer);
	}
	
	/** Returns the fixed allowance when the multiplier is zero; otherwise returns
	 * the larger of that allowance and the rounded length-times-multiplier value.
	 * @param maxEdits Fixed allowance
	 * @param minIdentityMult Length-based allowance multiplier
	 * @param len Length used to scale the allowance
	 * @return Effective edit or substitution allowance */
	private static final int calcMaxEdits(int maxEdits, float minIdentityMult, int len){
		return minIdentityMult==0 ? maxEdits : Tools.max(maxEdits, (int)Math.round(len*minIdentityMult));
	}
	
	
	/**
	 * Represents an overlap between two sequence units with alignment details.
	 * Stores overlap type, coordinates, length, and quality metrics for
	 * clustering and merging operations.
	 */
	private class Overlap implements Comparable<Overlap>{
		
		/**
		 * Stores an overlap and normalizes endpoint order and traversal direction.
		 * Unit references are retained; swapping endpoints or reversing traversal
		 * does not recompute the supplied length or error counts. Assertions check
		 * coordinates, type, span relationships and alignment validity, including
		 * the final forward traversal and unit ordering.
		 * @param u1_ First participating unit, distinct from u2_
		 * @param u2_ Second participating unit
		 * @param type_ FORWARD, FORWARDRC, REVERSE or REVERSERC traversal
		 * @param start1_ Inclusive traversal start in u1_
		 * @param start2_ Inclusive traversal start in u2_
		 * @param stop1_ Inclusive traversal end in u1_
		 * @param stop2_ Inclusive traversal end in u2_
		 * @param len_ Candidate overlap span retained through normalization
		 * @param mismatches_ Substitutions for direct scans, or edit distance for banded scans
		 * @param edits_ Banded edit distance, or 0 for direct scans
		 * @param bandy Optional aligner for assertion-enabled revalidation
		 */
		public Overlap(Unit u1_, Unit u2_, int type_, int start1_, int start2_, int stop1_, int stop2_, int len_, int mismatches_, int edits_, BandedAligner bandy){
			assert(u1_!=u2_);
			if(verbose){System.err.println("\nCreating an overlap.");}
			u1=u1_;
			u2=u2_;
			type=type_;
			start1=start1_;
			start2=start2_;
			stop1=stop1_;
			stop2=stop2_;
			overlapLen=len_;
			mismatches=mismatches_;
			edits=edits_;

			assert(Tools.absdif(Tools.absdif(start1, stop1), Tools.absdif(start2, stop2))<=maxEdits) : "\n"+this+"\n>1\n"+new String(u1.r.bases)+"\n>2\n"+new String(u2.r.bases)
				+"\n>1a\n"+new String(u1.r.bases, Tools.min(start1, stop1), Tools.max(start1, stop1)-Tools.min(start1, stop1)+1)
				+"\n>2a\n"+new String(u2.r.bases, Tools.min(start2, stop2), Tools.max(start2, stop2)-Tools.min(start2, stop2)+1);
			
			assert(start1>=0 && start1<=u1.length()) : "type "+type+": "+start1+", "+stop1+", "+u1.length()+", "+start2+", "+stop2+", "+u2.length();
			assert(stop1>=0 && stop1<=u1.length()) : "type "+type+": "+start1+", "+stop1+", "+u1.length()+", "+start2+", "+stop2+", "+u2.length();
			assert(start2>=0 && start2<=u2.length()) : "type "+type+": "+start1+", "+stop1+", "+u1.length()+", "+start2+", "+stop2+", "+u2.length();
			assert(stop2>=0 && stop2<=u2.length()) : "type "+type+": "+start1+", "+stop1+", "+u1.length()+", "+start2+", "+stop2+", "+u2.length();
			
			assert(type==FORWARD || type==FORWARDRC || type==REVERSE || type==REVERSERC);
			
			if(verbose){System.err.println(this);}
			
			assert(Tools.absdif(Tools.absdif(start1, stop1), Tools.absdif(start1, stop1))<=maxEdits);
			
			assert(test(bandy, edits+maxEdits)) : "\n"+this+"\n>1\n"+new String(u1.r.bases)+"\n>2\n"+new String(u2.r.bases)
				+"\n>1a\n"+new String(u1.r.bases, Tools.min(start1, stop1), Tools.max(start1, stop1)-Tools.min(start1, stop1)+1)
				+"\n>2a\n"+new String(u2.r.bases, Tools.min(start2, stop2), Tools.max(start2, stop2)-Tools.min(start2, stop2)+1);
			if(verbose){System.err.println("Passed test 1.");}
			
			
			assert(u1!=u2);
			u1.firstInOverlap(u2);
			u2.firstInOverlap(u1);
			assert(u1.length()!=u2.length() || u1.code1!=u2.code1 || u1.code2!=u2.code2 || (u1.r!=null && u1.r.mate!=null)) : "Collision? \n"+this+"\n"+u1+"\n"+u2;
			assert(u1.firstInOverlap(u2)!=u2.firstInOverlap(u1)) :
				"\nu1.firstInOverlap(u2)="+u1.firstInOverlap(u2)+"\nu2.firstInOverlap(u1)="+u2.firstInOverlap(u1)+"\nu1="+u1+"\nu2="+u2;
			
			if(!u1.firstInOverlap(u2)){
				if(verbose){System.err.println("\nSwapping.");}
				swap();
				if(verbose){System.err.println(this);}
				
				if(EA && !customBandwidth && !test(bandy, edits+maxEdits)){
					System.err.println("\n"+this);
					swap();
					System.err.println("\n"+this);
					assert(test(bandy, edits+maxEdits)) : "\n"+this+"\n>1\n"+new String(u1.r.bases)+"\n>2\n"+new String(u2.r.bases)+"\n";
					System.err.println("Passed test 2a, "+bandy.lastEdits+" edits.\n");
					swap();
					System.err.println("\n"+this);
					assert(test(bandy, edits+maxEdits)) : "\n"+this+"\n>1\n"+new String(u1.r.bases)+"\n>2\n"+new String(u2.r.bases)
						+"\n>1a\n"+new String(u1.r.bases, Tools.min(start1, stop1), Tools.max(start1, stop1)-Tools.min(start1, stop1)+1)
						+"\n>2a\n"+new String(u2.r.bases, Tools.min(start2, stop2), Tools.max(start2, stop2)-Tools.min(start2, stop2)+1);
					System.err.println("Passed test 2b, "+bandy.lastEdits+" edits.\n");
				}
				
				assert(customBandwidth || test(bandy, edits+maxEdits)) : "\n"+this+"\n>1\n"+new String(u1.r.bases)+"\n>2\n"+new String(u2.r.bases)
					+"\n>1a\n"+new String(u1.r.bases, Tools.min(start1, stop1), Tools.max(start1, stop1)-Tools.min(start1, stop1)+1)
					+"\n>2a\n"+new String(u2.r.bases, Tools.min(start2, stop2), Tools.max(start2, stop2)-Tools.min(start2, stop2)+1);
				if(verbose){System.err.println("Passed test 2.");}
			}
			
			if(type==REVERSE || type==REVERSERC){
				if(verbose){System.err.println("\nReversing.");}
				reverseDirection();
				if(verbose){System.err.println(this);}
				
				if(EA && !Shared.anomaly && !customBandwidth && bandy!=null && !test(bandy, edits+maxEdits)){
					Shared.anomaly=true;
					BandedAligner.verbose=true;
					System.err.println("\n********** Failed test 3, "+bandy.lastEdits+" edits. ***************\n");
					reverseDirection();
					System.err.println(this);
					assert(test(bandy, edits+maxEdits)) : "\n"+this+"\n>1\n"+new String(u1.r.bases)+"\n>2\n"+new String(u2.r.bases)+"\n";
					System.err.println("Passed test 3a, "+bandy.lastEdits+" edits.\n");
					reverseDirection();
					System.err.println(this);
					assert(test(bandy, edits+maxEdits)) : "\n"+this+"\n>1\n"+new String(u1.r.bases)+"\n>2\n"+new String(u2.r.bases)
						+"\n>1a\n"+new String(u1.r.bases, Tools.min(start1, stop1), Tools.max(start1, stop1)-Tools.min(start1, stop1)+1)
						+"\n>2a\n"+new String(u2.r.bases, Tools.min(start2, stop2), Tools.max(start2, stop2)-Tools.min(start2, stop2)+1);
					System.err.println("Passed test 3b, "+bandy.lastEdits+" edits.\n");
					BandedAligner.verbose=false;
				}
				
				assert(customBandwidth || test(bandy, edits+maxEdits)) : "\n"+this+"\n>1\n"+new String(u1.r.bases)+"\n>2\n"+new String(u2.r.bases)+"\n";
				if(verbose){System.err.println("Passed test 3.");}
			}
			//Now all overlaps should be FORWARD or FORWARDRC and u1 should be at least as big as u2
			assert(type==FORWARD || type==FORWARDRC);
			assert(u1.length()>=u2.length());
			assert(u1.firstInOverlap(u2));
			assert(!u2.firstInOverlap(u1));
			if(verbose){System.err.println("Finished overlap initialization.");}
		}

		/**
		 * Rechecks the overlap between its saved inclusive endpoints in its recorded orientation.
		 * @param bandy Aligner supporting fixed-span alignment, or null to allow only the substitution check
		 * @param editLimit Maximum distance for the alignment fallback. A nonpositive limit disables it.
		 * @return True if the substitution check or the fixed-span alignment accepts the overlap
		 */
		public boolean test(BandedAligner bandy, int editLimit){
			return testRecordedOverlap(u1.bases(), u2.bases(), start1, start2,
				stop1, stop2, type, bandy, editLimit);
		}

		/**
		 * Rechecks the saved terminal bounds, never the unaligned sequence tails.
		 * Compares bases within the saved spans, complementing the second sequence
		 * when the two traversal directions differ. Equal-length spans pass directly
		 * when substitutions are within the configured allowance. Otherwise a fixed-span
		 * alignment must have distance at most editLimit and score strictly greater
		 * than twice that distance.
		 */
		private boolean testRecordedOverlap(final byte[] a, final byte[] b,
			final int astart, final int bstart, final int astop, final int bstop,
			final int direction, final BandedAligner bandy, final int editLimit){
			assert(direction>=FORWARD && direction<=REVERSERC)
				: "Overlap revalidation requires a known orientation: "+direction;
			final int astep=(direction==FORWARD || direction==FORWARDRC ? 1 : -1);
			final int bstep=(direction==FORWARD || direction==REVERSERC ? 1 : -1);
			final boolean complement=(astep!=bstep);
			final int alen=(astop-astart)*astep+1, blen=(bstop-bstart)*bstep+1;
			assert(alen>0 && blen>0 && astart>=0 && astart<a.length && astop>=0 && astop<a.length
				&& bstart>=0 && bstart<b.length && bstop>=0 && bstop<b.length)
				: "Saved overlap endpoints must remain inside their source sequences: "+this;
			final int length=Tools.min(alen, blen);
			final int allowed=calcMaxEdits(maxSubs, minIdentityMult, direction==FORWARD ? length : b.length);
			int substitutions=0;
			for(int n=0, i=astart, j=bstart; n<length; n++, i+=astep, j+=bstep){
				final byte aa=a[i], bb=complement ? baseToComplementExtended[b[j]] : b[j];
				if(aa!=bb && (exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb)))){
					substitutions++;
					if(substitutions>allowed){break;}
				}
			}
			if(alen==blen && substitutions<=allowed){return true;}
			if(bandy==null || editLimit<1){return false;}
			final int distance=bandy.alignFixed(b, a, bstart, astart, bstop, astop, editLimit, exact, complement);
			return distance<=editLimit && bandy.score()>2*distance;
		}

		/**
		 * Compares stored overlap fields when the argument is an Overlap.
		 * @param o Object to compare; null and other types do not match
		 * @return True when the argument is an Overlap with equal stored fields
		 */
		@Override
		public boolean equals(Object o){
			return o instanceof Overlap && equals((Overlap)o);
		}
		
		/**
		 * Compares the two endpoint references in stored order, the overlap type,
		 * and both start and stop coordinate pairs.
		 * @param o Non-null overlap with endpoints in canonical order
		 * @return True when all of those fields match
		 */
		public boolean equals(Overlap o){
			if(this==o){return true;}
			assert(o!=null) : "*A*\n"+this+"\n"+o+"\n"+u1+"\n"+u2;
			assert(u1!=null && u2!=null) : "*B*\n"+this+"\n"+o+"\n"+u1+"\n"+u2;
			assert(u1!=o.u2 || u2!=o.u1) : "*C*\n"+this+"\n"+o+"\n"+u1.firstInOverlap(u2)+"\n"+o.u1.firstInOverlap(o.u2)+"\n"+u1+"\n"+u2;
			return (u1==o.u1 && u2==o.u2 && type==o.type && start1==o.start1 && start2==o.start2 && stop1==o.stop1 && stop2==o.stop2)
					;//|| (u1==o.u2 && u2==o.u1 && type==reverseType(o.type) && start1==o.start2 && start2==o.start1);
		}
		
//		public int compareTo(Overlap o){
//			int a=compareTo2(o);
//			int b=o.compareTo2(this);
//			assert(a==-b) : "\n"+this+"\n"+o+"\na="+a+", b="+b+", equals="+this.equals(o)
//				+"\nu1.compareTo(o.u1)="+u1.compareTo(o.u1)+"\no.u1.compareTo(u1)="+o.u1.compareTo(u1)
//				+"\nu2.compareTo(o.u2)="+u2.compareTo(o.u2)+"\no.u2.compareTo(u2)="+o.u2.compareTo(u2);
//			return a;
//		}
		
		/**
		 * Orders overlaps by decreasing score (length minus 50 times the sum of
		 * mismatches and edits), then decreasing overlap length. Ties use reverse
		 * Unit order on u1 then u2, then increasing type, start1, stop1, start2
		 * and stop2. Unequal overlaps still tied use increasing u1.unitID then u2.unitID.
		 * @param o Overlap to compare with this one
		 * @return Negative if this overlap sorts first, positive if it sorts later, or zero for a tie
		 */
		@Override
		public int compareTo(Overlap o){
			int score1=overlapLen-50*(mismatches+edits);
			int score2=o.overlapLen-50*(o.mismatches+o.edits);
			if(score1!=score2){return score2-score1;}
			if(overlapLen!=o.overlapLen){return o.overlapLen-overlapLen;}
			int x=u1.compareTo(o.u1);
			if(x!=0){return -x;}
			x=u2.compareTo(o.u2);
			if(x!=0){return -x;}
			if(type!=o.type){return type-o.type;}
			if((u1!=o.u1 || u2!=o.u2) && absorbMatch && !subsetMode){
				boolean oldv=verbose;
				verbose=true;
				System.err.println(this);
				System.err.println(o);
				System.err.println("********");
				System.err.println(u1);
				System.err.println(u2);
				System.err.println(o.u1);
				System.err.println(o.u2);
				System.err.println("********");
				System.err.println(u1.equals(o.u1));
				System.err.println("********");
				System.err.println(u2.equals(o.u2));
				System.err.println("********");
				System.err.println(u1.compareTo(o.u1));
				System.err.println("********");
				System.err.println(u2.compareTo(o.u2));
				System.err.println("********");
				verbose=oldv;
			}
			assert(!absorbMatch || (u1==o.u1 && u2==o.u2) || subsetMode) : "\n"+u1.r+"\n"+u2.r+"\n"+o.u1.r+"\n"+o.u2.r
				+"\n\n"+u1.r.mate+"\n"+u2.r.mate+"\n"+o.u1.r.mate+"\n"+o.u2.r.mate;
//			assert(false) : "\n"+this+"\n"+o+"\n>"+u1.name()+"\n"+new String(u1.bases())+"\n>"+u2.name()+"\n"+new String(u2.bases())+"\n";
			if(start1!=o.start1){return start1-o.start1;}
			if(stop1!=o.stop1){return stop1-o.stop1;}
			if(start2!=o.start2){return start2-o.start2;}
			if(stop2!=o.stop2){return stop2-o.stop2;}
			if(this.equals(o)){
				return 0;
			}else{
				//TODO: ensure this assumption is valid.
				assert(!absorbContainment || !absorbMatch || subsetMode) : "\n"+this+"\n"+o+"\n>"+u1.name()+"\n"+new String(u1.bases())+"\n>"+u2.name()+"\n"+new String(u2.bases())+"\n";
				
				if(u1.unitID!=o.u1.unitID){return u1.unitID-o.u1.unitID;}
				if(u2.unitID!=o.u2.unitID){return u2.unitID-o.u2.unitID;}
			}
			return 0;
		}
		
		@Override
		public int hashCode(){
			return u1.hashCode()^u2.hashCode()^overlapLen;
		}
		
		/**
		 * Updates coordinates and orientation after one endpoint unit was reverse-complemented.
		 * Mirrors only that unit's inclusive endpoints and changes traversal type;
		 * leaves unit order, length and error counts unchanged. Rejects a unit that
		 * is neither endpoint or an unknown overlap type. Revalidates the updated
		 * overlap when assertions are enabled.
		 * @param changed Endpoint unit already reverse-complemented by the caller
		 * @param bandy Optional aligner for assertion-enabled revalidation
		 */
		public void flip(Unit changed, BandedAligner bandy){
			
			if(changed==u2){
				if(type==FORWARD){type=FORWARDRC;}
				else if(type==FORWARDRC){type=FORWARD;}
				else if(type==REVERSE){type=REVERSERC;}
				else if(type==REVERSERC){type=REVERSE;}
				else{throw new RuntimeException("Unknown overlap type "+type);}
				start2=u2.length()-start2-1;
				stop2=u2.length()-stop2-1;
			}else if(changed==u1){
				if(type==FORWARD){type=REVERSERC;}
				else if(type==FORWARDRC){type=REVERSE;}
				else if(type==REVERSE){type=FORWARDRC;}
				else if(type==REVERSERC){type=FORWARD;}
				else{throw new RuntimeException("Unknown overlap type "+type);}
				start1=u1.length()-start1-1;
				stop1=u1.length()-stop1-1;
			}else{throw new RuntimeException("'changed' was not in the Overlap.");}
			
			assert(test(bandy, edits+maxEdits));
		}
		
		/** Exchanges the two units together with their respective start and stop coordinates.
		 * Only reverse-complement overlaps change type, from FORWARDRC to REVERSERC or vice versa. */
		public void swap(){
			Unit tempu=u1;
			u1=u2;
			u2=tempu;
			int temp=start1;
			start1=start2;
			start2=temp;
			temp=stop1;
			stop1=stop2;
			stop2=temp;
			if(type==FORWARDRC){type=REVERSERC;}
			else if(type==REVERSERC){type=FORWARDRC;}
		}
		
		/** Reverses traversal by exchanging start and stop within each unit.
		 * Toggles forward and reverse while preserving unit order and reverse-complement status. */
		public void reverseDirection(){
			type=reverseType(type);
			int temp=start1;
			start1=stop1;
			stop1=temp;
			temp=start2;
			start2=stop2;
			stop2=temp;
		}
		
		/**
		 * Formats orientation, stored overlap length and error counts, then both endpoints'
		 * names and inclusive coordinates. Uses numeric IDs when names are null and includes
		 * endpoint lengths when {@code printLengthInEdges} is enabled.
		 * Requires non-null endpoints and their associated reads.
		 * @return Diagnostic description of this overlap
		 */
		@Override
		public String toString(){
			StringBuilder sb=new StringBuilder(80);
			sb.append("type=");
			sb.append(OVERLAP_TYPE_NAMES[type]);
			sb.append(", len=");
			sb.append(overlapLen);
			sb.append(", subs=");
			sb.append(mismatches);
			sb.append(", edits=");
			sb.append(edits);
			
			sb.append(" (");
			sb.append(u1.name()==null ? u1.r.numericID+"" : u1.name());
			if(printLengthInEdges){
				sb.append(", length=");
				sb.append(u1.length());
			}
			sb.append(", start1=");
			sb.append(start1);
			sb.append(", stop1=");
			sb.append(stop1);
			
			sb.append(") (");
			sb.append(u2.name()==null ? u2.r.numericID+"" : u2.name());
			if(printLengthInEdges){
				sb.append(", length=");
				sb.append(u2.length());
			}
			sb.append(", start2=");
			sb.append(start2);
			sb.append(", stop2=");
			sb.append(stop2);
			sb.append(")");
			return sb.toString();
		}
		
		/** The comma-separated overlap edge label contains the orientation abbreviation,
		 * overlap length, mismatches, edits, then the saved start and stop for each endpoint.
		 * When printLengthInEdges is enabled, each endpoint's length precedes its coordinates. */
		public String toLabel(){
			StringBuilder sb=new StringBuilder(80);
			sb.append(OVERLAP_TYPE_ABBREVIATIONS[type]);
			sb.append(',');
			sb.append(overlapLen);
			sb.append(',');
			sb.append(mismatches);
			sb.append(',');
			sb.append(edits);
			
			if(printLengthInEdges){
				sb.append(',');
				sb.append(u1.length());
			}
			sb.append(',');
			sb.append(start1);
			sb.append(',');
			sb.append(stop1);

			if(printLengthInEdges){
				sb.append(',');
				sb.append(u2.length());
			}
			sb.append(',');
			sb.append(start2);
			sb.append(',');
			sb.append(stop2);
			
			return sb.toString();
		}
		

		/**
		 * Updates the stored orientation contradiction flag.
		 * Assertions require a changed value and verify the resulting flag.
		 * @param b Requested flag value
		 */
		private void setCanonContradiction(boolean b){
			assert(b!=canonContradiction()) : b+", "+canonContradiction();
			if(b){flags|=CANON_CONTRADICTION_MASK;}
			else{flags&=~CANON_CONTRADICTION_MASK;}
			assert(b==canonContradiction()) : b+", "+canonContradiction();
		}
		
		/**
		 * Updates the stored coordinate contradiction flag.
		 * Assertions require a changed value and verify the resulting flag.
		 * @param b Requested flag value
		 */
		private void setOffsetContradiction(boolean b){
			assert(b!=offsetContradiction()) : b+", "+offsetContradiction();
			if(b){flags|=OFFSET_CONTRADICTION_MASK;}
			else{flags&=~OFFSET_CONTRADICTION_MASK;}
			assert(b==offsetContradiction()) : b+", "+offsetContradiction();
		}
		
		/**
		 * Updates the stored duplicate-neighbor flag.
		 * Assertions require a changed value and verify the resulting flag.
		 * @param b Requested flag value
		 */
		private void setMultiJoin(boolean b){
			assert(b!=multiJoin()) : b+", "+multiJoin();
			if(b){flags|=MULTIJOIN_MASK;}
			else{flags&=~MULTIJOIN_MASK;}
			assert(b==multiJoin()) : b+", "+multiJoin();
		}
		
		/**
		 * Updates the stored traversal visit flag.
		 * Assertions require a changed value and verify the resulting flag.
		 * @param b Requested flag value
		 */
		private void setVisited(boolean b){
			assert(b!=visited()) : b+", "+visited();
			if(b){flags|=VISITED_MASK;}
			else{flags&=~VISITED_MASK;}
			assert(b==visited()) : b+", "+visited();
		}
		
		/**
		 * Updates the stored cycle flag.
		 * Assertions require a changed value and verify the resulting flag.
		 * @param b Requested flag value
		 */
		private void setCyclic(boolean b){
			assert(b!=cyclic()) : b+", "+cyclic();
			if(b){flags|=CYCLIC_MASK;}
			else{flags&=~CYCLIC_MASK;}
			assert(b==cyclic()) : b+", "+cyclic();
		}
		
		/**
		 * Updates the invalid flag. Assertions require the requested value to differ from
		 * both the current invalid and spanning-tree flags, and verify the result.
		 * Direct callers in this source file currently request true.
		 * @param b Requested invalid flag value
		 */
		private void setInvalid(boolean b){
			assert(b!=invalid()) : b+", "+invalid();
			assert(b!=mst()) : b+", "+mst()+", "+invalid();
			if(b){flags|=INVALID_MASK;}
			else{flags&=~INVALID_MASK;}
			assert(b==invalid()) : b+", "+invalid();
		}
		
		/**
		 * Updates the spanning-tree flag. Assertions require the requested value to differ
		 * from both the current spanning-tree and invalid flags, and verify the result.
		 * Direct callers in this source file currently request true.
		 * @param b Requested spanning-tree flag value
		 */
		private void setMst(boolean b){
			assert(b!=mst()) : b+", "+mst();
			assert(b!=invalid()) : b+", "+mst()+", "+invalid();
			if(b){flags|=MST_MASK;}
			else{flags&=~MST_MASK;}
			assert(b==mst()) : b+", "+mst();
		}
		
		/** Clears all overlap flags, including invalid and spanning-tree membership,
		 * before the separated component is processed again. */
		public void clearVolatileFlags(){
			flags=0;
//			flags=flags&~(MULTIJOIN_MASK|VISITED_MASK|CANON_CONTRADICTION_MASK|CYCLIC_MASK|OFFSET_CONTRADICTION_MASK|INVALID_MASK);
//			assert(!canonContradiction());
//			assert(!offsetContradiction());
//			assert(!multiJoin());
//			assert(!visited());
//			assert(!cyclic());
//			assert(!invalid());
		}
		
		/** Returns the stored orientation contradiction flag. */
		public boolean canonContradiction(){return (CANON_CONTRADICTION_MASK&flags)==CANON_CONTRADICTION_MASK;}
		/** Returns the stored coordinate contradiction flag. */
		public boolean offsetContradiction(){return (OFFSET_CONTRADICTION_MASK&flags)==OFFSET_CONTRADICTION_MASK;}
		/** Returns the stored duplicate-neighbor flag. */
		public boolean multiJoin(){return (MULTIJOIN_MASK&flags)==MULTIJOIN_MASK;}
		/** Returns the stored traversal visit flag. */
		public boolean visited(){return (VISITED_MASK&flags)==VISITED_MASK;}
		/** Returns the stored cycle flag. */
		public boolean cyclic(){return (CYCLIC_MASK&flags)==CYCLIC_MASK;}
		/** Returns the stored invalid flag. */
		public boolean invalid(){return (INVALID_MASK&flags)==INVALID_MASK;}
		/** Returns the stored spanning-tree membership flag. */
		public boolean mst(){return (MST_MASK&flags)==MST_MASK;}
		/** Returns whether either stored orientation or coordinate contradiction flag is set. */
		public boolean contradiction(){return canonContradiction() || offsetContradiction();}

		/** Marks an overlap visited by graph traversals. */
		private static final long VISITED_MASK=(1L<<0);
		/** Marks a duplicate connection to a neighbor in an endpoint's adjacency list. */
		private static final long MULTIJOIN_MASK=(1L<<1);
		/** Marks an overlap identified as a cycle edge. */
		private static final long CYCLIC_MASK=(1L<<2);
		/** Marks a contradiction in the endpoints' assigned orientations. */
		private static final long CANON_CONTRADICTION_MASK=(1L<<3);
		/** Marks a contradiction in the endpoints' assigned cluster coordinates. */
		private static final long OFFSET_CONTRADICTION_MASK=(1L<<4);
		/** Marks an invalid overlap for pruning from adjacency lists. */
		private static final long INVALID_MASK=(1L<<5);
		/** Marks a retained spanning-tree edge; setters require this and INVALID_MASK to be exclusive. */
		private static final long MST_MASK=(1L<<6);
		
		/** First endpoint reference, reordered by constructor normalization and swap.
		 * The same Overlap object can appear in both endpoints' adjacency lists. */
		Unit u1;
		/** Second endpoint reference, paired with start2 and stop2. */
		Unit u2;
		/** Traversal orientation of the two stored base arrays; flips, swaps and reversal can change it. */
		int type;
		/** Inclusive traversal start in u1's currently stored base array. */
		int start1;
		/** Inclusive traversal start in u2's currently stored base array. */
		int start2;
		/** Inclusive traversal end in u1's stored base array; it can be less than start1. */
		int stop1;
		/** Inclusive traversal end in u2's stored base array; it can be less than start2. */
		int stop2;
		
		/** Packed traversal and edge-state bits; clearVolatileFlags clears all of them. */
		long flags=0;
		
		/** Initial candidate overlap span in bases, retained when banded alignment adjusts the stops.
		 * Used by ordering, reporting and accumulated overlap-base counts. */
		final int overlapLen;
		/** Substitution count for a direct scan, or the full edit distance for a banded alignment.
		 * Stored at construction and retained through endpoint transformations. */
		final int mismatches;
		/** Banded alignment edit distance, or zero when the direct substitution scan accepted the overlap. */
		final int edits;
	}

	/**
	 * Follows cluster parent links, shortening them when a smaller ID is found.
	 * A failed update retries the lookup for the same ID.
	 * @param uid Unit ID to look up in the cluster parent array
	 * @return Parent ID read for uid on the final iteration. A successful
	 * path-shortening update returns the old parent, which can differ from the root.
	 */
	private int determineCluster2(final int uid){
		assert(clusterNumbers!=null);
		boolean stable=false;
		int cluster=uid;
		while(!stable){
			cluster=clusterNumbers.get(uid);
			if(cluster==0 || cluster==uid){return cluster;}
			assert(cluster<=uid);
			final int next=determineCluster2(cluster);
			if(next>=cluster){return cluster;}
			stable=clusterNumbers.compareAndSet(uid, cluster, next);
		}
		return cluster;
	}
	

	/**
	 * Links the larger current ID toward the smaller with compare-and-set,
	 * refreshing local IDs after failed updates until they agree. Requires an
	 * initialized clusterNumbers array. Concurrent merges may change the returned
	 * ID's parent afterward; equal arguments return directly without traversal.
	 * @param cluster1 First valid cluster-array index
	 * @param cluster2 Second valid cluster-array index
	 * @return Common local ID at loop exit, not a permanently stable root
	 */
	private int mergeClusterIds(int cluster1, int cluster2){
		assert(clusterNumbers!=null);
		
//		System.err.println("Merging clusters "+cluster1+" and "+cluster2);
		
		while(cluster1!=cluster2){
			int min=Tools.min(cluster1, cluster2);
			if(cluster1!=min){
				assert(cluster1>min);
				boolean b=clusterNumbers.compareAndSet(cluster1, cluster1, min);
				if(!b){
					cluster1=determineCluster2(cluster1);
					min=Tools.min(cluster1, cluster2);
				}
			}
			if(cluster2!=min){
				assert(cluster2>min);
				boolean b=clusterNumbers.compareAndSet(cluster2, cluster2, min);
				if(!b){
					cluster2=determineCluster2(cluster2);
					min=Tools.min(cluster1, cluster2);
				}
			}
		}
//		System.err.println("Returning "+cluster1);
		return cluster1;
	}
	
	/**
	 * Represents a sequence unit with associated metadata for deduplication.
	 * Stores hash codes, k-mer indices, overlap lists, and processing flags.
	 * Supports canonical representation and cluster membership tracking.
	 */
	private class Unit implements Comparable<Unit>, Serializable{
		
		/**
		 * 
		 */
		private static final long serialVersionUID=-992343322822460643L;
		
		/** Derives canonical orientation from the supplied read's bases, then delegates.
		 * @param r_ Nonnull read retained by reference; this constructor does not set r_.obj */
		public Unit(Read r_){
			this(r_, isCanonical(r_.bases));
		}

		/** Computes both whole-read hashes and delegates with the supplied orientation.
		 * @param r_ Nonnull read retained by reference
		 * @param canonical_ Canonical-orientation flag to store for the read */
		public Unit(Read r_, boolean canonical_){
//			this(r_, canonical_, canonical_ ? hash(r_.bases) : hashReversed(r_.bases));
			this(r_, canonical_, hash(r_.bases), hashReversed(r_.bases));
		}
		
		/**
		 * Stores the smaller whole-read hash in code1 and the larger in code2.
		 * Affix map i uses a k-mer offset by i*k bases from each end only when
		 * the read is longer than (i+1)*k. Otherwise both entries are -1.
		 * @param r_ Read represented by this unit
		 * @param canonical_ Whether the read is in canonical orientation
		 * @param codeF_ Forward whole-read hash
		 * @param codeR_ Reverse-complement whole-read hash
		 */
		public Unit(Read r_, boolean canonical_, long codeF_, long codeR_){
			r=r_;
			code1=Tools.min(codeF_, codeR_);
			code2=Tools.max(codeF_, codeR_);
			final int len=r.length();
			for(int i=0; i<prefixes.length; i++){
				if(len>(i+1)*k){
					prefixes[i]=hashTip(r.bases, true, k, i*k);
					suffixes[i]=hashTip(r.bases, false, k, i*k);
				}else{
					prefixes[i]=-1;
					suffixes[i]=-1;
				}
			}
			long f=r.length();
			if(canonical_){f|=CANON_MASK;}
			if(r.pairnum()==1){f|=PAIRNUM_MASK;}
			flags=f;
			assert(canonical()==canonical_);
			assert(length()==r.length());
			assert(pairnum()==r.pairnum());
			if(parseDepth){
				int[] quad=KmerNormalize.parseDepth(r.id, null);
				if(quad!=null){depth=quad[r.pairnum()];}
			}
		}
		
		/** Looks up unitID in the allocated cluster-parent array, possibly shortening links.
		 * Requires unitID to be in that array's range.
		 * @return Delegated parent ID, which need not be the final root
		 * @see Dedupe2#determineCluster2(int) */
		int determineCluster(){
			return determineCluster2(unitID);
		}
		
		/**
		 * Discards a duplicate read and merges its quality information into this unit.
		 * Requires equal stored hashes and lengths; returns without changes if either
		 * read is null. Pairing presence must match. Marks the donor discarded first,
		 * then processes its mate recursively if paired and not already discarded.
		 * These discard operations precede the quality-array checks.
		 * Only when both quality arrays exist, fills undefined recipient bases from
		 * fully defined donor bases and takes the larger quality at each position.
		 * Other aligned base bytes must match under assertions. Opposite canonical
		 * orientations use complemented donor bases and reverse donor indices.
		 * @param u Duplicate whose read and unprocessed mate are marked discarded
		 */
		public void absorbMatch(Unit u){
			
			assert(code1==u.code1 && code2==u.code2 && length()==u.length());
			if(r==null || u.r==null){return;}
			u.r.setDiscarded(true);
			final byte[] bases1=r.bases, bases2=u.r.bases;
			final byte[] quals1=r.quality, quals2=u.r.quality;
			
			assert((r.mate==null)==(u.r.mate==null));
			
			if(r.mate!=null && !u.r.mate.discarded()){
				((Unit)r.mate.obj).absorbMatch((Unit)u.r.mate.obj);
			}
			if(quals1==null || quals2==null){return;}
			
			if(canonical()==u.canonical()){
				for(int i=0; i<bases1.length; i++){
					byte b1=bases1[i], b2=bases2[i];
					if(!AminoAcid.isFullyDefined(b1) && AminoAcid.isFullyDefined(b2)){bases1[i]=b2;}
					else{assert(b1==b2);}
					if(quals1!=null && quals2!=null){
						quals1[i]=Tools.max(quals1[i], quals2[i]);
					}
				}
			}else{
				for(int i=0, j=bases2.length-1; i<bases1.length; i++, j--){
					byte b1=bases1[i], b2=baseToComplementExtended[bases2[j]];
					if(!AminoAcid.isFullyDefined(b1) && AminoAcid.isFullyDefined(b2)){bases1[i]=b2;}
					else{assert(b1==b2);}
					if(quals1!=null && quals2!=null){
						quals1[i]=Tools.max(quals1[i], quals2[j]);
					}
				}
			}
		}
		
		/** Tests for an overlap equal to o, using Overlap.equals rather than identity.
		 * @param o Candidate overlap to compare with stored entries
		 * @return True if a matching entry is found; false if the list is null or has no equal entry */
		public boolean alreadyHas(Overlap o){
			if(overlapList==null){return false;}
			for(int i=0; i<overlapList.size(); i++){
				Overlap o2=overlapList.get(i);
				if(o.equals(o2)){
					assert(overlapList.contains(o));
					assert(o2.equals(o));
					return true;
				}
			}
			assert(!overlapList.contains(o));
			return false;
		}
		
		/** Builds a cluster from this valid, unvisited, unclustered unit.
		 * Visits units in discovery order, following mate and overlap links
		 * to units that have not yet been assigned to a cluster. */
		public ArrayList<Unit> makeCluster(){
			assert(!visited());
			assert(!clustered());
			assert(valid());
//			assert(set.isEmpty());
			ArrayList<Unit> cluster=new ArrayList<Unit>(overlapList==null ? 1 : overlapList.size()+1);
			cluster.add(this);
			setClustered(true);
			
			int added=1;
			for(int i=0; i<cluster.size(); i++){
				Unit u=cluster.get(i);
				added+=u.visit(cluster);
			}
			
			assert(added==cluster.size());
			return cluster;
		}
		
		/** Marks this unit visited and appends each unclustered neighbor, marking it
		 * clustered when appended. Checks the mate before the overlap list.
		 * @return Number of units appended to the cluster by this visit */
		public int visit(ArrayList<Unit> cluster){
			assert(!visited());
			assert(clustered());
			assert(valid());
//			assert(cluster.contains(this));
			setVisited(true);
			int added=0;
			
			if(r!=null && r.mate!=null){
				Unit u2=(Unit)r.mate.obj;
				assert(u2!=this);
				assert(u2.valid());
				if(!u2.clustered()){
					u2.setClustered(true);
					cluster.add(u2);
					added++;
				}
			}
			
			if(overlapList!=null){
				for(Overlap o : overlapList){
					Unit u2=(o.u1==this ? o.u2 : o.u1);
					assert(o.u1==this || o.u2==this);
					assert(u2!=this);
					assert(u2.valid());
					if(!u2.clustered()){
						u2.setClustered(true);
						cluster.add(u2);
						added++;
					}
				}
			}
			return added;
		}
		
		/** Returns true if every overlap neighbor has a link back to this unit.
		 * A unit with no overlaps passes this check. */
		public boolean isTransitive(){
			assert(valid());
			if(overlapList==null || overlapList.size()==0){return true;}
			for(Overlap o : overlapList){
				assert(o.u1==this || o.u2==this);
				Unit u2=(o.u1==this ? o.u2 : o.u1);
				assert(u2!=this);
				if(u2.overlapList==null){
					return false;
				}else{
					boolean found=false;
					for(Overlap o2 : u2.overlapList){
						if(o2.u1==this || o2.u2==this){
							found=true; break;
						}
					}
					if(!found){return false;}
				}
			}
			return true;
		}
		
		/** Returns true if each overlap on this unit appears as the same object
		 * in the neighbor's overlap list. A unit with no overlaps passes. */
		public boolean isPerfectlyTransitive(){
			assert(valid());
			if(overlapList==null || overlapList.size()==0){return true;}
			for(Overlap o : overlapList){
				assert(o.u1==this || o.u2==this);
				Unit u2=(o.u1==this ? o.u2 : o.u1);
				assert(u2!=this);
				if(u2.overlapList==null){
					return false;
				}else{
					boolean found=false;
					for(Overlap o2 : u2.overlapList){
						if(o2==o){
							found=true; break;
						}
					}
					if(!found){return false;}
				}
			}
			return true;
		}
		
		/**
		 * Checks that overlap entries compare equal exactly when their list indices match.
		 * A null or empty list passes. Asserts that this unit is valid.
		 * @return True when every pair of list positions satisfies that equality condition
		 */
		public boolean isNonRedundant(){
			assert(valid());
			if(overlapList==null || overlapList.size()==0){return true;}
			for(int i=0; i<overlapList.size(); i++){
				Overlap a=overlapList.get(i);
				for(int j=0; j<overlapList.size(); j++){
					Overlap b=overlapList.get(j);
					if((i==j)!=(a.equals(b))){
						return false;
					}
				}
			}
			return true;
		}
		
		/** Tests containment using the orientations supported by a matched affix key.
		 * Rejects a longer candidate, or one whose length as a percentage of this unit
		 * is below a positive minLengthPercent. At equal lengths, the candidate must
		 * rank below this unit by unitID, read numericID, code1, then base-array object
		 * hashCode; an all-tie candidate is rejected.
		 * A prefix-key match tries containsForward then containsReverseRC; a suffix-key
		 * match tries containsReverse then containsForwardRC. Returns on the first success.
		 * @param u2 Candidate with a retained Read and initialized affix arrays
		 * @param loc Zero-based position of the matched k-mer's last base in this unit
		 * @param key Matched canonical k-mer key
		 * @param bandy Optional reusable aligner; a fallback updates its alignment state
		 * @param tableNum Zero-based affix-map index
		 * @return True if an attempted orientation passes the containment checks */
		public boolean contains(Unit u2, int loc, LongM key, BandedAligner bandy, int tableNum){
			if(verbose){System.err.println("contains: Considering key "+key+", unit "+u2);}
			if(u2.length()>this.length()){return false;} //Smaller things cannot contain larger things
			if(u2.length()==this.length()){//For equal size, only one can contain the other the other
				boolean pass=false;
				if(!pass && u2.unitID>this.unitID){return false;}else if(u2.unitID<this.unitID){pass=true;}
				if(!pass && u2.r.numericID>this.r.numericID){return false;}else if(u2.r.numericID<this.r.numericID){pass=true;}
				if(!pass && u2.code1>this.code1){return false;}else if(u2.code1<this.code1){pass=true;}
				if(!pass && u2.r.bases.hashCode()>this.r.bases.hashCode()){return false;}else if(u2.r.bases.hashCode()<this.r.bases.hashCode()){pass=true;}
				if(!pass){return false;}
			}
			if(minLengthPercent>0 && (u2.length()*100f/length())<minLengthPercent){return false;}
			assert(u2.code1!=code1 || u2.code2!=code2 || u2.length()!=length() || (r!=null && r.mate!=null) || //REQUIRE_MATCHING_NAMES ||
					(canonical()==u2.canonical() ? (u2.prefixes[0]!=prefixes[0] && u2.suffixes[0]!=suffixes[0]) : (u2.prefixes[0]!=suffixes[0] && u2.suffixes[0]!=prefixes[0]))) :
						"Collision? \n"+this+"\n"+u2+"\n"+r+"\n"+u2.r;
			
			final boolean earlyExit=(tableNum==0);
			final int x=(tableNum+1);
			final int ktn=k*tableNum;
			
			if(key.value()==u2.prefixes[tableNum]){
				if(verbose){System.err.println("Containment A"+x);}
				if(containsForward(u2, loc-k2-ktn, bandy, earlyExit) || containsReverseRC(u2, loc+ktn, bandy, earlyExit)){return true;}
			}
			if(key.value()==u2.suffixes[tableNum]){
				if(verbose){System.err.println("Containment B"+x);}
				if(containsReverse(u2, loc+ktn, bandy, earlyExit) || containsForwardRC(u2, loc-k2-ktn, bandy, earlyExit)){return true;}
			}
			return false;
		}
		
		/** Compares stored bases forward from start in this unit and zero in the candidate.
		 * Rejects bounds that cannot fit the candidate. Unequal bases count as mismatches
		 * when exact is true or both bases are fully defined. The substitution allowance
		 * comes from calcMaxEdits(maxSubs, minIdentityMult, candidate length).
		 * A counted mismatch in the first k-1 comparison positions rejects immediately
		 * when earlyExit is true. Exceeding the allowance requires a non-null aligner
		 * and positive maxEdits; alignForward then passes only if its returned edit count
		 * is at most maxEdits and its score is greater than four times that count.
		 * After bounds checks, a candidate without a Read reaches the unfinished
		 * hash-only assertion branch, which otherwise returns false.
		 * @param u2 Candidate unit whose retained bases are compared
		 * @param start Zero-based coordinate in this unit paired with the candidate's first base
		 * @param bandy Optional reusable aligner for the edit-distance fallback
		 * @param earlyExit Reject a counted mismatch in the first k-1 comparison positions
		 * @return True if the direct comparison or alignment fallback passes */
		private boolean containsForward(Unit u2, int start, BandedAligner bandy, boolean earlyExit){
			if(start+u2.length()>length() || start<0 || start>=length()){return false;}
//			if(true){return false;}
			if(u2.r!=null){
				final byte[] a=bases(), b=u2.bases();
				int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, b.length);
				
				for(int i=start, j=0; j<b.length; i++, j++){
					byte aa=a[i];
					byte bb=b[j];
					if(aa!=bb){
						if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
							if(earlyExit && j<k2){return false;}
							if((mismatches=mismatches+1)>maxMismatches){
								if(bandy==null || maxEdits<1){return false;}
								int edits=bandy.alignForward(b, a, 0, start, maxEdits, exact);
								assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
								return edits<=maxEdits && bandy.score()>4*edits;
							}
						}
					}
				}
				return true;
			}else{
				assert(false) : "TODO: Verify by hashing and checking both tips";
				return false;
			}
		}
		
		/** Scans this unit forward and the candidate backward, complementing candidate bases.
		 * Returns false when reverse complements are ignored or the bounds cannot fit
		 * the candidate. Uses the mismatch and alignment-acceptance rules of
		 * {@link #containsForward(Unit, int, BandedAligner, boolean)}, with alignForwardRC
		 * for the fallback. A retained candidate Read is required.
		 * @param u2 Candidate unit whose reverse-complement bases are compared
		 * @param start Zero-based coordinate paired with the complement of the candidate's last base
		 * @param bandy Optional reusable aligner for the edit-distance fallback
		 * @param earlyExit Reject a counted mismatch in the first k-1 comparison positions
		 * @return True if the direct comparison or alignment fallback passes */
		private boolean containsForwardRC(Unit u2, int start, BandedAligner bandy, boolean earlyExit){
			if(ignoreReverseComplement){return false;}
			if(start+u2.length()>length() || start<0 || start>=length()){return false;}
//			if(true){return false;}
			if(u2.r!=null){
				final byte[] a=bases(), b=u2.bases();
				int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, b.length);

				for(int i=start, j=b.length-1, iprefix=start+k2; j>=0; i++, j--){
					byte aa=a[i];
					byte bb=baseToComplementExtended[b[j]];
					if(aa!=bb){
						if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
							if(earlyExit && i<iprefix){return false;}
							if((mismatches=mismatches+1)>maxMismatches){
								if(bandy==null || maxEdits<1){return false;}
								int edits=bandy.alignForwardRC(b, a, b.length-1, start, maxEdits, exact);
								assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
								return edits<=maxEdits && bandy.score()>4*edits;
							}
						}
					}
				}
				return true;
			}else{
				assert(false) : "TODO: Verify by hashing and checking both tips";
				return false;
			}
		}
		
		/** Compares stored bases backward from start in this unit and the candidate's end.
		 * Rejects bounds that cannot fit the candidate. Uses the mismatch and
		 * alignment-acceptance rules of
		 * {@link #containsForward(Unit, int, BandedAligner, boolean)}, with alignReverse
		 * for the fallback. A retained candidate Read is required.
		 * @param u2 Candidate unit whose retained bases are compared
		 * @param start Zero-based coordinate in this unit paired with the candidate's last base
		 * @param bandy Optional reusable aligner for the edit-distance fallback
		 * @param earlyExit Reject a counted mismatch in the first k-1 comparison positions
		 * @return True if the direct comparison or alignment fallback passes */
		private boolean containsReverse(Unit u2, int start, BandedAligner bandy, boolean earlyExit){
			if(start+1<u2.length() || start<0 || start>=length()){return false;}
//			if(true){return false;}
			if(u2.r!=null){
				final byte[] a=bases(), b=u2.bases();
				int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, b.length);

				for(int i=start, j=b.length-1, iprefix=start-k2; j>=0; i--, j--){
					byte aa=a[i];
					byte bb=b[j];
					if(aa!=bb){
						if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
							if(earlyExit && i>iprefix){return false;}
							if((mismatches=mismatches+1)>maxMismatches){
								if(bandy==null || maxEdits<1){return false;}
								int edits=bandy.alignReverse(b, a, b.length-1, start, maxEdits, exact);
								assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
								return edits<=maxEdits && bandy.score()>4*edits;
							}
						}
					}
				}
				return true;
			}else{
				assert(false) : "TODO: Verify by hashing and checking both tips";
				return false;
			}
		}
		
		/** Scans this unit backward and the candidate forward, complementing candidate bases.
		 * Returns false when reverse complements are ignored or the bounds cannot fit
		 * the candidate. Uses the mismatch and alignment-acceptance rules of
		 * {@link #containsForward(Unit, int, BandedAligner, boolean)}, with alignReverseRC
		 * for the fallback. A retained candidate Read is required.
		 * @param u2 Candidate unit whose reverse-complement bases are compared
		 * @param start Zero-based coordinate paired with the complement of the candidate's first base
		 * @param bandy Optional reusable aligner for the edit-distance fallback
		 * @param earlyExit Reject a counted mismatch in the first k-1 comparison positions
		 * @return True if the direct comparison or alignment fallback passes */
		private boolean containsReverseRC(Unit u2, int start, BandedAligner bandy, boolean earlyExit){
			if(ignoreReverseComplement){return false;}
			if(start+1<u2.length() || start<0 || start>=length()){return false;}
//			if(true){return false;}
			if(u2.r!=null){
				final byte[] a=bases(), b=u2.bases();
				int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, b.length);

				for(int i=start, j=0; j<b.length; i--, j++){
					byte aa=a[i];
					byte bb=baseToComplementExtended[b[j]];
					if(aa!=bb){
						if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
							if(earlyExit && j<k2){return false;}
							if((mismatches=mismatches+1)>maxMismatches){
								if(bandy==null || maxEdits<1){return false;}
								int edits=bandy.alignReverseRC(b, a, 0, start, maxEdits, exact);
								assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
								return edits<=maxEdits && bandy.score()>4*edits;
							}
						}
					}
				}
				return true;
			}else{
				assert(false) : "TODO: Verify by hashing and checking both tips";
				return false;
			}
		}
		
		
		/**
		 * Accepts two depths below 5; otherwise compares the larger depth with
		 * depthRatio times the smaller depth clamped to at least 1.
		 * Callers decide whether depth filtering is enabled.
		 * @param aa First stored depth
		 * @param bb Second stored depth
		 * @return True when the low-depth shortcut or ratio comparison passes
		 */
		public boolean depthCongruent(int aa, int bb){
			if(aa<5 && bb<5){return true;}
			final int a=Tools.max(1, Tools.min(aa, bb));
			final int b=Tools.max(aa, bb);
			return a*depthRatio>=b;
		}
		
		/**
		 * Tests affix-matched candidates without creating or attaching an Overlap.
		 * Applies depth and relative-length filters first. A matching prefix tries
		 * FORWARD then REVERSERC; a matching suffix tries FORWARDRC then REVERSE.
		 * These Boolean helpers have their own threshold and alignment rules;
		 * they are not an alias for {@link #makeOverlap}.
		 * @param u2 Candidate with prefix/suffix arrays containing tableNum
		 * @param loc Zero-based last-base position of the scanned k-mer in this unit
		 * @param key Canonical key of that k-mer
		 * @param bandy Optional caller-owned aligner; a fallback replaces its last-result fields
		 * @param tableNum Zero-based affix map index; map zero enables early mismatch rejection
		 * @param editLimit Maximum fallback edit distance; nonpositive disables alignment
		 * @return True if any matching-affix orientation passes its Boolean predicate
		 */
		public boolean overlaps(Unit u2, int loc, LongM key, BandedAligner bandy, int tableNum, int editLimit){
//			return makeOverlap(u2, loc, key, bandy, earlyExit)!=null;
			
//			assert(false) : "TODO";
			if(verbose){System.err.println("overlaps: Considering key "+key+", unit "+u2);}
			if(parseDepth && !depthCongruent(depth, u2.depth)){return false;}
			if(minLengthPercent>0){
				final int len1=length(), len2=u2.length();
				if(Tools.min(len1, len2)*100f/Tools.max(len1, len2)<minLengthPercent){return false;}
			}
			assert(u2.code1!=code1 || u2.code2!=code2 || u2.length()!=length() ||
					(canonical()==u2.canonical() ? (u2.prefixes[0]!=prefixes[0] && u2.suffixes[0]!=suffixes[0]) : (u2.prefixes[0]!=suffixes[0] && u2.suffixes[0]!=prefixes[0]))) :
						"Collision? \n"+this+"\n"+u2+"\n"+r+"\n"+u2.r;
			
			final boolean earlyExit=(tableNum==0);
			final int x=(tableNum+1);
			final int ktn=k*tableNum;
			
			if(key.value()==u2.prefixes[tableNum]){
				if(verbose){System.err.println("Testing overlaps A"+x);}
				if(overlapsForward(u2, loc-k2-ktn, 0, bandy, earlyExit, editLimit)){
					if(verbose){System.err.println("Found Overlap A"+x+"F");}
					return true;
				}
				if(overlapsReverseRC(u2, loc+ktn, 0, bandy, earlyExit, editLimit)){
					if(verbose){System.err.println("Found Overlap A"+x+"R");}
					return true;
				}
				if(verbose){System.err.println("No Overlap.");}
			}
			
			if(key.value()==u2.suffixes[tableNum]){
				if(verbose){System.err.println("Testing overlaps B"+x);}
				if(overlapsForwardRC(u2, loc-k2-ktn, u2.length()-1, bandy, earlyExit, editLimit)){
					if(verbose){System.err.println("Found Overlap B"+x+"F");}
					return true;
				}
				if(overlapsReverse(u2, loc+ktn, u2.length()-1, bandy, earlyExit, editLimit)){
					if(verbose){System.err.println("Found Overlap B"+x+"R");}
					return true;
				}
				if(verbose){System.err.println("No Overlap.");}
			}
			
			return false;
		}
		
		/**
		 * Tests a matching prefix in FORWARD then REVERSERC orientation.
		 * If neither succeeds, a matching suffix is tried in FORWARDRC then REVERSE orientation.
		 * @param u2 Unit whose prefix or suffix matched the scanned key
		 * @param loc Zero-based position of the last base of the k-mer in this unit
		 * @param key Canonical k-mer key at loc
		 * @param bandy Optional banded aligner for checking edits
		 * @param tableNum Zero-based affix map index
		 * @return First accepted overlap, or null if none qualifies
		 */
		protected Overlap makeOverlap(Unit u2, int loc, LongM key, BandedAligner bandy, int tableNum){
			if(verbose){System.err.println("makeOverlap: Considering key "+key+", unit "+u2);}
			if(parseDepth && !depthCongruent(depth, u2.depth)){return null;}
			if(minLengthPercent>0){
				final int len1=length(), len2=u2.length();
				if(Tools.min(len1, len2)*100f/Tools.max(len1, len2)<minLengthPercent){return null;}
			}
			assert(u2.code1!=code1 || u2.code2!=code2 || u2.length()!=length() || (r!=null && r.mate!=null) ||
					(canonical()==u2.canonical() ? (u2.prefixes[0]!=prefixes[0] && u2.suffixes[0]!=suffixes[0]) : (u2.prefixes[0]!=suffixes[0] && u2.suffixes[0]!=prefixes[0]))) :
						"Collision? \n"+this+"\n"+u2+"\n"+r+"\n"+u2.r;
			
			final boolean earlyExit=(tableNum==0);
			final int x=(tableNum+1);
			final int ktn=k*tableNum;
			
			Overlap o=null;
			if(key.value()==u2.prefixes[tableNum]){
				if(verbose){System.err.println("\nTesting makeOverlap A"+x+"F");}
				if((o=makeOverlapForward(u2, loc-k2-ktn, bandy, earlyExit))!=null){
					if(verbose){System.err.println("Made Overlap A"+x+"F");}
					return o;
				}
				if(verbose){System.err.println("\nTesting makeOverlap A"+x+"R");}
				if((o=makeOverlapReverseRC(u2, loc+ktn, bandy, earlyExit))!=null){
					if(verbose){System.err.println("Made Overlap A"+x+"R");}
					return o;
				}
				if(verbose){System.err.println("No Overlap.");}
			}
			if(key.value()==u2.suffixes[tableNum]){
				if(verbose){System.err.println("\nTesting makeOverlap B"+x+"F");}
				if((o=makeOverlapForwardRC(u2, loc-k2-ktn, bandy, earlyExit))!=null){
					if(verbose){System.err.println("Made Overlap B"+x+"F");}
					return o;
				}
				if(verbose){System.err.println("\nTesting makeOverlap B"+x+"R");}
				if((o=makeOverlapReverse(u2, loc+ktn, bandy, earlyExit))!=null){
					if(verbose){System.err.println("Made Overlap B"+x+"R");}
					return o;
				}
				if(verbose){System.err.println("No Overlap.");}
			}
			return o;
		}

		/**
		 * Scans both inputs toward higher coordinates. A negative start1 advances
		 * start2 by the clipped distance and sets start1 to zero. With the existing
		 * false allowAllContainedOverlaps setting, minimum length and percentage
		 * thresholds use the larger remaining tail, not the common scanned span.
		 * The percentage denominator is the shorter full sequence length.
		 * The substitution allowance uses the common span. Undefined bases are
		 * wildcards unless exact is set. Only exceeding that allowance can invoke
		 * alignment, from candidate position zero and the adjusted start1.
		 * Alignment must return at most maxEdits and score strictly above twice
		 * that distance. Without fallback, the scan must stay within its allowance
		 * and avoid the early mismatch rejection below.
		 * @param u2 Candidate with nonnull bases
		 * @param start1 Proposed zero-based start in this unit
		 * @param start2 Proposed zero-based start in the candidate
		 * @param bandy Optional caller-owned aligner, updated only on fallback
		 * @param earlyExit Reject a counted mismatch at candidate coordinates below k-1
		 * @param maxEdits Maximum fallback distance; nonpositive disables alignment
		 * @return Whether the threshold, early-mismatch and scan/alignment checks pass
		 */
		private boolean overlapsForward(Unit u2, int start1, int start2, BandedAligner bandy, boolean earlyExit, int maxEdits){
			if(verbose){System.err.println("overlapsForward(u1="+this.name()+", u2="+u2.name()+", start1="+start1+", start2="+start2+", earlyExit="+earlyExit+")");}

			final int len1=length(), len2=u2.length();
			if(start1<0){
				start2-=start1;
				start1=0;
				if(verbose){System.err.println("Modified: start1="+start1+", start2="+start2);}
			}
			int overlapLength=Tools.min(len1-start1, len2-start2);
			int overlapLength2=Tools.max(len1-start1, len2-start2);
			int stop1=start1+overlapLength-1, stop2=start2+overlapLength-1;
			if(verbose){System.err.println("Calculated stop1="+stop1+", stop2="+stop2+", overlapLength="+overlapLength);}

			if(!allowAllContainedOverlaps || overlapLength>Tools.min(len1, len2)){
				if(verbose){
					System.err.println("Side block. allowAllContainedOverlaps="+allowAllContainedOverlaps+", minOverlapCluster="+minOverlapCluster);
					System.err.println("start1="+start1+", stop1="+stop1+", len1="+len1+", start2="+start2+", stop2="+stop2+", len2="+len2+
							", overlapLen="+overlapLength+", maxEdits="+maxEdits);
				}
				if(overlapLength2<minOverlapCluster){return false;}
				if(minOverlapPercentCluster>0f && (overlapLength2*100f/Tools.min(len1, len2))<minOverlapPercentCluster){return false;}
			}

			final byte[] a=bases(), b=u2.bases();
			assert(a!=null && b!=null) : "Null bases for "+code1+" or "+u2.code1;
			int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, overlapLength);

			if(verbose){
				System.err.println("start1="+start1+", stop1="+stop1+", len1="+len1+", start2="+start2+", stop2="+stop2+", len2="+len2+
						", overlapLen="+overlapLength+", maxMismatches="+maxMismatches+", maxEdits="+maxEdits);
			}
			
			for(int i=start1, j=start2; j<=stop2; i++, j++){
				byte aa=a[i];
				byte bb=b[j];
				if(aa!=bb){
					if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
						if(earlyExit && j<k2){return false;}
						mismatches++;
						if(verbose){System.err.println("i="+i+", j="+j+", "+(char)aa+"!="+(char)bb+", mismatches="+mismatches+"/"+maxMismatches);}
						if(mismatches>maxMismatches){
							if(bandy==null || maxEdits<1){return false;}
							if(verbose){System.err.println("Mismatches exceeded maximum, attempting banded alignment.");}
							int edits=bandy.alignForward(b, a, 0, start1, maxEdits, exact);
							assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
							stop2=bandy.lastQueryLoc;
							stop1=bandy.lastRefLoc;
							return edits<=maxEdits && bandy.score()>2*edits; //Set at 2*edits instead of 4*edits to prevent assertion errors when reversing alignment
						}
					}
				}
			}
			return true;
		}

		/**
		 * Scans this unit forward against complemented candidate bases in reverse.
		 * Returns false when reverse complements are ignored. A negative start1
		 * reduces start2 by the clipped distance and sets start1 to zero.
		 * Uses the larger remaining extent for thresholds as in {@link #overlapsForward},
		 * but the full candidate length for the substitution allowance. Its fallback
		 * starts at the candidate's last base and the adjusted start1, rather than
		 * the adjusted start2. Wildcard and alignment acceptance rules are shared.
		 * @param u2 Candidate with nonnull bases
		 * @param start1 Proposed zero-based start in this unit
		 * @param start2 Proposed zero-based start for reverse candidate traversal
		 * @param bandy Optional caller-owned aligner, updated only on fallback
		 * @param earlyExit Reject a counted mismatch in the first k-1 scanned positions
		 * @param maxEdits Maximum fallback distance; nonpositive disables alignment
		 * @return Whether this reverse-complement orientation passes
		 */
		private boolean overlapsForwardRC(Unit u2, int start1, int start2, BandedAligner bandy, boolean earlyExit, int maxEdits){
			if(verbose){System.err.println("overlapsForwardRC(u1="+this.name()+", u2="+u2.name()+", start1="+start1+", start2="+start2+", earlyExit="+earlyExit+")");}
			
			if(ignoreReverseComplement){return false;}
			final int len1=length(), len2=u2.length();
			if(start1<0){
				start2+=start1;
				start1=0;
				if(verbose){System.err.println("Modified: start1="+start1+", start2="+start2);}
			}
			final int overlapLength=Tools.min(len1-start1, start2+1);
			final int overlapLength2=Tools.max(len1-start1, start2+1);
			int stop1=start1+overlapLength-1, stop2=start2-overlapLength+1;
			if(verbose){System.err.println("Calculated stop1="+stop1+", stop2="+stop2+", overlapLength="+overlapLength);}

			if(!allowAllContainedOverlaps || overlapLength>Tools.min(len1, len2)){
				if(overlapLength2<minOverlapCluster){return false;}
				if(minOverlapPercentCluster>0f && (overlapLength2*100f/Tools.min(len1, len2))<minOverlapPercentCluster){return false;}
			}

			final byte[] a=bases(), b=u2.bases();
			assert(a!=null && b!=null) : "Null bases for "+code1+" or "+u2.code1;
			int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, b.length);

			if(verbose){
				System.err.println("start1="+start1+", stop1="+stop1+", len1="+len1+", start2="+start2+", stop2="+stop2+", len2="+len2+
						", overlapLen="+overlapLength+", maxMismatches="+maxMismatches+", maxEdits="+maxEdits);
			}
			
			for(int i=start1, j=start2, iprefix=start1+k2; i<=stop1; i++, j--){
				byte aa=a[i];
				byte bb=baseToComplementExtended[b[j]];
				if(aa!=bb){
					if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
						if(earlyExit && i<iprefix){return false;}
						mismatches++;
						if(verbose){System.err.println("i="+i+", j="+j+", "+(char)aa+"!="+(char)bb+", mismatches="+mismatches+"/"+maxMismatches);}
						if(mismatches>maxMismatches){
							if(bandy==null || maxEdits<1){return false;}
							if(verbose){System.err.println("Mismatches exceeded maximum, attempting banded alignment.");}
							int edits=bandy.alignForwardRC(b, a, b.length-1, start1, maxEdits, exact);
							assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
							stop2=bandy.lastQueryLoc;
							stop1=bandy.lastRefLoc;
							return edits<=maxEdits && bandy.score()>2*edits; //Set at 2*edits instead of 4*edits to prevent assertion errors when reversing alignment
						}
					}
				}
			}
			return true;
		}

		/**
		 * Scans both inputs toward lower coordinates. A start1 beyond this unit
		 * reduces start2 by the excess and clamps start1 to this unit's last base.
		 * Uses the larger remaining extent for thresholds as in {@link #overlapsForward},
		 * but the full candidate length for the substitution allowance. Its fallback
		 * starts at the candidate's last base and the adjusted start1, rather than
		 * the adjusted start2. Wildcard and alignment acceptance rules are shared.
		 * @param u2 Candidate with nonnull bases
		 * @param start1 Proposed zero-based start for reverse traversal of this unit
		 * @param start2 Proposed zero-based start for reverse candidate traversal
		 * @param bandy Optional caller-owned aligner, updated only on fallback
		 * @param earlyExit Reject a counted mismatch in the first k-1 scanned positions
		 * @param maxEdits Maximum fallback distance; nonpositive disables alignment
		 * @return Whether this reverse traversal passes
		 */
		private boolean overlapsReverse(Unit u2, int start1, int start2, BandedAligner bandy, boolean earlyExit, int maxEdits){
			if(verbose){System.err.println("overlapsReverse(u1="+this.name()+", u2="+u2.name()+", start1="+start1+", start2="+start2+", earlyExit="+earlyExit+")");}

			final int len1=length(), len2=u2.length();
			if(start1>=len1){
				start2-=(start1-len1+1);
				start1=len1-1;
				if(verbose){System.err.println("Modified: start1="+start1+", start2="+start2);}
			}
			final int overlapLength=Tools.min(start1+1, start2+1);
			final int overlapLength2=Tools.max(start1+1, start2+1);
			int stop1=start1-overlapLength+1, stop2=start2-overlapLength+1;
			if(verbose){System.err.println("Calculated stop1="+stop1+", stop2="+stop2+", overlapLength="+overlapLength);}

			if(!allowAllContainedOverlaps || overlapLength>Tools.min(len1, len2)){
				if(overlapLength2<minOverlapCluster){return false;}
				if(minOverlapPercentCluster>0f && (overlapLength2*100f/Tools.min(len1, len2))<minOverlapPercentCluster){return false;}
			}

			final byte[] a=bases(), b=u2.bases();
			assert(a!=null && b!=null) : "Null bases for "+code1+" or "+u2.code1;
			int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, b.length);
			
			if(verbose){
				System.err.println("start1="+start1+", stop1="+stop1+", len1="+len1+", start2="+start2+", stop2="+stop2+", len2="+len2+
						", overlapLen="+overlapLength+", maxMismatches="+maxMismatches+", maxEdits="+maxEdits);
			}
			
			for(int i=start1, j=start2, iprefix=start1-k2; i>=stop1; i--, j--){
				byte aa=a[i];
				byte bb=b[j];
				if(aa!=bb){
					if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
						if(earlyExit && i>iprefix){return false;}
						mismatches++;
						if(verbose){System.err.println("i="+i+", j="+j+", "+(char)aa+"!="+(char)bb+", mismatches="+mismatches+"/"+maxMismatches);}
						if(mismatches>maxMismatches){
							if(bandy==null || maxEdits<1){return false;}
							if(verbose){System.err.println("Mismatches exceeded maximum, attempting banded alignment.");}
							int edits=bandy.alignReverse(b, a, b.length-1, start1, maxEdits, exact);
							assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
							stop2=bandy.lastQueryLoc;
							stop1=bandy.lastRefLoc;
							return edits<=maxEdits && bandy.score()>2*edits; //Set at 2*edits instead of 4*edits to prevent assertion errors when reversing alignment
						}
					}
				}
			}
			return true;
		}

		/**
		 * Scans this unit in reverse against complemented candidate bases forward.
		 * Returns false when reverse complements are ignored. A start1 beyond this
		 * unit advances start2 by the excess and clamps start1 to this unit's last base.
		 * Uses the larger remaining extent for thresholds as in {@link #overlapsForward},
		 * but the full candidate length for the substitution allowance. Its fallback
		 * starts at candidate position zero and the adjusted start1, rather than
		 * the adjusted start2. Wildcard and alignment acceptance rules are shared.
		 * @param u2 Candidate with nonnull bases
		 * @param start1 Proposed zero-based start for reverse traversal of this unit
		 * @param start2 Proposed zero-based start for forward candidate traversal
		 * @param bandy Optional caller-owned aligner, updated only on fallback
		 * @param earlyExit Reject a counted mismatch at candidate coordinates below k-1
		 * @param maxEdits Maximum fallback distance; nonpositive disables alignment
		 * @return Whether this reverse-complement orientation passes
		 */
		private boolean overlapsReverseRC(Unit u2, int start1, int start2, BandedAligner bandy, boolean earlyExit, int maxEdits){
			if(verbose){System.err.println("overlapsReverseRC(u1="+this.name()+", u2="+u2.name()+", start1="+start1+", start2="+start2+", earlyExit="+earlyExit+")");}
			
			if(ignoreReverseComplement){return false;}
			final int len1=length(), len2=u2.length();
			if(start1>=len1){
				start2+=(start1-len1+1);
				start1=len1-1;
				if(verbose){System.err.println("Modified: start1="+start1+", start2="+start2);}
			}
			final int overlapLength=Tools.min(start1+1, len2-start2);
			final int overlapLength2=Tools.max(start1+1, len2-start2);
			int stop1=start1-overlapLength+1, stop2=start2+overlapLength-1;
			if(verbose){System.err.println("Calculated stop1="+stop1+", stop2="+stop2+", overlapLength="+overlapLength);}

			if(!allowAllContainedOverlaps || overlapLength>Tools.min(len1, len2)){
				if(overlapLength2<minOverlapCluster){return false;}
				if(minOverlapPercentCluster>0f && (overlapLength2*100f/Tools.min(len1, len2))<minOverlapPercentCluster){return false;}
			}
			
			final byte[] a=bases(), b=u2.bases();
			assert(a!=null && b!=null) : "Null bases for "+code1+" or "+u2.code1;
			int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, b.length);

			if(verbose){
				System.err.println("start1="+start1+", stop1="+stop1+", len1="+len1+", start2="+start2+", stop2="+stop2+", len2="+len2+
						", overlapLen="+overlapLength+", maxMismatches="+maxMismatches+", maxEdits="+maxEdits);
			}
			
			for(int i=start1, j=start2; j<=stop2; i--, j++){
				byte aa=a[i];
				byte bb=baseToComplementExtended[b[j]];
				if(aa!=bb){
					if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
						if(earlyExit && j<k2){return false;}
						mismatches++;
						if(verbose){System.err.println("i="+i+", j="+j+", "+(char)aa+"!="+(char)bb+", mismatches="+mismatches+"/"+maxMismatches);}
						if(mismatches>maxMismatches){
							if(bandy==null || maxEdits<1){return false;}
							if(verbose){System.err.println("Mismatches exceeded maximum, attempting banded alignment.");}
							int edits=bandy.alignReverseRC(b, a, 0, start1, maxEdits, exact);
							assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
							stop2=bandy.lastQueryLoc;
							stop1=bandy.lastRefLoc;
							return edits<=maxEdits && bandy.score()>2*edits; //Set at 2*edits instead of 4*edits to prevent assertion errors when reversing alignment
						}
					}
				}
			}
			return true;
		}



		/** Builds an overlap by scanning both reads forward. A negative start1 advances
		 * the candidate's start by -start1 and resets this unit's start to zero.
		 * The initial span is the shorter remaining tail. With allowAllContainedOverlaps
		 * false, applies minOverlapCluster and any positive minOverlapPercentCluster to
		 * that span; the percentage uses the shorter full read as its denominator.
		 * Unequal bases count when exact is true or both bases are fully defined.
		 * The substitution allowance uses calcMaxEdits with maxSubs, minIdentityMult
		 * and the initial span. If the early check passes, a count above one with an aligner
		 * takes precedence over ordinary allowance rejection and requires positive maxEdits.
		 * alignForward must return at most maxEdits with score greater than four times
		 * the returned edit count. When that alignment branch is not taken, a mismatch
		 * count above the substitution allowance rejects.
		 * An accepted alignment supplies new stop coordinates but retains the initial span
		 * and stores its edit count as both mismatches and edits. A direct scan stores
		 * counted mismatches and zero edits. The Overlap constructor orders the units
		 * and converts reverse traversal to a forward type before returning.
		 * @param u2 Candidate unit with retained bases
		 * @param start1 Initial zero-based coordinate paired with the candidate's first base
		 * @param bandy Optional reusable aligner, also used by constructor assertion checks
		 * @param earlyExit Reject a counted mismatch at a candidate coordinate below k-1
		 * @return Accepted overlap in the constructor's unit order and direction, or null */
		private Overlap makeOverlapForward(Unit u2, int start1, BandedAligner bandy, boolean earlyExit){
			if(verbose){System.err.println("makeOverlapForward(u1="+this.name()+", u2="+u2.name()+", start="+start1+", earlyExit="+earlyExit+")");}
			final int len1=length(), len2=u2.length();
			int start2=0;
			if(start1<0){
				start2-=start1;
				start1=0;
			}
			final int overlapLength=Tools.min(len1-start1, len2-start2);
			final int overlapLength2=Tools.max(len1-start1, len2-start2);
			int stop1=start1+overlapLength-1, stop2=start2+overlapLength-1;
			if(verbose){System.err.println("Calculated stop1="+stop1+", stop2="+stop2+", overlapLength="+overlapLength);}

			if(!allowAllContainedOverlaps || overlapLength>Tools.min(len1, len2)){
				if(overlapLength<minOverlapCluster){return null;}
				if(minOverlapPercentCluster>0f && (overlapLength*100f/Tools.min(len1, len2))<minOverlapPercentCluster){return null;}
			}

			final byte[] a=bases(), b=u2.bases();
			assert(a!=null && b!=null) : "Null bases for "+code1+" or "+u2.code1;
			int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, overlapLength);

			if(verbose){
				System.err.println("start1="+start1+", stop1="+stop1+", len1="+len1+", start2="+start2+", stop2="+stop2+", len2="+len2+
						", overlapLen="+overlapLength+", maxMismatches="+maxMismatches+", maxEdits="+maxEdits);
			}

			for(int i=start1, j=start2; j<=stop2; i++, j++){
				byte aa=a[i];
				byte bb=b[j];
				if(aa!=bb){
					if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
						if(earlyExit && j<k2){return null;}
						mismatches++;
						if(verbose){System.err.println("i="+i+", j="+j+", "+(char)aa+"!="+(char)bb+", mismatches="+mismatches+"/"+maxMismatches);}
						if(mismatches>1 && bandy!=null){
							if(maxEdits<1){return null;}
							if(verbose){System.err.println("mismatches exceeded 1, attempting banded alignment.");}
							int edits=bandy.alignForward(b, a, start2, start1, maxEdits, exact);
							if(edits>maxEdits || bandy.score()<=4*edits){
								if(verbose){System.err.println((edits>maxEdits ? "Too many edits" : "Alignment score too low")+"; returning null.");}
								return null;
							}
							assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
							stop2=bandy.lastQueryLoc;
							stop1=bandy.lastRefLoc;
//							if(bandy.lastOffset>0){//Ref longer than query
//								for(int k=0; k<bandy.lastOffset; k++){
//									if(stop1+1<=len1){stop1++;}
//									else{stop2--;}//I don't think this can happen
//								}
//							}else if(bandy.lastOffset<0){//Query longer than ref
//								for(int k=0; k>bandy.lastOffset; k--){
//									if(stop2+1<=len2){stop2++;}
//									else{stop1--;}
//								}
//							}
							return new Overlap(this, u2, FORWARD, start1, start2, stop1, stop2, overlapLength, edits, edits, bandy);
						}else if(mismatches>maxMismatches){return null;}
					}
				}
			}
			return new Overlap(this, u2, FORWARD, start1, start2, stop1, stop2, overlapLength, mismatches, 0, bandy);
		}

		/** Scans this unit forward and the candidate backward, complementing candidate bases.
		 * Returns null when reverse complements are ignored. A negative start1 moves
		 * the candidate's start left by -start1 and resets this unit's start to zero.
		 * Uses the common remaining span for the minimum-overlap checks and the candidate's
		 * full length for the substitution allowance. Mismatch counting, the alignment
		 * decision and result construction follow
		 * {@link #makeOverlapForward(Unit, int, BandedAligner, boolean)}, using alignForwardRC.
		 * @param u2 Candidate unit with retained bases
		 * @param start1 Initial zero-based coordinate paired with the complement of the candidate's last base
		 * @param bandy Optional reusable aligner, also used by constructor assertion checks
		 * @param earlyExit Reject a counted mismatch in the first k-1 scanned positions of this unit
		 * @return Accepted overlap in the constructor's unit order and direction, or null */
		private Overlap makeOverlapForwardRC(Unit u2, int start1, BandedAligner bandy, boolean earlyExit){
			if(verbose){System.err.println("makeOverlapForwardRC(u1="+this.name()+", u2="+u2.name()+", start="+start1+", earlyExit="+earlyExit+")");}
			if(ignoreReverseComplement){return null;}
			final int len1=length(), len2=u2.length();
			int start2=len2-1;
			if(start1<0){
				start2+=start1;
				start1=0;
			}
			final int overlapLength=Tools.min(len1-start1, start2+1);
			final int overlapLength2=Tools.max(len1-start1, start2+1);
			int stop1=start1+overlapLength-1, stop2=start2-overlapLength+1;
			if(verbose){System.err.println("Calculated stop1="+stop1+", stop2="+stop2+", overlapLength="+overlapLength);}

			if(!allowAllContainedOverlaps || overlapLength>Tools.min(len1, len2)){
				if(overlapLength<minOverlapCluster){return null;}
				if(minOverlapPercentCluster>0f && (overlapLength*100f/Tools.min(len1, len2))<minOverlapPercentCluster){return null;}
			}

			final byte[] a=bases(), b=u2.bases();
			assert(a!=null && b!=null) : "Null bases for "+code1+" or "+u2.code1;
			int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, b.length);

			for(int i=start1, j=start2, iprefix=start1+k2; i<=stop1; i++, j--){
				byte aa=a[i];
				byte bb=baseToComplementExtended[b[j]];
				if(aa!=bb){
					if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
						if(earlyExit && i<iprefix){return null;}
						mismatches++;
						if(verbose){System.err.println("i="+i+", j="+j+", "+(char)aa+"!="+(char)bb+", mismatches="+mismatches+"/"+maxMismatches);}
						if(mismatches>1 && bandy!=null){
							if(maxEdits<1){return null;}
							if(verbose){System.err.println("mismatches exceeded 1, attempting banded alignment.");}
							int edits=bandy.alignForwardRC(b, a, start2, start1, maxEdits, exact);
							if(edits>maxEdits || bandy.score()<=4*edits){
								if(verbose){System.err.println((edits>maxEdits ? "Too many edits" : "Alignment score too low")+"; returning null.");}
								return null;
							}
							assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
							stop2=bandy.lastQueryLoc;
							stop1=bandy.lastRefLoc;
//							if(bandy.lastOffset>0){//Ref longer than query
//								for(int k=0; k<bandy.lastOffset; k++){
//									if(stop1+1<=len1){stop1++;}
//									else{stop2++;}//I don't think this can happen
//								}
//							}else if(bandy.lastOffset<0){//Query longer than ref
//								for(int k=0; k>bandy.lastOffset; k--){
//									if(stop2>0){stop2--;}
//									else{stop1--;}
//								}
//							}
							return new Overlap(this, u2, FORWARDRC, start1, start2, stop1, stop2, overlapLength, edits, edits, bandy);
						}else if(mismatches>maxMismatches){return null;}
					}
				}
			}
			return new Overlap(this, u2, FORWARDRC, start1, start2, stop1, stop2, overlapLength, mismatches, 0, bandy);
		}

		/** Scans both stored sequences backward. If start1 lies beyond this unit's end,
		 * moves the candidate's start left by the excess and resets start1 to the last base.
		 * Uses the common remaining span for the minimum-overlap checks and the candidate's
		 * full length for the substitution allowance. Mismatch counting, the alignment
		 * decision and result construction follow
		 * {@link #makeOverlapForward(Unit, int, BandedAligner, boolean)}, using alignReverse.
		 * @param u2 Candidate unit with retained bases
		 * @param start1 Initial zero-based coordinate paired with the candidate's last base
		 * @param bandy Optional reusable aligner, also used by constructor assertion checks
		 * @param earlyExit Reject a counted mismatch in the first k-1 scanned positions of this unit
		 * @return Accepted overlap in the constructor's unit order and direction, or null */
		private Overlap makeOverlapReverse(Unit u2, int start1, BandedAligner bandy, boolean earlyExit){
			if(verbose){System.err.println("makeOverlapReverse(u1="+this.name()+", u2="+u2.name()+", start="+start1+", earlyExit="+earlyExit+")");}

			final int len1=length(), len2=u2.length();
			int start2=len2-1;
			if(start1>=len1){
				start2-=(start1-len1+1);
				start1=len1-1;
			}
			final int overlapLength=Tools.min(start1+1, start2+1);
			final int overlapLength2=Tools.max(start1+1, start2+1);
			int stop1=start1-overlapLength+1, stop2=start2-overlapLength+1;
			if(verbose){System.err.println("Calculated stop1="+stop1+", stop2="+stop2+", overlapLength="+overlapLength);}

			if(!allowAllContainedOverlaps || overlapLength>Tools.min(len1, len2)){
				if(overlapLength<minOverlapCluster){return null;}
				if(minOverlapPercentCluster>0f && (overlapLength*100f/Tools.min(len1, len2))<minOverlapPercentCluster){return null;}
			}

			final byte[] a=bases(), b=u2.bases();
			assert(a!=null && b!=null) : "Null bases for "+code1+" or "+u2.code1;
			int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, b.length);

			if(verbose){
				System.err.println("start1="+start1+", stop1="+stop1+", len1="+len1+", start2="+start2+", stop2="+stop2+", len2="+len2+
						", overlapLen="+overlapLength+", maxMismatches="+maxMismatches+", maxEdits="+maxEdits);
			}

			for(int i=start1, j=start2, iprefix=start1-k2; i>=stop1; i--, j--){
				byte aa=a[i];
				byte bb=b[j];
				if(aa!=bb){
					if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
						if(earlyExit && i>iprefix){return null;}
						mismatches++;
						if(verbose){System.err.println("i="+i+", j="+j+", "+(char)aa+"!="+(char)bb+", mismatches="+mismatches+"/"+maxMismatches);}
						if(mismatches>1 && bandy!=null){
							if(maxEdits<1){return null;}
							if(verbose){System.err.println("mismatches exceeded 1, attempting banded alignment.");}
							int edits=bandy.alignReverse(b, a, start2, start1, maxEdits, exact);
							if(edits>maxEdits || bandy.score()<=4*edits){
								if(verbose){System.err.println((edits>maxEdits ? "Too many edits" : "Alignment score too low")+"; returning null.");}
								return null;
							}
							assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
							stop2=bandy.lastQueryLoc;
							stop1=bandy.lastRefLoc;
//							if(bandy.lastOffset>0){//Ref longer than query
//								for(int k=0; k<bandy.lastOffset; k++){
//									if(stop1>0){stop1--;}
//									else{stop2++;}//I don't think this can happen
//								}
//							}else if(bandy.lastOffset<0){//Query longer than ref
//								for(int k=0; k>bandy.lastOffset; k--){
//									if(stop2>0){stop2--;}
//									else{stop1++;}
//								}
//							}
							return new Overlap(this, u2, REVERSE, start1, start2, stop1, stop2, overlapLength, edits, edits, bandy);
						}else if(mismatches>maxMismatches){return null;}
					}
				}
			}
			return new Overlap(this, u2, REVERSE, start1, start2, stop1, stop2, overlapLength, mismatches, 0, bandy);
		}

		/** Scans this unit backward and the candidate forward, complementing candidate bases.
		 * Returns null when reverse complements are ignored. If start1 lies beyond this
		 * unit's end, advances the candidate's start by the excess and resets start1 to
		 * this unit's last base. Uses the common remaining span for minimum-overlap checks
		 * and the candidate's full length for the substitution allowance. Mismatch counting,
		 * the alignment decision and result construction follow
		 * {@link #makeOverlapForward(Unit, int, BandedAligner, boolean)}, using alignReverseRC.
		 * @param u2 Candidate unit with retained bases
		 * @param start1 Initial zero-based coordinate paired with the complement of the candidate's first base
		 * @param bandy Optional reusable aligner, also used by constructor assertion checks
		 * @param earlyExit Reject a counted mismatch at a candidate coordinate below k-1
		 * @return Accepted overlap in the constructor's unit order and direction, or null */
		private Overlap makeOverlapReverseRC(Unit u2, int start1, BandedAligner bandy, boolean earlyExit){
			if(verbose){System.err.println("makeOverlapReverseRC(u1="+this.name()+", u2="+u2.name()+", start="+start1+", earlyExit="+earlyExit+")");}
			if(ignoreReverseComplement){return null;}
			final int len1=length(), len2=u2.length();
			int start2=0;
			if(start1>=len1){
				start2+=(start1-len1+1);
				start1=len1-1;
			}
			final int overlapLength=Tools.min(start1+1, len2-start2);
			final int overlapLength2=Tools.max(start1+1, len2-start2);
			int stop1=start1-overlapLength+1, stop2=start2+overlapLength-1;
			if(verbose){System.err.println("Calculated stop1="+stop1+", stop2="+stop2+", overlapLength="+overlapLength);}

			if(!allowAllContainedOverlaps || overlapLength>Tools.min(len1, len2)){
				if(overlapLength<minOverlapCluster){return null;}
				if(minOverlapPercentCluster>0f && (overlapLength*100f/Tools.min(len1, len2))<minOverlapPercentCluster){return null;}
			}

			final byte[] a=bases(), b=u2.bases();
			assert(a!=null && b!=null) : "Null bases for "+code1+" or "+u2.code1;
			int mismatches=0, maxMismatches=calcMaxEdits(maxSubs, minIdentityMult, b.length);

			if(verbose){
				System.err.println("start1="+start1+", stop1="+stop1+", len1="+len1+", start2="+start2+", stop2="+stop2+", len2="+len2+
						", overlapLen="+overlapLength+", maxMismatches="+maxMismatches+", maxEdits="+maxEdits);
			}

			for(int i=start1, j=start2; j<=stop2; i--, j++){
				byte aa=a[i];
				byte bb=baseToComplementExtended[b[j]];
				if(aa!=bb){
					if(exact || (AminoAcid.isFullyDefined(aa) && AminoAcid.isFullyDefined(bb))){
						if(earlyExit && j<k2){return null;}
						mismatches++;
						if(verbose){System.err.println("i="+i+", j="+j+", "+(char)aa+"!="+(char)bb+", mismatches="+mismatches+"/"+maxMismatches);}
						if(mismatches>1 && bandy!=null){
							if(maxEdits<1){return null;}
							if(verbose){System.err.println("mismatches exceeded 1, attempting banded alignment.");}
							int edits=bandy.alignReverseRC(b, a, start2, start1, maxEdits, exact);
							if(edits>maxEdits || bandy.score()<=4*edits){
								if(verbose){System.err.println((edits>maxEdits ? "Too many edits" : "Alignment score too low")+"; returning null.");}
								return null;
							}
							assert(b.length<k || a.length<k || bandy.lastRow>=k2 || edits>maxEdits) : b.length+", "+k+", "+bandy.lastRow+", "+edits;
							stop2=bandy.lastQueryLoc;
							stop1=bandy.lastRefLoc;
//							if(bandy.lastOffset>0){//Ref longer than query
//								for(int k=0; k<bandy.lastOffset; k++){
//									if(stop1>0){stop1--;}
//									else{stop2--;}//I don't think this can happen
//								}
//							}else if(bandy.lastOffset<0){//Query longer than ref
//								for(int k=0; k>bandy.lastOffset; k--){
//									if(stop2+1<=len2){stop2++;}
//									else{stop1++;}
//								}
//							}
							return new Overlap(this, u2, REVERSERC, start1, start2, stop1, stop2, overlapLength, edits, edits, bandy);
						}else if(mismatches>maxMismatches){return null;}
					}
				}
			}
			return new Overlap(this, u2, REVERSERC, start1, start2, stop1, stop2, overlapLength, mismatches, 0, bandy);
		}
		
		/**
		 * Delegates unit ordering and any mate tie break to comparePairedRC.
		 * @param b Nonnull unit to compare
		 * @return Negative if this unit sorts first, positive if b sorts first, or zero for a tie
		 * @throws NullPointerException if b is null
		 * @see Dedupe2#comparePairedRC(Unit, Unit)
		 */
		@Override
		public int compareTo(Unit b){
			int x=comparePairedRC(this, b);
//			int y=comparePairedRC(b, this);
//			boolean eq1=this.equals(b);
//			boolean eq2=b.equals(this);
//
//			assert((x==y)==(x==0)) : x+", "+y+"\n"+this+"\n"+b;
//			assert((x>0 == y<0) || (x==0 && y==0)) : x+", "+y+"\n"+this+"\n"+b;
//
//			assert(eq1==eq2): x+", "+y+"\n"+this+"\n"+b;
//			assert(eq1==(x==0)): x+", "+y+"\n"+this+"\n"+b;
//
//			assert(eq1 || this!=b);
//
//			if(verbose){ //TODO: Remove
//				System.err.println(this+"\n"+b+"\n"+this.r.toFastq()+"\n"+this.r.mate.toFastq()+"\n"+b.r.toFastq()+"\n"+b.r.mate.toFastq()+"\n");
//				System.err.println("\n"+x+", "+y+", "+eq1+", "+eq2);
//				verbose=false;
//			}
			
			return x;
		}
		
		/** Tests unit equality; null and non-Unit arguments are unequal. */
		@Override
		public boolean equals(Object b){return b instanceof Unit && equals((Unit)b);}
		/** Returns false for null, otherwise delegates to pairedEqualsRC. */
		public boolean equals(Unit b){
			if(b==null){return false;}
			boolean x=pairedEqualsRC(this, b);
//			assert(x==pairedEqualsRC(b, this));
//			assert(x==(comparePairedRC(this, b)==0));
//			assert(x==(comparePairedRC(b, this)==0));
//			assert(x || this!=b);
//			System.err.println("\n****EQUALS?****:\n"+this+"\n"+b+"\n**** ****"); //TODO: Remove
			return x;
		}
		
		/** Folds code1's high and low 32-bit halves into a hash. */
		@Override
		public int hashCode(){
			return (int)((code1^(code1>>>32))&0xFFFFFFFFL);
		}
		
		/** Changes output eligibility by clearing or setting the invalid bit.
		 * Requires a value different from valid(); does not remove the read. */
		private synchronized void setValid(boolean b){
			assert(b!=valid());
//			if(!b){System.err.println("Setting invalid "+name());}
			if(b){flags&=~INVALID_MASK;}
			else{flags|=INVALID_MASK;}
			assert(b==valid());
		}
		
		/** Changes the cluster-assignment marker; requires a different value.
		 * This changes only the flag, not membership in a cluster list. */
		private synchronized void setClustered(boolean b){
			assert(b!=clustered());
			if(b){flags|=CLUSTER_MASK;}
			else{flags&=~CLUSTER_MASK;}
			assert(b==clustered());
		}
		
		/** Changes the traversal-visit marker; requires a different value.
		 * This helper does not synchronize access to flags. */
		private void setVisited(boolean b){
			assert(b!=visited());
			if(b){flags|=VISIT_MASK;}
			else{flags&=~VISIT_MASK;}
			assert(b==visited());
		}
		
		/** Records the read's current canonical orientation without changing bases.
		 * Requires a different flag value and, when r is nonnull, agreement with
		 * isCanonical(r.bases). This helper does not reverse-complement the read. */
		private synchronized void setCanonical(boolean b){
			assert(b!=canonical());
			if(b){flags|=CANON_MASK;}
			else{flags&=~CANON_MASK;}
			assert(b==canonical());
			assert(r==null || b==isCanonical(r.bases));
		}
		
		/** Changes the marker that a cluster orientation has been assigned.
		 * Requires a different value; does not change bases or the canonical flag.
		 * This helper does not synchronize access to flags. */
		private void setCanonicized(boolean b){
			assert(b!=canonicized());
			if(b){flags|=CANONICIZED_MASK;}
			else{flags&=~CANONICIZED_MASK;}
			assert(b==canonicized());
		}
		
		/** Sets or clears the orientation-contradiction marker.
		 * Repeating its current value is allowed; the read orientation is unchanged. */
		private synchronized void setCanonContradiction(boolean b){
//			assert(b!=canonContradiction());
			if(b){flags|=CANON_CONTRADICTION_MASK;}
			else{flags&=~CANON_CONTRADICTION_MASK;}
			assert(b==canonContradiction());
		}
		
		/** Stores a signed cluster coordinate and marks it valid.
		 * Requires the previous offset-valid flag to be clear, via {@link #setOffsetValid}.
		 * Does not clear an existing offset-contradiction marker. */
		private synchronized void setOffset(int x){
			offset=x;
			setOffsetValid(true);
		}
		
		/** Sets the offset-valid bit without changing the stored coordinate.
		 * Requires the current bit to be clear even when b is false; this is not
		 * a reset for an already valid offset. {@link #clearVolatileFlags} clears it. */
		private synchronized void setOffsetValid(boolean b){
			assert(!offsetValid());
			if(b){flags|=OFFSET_VALID_MASK;}
			else{flags&=~OFFSET_VALID_MASK;}
			assert(b==offsetValid());
		}
		
		/** Sets or clears the offset-contradiction marker, requiring a valid offset.
		 * Repeating its current value is allowed; the stored coordinate is unchanged. */
		private synchronized void setOffsetContradiction(boolean b){
//			assert(b!=offsetContradiction());
			assert(offsetValid());
			if(b){flags|=OFFSET_CONTRADICTION_MASK;}
			else{flags&=~OFFSET_CONTRADICTION_MASK;}
			assert(b==offsetContradiction());
		}
		
		/** Reverse-complements the read, swaps its stored prefix and suffix keys
		 * at each indexed position, and toggles the unit's orientation flag. */
		private void reverseComplement(){
			assert(r!=null);
			r.reverseComplement();
			
			if(prefixes!=null){
				assert(suffixes!=null) : "Can't rcomp with null suffix array.";
				for(int i=0; i<prefixes.length; i++){
					long temp=prefixes[i];
					prefixes[i]=suffixes[i];
					suffixes[i]=temp;
				}
			}
			setCanonical(!canonical());
		}
		
		/**
		 * Chooses the first unit in an overlap by length, then code1, then code2,
		 * preferring the larger value at each step. If all three tie, a positive
		 * compareTo result puts this unit first. If compareTo also ties, this unit
		 * comes first when its numeric read ID is at least as large as the other's.
		 * @return True if this unit should be stored as the first endpoint
		 */
		public boolean firstInOverlap(Unit u2){
			assert(this!=u2) : "\n"+this.r+"\n"+u2.r;
			if(u2.length()!=length()){return u2.length()<length();}
			if(u2.code1!=code1){return u2.code1<code1;}
			if(u2.code2!=code2){return u2.code2<code2;}
			int x=compareTo(u2);
			assert(x!=0 || (r!=null && r.mate!=null));
			if(x!=0){return x>=0;}
			return r.numericID>=u2.r.numericID;
		}
		
		/** Returns true for all units when subsetCount is less than two. Otherwise
		 * the first read's code1, with its sign bit cleared, modulo subsetCount
		 * gives the subset index. A second mate uses the first mate's assignment. */
		public final boolean inSet(){
			if(subsetCount<2){return true;}
			if(r.pairnum()>0){return ((Unit)r.mate.obj).inSet();}
			return ((code1&Long.MAX_VALUE)%subsetCount)==subset;
		}
		
		/** Returns the read's backing base array, or null when r is null.
		 * The returned array is not copied. */
		public byte[] bases(){return r==null ? null : r.bases;}

		/** Returns the read's identifier, or null when r is null. */
		public String name(){return r!=null ? r.id : null /*code+""*/;}
		/** Formats name, stored hashes/length, first affix keys, orientation and depth.
		 * Requires both affix arrays to contain element zero. */
		@Override
		public String toString(){return "("+name()+","+code1+","+code2+","+length()+","+prefixes[0]+","+suffixes[0]+","+(canonical() ? "c" : "nc")+",d="+depth+")";}
		
		
		/** Associated read, retained by reference rather than copied. */
		public final Read r;
		/** Smaller of the forward and reverse-complement whole-read hashes. */
		public final long code1;
		/** Larger of the forward and reverse-complement whole-read hashes. */
		public final long code2;
		/** Indexed prefix k-mer keys; unavailable windows store -1.
		 * Allocated only for a positive affix-map count. */
		public final long[] prefixes=(numAffixMaps>0 ? new long[numAffixMaps] : null);
		/** Suffix keys used by unit comparisons and orientation changes.
		 * Retained even when suffix indexing in the affix maps is disabled. */
		public final long[] suffixes=(numAffixMaps>0 ? new long[numAffixMaps] : null);
		
		/** Position of the read's left end in the cluster's forward orientation.
		 * Initially relative to the root, then shifted by generateOffsetsBreadthFirst. */
		public int offset=-999999999;
		/** Defaults to one; replaced by this mate's parsed header depth when
		 * depth parsing is enabled and produces a value. */
		public int depth=1;
//		private boolean valid=true;

		/** Overlap-setup list index for a valid first-mate unit, also copied to its mate.
		 * Other map entries visited by that setup receive Integer.MAX_VALUE.
		 * Used for cluster lookup and overlap/containment tie-breaking. */
		public int unitID;

		/** Nullable list of incident overlap references. */
		public ArrayList<Overlap> overlapList;
		
		/** Packed sequence length, mate/orientation metadata and processing flags. */
		private long flags;
		/** Returns the stored canonical-orientation flag for the read's current orientation. */
		public final boolean canonical(){return (CANON_MASK&flags)!=0;}
		/** Returns whether the stored invalid flag is clear. */
		public final boolean valid(){return (INVALID_MASK&flags)==0;}
		/** Returns the sequence length stored when this unit was constructed. */
		public final int length(){return (int)(LEN_MASK&flags);}
		/** Returns the stored cluster position of this read's left end. Requires a valid offset. */
		public final int offset(){
			assert(offsetValid());
			return offset;
		}
		/** Returns one for the saved second-mate flag, otherwise zero. */
		public int pairnum(){return (PAIRNUM_MASK&flags)==PAIRNUM_MASK ? 1 : 0;}
		
		/** Clears traversal visits, canonicization progress, offset validity and both
		 * contradiction flags. The stored offset must be assigned again before use. */
		public void clearVolatileFlags(){
			flags=flags&~(CANONICIZED_MASK|VISIT_MASK|CANON_CONTRADICTION_MASK|OFFSET_VALID_MASK|OFFSET_CONTRADICTION_MASK);
			assert(!visited());
			assert(!canonicized());
			assert(!canonContradiction());
			assert(!offsetValid());
			assert(!offsetContradiction());
		}
		
		/** Returns the stored traversal-visit flag. */
		public boolean visited(){return (VISIT_MASK&flags)==VISIT_MASK;}
		/** Returns whether this unit is marked as assigned to a cluster. */
		public boolean clustered(){return (CLUSTER_MASK&flags)==CLUSTER_MASK;}
		/** Returns whether a cluster orientation has been assigned. */
		public boolean canonicized(){return (CANONICIZED_MASK&flags)==CANONICIZED_MASK;}
		/** Returns the stored cluster-orientation contradiction flag. */
		public boolean canonContradiction(){return (CANON_CONTRADICTION_MASK&flags)==CANON_CONTRADICTION_MASK;}
		/** Returns whether the stored cluster coordinate is marked valid. */
		public boolean offsetValid(){return (OFFSET_VALID_MASK&flags)==OFFSET_VALID_MASK;}
		/** Returns the stored offset-contradiction flag. */
		public boolean offsetContradiction(){return (OFFSET_CONTRADICTION_MASK&flags)==OFFSET_CONTRADICTION_MASK;}
		/** True if either an orientation or offset contradiction is marked. */
		public boolean contradiction(){return offsetContradiction() || canonContradiction();}

		/** Low 31 bits storing the read length captured at construction. */
		private static final long LEN_MASK=0x7FFFFFFFL;
		/** Records whether the read's current stored sequence is in canonical orientation. */
		private static final long CANON_MASK=(1L<<33);
		/** Marks a unit invalid; valid() tests for this bit being clear. */
		private static final long INVALID_MASK=(1L<<34);
		/** Traversal-visit marker cleared by clearVolatileFlags. */
		private static final long VISIT_MASK=(1L<<35);
		/** Cluster-assignment marker retained by clearVolatileFlags. */
		private static final long CLUSTER_MASK=(1L<<36);
		/** Cluster-orientation assignment marker, distinct from CANON_MASK. */
		private static final long CANONICIZED_MASK=(1L<<37);
		/** Cluster-orientation contradiction marker cleared by clearVolatileFlags. */
		private static final long CANON_CONTRADICTION_MASK=(1L<<38);
		/** Marks the stored offset as usable; volatile-state reset clears this bit without replacing offset. */
		private static final long OFFSET_VALID_MASK=(1L<<39);
		/** Cluster-coordinate contradiction marker cleared by clearVolatileFlags. */
		private static final long OFFSET_CONTRADICTION_MASK=(1L<<40);
		/** Second-mate indicator captured from the read at construction. */
		private static final long PAIRNUM_MASK=(1L<<41);
	}
	
	private static final class UnitOffsetComparator implements Comparator<Unit>{
		
		UnitOffsetComparator(){}
		
		/** Places units with valid offsets first, then orders their signed coordinates.
		 * Equal valid offsets or two unset offsets use Unit.compareTo. */
		@Override
		public int compare(Unit a, Unit b){
			if(a.offsetValid() && b.offsetValid()){
				final int x=Integer.compare(a.offset(), b.offset());
				if(x!=0){return x;}
			}else{
				if(a.offsetValid()){return -1;}
				if(b.offsetValid()){return 1;}
			}
			return a.compareTo(b);
		}
		
	}
	
	private static final class ClusterLengthComparator implements Comparator<ArrayList<Unit>>{
		
		ClusterLengthComparator(){}
		
		/** Orders clusters by decreasing number of units. For equal nonzero sizes,
		 * compares the first unit of each cluster. Two empty clusters compare equal. */
		@Override
		public int compare(ArrayList<Unit> a, ArrayList<Unit> b){
			if(a.size()!=b.size()){return b.size()-a.size();}
			if(a.isEmpty() && b.isEmpty()){return 0;}
			return a.get(0).compareTo(b.get(0));
		}
		
	}
	
	/** Maps each two-bit n-mer and its reverse complement to the same frequency bin.
	 * Bins are numbered from zero in ascending order of the smaller encoding in each pair. */
	private static final int[] makeNmerIndex(int n){
		final int max=(1<<(2*n))-1;
		int[] array=new int[max+1];
		
		int count=0;
		for(int i=0; i<=max; i++){
			final int a=i, b=AminoAcid.reverseComplementBinaryFast(i, n);
			int min=Tools.min(a, b);
			if(min==a){
				array[a]=array[b]=count;
				count++;
			}
		}
		return array;
	}
	
	/**
	 * Counts overlapping tetramers across the cluster, pooling each with its reverse complement.
	 * Each read starts a new window, and a base with a negative {@code AminoAcid.baseToNumber} code breaks the window.
	 * @param alu Cluster whose reads supply the bases
	 * @param array_ Optional zeroed count buffer with room for every bin. Cleared before return.
	 * @return A new array of bin counts divided by the total number of counted windows,
	 * or all zeros when no window was counted
	 */
	private static final float[] makeNmerProfile(ArrayList<Unit> alu, long[] array_){
		final int nbits=2*nmerLength;
		final long[] array=(array_==null ? new long[maxNmer+1] : array_);
		final int mask=~((-1)<<(nbits));
		
		long keysCounted=0;
		
		for(Unit u : alu){
			byte[] bases=u.r.bases;
			int len=0;
			int kmer=0;
			for(byte b : bases){
				int x=AminoAcid.baseToNumber[b];
				if(x<0){
					len=0;
					kmer=0;
				}else{
					kmer=((kmer<<2)|x)&mask;
					len++;
					if(len>=nmerLength){
						int rkmer=AminoAcid.reverseComplementBinaryFast(kmer, nmerLength);
						keysCounted++;
						array[nmerIndex[Tools.min(kmer, rkmer)]]++;
					}
				}
			}
		}
		
		if(keysCounted==0){keysCounted=1;}
		final float mult=1f/keysCounted;
		
		float[] r=new float[array.length];
		for(int i=0; i<array.length; i++){
			r[i]=array[i]*mult;
			array[i]=0;
		}
		return r;
	}
	
	/** Streams shared by workers in a processing pass and closed after the workers finish. */
	private ConcurrentReadInputStream crisa[];
	
	/** Optional removed-read writer, used through matching and containment and closed before overlap discovery. */
	private final ByteStreamWriter dupeWriter;

	/** Primary input paths, each opened as a separate stream. */
	private String[] in1=null;
	/** Optional mate-input paths matched to in1 by array index. */
	private String[] in2=null;
	/** Main sequence output path, or null when omitted. */
	private String out=null;
	/** Per-cluster path pattern; its first % is replaced with the zero-based cluster index. */
	private String clusterFilePattern=null;
	/** Optional output of a selected representative and its mate from each eligible cluster. */
	private String outbest=null;
	/** Optional output of removed duplicates and contained sequences. */
	private String outdupe=null;
	/** Optional cluster-size and normalized tetramer-frequency output. */
	private String outcsf=null;
	/** Optional overlap-graph output for generated clusters. */
	private String outgraph=null;
	/** Legacy contigbreak/n value retained by argument parsing; currently unused by processing. */
	private int maxNs=-1;
	/** Limit forwarded separately to each file-input reader, normally in fragments (reads or pairs).
	 * Collection-backed passes use no limit. */
	private long maxReads=-1;
	/** Accumulates input-stream close errors; {@link #process()} throws when set. */
	public boolean errorState=false;
	/** Sort unclustered sequence output with the configured read comparator. */
	boolean sort=false;
//	boolean ascending=true;
	/** Runs containment removal after the initial matching pass; paired file-input setup disables it. */
	boolean absorbContainment=true;
	/** Enables duplicate absorption in local and shared whole-read hash buckets. */
	boolean absorbMatch=true;
	/** Runs overlap discovery after the matching and optional containment passes. */
	boolean findOverlaps=false;
	/** Builds connected components using overlap and mate links. */
	boolean makeClusters=false;
	/** Runs the configured cluster cleanup, orientation and offset passes after grouping. */
	boolean processClusters=false;
	/** Adds cluster, contig and available offset labels to sequence-output names. */
	boolean renameClusters=false;
	/** Enables cluster processing and dispatch to the unfinished sequence-merging helpers. */
	boolean absorbOverlap=false;
	/** Index suffix keys in the affix maps in addition to prefix keys. */
	boolean storeSuffix=true;
	/** Retains read names; false clears them before trimming and unit lookup. */
	boolean storeName=true;
	/** Retains read quality arrays; false clears them before trimming and unit lookup. */
	boolean storeQuality=true;
	/** Counts unequal undefined bases as mismatches instead of allowing them as wildcards. */
	boolean exact=true;
	/** Disambiguates repeated sequence-output names when stored names are enabled. */
	boolean uniqueNames=true;
	/** Converts queued clusters to spanning trees before any other cluster processing.
	 * Disables separate cycle removal and duplicate-neighbor repair during setup. */
	boolean maxSpanningTree=false;
	
	/** Orients connected units relative to the first unit during cluster processing. */
	boolean canonicizeClusters=true;
	/** Removes overlap-list entries marked cyclic during cluster processing. */
	boolean removeCycles=true;
	/** Removes all but the first sorted overlap entry for each neighbor during cluster processing. */
	boolean fixMultiJoins=true;
	/** Prunes contradictory connections and splits components after orientation contradictions. */
	boolean fixCanonContradictions=false;
	/** Generates and normalizes cluster offsets, pruning and splitting contradictory components. */
	boolean fixOffsetContradictions=false;
	/** Enables the reciprocal-link diagnostic called from an assertion before clustering. */
	boolean countTransitive=false;
	/** Enables the duplicate-overlap diagnostic called from an assertion before clustering. */
	boolean countRedundant=false;
	
	/** Whether file setup has multiple primary inputs; also enables unclustered output ID renumbering. */
	private boolean multipleInputFiles=false;
	/** Requires the same overlap object at both endpoints in the reciprocal-link diagnostic. */
	private boolean rigorousTransitive=false;
	/** Number of affix-map offsets; map i uses end k-mers displaced by i*k bases. */
	private int numAffixMaps=1;
	/** Limit checked before adding a unit to an affix-key bucket; further insertions are skipped. */
	private int maxAffixCopies=2000000000;
	/** Scanned unit's overlap-list threshold when both endpoint lists already exist.
	 * Values above one billion bypass both endpoint thresholds. */
	private int maxEdges=2000000000;
	/** Other endpoint's overlap-list threshold when both lists exist.
	 * Parsing maxEdges sets this to twice that value, or Integer.MAX_VALUE-1 if the result is nonpositive. */
	private int maxEdges2=2000000000;
	/** Bypasses overlap thresholds when the provisional compared span does not exceed the shorter sequence. */
	private boolean allowAllContainedOverlaps=false;
//	private boolean toUpperCase=false;
	
	/** Positive first retained zero-based position for the matching pass.
	 * Nonpositive values disable forced left trimming. */
	private int forceTrimLeft=-1;
	/** Positive last retained zero-based position, inclusive, for the matching pass.
	 * Nonpositive values disable forced right trimming. */
	private int forceTrimRight=-1;
	
	/** Enable left quality trimming during the matching pass. */
	private boolean qTrimLeft=false;
	/** Enable right quality trimming during the matching pass. */
	private boolean qTrimRight=false;
	/** Quality cutoff passed to fast trimming. */
	private float trimQ=6;
	/** Quality-derived error-probability cutoff for optimal trimming. */
	private final float trimE;

	/** Edit-distance allowance for banded containment and overlap comparisons. */
	int maxEdits=0;
	/** Base substitution allowance, raised to at least maxEdits during setup.
	 * Comparisons may raise it further using minIdentityMult and their selected length. */
	int maxSubs=0;
	/** Effective width passed to banded aligners after constructor clamping. */
	int bandwidth=9;
	/** Whether a narrower-than-default band was selected, relaxing selected overlap consistency checks. */
	final boolean customBandwidth;
	/** Requested identity percentage, converted into a length-based substitution allowance. */
	float minIdentity=100;
	/** Fraction of the selected comparison length used as a rounded substitution allowance. */
	float minIdentityMult=0;
	/** Positive minimum shorter-to-longer read-length percentage for containment and overlap candidates. */
	float minLengthPercent=0;
	/** Minimum overlap span in bases; the span tested depends on the overlap helper. */
	int minOverlapCluster=100;
	/** Legacy merge-span setting retained by argument parsing; not read by processing in this class. */
	int minOverlapMerge=1;
	/** Positive minimum overlap-span percentage of the shorter read; helper-specific spans and bypass rules apply. */
	float minOverlapPercentCluster=0;
	/** Legacy merge-percentage setting retained by argument parsing; not read by processing in this class. */
	float minOverlapPercentMerge=0;

	/** Minimum unit count for clustered sequence and graph output; also used in cluster-size reports. */
	private int minClusterSize=1;
	/** Minimum unit count for cluster statistics output, independent of sequence eligibility.
	 * Set mcsfs after mcs to retain a separate threshold. */
	private int minClusterSizeForStats=1;
	/** Reduces each eligible cluster to its selected representative before sequence output.
	 * Statistics are computed first, and a retained representative also emits its mate. */
	private boolean pickBestRepresentativePerCluster=false;

	/** Matching-pass reads counted after both length checks and trimming, before partition filtering. */
	long readsProcessed=0;
	/** Post-trim bases in the matching-pass reads counted by readsProcessed. */
	long basesProcessed=0;
	/** Insertions into existing local or shared hash buckets that were not absorbed as matches. */
	long collisions=0;
	/** Units invalidated by containment, including containing units when UNIQUE_ONLY is enabled. */
	long containments=0;
	/** Sum of lengths of units counted as containments. */
	long baseContainments=0;
	/** Containment candidate hits minus invalidated units, accumulated across scans. */
	long containmentCollisions=0;
	/** Absorbed duplicate units plus retained representatives invalidated by UNIQUE_ONLY. */
	long matches=0;
	/** Sum of lengths of units counted as matches. */
	long baseMatches=0;
	/** New overlap objects accepted into endpoint lists during overlap discovery. */
	long overlaps=0;
	/** Sum of stored lengths of the newly accepted overlap objects. */
	long baseOverlaps=0;
	/** Overlap candidate hits, excluding already stored overlaps, minus newly accepted overlaps. */
	long overlapCollisions=0;
	/** Cumulative units inserted into the shared code map before later invalidation or removal. */
	long addedToMain=0;

	/** Zero-based hash partition selected for this run; mates use their first mate's partition. */
	private final int subset;
	/** Number of hash partitions; one accepts all units. */
	private final int subsetCount;
	/** Whether multiple partitions are enabled; later passes reread input instead of reusing stored reads. */
	private final boolean subsetMode;
	
	/** Affix-key window length in bases. */
	private final int k;
	/** k-1, used for affix coordinate conversion and early mismatch rejection. */
	private final int k2;
	/** Cached assertion-enabled state used to guard additional consistency scans. */
	private final boolean EA=Shared.EA();
	
	/*--------------------------------------------------------------*/
	/*----------------         Static Fields        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Comparator used when unclustered sequence-output sorting is enabled. */
	private static ReadComparator comparator=ReadLengthComparator.comparator;
	
	/** Shared worker-ID counter; input-stream visitation starts at the ID modulo the stream count. */
	private static int tcount=0;
	
	/** Shared whole-read hash buckets used for duplicate matching and later read lookup. */
	private LinkedHashMap<Long, ArrayList<Unit>> codeMap=new LinkedHashMap<Long, ArrayList<Unit>>(4000000);
//	private HashMap<LongM, ArrayList<Unit>> affixMap1=null;
//	private HashMap<LongM, ArrayList<Unit>> affixMap2=null;
	/** Candidate units indexed by end k-mers for containment and overlap scans. */
	private HashMap<LongM, ArrayList<Unit>>[] affixMaps=null;
	/** Shared queue of nonsingleton components awaiting spanning-tree or cluster processing. */
	private ArrayDeque<ArrayList<Unit>> clusterQueue=null;
	/** Completed components, including singletons and groups requiring no worker processing.
	 * Output may reorder the lists and consume their unit references. */
	private ArrayList<ArrayList<Unit>> processedClusters=null;
	/** Atomic parent links used to suppress overlaps within an existing component.
	 * Indexed by unitID and allocated only for preventTransitiveOverlaps. */
	private AtomicIntegerArray clusterNumbers=null;

	/** Orders units by valid offsets first, signed coordinates next, then Unit.compareTo. */
	private static final UnitOffsetComparator UNIT_OFFSET_COMPARATOR=new UnitOffsetComparator();
	/** Orders clusters by decreasing unit count, breaking nonempty ties with their first units. */
	private static final ClusterLengthComparator CLUSTER_LENGTH_COMPARATOR=new ClusterLengthComparator();
	/** Whole-read hash mixing values indexed by ASCII code and one of 32 modes.
	 * Lowercase letters share uppercase rows; generation uses seed 1. */
	private static final long[][] hashcodes=makeCodes2(32);
	/** Two-bit ASCII base codes: A=0, C=1, G=2 and T/U=3, in either case.
	 * Other entries are zero. */
	public static final byte[] baseToNumber=new byte[128];
	/** Two-bit ASCII complement codes: A=3, C=2, G=1 and T/U=0, in either case.
	 * Other entries are zero. */
	public static final byte[] baseToComplementNumber=new byte[128];
	/** Copies {@code AminoAcid.baseToComplementExtended}, replacing negative
	 * entries with their original character index. */
	public static final byte[] baseToComplementExtended=new byte[128];
	/** Window length for cluster composition profiles, in bases. */
	public static final int nmerLength=4;
	/** Maps each two-bit n-mer and its reverse complement to a shared zero-based profile bin. */
	public static final int[] nmerIndex=makeNmerIndex(nmerLength);
	/** Greatest profile bin index; count buffers need {@code maxNmer+1} entries. */
	public static final int maxNmer=Tools.max(nmerIndex);
	/** Progress and diagnostic destination selected by PreParser; main closes it when redirected. */
	private static PrintStream outstream=System.err;
	/** Permission to overwrite existing files */
	public static boolean overwrite=true;
	/** Permission to append to existing files */
	public static boolean append=false;
	/** Prints final overall timing and throughput after the processing phases. */
	public static boolean showSpeed=true;
	/** Enables detailed diagnostic output. */
	public static boolean verbose=false;
	/** Uses stored orientation for equality and rejects reverse-complement
	 * containment and overlap candidates. */
	public static boolean ignoreReverseComplement=false;
	/** Skips overlap candidates whose current cluster IDs match, and merges
	 * cluster IDs when an overlap is accepted. */
	public static boolean preventTransitiveOverlaps=false;
	/** Skips insertion into affix map zero; later affix maps remain eligible. */
	public static boolean ignoreAffix1=false;
	/** Reads mate-specific depth from encoded read headers when constructing units. */
	public static boolean parseDepth=false;
	/** Includes both endpoint lengths in overlap labels and diagnostic strings. */
	public static boolean printLengthInEdges=false;
	/** Multiplier allowed between the larger and smaller depths during overlap filtering.
	 * Two depths below five are always compatible; otherwise the smaller is clamped to one. */
	public static float depthRatio=2;
	/** Minimum read length in bases, checked before and after trimming.
	 * Rejecting the first mate on entry skips the pair. */
	public static int MINSCAF=0;
	/** Worker count copied from Shared after argument parsing; paired input setup may force one. */
	public static int THREADS=Shared.threads();
	/** Local code maps merge above this hash-bucket count; completed cluster batches flush at it.
	 * Also determines initial worker-buffer sizes. */
	public static int threadMaxReadsToBuffer=4000;
	/** Local code-map base-count threshold, checked after each input batch before merging. */
	public static int threadMaxBasesToBuffer=32000000;
	/** Prints phase progress, timing and memory reports. */
	public static boolean DISPLAY_PROGRESS=true;
	/** Also invalidates retained duplicate representatives and containing units
	 * when their matches are removed. */
	public static boolean UNIQUE_ONLY=false;
	/** Includes names in unit ordering when both are present and lengths tie. */
	public static boolean REQUIRE_MATCHING_NAMES=false;
	/** Uses numeric read IDs for graph node names; missing read names also use numeric IDs. */
	public static boolean NUMBER_GRAPH_NODES=true;
	/** Adds a one-based mate suffix to numeric graph node names.
	 * Paired reads receive the suffix regardless of this setting. */
	public static boolean ADD_PAIRNUM_TO_NAME=true;
	/** Allows undefined bases to extend containment and overlap scan windows. */
	public static boolean HASH_NS=false;
	
	/** Returns the opposite traversal type for a valid type (0-3), preserving reverse-complement status. */
	private static int reverseType(int type){return (type+2)%4;}
	/** Overlap traversal advances through both stored base arrays. */
	public static final int FORWARD=0;
	/** Traversal advances through the first array and retreats through the complemented second array. */
	public static final int FORWARDRC=1;
	/** Overlap traversal retreats through both stored base arrays. */
	public static final int REVERSE=2;
	/** Traversal retreats through the first array and advances through the complemented second array. */
	public static final int REVERSERC=3;
	/** Diagnostic labels indexed by overlap type. */
	public static final String[] OVERLAP_TYPE_NAMES=new String[]{"FORWARD", "FORWARDRC", "REVERSE", "REVERSERC"};
	/** Abbreviated labels indexed by overlap type. */
	public static final String[] OVERLAP_TYPE_ABBREVIATIONS=new String[]{"F", "FRC", "R", "RRC"};
	
	static{//All others are 0
		baseToNumber['A']=baseToNumber['a']=0;
		baseToNumber['C']=baseToNumber['c']=1;
		baseToNumber['G']=baseToNumber['g']=2;
		baseToNumber['T']=baseToNumber['t']=3;
		baseToNumber['U']=baseToNumber['u']=3;
		
		baseToComplementNumber['A']=baseToComplementNumber['a']=3;
		baseToComplementNumber['C']=baseToComplementNumber['c']=2;
		baseToComplementNumber['G']=baseToComplementNumber['g']=1;
		baseToComplementNumber['T']=baseToComplementNumber['t']=0;
		baseToComplementNumber['U']=baseToComplementNumber['u']=0;
		
		for(int i=0; i<AminoAcid.baseToComplementExtended.length; i++){
			byte b=AminoAcid.baseToComplementExtended[i];
			baseToComplementExtended[i]=(b<0 ? (byte)i : b);
		}
	}
	
}
