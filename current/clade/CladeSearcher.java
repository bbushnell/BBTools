package clade;

import java.io.File;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.concurrent.FutureTask;
import java.util.concurrent.locks.ReadWriteLock;
import java.util.concurrent.locks.ReentrantReadWriteLock;

import bin.AdjustEntropy;
import bin.GeneTools;
import cardinality.DynamicDemiLog;
import dna.Data;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import idaligner.IDAligner;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import parse.LineParser1;
import prok.GeneCaller;
import shared.Colors;
import shared.KillSwitch;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.FastaReadInputStream;
import stream.Read;
import structures.ByteBuilder;
import tax.TaxTree;
import template.Accumulator;
import template.ThreadWaiter;
import tracker.ReadStats;

/**
 * Command-line tool for searching genomic sequences against a reference database.
 * Identifies the closest taxonomic match for query genomes using k-mer profiling.
 * Supports multithreaded processing for efficient searching of large databases.
 * 
 * @author Brian Bushnell
 * @date April 12, 2025
 */
public class CladeSearcher extends CladeObject implements Accumulator<CladeSearcher.ProcessThread> {
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Code entrance from the command line.
	 * @param args Command line arguments
	 */
	public static void main(String[] args){
		Timer t=new Timer();

		//Set command-line entrance defaults
		GeneCaller.useIDAligner=true;
		
		//Create an instance of this class
		CladeSearcher x=new CladeSearcher(args);
		
		//Run the object
		x.process(t);
		
		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}
	
	/**
	 * Default constructor.
	 * Ensures the entropy adjustment model is loaded.
	 */
	public CladeSearcher(){
		if(AdjustEntropy.kLoaded!=4 || AdjustEntropy.wLoaded!=150) {
			AdjustEntropy.load(4, 150);
		}
	}
	
	/**
	 * Constructor with command line arguments.
	 * Parses arguments, sets up parameters, and validates input/output paths.
	 * 
	 * @param args Command line arguments
	 */
	public CladeSearcher(String[] args){
		useTree=false;
		parallelLoadTree=true;
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

		//Set shared static variables prior to parsing
		Read.TO_UPPER_CASE=true;
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());
		
		{//Parse the arguments
			final Parser parser=parse(args);
			Parser.processQuality();
			
			overwrite=ReadStats.overwrite=parser.overwrite;
			append=ReadStats.append=parser.append;
			
			extin=parser.extin;
			maxReads=parser.maxReads;

			if(parser.setOut) {out=parser.out1;}
			extout=parser.extout;
		}

		if(ref.isEmpty() && !serverMode) {
			String s=defaultRef();
			if(s!=null) {ref.add(s);}
		}
		//Records to GENERATE, as distinct from records to display. The confidence vector's
		//alt-hit dimensions describe the strongest competitor and the most taxonomically
		//remote hit among the top CladeConfidence.TOP_EXAMINE candidates, so the pool must
		//be at least that deep or those dimensions land outside the trained distribution.
		//Both the spectra heap AND the sketch index are sized from it -- previously only the
		//spectra heap followed heapSize while sketch hits were capped separately at a
		//default of 5, so the two halves of the candidate pool could differ in depth.
		recordsToGenerate=CladeConfidence.v2Ready()
				? Math.max(CladeConfidence.TOP_EXAMINE, maxHitsToPrint)
				: Math.max(1, maxHitsToPrint);
		CladeIndex.heapSize=Math.max(CladeIndex.heapSize, recordsToGenerate);
		CladeIndex.maxSketchHits=Math.max(CladeIndex.maxSketchHits, recordsToGenerate);
		if(filterLevel>=0){
			CladeIndex.heapSize=Math.max(CladeIndex.heapSize, recordsToGenerate*3);
		}
		if(!colorExplicit){
			setColor=(format!=MACHINE);
		}
		validateParams();
		checkFileExistence(); //Ensure files can be read and written
		checkStatics(); //Adjust file-related static fields as needed for this program 
		
		//Create output FileFormat objects
		ffout=FileFormat.testOutput(out, FileFormat.TEXT, extout, true, overwrite, append, ordered);
	}
	
	/**
	 * Returns the default reference database path based on the execution environment.
	 * 
	 * @return Path to the default reference database, or null if unavailable
	 */
	public static String defaultRef() {
		//Always prefer the shipped resources/ copy first (Data.findPath checks resources/, the jar, and the
		///global/cfs resources hardlink); fall back to a known cluster path ONLY when resources/ lacks it.
		//The reverse order silently loaded a stale ~/clade copy over the current resources/ database.
		String local=Data.findPath("?refseqA48_with_ribo.spectra.gz", false);
		if(local!=null){return local;}
		if(Shared.DORI) {
			return ("/clusterfs/jgi/groups/gentech/homes/bbushnell/clade/refseqA48_with_ribo.spectra.gz");
		}else if(Shared.PERLMUTTER) {
			return ("/global/cfs/cdirs/bbtools/clade/refseqA48_with_ribo.spectra.gz");
		}
		return null;
	}

	/**
	 * Resolves the blacklist= value to a file path, or null if the blacklist is disabled.
	 * "auto" (or "t"/"true") -> ddl.DDLCompare.DEFAULT_BLACKLIST; "f"/"false"/"none"/null -> null (disabled);
	 * anything else is treated as a literal blacklist file path.
	 */
	private static String resolveBlacklist(String value){
		if(value==null || value.equalsIgnoreCase("f") || value.equalsIgnoreCase("false")
				|| value.equalsIgnoreCase("none")){
			return null;
		}
		if(value.equalsIgnoreCase("auto") || value.equalsIgnoreCase("t") || value.equalsIgnoreCase("true")){
			return Data.findPath(ddl.DDLCompare.DEFAULT_BLACKLIST, false);
		}
		return value;
	}
	
	/**
	 * Sets up the searcher by loading necessary components.
	 * Loads entropy model but NOT tree.
	 */
	void setup() {
		if(calcCladeEntropy && (AdjustEntropy.kLoaded!=4 || AdjustEntropy.wLoaded!=150)) {
			AdjustEntropy.load(4, 150);
		}
		DynamicDemiLog.setExponent(5);
		prok.ProkObject.call18S=true;
		if(Clade.callSSU) {
			GeneTools.loadPGM();
			GeneCaller.call23S=GeneCaller.call5S=GeneCaller.calltRNA=GeneCaller.callCDS=false;
		}
	}
	
	/**
	 * Loads and indexes reference clades from the specified files.
	 */
	void loadIndex() {
		if(serverMode) {return;}
		Timer t=(showLoading ? new Timer(outstream, false) : new Timer());
		index=CladeIndex.loadIndex(ref);
		if(showLoading){t.stop("Indexed "+index.size()+" spectra in ");}
	}
	
	void checkSketchFile() {
		if(!CladeIndex.USE_SKETCHES){return;}
		if(CladeIndex.sketchFile!=null){
			if(!new java.io.File(CladeIndex.sketchFile).exists()){
				outstream.println("WARNING: Sketch file not found: "+CladeIndex.sketchFile+"; disabling sketches.");
				CladeIndex.USE_SKETCHES=false;
				CladeIndex.USE_SKETCH_INDEX=false;
				Clade.MAKE_DDLS=false;
			}
			return;
		}
		String defaultPath=shared.Resources.find(CladeIndex.DEFAULT_SKETCH_FILES, false);
		if(defaultPath!=null){
			CladeIndex.sketchFile=defaultPath;
			return;
		}
		String resourceDir=Data.RESOURCES();
		java.io.File dir=new java.io.File(resourceDir);
		if(!dir.isDirectory()){
			CladeIndex.USE_SKETCHES=false; CladeIndex.USE_SKETCH_INDEX=false; Clade.MAKE_DDLS=false;
			return;
		}
		java.io.File[] files=dir.listFiles((d,name)->(name.endsWith(".ddl.gz") || name.endsWith(".ddl")
				|| (name.contains("_ddl") && name.endsWith(".tsv.gz"))));
		if(files==null || files.length==0){
			CladeIndex.USE_SKETCHES=false; CladeIndex.USE_SKETCH_INDEX=false; Clade.MAKE_DDLS=false;
		}
	}

	void loadSketches() {
		if(serverMode || !CladeIndex.USE_SKETCHES){return;}
		Timer t=(showLoading ? new Timer(outstream, false) : null);
		final ArrayList<ddl.DDLRecord> loaded=new ArrayList<>();
		if(CladeIndex.sketchFile!=null){
			if(structuredSources!=null){structuredSources.addSketch(CladeIndex.sketchFile);}
			if(showLoading){outstream.println("Loading sketch file "+CladeIndex.sketchFile);}
			loaded.addAll(ddl.DDLLoaderMT.loadFile(CladeIndex.sketchFile, Clade.DDL_K));
		}else{
			File dir=new File(Data.RESOURCES());
			File[] files=dir.listFiles((d,name)->(name.endsWith(".ddl.gz") || name.endsWith(".ddl")
					|| (name.contains("_ddl") && name.endsWith(".tsv.gz"))));
			if(files!=null){
				java.util.Arrays.sort(files, (a, b)->Long.compare(b.length(), a.length()));
				for(File f : files){
					if(structuredSources!=null){structuredSources.addSketch(f.getAbsolutePath());}
					if(showLoading){outstream.println("Loading sketch file "+f.getAbsolutePath());}
					loaded.addAll(ddl.DDLLoaderMT.loadFile(f.getAbsolutePath(), Clade.DDL_K));
				}
			}
		}
		sketchRecords=loaded;
		if(showLoading){t.stop("Loaded "+loaded.size()+" sketches in ");}
	}

	ArrayList<ddl.DDLRecord> sketchRecords;

	/**
	 * Loads query clades from input files.
	 * Can process individual contigs separately if perContig is true.
	 */
	void loadQueries(boolean finish) {
		if(index==null) {Clade.MAKE_FREQUENCIES=false;}
		Timer t=(showLoading ? new Timer(outstream, false) : new Timer());
		CladeLoaderAuto loader=new CladeLoaderAuto();
		queries=loader.loadFiles(in, perContig, minContig, maxReads, finish);
		readsLoaded+=loader.readsProcessed;
		basesLoaded+=loader.basesProcessed;
		if(showLoading){t.stopAndStart("Loaded "+queries.size()+" queries in ");}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------    Initialization Helpers    ----------------*/
	/*--------------------------------------------------------------*/
	
	/** 
	 * Parses command line arguments.
	 * Handles program-specific parameters and delegates standard flags to Parser.
	 * 
	 * @param args Command line arguments
	 * @return Parser with parsed standard flags
	 */
	private Parser parse(String[] args){
		
		//Create a parser object
		Parser parser=new Parser();
		
		//Set any necessary Parser defaults here
		//parser.foo=bar;
		
		//Parse each argument
		for(int i=0; i<args.length; i++){
			String arg=args[i];

			//Break arguments into their constituent parts, in the form of "a=b"
			String[] split=arg.split("=");
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(b!=null && b.equalsIgnoreCase("null")){b=null;}

			if(a.equals("multithreaded") || a.equalsIgnoreCase("maxCompareThreads") || 
					a.equals("comparethreads")){
				if(Tools.isNumeric(b)) {
					maxCompareThreads=Integer.parseInt(b);
					multithreaded=maxCompareThreads>1;
				}else {
					multithreaded=Parse.parseBoolean(b);
				}
			}else if(a.equalsIgnoreCase("sfload")){
				sfload=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("psetup") || a.equalsIgnoreCase("parallelsetup")){
				parallelSetup=Parse.parseBoolean(b);
			}else if(a.equals("hits") || a.equals("maxhits") || a.equals("cladehits") || a.equals("maxcladehits")){
				maxHitsToPrint=Integer.parseInt(b);
				recordsExplicit=true;//an explicit display count must survive a later macro flag (fast/slow/...)
			}else if(a.equals("records")){
				//DISPLAY ONLY. This used to also set maxSketchHits, which tied how many
				//candidates were GENERATED to how many the user wanted PRINTED -- so
				//records=1 quietly shrank the candidate pool that confidence is computed
				//from. Generation is set below, from heapSize.
				maxHitsToPrint=Integer.parseInt(b);
				recordsExplicit=true;//an explicit display count must survive a later macro flag (fast/slow/...)
			}else if(a.equals("printcomposite") || a.equals("composite")){
				Comparison.printComposite=Parse.parseBoolean(b);
			}else if(a.equals("useranking") || a.equals("ranking") || a.equals("rankingnet")){
				CladeRanking.enabled=Parse.parseBoolean(b); //wires the quickclade.sh useranking= flag (was documented but unparsed)
			}else if(a.equals("confidence") || a.equals("useconfidence") || a.equals("confidencenet") || a.equals("useconf")){
				CladeConfidence.enabled=Parse.parseBoolean(b); //confidence=f disables the confidence NN -> analytic sigmoid fallback
			}else if(a.equals("taxonomyrelease")){
				taxonomyRelease=b;
			}else if(a.equals("caprecords") || a.equals("maxrecords")){
				caprecords=Integer.parseInt(b);
			}else if(a.equals("percontig") || a.equals("persequence")){
				perContig=Parse.parseBoolean(b);
			}else if(a.equals("format")){
				assert(b!=null) : "'format' flag requires and option, like 'format=oneline'";
				if(Tools.isNumeric(b)) {
					format=Integer.parseInt(b);
				}else if(b.equals("machine") || b.equals("oneline")){
					format=MACHINE;
				}else if(b.equals("human")){
					format=HUMAN;
				}else if(b.equals("struct")){
					format=STRUCT;
				}else if(b.equals("json")){
					format=JSON;
				}else if(b.equals("tabular") || b.equals("tab") || b.equals("table")){
					format=TABULAR;
				}else {
					assert(false) : "Unknown format "+b;
				}
			}else if(a.equals("tabular") || a.equals("table")){
				if(Parse.parseBoolean(b)) {format=TABULAR;}
			}else if(a.equals("machine") || a.equals("machineout") || a.equals("oneline")){
				if(Parse.parseBoolean(b)) {format=MACHINE;}
			}else if(a.equals("qtid") || a.equals("printqtid")){
				printQTID=Parse.parseBoolean(b);
			}else if(a.equals("mincontig") || a.equals("minlen") || a.equals("minlength")){
				minContig=Integer.parseInt(b);
			}else if(a.equals("printmetrics")){
				printMetrics=Parse.parseBoolean(b);
			}else if(a.equals("usetree")){
				useTree=Parse.parseBoolean(b);
			}else if(a.equals("server") || a.equals("address")){
				//server=t/f toggles server mode. server=<url> or address=<url> also SETS the target and enables
				//server mode, so a client can hit a local/self-hosted CladeServer instead of the default JGI server.
				boolean isBool=(b==null || b.equalsIgnoreCase("t") || b.equalsIgnoreCase("f")
						|| b.equalsIgnoreCase("true") || b.equalsIgnoreCase("false"));
				if(a.equals("server") && isBool){
					serverMode=Parse.parseBoolean(b);
				}else if(b!=null){
					serverAddress=(b.startsWith("http://") || b.startsWith("https://")) ? b : "http://"+b;
					serverMode=true;
				}
			}else if(a.equals("frequencies")){
				Clade.MAKE_FREQUENCIES=Boolean.parseBoolean(b);
			}else if(a.equals("concise")){
				Clade.CONCISE=Parse.parseBoolean(b);
			}else if(a.equals("composition") || a.equals("summary")){
				if(b==null || b.equalsIgnoreCase("t") || b.equalsIgnoreCase("true")){compositionFile="stdout.txt";}
				else if(b.equalsIgnoreCase("f") || b.equalsIgnoreCase("false")){compositionFile=null;}
				else{compositionFile=b;}
			}else if(a.equals("topcount") || a.equals("top")){
				topCount=Integer.parseInt(b);
			}else if(a.equals("minfraction") || a.equals("minfrac")){
				minFraction=Float.parseFloat(b);
			}else if(a.equals("level") || a.equals("taxlevel")){
				filterLevel=TaxTree.stringToLevel(b.toLowerCase());
			}else if(a.equals("color") || a.equals("colors") || a.equals("usecolor")){
				setColor=Parse.parseBoolean(b);
				colorExplicit=true;
			}else if(a.equals("colorlevel")){
				colorLevel=TaxTree.stringToLevel(b.toLowerCase());
			}else if(a.equals("showrecords") || a.equals("showresults") || a.equals("showhits")){
				showRecords=Parse.parseBoolean(b);
			}else if(a.equals("showloading") || a.equals("showload")){
				showLoading=Parse.parseBoolean(b);
				CladeIndex.showLoading=showLoading;
			}else if(a.equals("perfile")){
				perContig=!Parse.parseBoolean(b);
			}else if(a.equals("fast") || a.equals("quick")){
				if(!recordsExplicit){maxHitsToPrint=1;}//display count: don't override an explicit records=/hits=
				CladeIndex.heapSize=1;
				Clade.callSSU=false;
				CladeIndex.USE_SKETCHES=false;
				CladeIndex.USE_SKETCH_INDEX=false;
				Clade.MAKE_DDLS=false;
			}else if(a.equals("medium") || a.equals("normal")){
				if(!recordsExplicit){maxHitsToPrint=5;}//display count: don't override an explicit records=/hits=
				CladeIndex.heapSize=20;
				Clade.callSSU=true;
				CladeIndex.USE_SKETCHES=true;
				CladeIndex.USE_SKETCH_INDEX=false;//explicit: default is now slow (index on), so medium must turn it off
				Clade.MAKE_DDLS=true;
			}else if(a.equals("slow") || a.equals("sensitive")){
				if(!recordsExplicit){maxHitsToPrint=10;}//display count: don't override an explicit records=/hits=
				CladeIndex.heapSize=50;
				Clade.callSSU=true;
				CladeIndex.USE_SKETCHES=true;
				CladeIndex.USE_SKETCH_INDEX=true;
				Clade.MAKE_DDLS=true;
			}else if(a.equals("ata") || a.equals("alltoall")){
				ata=(b==null || Parse.parseBoolean(b));
			}else if(a.equals("ref")){
				Tools.getFileOrFiles(b, ref, true, false, false, false);
			}else if(a.equals("in")){
				Tools.getFileOrFiles(b, in, true, false, false, false);
			}else if(a.equals("blacklist") || a.equals("bl")){
				//"auto" (the default) resolves to ddl.DDLCompare.DEFAULT_BLACKLIST; "f"/"false"/"none"/null disables;
				//anything else is a literal path.  Resolved in process() via resolveBlacklist().
				blacklistFile=(b==null ? "f" : b);
			}else if(CladeIndex.parse(arg, a, b)){
				//Do nothing
			}else if(b==null && new File(arg).isFile() && FileFormat.isSequence(arg)){
				in.add(arg);
			}else if(b==null && new File(arg).isDirectory()){
				Tools.getFileOrFiles(arg, in, true, true, true, false);
			}else if(a.equalsIgnoreCase("a48")){
				Clade.outputCoding=Parse.parseBoolean(b) ? Clade.A48 : Clade.DECIMAL;
			}else if(a.equalsIgnoreCase("a48o") || a.equalsIgnoreCase("offseta48")){
				Clade.outputCoding=Clade.OFFSET_A48;
			}else if(a.equalsIgnoreCase("deco") || a.equalsIgnoreCase("offsetdec")){
				Clade.outputCoding=Clade.OFFSET_DEC;
			}else if(a.equals("parse_flag_goes_here")){
				long fake_variable=Parse.parseKMG(b);
				//Set a variable here
			}else if(parser.parse(arg, a, b)){//Parse standard flags in the parser
				//do nothing
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
			}
		}
		
		return parser;
	}
	
	/** 
	 * Ensures input files can be read and output files can be written.
	 * Throws an exception if file access issues are detected.
	 */
	private void checkFileExistence(){
		//Ensure output files can be written
		if(!Tools.testOutputFiles(overwrite, append, false, out)){
			outstream.println((out==null)+", "+out);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output file "+out+"\n");
		}

		if(ata){
			if(ref.isEmpty() || !Tools.testInputFiles(false, true, ref)){
				throw new RuntimeException("\nata mode requires a readable ref=<sketch DB>.\n");
			}
			return;
		}

		//Ensure input files can be read
		if(!Tools.testInputFiles(false, true, in, ref)){
			throw new RuntimeException("\nCan't read some input files.\n");  
		}
		
		//Ensure that no file was specified multiple times
		if(!Tools.testForDuplicateFiles(true, in.get(0), (ref.isEmpty() ? null : ref.get(0)), out)){
			throw new RuntimeException("\nSome file names were specified multiple times.\n");
		}
	}
	
	/** 
	 * Adjusts file-related static fields as needed for this program.
	 * Optimizes file reading mode based on thread count.
	 */
	private static void checkStatics(){
		//Adjust the number of threads for input file reading
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
			ByteFile.FORCE_MODE_BF2=true;
		}
		
		assert(FastaReadInputStream.settingsOK());
	}
	
	/** 
	 * Ensures parameter ranges are within bounds and required parameters are set.
	 * 
	 * @return true if parameters are valid
	 */
	private boolean validateParams(){
//		assert(minfoo>0 && minfoo<=maxfoo) : minfoo+", "+maxfoo;
//		assert(false) : "TODO";
		return true;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** 
	 * Main processing method.
	 * Creates read streams, processes all data, and writes results.
	 * 
	 * @param t0 Timer for overall execution time tracking
	 */
	void process(Timer t0){
		Timer t=new Timer(outstream, false);
		
		//Reset counters
		readsProcessed=basesProcessed=0;
		readsLoaded=basesLoaded=0;
		setup();

		if(!DynamicDemiLog.blacklistExists()){
			String blPath=resolveBlacklist(blacklistFile);
			if(blPath!=null){DynamicDemiLog.loadBlacklist(blPath, Clade.DDL_K);}
		}

		final boolean requestSsuIndex=CladeIndex.USE_SSU_INDEX && Clade.callSSU;
		boolean sketchesWanted=CladeIndex.USE_SKETCHES;
		checkSketchFile();

		serverMode=(serverMode || ref==null || ref.isEmpty());
		if(serverMode){
			Clade.MAKE_DDLS=true;//Always build+send a query DDL sketch so the server can do sketch comparison.
			Clade.DDL_K=25;
			DynamicDemiLog.setExponent(5);
			//Server responses are always in slow-mode column layout (CladeServer pins USE_SKETCH_INDEX/USE_SKETCHES/
			//callSSU/MAKE_DDLS=true), so the client must build its header with the SAME columns. Otherwise the header
			//omits Sketch_LCA while the server's rows include it, leaving a trailing unlabeled column. The client does
			//no local sketch/index work in server mode (loadIndex/loadSketches early-return; appendResultMachine is the
			//server's job), so these flags only affect machineHeader here.
			Clade.callSSU=true;
			CladeIndex.USE_SKETCHES=true;
			CladeIndex.USE_SKETCH_INDEX=true;
			//Build the query sketch at the server's DDL resolution (or larger). The server cannot upsize an
			//undersized query sketch, so ask it its bucket count via the //BucketSize side channel and adopt
			//at least that many buckets; a larger explicit ddlbuckets= is kept (oversized folds down server-side).
			//On failure, keep the prior default (4096) rather than guessing.
			int serverBuckets=SendClade.queryBucketSize(serverAddress);
			if(serverBuckets>0){
				Clade.DDL_BUCKETS=Math.max(serverBuckets, Clade.DDL_BUCKETS);
				if(showLoading){outstream.println("Server DDL buckets="+serverBuckets+"; building query sketches at "+Clade.DDL_BUCKETS+" buckets.");}
			}else{
				outstream.println("Warning: could not read server bucket size (//BucketSize); using DDL_BUCKETS="+Clade.DDL_BUCKETS+".");
			}
		}else if(sketchesWanted && !CladeIndex.USE_SKETCHES){
			outstream.println("\nNo DDL sketch files found.  For improved accuracy, download one from");
			outstream.println("https://github.com/bbushnell/BBTools/releases/ and place in BBTools/resources/\n");
		}
		
		if(!serverMode && structuredFormat(format)){structuredSources=new QuickCladeReference(ref, taxonomyRelease);}
		if(!parallelSetup) {
			if(useTree) {CladeObject.loadTree(true);}
			loadIndex();
			loadSketches();
		}else {
			StartupJoin startup=new StartupJoin();
			final FutureTask<?> treeTask=useTree ?
					startup.start("QuickClade-taxonomy-loader", () -> CladeObject.loadTree(true)) : null;
			final FutureTask<?> referenceTask=startup.start("QuickClade-reference-loader", () -> {
				loadIndex();
				return null;
			});
			final FutureTask<?> sketchTask=startup.start("QuickClade-sketch-loader", () -> {
				loadSketches();
				return null;
			});
			startup.await(treeTask);
			startup.await(referenceTask);
			startup.await(sketchTask);
			startup.finish();
		}
		if(!serverMode && sketchRecords!=null && !sketchRecords.isEmpty()){
			//Local mode: adopt the loaded sketch DB's bucket count into Clade.DDL_BUCKETS so query
			//sketches match the DB/index without an explicit ddlbuckets= flag. Server mode negotiates
			//the server's bucket size separately (not handled here). Runs before loadQueries so query
			//DDLs are built at the right size.
			final int dbBuckets=sketchRecords.get(0).ddl.buckets;
			if(dbBuckets>0 && Clade.DDL_BUCKETS!=dbBuckets){
				if(showLoading){outstream.println("Adopting DDL_BUCKETS="+dbBuckets+" from sketch DB.");}
				Clade.DDL_BUCKETS=dbBuckets;
			}
		}
		if(!ata){loadQueries(serverMode);}
		if(index!=null){index.finishReferenceIndexes(sketchRecords, parallelSetup);}
		if(structuredSources!=null){structuredSources.finish(index);}
		if(ata){
			queries=(index==null ? new ArrayList<Clade>() : index.allClades());
			if(showLoading){outstream.println("ata: comparing "+queries.size()+" reference clades against the reference set.");}
		}
		
		ArrayList<Object> results;
		t.start();
		
		final int maxHits=CladeIndex.heapSize;
		if(structuredFormat(format)){
			final CladeContext options=new CladeContext();
			options.hits=maxHitsToPrint;
			options.caprecords=caprecords;
			options.banSelf=CladeIndex.banSelf;
			options.useSsuIndex=requestSsuIndex;
			for(Clade query : queries){query.finish();}
			final QuickCladeResult result=serverMode ? SendClade.sendStructured(queries, serverAddress, options) :
					QuickCladeSearch.classify(queries, index, options,
							multithreaded ? Math.min(maxCompareThreads, Shared.threads()) : 1);
			QuickCladeSearch.write(ffout, result, format==JSON);
			return;
		}
		if(serverMode) {
			String s=SendClade.sendClades(queries, serverAddress, format==MACHINE,
				maxHitsToPrint, true, CladeIndex.banSelf, CladeIndex.heapSize, false, caprecords, requestSsuIndex);
			if(format==MACHINE){
				String header=Comparison.machineHeader(printQTID)+"\n";
				s=(s!=null ? header+s : header);
			}
//			outstream.print(s);
			if(ffout!=null) {
				ReadWrite.writeStringInThread(s, out);
			}
			return;
//			results=SendClade.responseToComparisons(s); //TODO: Need to split into records.
		}else if(multithreaded) {
			results=spawnThreads(queries, index, maxHits, maxCompareThreads);
		}else {
			results=searchST(queries, index, maxHits);
		}
		
		if(printMetrics) {evaluate(results);}
		if(showLoading){
			outstream.println("Made "+index.comparisons+" fast and "+index.slowComparisons
				+" slow and "+index.sketchComparisons+" sketch comparisons.");
			t.stop("Searched "+queries.size()+" queries in ");
		}
		
		if(showRecords && ffout!=null) {
//			outstream.println();
			write(ffout, results);
		}

		if(compositionFile!=null){
			writeComposition(results);
		}

		//Report timing and results
		t0.stop();
		outstream.println();
		outstream.println(Tools.timeReadsBasesProcessed(t0, readsProcessed, basesProcessed, 8));
		outstream.println(Tools.things("Queries", queries.size(), 8));
		outstream.println(Tools.things("Bytes Out", bytesOut, 8));
		
		//Throw an exception of there was an error in a thread
		if(errorState){
			throw new RuntimeException(getClass().getName()+
					" terminated in an error state; the output may be corrupt.");
		}
	}
	
	/**
	 * Performs single-threaded search of queries against the index.
	 * 
	 * @param queries List of query Clades to search
	 * @param index The CladeIndex to search against
	 * @return List of Comparison results in the same order as queries
	 */
	public static ArrayList<Object> searchST(ArrayList<Clade> queries, CladeIndex index, int maxHits) {
		ArrayList<Object> results=new ArrayList<Object>();
		for(Clade query : queries) {
			query.finish();
			Object c=index.findBest(query, maxHits);
			results.add(c);
		}
		return results;
	}

	/**
	 * Classifies one query clade against the LOCAL reference database (the spectra file from
	 * defaultRef() plus any DDL sketch files found in resources/), for callers that want QuickClade
	 * classification in-process without a network round trip -- e.g. CallGenes's taxonomy=t local=t
	 * mode. Mirrors the CLI's own non-server setup exactly (loadIndex/loadSketches/finishSketches),
	 * but the loaded index+sketches are cached in a dedicated instance and reused across calls
	 * within one JVM, since re-loading multi-GB reference files per genome would be far too slow
	 * for a per-file classification loop.
	 * <p>
	 * Returns null (never throws) when no local reference is available -- callers should treat
	 * that as "local deps missing" and fall back to the server (SendClade), matching QuickClade's
	 * own resilience convention of never hard-failing when a database is absent.
	 * @param query A Clade with bases already added; finish() is called here if not already done
	 * @return The best local hit's lineage string, or null if no local database is available or no hit is found */
	public static synchronized String classifyLocal(Clade query){
		CladeSearcher cs=localSearcher(null, -1, false);
		if(cs==null || cs.index==null){return null;}
		query.finish();
		final Comparison best=firstLocalSearchHit(cs, query);
		return best==null || best.ref==null ? null : best.ref.lineage().toString();
	}

	/**
	 * Classifies finished MAG-QC queries in-process and emits the same machine envelope
	 * that SendClade returns, without routing through HTTP.
	 * @param queries Finished Clade queries to classify in order
	 * @param sketchFile Exact DDL sketch file to load; null keeps ordinary local discovery
	 * @param expectedBuckets Positive bucket count expected from the loaded sketch DB, or -1
	 * @return One #QueryN block per query, with zero or one machine row in each block
	 */
	public static synchronized String classifyLocalMachine(ArrayList<Clade> queries, String sketchFile, int expectedBuckets){
		return classifyLocalMachine(queries, sketchFile, expectedBuckets, false);
	}

	/**
	 * Classifies finished MAG-QC queries in-process, using exact legacy ranking or normal
	 * reranking, and emits the same one-hit machine envelope that SendClade returns.
	 * @param queries Finished Clade queries to classify in order
	 * @param sketchFile Exact DDL sketch file to load; null keeps ordinary local discovery
	 * @param expectedBuckets Positive bucket count expected from the loaded sketch DB, or -1
	 * @param normalSearch True to use the normal reranking path and emit NORMAL_SEARCH_ACK
	 * @return One #QueryN block per query, with zero or one machine row in each block
	 */
	public static synchronized String classifyLocalMachine(ArrayList<Clade> queries, String sketchFile, int expectedBuckets, boolean normalSearch){
		if(queries==null || queries.isEmpty()){throw new IllegalArgumentException("Local QuickClade requires queries");}
		CladeSearcher cs=localSearcher(sketchFile, expectedBuckets, true);
		if(cs==null || cs.index==null){throw new IllegalStateException("Local QuickClade index was not loaded");}
		queries=parseLocalMessage(SendClade.toMessage(queries, true, 1, false, false, 1, 1, normalSearch));
		ByteBuilder bb=new ByteBuilder(1024);
		if(normalSearch){bb.append(SendClade.NORMAL_SEARCH_ACK).nl();}
		for(int i=0; i<queries.size(); i++){
			Clade query=queries.get(i);
			if(query==null){throw new IllegalArgumentException("Null QuickClade query at "+i);}
			query.finish();
			bb.append("#Query").append(i+1).nl();
			final Comparison best=bestLocalDisplay(cs, query, normalSearch);
			if(best!=null && best.ref!=null){
				best.appendResultMachine(false, bb).nl();
			}
		}
		return bb.toString();
	}

	/** Runs either the exact legacy first-hit search or normal reranking with a widened private pool. */
	private static Comparison bestLocalDisplay(CladeSearcher cs, Clade query, boolean normalSearch){
		if(!normalSearch){
			final ArrayList<Comparison> results=cs.index.findBest(query, 1);
			alignAndSort(results);
			return results==null || results.isEmpty() ? null : results.get(0);
		}
		final int recordsToGenerate=CladeConfidence.TOP_EXAMINE;
		final IDAligner ssa=(Clade.callSSU ? idaligner.Factory.makeIDAligner() : null);
		final QueryResult qr=QueryResult.build(query, cs.index, 50, recordsToGenerate, 1, false,
			ssa, recordsToGenerate, false);
		final ArrayList<Comparison> results=qr==null ? null : qr.displayList;
		return results==null || results.isEmpty() ? null : results.get(0);
	}

	/** Runs the original direct local search path used by classifyLocal(Clade). */
	private static Comparison firstLocalSearchHit(CladeSearcher cs, Clade query){
		final ArrayList<Comparison> results=cs.index.findBest(query, 1);
		return results==null || results.isEmpty() ? null : results.get(0);
	}

	/** Applies the legacy server SSU alignment and sort before selecting the first display row. */
	private static void alignAndSort(ArrayList<Comparison> results){
		if(!Clade.callSSU || results==null || results.isEmpty()){return;}
		final IDAligner ssa=idaligner.Factory.makeIDAligner();
		for(Comparison comp : results){comp.align(ssa);}
		Collections.sort(results);
	}

	/** Parses the exact standard Clade message a local call would have posted to CladeServer. */
	private static ArrayList<Clade> parseLocalMessage(byte[] data){
		if(data==null || data.length<1){throw new IllegalArgumentException("Empty local QuickClade request");}
		final LineParser1 newlineParser=new LineParser1('\n');
		final LineParser1 tabParser=new LineParser1('\t');
		final ArrayList<Clade> list=new ArrayList<Clade>();
		final ArrayList<byte[]> current=new ArrayList<byte[]>(20);
		newlineParser.set(data);
		for(int term=1; term<newlineParser.terms(); term++){
			final byte[] line=newlineParser.parseByteArray(term);
			if(newlineParser.termStartsWith("#", term) && !current.isEmpty()){
				final Clade c=Clade.parseCladeFlex(current, tabParser);
				if(c!=null){c.finish(); list.add(c);}
				current.clear();
			}
			current.add(line);
		}
		if(current.size()>1){
			final Clade c=Clade.parseCladeFlex(current, tabParser);
			if(c!=null){c.finish(); list.add(c);}
		}
		if(list.isEmpty()){throw new IllegalArgumentException("No local QuickClade queries parsed");}
		return list;
	}

	/** Loads the local reference once per exact sketch choice and verifies explicit 32k pins. */
	/** Classifies finished queries using the same typed normal search as structured HTTP. */
	public static synchronized QuickCladeResult classifyLocalStructured(List<Clade> queries, String sketchFile,
			int expectedBuckets, CladeContext options){
		if(options==null){throw new IllegalArgumentException("Structured QuickClade options are required");}
		final CladeContext request=new CladeContext(options);
		final CladeSearcher searcher=localSearcher(sketchFile, expectedBuckets, true, true, request.taxonomyRelease);
		return QuickCladeSearch.classify(queries, searcher.index, request, 1);
	}

	private static CladeSearcher localSearcher(String sketchFile, int expectedBuckets, boolean require){
		return localSearcher(sketchFile, expectedBuckets, require, false, null);
	}

	private static CladeSearcher localSearcher(String sketchFile, int expectedBuckets, boolean require,
			boolean structured, String taxonomyRelease){
		final String ref=defaultRef();
		if(ref==null){
			if(require){throw new IllegalStateException("No local QuickClade reference is available");}
			return null;
		}
		final String sketchKey=sketchFile==null ? "" : new File(sketchFile).getAbsoluteFile().toString();
		if(cachedLocalSearcher!=null && sketchKey.equals(cachedLocalSketchFile) && expectedBuckets==cachedLocalBuckets &&
				(!structured || (cachedLocalSearcher.index.structuredReference!=null &&
				Objects.equals(taxonomyRelease, cachedLocalSearcher.index.structuredReference.taxonomyRelease)))){
			return cachedLocalSearcher;
		}
		CladeIndex.sketchFile=sketchFile;
		if(sketchFile!=null){
			CladeIndex.USE_SKETCHES=true;
			CladeIndex.USE_SKETCH_INDEX=true;
			Clade.MAKE_DDLS=true;
		}
		final CladeSearcher cs=new CladeSearcher();
		cs.serverMode=false;
		cs.ref.add(ref);
		if(structured){cs.structuredSources=new QuickCladeReference(cs.ref, taxonomyRelease);}
		cs.checkSketchFile();
		if(sketchFile!=null && !sketchFile.equals(CladeIndex.sketchFile)){
			throw new IllegalStateException("QuickClade loaded the wrong sketch file: expected "+
				sketchFile+" observed "+CladeIndex.sketchFile);
		}
		cs.loadIndex();
		cs.loadSketches();
		if(cs.index!=null){cs.index.finishReferenceIndexes(cs.sketchRecords, cs.parallelSetup);}
		if(cs.structuredSources!=null){cs.structuredSources.finish(cs.index);}
		if(expectedBuckets>0 && (cs.index==null || cs.index.refDDLBuckets()!=expectedBuckets)){
			final int observed=cs.index==null ? -1 : cs.index.refDDLBuckets();
			throw new IllegalStateException("QuickClade sketch bucket mismatch: expected "+
				expectedBuckets+" observed "+observed);
		}
		cachedLocalSearcher=cs;
		cachedLocalSketchFile=sketchKey;
		cachedLocalBuckets=expectedBuckets;
		return cachedLocalSearcher;
	}

	/** Lazily-initialized, cached across calls: classifyLocal's whole point is to pay the
	 * multi-GB reference-load cost once per JVM, not once per genome. */
	private static CladeSearcher cachedLocalSearcher;
	private static String cachedLocalSketchFile=null;
	private static int cachedLocalBuckets=-2;

	/**
	 * Evaluates search results and prints performance metrics.
	 * Calculates correctness statistics and taxonomic level accuracy.
	 * 
	 * @param results List of Comparison results to evaluate
	 */
	public void evaluate(ArrayList<Object> results) {
		int correct=0, wrong=0, nohit=0, other=0;
		int[] levels=new int[TaxTree.numTaxLevelNames];
		
		double[][] metrics=new double[7][TaxTree.numTaxLevelNames];
		String[] mNames= {"r34", "r45", "strand", "gc", "3mer", "4mer", "5mer"};
		double[] ratio34=metrics[0];
		double[] ratio45=metrics[1];
		double[] strandDif=metrics[2];
		double[] gcDif=metrics[3];
		double[] triDif=metrics[4];
		double[] tetDif=metrics[5];
		double[] pentDif=metrics[6];
		
		for(int i=0; i<queries.size(); i++) {
			Object o=results.get(i);
			final Comparison c;
			if(o==null || o.getClass()==Comparison.class) {c=(Comparison)o;}
			else {
				@SuppressWarnings("unchecked")
				ArrayList<Comparison> list=((ArrayList<Comparison>)o);
				c=(list.size()<1 ? null : list.get(0));
			}
			if(c==null || c.ref==null) {nohit++;}
			else if(c.correct()) {correct++;}
			else if(c.incorrect()) {wrong++;}
			else {other++;}
			int level=levels.length-1;
			
			if(useTree) {level=(c==null ? 0 : c.correctLevel());}
			levels[level]++;
			
			if(c!=null && c.ref!=null) {
				//NN-input note: k3dif/k4dif/k5dif/strdif/gcdif are the trained difference features, here READ-ONLY for
				//metric averaging (computed upstream in Comparison) -- no NN-input value is produced or altered here.
				//Div-by-zero guarded by Math.max(.,1e-6) on the ratios.
				ratio34[level]+=c.k3dif/Math.max(c.k4dif, 0.000001f);
				ratio45[level]+=c.k4dif/Math.max(c.k5dif, 0.000001f);
				strandDif[level]+=c.strdif;
				gcDif[level]+=c.gcdif;
				triDif[level]+=c.k3dif;
				tetDif[level]+=c.k4dif;
				pentDif[level]+=c.k5dif;
			}
		}
		outstream.println("Results:\n");
		outstream.println("Correct:  \t"+correct);
		outstream.println("Incorrect:\t"+wrong);
		outstream.println("No-Hit:   \t"+nohit);
		outstream.println("Other:    \t"+other);
		
		if(useTree) {
			outstream.println("\nBest Hit Accuracy:");
			long score=0, sum=0;
			for(int level=0; level<levels.length; level++) {
				int x=levels[level];
				if(x>0) {
					sum+=x;
					score+=x*(levels.length-level-1);
					outstream.println(Tools.padRight(TaxTree.levelToString(level)+":", 9)+"\t"+x);
				}
			}
			outstream.println("\n"+Tools.padRight("Score:", 9)+String.format("\t%.3f", score/(float)sum));
		}

		if(printMetrics) {
			outstream.println("\nMetrics:");
			outstream.print("Level");
			for(int level=0; level<levels.length; level++) {outstream.print("\t"+TaxTree.levelToStringShort(level));}
			outstream.print("\nCount");
			for(int level=0; level<levels.length; level++) {outstream.print("\t"+levels[level]);}
			outstream.println();
			for(int metric=0; metric<metrics.length; metric++) {
				outstream.print(mNames[metric]);
				for(int level=0; level<levels.length; level++) {
					int count=levels[level];
					if(count==0) {outstream.print('\t');}
					else {outstream.print(String.format("\t%.4f", metrics[metric][level]/count));}
				}
				outstream.println();
			}
		}
	}
	
	/**
	 * Writes comparison results to the specified output format.
	 * 
	 * @param ff Output file format
	 * @param comps Collection of comparison results to write
	 */
	void write(FileFormat ff, Collection<Object> comps) {
		if(ff==null) {return;}
		ByteStreamWriter bsw=ByteStreamWriter.makeBSW(ff);
		ByteBuilder bb=new ByteBuilder(1024);
		if(format==MACHINE) {bsw.println(Comparison.machineHeader(printQTID));}
		for(Object c : comps) {
			bb.clear();
			if(maxHitsToPrint>0) {
				appendResult(c, bb);
				bsw.print(bb);
			}
		}
		bsw.poison();
	}

	void writeComposition(Collection<Object> results){
		final String[] prefixes={"sk", "k", "p", "c", "o", "f", "g", "s"};
		final String[] levelNames={"Superkingdom", "Kingdom", "Phylum", "Class",
				"Order", "Family", "Genus", "Species"};
		final int[] prefixToLevel={
			TaxTree.DOMAIN, TaxTree.KINGDOM, TaxTree.PHYLUM, TaxTree.CLASS,
			TaxTree.ORDER, TaxTree.FAMILY, TaxTree.GENUS, TaxTree.SPECIES
		};

		@SuppressWarnings("unchecked")
		final HashMap<String, double[]>[] counts=new HashMap[prefixes.length];
		for(int i=0; i<counts.length; i++){counts[i]=new HashMap<String, double[]>();}

		long totalBases=0, totalSeqs=0;

		for(Object o : results){
			final Comparison c;
			if(o==null){c=null;}
			else if(o.getClass()==Comparison.class){c=(Comparison)o;}
			else{
				@SuppressWarnings("unchecked")
				ArrayList<Comparison> list=(ArrayList<Comparison>)o;
				c=(list.isEmpty() ? null : list.get(0));
			}
			if(c==null || c.query==null){continue;}

			totalBases+=c.query.bases;
			totalSeqs++;

			if(c.ref==null){continue;}
			CharSequence lineage=c.ref.lineage();
			if(lineage==null || "NA".contentEquals(lineage)){continue;}

			String[] parts=lineage.toString().split(";");
			for(String part : parts){
				int sep=part.indexOf("__");
				if(sep<0){continue;}
				String prefix=part.substring(0, sep);
				String name=part.substring(sep+2);
				int levelIdx=-1;
				for(int i=0; i<prefixes.length; i++){
					if(prefixes[i].equals(prefix)){levelIdx=i; break;}
				}
				if(levelIdx<0){continue;}
				double[] vals=counts[levelIdx].get(name);
				if(vals==null){vals=new double[3]; counts[levelIdx].put(name, vals);}
				vals[0]+=c.query.bases;
				vals[1]++;
				float conf=c.confidence(prefixToLevel[levelIdx]);
				if(conf>=0){vals[2]+=conf*c.query.bases;}
			}
		}

		ByteBuilder bb=new ByteBuilder(4096);
		for(int level=0; level<prefixes.length; level++){
			HashMap<String, double[]> map=counts[level];
			if(map.isEmpty()){continue;}

			ArrayList<Map.Entry<String, double[]>> entries=new ArrayList<>(map.entrySet());
			entries.sort((e1, e2)->Double.compare(e2.getValue()[0], e1.getValue()[0]));

			bb.append('#').append(levelNames[level]);
			bb.tab().append("Bases");
			bb.tab().append("Sequences");
			bb.tab().append("Base%");
			bb.tab().append("Seq%");
			bb.tab().append("AvgConf");
			bb.nl();

			boolean compColor=setColor && "stdout.txt".equals(compositionFile);
			int printed=0;
			for(Map.Entry<String, double[]> entry : entries){
				if(topCount>0 && printed>=topCount){break;}
				long bases=(long)entry.getValue()[0];
				long seqs=(long)entry.getValue()[1];
				float basePct=(totalBases>0 ? 100f*bases/totalBases : 0);
				float seqPct=(totalSeqs>0 ? 100f*seqs/totalSeqs : 0);
				if(minFraction>0 && basePct<minFraction*100 && seqPct<minFraction*100){continue;}
				if(compColor){
					//TODO: Possible bug [clade/CladeSearcher#001] LOW latent (DOCUMENTED, flag Brian) - Math.abs(hashCode())
					//%n is negative-index-prone: a String whose hashCode()==Integer.MIN_VALUE makes Math.abs() return
					//MIN_VALUE (still negative) -> negative %n -> ArrayIndexOutOfBounds. Essentially-never for a real taxon
					//name (LOW) and purely COSMETIC (terminal color). Same pattern at appendResult (2 more sites, tagged
					//#001). NOT fixed unilaterally: the idiomatic fix (hashCode()&Integer.MAX_VALUE)%n CHANGES the color
					//chosen for every negative-hash string (a visible output change, possibly a regression baseline) ->
					//flag Brian rather than alter output here.
					int cidx=Math.abs(entry.getKey().hashCode())%QC_COLORS.length;
					bb.append(QC_COLORS[cidx]);
				}
				bb.append(entry.getKey());
				bb.tab().append(bases);
				bb.tab().append(seqs);
				bb.tab().append(basePct, 2);
				bb.tab().append(seqPct, 2);
				double confSum=entry.getValue()[2];
				bb.tab().append((float)(bases>0 ? 100.0*confSum/bases : 0), 1);
				if(compColor){bb.append(Colors.RESET);}
				bb.nl();
				printed++;
			}
			bb.nl();
		}

		FileFormat ffcomp=FileFormat.testOutput(compositionFile, FileFormat.TEXT,
				null, true, overwrite, append, false);
		ByteStreamWriter bsw=ByteStreamWriter.makeBSW(ffcomp);
		bsw.print(bb);
		bsw.poison();
	}

	/**
	 * Appends comparison results to a ByteBuilder, handling both single and multiple results.
	 * @param o Comparison or Collection of Comparisons to append
	 * @param bb ByteBuilder to append to
	 * @return The ByteBuilder with appended results
	 */
	ByteBuilder appendResult(Object o, ByteBuilder bb) {
		if(o==null) {return bb;}//findBest returns null for a query with no hit; emit nothing (matches appendResultMachine's c==null path and evaluate()'s no-hit handling).
		if(o.getClass()==Comparison.class) {
			Comparison c=(Comparison)o;
			if(setColor && c.ref!=null){
				String name=nameAtLevel(c.ref.lineage(), colorLevel);
				//[clade/CladeSearcher#001] same Math.abs(hashCode())%n latent AIOOBE (cosmetic; documented at writeComposition).
			bb.append(QC_COLORS[name==null ? 0 : Math.abs(name.hashCode())%QC_COLORS.length]);
			}
			appendResult(c, bb, 0);
			if(setColor){bb.append(Colors.RESET);}
			return bb;
		}
		@SuppressWarnings("unchecked")
		Collection<Comparison> coll=(Collection<Comparison>)o;
		HashSet<String> seen=(filterLevel>=0 ? new HashSet<String>() : null);
		int i=0;
		int prevColorIdx=-1;
		String prevColorName=null;
		for(Comparison c : coll) {
			if(i>=caprecords){break;}
			//Display cap, total. This used to skip only NON-sketch hits past the cap, so a
			//run could print anywhere from records to 2*records rows depending on how many
			//spectra and sketch hits happened to overlap.
			if(i>=maxHitsToPrint){break;}
			if(seen!=null && c.ref!=null){
				String name=nameAtLevel(c.ref.lineage(), filterLevel);
				if(name!=null && !seen.add(name)){continue;}
			}
			if(setColor && c.ref!=null){
				String name=nameAtLevel(c.ref.lineage(), colorLevel);
				//[clade/CladeSearcher#001] same Math.abs(hashCode())%n latent AIOOBE (cosmetic; documented at writeComposition).
				int cidx=(name==null ? 0 : Math.abs(name.hashCode())%QC_COLORS.length);
				bb.append(QC_COLORS[cidx]);
				if(prevColorIdx>=0 && cidx==prevColorIdx &&
						(name==null ? prevColorName!=null : !name.equals(prevColorName))){
					bb.append(Colors.UNDERLINE);
				}
				prevColorIdx=cidx;
				prevColorName=name;
			}
			appendResult(c, bb, i);
			if(setColor){bb.append(Colors.RESET);}
			i++;
		}
		return bb;
	}
	
	/**
	 * Appends a comparison result to a ByteBuilder in the configured format.
	 * 
	 * @param c Comparison result to append
	 * @param bb ByteBuilder to append to
	 * @return The ByteBuilder with appended result
	 */
	ByteBuilder appendResult(Comparison c, ByteBuilder bb, int hitNum) {
		if(format==MACHINE) {
			return appendResultMachine(c, bb);
		}else if(format==TABULAR) {
			return appendResultTabular(c, bb, hitNum);
		}else {return appendResultHuman(c, bb, hitNum);}
	}
	
	/**
	 * Appends a comparison result in human-readable format.
	 * 
	 * @param c Comparison result to append
	 * @param bb ByteBuilder to append to
	 * @return The ByteBuilder with appended result
	 */
	ByteBuilder appendResultHuman(Comparison c, ByteBuilder bb, int hitNum) {
		if(bb==null) {bb=new ByteBuilder();}
		c.appendResultHuman(bb, hitNum);
		bb.nl().nl();
		bytesOut+=bb.length;
		linesOut++;
		return bb;
	}
	
	/**
	 * Appends a comparison result in machine-readable format.
	 * 
	 * @param c Comparison result to append
	 * @param bb ByteBuilder to append to
	 * @return The ByteBuilder with appended result
	 */
	ByteBuilder appendResultTabular(Comparison c, ByteBuilder bb, int hitNum) {
		if(bb==null) {bb=new ByteBuilder();}
		c.appendResultTabular(bb, hitNum);
		bytesOut+=bb.length;
		linesOut++;
		return bb;
	}

	ByteBuilder appendResultMachine(Comparison c, ByteBuilder bb) {
		if(bb==null) {bb=new ByteBuilder();}
		if(c==null || c.ref==null) {return bb;}//TODO:  Best to print "no hits"
		c.appendResultMachine(printQTID, bb);
		bb.nl();
		bytesOut+=bb.length;
		linesOut++;
		return bb;
	}
	
	private static final String[] LEVEL_TO_PREFIX={
		null, null, "s", "g", "f", "o", "c", "p", "k", "sk", "sk", null
	};

	private static final String[] QC_COLORS={
		Colors.BRIGHT_RED, Colors.BRIGHT_GREEN, Colors.BRIGHT_YELLOW,
		Colors.BRIGHT_PURPLE, Colors.BRIGHT_CYAN,
		Colors.RED, Colors.GREEN, Colors.YELLOW, Colors.PURPLE, Colors.CYAN
	};

	static String nameAtLevel(CharSequence lineage, int level){
		if(lineage==null || level<2 || level>=LEVEL_TO_PREFIX.length){return null;}
		String prefix=LEVEL_TO_PREFIX[level];
		if(prefix==null){return null;}
		String target=prefix+"__";
		String[] parts=lineage.toString().split(";");
		for(String part : parts){
			if(part.startsWith(target)){return part.substring(target.length());}
		}
		return null;
	}

	/*--------------------------------------------------------------*/
	/*----------------       Thread Management      ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Spawns multiple threads to process queries in parallel.
	 * 
	 * @param queries List of query Clades to process
	 * @param index The CladeIndex to search against
	 * @param maxHits Return up to this many results per query
	 * @param maxThreads Use up to this many threads
	 * @return List of Comparison results in the same order as queries
	 */
	private ArrayList<Object> spawnThreads(final ArrayList<Clade> queries, CladeIndex index, 
		int maxHits, int maxThreads){
		
		//Do anything necessary prior to processing
		ArrayList<Object> results=new ArrayList<Object>(queries.size());
		
		//Determine how many threads may be used
		final int threads=Tools.mid(1, Shared.threads(), Tools.min(maxThreads, queries.size()/16));
		
		//Fill a list with ProcessThreads
		ArrayList<ProcessThread> alpt=new ArrayList<ProcessThread>(threads);
		for(int i=0; i<threads; i++){
			alpt.add(new ProcessThread(queries, index, maxHits, showRecords, recordsToGenerate,
					maxHitsToPrint, i, threads));
		}
		
		//Start the threads and wait for them to finish
		boolean success=ThreadWaiter.startAndWait(alpt, this);
		errorState|=!success;
		
		//Do anything necessary after processing
		//Order-preserving strided reassembly: thread tnum processed queries[tnum], queries[tnum+threads], ... (run():
		//i=tid; i+=threads) into pt.results in that order, so pt.results[i] maps back to results[tnum + i*threads].
		//The pre-fill with nulls guarantees every slot exists before set(); a query whose worker errored stays null
		//(mirrors searchST returning null on no-hit). Same disjoint-stride pattern as CladeLoaderMF -- deterministic
		//output order regardless of completion order, no per-result lock needed (each thread owns distinct slots).
		while(results.size()<queries.size()) {results.add(null);}
		for(int tnum=0; tnum<threads; tnum++) {
			ProcessThread pt=alpt.get(tnum);
			synchronized(pt) {
				for(int i=0, j=tnum; i<pt.results.size(); i++, j+=threads) {
					Object o=pt.results.get(i);
					results.set(j, o);
				}
			}
		}
		return results;
	}
	
	/**
	 * Accumulates statistics from a finished ProcessThread.
	 * Implementation of Accumulator interface.
	 * 
	 * @param pt ProcessThread to accumulate statistics from
	 */
	@Override
	public final void accumulate(ProcessThread pt){
		synchronized(pt) {
			readsProcessed+=pt.readsProcessedT;
			basesProcessed+=pt.basesProcessedT;
			index.comparisons+=pt.index.comparisons;
			index.slowComparisons+=pt.index.slowComparisons;
			index.sketchComparisons+=pt.index.sketchComparisons;
			errorState|=(!pt.success);
		}
	}
	
	/**
	 * Returns whether all processing was successful.
	 * Implementation of Accumulator interface.
	 * 
	 * @return true if no errors occurred during processing
	 */
	@Override
	public final boolean success(){return !errorState;}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Worker thread for parallel clade search processing.
	 * Each thread processes a subset of queries assigned by thread ID.
	 */
	static class ProcessThread extends Thread {
		
		/**
		 * Constructs a new ProcessThread.
		 * 
		 * @param queries_ List of query Clades to process
		 * @param index_ The CladeIndex to search against
		 * @param tid_ Thread ID
		 * @param threads_ Total number of threads
		 */
		ProcessThread(ArrayList<Clade> queries_, CladeIndex index_,
			final int maxHits_, final boolean showRecords_, final int recordsToGenerate_,
			final int recordsToDisplay_,
			final int tid_, final int threads_){
			queries=queries_;
			//CLEVER [verified in-file]: each worker gets its OWN index via clone() so search is lock-free -- the clone
			//shares the immutable reference spectra but carries per-thread mutable search scratch AND per-thread
			//comparison counters (comparisons/slowComparisons/sketchComparisons), which accumulate() later sums back
			//into the shared index. (This is exactly why CladeIndex.clone must RESET those counters -- see CladeIndex#001.)
			index=index_.clone(); // Clone to avoid synchronization issues
			maxHits=maxHits_;
			showRecords=showRecords_;
			recordsToGenerate=recordsToGenerate_;
			recordsToDisplay=recordsToDisplay_;
			tid=tid_;
			threads=threads_;
		}
		
		/**
		 * Main thread execution method.
		 * Processes queries assigned to this thread and stores results.
		 */
		@Override
		public synchronized void run(){
			IDAligner ssa=(Clade.callSSU ? idaligner.Factory.makeIDAligner() : null);
			for(int i=tid; i<queries.size(); i+=threads) {
				Clade clade=queries.get(i);
				clade.finish();
				readsProcessedT+=clade.contigs;
				basesProcessedT+=clade.bases;
				QueryResult qr=QueryResult.build(clade, index, maxHits,
					recordsToGenerate, recordsToDisplay, showRecords, ssa);
				results.add(qr.displayList);
			}
			success=true;
		}
		
		/** Number of reads processed by this thread */
		protected long readsProcessedT=0;
		/** Number of bases processed by this thread */
		protected long basesProcessedT=0;
		
		/** True only if this thread has completed successfully */
		boolean success=false;
		/** Thread-local copy of the clade index */
		final CladeIndex index;
		
		/** Shared data source */
		private final ArrayList<Clade> queries;
		/** Clade storage */
		private final ArrayList<Object> results=new ArrayList<Object>();
		/** Maximum number of hits to return per query */
		private final int maxHits;
		private final boolean showRecords;
		/** How many candidates to GENERATE per query; display trimming happens later. */
		private final int recordsToGenerate;
		/** How many rows will actually be printed; only these get confidence computed. */
		private final int recordsToDisplay;
		/** Thread ID */
		final int tid;
		/** Total number of threads in the pool */
		final int threads;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Primary input file path */
	private ArrayList<String> in=new ArrayList<String>();

	/** Primary output file path */
	private String out="stdout.txt";
	
	/** Reference database paths */
	private ArrayList<String> ref=new ArrayList<String>();
	/** Loaded query clades */
	private ArrayList<Clade> queries;
	
	/** Whether to operate in server mode */
	private boolean serverMode=false;
	/** All-to-all: compare the reference set against itself */
	private boolean ata=false;
	/** Server URL for server mode; defaults to the public JGI QuickClade server. Override with server=/address=<url>. */
	private String serverAddress=SendClade.defaultAddress;
	
	/** Override input file extension */
	private String extin=null;
	/** Override output file extension */
	private String extout=null;
	
	/** The clade index for reference searching */
	public CladeIndex index;
	
	/** Whether to print detailed comparison metrics */
	boolean printMetrics=false;
	/** Whether to use multiple threads for searching */
	boolean multithreaded=true;
	boolean parallelSetup=true;
	boolean sfload=true;
	boolean showLoading=true;
	/** Whether to process each contig separately */
	boolean perContig=false;
	/** Minimum contig length to process */
	int minContig=0;
	/** Maximum number of threads to use for comparison */
	int maxCompareThreads=9999;
	
	/** Whether to print query taxon IDs in output */
	boolean printQTID=false;
	/** Output format (HUMAN or MACHINE) */
	int format=1;
	/** Format constants */
	public static final int HUMAN=1, MACHINE=2, TABULAR=3, STRUCT=4, JSON=5;
	static boolean structuredFormat(int value){return value==STRUCT || value==JSON;}
	private QuickCladeReference structuredSources;
	private String taxonomyRelease;

	private String compositionFile=null;
	private int topCount=10;
	private float minFraction=0;
	private boolean showRecords=true;
	private int filterLevel=-1;
	private boolean setColor=false;
	private boolean colorExplicit=false;
	private int colorLevel=TaxTree.FAMILY;

	/** Blacklist for query DDL sketching: "auto" (default, resolves to ddl.DDLCompare.DEFAULT_BLACKLIST), a file
	 * path to use, or "f"/"none" to disable.  Resolved by resolveBlacklist() in process(). */
	private String blacklistFile="auto";

	/*--------------------------------------------------------------*/

	/** Number of reads loaded */
	protected long readsLoaded=0;
	/** Number of bases loaded */
	protected long basesLoaded=0;

	/** Number of reads processed */
	protected long readsProcessed=0;
	/** Number of bases processed */
	protected long basesProcessed=0;

	/** Number of lines out */
	protected long linesOut=0;
	/** Number of bytes out */
	protected long bytesOut=0;

	/** Quit after processing this many input reads; -1 means no limit */
	private long maxReads=-1;
	
	/** Maximum number of hits to print per query */
	private int maxHitsToPrint=10;//default 'slow' mode (was 5 for 'medium')
	/** True once records=/hits= was set explicitly, so a later macro flag (fast/slow/...) won't clobber it. */
	private boolean recordsExplicit=false;
	/** Candidates generated per query (>=CladeConfidence.TOP_EXAMINE when V2 confidence is active). */
	private int recordsToGenerate=5;

	/** Hard cap on total results per query after sorting */
	private int caprecords=Integer.MAX_VALUE;
	
	/** Whether to delete temporary files on completion */
	private boolean deleteOnFinish=true;
	
	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Primary output file */
	private FileFormat ffout;
	
	@Override
	public final ReadWriteLock rwlock() {return rwlock;}
	/** Read-write lock for thread synchronization */
	private final ReadWriteLock rwlock=new ReentrantReadWriteLock();
	
	/*--------------------------------------------------------------*/
	/*----------------        Static Fields         ----------------*/
	/*--------------------------------------------------------------*/

	//useTree is inherited from CladeObject; CladeSearcher defaults it to false below
	
	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Print status messages to this output stream */
	private PrintStream outstream=System.err;
	/** Print verbose messages */
	public static boolean verbose=false;
	/** True if an error was encountered */
	public static boolean errorState=false;
	/** Overwrite existing output files */
	private boolean overwrite=true;
	/** Append to existing output files */
	private boolean append=false;
	/** Reads are output in input order */
	private boolean ordered=false;
	
}
