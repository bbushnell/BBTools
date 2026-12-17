package bin;

import java.io.File;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.concurrent.locks.ReadWriteLock;
import java.util.concurrent.locks.ReentrantReadWriteLock;

import fileIO.ByteFile;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import map.IntLongHashMap;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.KillSwitch;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.ConcurrentReadInputStream;
import stream.ConcurrentReadOutputStream;
import stream.FastaReadInputStream;
import stream.Read;
import stream.SamLine;
import stream.SamReadInputStream;
import stream.Streamer;
import stream.StreamerFactory;
import structures.ByteBuilder;
import structures.FloatList;
import structures.IntList;
import structures.ListNum;
import tax.TaxTree;
import template.Accumulator;
import template.ThreadWaiter;
import tracker.ReadStats;
import var2.SamFilter;

/**
 * Renames contigs based on a sam file.
 * Appends coverage (cov_#).
 * Also appends taxid (taxid_#) if reads have taxids,
 * and the contig does not already have a taxid.
 * 
 * @author Brian Bushnell
 * @date September 6, 2019
 *
 */
public class ContigRenamer implements Accumulator<ContigRenamer.ProcessThread> {
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Code entrance from the command line.
	 * @param args Command line arguments
	 */
	public static void main(String[] args){
		//Start a timer immediately upon code entrance.
		Timer t=new Timer();
		
		//Create an instance of this class
		ContigRenamer x=new ContigRenamer(args);
		
		//Run the object and close the print stream if it was redirected.
		try{x.process(t);}finally{Shared.closeStream(x.outstream);}
	}
	
	/**
	 * Constructor.
	 * @param args Command line arguments
	 */
	public ContigRenamer(String[] args){
		
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		
		try{
			//Set shared static variables prior to parsing
			ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
			ReadWrite.setZipThreads(Shared.threads());

			samFilter.includeUnmapped=false;
			samFilter.includeSupplementary=false;
			samFilter.includeDuplicate=false;
			samFilter.includeNonPrimary=false;
			samFilter.includeQfail=false;
//		samFilter.minMapq=4;

			{//Parse the arguments
				final Parser parser=parse(args);

				Parser.processQuality();

				maxReads=parser.maxReads;
				overwrite=ReadStats.overwrite=parser.overwrite;
				append=ReadStats.append=parser.append;

				extin=parser.extin;

				out=parser.out1;
				extout=parser.extout;
			}

			{
				samFilter.setSamtoolsFilter();

				streamerThreads=Tools.max(1, Tools.min(streamerThreads, Shared.threads()));
				assert(streamerThreads>0) : streamerThreads;
			}

			fixExtensions(); //Add or remove .gz or .bz2 as needed
			ffout=FileFormat.testOutput(out, FileFormat.FASTA, extout, true, overwrite, append, ordered);
			checkFileExistence(); //Ensure files can be read and written
			checkStatics(); //Adjust file-related static fields as needed for this program

			//Create input FileFormat objects
			ffref=FileFormat.testInput(ref, FileFormat.FASTA, null, true, true);
		}catch(RuntimeException | Error e){
			Shared.closeStream(outstream);
			throw e;
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------    Initialization Helpers    ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Parse arguments from the command line */
	private Parser parse(String[] args){
		
		//Create a parser object
		Parser parser=new Parser();
		
		//Set any necessary Parser defaults here
		//parser.foo=bar;
		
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
			}else if(a.equals("ref") || a.equals("contigs") || a.equals("in")){
				ref=b;
			}else if(a.equals("ordered")){
				ordered=Parse.parseBoolean(b);
			}else if(a.equals("delimiter")){
				delimiter=Parse.parseSymbol(b);
			}else if(a.equals("wipe")){
				wipe=Parse.parseBoolean(b);
			}else if(a.equals("depth") || a.equals("cov") || a.equals("adddepth")){
				addDepth=Parse.parseBoolean(b);
			}else if(a.equals("tid") || a.equalsIgnoreCase("taxid")){
				addTid=Parse.parseBoolean(b);
			}else if(a.equals("cami")){
				cami=b;
			}else if(a.equals("clearfilters")){
				if(Parse.parseBoolean(b)){
					samFilter.clear();
				}
			}else if(a.equals("parse_flag_goes_here")){
				long fake_variable=Parse.parseKMG(b);
				//Set a variable here
			}else if(a.equals("sam") || a.equals("insam") || a.equals("samin")){
				Tools.getFileOrFiles(b, in, false, false, true, false);
			}else if(samFilter.parse(arg, a, b)){
				//do nothing
			}else if(new File(arg).isFile()){
				in.add(arg);
			}else if(parser.parse(arg, a, b)){//Parse standard flags in the parser
				//do nothing
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
			}
		}
		
		return parser;
	}
	
	/** Add or remove .gz or .bz2 as needed */
	private void fixExtensions(){
		in=Tools.fixExtension(in);
		ref=Tools.fixExtension(ref);
	}
	
	/** Ensure files can be read and written */
	private void checkFileExistence(){

		//Ensure there is an input file
		if(in.isEmpty() && cami==null){
			throw new IllegalArgumentException("Supply a SAM/BAM mapping file (sam=) or a CAMI key (cami=).");
		}

		//Ensure there is an input file
		if(ref==null){throw new RuntimeException("Error - a reference file is required.");}
		
		//Ensure output files can be written
		if(!Tools.testOutputFiles(overwrite, append, false, out)){
			outstream.println((out==null)+", "+out);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output file "+out+"\n");
		}
		
		ArrayList<String> x=new ArrayList<String>();
		x.addAll(in);
		if(in.isEmpty()){x.add(cami);}
		x.add(ref);
		
		//Ensure input files can be read
		if(!Tools.testInputFiles(false, true, x)){
			throw new RuntimeException("\nCan't read some input files.\n");  
		}
		
		if(ffout!=null && !(ffout.stdio() && !ffout.samOrBam())){
			RenamerPaths paths=new RenamerPaths("ContigRenamer", overwrite || append);
			for(String input : x){paths.addInput(input);}
			paths.checkOutput(ffout.name(), ffout.bam());
		}
		x.add(out);
		
		//Ensure that no file was specified multiple times
		if(!Tools.testForDuplicateFiles(true, x.toArray(new String[0]))){
			throw new RuntimeException("\nSome file names were specified multiple times.\n");
		}
	}
	
	/** Adjust file-related static fields as needed for this program */
	private static void checkStatics(){
		//Adjust the number of threads for input file reading
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
			ByteFile.FORCE_MODE_BF2=true;
		}
		
		assert(FastaReadInputStream.settingsOK());
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Create read streams and process all data */
	void process(Timer t){
		
		//Turn off read validation in the input threads to increase speed
		final boolean vic=Read.VALIDATE_IN_CONSTRUCTOR;
		Read.VALIDATE_IN_CONSTRUCTOR=Shared.threads()<4;
		
		try{
			//Reset counters
			readsProcessed=readsOut=0;
			basesProcessed=basesOut=0;

			if(in.size()>0) {
				processSam();
			}else {
				processCami();
			}
			processReference();

			if(verbose){outstream.println("Finished; closing streams.");}

			//Write anything that was accumulated by ReadStats
			errorState|=ReadStats.writeAll();
		}finally{
			Read.VALIDATE_IN_CONSTRUCTOR=vic;
		}
		
		//Report timing and results
		t.stop();
		outstream.println(Tools.timeReadsBasesProcessed(t, readsProcessed, basesProcessed, 8));
		outstream.println(Tools.readsBasesOut(readsProcessed, basesProcessed, readsOut, basesOut, 8, false));
		
		//Throw an exception of there was an error in a thread
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}
	
	/**
	 * Processes SAM/BAM alignment files to extract coverage and taxonomic information
	 */
	private void processSam() {

		for(int i=0; i<in.size(); i++) {
			FileFormat ffin=FileFormat.testInput(in.get(i), FileFormat.SAM, extin, true, true);

			//Create a read input stream
			Streamer ss=makeStreamer(ffin);

			try{
				ListNum<SamLine> first=ss.nextLines();
				ArrayList<byte[]> header=SamReadInputStream.getSharedHeader(false);
				if(i==0){readDictionary(header, i);}
				if(first!=null){spawnThreads(ss, first);}
				if(i>0){readDictionary(header, i);}
			}finally{ss.close();}
			if(ss.errorState()){throw new IllegalStateException("Error reading mapping file "+ss.fname());}
			
			for(Scaf scaf : scafMap.values()) {
				scaf.process();
				scaf.map.clear();
			}
		}
	}
	
	/**
	 * Processes CAMI format taxonomic profile files to extract contig annotations
	 */
	private void processCami() {
		LineParser1 lp=new LineParser1('\t');
		scafMap=new HashMap<String, Scaf>();
		addDepth=false;
		ByteFile bf=ByteFile.makeByteFile(cami, true);
		boolean readError;
		try{
			long row=0;
			for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
				row++;
				if(line.length==0 || line[0]=='@'){continue;}
				lp.set(line);
				if(lp.terms()<3){
					if(line[0]=='#'){continue;}
					throw new IllegalArgumentException("Expected SEQUENCEID, BINID and TAXID in "+cami+" at row "+row);
				}
				final int taxID;
				if(line[0]=='#'){
					// A scaffold name may itself start with '#'. Keep a complete data row.
					try{taxID=Integer.parseInt(lp.parseString(2));}catch(NumberFormatException e){continue;}
				}else{taxID=lp.parseInt(2);}
				String name=lp.parseString(0);
				Scaf scaf=new Scaf(name, 1);
				Scaf old=scafMap.putIfAbsent(name, scaf);
				assert(old==null) : "Name conflict for scaffold "+name;
				scaf.tidList.add(taxID);
				scaf.covList.add(1);
			}
		}finally{readError=bf.close();}
		if(readError){throw new RuntimeException("Error reading CAMI key file "+cami);}
	}
	
	/** Creates input stream for reading reference contigs.
	 * @return Configured input stream for reference file */
	private ConcurrentReadInputStream makeRefCris(){
		ConcurrentReadInputStream cris=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ffref, null);
		cris.start(); //Start the stream
		if(verbose){outstream.println("Started cris");}
		boolean paired=cris.paired();
		assert(!paired) : "References should not be paired.";
		return cris;
	}
	
	private Streamer makeStreamer(FileFormat ff){
		if(ff==null){return null;}
		Streamer ss=StreamerFactory.makeSamOrBamStreamer(ff, streamerThreads, true, false, maxReads, false);
		ss.start(); //Start the stream
		if(verbose){outstream.println("Started Streamer");}
		return ss;
	}
	
	/**
	 * Builds the scaffold map from the first dictionary, which supplies coverage denominators.
	 * With assertions enabled, later dictionaries must have the same reference names
	 * and lengths. Dictionary order is irrelevant.
	 * Reads tab-separated {@code @SQ} records with a reference name and length,
	 * for example {@code @SQ SN:foo LN:999}.
	 */
	private void readDictionary(ArrayList<byte[]> header, int sample){
		LineParser1 lp=new LineParser1('\t');
		if(header==null){throw new IllegalArgumentException("Missing SAM/BAM reference dictionary in "+in.get(sample)+".");}
		if(sample==0){scafMap=new HashMap<String, Scaf>(header.size()+1);}
		HashSet<String> seen=new HashSet<String>(header.size()+1);
		for(byte[] line : header){
			if(Tools.startsWith(line, "@SQ\t")){
				lp.set(line);
				String name=null;
				int len=0;
				for(int i=1; i<lp.terms(); i++){
					if(lp.termStartsWith("SN:", i)){name=lp.parseString(i).substring(3);}
					else if(lp.termStartsWith("LN:", i)){len=lp.parseInt(i, 3);}
				}
				if(name==null || name.isEmpty() || len<1){
					throw new IllegalArgumentException("Expected a reference name (SN) and a positive length (LN) in "+new String(line));
				}
				if(!seen.add(name)){throw new IllegalArgumentException("Duplicate reference "+name+" in "+in.get(sample)+".");}
				if(sample==0){
					scafMap.put(name, new Scaf(name, len));
				}else{
					Scaf scaf=scafMap.get(name);
					assert(scaf!=null) : KillSwitch.assertDie("Reference "+name+" is present in "+in.get(sample)+" but absent from "+in.get(0)+".");
					if(scaf!=null){assertDictionaryLength(scaf, len, in.get(sample));}
				}
			}
		}
		if(sample==0){
			if(scafMap.isEmpty()){throw new IllegalArgumentException("Missing SAM/BAM reference dictionary in "+in.get(sample)+".");}
		}else if(seen.size()!=scafMap.size()){
			for(String name : scafMap.keySet()){
				assert(seen.contains(name)) : KillSwitch.assertDie("Reference "+name+" is present in "+in.get(0)+" but absent from "+in.get(sample)+".");
			}
		}
	}

	private void assertDictionaryLength(final Scaf scaf, final int length, final String source){
		assert(scaf.length==length) : KillSwitch.assertDie("Reference length mismatch for "+scaf.name+": "+
				scaf.length+" bases in "+in.get(0)+", "+length+" bases in "+source+".");
	}

	private void checkLength(final Scaf scaf, final int length, final String source){
		if(scaf.length!=length){
			throw new IllegalArgumentException("Reference length mismatch for "+scaf.name+": "+
					scaf.length+" bases in "+in.get(0)+", "+length+" bases in "+source+".");
		}
	}
	
	/** Creates output stream for writing renamed contigs.
	 * @return Configured output stream or null if no output specified */
	private ConcurrentReadOutputStream makeCros(){
		if(ffout==null){return null;}

		//Select output buffer size based on whether it needs to be ordered
		final int buff=(ordered ? Tools.mid(16, 128, (Shared.threads()*2)/3) : 8);

		final ConcurrentReadOutputStream ros=ConcurrentReadOutputStream.getStream(ffout, null, buff, null, false);
		ros.start(); //Start the stream
		return ros;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------       Thread Management      ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Spawn process threads */
	private void spawnThreads(final Streamer ss, ListNum<SamLine> first){
		
		//Do anything necessary prior to processing
		
		//Determine how many threads may be used
		final int threads=Shared.threads();
		
		//Fill a list with ProcessThreads
		ArrayList<ProcessThread> alpt=new ArrayList<ProcessThread>(threads);
		for(int i=0; i<threads; i++){
			alpt.add(new ProcessThread(ss, i==0 ? first : null));
		}
		
		//Start the threads
		for(ProcessThread pt : alpt){
			pt.start();
		}
		
		//Wait for threads to finish
		boolean success=ThreadWaiter.waitForThreadsToFinish(alpt, this);
		if(!success){
			for(ProcessThread pt : alpt){
				if(pt.failure!=null){throw new IllegalStateException("Error processing "+ss.fname(), pt.failure);}
			}
			throw new IllegalStateException("Worker failed while processing "+ss.fname());
		}
		
	}
	
	@Override
	public final void accumulate(ProcessThread pt){
		//claim: CORRECT Accumulator convention (errorState |= !success; success()=!errorState) - this is the reference SamLoader3#002/SpectraCounter#001 were measured against (cited at SamLoader3:246/257).
		readsProcessed+=pt.readsProcessedT;
		basesProcessed+=pt.basesProcessedT;
		errorState|=(!pt.success);
	}
	
	@Override
	public final boolean success(){return !errorState;}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Reads reference contigs and outputs them with renamed headers */
	private void processReference(){
		ConcurrentReadInputStream cris=makeRefCris();
		ConcurrentReadOutputStream ros=null;
		try{
			for(ListNum<Read> ln=cris.nextList(); ln!=null; ln=cris.nextList()){
				boolean terminal=ln.isEmpty();
				try{
					if(terminal){break;}
					for(Read r : ln){
						r.id=rename(r.id, r.length(), r.numericID);
						readsOut++;
						basesOut+=r.length();
						readsProcessed++;
						basesProcessed+=r.length();
					}
					if(ffout!=null){
						if(ros==null){ros=makeCros();}
						ros.add(ln.list, ln.id);
					}
				}finally{cris.returnList(ln.id, terminal);}
			}
			if(ros==null && ffout!=null && !cris.errorState()){ros=makeCros();} // Empty assembly.
		}finally{errorState|=ReadWrite.closeStreams(cris, ros);}
	}
	
	/**
	 * Extracts the first word from a string, up to the first whitespace.
	 * @param s Input string
	 * @return Substring up to first whitespace, or entire string if no whitespace found
	 */
	static String toShortName(String s) {
		int idx=Tools.indexOfWhitespace(s);
		return idx<0 ? s : s.substring(0, idx);
	}
	
	/**
	 * Extracts the first word from a byte array, up to the first whitespace.
	 * @param s Input byte array
	 * @return String up to first whitespace, or entire array if no whitespace found
	 */
	static String toShortName(byte[] s) {
		int idx=Tools.indexOfWhitespace(s);
		return idx<0 ? new String(s) : new String(s, 0, idx);
	}
	
	/**
	 * Generates new contig name with coverage and taxonomic annotations.
	 * Appends coverage values and optionally taxonomic IDs based on mapped read data.
	 *
	 * @param old Original contig name
	 * @param scaflen Length of the contig
	 * @param numericID Numeric identifier for the contig
	 * @return Renamed contig header with annotations
	 */
	private String rename(final String old, final int scaflen, long numericID) {
		final String name=old;
		final String shortName=toShortName(name);
		Scaf scaf=scafMap.get(shortName);
		if(scaf==null) {scaf=scafMap.get(name);}
		assert(scaf!=null) : "Can't find "+shortName+" in map of size "+scafMap.size();
		ByteBuilder bb=new ByteBuilder(old.length()+(in.size()*9)+20);
		if(wipe){
			bb.append("contig_").append(numericID);
		}else{
			bb.append(old);
		}
		if(scaf==null){
			// Under -da, retain the contig with zero coverage for each mapping file.
			if(addDepth){
				for(int i=0; i<in.size(); i++){bb.append(delimiter).append("cov_0");}
			}
			return bb.toString();
		}
		if(!in.isEmpty()){checkLength(scaf, scaflen, ref);}
		
		IntList tids=scaf.tidList;
		FloatList covs=scaf.covList;
		float maxCov=-1;
		int maxTid=-1;
		for(int i=0; i<covs.size(); i++){
			int tid=tids.get(i);
			float cov=covs.get(i);
			if(tid>0 && cov>maxCov){
				maxCov=cov;
				maxTid=tid;
			}
		}
		
		if(addTid && maxTid>0 && (wipe || TaxTree.parseHeaderStatic2(old, null)<0)){
			bb.append(delimiter).append("tid_").append(maxTid);
		}
		for(int i=0; i<covs.size && addDepth; i++){
			bb.append(delimiter).append("cov_").append(covs.get(i), 2);
		}
		return bb.toString();
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** This class is static to prevent accidental writing to shared variables.
	 * It is safe to remove the static modifier. */
	class ProcessThread extends Thread {
		
		//Constructor
		ProcessThread(final Streamer ss_, ListNum<SamLine> first_){
			ss=ss_;
			first=first_;
		}
		
		//Called by start()
		@Override
		public void run(){
			//Do anything necessary prior to processing
			
			//Process the reads
			processInner();
			
			//Do anything necessary after processing
			
			//Indicate successful exit status
			success=(failure==null);
		}
		
		/** Iterate through the reads */
		void processInner(){
			
			//Grab and process all lists
			ListNum<SamLine> ln=first==null ? ss.nextLines() : first;
			first=null;
			for(; ln!=null; ln=ss.nextLines()){
//				if(verbose){outstream.println("Got list of size "+list.size());} //Disabled due to non-static access
				
				// Drain the stream after a failure so the producer can finish normally.
				if(failure==null){
					try{processList(ln);}catch(RuntimeException | AssertionError e){failure=e;}
				}
			}
			
		}
		
		/**
		 * Processes a list of SAM alignment records.
		 * Updates counters and adds alignments to scaffold data.
		 * @param ln List of SamLine records to process
		 */
		void processList(ListNum<SamLine> ln){

			//Grab the actual read list from the ListNum
			final ArrayList<SamLine> reads=ln.list;
			
			//Loop through each read in the list
			for(int idx=0; idx<reads.size(); idx++){
				final SamLine r=reads.get(idx);

				readsProcessedT++;
				basesProcessedT+=r.length();
				
				addLine(r);
			}
		}
		
		/** Adds alignment record to the appropriate scaffold if it passes filters.
		 * @param sl SamLine alignment record to process */
		private void addLine(SamLine sl) {
			if(samFilter!=null && !samFilter.passesFilter(sl)){return;}
			String key=sl.rnameS();
			Scaf scaf=scafMap.get(key);
			if(scaf==null){
				throw new IllegalArgumentException("Alignment refers to '"+key+"', absent from the reference dictionary of "+in.get(0));
			}
			scaf.add(sl);
		}

		/** Number of reads processed by this thread */
		protected long readsProcessedT=0;
		/** Number of bases processed by this thread */
		protected long basesProcessedT=0;
		
		/** True only if this thread has completed successfully */
		boolean success=false;
		
		/** Shared input stream */
		private final Streamer ss;
		private ListNum<SamLine> first;
		private Throwable failure;
	}
	
	/**
	 * Represents a scaffold/contig with associated mapping statistics.
	 * Accumulates coverage data and taxonomic information from aligned reads.
	 * Thread-safe for concurrent access during processing.
	 */
	private static class Scaf {
		
		/**
		 * Constructs scaffold object with name and length.
		 * @param shortName_ Scaffold name
		 * @param length_ Scaffold length in bases
		 */
		Scaf(String shortName_, int length_) {
			name=shortName_;
			length=length_;
		}
		
		/**
		 * Adds alignment record to this scaffold's statistics.
		 * Extracts taxonomic ID and increments coverage counters.
		 * @param sl Alignment record to add
		 */
		void add(SamLine sl) {
			int taxid=TaxTree.parseHeaderStatic2(sl.qname, null);
			int length=sl.length();
			synchronized(this) {map.increment(taxid, length);}
		}
		
		/**
		 * Calculates final coverage statistics and determines dominant taxonomic assignment
		 */
		//claim: picks the taxid with the most mapped bases (dominant), skipping the invalid key; cov=totalMappedBases/length. Appends ONE (tid,cov) per call -> one per SAM file (processSam calls this per file, clearing map but not the lists).
		void process() {

			final int[] keys=map.keys();
			final long[] values=map.values();
			final int invalid=map.invalid();
			int taxid=-1;
			long totalMappedBases=0;
			long maxMappedBases=0;
			for(int i=0; i<keys.length; i++) {
				int key=keys[i];
				long value=values[i];
				if(key!=invalid) {
					totalMappedBases+=value;
					if(value>maxMappedBases) {
						maxMappedBases=value;
						taxid=key;
					}
				}
			}
			assert(length>0);
			final float cov=totalMappedBases/(float)length;
			tidList.add(taxid);
			covList.add(cov);
		}
		
		/** Scaffold name */
		final String name;
		/** Scaffold length in bases */
		final int length;
		
		/** Maps taxonomic IDs to total mapped bases */
		IntLongHashMap map=new IntLongHashMap(7);
		/** List of taxonomic IDs assigned to this scaffold */
		IntList tidList=new IntList(2);
		/** List of coverage values for this scaffold */
		FloatList covList=new FloatList(2);
		
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Sam input file path */
	private ArrayList<String> in=new ArrayList<String>();
	/** Contig input file path */
	private String ref=null;

	/** CAMI format input file path */
	private String cami=null;
	
	/** Primary output file path */
	private String out=null;
	
	/** Override input file extension */
	private String extin=null;
	/** Override output file extension */
	private String extout=null;
	
	/*--------------------------------------------------------------*/

	/** Number of reads processed */
	protected long readsProcessed=0;
	/** Number of bases processed */
	protected long basesProcessed=0;

	/** Number of reads retained */
	protected long readsOut=0;
	/** Number of bases retained */
	protected long basesOut=0;

	/** Quit after processing this many input reads; -1 means no limit */
	private long maxReads=-1;

	/** Delimiter string used between contig name and annotations */
	private String delimiter=" ";
	/** If true, replace original contig names with generic names */
	private boolean wipe=false;
	/** If true, append coverage information to contig names */
	private boolean addDepth=true;
	/** If true, append taxonomic ID information to contig names */
	private boolean addTid=true;
	
	/*--------------------------------------------------------------*/
	
	/** Threads dedicated to reading the sam file */
	private int streamerThreads=-1;
	
	/** Filter for SAM alignment records */
	public final SamFilter samFilter=new SamFilter();
	
	/** Map of scaffold names to Scaf objects for tracking statistics */
	public HashMap<String, Scaf> scafMap=new HashMap<String, Scaf>();
	
	@Override
	public final ReadWriteLock rwlock() {return rwlock;}
	/** Read-write lock for thread synchronization */
	private final ReadWriteLock rwlock=new ReentrantReadWriteLock();
	
	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Secondary input file */
	private final FileFormat ffref;
	
	/** Primary output file */
	private final FileFormat ffout;
	
	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Print status messages to this output stream */
	private PrintStream outstream=System.err;
	/** Print verbose messages */
	public static boolean verbose=false;
	/** True if an error was encountered */
	public boolean errorState=false;
	/** Overwrite existing output files */
	private boolean overwrite=true;
	/** Append to existing output files */
	private boolean append=false;
	/** Reads are output in input order */
	private boolean ordered=false;
	
}
