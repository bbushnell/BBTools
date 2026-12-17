package jgi;

import java.io.File;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.concurrent.locks.ReadWriteLock;
import java.util.concurrent.locks.ReentrantReadWriteLock;

import fileIO.ByteFile;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import kmer.HashArray1D;
import kmer.HistogramMaker;
import kmer.KmerTableSet;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.ConcurrentReadInputStream;
import stream.ConcurrentReadOutputStream;
import stream.FASTQ;
import stream.FastaReadInputStream;
import stream.Read;
import structures.ByteBuilder;
import structures.ListNum;
import structures.LongList;
import structures.SuperLongList;
import template.Accumulator;
import template.ThreadWaiter;
import tracker.ReadStats;

/**
 * Counts duplicate sequences probabilistically,
 * using around 20 bytes per unique read.  Read pairs are treated
 * as a single read.  Reads are converted to a hashcode and only
 * the hashcode is stored when tracking duplicates, so (rare) hash
 * collisions will result in false positive duplicate detection.
 * Optionally outputs one representative per sampled hash and subsequent duplicates.
 * Sampling selects hashes deterministically; excluded reads appear in neither output.
 * Each pair contributes one observation to duplication statistics, while processing
 * and output counters count both mates. Hash collisions can merge unrelated reads.
 * Reported statistics and their failure limits use the stored copy count of each hash.
 * 
 * @author Brian Bushnell
 * @date November 19, 2022
 *
 */
public class CountDuplicates implements Accumulator<CountDuplicates.ProcessThread>{
	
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
		CountDuplicates x=new CountDuplicates(args);
		
		//Run the object
		x.process(t);
		
		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}
	
	/**
	 * Constructor.
	 * @param args Command line arguments
	 */
	public CountDuplicates(String[] args){
		
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		
		//Set shared static variables prior to parsing
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());
		
		{//Parse the arguments
			final Parser parser=parse(args);
			Parser.processQuality();
			
			maxReads=parser.maxReads;
			overwrite=ReadStats.overwrite=parser.overwrite;
			append=ReadStats.append=parser.append;
			setInterleaved=parser.setInterleaved;
			
			in1=parser.in1;
			in2=parser.in2;
			qfin1=parser.qfin1;
			qfin2=parser.qfin2;
			extin=parser.extin;

			out1=parser.out1;
			out2=parser.out2;
			qfout1=parser.qfout1;
			qfout2=parser.qfout2;
			extout=parser.extout;
		}
		
		Shared.capThreads(20); //Does not need more than ~6 threads.  So this accounts for 4-way SMT.

		validateParams();
		doPoundReplacement(); //Replace # with 1 and 2
		adjustInterleaving(); //Make sure interleaving agrees with number of input and output files
		fixExtensions(); //Add or remove .gz or .bz2 as needed
		checkFileExistence(); //Ensure files can be read and written
		checkStatics(); //Adjust file-related static fields as needed for this program 
		
		//Create output FileFormat objects
		ffout1=FileFormat.testOutput(out1, FileFormat.FASTQ, extout, true, overwrite, append, ordered);
		ffout2=FileFormat.testOutput(out2, FileFormat.FASTQ, extout, true, overwrite, append, ordered);
		
		//Create output FileFormat objects
		ffoutd1=FileFormat.testOutput(outd1, FileFormat.HEADER, null, true, overwrite, append, ordered);
		ffoutd2=FileFormat.testOutput(outd2, FileFormat.HEADER, null, true, overwrite, append, ordered);

		//Create input FileFormat objects
		ffin1=FileFormat.testInput(in1, FileFormat.FASTQ, extin, true, true);
		ffin2=FileFormat.testInput(in2, FileFormat.FASTQ, extin, true, true);
		
		sampleThresh=(int)(samplerate*(sampleMask+1));
		
		Parser.silent=PreParser.silent=true;
		tables=new KmerTableSet(args, 12);
		tables.allocateTables();
	}
	
	/*--------------------------------------------------------------*/
	/*----------------    Initialization Helpers    ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Parse arguments from the command line */
	private Parser parse(String[] args){
		
		//Create a parser object
		Parser parser=new Parser();
		
		//Parse each argument
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			
			//Split only the first '=' so filename values retain any remaining separators.
			String[] split=arg.split("=", 2);
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(b!=null && (b.isEmpty() || b.equalsIgnoreCase("null"))){b=null;}
			
			if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(a.equals("ordered")){
				ordered=Parse.parseBoolean(b);
			}else if(a.equals("bases") || a.equals("hashbases")){
				hashBases=Parse.parseBoolean(b);
			}else if(a.equals("names") || a.equals("headers") || a.equals("hashnames")){
				hashNames=Parse.parseBoolean(b);
			}else if(a.equals("qualities") || a.equals("hashqualities") || a.equals("quals")){
				hashQualities=Parse.parseBoolean(b);
			}else if(a.equals("stats") || a.equals("outstats")){
				stats=b;
			}else if(a.equals("maxfraction")){
				maxFraction=Double.parseDouble(b);
			}else if(a.equals("maxrate")){
				maxRate=Double.parseDouble(b);
			}else if(a.equals("exitcode") || a.equals("failcode")){
				failCode=Integer.parseInt(b);
			}else if(a.equals("samplerate")){
				samplerate=Double.parseDouble(b);
			}else if(a.equals("outd") || a.equals("dupes") || a.equals("outd1") || a.equals("dupes1")){
				outd1=b;
			}else if(a.equals("outd2") || a.equals("dupes2")){
				outd2=b;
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
	 * Expands paired input, retained-output and duplicate-output filename patterns.
	 * An existing input filename containing # is kept literally; output patterns
	 * are expanded whenever their corresponding second filename is absent.
	 */
	private void doPoundReplacement(){
		//Do input file # replacement
		if(in1!=null && in2==null && in1.indexOf('#')>-1 && !new File(in1).exists()){
			in2=in1.replace("#", "2");
			in1=in1.replace("#", "1");
		}

		//Expand retained-output filenames.
		if(out1!=null && out2==null && out1.indexOf('#')>-1){
			out2=out1.replace("#", "2");
			out1=out1.replace("#", "1");
		}

		//Expand duplicate-output filenames.
		if(outd1!=null && outd2==null && outd1.indexOf('#')>-1){
			outd2=outd1.replace("#", "2");
			outd1=outd1.replace("#", "1");
		}
		
		//Ensure there is an input file
		if(in1==null){throw new RuntimeException("Error - at least one input file is required.");}

		//Ensure out2 is not set without out1
		if(out1==null && out2!=null){throw new RuntimeException("Error - cannot define out2 without defining out1.");}
	}
	
	/** Add or remove .gz or .bz2 as needed */
	private void fixExtensions(){
		in1=Tools.fixExtension(in1);
		in2=Tools.fixExtension(in2);
		qfin1=Tools.fixExtension(qfin1);
		qfin2=Tools.fixExtension(qfin2);
	}
	
	/** Ensure files can be read and written */
	private void checkFileExistence(){
		//Ensure output files can be written
		if(!Tools.testOutputFiles(overwrite, append, false, out1, out2, outd1, outd2)){
			outstream.println((out1==null)+", "+(out2==null)+", "+out1+", "+out2);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output files "+out1+", "+out2+"\n");
		}
		
		//Ensure input files can be read
		if(!Tools.testInputFiles(false, true, in1, in2)){
			throw new RuntimeException("\nCan't read some input files.\n");  
		}
		
		//Ensure that no file was specified multiple times
		if(!Tools.testForDuplicateFiles(true, in1, in2, out1, out2, outd1, outd2)){
			throw new RuntimeException("\nSome file names were specified multiple times.\n");
		}
		checkStatsFile();
	}

	/** Checks the report before input processing or output creation can modify files. */
	private void checkStatsFile(){
		if(stats==null){return;}
		stats=stats.replace('\\', '/'); //Match ReadWrite.getOutputStream's destination spelling.
		if(statsToStream(stats)){return;}
		checkStatsFile(stats);
		//Raw output replaces pipes, while some process codecs keep them: protect both spellings.
		if(stats.indexOf('|')>=0){checkStatsFile(stats.replace('|', '_'));}
	}

	/** Protects one possible report filename, conservatively including raw-output aliases. */
	private void checkStatsFile(final String destination){
		final File file=new File(destination);
		if(file.exists() && !overwrite && !append){
			throw new RuntimeException("Statistics file "+destination+" exists and overwrite=false.");
		}
		//Do not use Tools' broader stream aliases: writeString treats e.g. STDOUT.txt as a file.
		final String[] names={in1, in2, qfin1, qfin2, out1, out2, qfout1, qfout2, outd1, outd2};
		for(String name : names){
			if(name==null){continue;}
			final String normalized=name.replace('\\', '/');
			if(destination.equalsIgnoreCase(normalized) || destination.equalsIgnoreCase(normalized.replace('|', '_'))){
				throw new RuntimeException("Statistics file "+destination+" was also specified as an input or read output.");
			}
		}
	}

	/**
	 * Recognizes stream sinks only when writeString's codec path is proven to forward to raw output.
	 * Process codecs have different aliases; ambiguous routes retain ordinary file protection.
	 * This is a conservative sufficient test, not a general ReadWrite destination classifier.
	 * @param name Destination after ReadWrite-style slash normalization
	 * @return Whether the existing-file guard may be waived for a proven stream sink
	 */
	private static boolean statsToStream(final String name){
		assert(name!=null) : "A null statistics destination suppresses writing and must be handled by the caller.";
		final boolean sink=name.equals("stdout") || name.startsWith("stdout.") ||
				name.equals("stderr") || name.startsWith("stderr.") ||
				name.equals("/dev/null") || name.startsWith("/dev/null/");
		if(!sink){return false;}
		if(name.endsWith(".bz2") || name.endsWith(".xz") || name.endsWith(".dsrc") ||
				name.endsWith(".fqz") || name.endsWith(".ac") || name.endsWith(".zst")){return false;}
		if(name.endsWith(".gz") || name.endsWith(".gzip") || name.endsWith(".bgz") || name.endsWith(".bgzip")){
			//getGZipOutputStream can choose a process despite writeString's allowSubprocess=false.
			return !ReadWrite.FORCE_PIGZ && !(ReadWrite.USE_BGZF &&
					(ReadWrite.FORCE_BGZIP || (ReadWrite.PREFER_BGZIP && ReadWrite.ZIPLEVEL<10)));
		}
		return true; //Java ZIP and uncompressed output both forward to getRawOutputStream.
	}

	/** Make sure interleaving agrees with number of input and output files */
	private void adjustInterleaving(){
		//Adjust interleaved detection based on the number of input files
		if(in2!=null){
			if(FASTQ.FORCE_INTERLEAVED){outstream.println("Reset INTERLEAVED to false because paired input files were specified.");}
			FASTQ.FORCE_INTERLEAVED=FASTQ.TEST_INTERLEAVED=false;
		}

		//Adjust interleaved settings based on number of output files
		if(!setInterleaved){
			assert(in1!=null && (out1!=null || out2==null)) : "\nin1="+in1+"\nin2="+in2+"\nout1="+out1+"\nout2="+out2+"\n";
			if(in2!=null){ //If there are 2 input streams.
				FASTQ.FORCE_INTERLEAVED=FASTQ.TEST_INTERLEAVED=false;
				outstream.println("Set INTERLEAVED to "+FASTQ.FORCE_INTERLEAVED);
			}else{ //There is one input stream.
				if(out2!=null){
					FASTQ.FORCE_INTERLEAVED=true;
					FASTQ.TEST_INTERLEAVED=false;
					outstream.println("Set INTERLEAVED to "+FASTQ.FORCE_INTERLEAVED);
				}
			}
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
	
	/** Ensure parameter ranges are within bounds and required parameters are set */
	private boolean validateParams(){
		assert(samplerate>=0 && samplerate<=1) : "Invalid samplerate: Range is 0-1.";
		assert(maxFraction<0 || maxFraction<=1) : "Invalid maxFraction: Range is negative, or 0-1.";
		assert(maxRate<0 || maxRate>=1) : "Invalid maxRate: Range is negative, or 1+.";
		return true;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Create read streams and process all data */
	void process(Timer t){
		
		//Turn off read validation in the input threads to increase speed
		final boolean vic=Read.VALIDATE_IN_CONSTRUCTOR;
		Read.VALIDATE_IN_CONSTRUCTOR=Shared.threads()<4;
		
		//Create a read input stream
		final ConcurrentReadInputStream cris=makeCris();
		
		//Optionally create a read output stream
		final ConcurrentReadOutputStream ros=makeCros(cris.paired());
		
		//Optionally create a duplicate read output stream
		final ConcurrentReadOutputStream rosd=makeCrosD(cris.paired());
		
		//Reset counters
		readsProcessed=readsOut=0;
		basesProcessed=basesOut=0;
		
		//Process the reads in separate threads
		spawnThreads(cris, ros, rosd);
		
		if(verbose){outstream.println("Finished; closing streams.");}
		
		System.err.println();
		calcStatistics(stats);
		
		//Write anything that was accumulated by ReadStats
		errorState|=ReadStats.writeAll();
		//Close the read streams
		errorState|=ReadWrite.closeStreams(cris, ros, rosd);
		
		//Reset read validation
		Read.VALIDATE_IN_CONSTRUCTOR=vic;
		
		//Report timing and results
		t.stop();
		outstream.println(Tools.timeReadsBasesProcessed(t, readsProcessed, basesProcessed, 8));
		outstream.println(Tools.readsBasesOut(readsProcessed, basesProcessed, readsOut, basesOut, 8, false));
		
		//Throw an exception if there was an error in a thread.
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
		
		if(failed){
			System.err.println("FAIL");
			System.exit(failCode);
		}else if(maxFraction>=0 || maxRate>=0){
			System.err.println("PASS");
		}
	}
	
	/**
	 * Creates and starts the concurrent read input stream.
	 * Configures stream for paired or unpaired processing based on input files.
	 * @return Started ConcurrentReadInputStream ready for reading
	 */
	private ConcurrentReadInputStream makeCris(){
		ConcurrentReadInputStream cris=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ffin1, ffin2, qfin1, qfin2);
		cris.start(); //Start the stream
		if(verbose){outstream.println("Started cris");}
		boolean paired=cris.paired();
		if(!ffin1.samOrBam()){outstream.println("Input is being processed as "+(paired ? "paired" : "unpaired"));}
		return cris;
	}
	
	/**
	 * Creates the output stream for one representative per sampled hash.
	 * Configures buffer size based on ordering requirements and thread count.
	 * @param pairedInput Whether input reads are paired-end
	 * @return ConcurrentReadOutputStream for filtered output, or null if no output specified
	 */
	private ConcurrentReadOutputStream makeCros(boolean pairedInput){
		if(ffout1==null){return null;}

		//Select output buffer size based on whether it needs to be ordered
		final int buff=(ordered ? Tools.mid(16, 128, (Shared.threads()*2)/3) : 8);

		//Notify user of output mode
		if(pairedInput && out2==null && (in1!=null && !ffin1.samOrBam() && !ffout1.samOrBam())){
			outstream.println("Writing interleaved.");
		}

		final ConcurrentReadOutputStream ros=ConcurrentReadOutputStream.getStream(ffout1, ffout2, qfout1, qfout2, buff, null, false);
		ros.start(); //Start the stream
		return ros;
	}
	
	/**
	 * Creates concurrent output stream for duplicate reads.
	 * Uses the main output's buffer sizing strategy and no separate quality files.
	 * @param pairedInput Unused; mate routing is handled by the output stream
	 * @return ConcurrentReadOutputStream for duplicate output, or null if not specified
	 */
	private ConcurrentReadOutputStream makeCrosD(boolean pairedInput){
		if(ffoutd1==null){return null;}

		//Select output buffer size based on whether it needs to be ordered
		final int buff=(ordered ? Tools.mid(16, 128, (Shared.threads()*2)/3) : 8);

		final ConcurrentReadOutputStream rosd=ConcurrentReadOutputStream.getStream(ffoutd1, ffoutd2, null, null, buff, null, false);
		rosd.start(); //Start the stream
		return rosd;
	}
	
	/**
	 * Calculates statistics from sampled read or pair hash counts and applies failure limits.
	 * Generates a histogram of copy counts to compute the duplicate fraction and mean.
	 * The duplicate fraction includes the first occurrence of a repeated hash; the mean
	 * divides the observation total by distinct hashes, retaining NaN for an empty
	 * table. Each nN row uses divisibility of the copy count, so the rows overlap.
	 * @param fname Statistics destination, or null to suppress report output
	 */
	private void calcStatistics(String fname){
		ByteBuilder bb=new ByteBuilder();
		
		//Keep exact high counts from the histogram pass instead of scanning the tables twice.
		final SuperLongList histogram=HistogramMaker.fillHistogramRaw(tables.tables(), 5000);
		final long sumTotal=histogram.sum();
		final long sumUnique=histogram.count();
		final long[] counts=histogram.array();
		final LongList overflow=histogram.list();
		long[] multiplicity=new long[10];
		for(int divisor=2; divisor<multiplicity.length; divisor++){
			long total=0;
			for(int copies=divisor; copies<counts.length; copies+=divisor){
				total+=copies*counts[copies];
			}
			multiplicity[divisor]=total;
		}
		for(int i=0; i<overflow.size; i++){
			final long copies=overflow.get(i);
			for(int divisor=2; divisor<multiplicity.length; divisor++){
				if(copies%divisor==0){multiplicity[divisor]+=copies;}
			}
		}
		final double mult=(sumTotal<1 ? 0 : 1.0/sumTotal);
		final long x1=counts[1];
		double fraction=mult*(sumTotal-x1);
		double rate=sumTotal*1.0/sumUnique;
		bb.appendln("#Fraction of reads with duplicates:"+
				Tools.format("\t%.4f", fraction));
		bb.appendln("#Average duplication rate:         "+
				Tools.format("\t%.4f", rate));
		bb.appendln("#Read Copy Count Distribution");
		bb.appendln("#Copies\tCount\tFraction");
		bb.appendln("1\t"+x1+Tools.format("\t%.4f", mult*x1));
		for(int i=2; i<multiplicity.length; i++){
			long x=multiplicity[i];
			bb.appendln(i+"N\t"+x+Tools.format("\t%.4f", mult*x));
		}
		if(fname!=null){
			ReadWrite.writeString(bb, fname, overwrite || statsToStream(fname), append);
		}

		if(maxFraction>=0 && fraction>maxFraction){failed=true;}
		if(maxRate>=0 && rate>maxRate){failed=true;}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------       Thread Management      ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Spawn process threads */
	private void spawnThreads(final ConcurrentReadInputStream cris, 
			final ConcurrentReadOutputStream ros, final ConcurrentReadOutputStream rosd){
		
		//Determine how many threads may be used
		final int threads=Shared.threads();
		
		//Fill a list with ProcessThreads
		ArrayList<ProcessThread> alpt=new ArrayList<ProcessThread>(threads);
		for(int i=0; i<threads; i++){
			alpt.add(new ProcessThread(cris, ros, rosd, i));
		}
		
		//Start the threads and wait for them to finish
		boolean success=ThreadWaiter.startAndWait(alpt, this);
		errorState|=!success;
		
	}
	
	@Override
	public final void accumulate(ProcessThread pt){
		readsProcessed+=pt.readsProcessedT;
		basesProcessed+=pt.basesProcessedT;
		readsOut+=pt.readsOutT;
		basesOut+=pt.basesOutT;
		errorState|=(!pt.success);
	}
	
	@Override
	public final boolean success(){return !errorState;}
	
	/**
	 * Returns the combined pair length used by processed and kept base counters.
	 * Casts before addition so legal int read lengths sum without int overflow.
	 * @param length1 primary read length
	 * @param length2 mate read length
	 * @return widened sum of both lengths
	 */
	private static long pairLength(final int length1, final int length2){
		return (long)length1+length2;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/
	
	class ProcessThread extends Thread{

		//Constructor
		/**
		 * Constructs ProcessThread for parallel duplicate detection.
		 *
		 * @param cris_ Shared input stream for reading sequence data
		 * @param ros_ Output stream for non-duplicate sequences
		 * @param rosd_ Output stream for duplicate sequences
		 * @param tid_ Thread identifier for this worker
		 */
		ProcessThread(final ConcurrentReadInputStream cris_, 
				final ConcurrentReadOutputStream ros_, final ConcurrentReadOutputStream rosd_, final int tid_){
			cris=cris_;
			ros=ros_;
			rosd=rosd_;
			tid=tid_;
		}

		//Called by start()
		@Override
		public void run(){
			//Process the reads
			processInner();

			//Indicate successful exit status
			success=true;
		}
		
		/** Iterate through the reads */
		void processInner(){
			
			//Grab the first ListNum of reads
			ListNum<Read> ln=cris.nextList();

			//Check to ensure pairing is as expected
			if(ln!=null && !ln.isEmpty()){
				Read r=ln.get(0);
//				assert(ffin1.samOrBam() || (r.mate!=null)==cris.paired()); //Disabled due to non-static access
			}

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
		 * Counts sampled hashes and routes first occurrences and later duplicates.
		 * Unsampled reads contribute to processed counters but neither output. The input
		 * list is modified in place: duplicate and unsampled slots become null. Duplicate
		 * roots are collected separately, with mates attached; both outputs retain the batch ID.
		 * @param ln Input batch, whose read-list slots may be cleared
		 */
		void processList(ListNum<Read> ln){

			//Grab the actual read list from the ListNum
			final ArrayList<Read> reads=ln.list;
			final ArrayList<Read> dupes=new ArrayList<Read>(reads.size());
			
			//Generate hashcodes and place them in counts array.
			//This is the slow bit so it goes outside the lock.
			hashList(reads);
			
			//This involves the lock
			int numDupes=processCodes();
			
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
				basesProcessedT+=pairLength(initialLength1, initialLength2);
				
				long code=codes.get(idx);
				if(code>=0){
					readsOutT+=r1.pairCount();
					basesOutT+=pairLength(r1.length(), r1.mateLength());
				}else{
					reads.set(idx, null);
					if(code==DUPLICATE){dupes.add(r1);}
				}
			}

			//Output reads to the output stream
			if(ros!=null){ros.add(reads, ln.id);}
			if(rosd!=null){rosd.add(dupes, ln.id);}
		}
		
		//Critical section
		/**
		 * Thread-safe processing of hashcodes against k-mer tables.
		 * Increments counts for each hashcode and marks duplicates when
		 * count exceeds threshold. Requires synchronization on tables.
		 * @return Number of duplicates identified in this batch
		 */
		private int processCodes(){
			int dupes=0;
			synchronized(tables){
				for(int i=0; i<codes.size; i++){
					long code=codes.get(i);
					if(code>=0){
						HashArray1D table=tables.getTableForKey(code);
						int count=table.increment(code, 1);
						if(count>maxCount){
							codes.set(i, DUPLICATE);
							dupes++;
						}
					}
				}
			}
			return dupes;
		}

		/**
		 * Generates hashcodes for all reads in the batch.
		 * Replaces codes with one hash or UNSAMPLED sentinel per input slot.
		 * @param reads List of reads to hash
		 */
		private void hashList(ArrayList<Read> reads){
			codes.clear();
			for(final Read r1 : reads){
				codes.add(r1==null ? 0 : hashRead(r1, r1.mate));
			}
		}
		
		/**
		 * Computes composite hash for a read pair based on enabled hash components.
		 * Combines base sequence, name, and quality hashes using XOR operations.
		 * Applies sampling filter if sample rate is less than 1.0.
		 *
		 * @param r1 Primary read in the pair
		 * @param r2 Mate read, or null for single-end
		 * @return Nonnegative combined hash, or UNSAMPLED when excluded by sampling
		 */
		long hashRead(final Read r1, final Read r2){
			long code=(hashBases ? hashBases(r1, r2) : 0);
			code^=(hashNames ? hashNames(r1, r2) : 0);
			code^=(hashQualities ? hashQualities(r1, r2) : 0);
			if(samplerate<1 && (code&sampleMask)>=sampleThresh){return UNSAMPLED;}
			return code&Long.MAX_VALUE;
		}
		
		/**
		 * Computes hash based on DNA base sequences of read pair.
		 * Uses XOR with rotation to combine forward and reverse read hashes.
		 *
		 * @param r1 Primary read containing base sequence
		 * @param r2 Mate read, or null for single-end
		 * @return Hash value derived from base sequences
		 */
		private long hashBases(final Read r1, final Read r2){
			long code=hash(r1.bases, 0);
			if(r2!=null){code=code^Long.rotateRight(hash(r2.bases, 1), 3);}
			return code;
		}
		
		/**
		 * Computes hash based on read identifier/name.
		 * Uses only the primary read's ID for the hash calculation.
		 *
		 * @param r1 Primary read containing identifier
		 * @param r2 Mate read (not used in name hashing)
		 * @return Hash value derived from read name
		 */
		private long hashNames(final Read r1, final Read r2){
			long code=hash(r1.id.getBytes(), 7);
			return code;
		}
		
		/**
		 * Computes hash based on quality scores of read pair.
		 * Uses XOR with rotation to combine forward and reverse quality hashes.
		 *
		 * @param r1 Primary read containing quality scores
		 * @param r2 Mate read, or null for single-end
		 * @return Hash value derived from quality scores
		 */
		private long hashQualities(final Read r1, final Read r2){
			long code=hash(r1.quality, 0);
			if(r2!=null){code=code^Long.rotateRight(hash(r2.quality, 1), 3);}
			return code;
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
		/** Shared output stream for duplicate reads */
		private final ConcurrentReadOutputStream rosd;
		/** Thread ID */
		final int tid;
		
		/** List storing computed hash codes for current read batch */
		final LongList codes=new LongList(Shared.bufferLen());
	}
	
	/**
	 * Core hashing function for byte arrays using precomputed hash tables.
	 * Incorporates array length and pair number with salt for initial seed.
	 * Uses rotating XOR operations with position-dependent hash values.
	 *
	 * @param bytes Sequence, name or quality bytes; null produces zero
	 * @param pairnum Additional seed offset; bases and qualities use 0/1, names use 7
	 * @return Hash code computed from byte array
	 * @throws AssertionError If array contains invalid characters
	 */
	public static long hash(byte[] bytes, int pairnum){
		if(bytes==null){return 0;}
		long code=(bytes.length+pairnum)^salt;
		for(int i=0; i<bytes.length; i++){
			byte b=bytes[i];
			int mode=(int)(code&31);
			assert(hashcodes[b]!=null) : "Invalid sequence character: '"+(char)b+"'";
			code=code^hashcodes[b][mode];
			code=Long.rotateLeft(code, 1);
		}
		return code;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Primary input file path */
	private String in1=null;
	/** Secondary input file path */
	private String in2=null;
	
	/** Quality file path for primary input */
	private String qfin1=null;
	/** Quality file path for secondary input */
	private String qfin2=null;

	/** Primary output file path */
	private String out1=null;
	/** Secondary output file path */
	private String out2=null;

	/** Quality output file path for primary reads */
	private String qfout1=null;
	/** Quality output file path for secondary reads */
	private String qfout2=null;

	/** Primary dupe output file path */
	private String outd1=null;
	/** Secondary dupe output file path */
	private String outd2=null;
	
	/** Override input file extension */
	private String extin=null;
	/** Override output file extension */
	private String extout=null;

	/** Stats output */
	private String stats="stdout.txt";
	
	/** Maximum reported duplicate fraction. A negative value disables this limit. */
	private double maxFraction=-1;
	/** Maximum reported mean observations per distinct hash. A negative value disables this limit. */
	private double maxRate=-1;
	/** Exit code to return when failure conditions are met */
	private int failCode=0;
	/** Flag indicating whether failure conditions have been triggered */
	boolean failed=false;
	
	/** Whether interleaved was explicitly set. */
	private boolean setInterleaved=false;

	/** Hash table set for storing k-mer counts and duplicate tracking */
	private KmerTableSet tables;

	/** Whether to include DNA base sequences in hash calculation */
	private boolean hashBases=true;
	/** Whether to include read names/identifiers in hash calculation */
	private boolean hashNames=false;
	/** Whether to include quality scores in hash calculation */
	private boolean hashQualities=false;
	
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
	/** Hash-based sampling fraction; excluded reads are processed but not counted or emitted. */
	private double samplerate=1;
	/** Maximum occurrence count before marking as duplicate */
	private int maxCount=1;
	
	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Primary input file */
	private final FileFormat ffin1;
	/** Secondary input file */
	private final FileFormat ffin2;
	
	/** Primary output file */
	private final FileFormat ffout1;
	/** Secondary output file */
	private final FileFormat ffout2;
	
	/** Primary dupe output file */
	private final FileFormat ffoutd1;
	/** Secondary dupe output file */
	private final FileFormat ffoutd2;
	
	/** Precomputed hash lookup tables for efficient byte array hashing */
	private static final long[][] hashcodes=Dedupe.makeCodes2(32);
	/** Random salt value for hash function initialization */
	private static final long salt=shared.Shared.random(173).nextLong();
	/** Bit mask for sampling hash values (1023 = 10 bits) */
	private final int sampleMask=1023;
	/** Threshold for sample rate filtering based on hash values */
	private final int sampleThresh;
	
	/** Constant indicating read was excluded by sampling */
	private final int UNSAMPLED=-1;
	/** Constant indicating read was identified as duplicate */
	private final int DUPLICATE=-2;
	
	@Override
	public final ReadWriteLock rwlock(){return rwlock;}
	/** Read-write lock for thread-safe access to shared resources */
	private final ReadWriteLock rwlock=new ReentrantReadWriteLock();
	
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
