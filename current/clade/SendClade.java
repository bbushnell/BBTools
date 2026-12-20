package clade;

import java.io.File;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;

import bin.AdjustEntropy;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import fileIO.TextStreamWriter;
import parse.LineParserS1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import server.ServerTools;
import shared.KillSwitch;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import sketch.SendSketch;
import stream.Streamer;
import stream.StreamerFactory;
import stream.Read;
import structures.ByteBuilder;
import structures.ListNum;
import structures.StringNum;
import tracker.ReadStats;

/**
 * Client-side tool for sending clade queries to a remote taxonomic classification server.
 * Processes FASTA sequences by generating clade objects containing genomic statistics
 * and signature data, then transmits them to a clade server for taxonomic identification.
 * Supports both single-sequence aggregation and per-contig analysis modes.
 * Mirrors the SendSketch architecture for consistent client-server communication patterns.
 * Results are returned in either human-readable or machine-parseable oneline format.
 *
 * @author Chloe
 * @date September 14, 2025
 */
public class SendClade extends CladeObject {

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Entry point for command line execution. Creates a SendClade instance,
	 * processes all input files, and ensures clean shutdown with error checking.
	 * @param args Command line arguments
	 */
	public static void main(String[] args){
		assert(args != null) : "Command line arguments cannot be null";

		Timer t=new Timer();
		assert(t != null) : "Timer initialization failed";

		//Create an instance of this class
		SendClade x=new SendClade(args);

		//Run the object
		x.process(t);

		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);

		assert(!x.errorState) : "This program ended in an error state.";
	}

	/**
	 * Constructor that parses command line arguments and initializes all configuration.
	 * Sets up input/output handling, validates file accessibility, configures server
	 * communication parameters, and initializes entropy models for clade calculations.
	 * @param args Command line arguments
	 */
	public SendClade(String[] args){
		assert(args != null) : "Constructor arguments cannot be null";

		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		assert(outstream != null) : "Output stream initialization failed";

		//Set shared static variables
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());
		cardinality.DynamicDemiLog.setExponent(5);

		//Initialize entropy model for clade calculations
		if(AdjustEntropy.kLoaded!=4 || AdjustEntropy.wLoaded!=150){
			AdjustEntropy.load(4, 150);
		}
		assert(AdjustEntropy.kLoaded == 4 && AdjustEntropy.wLoaded == 150) :
			"Entropy model initialization failed: k=" + AdjustEntropy.kLoaded + " w=" + AdjustEntropy.wLoaded;

		//Create a parser object
		Parser parser=new Parser();
		parser.out1="stdout.txt";

		//Set defaults - match CladeSearcher local-mode defaults
		banSelf=false;
		printQTID=false;
		heapSize=20;
		perContig=false;
		oneline=false;
		hits=5;

		//Parse each argument
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			assert(arg != null) : "Null argument at position " + i;

			//Break arguments into their constituent parts, in the form of "a=b"
			String[] split=arg.split("=");
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(a.equals("fast") || a.equals("quick")){
				hits=1;
				heapSize=1;
				Clade.callSSU=false;
				Clade.MAKE_DDLS=false;
			}else if(a.equals("medium") || a.equals("normal")){
				hits=5;
				heapSize=20;
				Clade.callSSU=true;
				Clade.MAKE_DDLS=true;
			}else if(a.equals("slow") || a.equals("sensitive")){
				hits=10;
				heapSize=50;
				Clade.callSSU=true;
				Clade.MAKE_DDLS=true;
			}else if(a.equals("local")){
				local=Parse.parseBoolean(b);
				if(local){address=localAddress;}
			}else if(a.equals("address") || a.equals("server")){
				address=b;
			}else if(a.equals("percontig") || a.equals("persequence")){
				perContig=Parse.parseBoolean(b);
			}else if(a.equals("mode")){
				if("perseq".equals(b) || "persequence".equals(b) || "percontig".equals(b) || "sequence".equals(b)){
					perContig=true;
				}else{
					perContig=false;
				}
			}else if(a.equals("oneline") || a.equals("machine")){
				oneline=Parse.parseBoolean(b);
			}else if(a.equals("format")){
				oneline="oneline".equals(b) || "machine".equals(b);
				structuredFormat="json".equals(b) ? CladeSearcher.JSON : "struct".equals(b) ? CladeSearcher.STRUCT : 0;
			}else if(a.equals("hits")){
				hits=Integer.parseInt(b);
				assert(hits > 0) : "Hits must be positive: " + hits;
			}else if(a.equals("printqtid") || a.equals("qtid")){
				printQTID=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("ssuindex")){
				useSsuIndex=Parse.parseBoolean(b);
			}else if(a.equals("banself")){
				banSelf=Parse.parseBoolean(b);
			}else if(a.equals("heap")){
				heapSize=Integer.parseInt(b);
				assert(heapSize > 0) : "Heap size must be positive: " + heapSize;
			}else if(a.equals("minlen") || a.equals("mincontig")){
				minlen=Integer.parseInt(b);
				assert(minlen >= 0) : "Minimum length cannot be negative: " + minlen;
			}else if(a.equals("concise")){
				Clade.CONCISE=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("a48")){
				Clade.outputCoding=Parse.parseBoolean(b) ? Clade.A48 : Clade.DECIMAL;
			}else if(a.equalsIgnoreCase("a48o") || a.equalsIgnoreCase("offseta48")){
				Clade.outputCoding=Clade.OFFSET_A48;
			}else if(a.equalsIgnoreCase("deco") || a.equalsIgnoreCase("offsetdec")){
				Clade.outputCoding=Clade.OFFSET_DEC;
			}else if(a.equals("mtload")){
				mtload=Parse.parseBoolean(b);
			}else if(a.equals("sfload")){
				sfload=Parse.parseBoolean(b);
			}else if(a.equals("in")){
				Tools.getFileOrFiles(b, in, true, true, true, false);
			}else if(parser.parse(arg, a, b)){
				//do nothing
			}else if(b==null && new File(arg).canRead()){
				Tools.getFileOrFiles(arg, in, true, true, true, false);
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
			}
		}

		{//Process parser fields
			overwrite=ReadStats.overwrite=parser.overwrite;
			append=ReadStats.append=parser.append;
			if(parser.in1!=null){in.add(parser.in1);}
			out1=parser.out1;
		}

		//Ensure there is an input file
		if(in==null || in.isEmpty()){
			throw new RuntimeException("Error - at least one input file is required.");
		}
		assert(!in.isEmpty()) : "Input file list should not be empty after validation";
		assert(in.size() > 0) : "Input file list size should be positive";

		//Ensure output files can be written
		if(!Tools.testOutputFiles(overwrite, append, false, out1)){
			outstream.println((out1==null)+", "+out1);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output file "+out1+"\n");
		}

		//Ensure input files can be read
		if(!Tools.testInputFiles(false, true, in.toArray(new String[0]))){
			throw new RuntimeException("\nCan't read some input files.\n");
		}

		//Ensure that no file was specified multiple times
		ArrayList<String> allFiles=new ArrayList<String>(in);
		if(out1!=null){allFiles.add(out1);}
		if(!Tools.testForDuplicateFiles(true, allFiles.toArray(new String[0]))){
			throw new RuntimeException("\nSome file names were specified multiple times.\n");
		}

		//Create output file - use stdout as default
		ffout=FileFormat.testOutput(out1, FileFormat.TXT, null, true, overwrite, append, false);

		//Ensure address is valid
		assert(address!=null) : "No server address specified. Use address=<address> or local=t";
		assert(address.length() > 0) : "Server address cannot be empty";
		if(!address.startsWith("http://") && !address.startsWith("https://")){address="http://"+address;}
		assert(address.startsWith("http://") || address.startsWith("https://")) : "Address should start with http:// or https:// after normalization";
		assert(address.length() > 7) : "Address too short after normalization: " + address;

		if(verbose){
			System.err.println("[" + new java.util.Date() + "] SendClade configured - server: " + address + ", hits: " + hits + ", format: " + (oneline ? "oneline" : "human"));
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------         Processing           ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Primary processing method that coordinates the entire workflow.
	 * Sets up unified output handling, processes all input files sequentially,
	 * and reports comprehensive timing and statistics upon completion.
	 * @param t Timer for tracking total processing time
	 */
	private void process(Timer t){
		assert(t != null) : "Timer cannot be null";
		if(verbose){System.err.println("[" + new java.util.Date() + "] SendClade.process() starting");}
		Clade.MAKE_FREQUENCIES=false;

		//Set up unified output stream - always use TextStreamWriter for consistency
		final TextStreamWriter tsw;
		if(structuredFormat!=0){
			structuredResponses=new StructuredResponses();
			if(Clade.MAKE_DDLS){
				final int buckets=queryBucketSize(address);
				if(buckets>0){Clade.DDL_BUCKETS=Math.max(Clade.DDL_BUCKETS, buckets);}
			}
		}
		if(ffout!=null && structuredResponses==null) {
			tsw=new TextStreamWriter(ffout);
			tsw.start();
		}else {tsw=null;}
		
		if(oneline && tsw!=null){
			//Comprehension: header is machineHeader(FALSE) hardcoded -- self-consistent with the server's pinned
			//printQTID=false rows. (Contrast CladeSearcher serverMode, which prepends machineHeader(printQTID) and so
			//can declare a QTID column the server rows lack -- that is the CladeServer#001 mismatch; SendClade does it
			//right here.)
			//Print header for oneline format
			tsw.println(Comparison.machineHeader(false));
		}

		//Process all input files
		long sequencesProcessed=0;
		assert(in.size() > 0) : "No input files to process";
		if(verbose){System.err.println("[" + new java.util.Date() + "] Processing " + in.size() + " input files");}

		if(mtload && (in.size()>1)) {
			Timer tLoad=new Timer(outstream, false);
			CladeLoaderMF loaderMF=new CladeLoaderMF();
			ArrayList<Clade> allClades=loaderMF.loadFiles(in, perContig, minlen, maxReads, true);
			tLoad.stop("Loaded "+allClades.size()+" queries in ");
			sequencesProcessed=loaderMF.readsProcessed;
			sendAndPrint(allClades, tsw);
		}else{
			for(String fname : in){
				assert(fname != null) : "Null filename in input list";
				if(verbose){System.err.println("[" + new java.util.Date() + "] Processing file: " + fname);}
				if(sfload) {
					CladeLoaderSF loaderSF=new CladeLoaderSF();
					ArrayList<Clade> clades=loaderSF.loadFile(fname, perContig, minlen, maxReads, true);
					sequencesProcessed+=loaderSF.readsProcessed;
					sendAndPrint(clades, tsw);
				}else{
					FileFormat ff=FileFormat.testInput(fname, FileFormat.UNKNOWN, null, true, true);
					assert(ff != null) : "FileFormat creation failed for " + fname;
					long seqs = process_inner(ff, tsw);
					assert(seqs >= 0) : "Invalid sequence count: " + seqs;
					if(verbose){System.err.println("[" + new java.util.Date() + "] Processed " + seqs + " sequences from " + fname);}
					sequencesProcessed+=seqs;
				}
			}
		}

		//Clean up
		if(tsw!=null) {tsw.poisonAndWait();}
		if(structuredResponses!=null){
			if(structuredResponses.reference==null){
				structuredResponses.append(requestStructured(Collections.emptyList(), address, structuredOptions()), 0);
			}
			QuickCladeSearch.write(ffout, structuredResponses.result(), structuredFormat==CladeSearcher.JSON);
		}
		assert(sequencesProcessed >= 0) : "Invalid total sequence count: " + sequencesProcessed;

		//Report timing and results
		if(verbose){
			t.stop();
			outstream.println("\nTime: \t"+t);
			outstream.println("Sequences Processed: "+sequencesProcessed);
		}

		//Throw an exception of there was an error in a thread
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}

	/**
	 * Processes a single input file by detecting format and routing appropriately.
	 * Routes .clade/.spectra files to processCladeFile() and FASTA/FASTQ to processFastaFile().
	 * @param ff Input file format descriptor
	 * @param tsw Unified output writer for results
	 * @return Number of sequences successfully processed
	 */
	private long process_inner(FileFormat ff, TextStreamWriter tsw){
		assert(ff != null) : "FileFormat cannot be null";
		if(verbose){System.err.println("[" + new java.util.Date() + "] process_inner() starting for " + ff.name());}

		// Check file format and route to appropriate processing method
		if (ff.clade()) {
			return processCladeFile(ff, tsw);
		} else {
			return processFastaFile(ff, tsw);
		}
	}

	/**
	 * Processes .clade/.spectra files by loading pre-computed clades directly.
	 * Uses CladeLoader to read clade objects and sends them in batches to the server.
	 * @param ff Input file format descriptor for .clade/.spectra file
	 * @param tsw Unified output writer for results
	 * @return Number of clades successfully processed
	 */
	private long processCladeFile(FileFormat ff, TextStreamWriter tsw){
		assert(ff != null) : "FileFormat cannot be null";
		assert(ff.clade()) : "File format must be .clade or .spectra: " + ff.name();
		if(verbose){System.err.println("[" + new java.util.Date() + "] processCladeFile() starting for " + ff.name());}

		//Load clades directly from clade file
		ArrayList<Clade> allClades = CladeLoader.loadCladesFromClade(ff);
		assert(allClades != null) : "CladeLoader returned null for " + ff.name();
		if(verbose){System.err.println("[" + new java.util.Date() + "] Loaded " + allClades.size() + " clades from " + ff.name());}

		//Send clades in batches
		long cladesProcessed = 0;
		ArrayList<Clade> batch = new ArrayList<Clade>();

		for(Clade clade : allClades){
			batch.add(clade);
			cladesProcessed++;

			//Send batch if buffer is full
			if(batch.size() >= MAX_CLADES_PER_BATCH){
				if(verbose){System.err.println("[" + new java.util.Date() + "] Batch full with " + batch.size() + " clades, sending to server");}
				sendAndPrint(batch, tsw);
				batch.clear();
			}
		}

		//Send any remaining clades
		if(!batch.isEmpty()){
			if(verbose){System.err.println("[" + new java.util.Date() + "] Sending final batch of " + batch.size() + " clades");}
			sendAndPrint(batch, tsw);
		}

		if(verbose){outstream.println("Processed " + cladesProcessed + " clades from " + ff.name());}
		return cladesProcessed;
	}

	/**
	 * Processes FASTA/FASTQ files by reading sequences and organizing them into clades.
	 * Supports both per-contig mode (each sequence becomes separate clade) and aggregation
	 * mode (all sequences combined into single clade). Handles batching to prevent memory
	 * overflow and maintains detailed progress tracking.
	 * @param ff Input file format descriptor for FASTA/FASTQ file
	 * @param tsw Unified output writer for results
	 * @return Number of sequences successfully processed
	 */
	private long processFastaFile(FileFormat ff, TextStreamWriter tsw){
		assert(ff != null) : "FileFormat cannot be null";
		if(verbose){System.err.println("[" + new java.util.Date() + "] processFastaFile() starting for " + ff.name());}

		//Load sequences using standard BBTools Streamer
		final Streamer cris;
		{
			cris=StreamerFactory.getReadInputStream(maxReads, false, ff, null, -1);
			cris.start();
		}
		assert(cris != null) : "Streamer creation failed for " + ff.name();
		ArrayList<Clade> clades=new ArrayList<Clade>();

		//Track progress
		long sequencesProcessed=0;

		{
			ListNum<Read> ln=cris.nextList();
			ArrayList<Read> reads=(ln!=null ? ln.list : null);

			while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning
				for(int idx=0; idx<reads.size(); idx++){
					final Read r=reads.get(idx);
					assert(r != null) : "Null read encountered";
					if(perContig){
						//Process each contig separately
						if(r.bases==null || r.bases.length<minlen){continue;}
						assert(r.bases.length >= minlen) : "Sequence shorter than minimum length: " + r.bases.length + " < " + minlen;

						Clade clade=new Clade(0, 0, r.id.replace('\t', ' '));
						assert(clade != null) : "Clade creation failed for " + r.id;
						clade.add(r.bases, null);
						clade.finish();
						clades.add(clade);
						sequencesProcessed++;
						assert(sequencesProcessed > 0) : "Sequence count should be positive";

						//Send batch if buffer is full
						if(clades.size()>=MAX_CLADES_PER_BATCH){
							assert(clades.size() <= MAX_CLADES_PER_BATCH) : "Clade batch size exceeded maximum: " + clades.size() + " > " + MAX_CLADES_PER_BATCH;
							if(verbose){System.err.println("[" + new java.util.Date() + "] Batch full with " + clades.size() + " clades, sending to server");}
							sendAndPrint(clades, tsw);
							clades.clear();
							assert(clades.isEmpty()) : "Clade list should be empty after clearing";
						}
					}else{
						//Accumulate all sequences into one clade
						if(clades.isEmpty()){
							clades.add(new Clade(0, 0, ff.simpleName()));
							assert(!clades.isEmpty()) : "Clade list should not be empty after adding";
						}
						assert(clades.size() == 1) : "Single-sequence mode should have exactly one clade: " + clades.size();
						Clade clade=clades.get(0);
						assert(clade != null) : "Null clade in single-sequence mode";
						clade.add(r.bases, null);
						sequencesProcessed++;
					}
				}
				ln=cris.nextList();
				reads=(ln!=null ? ln.list : null);
			}
		}

		//Finish any accumulated clade
		if(!perContig && !clades.isEmpty()){
			Clade clade=clades.get(0);
			clade.finish();
		}

		//Send any remaining clades
		if(!clades.isEmpty()){
			if(verbose){System.err.println("[" + new java.util.Date() + "] Sending final batch of " + clades.size() + " clades");}
			sendAndPrint(clades, tsw);
		}

		ReadWrite.closeStream(cris);

		if(verbose){outstream.println("Processed "+sequencesProcessed+" sequences from "+ff.name());}

		return sequencesProcessed;
	}
	
	/**
	 * Transmits a batch of clades to the remote server and processes the response.
	 * Constructs the request message with all configuration parameters, handles server
	 * communication with comprehensive error checking, and routes the response through
	 * the unified output system. Includes detailed timing and debugging information.
	 * @param clades List of clades to transmit
	 * @param tsw Unified output writer for server response
	 */
	private void sendAndPrint(ArrayList<Clade> clades, TextStreamWriter tsw) {
		if(structuredResponses!=null){
			appendStructured(structuredResponses, clades, address, structuredOptions());
			return;
		}
		String s=sendClades(clades);
		//Write response to unified output
		if(tsw!=null) {tsw.print(s);}
	}
	
	private CladeContext structuredOptions(){
		final CladeContext options=new CladeContext();
		options.hits=hits;
		options.banSelf=banSelf;
		options.useSsuIndex=useSsuIndex;
		return options;
	}

	static QuickCladeResult sendStructured(Collection<Clade> clades, String address, CladeContext options){
		final StructuredResponses responses=new StructuredResponses();
		appendStructured(responses, clades, address, options);
		return responses.result();
	}

	private static void appendStructured(StructuredResponses all, Collection<Clade> clades, String address,
			CladeContext options){
		final ArrayList<Clade> batch=new ArrayList<>(MAX_CLADES_PER_BATCH);
		for(Clade clade : clades){
			batch.add(clade);
			if(batch.size()==MAX_CLADES_PER_BATCH){
				all.append(requestStructured(batch, address, options), batch.size());
				batch.clear();
			}
		}
		if(!batch.isEmpty() || clades.isEmpty()){
			all.append(requestStructured(batch, address, options), batch.size());
		}
	}

	private static QuickCladeResult requestStructured(Collection<Clade> batch, String address, CladeContext options){
		final ByteBuilder body=new ByteBuilder();
		body.append("format=json/hits=").append(options.hits).append("/caprecords=").append(options.caprecords).append('/');
		if(options.banSelf){body.append("banself=t/");}
		if(!options.useSsuIndex){body.append("ssuindex=f/");}
		body.nl();
		for(Clade clade : batch){clade.toBytes(body, true);}
		if(body.length()>=100000000){throw new IllegalArgumentException("Structured QuickClade message is too large");}
		final StringNum response=sendAndReceive(body.toBytes(), address==null ? defaultAddress : address);
		if(response==null || response.n<200 || response.n>=300){
			throw new IllegalStateException("Structured QuickClade request failed"+
					(response==null ? "" : " (HTTP "+response.n+"): "+response.s));
		}
		return QuickCladeCodec.decodeJson(response.s);
	}

	private static final class StructuredResponses {
		void append(QuickCladeResult batch, int expected){
			if(reference==null){reference=batch.reference;}
			else if(!reference.equals(batch.reference)){
				throw new IllegalStateException("QuickClade reference changed between response batches");
			}
			if(batch.queries.size()!=expected){throw new IllegalStateException("QuickClade omitted query results");}
			int ordinal=1;
			for(QuickCladeResult.Query query : batch.queries){
				if(query.ordinal!=ordinal++){throw new IllegalStateException("QuickClade returned queries out of order");}
				queries.add(query.withOrdinal(queries.size()+1));
			}
		}
		QuickCladeResult result(){return new QuickCladeResult(reference, queries);}

		private QuickCladeResult.Reference reference;
		private final ArrayList<QuickCladeResult.Query> queries=new ArrayList<>();
	}

	public static boolean sendAndLabel(List<Clade> clades) {
		String response=sendClades(clades, null, true, 1, false, false, 1, false, 1);
		ArrayList<Comparison> comps=null;
		try{
			comps=SendClade.responseToComparisons(response);
			assert(comps.size()==clades.size());
			for(int i=0; i<clades.size(); i++) {
				Clade clade=clades.get(i);
				Comparison comp=comps.get(i);
				if(clade!=null && comp!=null) {
					clade.name=comp.ref.name;
					clade.taxID=comp.ref.taxID;
					clade.lineage=comp.ref.lineage;
				}
			}
		}catch(Throwable e){
			e.printStackTrace();
			return false;
		}
		return true;
	}
	
	public static ArrayList<Comparison> responseToComparisons(String s) {
		//[clade/Comparison#001 CLOSURE] This is the sole live caller of the column-coupled Comparison(String,lp)
		//parser (the CladeSearcher serverMode call is commented out). It is SAFE today on THREE agreeing facts:
		//(1) the server PINS appendResultMachine(printQTID=false) (CladeServer.formatResults), (2) the only live
		//caller of THIS method, sendAndLabel, requests printQTID=false, and (3) SendClade's own oneline header is
		//machineHeader(false). So the row layout the parser sees is always the no-QTID layout it assumes -> no
		//misparse. RESIDUAL (latent LOW, documented): the parser does NOT negotiate/inspect a header -- it assumes
		//the printQTID=false column set. A FUTURE caller feeding it printQTID=true output would misparse by one
		//column. Also: s==null (sendClades can return null) -> s.split NPEs here; the sole caller sendAndLabel
		//catches Throwable so it surfaces as 'return false', but this public method is not null-safe on its own.
		//Note: only the FIRST result line per #Query is parsed (the while-loop skips the rest) -- correct for
		//sendAndLabel (hits=1), but a multi-hit response would keep only the best hit per query.
		String[] lines=s.split("\n");
		ArrayList<Comparison> list=new ArrayList<Comparison>(lines.length/2+1);
		LineParserS1 lp=new LineParserS1('\t');
		for(int i=0; i<lines.length; i++) {
			String a=lines[i];
			if(!a.startsWith("#Query")){continue;}
			Comparison c=null;
			if(i+1<lines.length && !lines[i+1].startsWith("#Query")) {
				c=new Comparison(lines[i+1], lp);
				i++;
				while(i+1<lines.length && !lines[i+1].startsWith("#Query")){i++;}
			}
			list.add(c);
		}
		return list;
	}
	
	private String sendClades(Collection<Clade> clades) {
		return sendClades(clades, address, oneline, hits,
			printQTID, banSelf, heapSize, verbose, Integer.MAX_VALUE, useSsuIndex);
	}

	/**
	 * Transmits a batch of clades to the remote server and processes the response.
	 * Constructs the request message with all configuration parameters, handles server
	 * communication with comprehensive error checking, and routes the response through
	 * the unified output system. Includes detailed timing and debugging information.
	 * @param clades List of clades to transmit
	 * @param tsw Unified output writer for server response
	 */
	public static String sendClades(Collection<Clade> clades, String address, boolean oneline, int hits,
			boolean printQTID, boolean banSelf, int heapSize, boolean verbose, int caprecords){
		return sendClades(clades, address, oneline, hits, printQTID, banSelf, heapSize, verbose,
			caprecords, CladeIndex.USE_SSU_INDEX && Clade.callSSU);
	}

	static String sendClades(Collection<Clade> clades, String address, boolean oneline, int hits,
			boolean printQTID, boolean banSelf, int heapSize, boolean verbose, int caprecords, boolean useSsuIndex){
			if(clades.size()<=MAX_CLADES_PER_BATCH) {
				return sendBatch(clades, address, oneline, hits,
					printQTID, banSelf, heapSize, verbose, caprecords, useSsuIndex);
			}
			StringBuilder sb=new StringBuilder();
			ArrayList<Clade> temp=new ArrayList<Clade>(MAX_CLADES_PER_BATCH);
			for(Clade c : clades) {
				temp.add(c);
				if(temp.size()>=MAX_CLADES_PER_BATCH) {
					String s=sendBatch(temp, address, oneline, hits,
						printQTID, banSelf, heapSize, verbose, caprecords, useSsuIndex);
					sb.append(s);
					temp.clear();
				}
			}
			if(temp.size()>0) {
				String s=sendBatch(temp, address, oneline, hits,
					printQTID, banSelf, heapSize, verbose, caprecords, useSsuIndex);
				sb.append(s);
				temp.clear();
			}
			return sb.toString();
	}
	
	private String sendBatch(Collection<Clade> clades) {
		return sendBatch(clades, null, oneline, hits,
			printQTID, banSelf, heapSize, verbose, Integer.MAX_VALUE, useSsuIndex);
	}

	/**
	 * Transmits a batch of clades to the remote server and processes the response.
	 * Constructs the request message with all configuration parameters, handles server
	 * communication with comprehensive error checking, and routes the response through
	 * the unified output system. Includes detailed timing and debugging information.
	 * @param clades List of clades to transmit
	 * @param tsw Unified output writer for server response
	 */
	private static String sendBatch(Collection<Clade> clades, String address, boolean oneline, int hits,
			boolean printQTID, boolean banSelf, int heapSize, boolean verbose, int caprecords, boolean useSsuIndex){
		if(clades==null || clades.isEmpty()){return null;}
		assert(clades.size()<=MAX_CLADES_PER_BATCH) : clades.size()+">"+MAX_CLADES_PER_BATCH;
		if(verbose){System.err.println("[" + new java.util.Date() + "] sendClades() called with " + clades.size() + " clades");}
		if(address==null) {address=defaultAddress;}

		//Send to server
		Timer t=new Timer();
		byte[] message=toMessage(clades, oneline, hits, printQTID, banSelf, heapSize, caprecords, false, useSsuIndex);
		if(verbose){
			t.stopAndStart("toMessage bytes: "+message.length+", time:");
			System.err.println("[" + new java.util.Date() + "] Sending " + clades.size() + " clades (" + message.length + " bytes) to " + address);
			if(message.length < 500) {
				System.err.println("[" + new java.util.Date() + "] Message content: " + new String(message));
			}
			System.err.println("Sending "+clades.size()+" clades ("+message.length+" bytes) to "+address);
		}
		String response=sendMessage(message, address, verbose);
		if(verbose) {t.stopAndStart("sendClades time:");}
		return response;
	}

	/**
	 * Transmits a batch of clades to the remote server and processes the response.
	 * Constructs the request message with all configuration parameters, handles server
	 * communication with comprehensive error checking, and routes the response through
	 * the unified output system. Includes detailed timing and debugging information.
	 * @param clades List of clades to transmit
	 * @param tsw Unified output writer for server response
	 */
	public static byte[] toMessage(Collection<Clade> clades, boolean oneline, int hits,
			boolean printQTID, boolean banSelf, int heapSize, int caprecords){
		return toMessage(clades, oneline, hits, printQTID, banSelf, heapSize, caprecords, false);
	}

	/**
	 * Serializes clades and request options for CladeServer.
	 * @param clades Finished Clade queries to send
	 * @param oneline True for machine output, false for human output
	 * @param hits Result rows to display per query
	 * @param printQTID True to request query taxid columns
	 * @param banSelf True to suppress self hits
	 * @param heapSize Legacy spectra heap search depth
	 * @param caprecords Hard cap on returned rows
	 * @param normalSearch True to request normal QueryResult reranking
	 * @return Serialized request body
	 */
	public static byte[] toMessage(Collection<Clade> clades, boolean oneline, int hits,
			boolean printQTID, boolean banSelf, int heapSize, int caprecords, boolean normalSearch){
		return toMessage(clades, oneline, hits, printQTID, banSelf, heapSize, caprecords,
			normalSearch, CladeIndex.USE_SSU_INDEX && Clade.callSSU);
	}

	static byte[] toMessage(Collection<Clade> clades, boolean oneline, int hits, boolean printQTID,
			boolean banSelf, int heapSize, int caprecords, boolean normalSearch, boolean useSsuIndex){
		if(clades==null || clades.isEmpty()){return null;}
		//Build message
		ByteBuilder bb=new ByteBuilder();

		//Add parameters
		bb.append("format=").append(oneline ? "oneline" : "human").append('/');
		bb.append("hits=").append(hits).append('/');
		if(printQTID){bb.append("printqtid=t/");}//[clade/SendClade#001 DOC] non-functional end-to-end: the server parses but IGNORES printqtid (CladeServer#001), and SendClade's own header hardcodes machineHeader(false) -> printqtid=t has no effect on output. Flag Brian/Chloe.
		if(banSelf){bb.append("banself=t/");}
		bb.append("heap=").append(heapSize).append('/');
		if(caprecords<Integer.MAX_VALUE){bb.append("caprecords=").append(caprecords).append('/');}
		if(normalSearch){bb.append("normalsearch=t/");}
		if(!useSsuIndex){bb.append("ssuindex=f/");}
		bb.append('\n');

		//Add clades
		for(Clade clade : clades){clade.toBytes(bb);}

		//Send to server
		byte[] message=bb.toBytes();
		assert(message != null) : "Message creation failed";
		assert(message.length > 0) : "Empty message created";
		assert(message.length < 100000000) : "Message too large: " + message.length + " bytes";
		return message;
	}

	/**
	 * Requires and strips the normal-search ACK that prevents new clients from silently
	 * accepting legacy first-hit output from old QuickClade servers.
	 * @param response Raw QuickClade normal-search response
	 * @return Response body with NORMAL_SEARCH_ACK removed
	 */
	public static String requireNormalAck(String response){
		if(response==null){throw new IllegalArgumentException("Missing QuickClade normal-search response");}
		if(response.startsWith(NORMAL_SEARCH_ACK+"\n")){
			return response.substring(NORMAL_SEARCH_ACK.length()+1);
		}else if(response.startsWith(NORMAL_SEARCH_ACK+"\r\n")){
			return response.substring(NORMAL_SEARCH_ACK.length()+2);
		}
		throw new IllegalArgumentException("QuickClade server did not acknowledge normalsearch=t");
	}

	/**
	 * Transmits a batch of clades to the remote server and processes the response.
	 * Constructs the request message with all configuration parameters, handles server
	 * communication with comprehensive error checking, and routes the response through
	 * the unified output system. Includes detailed timing and debugging information.
	 * @param clades List of clades to transmit
	 * @param tsw Unified output writer for server response
	 */
	public static String sendMessage(byte[] message, String address, boolean verbose){
		if(message==null || message.length==0){return null;}
		if(verbose){System.err.println("[" + new java.util.Date() + "] sendClades() called with " + message.length + " bytes");}
		if(address==null) {address=defaultAddress;}

		try{
			if(verbose){System.err.println("[" + new java.util.Date() + "] Calling ServerTools.sendAndReceive()");}
//			assert(false) : new String(message);
			Timer sendTimer=new Timer();
			StringNum result=sendAndReceive(message, address);
			assert(result != null) : "Server returned null result";
			assert(result.n >= 100 && result.n < 600) : "Invalid HTTP status code: " + result.n;
			sendTimer.stop();
			long sendTime=sendTimer.elapsed;
			assert(sendTime >= 0) : "Invalid timing measurement: " + sendTime;
			if(verbose){
				System.err.println("[" + new java.util.Date() + "] Server responded in " + (sendTime/1000000) + "ms with code " + result.n);
				System.err.println("[" + new java.util.Date() + "] Response length: " + (result.s != null ? result.s.length() : 0) + " chars");
				if(result.s != null && result.s.length() < 500) {
					System.err.println("[" + new java.util.Date() + "] Response: " + result.s);
				}
			}
			if(!ServerTools.suppressErrors && (result.n<200 || result.n>299)){
				System.err.println("ERROR: Server returned code "+result.n+" and this message:\n"+result.s);
				KillSwitch.kill();
			}
			return result.s;
		}catch(Exception e){
			if(verbose){
				System.err.println("[" + new java.util.Date() + "] ERROR in sendClades: " + e.getMessage());
				System.err.println("[" + new java.util.Date() + "] Stack trace:");
			}
			e.printStackTrace();
		}
		return null;
	}
	
	/** Queries the server for the bucket count of its loaded DDL sketch database, via the
	 *  //BucketSize side channel (the server also exposes GET /bucketsize). Lets a client build
	 *  query sketches at a matching-or-larger resolution: the server cannot upsize an undersized
	 *  query sketch, so it rejects one built below its bucket count. Returns the server's bucket
	 *  count, or -1 if the server could not be reached, lacks the endpoint, or did not return a
	 *  positive integer. Deliberately does NOT go through sendMessage(): a non-2xx there triggers
	 *  KillSwitch.kill(), which would make server mode unusable against any server that predates
	 *  this endpoint. Here a missing endpoint (404) or any error just yields -1 -> caller falls back. */
	public static int queryBucketSize(String address){
		if(address==null){address=defaultAddress;}
		try{
			StringNum result=ServerTools.sendAndReceive("//BucketSize\n".getBytes(), address);
			if(result==null || result.n<200 || result.n>299 || result.s==null){return -1;}
			int b=Integer.parseInt(result.s.trim());
			return b>0 ? b : -1;
		}catch(Exception e){return -1;}
	}

	private static StringNum sendAndReceive(byte[] message, String address) {
		StringNum sn=null;
//		assert(false) : "'"+new String(message)+"'";
		if(sync) {
			synchronized(SendSketch.class) {
				sn=ServerTools.sendAndReceive(message, address);
			}
		}else {
			//CLEVER [verified in-file]: lock-free concurrency throttle (mirrors SendSketch) -- acquire-or-backoff:
			//addAndGet(1); if the result exceeds maxConcurrency, undo (-1) and sleep, else keep the slot. A transient
			//overshoot is immediately corrected by the -1, so at most maxConcurrency requests are ever inside
			//ServerTools.sendAndReceive at once; the matching addAndGet(-1) after the send releases the slot. Bounds
			//open connections to the JGI server without a lock. (Paired with MAX_CLADES_PER_BATCH, which bounds
			//per-request message size -- 100 clades ~<15MB with 32k-bucket sketches, well under toMessage's 100MB cap.)
			while(concurrency.addAndGet(1)>maxConcurrency) {
				concurrency.addAndGet(-1);
				try{Thread.sleep(20);}
				catch(InterruptedException e){}
			}
			try{sn=ServerTools.sendAndReceive(message, address);}
			finally{
				// URI/request construction can throw before ServerTools catches I/O
				// failures. Never strand a slot and deadlock later batch requests.
				concurrency.addAndGet(-1);
			}
		}
		return sn;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Primary input files */
	private ArrayList<String> in=new ArrayList<String>();
	/** Output file name */
	private String out1=null;
	/** Output file format */
	private FileFormat ffout=null;

	/** Server address */
	private String address=defaultAddress;
	/** Use local server */
	private boolean local=false;

	/** Process each contig separately */
	private boolean perContig=false;
	/** Print in one-line format */
	private boolean oneline=false;
	private int structuredFormat;
	private StructuredResponses structuredResponses;
	/** Number of hits to return */
	private int hits=1;
	/** Heap size for comparisons */
	private int heapSize=1;
	/** Minimum contig length */
	private int minlen=0;
	/** Use multithreaded loading for all files before sending */
	private boolean mtload=true;
	/** Use multithreaded loading within each file */
	private boolean sfload=true;
	/** Maximum reads to process */
	private long maxReads=-1;

	/** Print query TaxID */
	private boolean printQTID=false;
	/** Ban self-matches */
	private boolean banSelf=false;
	private boolean useSsuIndex=true;
	
	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Primary output stream */
	private final PrintStream outstream;

	/** True if an error was encountered */
	private boolean errorState=false;
	/** Overwrite existing output files */
	private boolean overwrite=false;
	/** Append to existing output files */
	private boolean append=false;

	/** Display verbose output */
	private boolean verbose=false;
	
	private static AtomicInteger concurrency=new AtomicInteger(0);
	public static boolean sync=false;
	public static int maxConcurrency=8;

	/** Default server address */
	static final String defaultAddress="https://bbmapservers.jgi.doe.gov/quickclade";
	public static final String NORMAL_SEARCH_ACK="#QuickCladeNormalSearch";
	/** Local server address */
	private static final String localAddress="http://localhost:5002";
	/** Maximum clades to send in one batch.  Reduced 4000->100 [clade/SendClade#002]: 4000 predates attaching
	 * 32k-bucket DDL sketches, which make each whole-genome clade serialize to ~64-135KB.  At 4000 the batch is
	 * bounded by COUNT but toMessage() caps the message at 100MB of BYTES, so large clades overflow it (827
	 * whole-genome clades = 111,731,689 bytes in one batch -> AssertionError "Message too large").  100 clades
	 * keeps a batch ~<15MB, well under the cap, regardless of the count limit. */
	private static final int MAX_CLADES_PER_BATCH=100;

}
