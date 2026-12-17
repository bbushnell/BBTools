package jgi;

import java.io.File;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Collection;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.Map.Entry;
import java.util.regex.Pattern;

import barcode.Barcode;
import barcode.BarcodeCounter;
import barcode.BarcodeStats;
import barcode.PCRMatrix;
import dna.AminoAcid;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import hiseq.IlluminaHeaderParser2;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.BufferedMultiCros;
import stream.ConcurrentReadInputStream;
import stream.ConcurrentReadOutputStream;
import stream.FASTQ;
import stream.FastaReadInputStream;
import stream.Read;
import stream.SamLine;
import structures.ByteBuilder;
import structures.ListNum;
import tracker.ReadStats;

/**
 * Demultiplexes reads into named outputs, for example when splitting Illumina NovaSeq runs.
 * This class is designed to handle very large numbers of output files. The default writer retires and
 * reopens matched destinations as needed.
 * For a matched pair, the first read carries the assigned output name in
 * {@link Read#obj} for both mates. A matched unpaired read carries its assigned output name there.
 * The default writer substitutes that name for the first {@code %} in each matched
 * output pattern. The {@code streams} option limits its active matched destinations.
 * Twin-file output uses a separate file for each mate of a destination.
 * Separate quality-file output ({@code qfout}/{@code qfout2}) is unsupported.
 * Use FASTQ output to retain quality scores.
 *
 * @author Brian Bushnell
 * @date May 1, 2019
 *
 */
public class DemuxByName2{

	/**
	 * Runs demultiplexing after capturing selected shared buffer, compression and quality
	 * settings. Restores those captured settings on normal and exceptional exits.
	 * Then closes owned diagnostics for a successfully constructed instance through
	 * Shared.closeStream; failed construction cleans its own adopted diagnostics.
	 * Borrowed System streams remain open.
	 * @param args Command-line options and supported positional input
	 */
	public static void main(String[] args){
		//Capture values of static variables that might be modified in case this is called by another class.
		final int oldCap=Shared.numBuffers(), oldZipThreads=ReadWrite.MAX_ZIP_THREADS(), oldZl=ReadWrite.ZIPLEVEL;

		//External compressor selection
		final boolean oldPigz=ReadWrite.USE_PIGZ, oldUnpigz=ReadWrite.USE_UNPIGZ;
		final boolean oldBgzip=ReadWrite.USE_BGZIP, oldPreferBgzip=ReadWrite.PREFER_BGZIP;

		//Save the caller's quality-change setting for restoration.
		final boolean oldCQ=Read.CHANGE_QUALITY;

		//Create and start a timer, for statistics
		Timer t=new Timer();

		DemuxByName2 demultiplexer=null;
		try{
			//Create the demultiplexer object and process all data.
			demultiplexer=new DemuxByName2(args);
			demultiplexer.process(t);
		}finally{
			//Restore captured settings even when construction or processing fails.
			Shared.setBuffers(oldCap);
			ReadWrite.ZIPLEVEL=oldZl;
			ReadWrite.USE_PIGZ=oldPigz;
			ReadWrite.USE_BGZIP=oldBgzip;
			ReadWrite.PREFER_BGZIP=oldPreferBgzip;
			ReadWrite.USE_UNPIGZ=oldUnpigz;
			ReadWrite.setZipThreads(oldZipThreads);
			Read.CHANGE_QUALITY=oldCQ;
			//The constructor owns cleanup until it returns an instance.
			if(demultiplexer!=null){Shared.closeStream(demultiplexer.outstream);}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Preprocesses arguments, adopts diagnostics and applies shared I/O defaults.
	 * Parses options and quality settings, retains input/output fields, invokes the
	 * barcode setup hook and validates file patterns before building input descriptors.
	 * Derives barcode and shared-SAM-header settings from the input, prepares mode/name
	 * state, and requests assignment-map output when configured. Barcode operations
	 * are delegated to the existing helpers. After adopting diagnostics, closes owned
	 * output if later setup fails; PreParser retains ownership until its constructor returns.
	 * @param args Command-line options and supported positional input
	 * @throws IllegalArgumentException If separate quality-file output is requested
	 */
	public DemuxByName2(String[] args){
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

		boolean constructed=false;
		try{
			//Set some static variables
			Shared.capBuffers(4);
			ReadWrite.USE_PIGZ=true;
			ReadWrite.USE_UNPIGZ=true;
			ReadWrite.setZipThreads(Shared.threads());
			if(ReadWrite.MAX_ZIP_THREADS()>=8){
				ReadWrite.setZipThreadMult(8f/ReadWrite.MAX_ZIP_THREADS());
			}
			SamLine.SET_FROM_OK=true;

			//Reduce default compression level to increase speed. Start at level 2 before parsing options.
			//ReadWrite can request level 4 for pigz or external bgzip when level changes
			//are allowed, the level is 1 through 3, and at least four compressor threads are selected.
			ReadWrite.ZIPLEVEL=2;
			//Preserve input quality values by default by disabling Read quality adjustment.
			Read.CHANGE_QUALITY=false;

			{//Argument-parsing block

				//Parse arguments
				final Parser parser=parse(args);

				//Apply parsed quality settings.
				Parser.processQuality();

				maxReads=parser.maxReads;

				overwrite=ReadStats.overwrite=parser.overwrite;
				append=ReadStats.append=parser.append;
				setInterleaved=parser.setInterleaved;
				trackCardinality=parser.loglog;

				in1=parser.in1;
				in2=parser.in2;
				qfin1=parser.qfin1;
				qfin2=parser.qfin2;

				out1=parser.out1;
				out2=parser.out2;
				qfout1=parser.qfout1;
				qfout2=parser.qfout2;

				extin=parser.extin;
				extout=parser.extout;
			}

			PCRMatrix.postParseStatic();

			//Ensure the input and output files are specified correctly
			validate();

			//Create FileFormat objects for input files
			ffin1=FileFormat.testInput(in1, FileFormat.FASTQ, extin, true, true);
			ffin2=FileFormat.testInput(in2, FileFormat.FASTQ, extin, true, true);

			if(useMatrix || mode==BARCODE_MODE){
				barcodeDelimiter=ffin1.barcodeDelimiter();
				barcodeLength1=ffin1.barcodeLength(1);
				barcodeLength2=ffin1.barcodeLength(2);
			}

			//Enable shared-header handling for matched SAM/BAM output.
			if(ffin1!=null && out1!=null && ffin1.samOrBam()){
				useSharedHeader=FileFormat.isSamOrBamFile(out1);
			}

			//Set up data structures
			handleModeAndNames();
			if(mapOut!=null){BarcodeCounter.writeAssignmentMap(assignmentMap, mapOut, overwrite, append);}
			constructed=true;
		}finally{
			if(!constructed){Shared.closeStream(outstream);}
		}
	}

	/**
	 * Scans arguments in order, recognizing local aliases before delegated options.
	 * Otherwise tries PCRMatrix, BufferedMultiCros and Parser handlers in that order,
	 * then accepts args[0] as input if in1 is unset and that token looks like input.
	 * Local and delegated options may change instance or shared state. Unknown tokens
	 * print diagnostics and fail an assertion when assertions are enabled.
	 * @param args Preprocessed arguments to scan
	 * @return Parser carrying the common settings retained by the constructor
	 */
	private Parser parse(final String[] args){
		//Handles parsing of common flags
		Parser parser=new Parser();
		parser.overwrite=overwrite;

		//Handles parsing of flags specific to this program
		for(int i=0; i<args.length; i++){//Parsing loop
			String arg=args[i];
			String[] split=arg.split("=");//TODO: Probable bug (JGI-374) - other named filename options can still lose text after '='.
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
				BufferedMultiCros.verbose=verbose;
			}else if(a.equals("verbosemcros")){
				BufferedMultiCros.verbose=Parse.parseBoolean(b);
			}else if(a.equals("names") || a.equals("name") || a.equals("affixes") || a.equals("expected")){
				if(b!=null){
					String[] x=b.split(",");
					for(String s : x){
						assignmentMap.put(s, s);
					}
				}
			}else if(a.equals("chrom") || a.equals("chrommode") || a.equals("scaffold")){
				if(Parse.parseBoolean(b)){mode=CHROM_MODE;}
			}else if(a.equals("substringmode") || a.equals("substring")){
				if(Parse.parseBoolean(b)){mode=SUBSTRING_MODE;}
			}else if(a.equals("barcode") || a.equals("barcodemode") || a.equals("index")){
				if(Parse.parseBoolean(b)){mode=BARCODE_MODE;}
			}else if(a.equals("tile")){
				if(Parse.parseBoolean(b)){mode=TILE_MODE;}
			}else if(a.equals("perheader") || a.equals("persequence") || a.equals("header") || a.equals("headermode")){
				if(Parse.parseBoolean(b)){mode=HEADER_MODE;}
			}else if(a.equals("affix") || a.equals("affixmode")){
				if(Parse.parseBoolean(b)){mode=AFFIX_MODE;}
			}else if(a.equals("pcr") || a.equals("pcrmode") || a.equals("probability") || a.equals("prob")){
				useMatrix=Parse.parseBoolean(b);
			}else if(a.equals("hdistsum") || a.equals("pairhdist") || a.equals("hdistpair") || a.equals("sumhdist")){
				hdistSum=Parse.parseBoolean(b);
				PCRMatrix.parseStatic(arg, a, b);
			}else if(a.equals("delimiter")){
				delimiter=Parse.parseSymbol(b);
				if(delimiter!=null && mode==AFFIX_MODE){mode=DELIMITER_MODE;}
			}else if(a.equals("prefixmode") || a.equals("prefix") || a.equals("pm")){
				prefixMode=Parse.parseBoolean(b);
			}else if(a.equals("suffixmode") || a.equals("suffix") || a.equals("sm")){
				prefixMode=!Parse.parseBoolean(b);
			}else if(a.equals("column")){
				column=Integer.parseInt(b);
				assert(column>0 || column==-1) : "Column is 1-based; must be 1+ or else -1 to disable.";
				column--;
			}else if(a.equalsIgnoreCase("length") || a.equalsIgnoreCase("len") || a.equalsIgnoreCase("affixlength") || a.equalsIgnoreCase("affixlen")){
				fixedLength=Integer.parseInt(b); //also set affix mode, perhaps
			}else if(a.equalsIgnoreCase("stats") || a.equalsIgnoreCase("report") || a.equalsIgnoreCase("results")){
				final int eq=arg.indexOf('=');
				stats=(eq>=0 && eq+1<arg.length() ? arg.substring(eq+1) : null);
			}else if(a.equalsIgnoreCase("minreadstodump") || a.equalsIgnoreCase("minreads")){
				minReadsToDump=Parse.parseKMG(b);
			}else if(a.equalsIgnoreCase("printRetireTime")){
				printRetireTime=Parse.parseBoolean(b);
			}else if(a.equals("hdist") || a.equals("hamming") ||
					a.equals("hammingdistance") || a.equals("maxhdist")){
				hdist=Integer.parseInt(b);
				PCRMatrix.parseStatic(arg, a, b);
			}else if(a.equals("outu") || a.equals("outu1")){
				final int eq=arg.indexOf('=');
				outu1=(eq>=0 && eq+1<arg.length() ? arg.substring(eq+1) : null);
			}else if(a.equals("outu2")){
				final int eq=arg.indexOf('=');
				outu2=(eq>=0 && eq+1<arg.length() ? arg.substring(eq+1) : null);
			}else if(a.equals("pattern")){
				final int eq=arg.indexOf('=');
				parser.out1=(eq>=0 && eq+1<arg.length() ? arg.substring(eq+1) : null);
			}else if(a.equals("statsonly")){
				statsOnly=Parse.parseBoolean(b);
			}else if(a.equals("remap") || a.equals("replace")){
				remap=Parse.parseRemap(b);
			}else if(a.equals("countsin")){
				countsIn=b;
			}else if(a.equals("countsout")){
				countsOut=b;
			}else if(a.equals("mincount0")){
				minCount0=Long.parseLong(b);
			}else if(a.equals("mincounta")){
				minCountA=Long.parseLong(b);
			}else if(a.equals("mincountr")){
				minCountR=Long.parseLong(b);
			}else if(a.equals("mapin")){
				mapIn=b;
			}else if(a.equals("mapout")){
				mapOut=b;
			}else if(a.equals("rc1") || a.equals("rcindex1")){
				rcIndex1=Parse.parseBoolean(b);
			}else if(a.equals("rc2") || a.equals("rcindex2")){
				rcIndex2=Parse.parseBoolean(b);
			}

			//Old version, allowed more complicated replacements
//			else if(a.equals("replace")){
//				if(b==null){
//					replaceA=replaceB=null;
//				}else{
//					if(b.length()==2){
//						replaceA=b.substring(0, 1);
//						replaceB=b.substring(1);
//					}else{
//						String[] pair=b.split(",");
//						replaceA=Parse.parseSymbol(pair[0]);
//						replaceB=Parse.parseSymbol(pair[1]);
//					}
//				}
//			}

			else if(PCRMatrix.parseStatic(arg, a, b)){
				//Flag was captured by PCRMatrix; do nothing
			}else if(BufferedMultiCros.parseStatic(arg, a, b)){
				//Flag was captured by BufferedMultiCros; do nothing
			}else if(parser.parse(arg, a, b)){
				//Flag was captured by the parser; do nothing
			}else if(parser.in1==null && i==0 && Tools.looksLikeInputStream(arg)){
				parser.in1=arg;
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
			}
		}

		return parser;
	}

	/**
	 * Normalizes paired paths and input interleaving before stream descriptors are built.
	 * Asserts percent placeholders in matched output patterns and rejects separate-quality outputs.
	 * Expands hash placeholders in eligible input, matched and unmatched twin-file names.
	 * Input expansion leaves an existing literal hash-containing filename intact.
	 * Requires in1 and rejects out2 without out1. A second input disables interleaving;
	 * absent an explicit setting, twin matched outputs force interleaving for one input.
	 * Applies matched-output null-string normalization after the pattern assertions and
	 * checks unmatched/statistics output paths. Matched outputs are checked only for
	 * literal input aliases; expanded pattern collisions are not covered here.
	 * Selects the global ByteFile2 default when neither byte-reader mode was forced
	 * and more than two threads are configured.
	 * @throws IllegalArgumentException If separate quality-file output is requested
	 */
	private void validate(){
		//Validate patterns
		assert(out1==null || out1.contains("%")) : "Output filename must contain '%' symbol, which will be replaced by affix.";
		assert(out2==null || out2.contains("%")) : "Output filename must contain '%' symbol, which will be replaced by affix.";
		//JGI-383: neither matched nor unmatched writers receive separate quality paths.
		if(qfout1!=null || qfout2!=null){
			throw new IllegalArgumentException("Separate quality output (qfout/qfout2) is not supported; use FASTQ output to retain qualities.");
		}

		//Perform # replacement for twin files
		if(in1!=null && in2==null && in1.indexOf('#')>-1 && !new File(in1).exists()){
			in2=in1.replace("#", "2");
			in1=in1.replace("#", "1");
		}
		if(out1!=null && out2==null && out1.indexOf('#')>-1){
			out2=out1.replace("#", "2");
			out1=out1.replace("#", "1");
		}
		if(outu1!=null && outu2==null && outu1.indexOf('#')>-1){
			outu2=outu1.replace("#", "2");
			outu1=outu1.replace("#", "1");
		}

		//Disable interleaving if in2 is specified
		if(in2!=null){
			if(FASTQ.FORCE_INTERLEAVED){outstream.println("Reset INTERLEAVED to false because paired input files were specified.");}
			FASTQ.FORCE_INTERLEAVED=FASTQ.TEST_INTERLEAVED=false;
		}

		{//Perform various file validation
			assert(FastaReadInputStream.settingsOK());
			if(in1==null){throw new RuntimeException("Error - at least one input file is required.");}
			if(out1==null && out2!=null){throw new RuntimeException("Error - cannot define out2 without defining out1.");}

			//ByteFile2 is multithreaded; only use it if there are plenty of threads
			if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
				ByteFile.FORCE_MODE_BF2=true;
			}

			//Do some interleaving-detection logic if unspecified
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

			//If the user explicitly used the word "null", change it to null.
			if(out1!=null && out1.equalsIgnoreCase("null")){out1=null;}
			if(out2!=null && out2.equalsIgnoreCase("null")){out2=null;}

			//Ensure output files have no duplicates and can be written
			//Unfortunately, this does not prevent patterns expanding into a matching string
			if(!Tools.testOutputFiles(overwrite, append, false, outu1, outu2, stats)){
				outstream.println((out1==null)+", "+(out2==null)+", "+out1+", "+out2+", "+outu1+", "+outu2+", "+stats);
				throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output files "+out1+", "+out2+", "+outu1+", "+outu2+", "+stats+"\n");
			}

			//JGI-372: reject either literal input alias; expanded patterns can still collide.
			assert(out1==null || (!out1.equalsIgnoreCase(in1) && !out1.equalsIgnoreCase(in2))) : "Input file and output file have same name.";
			assert(out2==null || (!out2.equalsIgnoreCase(in1) && !out2.equalsIgnoreCase(in2))) : "Input file and out2 have the same name; output must not overwrite input reads.";
		}
	}

	/**
	 * Prepares delimiter matching and the assignment state used by getKey and getValue.
	 * Asserts that a configured column has a delimiter and caches character and pattern
	 * forms. A supplied map input takes precedence over explicit names. Without either,
	 * sets assignmentMap null. Loading names and optional matrix setup are
	 * delegated to the barcode helpers.
	 * For mapped affix mode, gathers configured and key lengths in descending order,
	 * selecting fixedLength when only one remains. Outside matrix mode, positive hdist
	 * requires an assignment map and selects shared-distance or split-index mutation.
	 * Populates nameList from the resulting keys, asserts nonempty names for substring mode,
	 * then remaps assignment-map values without changing those keys.
	 */
	private void handleModeAndNames(){
		//For length-1 delimiters, use a char instead of a String
		assert(column<0 || delimiter!=null) : "Column may not be set if there is no delimiter.";
		if(delimiter!=null){
			if(delimiter.length()==1){
				delimiterChar=delimiter.charAt(0);
			}else if(delimiter.length()==2 && delimiter.charAt(0)=='\\'){
				delimiterChar=delimiter.charAt(1);
			}else{
				delimiterChar=0;
			}
			delimiterPattern=Pattern.compile(delimiter);
		}

		int barcodeLength=0;

		//Handle names
		if(mapIn!=null){
			assignmentMap=BarcodeCounter.loadAssignmentMap(mapIn);
		}else if(assignmentMap.isEmpty()){
			assignmentMap=null;
		}else{
			{//Process names, because they can either be literals or filenames at this point
				LinkedHashSet<String> set=new LinkedHashSet<String>(assignmentMap.keySet());
				assignmentMap.clear();
				set=BarcodeStats.loadBarcodeSet(set, (byte)barcodeDelimiter, rcIndex1, rcIndex2, false, mode==BARCODE_MODE || useMatrix);
				for(String key : set){assignmentMap.put(key, key);}
			}
		}

		if(useMatrix){
			pcrMatrix=PCRMatrix.create(barcodeLength1, barcodeLength2, barcodeDelimiter);
			assert(!assignmentMap.isEmpty());
			assert(mapIn==null);
			pcrMatrix.populateExpected(assignmentMap.keySet());
			Timer t=new Timer();
			final Collection<Barcode> counts;

			System.err.print("Counting Barcodes:\t");
			if(countsIn!=null){counts=BarcodeCounter.loadCounts(countsIn, minCount0);}else{
				HashMap<String, Barcode> codeMap=BarcodeCounter.countBarcodes(ffin1, maxReads, PCRMatrix.byTile);
				counts=codeMap.values();
				if(countsOut!=null){BarcodeCounter.writeCounts(counts, minCount0, countsOut, true, overwrite, append);}
			}
			t.stop("");
			t.start();

			pcrMatrix.populateSplitCodes();
			pcrMatrix.initializeData();
			pcrMatrix.refine(counts, minCountR);
//			pcrMatrix.verbose=true;
			assignmentMap=pcrMatrix.makeAssignmentMap(counts, minCountA);
			pcrMatrix=null;
			t.stop("Assignment Time:\t\t");
		}

		//Handle affix lengths
		if(mode==AFFIX_MODE && assignmentMap!=null){

			{//Find the lengths of all names to fill the lengthArray array
				BitSet bs=new BitSet();//A set of observed affix lengths

				//Add the fixed affix length, if present
				if(fixedLength>0){bs.set(fixedLength);}

				//Add the lengths of everything in the names set
				for(String s : assignmentMap.keySet()){bs.set(s.length());}

				//Put the set members into an array for faster access
				lengthArray=new int[bs.cardinality()];
				for(int i=0, bit=-1; i<lengthArray.length; i++){
					bit=bs.nextSetBit(bit+1);
					lengthArray[i]=bit;
				}

				//Sort and reverse so that the lengths are descending
				Arrays.sort(lengthArray);
				Tools.reverseInPlace(lengthArray);
			}

			assert((lengthArray.length>0 && lengthArray[0]>0)) :
				"Must include at least one name, an affix length, or a delimiter.";

			//If there are more than one length, disable the fixedLength mode
			if(lengthArray!=null && lengthArray.length>1){fixedLength=-1;}else if(lengthArray.length==1){
				assert(fixedLength<1 || fixedLength==lengthArray[0]) :
					"\nLength flag ("+fixedLength+") does not match detected name length of "+lengthArray[0]+
					"\nPlease omit the length flag or set it correctly.\n";
				fixedLength=lengthArray[0];
				lengthArray=null;
			}
		}

		//JGI-373: mutation needs an expected-name map even when output names can otherwise be generated.
		if(hdist>0 && assignmentMap==null && !useMatrix){
			throw new RuntimeException("hdist="+hdist+" requires names= or mapin=.");
		}
		if(hdist>0 && assignmentMap.size()>0 && !useMatrix){
			boolean oldMode=false;
			if(oldMode){
				@SuppressWarnings("unused")
				int numMutants=mutate_old(assignmentMap, hdist, outstream);
			}else if(hdistSum){
				mutateUnified(assignmentMap, hdist, outstream);
			}else{
				HashMap<String, String>[] maps=mutateDual(assignmentMap, hdist, barcodeDelimiter, outstream);
				if(maps!=null){
					leftNames=maps[0];
					rightNames=maps[1];
				}
			}
		}

		//Populate name list with keys from the name map
		if(assignmentMap==null && !useMatrix){
			nameList=null;
		}else{
			for(Entry<String, String> e : assignmentMap.entrySet()){
				nameList.add(e.getKey());
			}
		}

		//Ensure there are names in substring mode
		if(mode==SUBSTRING_MODE){
			assert(nameList!=null && !nameList.isEmpty()) :
				"Empty names list is not allowed in substring mode.";
		}

		//Remap destination names in the assignment values, leaving lookup keys unchanged
		if(remap!=null && assignmentMap!=null && !assignmentMap.isEmpty()){
			for(String key : nameList){
				String old=assignmentMap.get(key);
				String value=Tools.remap(remap, old);
				if(!value.equals(old)){assignmentMap.put(key, value);}
			}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------        Inner Methods         ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Starts input and available matched/unmatched writers, routes reads, then calls
	 * cleanup. Writes requested statistics, retaining writer errors. When requested and
	 * a matched writer exists, prints its retirement and creation timings.
	 * Then stops the timer, prints the screen summary and rejects an accumulated errorState.
	 * Unchecked failures before cleanup can bypass stream closure; there is no finally
	 * block around startup or processing.
	 * @param t Running timer stopped before the final screen summary
	 * @throws RuntimeException If the final errorState check reports a failure
	 */
	void process(Timer t){
		//TODO: Probable bug (JGI-380) - later startup or processing failure can leave already-started streams unclosed.
		//Create stream for input reads
		final ConcurrentReadInputStream cris=makeInputStream();

		//Create streams for output reads other than unmatched
		final BufferedMultiCros mcros=makeMatchedOutputStream(cris.paired());

		//Create stream for unmatched output reads
		final ConcurrentReadOutputStream rosu=makeUnmatchedOutputStream();

		//Streams are set up, so process the reads
		processInner(cris, mcros, rosu);
		//At this point processing has finished.

		//Close streams
		cleanup(cris, mcros, rosu);

		//Write statistics to the requested destination.
		if(stats!=null){printReport(mcros);}

		//JGI-381: no writer timing is available when matched output is disabled.
		if(printRetireTime && mcros!=null){
			outstream.println("\n"+mcros.printRetireTime()+mcros.printCreateTime()+"\n");
		}

		//Stop the timer
		t.stop();

		//Print results
		printResultsToScreen(t);

		if(errorState){//Throw for an accumulated processing or output error.
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}

	/**
	 * Creates and starts input from the read descriptors, separate quality-file paths,
	 * maximum-read limit and shared-header setting. Reports paired or unpaired input
	 * after startup for non-SAM/BAM formats. Leaves the returned stream open for processing.
	 * @return Started input stream, which the caller must close
	 */
	private ConcurrentReadInputStream makeInputStream(){
		//Stream for input reads
		final ConcurrentReadInputStream cris=ConcurrentReadInputStream.getReadInputStream(maxReads, useSharedHeader, ffin1, ffin2, qfin1, qfin2);
		if(verbose){outstream.println("Started cris");}
		cris.start();

		//Report whether the input is being processed as paired.
		final boolean paired=cris.paired();
		if(!ffin1.samOrBam()){outstream.println("Input is being processed as "+(paired ? "paired" : "unpaired"));}
		return cris;
	}

	/**
	 * Creates the buffered writer that routes batches by their assigned output names.
	 * Starts the list-routing worker when the {@code threaded} option is enabled.
	 * @param pairedInput Whether the input is paired, used to report interleaved output.
	 * @return Matched writer, or null when no matched output pattern was supplied.
	 */
	private BufferedMultiCros makeMatchedOutputStream(boolean pairedInput){
		//Streams for output reads other than unmatched
		final BufferedMultiCros mcros;
		if(out1!=null){

			mcros=BufferedMultiCros.make(out1, out2, overwrite, append, true, useSharedHeader, FileFormat.FASTQ);

			//Set mcros fields not available in constructor
			mcros.minReadsToDump=minReadsToDump;
			mcros.trackCardinality=trackCardinality;

			//Report output format
			if(pairedInput && out2==null && (in1==null || !ffin1.samOrBam())){
				outstream.println("Writing interleaved.");
			}

			//Start the mcros thread if necessary
			if(mcros.threaded){mcros.start();}
		}else{
			mcros=null;
		}
		return mcros;
	}

	/**
	 * Opens the separate output for reads without an assignment. At shutdown this
	 * writer also receives groups below the configured minimum read count.
	 * @return Started writer, or null when no unmatched output was requested.
	 */
	private ConcurrentReadOutputStream makeUnmatchedOutputStream(){
		//Stream for unmatched output reads
		final ConcurrentReadOutputStream rosu;
		if(outu1!=null){
			//Number of output buffers; does not need to be high since access is single-threaded
			final int buff=4;

			FileFormat ffout1=FileFormat.testOutput(outu1, FileFormat.FASTQ, extout, true, overwrite, append, false);
			FileFormat ffout2=(outu2==null ? null : FileFormat.testOutput(outu2, FileFormat.FASTQ, extout, true, overwrite, append, false));
			rosu=ConcurrentReadOutputStream.getStream(ffout1, ffout2, null, null, buff, null, true);
			rosu.start();
		}else{
			rosu=null;
		}

		return rosu;
	}

	/**
	 * Assigns input reads to destinations and submits each nonempty batch, including a
	 * partial final batch, to an available matched writer. It routes non-null Read.obj values.
	 * Stores non-null assignments in Read.obj; null assignments join the unmatched list
	 * without clearing that field.
	 * Sends unmatched lists to rosu when present. Counts individual reads, including
	 * mates, and their combined bases even when the corresponding writer is absent.
	 * Attempts to return each borrowed handle once, including on a caller exception, without
	 * clearing submitted payloads. Keeps a processing failure primary if return also fails.
	 * Leaves stream closure to the caller.
	 * @param cris Started input stream; Read.obj must be available for destination names
	 * @param mcros Optional matched writer, started if its outer routing is threaded
	 * @param rosu Optional started unmatched writer
	 */
	private void processInner(final ConcurrentReadInputStream cris, final BufferedMultiCros mcros, final ConcurrentReadOutputStream rosu){
		ListNum<Read> ln=null;
		Throwable failure=null;
		try{
			//Fetch the first list
			ln=cris.nextList();
			ArrayList<Read> reads=(ln!=null ? ln.list : null);

			//Ensure pairing seems correct
			if(reads!=null && !reads.isEmpty()){
				Read r=reads.get(0);
				assert((ffin1==null || ffin1.samOrBam()) || (r.mate!=null)==cris.paired());
			}

			//While there are more reads to process...
			while(ln!=null && reads!=null && reads.size()>0){

				//List to accumulate unmatched reads
				ArrayList<Read> unmatched=new ArrayList<Read>();

				//For each read...
				for(Read r : reads){

					//Get the target file identifier
					String name=getValue(r);
					final int pairCount=r.pairCount(), pairLen=r.pairLength();
					if(name!=null){
						//Set the name so that the mcros will send it to the right place
						r.obj=name;
						readsOut+=pairCount;
						basesOut+=pairLen;
					}else{
						//Send it to unmatched
						unmatched.add(r);
						readsUnmatched+=pairCount;
						basesUnmatched+=pairLen;
					}

					readsProcessed+=pairCount;
					basesProcessed+=pairLen;
				}
				if(rosu!=null){rosu.add(unmatched, ln.id);}//Send unmatched reads to rosu
				if(mcros!=null){mcros.add(reads);}//Submit the batch for routing by assigned names.

				//Notify the input stream that the list has been processed
				final ListNum<Read> completed=ln;
				ln=null;//Relinquish this handle before return or the next fetch can throw.
				cris.returnList(completed);

				//Fetch a new list
				ln=cris.nextList();
				reads=(ln!=null ? ln.list : null);
			}

		}catch(Throwable t1){
			failure=t1;
			throw t1;
		}finally{
			if(ln!=null){
				try{
					cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
				}catch(Throwable t2){
					if(failure==null){throw t2;}
					if(failure!=t2){failure.addSuppressed(t2);}
				}
			}
		}
	}

	/**
	 * Closes a supplied matched writer and records its error flag. For a positive
	 * minReadsToDump, passes rosu to its residual-disposal method and subtracts the
	 * residual read/base totals from matched counters without changing unmatched counters.
	 * Then closes the input and unmatched output, joins the output and records reported
	 * errors. Unchecked failures can interrupt this sequence before later streams close.
	 * @param cris Input stream to close after matched output has finished
	 * @param mcros Optional matched writer with no further submissions
	 * @param rosu Optional unmatched writer, kept open until residual handling finishes
	 */
	private void cleanup(final ConcurrentReadInputStream cris, final BufferedMultiCros mcros, final ConcurrentReadOutputStream rosu){
		//Shut down mcros
		if(mcros!=null){
			mcros.close();
			errorState|=mcros.errorState();
		}

		if(minReadsToDump>0 && mcros!=null){
			//Dump the residual reads into the unmatched file
			mcros.dumpResidual(rosu);

			//Adjust statistics to reflect that residuals did not get demultiplexed
			readsOut-=mcros.residualReads;
			basesOut-=mcros.residualBases;
		}

		//errorState|=ReadStats.writeAll(); //Currently unused; allows tracking statistics.

		//Shut down normal streams
		errorState|=ReadWrite.closeStreams(cris, rosu);
	}

	/**
	 * Prints elapsed time, processed read/base totals and rates, matched totals and
	 * readsOut divided by readsProcessed as yield. Uses the accumulated counters
	 * directly, without a special case for a zero processed-read denominator.
	 * Does not print unmatched totals or per-destination counts.
	 * @param t Stopped timer whose elapsed nanoseconds supply the rate denominator
	 */
	private void printResultsToScreen(Timer t){
		//Report statistics to screen
		double rpnano=readsProcessed/(double)(t.elapsed);
		double bpnano=basesProcessed/(double)(t.elapsed);

		outstream.println("Time:               "+t);
		outstream.println("Reads Processed:    "+readsProcessed+" \t"+Tools.format("%.2fk reads/sec", rpnano*1000000));
		outstream.println("Bases Processed:    "+basesProcessed+" \t"+Tools.format("%.2fm bases/sec", bpnano*1000));
		outstream.println("Reads Out:          "+readsOut);
		outstream.println("Bases Out:          "+basesOut);
		outstream.println("Yield:              "+String.format("%.5f", readsOut*1.0/readsProcessed));
	}

	/*--------------------------------------------------------------*/
	/*----------------        Helper Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Legacy recursive mutation path, currently disabled by the local oldMode flag
	 * in handleModeAndNames. Takes a snapshot of map values and inserts recursive
	 * A/C/G/T/N substitutions into the same map, recording keys with conflicting
	 * targets. After insertion, removes colliding keys except names in that value
	 * snapshot, then reports generated and removed counts.
	 * @param names Map to mutate in place
	 * @param hdist Positive recursive Hamming-distance depth
	 * @param outstream Stream for added and collision summaries
	 * @return Generated insertion count minus removed collision count
	 */
	private static int mutate_old(HashMap<String, String> names, int hdist, PrintStream outstream){
		//Put the names in a list for iteration, to prevent concurrent modification of the table
		ArrayList<String> list=new ArrayList<String>(names.size());
		list.addAll(names.values());

		//Number of mutants generated
		int mutants=0;

		//Set of colliding keys to be removed
		final HashSet<String> collisions=new HashSet<String>();

		//Generate the mutants
		for(String name : list){
			mutants+=addMutants_old(name.getBytes(), name, hdist, names, collisions);
		}
		outstream.println("Added "+mutants+" mutants to the initial "+list.size()+" names.");

		//Remove original keys from collisions so that it only contains mutants
		collisions.removeAll(list);

		int removed=0;
		if(!collisions.isEmpty()){//Remove colliding mutants from the name table
			for(String key : collisions){
				names.remove(key);
				removed++;
			}
			outstream.println("Removed "+removed+" collisions due to ambiguity.");
		}

		final int netChange=mutants-removed;
		return netChange;
	}

	/**
	 * Generate mutants for one name, recursively
	 * @param keyArray Current key (name) as a byte array, to be modified
	 * @param value Name to which this key should map
	 * @param hdist Remaining Hamming distance
	 * @param names Names table to insert the mutants
	 * @param collisions Set of keys mapping to multiple values
	 * @return Number of mutants added
	 */
	private static int addMutants_old(final byte[] keyArray, final String value, final int hdist, final HashMap<String, String> names, final HashSet<String> collisions){
		assert(hdist>0);
		int added=0;

		//For each position in the array, change it to all possible values
		for(int i=0; i<keyArray.length; i++){
			final byte old=keyArray[i];
			if(AminoAcid.isACGTN(old)){//Only mutate bases
				for(byte b : symbols){
					if(b!=old){
						keyArray[i]=b;
						{
							String key=new String(keyArray);
							String oldValue=names.get(key);
							if(oldValue==null){
								names.put(key, value);
								added++;
//								outstream.println("Added "+key+"->"+value+"; oldValue="+oldValue);
							}else if(!oldValue.equals(value)){
//								assert(value.equals(names.get(s))) : "Collision between "+value+" and "+names.get(s)+" for mutant "+s;
								collisions.add(key);
//								outstream.println("Collision for "+key+"->"+value+"; oldValue="+oldValue);
							}
						}
						if(hdist>1){
							//Recur on the mutant, with a reduced Hamming distance
							added+=addMutants_old(keyArray, value, hdist-1, names, collisions);
						}
					}
				}
				//Restore the original value before moving to the next position
				keyArray[i]=old;
			}
		}
		return added;
	}

	//Easy mode for single barcodes or shared hdist
	/**
	 * Adds one single-base mutation round per requested Hamming-distance step.
	 * Each round retains existing keys and excludes ambiguous new mappings.
	 * Mutates the supplied map; the progress stream is unused.
	 *
	 * @param input Input barcode map to mutate
	 * @param maxHDist Number of rounds; values below one leave the map unchanged
	 * @param outstream Unused progress stream
	 */
	private static void mutateUnified(final HashMap<String, String> input, final int maxHDist, PrintStream outstream){
		if(maxHDist<1){return;}
		for(int hdist=1; hdist<=maxHDist; hdist++){
			addMutants(input);
		}
	}

	//TODO: Seems to map mutants to themselves instead of to their targets
	//Oh...  this is just wrong.  The key pairs need to stay associated.  Only one pair can be mutated at a time.
	/**
	 * Unfinished split-index path selected for positive hdist with per-side distance.
	 * Splits each key at its first delimiter position and uses that same index to
	 * split its mapped value, then expands the left and right maps independently.
	 * An unconditional assertion stops execution before either return path when
	 * assertions are enabled. The remaining code returns the two maps when their
	 * size product exceeds {@code 1000000}; otherwise it clears input and replaces
	 * it with the Cartesian product. The pair-association TODO remains unresolved.
	 *
	 * @param input Compound barcode map to read and, in the small-set path, replace
	 * @param maxHDist Positive number of single-step mutation rounds per side
	 * @param delimiter Delimiter locating the split in each input key
	 * @param outstream Unused progress stream
	 * @return With assertions disabled, left/right maps above the size threshold,
	 * or null after replacing input with the cross product
	 */
	@SuppressWarnings("unchecked")
	private static HashMap<String, String>[] mutateDual(final HashMap<String, String> input, final int maxHDist, final int delimiter, PrintStream outstream){
		assert(maxHDist>0);

		HashMap<String, String> left=new HashMap<String, String>(input.size()*2);
		HashMap<String, String> right=new HashMap<String, String>(input.size()*2);
		for(Entry<String, String> e : input.entrySet()){
			String key=e.getKey();
			String value=e.getValue();
			int pos=key.indexOf(delimiter);
			assert(pos>0) : "Can't find delimiter '"+new String(Character.toChars(delimiter))+"' in "+key;
			final String k1=key.substring(0, pos);
			final String k2=key.substring(pos+1);
			final String v1, v2;
			if(key.equals(value)){
				v1=k1;
				v2=k2;
			}else{
				v1=value.substring(0, pos);
				v2=value.substring(pos+1);
			}
			//Here
			left.put(k1, v1);
			right.put(k2, v2);
		}
		for(int hdist=1; hdist<=maxHDist; hdist++){
			addMutants(left);
			addMutants(right);
		}
		long total=left.size()*(long)(right.size());

		assert(false) : left+"\n"+right;

		if(total>1000000){//For large sets return the twin sets
			return new HashMap[]{left, right};
		}

		//For small sets use cross product
		input.clear();
		final ByteBuilder bbk=new ByteBuilder(), bbv=new ByteBuilder();
		for(Entry<String, String> e1 : left.entrySet()){
			final String k1=e1.getKey(), v1=e1.getValue();
			bbk.clear().append(k1).append((char)delimiter);
			bbv.clear().append(v1).append((char)delimiter);
			final int len=bbk.length();
			for(Entry<String, String> e2 : right.entrySet()){
				final String k2=e2.getKey(), v2=e2.getValue();
				final String key=bbk.setLength(len).append(k2).toString();
				final String value=bbv.setLength(len).append(v2).toString();
				String old=input.put(key, value);
				assert(old==null);
			}
		}
		return null;
	}

	/**
	 * Adds single-step mutations to all barcodes in the input map.
	 * Creates temporary output map to avoid concurrent modification,
	 * then merges non-colliding mutants back into input map.
	 * @param input Barcode map to receive new mutants
	 */
	private static void addMutants(final HashMap<String, String> input){
		final HashMap<String, String> output=new HashMap<String, String>();
		for(Entry<String, String> e : input.entrySet()){
			String k=e.getKey();
			String v=e.getValue();
			addMutants2(k, v, output);
		}
		for(Entry<String, String> e : output.entrySet()){
			String k=e.getKey();
			String v=e.getValue();
			if(v.length()>0 && !input.containsKey(k)){
				input.put(k, v);
			}
		}
	}

	/**
	 * Generates one-base substitutions at ACGTN positions using {@code symbols}.
	 * Stores the target value for new keys and an empty-string marker when a key
	 * maps to different target values; existing ambiguity markers are retained.
	 *
	 * @param k0 Original barcode sequence to mutate
	 * @param v0 Value this barcode should map to
	 * @param map Output map to populate with mutants
	 * @return Number of new keys inserted, including keys later marked ambiguous
	 */
	private static int addMutants2(final String k0, final String v0, final HashMap<String, String> map){
		byte[] bases=k0.getBytes();
		int added=0, removed=0, collisions=0;
		//For each position in the array, change it to all possible values
		for(int i=0; i<bases.length; i++){
			final byte old=bases[i];
			if(AminoAcid.isACGTN(old)){//Only mutate bases
				for(byte b : symbols){
					if(b!=old){
						bases[i]=b;
						String key=new String(bases);
						String oldValue=map.get(key);
						if(oldValue==null){//Add to map
							map.put(key, v0);
							added++;
						}else if(oldValue==empty){
							collisions++;
						}else if(oldValue.equals(v0)){
							//do nothing
						}else{//Remove value
							map.put(key, empty);
							removed++;
							collisions++;
						}
					}
				}
				//Restore the original value before moving to the next position
				bases[i]=old;
			}
		}
		return added;
	}

	/**
	 * Resolves the selected key to the variable part of a destination filename.
	 * An assignment map uses its stored value, with the configured left/right fallback
	 * after a direct miss. Without that map, returns the key after optional remapping.
	 * A null key or unresolved mapped key has no destination.
	 * @param r Read whose ID and metadata satisfy the selected key mode
	 * @return Destination name, or null when no assignment is found
	 */
	private String getValue(Read r){
		final String key=getKey(r);
		if(verbose){System.err.println("Got key "+key);}
		if(key==null){return null;}

		//Return the value this key maps to
		if(assignmentMap!=null){
			String name=assignmentMap.get(key);
			if(name==null && leftNames!=null){//This branch does not occur in matrix mode
				int idx=key.indexOf(barcodeDelimiter);
				assert(idx>=0);
				String k1=key.substring(0, idx), k2=key.substring(idx+1);
				String v1=leftNames.get(k1), v2=rightNames.get(k2);
				if(v1!=null && v2!=null){
					//Preserve code-point conversion while retaining Java 8 compatibility.
					name=v1+new String(Character.toChars(barcodeDelimiter))+v2;
				}
			}
			if(verbose){System.err.println("Got value "+assignmentMap.get(key));}
			return name;
		}

		//Return the value generated by remapping the key's symbols, if needed
		final String value=(remap==null ? key : Tools.remap(remap, key));
		if(verbose){System.err.println("Returning value "+value);}
		return value;
	}

	/**
	 * Calculates Hamming distance between two barcode strings.
	 * Uses either sum mode (total mismatches) or max mode (maximum of left/right distances)
	 * depending on hdistSum configuration.
	 *
	 * @param q First barcode sequence
	 * @param r Second barcode sequence
	 * @return Hamming distance between sequences
	 */
	private int hdist(String q, String r){
		return hdistSum ? Barcode.hdist(q, r) : Tools.max(Barcode.hdistL(q, r), Barcode.hdistR(q, r));
	}

	//TODO: Populate expectedList; currently this is unused.
	//TODO: Decide to populate based on number of expected mutants.
	/**
	 * Dormant closest-match helper; expectedList is never initialized here and this
	 * class does not call this method. The retained scan starts both distance bounds
	 * at {@code q.length()} and selects a new best hit only at a strictly smaller
	 * distance. It returns the selected hit only when its distance is within maxHDist
	 * and that distance plus clearzone does not exceed the runner-up bound.
	 * A zero clearzone can accept tied distances.
	 *
	 * @param q Query barcode sequence
	 * @param maxHDist Maximum allowed distance to the selected hit
	 * @param clearzone Required distance advantage over the runner-up bound
	 * @return Selected barcode, or null if no hit was selected or the bounds reject it
	 */
	public String findClosest(String q, int maxHDist, int clearzone){
		assert(!expectedList.isEmpty());

		int hdist=q.length();
		int hdist2=hdist;
		String best=null;
		for(String b : expectedList){
			final int d=hdist(q, b);
			if(d<hdist2){
				hdist2=d;
				if(d<hdist){
					hdist2=hdist;
					best=b;
					hdist=d;
				}
			}
		}
		if(hdist>maxHDist || hdist+clearzone>hdist2){return null;}
		return best;
	}

	/**
	 * Selects a header, barcode, tile, reference, affix, delimited field or substring key.
	 * Barcode mode appends the tile in matrix-by-tile mode. Fixed affixes use the whole
	 * ID when it is short; variable affixes try the configured descending lengths.
	 * Column mode uses the delimiter pattern and clamps to the last available field,
	 * warning once. With assertions enabled, that warning also sets errorState.
	 * Prefix/suffix delimiter modes use literal searches and assert a delimiter is found.
	 * Substring mode returns the first matching name in nameList, or null on a miss.
	 * @param r Read with a non-null ID and the metadata required by the selected mode
	 * @return Selected key, or null where the mode reports no match
	 */
	private String getKey(Read r){
		final String id=r.id;
		final int idlen=id.length();
		final String key;

		//Simplest case; every header is its own key
		if(mode==HEADER_MODE){return id;}

		//Parse the barcode
		if(mode==BARCODE_MODE){
			ihp.parse(id);
			String bc=ihp.barcode();
			return (useMatrix && PCRMatrix.byTile) ? bc+ihp.tile() : bc;
		}

		//Parse the tile
		if(mode==TILE_MODE){
			ihp.parse(id);
			return Integer.toString(ihp.tile());//This could be faster with an ArrayList<String> cache
		}

		//Use mapping information
		if(mode==CHROM_MODE){return r.rnameS();}

		//Return a prefix or suffix
		if(mode==AFFIX_MODE){
			if(fixedLength>0){//If there is a single fixed affix length, return the affix
				key=(id.length()<=fixedLength ? id : prefixMode ? id.substring(0, fixedLength) : id.substring(idlen-fixedLength));
				return key;
			}else{//Make a substring of each possible length and look it up in the hashmap
				for(int affixLen : lengthArray){
					final String sub=idlen>=affixLen ? prefixMode ? id.substring(0, affixLen) : id.substring(idlen-affixLen) : id;
					if(assignmentMap.containsKey(sub)){return sub;}
				}
				return null;
			}
		}

		//Return a delimited substring
		if(mode==DELIMITER_MODE){

			if(column>-1){//Use a split operation, which is slow

//				String[] split=id.split(delimiter);
				String[] split=delimiterPattern.split(id);//Faster; uses a precompiled pattern
				assert(split.length>1) : "Delimiter '"+delimiter+"' was not found in name '"+id+"'";

				int col=Tools.min(column, split.length-1);
				key=split[col];
				if(col!=column && !warned){
					outstream.println("*** WARNING! ***\n"
							+"Only "+(col+1)+" columns for record "+id+"\n"
							+"Further warnings will be suppressed.\n");
					warned=true;
					assert(errorState=true); //Change error state to true if assertions are enabled.
				}
			}else if(prefixMode){//Use a delimited prefix, which is fast
				//Find the first index of the delimiter, using the char when possible
				int idx=(delimiterChar>0 ? id.indexOf(delimiterChar) : id.indexOf(delimiter));
				assert(idx>=0) : "Delimiter\r\n"+
						"		System.err.println(\"a\"); '"+delimiter+"' was not found in name '"+id+"'";
				key=id.substring(0, idx);
			}else{//Use a delimited suffix, which is fast
				//Find the last index of the delimiter, using the char when possible
				int idx=(delimiterChar>0 ? id.lastIndexOf(delimiterChar) : id.lastIndexOf(delimiter));
				assert(idx>=0) : "Delimiter '"+delimiter+"' was not found in name '"+id+"'";
				key=id.substring(idx+delimiter.length());
			}
			return key;
		}

		//Substring mode requires brute-force matching and is very slow
		if(mode==SUBSTRING_MODE){
			if(nameList.size()>0){
				for(String s : nameList){
					if(id.contains(s)){return s;}
				}
				return null;
			}
		}

		throw new RuntimeException("No mode is being used: "+mode); //Should be unreachable
	}

	/**
	 * Writes statistics when stats is non-null; otherwise does nothing.
	 * Starts a separate writer and emits aggregate read/base totals plus a name/count
	 * header with an optional cardinality column. Emits the Unmatched row only for a
	 * nonempty assignment map, then appends the matched writer's report when present.
	 * Calls poisonAndWait after submission and merges its returned error flag into
	 * this object's errorState. Earlier unchecked failures can bypass that call.
	 * @param mcros Optional matched writer, after processing and cleanup have finished
	 */
	void printReport(BufferedMultiCros mcros){
		if(stats==null){return;}

		//Make a writer for the statistics destination.
		ByteStreamWriter bsw=new ByteStreamWriter(stats, overwrite, append, true);
		bsw.start();

		{
			ByteBuilder bb=new ByteBuilder();

			//Print the header
			bb.append("#ReadsIn\t").append(readsProcessed).nl();
			bb.append("#BasesIn\t").append(basesProcessed).nl();
			bb.append("#ReadsOut\t").append(readsOut).nl();
			bb.append("#BasesOut\t").append(basesOut).nl();
			bb.append("#Name\tReads\tBases"+(trackCardinality ? "\tCardinality" : "")+"\n");

			//Print results of unmatched reads, which is not captured by the mcros
			if(assignmentMap!=null && !assignmentMap.isEmpty()){
				bb.append("Unmatched\t").append(readsUnmatched).tab().append(basesUnmatched).nl();
			}
			bsw.print(bb);
		}

		if(mcros!=null){//Print results from the mcros
			ByteBuilder bb=mcros.report();
			bsw.print(bb);
		}

		//JGI-382: finish writing even after an earlier error, and retain report failures.
		errorState|=bsw.poisonAndWait();
	}

	/*--------------------------------------------------------------*/
	/*----------------             Fields           ----------------*/
	/*--------------------------------------------------------------*/

	/** Primary input file */
	private String in1=null;
	/** Optional input file for read 2 of paired reads in twin files */
	private String in2=null;

	/** Input qual file 1 */
	private String qfin1=null;
	/** Input qual file 2 */
	private String qfin2=null;

	/** Primary matched output pattern. If out2 is omitted, {@code #} expands to
	 * mate numbers 1 and 2 to produce twin-file patterns. */
	private String out1=null;
	/** Optional second matched output pattern, with {@code %} for the assigned name. */
	private String out2=null;

	/** First separate quality-output pattern copied from Parser; rejected when non-null. */
	private String qfout1=null;
	/** Second separate quality-output pattern copied from Parser; rejected when non-null. */
	private String qfout2=null;

	/** Unmatched read output file 1 */
	private String outu1=null;
	/** Unmatched read output file 2 */
	private String outu2=null;

	/** File extension override for input files */
	private String extin=null;
	/** File extension override for output files */
	private String extout=null;

	/** Pre-counted barcodes */
	private String countsIn=null;
	/** Output for barcode counts */
	private String countsOut=null;

	/**
	 * Ignore barcodes occuring fewer times than this.
	 * Saves memory and speeds processing. */
	private long minCount0=0;
	private long minCountR=4;
	private long minCountA=4;

	/** Premade assignment map */
	private String mapIn=null;
	/** Assignment map output */
	private String mapOut=null;

	/*--------------------------------------------------------------*/

	/** Primary input file */
	private final FileFormat ffin1;

	/** Read 2 input file */
	private final FileFormat ffin2;

	/*--------------------------------------------------------------*/

	/** Individual reads consumed, including mates, regardless of output availability. */
	long readsProcessed=0;
	/** Combined input bases consumed, including mates, regardless of output availability. */
	long basesProcessed=0;

	/** Reads assigned non-null destinations, including mates.
	 * Cleanup subtracts matched-writer residuals when minimum-count disposal runs. */
	long readsOut=0;
	/** Combined bases assigned non-null destinations, including mates.
	 * Cleanup subtracts residual bases when minimum-count disposal runs. */
	long basesOut=0;

	/** Reads with null destinations, including mates; excludes matched-writer residuals. */
	long readsUnmatched=0;
	/** Combined bases with null destinations, including mates; excludes matched-writer residuals. */
	long basesUnmatched=0;

	/** Limit forwarded to CRIS construction and, when used, the barcode-counting helper.
	 * processInner does not enforce it separately. */
	private long maxReads=-1;

	/** Optional statistics-report path used after processing and cleanup.
	 * Includes aggregate totals and, when a matched writer is present, per-destination read and base counts.
	 * The stats/report/results aliases retain the text after the first equals sign. */
	private String stats=null;

	/** For splitting headers on a symbol */
	private String delimiter=null;

	/** For splitting headers faster if the delimiter is just one character */
	private char delimiterChar=0;

	/** Precompiled pattern matching the delimiter */
	private Pattern delimiterPattern=null;

	/** For replacing symbols in the filename */
	private byte[] remap=null;

	/** Zero-based field index after delimiter splitting.
	 * Parsed from the one-based column option; negative values disable it. */
	private int column=-1;

	/** Use the prefix of a header. If false, use the suffix.
	 * This is ignored if column is set. */
	private boolean prefixMode=true;

	/** Key-extraction mode, selected from this class's {@code *_MODE} constants. */
	private int mode=AFFIX_MODE;

//	/** Assume Illumina header format, and used the barcode. */
//	private boolean mode==BARCODE_MODE=false;
//
//	/** Allow names to be any substring of a header */
//	private boolean substringMode=false;
//
//	/** Demultiplex every sequence into its own file */
//	private boolean mode==HEADER_MODE=false;
//
//	/** Demultiplex mapped reads into one file per reference sequence */
//	private boolean mode==CHROM_MODE=false;

	/** Track per-output-file cardinality; may be slow */
	private boolean trackCardinality=false;

	/** Prevents issuing warnings multiple times */
	private boolean warned=false;

	/** Requests matched-writer retirement and creation timings after cleanup.
	 * Ignored without a matched writer; support depends on the writer implementation. */
	private boolean printRetireTime=false;

	/** Hamming distance for read indexes */
	private int hdist=0;

	/**
	 * Do not create files with under this many reads.
	 * Increases memory usage since reads must be retained until processing is finished.
	 * Upon running out of memory the program may go very slowly.
	 */
	private long minReadsToDump=0;

	/** Affix length if fixed */
	private int fixedLength=-1;

	/** All possible affix lengths if there are multiple.
	 * Basically, the lengths of everything in names. */
	private int[] lengthArray;

	/**
	 * Maps recognized keys to output names; null allows dynamically generated names.
	 * Keys and values may differ after loading a map, mutation or remapping.
	 * Populated from explicit names, an assignment map, or matrix-mode assignments.
	 */
	private HashMap<String, String> assignmentMap=new HashMap<String, String>();

	/** Dormant backing list for findClosest; never initialized or populated here. */
	private ArrayList<String> expectedList;

	/** These are for dual barcodes and normally null unless
	 * the mutant table would grow too big. */
	private HashMap<String, String> leftNames=null, rightNames=null;

	/** Names in list form, for substring matching */
	private ArrayList<String> nameList=new ArrayList<String>();

	/** Whether Parser explicitly set interleaving, suppressing the local inference block.
	 * A second input still disables interleaving before that block is considered. */
	private boolean setInterleaved=false;

//	private IlluminaHeaderParser1 ihp1=new IlluminaHeaderParser1();
	/**
	 * Parser for extracting barcodes and tile information from Illumina read headers
	 */
	private IlluminaHeaderParser2 ihp=new IlluminaHeaderParser2();

	/*--------------------------------------------------------------*/

	private int barcodeDelimiter=0;
	private int barcodeLength1=0;
	private int barcodeLength2=0;
	private boolean rcIndex1=false;
	private boolean rcIndex2=false;

	/**
	 * Matrix for probabilistic barcode error correction using expected barcode frequencies
	 */
	private PCRMatrix pcrMatrix;
	/** Whether to use PCR matrix for probabilistic barcode correction */
	private boolean useMatrix=false;
	private boolean hdistSum=true;

	/*--------------------------------------------------------------*/

	/** Adopted diagnostics; failed construction or main closes owned output, preserving System streams. */
	private PrintStream outstream=System.err;

	/** Accumulated matched-writer/stream/report errors and the assertion-enabled column-clamp flag.
	 * Checked at the end of process, after requested statistics have finished. */
	public boolean errorState=false;

	/** Permission to overwrite existing files. */
	private boolean overwrite=true;

	/**
	 * Append to existing files rather than overwriting.
	 * It is not advisable to set this flag for this class.
	 */
	private boolean append=false;

	/** Derived from primary SAM/BAM input and the matched-output filename.
	 * Forwarded to input and matched-writer construction for shared-header handling. */
	private boolean useSharedHeader=false;

	/*--------------------------------------------------------------*/
	/*----------------        Static Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Operation mode for selection of key */
	public static final int AFFIX_MODE=1, DELIMITER_MODE=2, BARCODE_MODE=3,
			SUBSTRING_MODE=4, HEADER_MODE=5, CHROM_MODE=6, TILE_MODE=7;

	/**
	 * Symbols allowed to substitute for Hamming distance.
	 * Hamming distance is intended for barcodes only.
	 */
	private static final byte[] symbols={'A', 'C', 'G', 'T', 'N'};

	private static final String empty="";

	/** Local debug flag; parsing verbose also sets BufferedMultiCros.verbose. */
	public static boolean verbose=false;

	/** Parsed static option; not consulted by this class's processing flow. */
	public static boolean statsOnly=false;

}
