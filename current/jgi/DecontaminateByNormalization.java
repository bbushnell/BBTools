package jgi;

import java.io.File;
import java.io.PrintStream;
import java.text.SimpleDateFormat;
import java.util.ArrayList;
import java.util.Date;
import java.util.HashMap;
import java.util.TimeZone;

import align2.BBMap;
import assemble.Tadpole;
import dna.Data;
import driver.RenameAndMux;
import fileIO.ByteFile;
import fileIO.ByteFile1;
import fileIO.ByteFile2;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import fileIO.TextFile;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.ConcurrentGenericReadInputStream;
import stream.ConcurrentReadInputStream;
import stream.ConcurrentReadOutputStream;
import stream.FASTQ;
import stream.FastaReadInputStream;
import stream.Read;
import structures.ListNum;
import tracker.ReadStats;

/**
 * Coordinates a legacy decontamination pipeline by constructing argv arrays
 * and invoking child Java main methods for raw mapping, read-library
 * multiplexing, optional Tadpole correction, k-mer normalization,
 * demultiplexing, post-normalization mapping and coverage filtering.
 *
 * <p>Per-library demux, coverage and filtered-reference names use stripped read
 * cores retained after {@code onlyProcessFirstN}; the pooled
 * {@code _merged.fq.gz}, {@code _corrected.fq.gz} and {@code _normalized.fq.gz}
 * intermediate names are fixed under {@link #tempdir}.</p>
 *
 * <p>Child-main wrappers catch {@link Exception}, print its stack trace, log
 * failure and call {@code System.exit(1)}. The RenameAndMux, Tadpole and Demux
 * wrappers restore three compression settings after normal child returns;
 * this does not restore all process-global state changed by child tools.</p>
 *
 * @author Brian Bushnell
 * @date October 9, 2014
 */
public class DecontaminateByNormalization{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Program entry point that executes the complete decontamination pipeline.
	 * @param args Command-line arguments for configuring the pipeline */
	public static void main(String[] args){
		Timer t=new Timer();
		DecontaminateByNormalization x=new DecontaminateByNormalization(args);
		x.process(t);

		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}

	/**
	 * Constructs a decontamination pipeline, parses command-line arguments,
	 * records direct read/reference names and name-list files, and normalizes
	 * output/temp path-prefix strings.  This constructor appends separators to
	 * nonempty prefixes but does not create directories.
	 *
	 * @param args command-line arguments containing parameters and file paths
	 * @throws IllegalArgumentException if retained read libraries have duplicate stripped read cores
	 */
	public DecontaminateByNormalization(String[] args){

		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

//		Shared.READ_BUFFER_NUM_BUFFERS=Shared.READ_BUFFER_NUM_BUFFERS;
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());

		CoveragePileup.USE_WINDOW=true;

		final ArrayList<String> readNameFiles=new ArrayList<String>();
		final ArrayList<String> refNameFiles=new ArrayList<String>();
		int onlyProcessFirstN=-1;

		Parser parser=new Parser();
		parser.overwrite=true;
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			//[JGI-149] Preserve '=' within values without changing bare or trailing-empty options.
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(Parser.parseQuality(arg, a, b)){
				//do nothing
			}else if(Parser.parseZip(arg, a, b)){
				//do nothing
			}else if(Parser.parseFasta(arg, a, b)){
				//do nothing
			}else if(Parser.parseCommonStatic(arg, a, b)){
				//do nothing
			}else if(parser.parseMapping(arg, a, b)){
				//do nothing
			}else if(a.equals("interleaved") || a.equals("int")){
				requestedPairing=("auto".equalsIgnoreCase(b) ? null : Boolean.valueOf(Parse.parseBoolean(b)));
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
				ByteFile1.verbose=verbose;
				ByteFile2.verbose=verbose;
				stream.FastaReadInputStream.verbose=verbose;
				ConcurrentGenericReadInputStream.verbose=verbose;
				stream.FastqReadInputStream.verbose=verbose;
				ReadWrite.verbose=verbose;
			}else if(a.equals("minc")){
				minc=Float.parseFloat(b);
			}else if(a.equals("minp")){
				minp=Float.parseFloat(b);
			}else if(a.equals("minr")){
				minr=Integer.parseInt(b);
			}else if(a.equals("minl")){
				minl=Integer.parseInt(b);
			}else if(a.equals("mind") || a.equals("mindepth")){
				minDepth=Integer.parseInt(b);
			}else if(a.equals("dp") || a.equals("depthpercentile")){
				depthPercentile=Float.parseFloat(b);
				assert(depthPercentile>=0 && depthPercentile<=1) : "depthPercentile must be between 0 and 1.";
			}else if(a.equals("minprob")){
				minprob=Float.parseFloat(b);
				assert(minprob>=0 && minprob<=1) : "minprob must be between 0 and 1.";
			}else if(a.equals("minratio") || a.equals("ratio")){
				minRatio=Double.parseDouble(b);
			}else if(a.equals("basesundermin")){
				basesUnderMin=Integer.parseInt(b);
			}else if(a.equals("onlyprocessfirstn") || a.equals("opfn")){
				onlyProcessFirstN=Integer.parseInt(b);
			}else if(a.equals("window")){
				CoveragePileup.LOW_COV_WINDOW=Integer.parseInt(b);
			}else if(a.equals("windowcov")){
				CoveragePileup.LOW_COV_DEPTH=Double.parseDouble(b);
			}else if(a.equals("mapraw")){
				mapRawReads=Parse.parseBoolean(b);
			}

			/* Tadpole parameters */
			else if(a.equals("tadpole") || a.equals("ecctadpole") || a.equals("ecct") || a.equals("ecc")){
				ecct=Parse.parseBoolean(b);
			}else if(a.equals("tadpoleaggressive") || a.equals("aggressive") || a.equals("aecc")){
				tadpoleAggressive=Parse.parseBoolean(b);
				if(tadpoleAggressive){tadpoleConservative=false;}
			}else if(a.equals("tadpoleconservative") || a.equals("conservative") || a.equals("cecc")){
				tadpoleConservative=Parse.parseBoolean(b);
				if(tadpoleConservative){tadpoleAggressive=false;}
			}else if(a.equals("kt") || a.equals("ktadpole") || a.equals("tadpolek")){
				tadpoleK=Integer.parseInt(b);
			}else if(a.equals("tadpoleprefilter") || a.equals("tadpre")){
				tadpolePrefilter=Integer.parseInt(b);
			}

			else if(a.equals("k")){
				normK=Integer.parseInt(b);
			}else if(a.equals("target")){
				normTarget=Integer.parseInt(b);
			}else if(a.equals("hashes")){
				normHashes=Integer.parseInt(b);
			}else if(a.equals("passes")){
				normPasses=Integer.parseInt(b);
			}else if(a.equals("kfilter")){
				kfilter=Integer.parseInt(b);
			}else if(a.equals("ambig") || a.equals("ambiguous")){
				ambigMode=b;
			}

			//Deprecated
//			else if(a.equals("ecc")){
//				ecc=Parse.parseBoolean(b);
//			}else if(a.equals("cecc")){
//				cecc=Parse.parseBoolean(b);
//				if(cecc){ecc=true;aecc=false;}
//			}else if(a.equals("aecc")){
//				aecc=Parse.parseBoolean(b);
//				if(aecc){ecc=true;cecc=false;}
//			}

			else if(a.equals("prefilter")){
				prefilter=Parse.parseBoolean(b);
			}else if(a.equals("filterbits") || a.equals("fbits")){
				filterBits=Integer.parseInt(b);
			}else if(a.equals("prefilterbits") || a.equals("prebits") || a.equals("pbits")){
				prefilterBits=Integer.parseInt(b);
			}else if(a.equals("logname") || a.equals("log")){
				logName=b;
			}else if(a.equals("resultsname") || a.equals("results") || a.equals("summary")){
				resultsName=b;
			}else if(a.equals("tempdir") || a.equals("tmpdir")){
				tempdir=b;
			}else if(a.equals("outdir") || a.equals("out")){
				outdir=b;
			}else if(a.equals("ref") || a.equals("refs")){
				assert(b!=null) : "Bad parameter: "+arg;
				String[] split2=b.split(",");
				for(String name : split2){
					refNames.add(name);
				}
			}else if(a.equals("read") || a.equals("reads") || a.equals("data")){
				assert(b!=null) : "Bad parameter: "+arg;
				String[] split2=b.split(",");
				for(String name : split2){
					readNames.add(name);
				}
			}else if(a.equals("refnamefile") || a.equals("refnamelist")){
				assert(b!=null) : "Bad parameter: "+arg;
				String[] split2=b.split(",");
				for(String name : split2){
					refNameFiles.add(name);
				}
			}else if(a.equals("readnamefile") || a.equals("readnamelist")){
				assert(b!=null) : "Bad parameter: "+arg;
				String[] split2=b.split(",");
				for(String name : split2){
					readNameFiles.add(name);
				}
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
				//				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}

		{//Process parser fields
			Parser.processQuality();

			maxReads=parser.maxReads;

			overwrite=ReadStats.overwrite=parser.overwrite;
		}

		parseStringsFromFiles(readNameFiles);
		parseStringsFromFiles(refNameFiles);

		// Direct names and expanded name-file lines become the final parallel lists.
		readNames.addAll(readNameFiles);
		refNames.addAll(refNameFiles);

		assert(readNames.size()==refNames.size()) : "Must have same number of read and assembly files. "+readNames.size()+"!="+refNames.size();

		while(onlyProcessFirstN>0 && onlyProcessFirstN<readNames.size()){ //For testing.
			readNames.remove(readNames.size()-1);
			refNames.remove(refNames.size()-1);
		}
		// Per-library demux, coverage and filtered-reference outputs use stripped read cores
		// retained after onlyProcessFirstN. Reject equal cores before optional raw mapping
		// can write the same coverage path for two libraries.
		final HashMap<String, String> coreToPath=new HashMap<String, String>();
		for(final String path : readNames){
			final String core=readCore(path);
			final String previous=coreToPath.put(core, path);
			if(previous!=null){
				throw new IllegalArgumentException("Duplicate read basename '"+core+"': "+previous+
					" and "+path+". Each read library needs a unique basename because output paths use it.");
			}
		}
//		System.err.println("\n************ 5\n"+readNames+"\n\n"+refNames+"\n\n"+readNameFiles+"\n\n"+refNameFiles);

		// Normalize nonempty path prefixes for generated child arguments.
		if(outdir!=null && outdir.length()>0 && !outdir.endsWith("/")){outdir=outdir+"/";}
		if(tempdir!=null && tempdir.length()>0 && !tempdir.endsWith("/")){tempdir=tempdir+"/";}

		assert(FastaReadInputStream.settingsOK());

		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
			ByteFile.FORCE_MODE_BF2=true;
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Resolve one pairing mode before any pipeline stage creates output. */
	boolean resolvePairing(){
		Boolean observed=null;
		String first=null;
		for(String path : readNames){
			Boolean library=detectPairing(path);
			if(library==null){continue;}
			if(observed!=null && !library.equals(observed)){
				throw new IllegalArgumentException("Mixed paired-end and single-end libraries: "+
						first+" is "+pairingName(observed)+" and "+path+" is "+pairingName(library)+
						". Use libraries from the same flowcell with the same pairing.");
			}
			if(first==null){first=path;}
			observed=library;
		}
		return requestedPairing!=null ? requestedPairing : Boolean.TRUE.equals(observed);
	}

	private static String pairingName(boolean paired){
		return paired ? "paired-end" : "single-end";
	}

	private static boolean splitPair(String path){
		return path.indexOf('#')>=0 && !new File(path).exists();
	}

	private static String readCore(String path){
		return ReadWrite.stripToCore(splitPair(path) ? path.replace('#', '1') : path);
	}

	/** Compare the first two read names without consuming a pipe or inferring a mode from an empty file. */
	private Boolean detectPairing(String path){
		if(splitPair(path)){
			if(Boolean.FALSE.equals(requestedPairing)){
				throw new IllegalArgumentException("Two mate files supplied with interleaved=f: "+path);
			}
			return true;
		}
		final File file=new File(path);
		if(FileFormat.isStdin(path) || (file.exists() && !file.isFile())){
			if(requestedPairing!=null){return null;}
			throw new IllegalArgumentException("Cannot probe pairing without consuming "+path+
					". Specify interleaved=t or interleaved=f for this input.");
		}
		if(FileFormat.hasFastqExtension(path)){
			// Inspect headers only: quality detection belongs to the actual reader.
			ArrayList<String> lines=FileFormat.getFirstOctet(path);
			if(lines.isEmpty()){return null;}
			return lines.size()>=8 && ((FASTQ.PARSE_CUSTOM && path.contains("_interleaved.")) ||
					FASTQ.testPairNames(lines.get(0), lines.get(4), false));
		}
		final boolean oldTest=FASTQ.TEST_INTERLEAVED, oldForce=FASTQ.FORCE_INTERLEAVED;
		ConcurrentReadInputStream cris=null;
		try{
			FASTQ.TEST_INTERLEAVED=FASTQ.FORCE_INTERLEAVED=false;
			FileFormat ff=FileFormat.testInput(path, FileFormat.FASTQ, null, true, true);
			cris=ConcurrentReadInputStream.getReadInputStream(2, false, ff, null);
			cris.start();
			String first=null;
			Boolean result=null;
			ListNum<Read> list=cris.nextList();
			while(list!=null && !list.list.isEmpty()){
				for(Read read : list.list){
					if(first==null){
						first=read.id;
						result=(read.mate!=null || (read.samline!=null && read.samline.hasMate()));
					}else if(!result){
						result=FASTQ.testPairNames(first, read.id, false);
					}
				}
				cris.returnList(list);
				list=cris.nextList();
			}
			if(list!=null){cris.returnList(list);}
			return result;
		}finally{
			FASTQ.TEST_INTERLEAVED=oldTest;
			FASTQ.FORCE_INTERLEAVED=oldForce;
			if(cris!=null && ReadWrite.closeStream(cris)){
				throw new IllegalStateException("Error reading pairing information from "+path);
			}
		}
	}

	/**
	 * Constructs child argv arrays and invokes Java main methods in sequence:
	 * optional raw mapping, RenameAndMux library multiplexing, optional Tadpole
	 * correction, KmerNormalize, DemuxByName, normalized-read mapping and
	 * FilterByCoverage.
	 *
	 * @param t timer for total elapsed time
	 */
	void process(Timer t){
		paired=resolvePairing();
		log("Decontaminate start", false);
		String mergePath=tempdir+"_merged.fq.gz";
		String tadpolePath=tempdir+"_corrected.fq.gz";
		String normPath=tempdir+"_normalized.fq.gz";

		if(mapRawReads){
			map(readNames, refNames, 0);
		}
		renameAndMux_MT(readNames, mergePath);
		if(ecct){
			eccTadpole(mergePath, tadpolePath);
			// Attempt deletion after an enabled Tadpole call returns normally.
			if(deleteFiles){ReadWrite.delete(mergePath, verbose);}
			mergePath=tadpolePath;
		}
		normalize(mergePath, normPath, normK, minDepth, normTarget, normHashes, normPasses, ecc, prefilter, normalizeByLowerDepth);
		// Attempt deletion of merged or corrected reads after normalization returns.
		if(deleteFiles){ReadWrite.delete(mergePath, verbose);}
		demux(normPath, readNames);
		// Attempt deletion of normalized reads after demux returns.
		if(deleteFiles){ReadWrite.delete(normPath, verbose);}
		map(readNames, refNames, 1);
		filter(readNames, refNames);

		t.stop();

		outstream.println("Time: \t"+t);
		log("Decontaminate finish", true);
	}

	/**
	 * Expands existing regular files in a parsed name-list into their lines.
	 * Non-file entries are retained literally.
	 *
	 * @param list list to modify in place
	 */
	public static void parseStringsFromFiles(ArrayList<String> list){
		String[] x=list.toArray(new String[list.size()]);
		list.clear();
		for(String s : x){
			File f=new File(s);
			if(f.exists() && f.isFile()){
				TextFile tf=new TextFile(s);
				String[] lines=tf.toStringLines();
				for(String s2 : lines){
					list.add(s2);
				}
			}else{
				list.add(s);
			}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Legacy single-threaded read-combination helper.
	 * Adds {@code core_} read-ID prefixes compatible with DemuxByName and
	 * latches close failures into {@link #errorState}; the active pipeline uses
	 * the RenameAndMux wrapper instead.
	 *
	 * @param readPaths list of input read files to combine
	 * @param fnameOut output filename for combined reads
	 */
	private void renameAndMux_ST(ArrayList<String> readPaths, String fnameOut){
		log("renameAndMux start", true);
		System.err.println("\nRename/Merge Phase Start");

		FileFormat ffout=FileFormat.testOutput(fnameOut, FileFormat.FASTQ, null, true, true, false, false);

		long readsProcessed=0;
		long basesProcessed=0;

		for(String in : readPaths){

			final FileFormat ffin=FileFormat.testInput(in, FileFormat.FASTQ, null, true, true);
			final ConcurrentReadInputStream cris;
			final String core=ReadWrite.stripToCore(in);
			{
				cris=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ffin, null);
				if(verbose){outstream.println("Started cris");}
				cris.start(); //4567
			}
			boolean paired=cris.paired();
			if(!ffin.samOrBam()){outstream.println("Input is being processed as "+(paired ? "paired" : "unpaired"));}
			final ConcurrentReadOutputStream ros;

			final int buff=4;

			if(cris.paired()){
				outstream.println("Writing interleaved.");
			}

			assert(!in.equalsIgnoreCase(fnameOut)) : "Input file and output file have same name.";

			ros=ConcurrentReadOutputStream.getStream(ffout, null, buff, null, false);
			ros.start();

			{

				ListNum<Read> ln=cris.nextList();
				ArrayList<Read> reads=(ln!=null ? ln.list : null);

				if(reads!=null && !reads.isEmpty()){
					Read r=reads.get(0);
					assert((r.mate!=null)==cris.paired());
				}

				while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning

					for(int idx=0; idx<reads.size(); idx++){
						final Read r1=reads.get(idx);
						final Read r2=r1.mate;

						final int initialLength1=r1.length();
						final int initialLength2=(r1.mateLength());

						{
							readsProcessed++;
							basesProcessed+=initialLength1;
							r1.id=core+"_"+r1.numericID+" 1:";
						}
						if(r2!=null){
							readsProcessed++;
							basesProcessed+=initialLength2;
							r2.id=core+"_"+r1.numericID+" 2:";
						}
					}

					final ArrayList<Read> listOut=reads;

					if(ros!=null){ros.add(listOut, ln.id);}

					cris.returnList(ln);
					ln=cris.nextList();
					reads=(ln!=null ? ln.list : null);
				}
				if(ln!=null){
					cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
				}
			}

			errorState|=ReadWrite.closeStreams(cris, ros);

			ffout=FileFormat.testOutput(fnameOut, FileFormat.FASTQ, null, true, false, true, false);
		}
		log("renameAndMux finish", true);
	}

	/**
	 * Constructs argv and invokes RenameAndMux to combine and multiplex raw
	 * libraries into the first pooled intermediate stream.
	 * RenameAndMux prefixes read IDs by library for later demultiplexing.
	 * Paired libraries are written to the pooled stream in interleaved form.
	 *
	 * @param readPaths list of input read files to combine
	 * @param fnameOut output filename for combined reads
	 */
	private void renameAndMux_MT(ArrayList<String> readPaths, String fnameOut){
		log("renameAndMux start", true);
		System.err.println("\nRename/Merge Phase Start");

//		String dir=ReadWrite.parseRoot(fnameIn);

		ArrayList<String> argList=new ArrayList<String>();

		{
			argList.add("out="+fnameOut);

			argList.add("interleaved="+paired);
			StringBuilder sb=new StringBuilder("in=");
			String comma="";
			for(String s : readPaths){
				sb.append(comma);
				sb.append(s);
				comma=",";
			}
			argList.add(sb.toString());
		}

		String[] args=argList.toArray(new String[0]);

		{//Run RenameAndMux
			int oldZT=ReadWrite.MAX_ZIP_THREADS();
			boolean oldUP=ReadWrite.USE_PIGZ;
			boolean oldUU=ReadWrite.USE_UNPIGZ;
			try{
				RenameAndMux.main(args);
			}catch(Exception e){
				e.printStackTrace();
				log("failed", true);
				System.exit(1);
			}
			// Normal returns restore these process-global compression settings.
			ReadWrite.setZipThreads(oldZT);
			ReadWrite.USE_PIGZ=oldUP;
			ReadWrite.USE_UNPIGZ=oldUU;
		}

		log("renameAndMux finish", true);
	}

	/**
	 * Delegates optional read error correction to Tadpole's correction mode.
	 * Aggressive, conservative, k-mer, prefilter and preallocation settings are
	 * forwarded as Tadpole command-line arguments.
	 *
	 * @param fnameIn input filename containing reads to correct
	 * @param fnameOut output filename for corrected reads
	 */
	private void eccTadpole(String fnameIn, String fnameOut){
		log("tadpole start", true);
		System.err.println("\nTadpole Phase Start");

//		String dir=ReadWrite.parseRoot(fnameIn);

		ArrayList<String> argList=new ArrayList<String>();

		{
			argList.add("in="+fnameIn);
			argList.add("interleaved="+paired);
			argList.add("out="+fnameOut);
			argList.add("k="+tadpoleK);
			argList.add("mode=correct");
			if(tadpoleAggressive){
				argList.add("aggressive");
			}else if(tadpoleConservative){
				argList.add("conservative");
			}
			if(tadpolePrefilter>=0){
				argList.add("prefilter="+tadpolePrefilter);
			}
			argList.add("prealloc="+tadpolePrealloc);
		}

		String[] args=argList.toArray(new String[0]);

		{//Run Tadpole
			int oldZT=ReadWrite.MAX_ZIP_THREADS();
			boolean oldUP=ReadWrite.USE_PIGZ;
			boolean oldUU=ReadWrite.USE_UNPIGZ;
			try{
				Tadpole.main(args);
			}catch(Exception e){
				e.printStackTrace();
				log("failed", true);
				System.exit(1);
			}
			// Normal returns restore these process-global compression settings.
			ReadWrite.setZipThreads(oldZT);
			ReadWrite.USE_PIGZ=oldUP;
			ReadWrite.USE_UNPIGZ=oldUU;
		}

		log("tadpole finish", true);
	}

	/**
	 * Delegates k-mer read normalization to KmerNormalize.
	 * The target depth controls downsampling of overrepresented reads.
	 *
	 * @param fnameIn input filename containing reads to normalize
	 * @param fnameOut output filename for normalized reads
	 * @param k k-mer size for normalization
	 * @param min minimum depth threshold
	 * @param target target coverage depth
	 * @param hashes number of hash functions to use
	 * @param passes number of normalization passes
	 * @param ecc legacy KmerNormalize error-correction flag
	 * @param prefilter whether to use a KmerNormalize prefilter
	 * @param uselowerdepth whether to normalize by lower depth
	 */
	private void normalize(String fnameIn, String fnameOut, int k, int min, int target, int hashes, int passes, boolean ecc, boolean prefilter, boolean uselowerdepth){
		log("normalization start", true);
		System.err.println("\nNormalization/Error Correction Phase Start");

		ArrayList<String> argList=new ArrayList<String>();

		{
			// Legacy KmerNormalize correction flags retain defaults; CLI ecc selects Tadpole.
			argList.add("ecc="+ecc);
			if(ecc && aecc){argList.add("aecc="+aecc);}
			if(ecc && cecc){argList.add("cecc="+cecc);}
			argList.add("prefilter="+prefilter);
			argList.add("bits="+filterBits);
			argList.add("prebits="+prefilterBits);
			argList.add("hashes="+hashes);
			argList.add("passes="+passes);
			argList.add("target="+target);
			argList.add("k="+k);
			argList.add("mindepth="+min);
			argList.add("maxdepth="+target);
			argList.add("minprob="+minprob);
			argList.add("dp="+depthPercentile);
			argList.add("in="+fnameIn);
			argList.add("interleaved="+paired);
			argList.add("out="+fnameOut);
			argList.add("uld="+uselowerdepth);
		}

		String[] normargs=argList.toArray(new String[0]);

		{//Run KmerNormalize
			try{
				KmerNormalize.main(normargs);
			}catch(Exception e){
				e.printStackTrace();
				log("failed", true);
				System.exit(1);
			}
		}

		log("normalization finish", true);
	}

	/**
	 * Constructs argv and invokes DemuxByName with {@code tempdir+"%demuxed.fq.gz"},
	 * {@code literalnames=t} and stripped {@code core_} names that route reads to
	 * generated {@code core_demuxed.fq.gz} files.
	 * Demux keys and RenameAndMux prefixes use the same stripped read core.
	 * For a split pair, both use the first mate path after {@code #} expansion.
	 *
	 * @param fnameIn input filename containing multiplexed normalized reads
	 * @param readPaths original read paths used to derive demux keys
	 */
	private void demux(String fnameIn, ArrayList<String> readPaths){
		log("demux start", true);
		System.err.println("\nDemux Phase Start");

//		String dir=ReadWrite.parseRoot(fnameIn);

		ArrayList<String> argList=new ArrayList<String>();

		{
			argList.add("in="+fnameIn);
			argList.add("interleaved="+paired);
			argList.add("out="+tempdir+"%demuxed.fq.gz");
			argList.add("literalnames=t");

			// Include a trailing separator so a read named a_1 cannot match library a_1_.
			// The key supplies the underscore in the unchanged core_demuxed output filename.
			StringBuilder sb=new StringBuilder("names=");
			String comma="";
			for(String s : readPaths){
				sb.append(comma);
				sb.append(readCore(s)).append('_');
				comma=",";
			}
			argList.add(sb.toString());
		}

		String[] args=argList.toArray(new String[0]);

		{//Run DemuxByName
			int oldZT=ReadWrite.MAX_ZIP_THREADS();
			boolean oldUP=ReadWrite.USE_PIGZ;
			boolean oldUU=ReadWrite.USE_UNPIGZ;
			ReadWrite.setZipThreads(Tools.mid(ReadWrite.MAX_ZIP_THREADS(), 2, 4));
			try{
				DemuxByName.main(args);
			}catch(Exception e){
				e.printStackTrace();
				log("failed", true);
				System.exit(1);
			}
			// Normal returns restore these process-global compression settings.
			ReadWrite.setZipThreads(oldZT);
			ReadWrite.USE_PIGZ=oldUP;
			ReadWrite.USE_UNPIGZ=oldUU;
		}

		log("demux finish", true);
	}

	/**
	 * Delegates read/reference pairs to BBMap and writes one covstats file per
	 * library.  Pass {@code 0} maps raw reads; pass {@code 1} maps demuxed
	 * normalized reads.
	 *
	 * @param readPaths list of read files to map
	 * @param refnames list of corresponding reference assembly files
	 * @param pass mapping pass number, {@code 0} for raw or {@code 1} for normalized
	 */
	private void map(ArrayList<String> readPaths, ArrayList<String> refnames, int pass){
		log("map start", true);
		System.err.println("\nMapping Phase Start");

		for(int i=0; i<readPaths.size(); i++){
			final String path=readPaths.get(i);
			final String ref=refnames.get(i);
			final String core=readCore(path);
			final String demuxed=tempdir+core+"_demuxed.fq.gz";
			final String dir=(outdir==null ? "" : outdir);

			final String infile=(pass==0 ? path : demuxed);

			ArrayList<String> argList=new ArrayList<String>();

			{
				argList.add("in="+infile);
				argList.add("interleaved="+(paired && (pass!=0 || !splitPair(path))));
				argList.add("ref="+ref);
				argList.add("covstats="+dir+core+"_covstats"+pass+".txt");
				argList.add("arrays=t");
				argList.add("nodisk");
				argList.add("ambig="+ambigMode);
				if(kfilter>1){argList.add("kfilter="+kfilter);}
				argList.add("fast");
				argList.add("ow="+overwrite);
				// Coverage is undefined for a zero-length scaffold.
				argList.add("minscaf=1");
			}

			String[] args=argList.toArray(new String[0]);

			{//Run BBMap
				try{
					BBMap.main(args);
				}catch(Exception e){
					e.printStackTrace();
					log("failed", true);
					System.exit(1);
				}
			}
			// Only normal BBMap returns unload mapping state here.
			Data.unloadAll();
		}

		log("map finish", true);
	}

	/**
	 * Invokes FilterByCoverage for each reference, writing clean and dirty FASTA
	 * files according to the configured coverage thresholds.
	 * Every library passes cov1; raw mapping additionally supplies cov0 and minratio.
	 * The first library requests a log header and no append, while later
	 * libraries append without headers.  Null resultsName becomes an empty log
	 * value. Values containing a slash or backslash pass unchanged; other
	 * nonnull values are prefixed with outdir when it is set.
	 *
	 * @param readPaths list of read files used to derive coverage filenames
	 * @param refnames list of assembly files to filter
	 */
	private void filter(ArrayList<String> readPaths, ArrayList<String> refnames){
		//filterbycoverage.sh -Xmx2g in=PUCA.fasta cov=PUCA_stats.txt out=PUCA_clean.fa minc=5 minp=40
		log("filter start", true);
		System.err.println("\nFiltering Phase Start");

		for(int i=0; i<readPaths.size(); i++){
			String path=readPaths.get(i);
			String ref=refnames.get(i);
			String core=readCore(path);
			String dir=(outdir==null ? /*ReadWrite.parseRoot(ref)*/ "" : outdir);
			String stats0=mapRawReads ? (outdir==null ? "" : outdir)+core+"_covstats0.txt" : null;
			String stats1=(outdir==null ? "" : outdir)+core+"_covstats1.txt";
			String results=(resultsName==null ? "" : (resultsName.contains("/") || resultsName.contains("\\") ? resultsName : (outdir==null ? "" : outdir)+resultsName));

			ArrayList<String> argList=new ArrayList<String>();

			{
				argList.add("log="+results);
				argList.add("appendlog="+(i>0));
				argList.add("logheader="+(i==0));
				if(stats0!=null){argList.add("cov0="+stats0);}
				argList.add("cov1="+stats1);
				argList.add("in="+ref);
				argList.add("out="+dir+core+"_clean.fasta");
				argList.add("outd="+dir+core+"_dirty.fasta");
				argList.add("minc="+minc);
				argList.add("minp="+minp);
				argList.add("minr="+minr);
				argList.add("minl="+minl);
				argList.add("basesundermin="+basesUnderMin);
				if(stats0!=null){argList.add("minratio="+minRatio);}
				argList.add("ow="+overwrite);
			}

			String[] args=argList.toArray(new String[0]);

			{//Run filtering
				try{
					FilterByCoverage.main(args);
				}catch(Exception e){
					e.printStackTrace();
					log("failed", true);
					System.exit(1);
				}
			}
		}

		log("filter finish", true);
	}

	/**
	 * Writes a timestamped message to the optional log file.
	 *
	 * @param message message to log
	 * @param append true to append, false to overwrite
	 */
	private void log(String message, boolean append){
		if(logName!=null){
			ReadWrite.writeString(message+", "+timeString()+"\n", logName, append);
		}
	}

	/**
	 * TODO: Some machines are set to UTC rather than PST.
	 *
	 * @return yyyy-MM-dd HH:mm:ss timestamp in the JVM default timezone
	 */
	public static String timeString(){
		SimpleDateFormat sdf=new SimpleDateFormat("yyyy-MM-dd HH:mm:ss");
//		sdf.setTimeZone(TimeZone.getTimeZone("PST"));
		sdf.setTimeZone(TimeZone.getDefault());
		return sdf.format(new Date());
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Null selects detection; otherwise this is the explicit mode for single-file inputs. */
	private Boolean requestedPairing;
	/** Common mode for the merged reads and all generated read files. */
	private boolean paired;
	/** List of input read file paths */
	private final ArrayList<String> readNames=new ArrayList<String>();
	/** List of reference assembly file paths corresponding to read files */
	private final ArrayList<String> refNames=new ArrayList<String>();

	/** Optional file for timestamped pipeline events. */
	private String logName=null;
	/** Summary log path, or bare filename resolved under outdir. */
	private String resultsName="results.txt";
	/** Path prefix for generated pooled and demuxed intermediate files. */
	private String tempdir=(Shared.tmpdir()==null ? "" : Shared.tmpdir());
	/** Path prefix for final generated results. */
	private String outdir=null;

	/*--------------------------------------------------------------*/

	/** K-mer size for mapping pre-filtering */
	private int kfilter=55;
	/** Mode for handling ambiguous mappings during alignment */
	private String ambigMode="random";

	/** Parser read limit for the unused single-threaded helper. Defaults to -1 (unlimited). */
	private long maxReads=-1;

	/** Minimum average coverage required to retain sequences */
	private float minc=3.5f;
	/** Minimum percent of bases covered required to retain sequences */
	private float minp=20;
	/** Minimum number of reads mapped required to retain sequences */
	private int minr=20;
	/** Minimum sequence length required to retain sequences */
	private int minl=500;

	/** Attempt to delete generated intermediates after their consuming calls return.
	 * Defaults to true; the parent argument parser does not expose this setting. */
	private boolean deleteFiles=true;

	/** Error correct by inserting the Tadpole correction stage. */
	private boolean ecct=false;
	/** Whether to use aggressive mode for Tadpole error correction */
	private boolean tadpoleAggressive=false;
	/** Whether to use conservative mode for Tadpole error correction */
	private boolean tadpoleConservative=false;
	/** Whether to pre-allocate memory for Tadpole processing */
	private boolean tadpolePrealloc=true;
	/** K-mer size for Tadpole error correction */
	private int tadpoleK=42;
	/** Prefilter setting for Tadpole error correction */
	private int tadpolePrefilter=1;

	/** Scaffolds will be discarded if there are at least this many bases in windows below a coverage cutoff. */
	private int basesUnderMin=-1;

	/** Percentile of depth distribution to use for coverage calculations */
	private float depthPercentile=0.75f;
	/** Minimum probability threshold for normalization decisions */
	private float minprob=0.5f;
	/** Minimum depth threshold for normalization */
	private int minDepth=2;
	/** K-mer size for normalization */
	private int normK=31;
	/** Target coverage depth for normalization */
	private int normTarget=20;
	/** Number of hash functions for normalization */
	private int normHashes=4;
	/** Number of normalization passes to perform */
	private int normPasses=1;
	/** Number of bits per k-mer for bloom filter during normalization */
	private int filterBits=32;
	/** Number of bits per k-mer for prefilter bloom filter */
	private int prefilterBits=2;
	/** Legacy KmerNormalize error-correction flag; CLI ecc selects Tadpole. */
	private boolean ecc=false;
	/** Legacy conservative KmerNormalize correction flag. */
	private boolean cecc=false;
	/** Legacy aggressive KmerNormalize correction flag. */
	private boolean aecc=false;
	/** Whether to use prefiltering during normalization */
	private boolean prefilter=true;
	/** Whether to normalize by lower depth values */
	private boolean normalizeByLowerDepth=false;

	/** Minimum ratio threshold for coverage-based filtering */
	private double minRatio=1.2f;
	/** Whether to map raw reads before normalization for comparison */
	private boolean mapRawReads=true;

	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Output stream for progress messages and results */
	private PrintStream outstream=System.err;
	/** Verbose flag forwarded to selected reader and file-I/O components. */
	public static boolean verbose=false;
	/** Error latch used only by the unused single-threaded helper. */
	public boolean errorState=false;
	/** Whether to overwrite existing output files */
	private boolean overwrite=true;

}
