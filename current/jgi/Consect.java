package jgi;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashSet;

import dna.AminoAcid;
import fileIO.ByteFile;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.KillSwitch;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.ConcurrentReadInputStream;
import stream.ConcurrentReadOutputStream;
import stream.FASTQ;
import stream.FastaReadInputStream;
import stream.Read;
import structures.ListNum;
import tracker.ReadStats;

/**
 * Generates a consensus from multiple error correction results.
 * Takes an original sequence and multiple error-corrected versions.
 * A position is eligible when there are at least two
 * recognized base-number votes, all those votes agree, and every corrected read spans it.
 * Votes use {@link AminoAcid#baseToNumber}, including U/u as T; bases mapped
 * to negative values abstain. The original read length is retained.
 *
 * @author Brian Bushnell
 * @date October 25, 2016
 */
public class Consect{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Program entry point.
	 * @param args Command-line arguments */
	public static void main(String[] args){
		Timer t=new Timer();
		Consect x=new Consect(args);
		x.process(t);

		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}

	/**
	 * Constructor that parses command-line arguments and initializes the consensus generator.
	 * Validates the requested input and
	 * output streams. The input list needs at least three sources/names:
	 * the original reads followed by two or more corrected versions.
	 *
	 * @param args Command-line arguments including input/output names and
	 * consensus parameters
	 * @throws RuntimeException if the input list is too short, a source or
	 * destination is invalid, or a modeled output file candidate aliases a
	 * non-JAR filesystem input; aliases are rejected for append as well as overwrite
	 */
	public Consect(String[] args){

		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

		//Set shared static variables
		Shared.capBuffers(4);
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());
		FASTQ.FORCE_INTERLEAVED=FASTQ.TEST_INTERLEAVED=false; //Important; should be unset later

		//Create a parser object
		Parser parser=new Parser();

		//Parse each argument
		for(int i=0; i<args.length; i++){
			String arg=args[i];

			//Break arguments into their constituent parts, in the form of "a=b"
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(a.equals("in") || a.equals("in")){
				assert(b!=null) : "Bad parameter: "+arg;
				in.clear();
				String[] split2=b.split(",");
				for(String s : split2){in.add(s);}
			}else if(a.equals("cq") || a.equals("changequality")){
				changeQuality=Parse.parseBoolean(b);
			}else if(parser.parse(arg, a, b)){//Parse standard flags in the parser
				//do nothing
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(new File(arg).exists()){
				in.add(arg);
			}else if(a.equals("parse_flag_goes_here")){
				//Set a variable here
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
			append=ReadStats.append=parser.append;

			out=parser.out1;

			extin=parser.extin;
			extout=parser.extout;
		}

		assert(FastaReadInputStream.settingsOK());

		//Ensure there is an input file
		if(in==null || in.size()<3){throw new RuntimeException("\nError - at least three input files are required; one original and two error-corrected.");}

		//Adjust the number of threads for input file reading
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
			ByteFile.FORCE_MODE_BF2=true;
		}

		//Ensure output files can be written
		if(!Tools.testOutputFiles(overwrite, append, false, out)){
			outstream.println((out==null)+", "+out);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output file "+out+"\n");
		}

		//Ensure input files can be read
		if(!Tools.testInputFiles(false, true, in.toArray(new String[0]))){
			throw new RuntimeException("\nCan't read some input files.\n");
		}

		//Ensure that no file was specified multiple times
		if(!Tools.testForDuplicateFiles(true, in.toArray(new String[0]))){
			throw new RuntimeException("\nSome file names were specified multiple times.\n");
		}

		//Create output FileFormat objects
		ffout=FileFormat.testOutput(out, FileFormat.FASTQ, extout, true, overwrite, append, false);

		//Create input FileFormat objects
		ffin=new FileFormat[in.size()];
		for(int i=0; i<in.size(); i++){
			ffin[i]=FileFormat.testInput(in.get(i), FileFormat.FASTQ, extin, true, true);
		}

		//Ensure that the selected output cannot overwrite an input file.
		checkOutputInputAliases(ffout, ffin);
	}

	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Main processing method that creates consensus sequences from multiple inputs.
	 * Creates input and output streams, processes lockstep read batches, closes
	 * streams, and prints consensus statistics. Each input stream is asserted unpaired.
	 *
	 * @param t timer for tracking execution time and reporting performance
	 */
	void process(Timer t){

		//Create a read input stream
		final ConcurrentReadInputStream[] crisa=new ConcurrentReadInputStream[ffin.length];
		for(int i=0; i<ffin.length; i++){
			crisa[i]=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ffin[i], null, null, null);
			crisa[i].start(); //Start the stream
			if(verbose){outstream.println("Started cris "+i);}
			assert(!crisa[i].paired());
		}

		//Optionally create a read output stream
		final ConcurrentReadOutputStream ros;
		if(ffout!=null){
			final int buff=4;

			ros=ConcurrentReadOutputStream.getStream(ffout, null, qfout, null, buff, null, false);
			ros.start(); //Start the stream
		}else{ros=null;}

		//Reset counters
		readsProcessed=0;
		basesProcessed=0;

		//Process the read streams
		processInner(crisa, ros);

		if(verbose){outstream.println("Finished; closing streams.");}

		//Close the read streams
		for(int i=0; i<crisa.length; i++){
			errorState|=ReadWrite.closeStream(crisa[i]);
		}
		//Close the write streams
		errorState|=ReadWrite.closeStream(ros);

		//Report timing and results
		{
			t.stop();

			outstream.println("Errors Corrected:         \t"+corrections);
			outstream.println("Disagreements:            \t"+disagreements);
			outstream.println();

			outstream.println("Reads With Corrections:   \t"+readsWithCorrections);
			outstream.println("Reads With Disagreements: \t"+readsWithDisagreements);
			outstream.println();

			outstream.println("Reads Fully Corrected:    \t"+readsFullyCorrected);
			outstream.println("Reads Partly Corrected:   \t"+readsPartlyCorrected);
			outstream.println("Reads Not Corrected:      \t"+readsNotCorrected);
			outstream.println("Reads Error Free:         \t"+readsErrorFree);
			outstream.println();

			outstream.println(Tools.timeReadsBasesProcessed(t, readsProcessed, basesProcessed, 8));
		}

		//Throw an exception after printing the summary if an input or output stream reported an error.
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}

	/**
	 * Core processing loop that reads batches of sequences and generates consensus.
	 * Acquires batches in lockstep, modifies the original Read objects, passes
	 * their original list to the optional writer, and returns consumed batch IDs
	 * to the input streams. Matching batch IDs and list sizes are assumed rather
	 * than checked here; consensus asserts matching read IDs within each row.
	 *
	 * @param crisa original stream followed by corrected-read streams
	 * @param ros output stream for consensus reads; may be null
	 */
	void processInner(final ConcurrentReadInputStream[] crisa, final ConcurrentReadOutputStream ros){

		//Prime one batch from every input stream.

		{
			@SuppressWarnings("unchecked")
			ArrayList<Read>[] array=new ArrayList[crisa.length];
			long id=0;
			for(int i=0; i<crisa.length; i++){
				ListNum<Read> ln=crisa[i].nextList();
				if(ln!=null){
					if(verbose){outstream.println("Fetched "+(ln.list==null ? 0 : ln.list.size())+" reads.");}
					array[i]=ln.list;
					id=ln.id;
				}else{
					array[i]=null;
				}
			}
			if(verbose){outstream.println("Finished fetching block.");}

			//As long as there is a nonempty read list...
			while(array[0]!=null && array[0].size()>0){

				ArrayList<Read> readsOut=consensus(array);

				//Output reads to the output stream
				if(ros!=null){ros.add(readsOut, id);}

				//Notify the input stream that the list was used
				for(ConcurrentReadInputStream cris : crisa){
					cris.returnList(id, false);
					if(verbose){outstream.println("Returned a list.");}
				}

				for(int i=0; i<crisa.length; i++){
					ListNum<Read> ln=crisa[i].nextList();
					if(ln!=null){
						if(verbose){outstream.println("Fetched "+(ln.list==null ? 0 : ln.list.size())+" reads.");}
						array[i]=ln.list;
						id=ln.id;
					}else{
						array[i]=null;
					}
				}
				if(verbose){outstream.println("Finished fetching block.");}
			}

			//Notify the input stream that the final list was used
			for(ConcurrentReadInputStream cris : crisa){
				cris.returnList(id, true);
				if(verbose){outstream.println("Returned final list.");}
			}
		}

		//The final batch ID has been returned to each input stream.

	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Applies consensus to every read row in matching input batches.
	 * Mutates the Read objects in {@code array[0]} without replacing or reordering
	 * the list entries, then returns that same original list.
	 * @param array original-read batch followed by corresponding corrected batches
	 * @return the original list, containing the modified original Read objects
	 */
	private ArrayList<Read> consensus(ArrayList<Read>[] array){
		Read[] row=new Read[array.length];
		for(int i=0, max=array[0].size(); i<max; i++){
			for(int j=0; j<array.length; j++){
				row[j]=array[j].get(i);
			}
			consensus(row);
		}
		return array[0];
	}

	/**
	 * Rejects modeled output file candidates that alias non-JAR filesystem inputs,
	 * including append destinations. JAR input URLs are skipped before path conversion.
	 */
	private static void checkOutputInputAliases(final FileFormat ffout, final FileFormat[] ffin){
		if(ffout==null || ffin==null){return;}
		final ArrayList<String> outputNames=outputFileNames(ffout);
		if(outputNames.isEmpty()){return;}
		for(final FileFormat ff : ffin){
			if(ff==null){continue;}
			final String inputName=ff.name();
			if(inputName==null || inputName.startsWith("jar:")){continue;}
			for(final String outputName : outputNames){
				if(isSameFile(outputName, inputName)){
					throw new RuntimeException("\nOutput file "+ffout.name()+
						" aliases input file "+inputName+".\n");
				}
			}
		}
	}

	/**
	 * Returns modeled regular-filesystem paths the active read-output writer
	 * routes can open. This models stream, helper and raw filename routing from
	 * the selected FileFormat and static writer flags without probing installed
	 * helper binaries.
	 */
	private static ArrayList<String> outputFileNames(final FileFormat ffout){
		final String name=ffout.name();
		final LinkedHashSet<String> names=new LinkedHashSet<String>();
		if(name==null || name.equals("/dev/null")){return new ArrayList<String>();}

		final boolean readStreamSam=ffout.samOrBam() && ReadWrite.USE_READ_STREAM_SAM_WRITER;
		if(ffout.stdio() && !readStreamSam){return new ArrayList<String>();}

		if(ffout.bam()){
			if(readStreamSam){
				if(guaranteedNativeBamOut()){
					addBgzipOutputNames(names, name);
				}else{
					if(ReadWrite.ALLOW_NATIVE_BAM_OUT){addBgzipOutputNames(names, name);}
					addProcessOutputName(names, name);
				}
			}else{
				if(ReadWrite.ALLOW_NATIVE_BAM_OUT){
					addLiteralOutputName(names, name);
				}else{
					addProcessOutputName(names, name);
					addGetOutputStreamNames(names, name, ffout.allowSubprocess());
				}
			}
		}else{
			addGetOutputStreamNames(names, name, ffout.allowSubprocess());
		}
		return new ArrayList<String>(names);
	}

	/** Models ReadWrite.getOutputStream's suffix and static-flag dispatch. */
	private static void addGetOutputStreamNames(final LinkedHashSet<String> names,
			final String name, boolean allowSubprocess){
		allowSubprocess=(allowSubprocess && Shared.threads()>1);
		if(gzipSuffix(name)){
			addGzipOutputNames(names, name, allowSubprocess);
		}else if(name.endsWith(".zip")){
			addRawOutputName(names, name);
		}else if(ReadWrite.PROCESS_BZ2 && name.endsWith(".bz2")){
			if(ReadWrite.RAWMODE){
				addRawOutputName(names, name);
				return;
			}
			if(ReadWrite.USE_LBZIP2 || ReadWrite.USE_PBZIP2 || ReadWrite.USE_BZIP2){
				addProcessOutputName(names, name);
			}
		}else if(ReadWrite.USE_ZSTD && name.endsWith(".zst")){
			addProcessOutputName(names, name);
		}else if(ReadWrite.PROCESS_XZ && name.endsWith(".xz")){
			addRawOutputName(names, name);
		}else if(name.endsWith(".dsrc")){
			if(ReadWrite.RAWMODE){
				addRawOutputName(names, name);
				return;
			}
			if(ReadWrite.USE_DSRC){addLiteralOutputName(names, name);}
		}else if(ReadWrite.USE_FQZ && name.endsWith(".fqz")){
			addProcessOutputName(names, name);
		}else if(ReadWrite.USE_ALAPY && name.endsWith(".ac")){
			addLiteralOutputName(names, name);
		}else{
			addRawOutputName(names, name);
		}
	}

	/** Models the raw, pigz/gzip and BGZIP choices reachable from gzip suffixes. */
	private static void addGzipOutputNames(final LinkedHashSet<String> names,
			final String name, final boolean allowSubprocess){
		final boolean bgzipPossible=ReadWrite.USE_BGZF &&
			(ReadWrite.ALLOW_NATIVE_BGZF || ReadWrite.USE_BGZIP);
		final boolean bgzipGuaranteed=ReadWrite.USE_BGZF && ReadWrite.ALLOW_NATIVE_BGZF;
		if(bgzipPossible &&
				(ReadWrite.FORCE_BGZIP || (ReadWrite.PREFER_BGZIP && ReadWrite.ZIPLEVEL<10))){
			addBgzipOutputNames(names, name);
			if(bgzipGuaranteed){return;}
		}
		if(ReadWrite.FORCE_PIGZ || allowSubprocess){
			if(bgzipPossible && (name.endsWith(".vcf.gz") || name.endsWith(".sam.gz") ||
					(ReadWrite.PREFER_BGZIP && ReadWrite.ZIPLEVEL<10))){
				addBgzipOutputNames(names, name);
				if(bgzipGuaranteed){return;}
			}
			if(ReadWrite.USE_PIGZ){addProcessOutputName(names, name);}
			if(bgzipPossible){
				addBgzipOutputNames(names, name);
				if(bgzipGuaranteed){return;}
			}
			if(ReadWrite.USE_GZIP){addProcessOutputName(names, name);}
		}
		addRawOutputName(names, name);
	}

	/** Models getBgzipStream's native/raw and helper-process alternatives. */
	private static void addBgzipOutputNames(final LinkedHashSet<String> names, final String name){
		addRawOutputName(names, name);
		if(ReadWrite.USE_BGZIP && !guaranteedNativeBgzfOut()){
			addProcessOutputName(names, name);
		}
	}

	/** True when BamWriter is selected without any runtime helper availability check. */
	private static boolean guaranteedNativeBamOut(){
		return ReadWrite.ALLOW_NATIVE_BAM_OUT && ReadWrite.PREFER_NATIVE_BAM_OUT;
	}

	/** True when getBgzipStream is guaranteed to use a raw/native writer candidate. */
	private static boolean guaranteedNativeBgzfOut(){
		return !ReadWrite.USE_BGZIP || (ReadWrite.ALLOW_NATIVE_BGZF &&
			ReadWrite.PREFER_NATIVE_BGZF_OUT && ReadWrite.ZIPLEVEL<=5);
	}

	/** Helper processes inherit exact stdout aliases; other outputs use the name. */
	private static void addProcessOutputName(final LinkedHashSet<String> names, final String name){
		if(!isProcessStdout(name)){addLiteralOutputName(names, name);}
	}

	/** Direct helper and literal process names are file candidates. */
	private static void addLiteralOutputName(final LinkedHashSet<String> names, final String name){
		if(name!=null){names.add(name);}
	}

	/** The raw file target after stream, devnull and pipe-name handling. */
	private static void addRawOutputName(final LinkedHashSet<String> names, String name){
		if(name.equals("stdout") || name.startsWith("stdout.") ||
				name.equals("stderr") || name.startsWith("stderr.")){
			return;
		}
		if(name.startsWith("/dev/null/")){name="/dev/null/";}
		addLiteralOutputName(names, name.indexOf('|')>=0 ? name.replace('|', '_') : name);
	}

	/** True for helper process paths that inherit stdout rather than opening a file. */
	private static boolean isProcessStdout(final String name){
		return name.equals("stdout") || name.startsWith("stdout.");
	}

	/** BGZF aliases need the same gzip-compatible stream dispatch as ReadWrite. */
	private static boolean gzipSuffix(final String name){
		return name.endsWith(".gz") || name.endsWith(".gzip") ||
			name.endsWith(".bgz") || name.endsWith(".bgzip");
	}

	/**
	 * Tests file identity without normalizing away path components before symlinks.
	 * A missing output or input candidate returns false; other identity failures
	 * remain loud.
	 */
	private static boolean isSameFile(final String a, final String b){
		final Path pa=Paths.get(a);
		final Path pb=Paths.get(b);
		try{
			Files.readAttributes(pa, BasicFileAttributes.class);
			return Files.isSameFile(pa, pb);
		}catch(final NoSuchFileException nsfe){
			return false;
		}catch(final IOException ioe){
			throw new RuntimeException("Could not compare output file "+a+
				" to input file "+b, ioe);
		}
	}

	/**
	 * Applies position-based votes to one original read, retaining its length.
	 * At least two corrected reads must supply nonnegative base-number votes;
	 * negative mappings abstain, and U/u maps to T. A winning base is written only
	 * when all votes agree and every corrected read spans the position. With at
	 * least two votes, split votes or any short corrected read count as a disagreement.
	 * A correction is counted only when the winning base number differs from the
	 * original's number, even if writing the canonical base changes its spelling.
	 * @param reads aligned read versions, with the original at index zero
	 * @return number of counted base-number corrections in this original read
	 */
	private int consensus(Read[] reads){
		Read original=reads[0];
		byte[] obases=original.bases;
		byte[] oquals=changeQuality ? original.quality : null;

		for(Read r : reads){assert(r.id.equals(original.id)) : "\n"+r.id+"\n"+original.id;}

		readsProcessed++;
		basesProcessed+=obases.length;

		int[] counts=KillSwitch.allocInt1D(4);
		int localCorrections=0;
		int localDisagreements=0;
		for(int pos=0; pos<obases.length; pos++){
			Arrays.fill(counts, 0);
			int sum=0, last=-1, tooShort=0;
			byte qmax=0;
			for(int col=1; col<reads.length; col++){
				Read r=reads[col];
				if(r.length()>pos){
					byte q=(r.quality==null ? 0 : r.quality[pos]);
					byte b=r.bases[pos];
					int x=AminoAcid.baseToNumber[b];
					if(x>=0){
						sum++;
						counts[x]++;
						last=x;
						qmax=Tools.max(q, qmax);
					}
				}else{tooShort++;}
			}
			if(sum>1){
				int maxIndex=Tools.maxIndex(counts);
				int max=counts[maxIndex];
				int x0=AminoAcid.baseToNumber[obases[pos]];

//				if(tooShort>0){
//					if(maxIndex!=x0){localDisagreements++;}
//				}else

				if(max==sum && tooShort==0){
					if(maxIndex!=x0){localCorrections++;}
					obases[pos]=AminoAcid.numberToBase[maxIndex];
					if(oquals!=null){
						oquals[pos]=qmax;
					}
				}else{
					localDisagreements++;
				}
			}
		}

		disagreements+=localDisagreements;
		corrections+=localCorrections;

		if(localDisagreements+localCorrections>0){

			if(localCorrections>0){
				readsWithCorrections++;
			}

			if(localDisagreements>0){
				readsWithDisagreements++;
				if(localCorrections>0){
					readsPartlyCorrected++;
				}else{
					readsNotCorrected++;
				}
			}else{
				readsFullyCorrected++;
			}
		}else{
			readsErrorFree++;
		}

		return localCorrections;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Input sources/names: one original followed by corrected versions */
	private ArrayList<String> in=new ArrayList<String>();

	/** Output destination for consensus reads */
	private String out=null;

	/** Optional quality-output path; this constructor leaves it unset. */
	private String qfout=null;

	/** Input format override copied from the common parser. */
	private String extin=null;
	/** Output format override copied from the common parser. */
	private String extout=null;

	/** If true, update existing qualities at accepted consensus positions. */
	private boolean changeQuality=false;

	/*--------------------------------------------------------------*/

	/** Number of reads processed during consensus generation, counting only the originals. */
	protected long readsProcessed=0;
	/** Sum of original read lengths processed during consensus generation. */
	protected long basesProcessed=0;

	/** Read limit passed to each input reader; defaults to -1. */
	private long maxReads=-1;

	/**
	 * Read-level outcomes. Fully-corrected reads have corrections and no
	 * disagreements; partly-corrected reads have both; not-corrected reads have
	 * disagreements and no corrections; error-free reads have no counted
	 * corrections or disagreements, not known biological truth.
	 * readsWithCorrections and readsWithDisagreements mean at least one counted
	 * base correction or disagreement, respectively. Quality scores may change
	 * even when no base correction is counted.
	 */
	private long readsFullyCorrected=0;
	private long readsPartlyCorrected=0;
	private long readsNotCorrected=0;
	private long readsErrorFree=0;
	private long readsWithDisagreements=0;
	private long readsWithCorrections=0;

	/** Positions with at least two votes and either a split vote or a short corrected read. */
	private long disagreements=0;
	/** Eligible unanimous positions whose winning base number differs from the original. */
	private long corrections=0;

	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Input file format objects for all input files, in original-then-corrected source order. */
	private final FileFormat[] ffin;

	/** Output file format object, or null when consensus output is disabled. */
	private final FileFormat ffout;

	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Output stream for status messages and statistics */
	private PrintStream outstream=System.err;
	/** Enables additional progress diagnostics. */
	public static boolean verbose=false;
	/** Error flag including accumulated stream-close failures. */
	public boolean errorState=false;
	/** Permission to replace an existing output, copied from the parser. */
	private boolean overwrite=true;
	/** Whether output is appended, copied from the parser. */
	private boolean append=false;
	/** Unused ordering flag retained by this driver. */
	private final boolean ordered=false;

}
