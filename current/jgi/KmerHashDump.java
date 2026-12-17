package jgi;

import java.io.PrintStream;

import dna.AminoAcid;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.Read;
import stream.Streamer;
import stream.StreamerFactory;
import structures.ByteBuilder;
import structures.ListNum;
import tracker.ReadStats;

/**
 * Reads a fasta/fastq file and emits A48-encoded hashes of forward k-mer windows. Other supported sequence inputs use the same windowing code.
 * Each window is packed into a long at two bits per base, then passed to Tools.hash64shift.
 * Negative base-code lookups reset the window; windows do not span reads.
 * For each returned read, its hash records precede those of its mate.
 * Output contains one encoded value per line, without sequence names or qualities.
 * Repeated windows produce repeated hashes in the output stream.
 * Built for Amber's cardinality-estimator work, which needs realistic hash
 * streams but may not touch or reason about biological sequence directly.
 *
 * @author UMP45
 * @date July 5, 2026
 */
public class KmerHashDump{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Runs the configured dump and closes its diagnostic stream on normal return.
	 * @param args Command-line arguments
	 */
	public static void main(String[] args){
		Timer t=new Timer();
		KmerHashDump x=new KmerHashDump(args);
		x.process(t);
		Shared.closeStream(x.outstream);
	}

	/**
	 * Applies shared preprocessing and local options, configures shared quality and
	 * compression settings, checks file paths, and prepares formats and window constants.
	 * The supported k range, 1 through 31, is checked by assertion.
	 * @param args Arguments before shared preprocessing
	 */
	public KmerHashDump(String[] args){

		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());

		{//Parse the arguments
			final Parser parser=parse(args);
			Parser.processQuality();

			maxReads=parser.maxReads;
			overwrite=ReadStats.overwrite=parser.overwrite;
			append=ReadStats.append=parser.append;

			in1=parser.in1;
			in2=parser.in2;
			out1=parser.out1;
		}

		assert(k>0 && k<=31) : "k must be 1-31 to fit in a 2-bit-packed long; k="+k;

		if(in1==null){throw new RuntimeException("Error - an input file is required.");}
		if(out1==null){throw new RuntimeException("Error - an output file (out=) is required.");}
		if(!Tools.testOutputFiles(overwrite, append, false, out1)){
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output file "+out1+"\n");
		}
		if(!Tools.testInputFiles(false, true, in1, in2)){
			throw new RuntimeException("\nCan't read some input files.\n");
		}
		if(!Tools.testForDuplicateFiles(true, in1, in2, out1)){
			throw new RuntimeException("\nSome file names were specified multiple times.\n");
		}

		ffin1=FileFormat.testInput(in1, FileFormat.FASTQ, null, true, true);
		ffin2=FileFormat.testInput(in2, FileFormat.FASTQ, null, true, true);
		ffout1=FileFormat.testOutput(out1, FileFormat.TXT, null, true, overwrite, append, false);

		shift=2*k;
		mask=(shift>=64 ? -1L : ~((-1L)<<shift));
	}

	/** Parse arguments from the command line. */
	private Parser parse(String[] args){

		Parser parser=new Parser();

		for(int i=0; i<args.length; i++){
			String arg=args[i];

			//Split on the first equals sign so values may contain literal '='.
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(b!=null && b.equalsIgnoreCase("null")){b=null;}

			if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(a.equals("k")){
				k=Integer.parseInt(b);
			}else if(parser.parse(arg, a, b)){//Parse standard flags in the parser
				//do nothing
			}else if(i==0 && Tools.looksLikeInputSequenceStream(arg)){
				parser.in1=arg;
			}else if(i==1 && parser.in1!=null && parser.out1==null){
				parser.out1=arg;
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
			}
		}

		return parser;
	}

	/*--------------------------------------------------------------*/
	/*----------------       Primary Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Consumes returned batches, appending each read's hashes before its mate's.
	 * Normal completion closes the input and writer, stops the timer, and prints
	 * visited-read, scanned-base and appended-hash totals to {@code System.err}.
	 * Retained reader or writer errors are thrown after those summaries.
	 * @param t Timer to stop before reporting
	 * @throws RuntimeException if the retained reader or writer error flag is set
	 */
	private void process(Timer t){
		Streamer st=StreamerFactory.makeStreamer(ffin1, ffin2, true, maxReads,
			false, false, 1);
		ByteStreamWriter bsw=new ByteStreamWriter(ffout1);
		bsw.start();

		ByteBuilder bb=new ByteBuilder();
		st.start();
		for(ListNum<Read> ln=st.nextList(); ln!=null; ln=st.nextList()){
			for(Read r : ln){
				dumpKmerHashes(r, bb);
				//Observed paired output order is read then mate.
				if(r.mate!=null){dumpKmerHashes(r.mate, bb);}
				if(bb.length()>=BUFFER_LIMIT){
					bsw.print(bb);
					bb=new ByteBuilder();
				}
			}
		}
		//Close the input streamer before checking its retained error state.
		st.close();
		errorState|=st.errorState();
		if(bb.length()>0){bsw.print(bb);}
		//Flush and close the writer before adding its retained error state.
		errorState|=bsw.poisonAndWait();

		t.stop();
		System.err.println(Tools.timeReadsBasesProcessed(t, readsIn, basesIn, 8));
		System.err.println("Kmers written:  \t"+kmersOut);

		//Surface retained reader/writer errors after the normal run summaries.
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}

	/**
	 * Slide a k-mer window across a single read using the standard shift-mask
	 * encoding, hash each kmer with Tools.hash64shift, and append the
	 * A48-encoded hash (one per line) to the buffer. Negative baseToNumber
	 * codes reset the window.
	 * Counts the read even when bases are null; nonnull arrays contribute their full length.
	 * Each full window appends one A48 value and newline and increments kmersOut.
	 * @param r Nonnull read whose base array is borrowed without modification
	 * @param bb Existing destination buffer; this method appends without clearing it
	 */
	private void dumpKmerHashes(Read r, ByteBuilder bb){
		readsIn++;
		final byte[] bases=r.bases;
		if(bases==null){return;}
		basesIn+=bases.length;

		long kmer=0;
		int len=0;
		for(int i=0, blen=bases.length; i<blen; i++){
			final byte b=bases[i];
			final long x=AminoAcid.baseToNumber[b];
			if(x<0){
				//Invalid bases break the window until k consecutive valid bases arrive.
				len=0;
				kmer=0;
				continue;
			}
			kmer=((kmer<<2)|x)&mask;
			len++;
			if(len>=k){
				final long hash=Tools.hash64shift(kmer);
				bb.appendA48(hash).nl();
				kmersOut++;
			}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	private String in1=null;
	private String in2=null;
	private String out1=null;

	private FileFormat ffin1;
	private FileFormat ffin2;
	private FileFormat ffout1;

	/** Kmer length; must be 1-31 so the 2-bit-packed kmer fits in a long. */
	private int k=31;
	/** 2*k; number of bits used in the packed kmer. */
	private final int shift;
	/** Mask selecting the low 'shift' bits, isolating the current kmer. */
	private final long mask;

	/** Quit after processing this many input reads; -1 means no limit. */
	private long maxReads=-1;
	/** Flush the output buffer once it reaches this many bytes, checked after a read/mate pair; a pair may exceed it. */
	private static final int BUFFER_LIMIT=1<<20;

	/** Reads visited, including reads with null bases. */
	private long readsIn=0;
	/** Non-null bases scanned. */
	private long basesIn=0;
	/** Hash records appended to the output buffer. */
	private long kmersOut=0;

	private boolean overwrite=false;
	private boolean append=false;
	/** Retained reader/writer error flag checked after closure and normal summaries. */
	private boolean errorState=false;

	private PrintStream outstream=System.err;
	public static boolean verbose=false;

}
