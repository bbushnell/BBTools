package jgi;

import java.io.File;
import java.util.ArrayList;
import java.util.concurrent.atomic.AtomicIntegerArray;
import java.util.concurrent.locks.ReadWriteLock;
import java.util.concurrent.locks.ReentrantReadWriteLock;

import aligner.Aligner;
import aligner.MultiStateAligner9PacBioAdapter2;
import aligner.SingleStateAlignerFlat;
import aligner.SingleStateAlignerFlat2;
import aligner.SingleStateAlignerFlat2Amino;
import aligner.SingleStateAlignerFlat2_1D;
import dna.AminoAcid;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.ConcurrentReadInputStream;
import stream.ConcurrentReadOutputStream;
import stream.FastaReadInputStream;
import stream.Read;
import stream.SamLine;
import stream.SamReadInputStream;
import stream.SiteScore;
import structures.ByteBuilder;
import structures.ListNum;
import template.Accumulator;
import template.ThreadWaiter;

/**
 * Aligns each input read against literal or file-backed query sequences and
 * writes manually constructed headerless SAM text through the attachment writer.
 * Construction eagerly prepares queries and changes shared process configuration.
 * @author Brian Bushnell
 * @date Oct 6, 2014
 */
public class FindPrimers implements Accumulator<FindPrimers.ProcessThread>{

	/** Program entry point for primer finding and alignment.
	 * Closes a redirected diagnostic stream after normal processing returns.
	 * @param args Command-line arguments for configuration */
	public static void main(String[] args){
		Timer t=new Timer();
		FindPrimers x=new FindPrimers(args);
		x.process(t);
		
		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}
	
	/**
	 * Constructs FindPrimers with parsed command-line arguments.
	 * Supports both file-based queries and literal sequence strings, loaded eagerly.
	 * The literal queries are comma-separated.
	 * Query files use format detection with FASTA fallback, independently of the main read limit.
	 * Configures shared buffer/quality settings and publishes a JVM-wide SAM header.
	 * Main alignment input and attachment output start later in {@link #process(Timer)}.
	 * Construction does not restore shared settings if a later step fails.
	 * @param args Command-line arguments containing input files, output paths, and alignment options
	 */
	public FindPrimers(String[] args){
		
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		
		Shared.capBufferLen(8);//Lower the shared buffer-length limit to at most eight.
		
		float cutoff_=0;
		String literal_=null;
		String ref_=null;
		Parser parser=new Parser();
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(a.equals("rcomp")){
				rcomp=Parse.parseBoolean(b);
			}else if(a.equals("usemsa2") || a.equals("msa2")){
				useMSA2=Parse.parseBoolean(b);
			}else if(a.equals("usessa2") || a.equals("ssa2")){
				useSSA2=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("usessa1d") || a.equalsIgnoreCase("ssa1d")){
				useSSA1D=Parse.parseBoolean(b);
			}else if(a.equals("swap")){
				swapQuery=Parse.parseBoolean(b);
			}else if(a.equals("printzeros")){
				printZeros=Parse.parseBoolean(b);
			}else if(a.equals("twocolumn") || a.equals("2column")){
				oneColumn=!Parse.parseBoolean(b);
			}else if(a.equals("onecolumn")){
				oneColumn=Parse.parseBoolean(b);
			}else if(a.equals("addr")){
				addR=Parse.parseBoolean(b);
			}else if(a.equals("replicate") || a.equals("expand")){
				replicateAmbiguous=Parse.parseBoolean(b);
			}else if(a.equals("literal")){
				literal_=b;
			}else if(a.equals("cutoff") || a.equals("minid")){
				cutoff_=Float.parseFloat(b);
				if(cutoff_>1){cutoff_=cutoff_/100;}
				assert(cutoff_>=0 && cutoff_<=1) : "Cutoff should range from 0 to 1";
			}else if(a.equals("primer") || a.equals("query") || a.equals("ref")){
				//Existing paths select query files with FASTA fallback; other values select literal queries.
				if(new File(b).exists()){ref_=b;}else{literal_=b;}
			}else if(a.equals("idhist")){
				outIdHist=b;
			}else if(a.equals("parse_flag_goes_here")){
				//Set a variable here
			}else if(parser.parse(arg, a, b)){
				//do nothing
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
				//				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}
		
		{//Process parser fields
			Parser.processQuality();
			
			maxReads=parser.maxReads;
			in1=parser.in1;
			out1=parser.out1;
		}
		cutoff=cutoff_;
		
		//Build a header from original queries; attachment output does not emit this shared header.
		ArrayList<byte[]> sharedHeader=new ArrayList<byte[]>();
		sharedHeader.add("@HD\tVN:1.4\tSO:unsorted".getBytes());
		if(ref_!=null){//A retained file selection takes precedence over the literal slot.
			ArrayList<Read> list=FastaReadInputStream.toReads(ref_, FileFormat.FASTA, -1);
			int max=0;
			queries=new ArrayList<Read>();
//			assert(false) : list;
			for(int i=0; i<list.size(); i++){
				Read r=list.get(i);
				max=Tools.max(max, r.length());
				if(swapQuery){
					sharedHeader.add(("@SQ\tSN:"+r.name()+"\tLN:"+r.length()).getBytes());
				}
				queries.add(r);
//				if(rcomp){
//					r=r.copy();
//					r.reverseComplement();
//					if(addR){r.id="r_"+r.id;}
//					r.setStrand(1);
//					queries.add(r);
//				}
			}
			maxqlen=max;
		}else if(literal_!=null){
			int max=0;
			String[] s2=literal_.split(",");
			queries=new ArrayList<Read>();
			for(int i=0; i<s2.length; i++){
				Read r=new Read(s2[i].getBytes(), null, "query"+i, i);
				max=Tools.max(max, r.length());
				queries.add(r);
				if(swapQuery){
					sharedHeader.add(("@SQ\tSN:"+r.name()+"\tLN:"+r.length()).getBytes());
				}
			}
			maxqlen=max;
		}else{
			queries=null;
			maxqlen=0;
		}
		
		SamReadInputStream.setSharedHeader(sharedHeader);//Publish the shared reference before generating variants.
		
		if(replicateAmbiguous){//Expand first; unchanged queries may retain their original Read objects.
			queries=Tools.replicateAmbiguous(queries, 1);
		}
		if(Shared.AMINO_IN){rcomp=false;}//Amino input overrides the requested reverse-complement option.
		if(rcomp){//Append one reverse-complement copy per current variant, not copies of appended copies.
			for(int i=0, max=queries.size(); i<max; i++){
				Read r=queries.get(i).copy();
				r.reverseComplement();
				if(addR){r.id="r_"+r.id;}
				r.setStrand(1);
				queries.add(r);
			}
		}
		
//		assert(false) : queries;
		
		ffout1=FileFormat.testOutput(out1, FileFormat.ATTACHMENT, "attachment", true, true, false, ordered);
//		assert(ffout1.type()==FileFormat.ATTACHMENT) : ffout1;
		ffin1=FileFormat.testInput(in1, FileFormat.FASTQ, null, true, true);
	}
	
	/**
	 * Main processing method that executes primer alignment pipeline.
	 * Creates input/output streams, spawns processing threads, and generates statistics.
	 * The attachment-output stream is optional. Both configured streams close after
	 * the workers finish and before normal summary reporting.
	 * A latched worker failure is thrown after stream closure and before writing
	 * the identity histogram or printing normal completion statistics.
	 *
	 * @param t Timer for tracking execution time
	 * @throws RuntimeException If a worker failed and stream closure returned normally
	 */
	void process(Timer t){
		
		final ConcurrentReadInputStream cris;
		{
			cris=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ffin1, null);
			if(verbose){outstream.println("Started cris");}
			cris.start(); //4567
		}
		boolean paired=cris.paired();

		final ConcurrentReadOutputStream ros=makeCros();
		
//		final ByteStreamWriter bsw;
//		if(out1!=null){
//
//			assert(!out1.equalsIgnoreCase(in1) && !out1.equalsIgnoreCase(in1)) : "Input file and output file have same name.";
//			
//			bsw=new ByteStreamWriter(ffout1);
//			bsw.start();
//		}else{bsw=null;}
		
		spawnThreads(cris, ros);
		//JGI-346: Propagate latched worker failure after the existing stream-close step.
//		if(bsw!=null){bsw.poisonAndWait();}
		ReadWrite.closeStreams(cris, ros);
		if(errorState){throw new RuntimeException("FindPrimers terminated after a worker failure; output may be incomplete.");}
		int minid=100;
		{
			ByteBuilder bb=new ByteBuilder();
			bb.append(oneColumn ? ReadWrite.stripToCore(outIdHist) : "ID\tCount").nl();
			for(int i=0; i<idHist.length(); i++){
				int count=idHist.get(i);
				if(count>0 || printZeros){
					if(!oneColumn){bb.append(i).tab();}
					bb.append(count).nl();
					if(count>0){minid=Tools.min(minid, i);}
				}
			}
			if(outIdHist!=null){ReadWrite.writeString(bb, outIdHist);}
		}
		
		if(verbose){outstream.println("Finished.");}
		
		t.stop();
		outstream.println("Time:                         \t"+t);
		outstream.println("Reads Processed:    "+readsProcessed+" \t"+Tools.format("%.2fk reads/sec", (readsProcessed/(double)(t.elapsed))*1000000));
		outstream.println("Average Identity:   "+Tools.format("%.3f%%", (identitySum*100/identityCount)));
		outstream.println("Min Identity:       "+minid);
	}
	
	/**
	 * Creates concurrent output stream for SAM format results.
	 * When output is configured, this starts the attachment writer for manually
	 * constructed headerless SAM text. The processing method owns closure, and
	 * workers borrow the returned stream.
	 *
	 * @return Started writer, or null when the output format is absent
	 */
	private ConcurrentReadOutputStream makeCros(){
		if(ffout1==null){return null;}

		//Select output buffer size based on whether it needs to be ordered
		final int buff=(ordered ? Tools.mid(16, 128, (Shared.threads()*2)/3) : 8);

		final ConcurrentReadOutputStream ros=ConcurrentReadOutputStream.getStream(ffout1, null, buff, null, true);
		ros.start(); //Start the stream
		return ros;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------       Thread Management      ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Spawn process threads, join them, aggregate their counters, and latch unsuccessful completion. */
	private void spawnThreads(final ConcurrentReadInputStream cris, final ConcurrentReadOutputStream ros){
		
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
	}
	/** Merges a joined worker's possibly partial counters and failure flag; the caller supplies locking. */
	@Override
	public final void accumulate(ProcessThread pt){
		readsProcessed+=pt.readsProcessedT;
		basesProcessed+=pt.basesProcessedT;
		readsOut+=pt.readsOutT;
		basesOut+=pt.basesOutT;
		identitySum+=pt.identitySumT;
		identityCount+=pt.identityCountT;
		errorState|=(!pt.success);
	}
	/** Reports whether worker aggregation has left the error flag clear. */
	@Override
	public final boolean success(){return !errorState;}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Worker owning its aligner and scratch buffer while borrowing streams and outer query references. */
	class ProcessThread extends Thread{
		
		//Constructor
		/**
		 * Constructs processing thread with input/output streams.
		 * The worker borrows the streams. The parent processing method closes them.
		 * @param cris_ Started input stream supplying batches
		 * @param ros_ Started attachment writer, or null to skip submission
		 * @param tid_ Thread identifier
		 */
		ProcessThread(final ConcurrentReadInputStream cris_, final ConcurrentReadOutputStream ros_, final int tid_){
			cris=cris_;
			ros=ros_;
			tid=tid_;
		}
		
		/** Called by start(). Marks this worker successful only after processing returns normally. */
		@Override
		public void run(){
			//Process the reads
			processInner();
			
			//Indicate successful exit status
			success=true;
		}
		
		/** Iterate through the reads. Return input batches on normal iteration and exhaustion paths. */
		void processInner(){
			
			//Grab the first ListNum of reads
			ListNum<Read> ln=cris.nextList();

			//Check to ensure pairing is as expected
			if(ln!=null && !ln.isEmpty()){
				Read r=ln.get(0);
//				assert(ffin1.samOrBam() || (r.mate!=null)==cris.paired()); //Historical pairing check
			}

			//As long as there is a nonempty read list...
			while(ln!=null && ln.size()>0){
//				if(verbose){outstream.println("Fetched "+ln.size()+" reads.");} //Historical logging
				
				processList(ln);
				
				//Notify the input stream that the list was used
				cris.returnList(ln);
//				if(verbose){outstream.println("Returned a list.");} //Historical logging
				
				//Fetch a new list
				ln=cris.nextList();
			}

			//Notify the input stream that the final list was used
			if(ln!=null){
				cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
			}
		}
		
		/**
		 * Processes a list of reads by aligning each against query sequences.
		 * Validates reads, performs alignment, and prepares output data. Input reads
		 * must be unpaired. Updates processed and retained counters.
		 * A null writer skips submission; alignment and accounting still occur.
		 * @param ln Borrowed input batch whose read attachments and entries may be modified
		 */
		void processList(ListNum<Read> ln){

			//Grab the actual read list from the ListNum
			final ArrayList<Read> reads=ln.list;
			
			//Loop through each read in the list
			for(int idx=0; idx<reads.size(); idx++){
				final Read r=reads.get(idx);
				assert(r.mate==null);
				
				//Validate reads in worker threads
				if(!r.validated()){r.validate(true);}

				//Track the initial length for statistics
				final int initialLength1=r.length();

				//Increment counters
				readsProcessedT+=r.pairCount();
				basesProcessedT+=initialLength1;
				
				{
					//Reads are processed in this block.
					boolean keep=processRead(r);
					
					if(!keep){reads.set(idx, null);}else{
						readsOutT+=r.pairCount();
						basesOutT+=r.pairLength();
					}
				}
			}

			//Output reads to the output stream
			if(ros!=null){ros.add(reads, ln.id);}
		}
		
		/**
		 * Aligns one unpaired input read against the query sequences.
		 * Selects the highest {@code quickScore}
		 * alignment, with the first candidate winning score ties.
		 * Formats its mapped or fallback record and copies the worker buffer into {@code r.obj}.
		 * The cutoff affects mapped fields and identity averages, not read retention.
		 *
		 * @param r Unpaired input read whose attachment is replaced
		 * @return true on normal return, including when fallback fields are emitted
		 */
		boolean processRead(final Read r){
			
			final int a=0, b=(swapQuery ? maxqlen-1 : r.length()-1);
			int[] max;
			
			SiteScore bestSite=null;
			Read bestQuery=null;
			for(int qnum=0; qnum<queries.size(); qnum++){
				final Read query=queries.get(qnum);
				
//				System.err.println("msa.maxColumns()="+msa.maxColumns()+", msa.maxRows()="+msa.maxRows()+
//						", maxqlen="+maxqlen+", rlen="+r.length()+", qlen="+query.length());
				
				//{rows, maxCol, maxState, maxScore, maxStart}
				if(swapQuery){
					max=msa.fillUnlimited(r.bases, query.bases, a, b, -999999);
				}else{
					max=msa.fillUnlimited(query.bases, r.bases, a, b, -999999);
				}
//				assert(false) : new String(r.bases)+"\n"+new String(queries.get(0).bases);
				
//				System.err.println("\nAligned: "+new String(r.bases).substring(0, 10)+"..."+new String(r.bases).substring(r.bases.length-11)+
//						", "+new String(query.bases).substring(0, 10)+"..."+new String(query.bases).substring(query.bases.length-11));
				
				if(max!=null){
					
					final int rows=max[0];
					final int maxCol=max[1];
					final int maxState=max[2];
//					final int maxScore=max[3];
//					final int maxStart=max[4];
					
					//{score, bestRefStart, bestRefStop}
					//byte[] read, byte[] ref, int refStartLoc, int refEndLoc, int maxRow, int maxCol, int maxState
//					int[] score=msa.score(query.bases, r.bases, a, b, max[0], max[1], max[2]);
					int[] score;
					if(swapQuery){
						score=msa.score(r.bases, query.bases, a, b, rows, maxCol, maxState);
					}else{
						//returns {score, bestRefStart, bestRefStop}
						score=msa.score(query.bases, r.bases, a, b, rows, maxCol, maxState);
					}
					SiteScore ss=new SiteScore(1, query.strand(), score[1], score[2], 1, score[0]);
//					System.err.println("Score: "+ss.quickScore);
					if(bestSite==null || ss.quickScore>bestSite.quickScore){
						bestQuery=query;
						ss.setSlowScore(ss.quickScore);
						ss.score=ss.quickScore;
//						ss.match=msa.traceback(query.bases, r.bases, a, b, score[3], score[4], score[5], false);
						
						//(byte[] read, byte[] ref, int refStartLoc, int refEndLoc, int row, int col, int state)
						//int refStartLoc, int refEndLoc, int row, int col, int state
						if(swapQuery){
							ss.match=msa.traceback(r.bases, query.bases, a, b, rows, maxCol, maxState);
						}else{
							ss.match=msa.traceback(query.bases, r.bases, a, b, rows, maxCol, maxState);
						}
//						System.err.println(new String(ss.match));
//						System.err.println(Read.identity(ss.match));
						bestSite=ss;
					}
				}
			}
			
			ByteBuilder bb2=new ByteBuilder(toBytes(r, bestQuery, bestSite));
			r.obj=bb2;
			
			return true;
		}
		
		/*--------------------------------------------------------------*/
		
		/**
		 * Converts alignment result to SAM format bytes with identity scoring.
		 * Writes the selected alignment into this worker's reusable headerless SAM buffer.
		 * Nonnull sites update bin {@code (int)(100*identity)} before the {@link #cutoff} check.
		 * Only identities meeting cutoff enter the accepted fraction sum and count;
		 * lower identities use fallback fields, and absent sites add no histogram count.
		 * Mapped records include the one-based position, the CIGAR field, and
		 * the identity percentage in the {@code YI:f} tag.
		 *
		 * @param r Input read that was aligned
		 * @param query Selected query, used by mapped records and nonswapped fallback
		 * @param ss SiteScore containing alignment details, or null for the fallback path
		 * @return Borrowed worker buffer, cleared by the next formatting call; copy before retaining
		 */
		private ByteBuilder toBytes(Read r, Read query, SiteScore ss){
			bb.clear();
			if(ss==null){return toBytes(r, query);}
			float identity=Read.identity(ss.match);
			idHist.incrementAndGet((int)(100*identity));
			if(identity<cutoff){return toBytes(r, query);}
			if(swapQuery){
				bb.append(r.id).append('\t');
			}else{
				bb.append(query.id).append('\t');
			}
			bb.append(makeFlag(ss)).append('\t');
			if(swapQuery){
				bb.append(query.id).append('\t');
			}else{
				bb.append(r.id.replace('\t', '_')).append('\t');
			}
			bb.append(Tools.max(0, ss.start)+1).append('\t');
			bb.append(Tools.max(ss.score/query.length(), 4)).append('\t');
			String cigar;
			if(swapQuery){
				cigar=SamLine.toCigar14(ss.match, ss.start, ss.stop, query.length(), r.bases);
//				assert(SamLine.calcCigarReadLength(cigar, true, false)==r.length()) :
//					"cigar="+SamLine.calcCigarReadLength(cigar, true, false)+", r="+r.length()+", q="+query.length()+", swap="+swapQuery+", rid="+r.id;
			}else{
				cigar=SamLine.toCigar14(ss.match, ss.start, ss.stop, r.length(), query.bases);
//				assert(SamLine.calcCigarReadLength(cigar, true, false)==query.length()) :
//					"cigar="+SamLine.calcCigarReadLength(cigar, true, false)+", r="+r.length()+", q="+query.length()+", swap="+swapQuery+", rid="+r.id;
			}
			if(cigar==null){bb.append('*').append('\t');}else{bb.append(cigar).append('\t');}
			bb.append('*').append('\t');
			bb.append('0').append('\t');
			bb.append('0').append('\t');
			
			if(swapQuery){
				if(ss.strand()==Shared.MINUS){
					for(int i=r.bases.length-1; i>=0; i--){bb.append(AminoAcid.baseToComplementExtended[r.bases[i]]);}
					bb.tab();
				}else{
					bb.append(r.bases).append('\t');
				}
			}else{
				bb.append(query.bases).append('\t');
			}
//			assert(ss.strand()!=Shared.MINUS) : bb+"\n"+new String(r.bases);
			bb.append('*').append('\t');
			
			identitySumT+=identity;
			identityCountT++;
			bb.append("YI:f:").append(100*identity, 2);
			
			return bb;
		}
		
		/**
		 * Generates an unmapped SAM entry for an absent or below-cutoff alignment.
		 * Creates a SAM line with the unmapped flag and placeholder fields. Nonswapped
		 * output dereferences the query and requires it to be nonnull.
		 *
		 * @param r Input read
		 * @param query Query supplying the ID and bases when query/target roles are not swapped
		 * @return Borrowed worker buffer, cleared by the next formatting call; copy before retaining
		 */
		private ByteBuilder toBytes(Read r, Read query){
			bb.clear();
//			if(cutoff>0){return bb;}
			if(swapQuery){
				bb.append(r.id).append('\t');
			}else{
				bb.append(query.id).append('\t');
			}
			bb.append(4).append('\t');
			bb.append('*').append('\t');
			bb.append(0).append('\t');
			bb.append(0).append('\t');
			bb.append('*').append('\t');
			bb.append('*').append('\t');
			bb.append('0').append('\t');
			bb.append('0').append('\t');
			
			if(swapQuery){
				bb.append(r.bases).append('\t');
			}else{
				bb.append(query.bases).append('\t');
			}
			bb.append('*').append('\t');
			
//			identitySumT+=f;
//			identityCountT++;
//			bb.append("YI:f:").append(100*f, 2);
			
			return bb;
		}
		
		//Historical comparison note: This seems to be up to 30% faster if the raw class rather than interface is used.
		/** Alignment algorithm instance selected based on input type and configuration.
		 * The worker owns it. Selection checks amino input, useMSA2, useSSA1D, then useSSA2,
		 * with SingleStateAlignerFlat as the fallback.
		 * The independently parsed switches request choices; the first applicable branch wins. */
		Aligner msa=Shared.AMINO_IN ? new SingleStateAlignerFlat2Amino() : useMSA2 ? new MultiStateAligner9PacBioAdapter2() :
			useSSA1D ? new SingleStateAlignerFlat2_1D() : useSSA2 ? new SingleStateAlignerFlat2() : new SingleStateAlignerFlat();
//		SingleStateAlignerFlat msa=new SingleStateAlignerFlat(maxqlen+5, maxqlen+5);
		//Historical comparison scaffolding; the retained speed notes below are not current benchmarks.
		SingleStateAlignerFlat xxx0; //Never fastest
		MultiStateAligner9PacBioAdapter2 xxx1; //Best for indels, but slowest
		SingleStateAlignerFlat2 xxx2; //Fastest for 16S
		SingleStateAlignerFlat2_1D xxx3; //Fastest for 23S
		Aligner xxx9;

		/** Number of reads processed by this thread */
		protected long readsProcessedT=0;
		/** Number of bases processed by this thread */
		protected long basesProcessedT=0;
		
		/** Number of reads retained by this thread, including fallback records, counted before optional writer submission. */
		protected long readsOutT=0;
		/** Number of bases retained by this thread, counted before optional writer submission. */
		protected long basesOutT=0;
		
		/** Sum of identity fractions for this worker's selected alignments meeting cutoff. */
		double identitySumT=0;
		/** Count of alignments selected by this worker that meet cutoff. */
		long identityCountT=0;
		
		/** True only if this thread has completed successfully */
		boolean success=false;
		
		/** Reusable ByteBuilder for constructing SAM format output lines. processRead copies its bytes before attaching a record. */
		private ByteBuilder bb=new ByteBuilder(1000);
		
		/** Shared input stream. The worker borrows it and returns batches on the normal processing path. */
		private final ConcurrentReadInputStream cris;
		/** Shared output stream, or null. The worker borrows it and the parent processing method closes it. */
		private final ConcurrentReadOutputStream ros;
		/** Thread ID */
		final int tid;
	}
	
	/**
	 * Creates SAM flag value from alignment strand information.
	 * Sets reverse complement flag for minus strand alignments.
	 * @param ss SiteScore containing strand information
	 * @return SAM flag bits with strand information
	 */
	public static int makeFlag(SiteScore ss){
		int flag=0;
		if(ss.strand()==Shared.MINUS){flag|=0x10;}
		return flag;
	}
	
	/*--------------------------------------------------------------*/
	
	/** Input file path for sequences to align */
	private String in1=null;
	/** Output file path for SAM format results carried as headerless text attachments */
	private String out1=null;
	/** Output file path for identity histogram. Workers update the histogram even when no file is configured. */
	private String outIdHist=null;
	/** Thread-safe histogram of alignment identity percentages (0-100).
	 * Counts selected nonnull alignments in bins {@code (int)(100*identity)} before the cutoff check.
	 * The reported minimum includes below-cutoff bins and remains 100 when every bin is empty. */
	private AtomicIntegerArray idHist=new AtomicIntegerArray(101);
	
	/** Minimum identity threshold for mapped fields and accepted averages. Lower identities use fallback fields. */
	private final float cutoff;
	/** Whether to include reverse complement of queries in alignment */
	private boolean rcomp=true;
	/** Whether to expand ambiguous nucleotides in queries */
	private boolean replicateAmbiguous=false;
	/** Whether to swap query and target roles in alignment output and during alignment. */
	private boolean swapQuery=false;
	/** Whether to add 'r_' prefix to reverse complement query names */
	private boolean addR=false;
	/** Whether to include zero counts in identity histogram output */
	private boolean printZeros=true;
	/** Whether to output identity histogram in single column format */
	private boolean oneColumn=false;
	/** Whether to use MultiStateAligner9PacBioAdapter2 for alignment. Amino input takes priority. */
	private boolean useMSA2=false;
	/** Whether to use SingleStateAlignerFlat2 for alignment by default, below amino input, useMSA2 and useSSA1D. */
	private boolean useSSA2=true;
	/** Whether to use SingleStateAlignerFlat2_1D for alignment. It follows amino input and useMSA2, and precedes useSSA2. */
	private boolean useSSA1D=false;
	
	/** File format for input sequence file */
	private final FileFormat ffin1;
	/** File format for output SAM text carried as headerless attachments */
	private final FileFormat ffout1;
	/** List of query/primer sequences to align against input reads. Workers share the prepared variants for the duration of processing. */
	private ArrayList<Read> queries;
	/** Maximum length among the original query entries, measured before variant generation. */
	private final int maxqlen;
	/** Supplies ThreadWaiter's lock for startup/join and counter aggregation. */
	@Override
	public final ReadWriteLock rwlock(){return rwlock;}
	/** Read-write lock for coordinating thread access.
	 * The read lock covers worker startup and join. The write lock covers calling-thread aggregation. */
	private final ReadWriteLock rwlock=new ReentrantReadWriteLock();
	
	/*--------------------------------------------------------------*/
	
	/** Total number of reads processed across all threads */
	protected long readsProcessed=0;
	/** Total number of bases processed across all threads */
	protected long basesProcessed=0;
	
	/** Total number of reads retained across all threads, including fallback records and runs without a writer. */
	protected long readsOut=0;
	/** Total number of bases in retained reads across all threads, counted before optional writer submission. */
	protected long basesOut=0;

	/** Maximum number of reads to process (-1 for unlimited) */
	private long maxReads=-1;
	
	/** Sum of selected identity fractions meeting cutoff for average calculation. The reported average is converted to percent. */
	double identitySum=0;
	/** Count of alignments selected and meeting cutoff for average calculation. A zero count yields NaN. */
	long identityCount=0;
	
	/** Whether output should maintain input order */
	boolean ordered=true;
	/** Latched worker or aggregation error during processing. Stream closure's returned error flag is discarded. */
	boolean errorState=false;
	
	/*--------------------------------------------------------------*/
	
	/** Output stream for status messages and statistics */
	private java.io.PrintStream outstream=System.err;
	/** Whether to print verbose status messages during execution */
	public static boolean verbose=false;
	
}
