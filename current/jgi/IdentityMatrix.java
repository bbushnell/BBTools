package jgi;

import java.util.ArrayList;

import align2.BandedAligner;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import fileIO.TextStreamWriter;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.ConcurrentCollectionReadInputStream;
import stream.ConcurrentReadInputStream;
import stream.FASTQ;
import stream.Read;
import structures.ListNum;

/**
 * Calculates an all-to-all identity matrix between sequences using alignment.
 * Similarity scores are based on edit distances from the scalar Java banded aligner.
 * Loads all reads and square float matrix storage into memory, fills
 * lower-triangular matrix cells including self-comparisons, and mirrors those
 * cells after all workers finish. When output is configured, writes one
 * read-id-prefixed row per retained read with no header.
 * Matrix cells use unscaled fractions or percent-scaled values. The redirectable
 * status stream defaults to stderr and reports minimum, maximum, and average over
 * off-diagonal comparisons in unscaled fractions. Each lower-triangular comparison
 * is logged directly to stderr.
 *
 * @author Brian Bushnell
 * @date Nov 23, 2014
 */
public class IdentityMatrix {

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	public static void main(String[] args){
		Timer t=new Timer();
		IdentityMatrix x=new IdentityMatrix(args);
		x.process(t);

		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}

	/** Parses command-line flags and resolves single-ended input plus matrix output formats. */
	public IdentityMatrix(String[] args){
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

		FileFormat.PRINT_WARNING=false;
		int maxEdits_=-1;
		int maxWidth_=-1;

		Parser parser=new Parser();
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');//Preserve embedded equals signs in values like output filenames.
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(parser.parse(arg, a, b)){
				//do nothing
			}else if(a.equals("parse_flag_goes_here")){
				//Dormant parser template branch.
				//Set a variable here when adding a real flag.
			}else if(a.equals("edits") || a.equals("maxedits")){maxEdits_=Integer.parseInt(b);
			}else if(a.equals("width") || a.equals("maxwidth")){maxWidth_=Integer.parseInt(b);
			}else if(a.equals("percent")){percent=Parse.parseBoolean(b);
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
		FASTQ.FORCE_INTERLEAVED=false;
		FASTQ.TEST_INTERLEAVED=false;

		maxEdits=maxEdits_==-1 ? BandedAligner.big : maxEdits_;
		maxWidth=maxWidth_==-1 ? (int)(Tools.min(maxEdits, BandedAligner.big)*2L+1) : maxWidth_;

		ffout1=FileFormat.testOutput(out1, FileFormat.TXT, null, true, true, false, false);
		ffin1=FileFormat.testInput(in1, FileFormat.FASTQ, null, true, true);
	}

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/** Loads reads, computes the symmetric matrix, writes it, and reports off-diagonal summaries. */
	void process(Timer t){
		allReads=load();
		Shared.setBufferLen(4);
		ConcurrentCollectionReadInputStream cris=new ConcurrentCollectionReadInputStream(allReads, null, -1);
		cris.start(); //4567

		ArrayList<ProcessThread> threads=new ArrayList<ProcessThread>();
		final int tmax=Tools.max(Shared.threads(), 1);
		for(int i=0; i<tmax; i++){threads.add(new ProcessThread(cris));}
		for(ProcessThread pt : threads){pt.start();}
		for(ProcessThread pt : threads){
			while(pt.getState()!=Thread.State.TERMINATED){
				try{pt.join();}catch(InterruptedException e){
					// TODO Auto-generated catch block
					e.printStackTrace();
				}
			}
		}
		ReadWrite.closeStreams(cris);

		double sum=0;
		long compares=0;
		for(ProcessThread pt : threads){
			sum+=pt.sum;
			compares+=pt.compares;
			minID=Tools.min(minID, pt.minID);
			maxID=Tools.max(maxID, pt.maxID);
		}
		avgID=sum/compares;

		final int numReads=allReads.size();
		for(int i=1; i<numReads; i++){
			Read r1=allReads.get(i);
			assert(r1.numericID==i);
			for(int j=0; j<i; j++){
				Read r2=allReads.get(j);
				assert(r2.numericID==j);
				((float[])r2.obj)[i]=((float[])r1.obj)[j];
			}
		}

		if(ffout1!=null){
			TextStreamWriter tsw=new TextStreamWriter(ffout1);
			tsw.start();
			for(Read r : allReads){
				float[] obj=(float[])r.obj;
				tsw.print(r.id);
				if(percent){
					for(float f : obj){tsw.print(Tools.format("\t%.2f", f));}
				}else{
					for(float f : obj){tsw.print(Tools.format("\t%.4f", f));}
				}
				tsw.print("\n");
				r.obj=null;
			}
			tsw.poisonAndWait();
		}

		t.stop();
		outstream.println("Total Time:                   \t"+t);
		outstream.println("Reads Processed:    "+allReads.size()+" \t"+Tools.format("%.2fk alignments/sec", (allReads.size()*(long)(allReads.size())/(double)(t.elapsed))*1000000));
		outstream.println("Min Similarity:     "+Tools.format("%.5f", minID));
		outstream.println("Max Similarity:     "+Tools.format("%.5f", maxID));
		outstream.println("Avg Similarity:     "+Tools.format("%.5f", avgID));
	}

	/** Fully materializes the single-ended input and records the longest sequence length. */
	private ArrayList<Read> load(){
		Timer t=new Timer();
		final ConcurrentReadInputStream cris;
		{
			cris=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ffin1, null);
			if(verbose){outstream.println("Started cris");}
			cris.start(); //4567
		}
		boolean paired=cris.paired();
		assert(!paired) : "This program is not designed for paired reads.";

		long readsProcessed=0;
		int maxLen=0;
		ArrayList<Read> bigList=new ArrayList<Read>();
		{
			ListNum<Read> ln=cris.nextList();
			ArrayList<Read> reads=(ln!=null ? ln.list : null);

			if(reads!=null && !reads.isEmpty()){
				Read r=reads.get(0);
				assert((ffin1==null || ffin1.samOrBam()) || (r.mate!=null)==cris.paired());
			}

			while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning
				if(verbose){outstream.println("Fetched "+reads.size()+" reads.");}

				for(int idx=0; idx<reads.size(); idx++){
					final Read r1=reads.get(idx);
					bigList.add(r1);
					maxLen=Tools.max(maxLen, r1.length());

					readsProcessed++;
				}

				cris.returnList(ln);
				if(verbose){outstream.println("Returned a list.");}
				ln=cris.nextList();
				reads=(ln!=null ? ln.list : null);
			}
			if(ln!=null){cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());}
		}
		ReadWrite.closeStreams(cris);
		if(verbose){outstream.println("Finished loading "+readsProcessed+" sequences.");}

		longestSequence=maxLen;
		t.stop();
		outstream.println("Load Time:                    \t"+t);

		return bigList;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Worker Threads        ----------------*/
	/*--------------------------------------------------------------*/

	/** Fills lower-triangular cells and publishes local off-diagonal statistics. */
	private class ProcessThread extends Thread {

		ProcessThread(ConcurrentReadInputStream cris_){
			cris=cris_;
			maxEdits2=Tools.min(maxEdits, longestSequence);
			int width=Tools.min(maxEdits2*2+1, maxWidth);
			bandy=BandedAligner.makeBandedAligner(width);
		}

		@Override
		public void run(){
			final int numReads=allReads.size();
			ListNum<Read> ln=cris.nextList();
			ArrayList<Read> reads=(ln!=null ? ln.list : null);

			if(reads!=null && !reads.isEmpty()){
				Read r=reads.get(0);
				assert((ffin1==null || ffin1.samOrBam()) || (r.mate!=null)==cris.paired());
			}

			double sum_=0;
			long compares_=0;
			double minID_=1, maxID_=0;

			while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning
				if(verbose){outstream.println("Fetched "+reads.size()+" reads.");}

				for(int idx=0; idx<reads.size(); idx++){
					final Read r1=reads.get(idx);
					float[] obj=new float[numReads];
					r1.obj=obj;
					for(Read r2 : allReads){
						if(r2.numericID>r1.numericID){break;}
//						int edits=bandy.alignQuadruple(r1.bases, r2.bases, maxEdits2, false);
						int edits=bandy.alignQuadrupleProgressive(r1.bases, r2.bases, 10, maxEdits2, false);
						System.err.println(r1.id+"->"+r2.id+": Edits="+edits);// Pair diagnostic.
						float editRate=edits/(float)Tools.max(r1.length(), r2.length());
						float similarity=1-editRate;
						if(r1!=r2){
							compares_++;
							sum_+=similarity;
							minID_=Tools.min(minID_, similarity);
							maxID_=Tools.max(maxID_, similarity);
						}
						if(percent){float id=100*similarity; obj[(int)r2.numericID]=id;}else{obj[(int)r2.numericID]=similarity;}
					}
				}

				cris.returnList(ln);
				if(verbose){outstream.println("Returned a list.");}
				ln=cris.nextList();
				reads=(ln!=null ? ln.list : null);
			}
			if(ln!=null){cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());}

			sum=sum_;
			compares=compares_;
			minID=minID_;
			maxID=maxID_;
		}

		private final ConcurrentReadInputStream cris;
		private final BandedAligner bandy;
		private final int maxEdits2;

		/** Worker-local off-diagonal similarity sum for parent folding. */
		private double sum=0;
		/** Worker-local off-diagonal comparison count for parent folding. */
		private long compares=0;
		/** Worker-local off-diagonal extrema for parent folding after join. */
		private double minID=1, maxID=0;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	private String in1=null;
	private String out1=null;

	private final FileFormat ffin1;
	private final FileFormat ffout1;
	private boolean percent=false;

	private ArrayList<Read> allReads;

	/*--------------------------------------------------------------*/

	private long maxReads=-1;
	/** Requested maximum edit distance, before clamping to the longest loaded sequence. */
	private final int maxEdits;
	/** Requested maximum alignment band width. */
	private final int maxWidth;
	/** Longest loaded sequence length, used to clamp worker aligner limits. */
	private int longestSequence;

	/**
	 * Parent-folded minimum, maximum, and average similarity values for off-diagonal
	 * comparisons, reported as unscaled fractions. The maximum similarity value
	 * observed is compared against the initial value 0. The average similarity value
	 * is the sum divided by the comparison count, yielding NaN with no comparisons.
	 */
	private double minID=1, maxID=0, avgID=0;

	/*--------------------------------------------------------------*/

	private java.io.PrintStream outstream=System.err;
	public static boolean verbose=false;
}
