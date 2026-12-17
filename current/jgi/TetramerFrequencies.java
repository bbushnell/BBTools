package jgi;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.ArrayBlockingQueue;

import bin.BinObject;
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
import simd.Vector;
import stream.ConcurrentReadInputStream;
import stream.Read;
import structures.ByteBuilder;
import structures.ListNum;

/**
 * Calculates k-mer frequencies in sequences using a sliding window approach.
 * Processes reads to generate frequency profiles across sequence windows with
 * configurable step size and window dimensions. Defaults to tetramers (4-mers).
 * Reverse-complement pairs share one output column.
 * Supports GC compensation and both count and frequency output formats.
 * Output can use raw counts, raw fractions, rounded GC-compensated counts,
 * or GC-compensated fractions that may not sum to 1 when GC groups are absent.
 * @author syao
 * @contributor Brian Bushnell
 */
public class TetramerFrequencies{
	
	/** Runs TetramerFrequencies and restores the previous shared thread cap on normal completion. */
	public static void main(String[] args){

		System.out.println("Start Tetramer Frequencies analysis ...");
		
		final int oldThreads=Shared.threads();
		Shared.capThreads(16);

		Timer t=new Timer();

		//Create an instance of this class
		TetramerFrequencies x=new TetramerFrequencies(args);

		//Run the object
		x.process(t);

		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
		
		Shared.setThreads(oldThreads);
	}

	/** Parses arguments, prepares input metadata/output, and initializes k-mer remaps. */
	public TetramerFrequencies(String[] args){

		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

		int k_=4;
		Parser parser=new Parser();
		for(String arg : args){
			String[] split=arg.split("=");
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(a.equals("s") || a.equals("step")){
				step=Integer.parseInt(b);
			}else if(a.equals("w") || a.equals("window")){
				winSize=Integer.parseInt(b);
			}else if(a.equals("out") || a.equals("freq")){
				out1=b;
			}else if(a.equals("dropshort")){
				keepShort=!Parse.parseBoolean(b);
			}else if(a.equals("keepshort") || a.equals("short")){
				keepShort=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("gc")){
				printGC=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("float") || a.equals("floats") || a.equals("fraction")){
				printFloats=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("gccomp") || a.equals("comp") || a.equals("compensate")
					|| a.equalsIgnoreCase("gccompensate") || a.equalsIgnoreCase("gccompensated")
					|| a.equals("compensated")){
				gcCompensate=Parse.parseBoolean(b);
			}else if(a.equals("k")){
				k_=Integer.parseInt(b);
			}else if(parser.parse(arg, a, b)){
				//do nothing
			}else{
				throw new RuntimeException("Unknown argument "+arg);
			}
		}

		{//Process parser fields
			Parser.processQuality();

			maxReads=parser.maxReads;
			in1=parser.in1;
		}

		k=k_;
		ffin1=FileFormat.testInput(in1, FileFormat.FASTQ, null, true, true);
		assert(ffin1!=null) : "No input file.";
		assert(ffin1.exists() && ffin1.canRead()) : "Cannot read input file "+in1+".";


		if(out1==null || out1.equals("")){
			out1="stdout";
		}
		
		remap=BinObject.makeRemap(k);
		canonicalKmers=Tools.max(remap)+1;
		gcmap=BinObject.gcmap(k, remap);
		
		threads=Tools.mid(1, Shared.threads(), 32);
		inq=new ArrayBlockingQueue<Line>(threads+1);
		
		FileFormat ff=FileFormat.testOutput(out1, FileFormat.TEXT, null, true, true, false, true);
		// initialize the class member ByteStreamWriter here, so no need of keep results in memory
		// Workers still buffer each group of windows before submitting it.
		bsw=new ByteStreamWriter(ff);
		bsw.start();
		
		ByteBuilder header=header().nl();
		bsw.add(header, nextID);
		nextID++;
	}

	/** Streams primary reads, queues their windows, then closes output before input. */
	void process(Timer t){
		
		ArrayList<PrintThread> alpt=spawnThreads();

		final ConcurrentReadInputStream cris;
		{
			cris=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ffin1, null);
			cris.start();
		}

		long readsProcessed=0;
		{
			ListNum<Read> ln=cris.nextList();
			ArrayList<Read> reads=(ln!=null ? ln.list : null);

			if(reads!=null && !reads.isEmpty()){
				Read r=reads.get(0);
				assert((ffin1==null || ffin1.samOrBam()) || (r.mate!=null)==cris.paired());
			}

			while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning
				if(verbose){outstream.println("Fetched "+reads.size()+" reads.");}

				for(Read r1 : reads){
					windowedTetramerProfile(r1.bases, r1.id);
					readsProcessed++;
				}

				cris.returnList(ln);
				if(verbose){
					outstream.println("Returned a list.");
				}
				ln=cris.nextList();
				reads=(ln!=null ? ln.list : null);
			}

			if(ln!=null){
				cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
			}
		}
		
		putLine(POISON_LINE);
		waitForFinish(alpt);

		// close the output file
		bsw.poisonAndWait();

		ReadWrite.closeStream(cris);
		if(verbose){outstream.println("Finished.");}

		t.stop();
		outstream.println("Time:                         \t"+t);
		outstream.println("Reads Processed:    "+readsProcessed+" \t"+Tools.format("%.2fk reads/sec", (readsProcessed/(double)(t.elapsed))*1000000));
	}

	/**
	 * Queues groups of successive, possibly overlapping windows from one read.
	 * Coordinates are 0-based and exclusive-ended until formatted by append().
	 */
	private void windowedTetramerProfile(byte[] bases, String header){
		int sidx=0;
		int eidx=winSize<1 ? bases.length : Tools.min(bases.length, winSize);
		
		while(eidx<=bases.length){
			Line line=new Line(header, bases, sidx, eidx, nextID);
			putLine(line);
			sidx+=windowsPerLine*step;
			eidx+=windowsPerLine*step;
			nextID++;
		}
	}
	
	/**
	 * Appends one output row to a caller-owned builder with a displayed
	 * 1-based inclusive range, reading caller-owned counts without clearing them.
	 */
	void append(Line line, int[] counts, float gc, ByteBuilder bb){
		bb.append(line.header);
		bb.tab();
		bb.append(line.sidx+1);
		bb.append('-');
		bb.append(line.eidx);
		if(printGC){
			bb.tab().append(gc, 4);
		}
		if(printFloats){
			if(gcCompensate){
				float[] freqs=Vector.compensate(counts, k, gcmap);
				for(float f: freqs){
					bb.tab();
					bb.append(f, 5);
				}
			}else{
				long sum=Tools.sum(counts);
				float inv=1f/Math.max(1, sum);
				for(int cnt: counts){
					bb.tab();
					bb.append(cnt*inv, 5);
				}
			}
		}else{
			if(gcCompensate){
				long sum=Tools.sum(counts);
				float[] freqs=Vector.compensate(counts, k, gcmap);
				for(float f: freqs){
					bb.tab();
					bb.append(Math.round(f*sum));
				}
			}else{
				for(int cnt: counts){
					bb.tab();
					bb.append(cnt);
				}
			}
		}
		bb.nl();
	}
	
	// factor this out so we can work on reads
	/**
	 * Increments caller-owned canonical k-mer counts for bases[startidx,endidx)
	 * without clearing them, and returns the same counts array. Resets the rolling
	 * k-mer on ambiguous bases and treats U as T. Sets gc[0] to the C+G fraction
	 * of mapped A/C/G/T bases, or zero if none are recognized.
	 */
	public int[] countKmers(byte[] bases, int startidx, int endidx, int[] counts, float[] gc){
		final int mask=(1<<(2*k))-1;
		final int[] acgtn=new int[5];
		
		int len=0, kmer=0;
		for(int i=startidx; i<endidx; i++){
			int x=AminoAcid.baseToNumberACGTother[bases[i]];
			acgtn[x]++;
			kmer=((kmer<<2)|x)&mask;//Reset rolling state below for ambiguous bases; skip their k-mer count.
			if(x<4){
				len++;
				if(len>=k){
					int idx=remap[kmer];
					counts[idx]++;
				}
			}else{
				len=0;
				kmer=0;
			}
		}

		int gcCount=acgtn[1]+acgtn[2];
		int atCount=acgtn[0]+acgtn[3];
		gc[0]=gcCount/Math.max(1f, (gcCount+atCount));
		return counts;
	}
	
	/** Builds the output header with one column per canonical reverse-complement. */
	public ByteBuilder header(){
		ByteBuilder bb=new ByteBuilder();

		bb.append("scaffold");
		bb.append("\trange");
		if(printGC){bb.append("\tGC");}

		final int limit=(1<<(2*k));
		for(int kmer=0; kmer<limit; kmer++){
			if(kmer<=AminoAcid.reverseComplementBinaryFast(kmer, k)){
				bb.tab().append(AminoAcid.kmerToString(kmer, k));
			}
		}
		return bb;
	}

	/** Prints dormant in-class help text kept consistent with the launcher. */
	public static void printHelp(){
		List<String> helplist=new ArrayList<String>();
		helplist.add("Program Name: TetramerFrequencies");
		helplist.add("By default, canonical DNA tetramers are counted for each window.");
		helplist.add("Reverse-complement pairs share one column. U is treated as T.");
		helplist.add("K-mers spanning N or other ambiguous bases are ignored.");
		helplist.add("Ignored bases are excluded from the GC denominator.");
		helplist.add("Usage: tetramerfreq.sh in=<input file> out=<output file> step=500 window=2000");
		helplist.add("in=<file>           DNA sequence input file");
		helplist.add("out/freq=<file>     Output file name");
		helplist.add("step/s=INT          Step size; must be positive (default 500)");
		helplist.add("window/w=INT        Window size; <=0 uses one whole-sequence row (default 2kb)");
		helplist.add("                    For positive sizes, a final partial window is omitted");
		helplist.add("short/keepshort=T/F Print rows for sequences shorter than the window (default F)");
		helplist.add("dropshort=T/F       Suppress rows for sequences shorter than the window (default T)");
		helplist.add("k=INT               Kmer length (default 4)");
		helplist.add("gc=T/F              Print a GC column in the output");
		helplist.add("float/floats/fraction=T/F");
		helplist.add("                    Output fractions instead of counts");
		helplist.add("comp/gccomp/compensate=T/F");
		helplist.add("                    GC-compensate k-mer values");
		helplist.add("float=F comp=F      Raw counts");
		helplist.add("float=T comp=F      Raw fractions");
		helplist.add("float=F comp=T      Rounded GC-compensated counts");
		helplist.add("float=T comp=T      GC-compensated fractions");
		helplist.add("                    GC-compensated fractions may not sum to 1");
		System.out.println(String.join("\n", helplist));
	}

	/*--------------------------------------------------------------*/
	/*----------------           Queueing           ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Blocks until a line is available from the input queue. */
	final Line takeLine(){
		Line line=null;
		while(line==null){
			try{
				line=inq.take();
			}catch(InterruptedException e){
				e.printStackTrace();
			}
		}
//		System.err.println("takeLine("+line.id+")");
		return line;
	}
	
	/** Enqueues line unless it is null, in which case this is a no-op. */
	final void putLine(Line line){
//		if(line!=null){System.err.println("putLine("+line.id+")");}
		while(line!=null){
			try{
				inq.put(line);
				line=null;
			}catch(InterruptedException e){
				e.printStackTrace();
			}
		}
	}
	
	/** Constructs and starts print threads. */
	private ArrayList<PrintThread> spawnThreads(){
		
		//Fill a list with PrintThreads
		ArrayList<PrintThread> alpt=new ArrayList<PrintThread>(threads);
		for(int i=0; i<threads; i++){
			alpt.add(new PrintThread());
		}
		if(verbose){outstream.println("Spawned threads.");}
		
		//Start the threads
		for(PrintThread pt : alpt){
			pt.start();
		}
		if(verbose){outstream.println("Started threads.");}
		
		return alpt;
	}
	
	/** Joins all print threads. */
	private void waitForFinish(ArrayList<PrintThread> alpt){
		boolean allSuccess=true;
		//Wait for completion of all threads
		for(PrintThread pt : alpt){
			while(pt.getState()!=Thread.State.TERMINATED){
				try{
					//Attempt a join operation
					pt.join();
				}catch(InterruptedException e){
					e.printStackTrace();
				}
			}
		}
	}
	
	/** Formats queued Lines and passes them to the ByteStreamWriter. */
	private class PrintThread extends Thread{
		
		PrintThread(){}
		
		/** Processes lines until receiving the poison sentinel, then re-enqueues it before returning. */
		@Override
		public void run(){
			Line line=takeLine();
			while(line!=null && line!=POISON_LINE){
				processLine(line);
				line=takeLine();
			}
			putLine(POISON_LINE);
		}
		
		/** Formats up to windowsPerLine windows from a borrowed bases array. */
		private void processLine(Line line){
			ByteBuilder bb=new ByteBuilder(512);
			for(int i=0; i<windowsPerLine && line.eidx<=line.bases.length; i++){
				Arrays.fill(counts, 0);
				countKmers(line.bases, line.sidx, line.eidx, counts, gc);
				if(keepShort || line.length()>=winSize){
					append(line, counts, gc[0], bb);
				}
				line.sidx+=step;
				line.eidx+=step;
			}
			bsw.add(bb, line.id);
		}
		
		private final int[] counts=new int[canonicalKmers];
		private final float[] gc=new float[1];
	}
	
	/** A queued group of successive windows from one read; windows may overlap. */
	private class Line{
		
		/** Wraps borrowed header/bases references with the first window and output ID. */
		Line(String header_, byte[] bases_, int sidx_, int eidx_, long id_){
			header=header_;
			bases=bases_;
			sidx=sidx_;
			eidx=eidx_;
			id=id_;
		}
		
		/** Returns the current window length; JGI-291 established eidx is exclusive. */
		public int length(){
			return eidx-sidx; //JGI291: eidx is exclusive.
		}

		final String header;
		final byte[] bases;
		int sidx;
		int eidx;
		final long id;
		
	}
	
	/*--------------------------------------------------------------*/
	/*----------------       Queueing Fields        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Poison sentinel re-enqueued by each PrintThread when received. */
	final Line POISON_LINE=new Line(null, null, -1, -1, -1);
	/** Queue of Line batches waiting to be formatted. */
	private final ArrayBlockingQueue<Line> inq;
	/** Number of print threads. */
	private final int threads;
	/** Next ByteStreamWriter ordering ID for an enqueued Line. */
	private long nextID=0;
	
	/*--------------------------------------------------------------*/
	/*----------------          I/O Fields          ----------------*/
	/*--------------------------------------------------------------*/

	private String in1=null;
	private String out1=null;
	private ByteStreamWriter bsw=null; // for output

	private final FileFormat ffin1;

	private java.io.PrintStream outstream=System.err;

	/*--------------------------------------------------------------*/
	/*----------------         Parameters          ----------------*/
	/*--------------------------------------------------------------*/

	private long maxReads=-1;
	/** Window step size in bases. */
	int step=500;
	/** Window length in bases; values below 1 start at the full sequence length. */
	private int winSize=2000;
	private boolean keepShort=false;
	private boolean printGC=false;
	private boolean printFloats=false;
	private boolean gcCompensate=false;
	/** K-mer length. */
	private final int k;
	/** Maps binary k-mers to canonical reverse-complement column indices. */
	private final int[] remap;
	/** GC-base counts per canonical k-mer column. */
	private final int[] gcmap;
	/** Number of canonical reverse-complement k-mer columns. */
	private final int canonicalKmers;

	/*--------------------------------------------------------------*/
	/*----------------          Constants           ----------------*/
	/*--------------------------------------------------------------*/

	/** Maximum number of successive windows carried in one Line. */
	private final static int windowsPerLine=8;
	public static boolean verbose=false;
}
