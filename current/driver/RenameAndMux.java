package driver;

import java.io.File;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.concurrent.atomic.AtomicReference;

import fileIO.ByteFile;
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
import stream.FASTQ;
import stream.FastaReadInputStream;
import stream.Read;
import structures.ListNum;

/**
 * Renames sequencing reads by their file of origin and multiplexes multiple input files into a single output stream.
 * Processes input files concurrently while preserving mate pair relationships and tracking aggregate read/base counts.
 * @author Brian Bushnell
 */
public class RenameAndMux {
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/
	
	public static void main(String[] args){
		Timer t=new Timer();
		RenameAndMux x=new RenameAndMux(args);
		try{x.process(t);}
		//Close the print stream if it was redirected
		finally{Shared.closeStream(x.outstream);}
	}
	
	public RenameAndMux(String[] args){
		
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		
		//Set shared static variables
		ReadWrite.USE_PIGZ=true;
		ReadWrite.USE_UNPIGZ=false;
		ReadWrite.USE_UNBGZIP=false;
		ReadWrite.setZipThreads((Shared.threads()*3+1)/4);
		
		//Create a parser object
		Parser parser=new Parser();
		
		//Parse each argument
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			
			//Break arguments into their constituent parts, in the form of "a=b"
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			
			if(parser.parse(arg, a, b)){//Parse standard flags in the parser
				//do nothing
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(!arg.contains("=")){
				String[] x=(new File(arg).exists() ? new String[] {arg} : arg.split(","));
				for(String x2 : x){readPaths.add(x2);}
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
			
			overwrite=parser.overwrite;
			setInterleaved=parser.setInterleaved;
			
			if(parser.in1!=null){
				for(String s : parser.in1.split(",")){
					readPaths.add(s);
				}
			}
			explicitMates=(parser.in2==null ? null : parser.in2.split(",", -1));

			out1=parser.out1;
			out2=parser.out2;
			
			extin=parser.extin;
			extout=parser.extout;
		}
		
		//Do output file # replacement
		if(out1!=null && out2==null && out1.indexOf('#')>-1){
			out2=out1.replace("#", "2");
			out1=out1.replace("#", "1");
		}
//		System.err.println("out1="+out1+", out2="+out2);
		
		assert(FastaReadInputStream.settingsOK());
		
		//Ensure there is an input file
		if(readPaths.isEmpty()){throw new RuntimeException("Error - at least one input file is required.");}
		
		//Adjust the number of threads for input file reading
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
			ByteFile.FORCE_MODE_BF2=true;
		}
		
		if(out1==null){throw new RuntimeException("Error - output destination is required.");}
		
		//Ensure out2 is not set without out1
		if(out1==null && out2!=null){throw new RuntimeException("Error - cannot define out2 without defining out1.");}
		
		//Ensure output files can be written
		if(!Tools.testOutputFiles(overwrite, false, false, out1, out2)){
			outstream.println((out1==null)+", "+(out2==null)+", "+out1+", "+out2);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output files "+out1+", "+out2+"\n");
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Create read streams and process all data using a multithreaded approach.
	 * Resets counters, invokes renameAndMerge_MT, reports timing statistics, and throws if any worker thread reports an error.
	 * @param t Timer to measure processing duration
	 */
	void process(Timer t){
		
		//Reset counters
		readsProcessedA.set(0);
		basesProcessedA.set(0);
		nextListNumber.set(0);
		nextPathNumber.set(0);
		errorState=false;
		
		//Process the read stream
		renameAndMerge_MT();
		
		final long readsProcessed=readsProcessedA.get();
		final long basesProcessed=basesProcessedA.get();
		
		//Report timing and results
		t.stop();
		outstream.println(Tools.timeReadsBasesProcessed(t, readsProcessed, basesProcessed, 8));
		
		//Throw an exception of there was an error in a thread
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}
	
	
//	private void renameAndMerge_ST(){
//
//		long readsProcessed=0;
//		long basesProcessed=0;
//
//		FileFormat ffout1=FileFormat.testOutput(out1, FileFormat.FASTQ, extout, true, overwrite, false, false);
//		FileFormat ffout2=FileFormat.testOutput(out2, FileFormat.FASTQ, extout, true, overwrite, false, false);
//
//		for(String path : readPaths){
//
//			String in1=null, in2=null;
//
//			//Do input file # replacement
//			if(path.indexOf('#')>-1 && !new File(path).exists()){
//				in2=path.replace("#", "2");
//				in1=path.replace("#", "1");
//			}
//
//			//Adjust interleaved settings based on number of output files
//			if(!setInterleaved){
//				assert(in1!=null && (out1!=null || out2==null)) : "\nin1="+in1+"\nin2="+in2+"\nout1="+out1+"\nout2="+out2+"\n";
//				if(in2!=null){ //If there are 2 input streams.
//					FASTQ.FORCE_INTERLEAVED=FASTQ.TEST_INTERLEAVED=false;
//					if(!printedInterleavedMessage){
//						outstream.println("Set INTERLEAVED to "+FASTQ.FORCE_INTERLEAVED);
//						printedInterleavedMessage=true;
//					}
//				}else{ //There is one input stream.
//					if(out2!=null){
//						FASTQ.FORCE_INTERLEAVED=true;
//						FASTQ.TEST_INTERLEAVED=false;
//						if(!printedInterleavedMessage){
//							outstream.println("Set INTERLEAVED to "+FASTQ.FORCE_INTERLEAVED);
//							printedInterleavedMessage=true;
//						}
//					}
//				}
//			}
//
//			//Ensure input files can be read
//			if(!Tools.testInputFiles(false, true, in1, in2)){
//				throw new RuntimeException("\nCan't read some input files.\n");  
//			}
//
//			//Ensure that no file was specified multiple times
//			if(!Tools.testForDuplicateFiles(true, in1, in2, out1, out2)){
//				throw new RuntimeException("\nSome file names were specified multiple times.\n");
//			}
//
//			final FileFormat ffin1=FileFormat.testInput(in1, FileFormat.FASTQ, extin, true, true);
//			final FileFormat ffin2=FileFormat.testInput(in2, FileFormat.FASTQ, extin, true, true);
//			final ConcurrentReadInputStream cris;
//			final String core=ReadWrite.stripToCore(in1);
//			{
//				cris=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ffin1, ffin2);
//				if(verbose){outstream.println("Started cris");}
//				cris.start(); //4567
//			}
//			boolean paired=cris.paired();
//			if(!ffin1.samOrBam()){outstream.println("Input is being processed as "+(paired ? "paired" : "unpaired"));}
//			final ConcurrentReadOutputStream ros;
//
//			final int buff=4;
//
//			if(cris.paired()){
//				outstream.println("Writing interleaved.");
//			}
//
//			ros=ConcurrentReadOutputStream.getStream(ffout1, ffout2, buff, null, false);
//			ros.start();
//
//			{
//
//				ListNum<Read> ln=cris.nextList();
//				ArrayList<Read> reads=(ln!=null ? ln.list : null);
//
//				if(reads!=null && !reads.isEmpty()){
//					Read r=reads.get(0);
//					assert((r.mate!=null)==cris.paired());
//				}
//
//				while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning
//
//					for(int idx=0; idx<reads.size(); idx++){
//						final Read r1=reads.get(idx);
//						final Read r2=r1.mate;
//
//						final int initialLength1=r1.length();
//						final int initialLength2=(r1.mateLength());
//
//						{
//							readsProcessed++;
//							basesProcessed+=initialLength1;
//							r1.id=core+"_"+r1.numericID+" /1";
//						}
//						if(r2!=null){
//							readsProcessed++;
//							basesProcessed+=initialLength2;
//							r2.id=core+"_"+r1.numericID+" /2";
//						}
//
//
//					}
//
//					final ArrayList<Read> listOut=reads;
//
//					if(ros!=null){ros.add(listOut, ln.id);}
//
//					cris.returnList(ln);
//					ln=cris.nextList();
//					reads=(ln!=null ? ln.list : null);
//				}
//				if(ln!=null){
//					cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
//				}
//			}
//
//			errorState|=ReadWrite.closeStreams(cris, ros);
//
//			ffout1=FileFormat.testOutput(out1, FileFormat.FASTQ, null, true, false, true, false);
//			ffout2=FileFormat.testOutput(out2, FileFormat.FASTQ, null, true, false, true, false);
//		}
//		readsProcessedA.addAndGet(readsProcessed);
//		basesProcessedA.addAndGet(basesProcessed);
//	}
	
	private void renameAndMerge_MT(){
		final ArrayList<InputPair> inputs=prepareInputs();
		FileFormat ffout1=FileFormat.testOutput(out1, FileFormat.FASTQ, extout, true, overwrite, false, ordered);
		FileFormat ffout2=FileFormat.testOutput(out2, FileFormat.FASTQ, extout, true, overwrite, false, ordered);
		
		final ConcurrentReadOutputStream ros;
		
		final int buff=4;

		ros=ConcurrentReadOutputStream.getStream(ffout1, ffout2, buff, null, false);
		ros.start();
//		System.err.println("Started ros.");
		final int threads=Shared.threads();
		final AtomicReference<Throwable> failure=new AtomicReference<>();
		final ArrayList<MuxThread> list=new ArrayList<MuxThread>(threads);
		for(int i=0; i<threads; i++){
			MuxThread mt=new MuxThread(ros, inputs);
			mt.setUncaughtExceptionHandler((worker, cause)->failure.compareAndSet(null, cause));
			list.add(mt);
		}
		boolean interrupted=false;
		try{
			for(MuxThread mt : list){mt.start();}
//		System.err.println("Started threads.");
		}finally{
			for(MuxThread mt : list){
				while(true){
					try{
						mt.join();
//					System.err.println("Joined.");
//					System.err.println(mt.getState());
						break;
					}catch(InterruptedException e){
						interrupted=true;
						failure.compareAndSet(null, e);
					}
				}
			}
//		System.err.println("All threads finished.");
			try{errorState|=ReadWrite.closeStream(ros);}
			finally{if(interrupted){Thread.currentThread().interrupt();}}
		}
		final Throwable cause=failure.get();
		if(cause!=null){
			errorState=true;
			throw new IllegalStateException("Mux failed while processing inputs; output may be incomplete.", cause);
		}
	}

	/** Resolves and checks every input pair before the output stream is opened. */
	private ArrayList<InputPair> prepareInputs(){
		if(explicitMates!=null && explicitMates.length!=readPaths.size()){
			throw new IllegalArgumentException("in2 must have one entry per primary input: "
					+explicitMates.length+" mates for "+readPaths.size()+" inputs");
		}
		final ArrayList<InputPair> inputs=new ArrayList<InputPair>(readPaths.size());
		for(int i=0; i<readPaths.size(); i++){
			String in1=readPaths.get(i);
			String in2=(explicitMates==null ? null : explicitMates[i]);
			if(in1.isEmpty() || (in2!=null && in2.isEmpty())){
				throw new IllegalArgumentException("Empty input filename at input "+(i+1));
			}
			if(in2==null && in1.indexOf('#')>-1 && !new File(in1).exists()){
				in2=in1.replace("#", "2");
				in1=in1.replace("#", "1");
			}
			Tools.testInputFiles(false, true, in1, in2);
			Tools.testForDuplicateFiles(true, in1, in2, out1, out2);
			inputs.add(new InputPair(in1, in2));
		}
		return inputs;
	}

	private void renameAndMergeOneFile(final InputPair pair, final ConcurrentReadOutputStream ros){
		long readsProcessed=0;
		long basesProcessed=0;
		final String in1=pair.first, in2=pair.second;
		final String core=ReadWrite.stripToCore(in1);
		final ConcurrentReadInputStream cris;
		// Readers capture these process-wide flags during construction. Split mate files
		// must each be read as single streams, even alongside an interleaved library.
		synchronized(getClass()){
			final boolean test=FASTQ.TEST_INTERLEAVED, force=FASTQ.FORCE_INTERLEAVED;
			try{
				if(in2!=null){
					FASTQ.FORCE_INTERLEAVED=FASTQ.TEST_INTERLEAVED=false;
				}else if(!setInterleaved && out2!=null){
					//With no explicit mode, two outputs select interleaved reads from this single input.
					FASTQ.FORCE_INTERLEAVED=true;
					FASTQ.TEST_INTERLEAVED=false;
				}
				if(!printedInterleavedMessage && (in2!=null || (!setInterleaved && out2!=null))){
					outstream.println("Set INTERLEAVED to "+FASTQ.FORCE_INTERLEAVED);
					printedInterleavedMessage=true;
				}
				final FileFormat ff1=FileFormat.testInput(in1, FileFormat.FASTQ, extin, true, true);
				final FileFormat ff2=FileFormat.testInput(in2, FileFormat.FASTQ, extin, true, true);
				cris=ConcurrentReadInputStream.getReadInputStream(maxReads, true, ff1, ff2);
			}finally{
				FASTQ.TEST_INTERLEAVED=test;
				FASTQ.FORCE_INTERLEAVED=force;
			}
		}
		try{
			cris.start(); //4567
			if(verbose){outstream.println("Started cris");}
//			if(!ffin1.samOrBam()){outstream.println("Input is being processed as "+(paired ? "paired" : "unpaired"));}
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
				
				//G11: list id hardcoded 0 (nextListNumber.getAndIncrement() commented out → nextListNumber field is DEAD). Safe ONLY because ros is unordered (ordered=false at L502, getStream(...,false) at L304) so the id is ignored. LATENT tripwire: if `ordered` were ever flipped to true, every list sharing id=0 would break output ordering. Annotated, not a bug today.
				if(ros!=null){ros.add(listOut, 0/*nextListNumber.getAndIncrement()*/);}

				cris.returnList(ln);
				ln=cris.nextList();
				reads=(ln!=null ? ln.list : null);
			}
			if(ln!=null){
				cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
			}
		}finally{
			synchronized(getClass()){
				errorState|=ReadWrite.closeStream(cris);
			}
		}
		readsProcessedA.addAndGet(readsProcessed);
		basesProcessedA.addAndGet(basesProcessed);
	}
	
	
	/*--------------------------------------------------------------*/
	/*----------------        Nested Classes        ----------------*/
	/*--------------------------------------------------------------*/
	
	private class MuxThread extends Thread{
		
		MuxThread(ConcurrentReadOutputStream ros_, ArrayList<InputPair> inputs_){
			ros=ros_;
			inputs=inputs_;
		}
		
		@Override
		public void run(){
			for(int i=nextPathNumber.getAndIncrement(); i<inputs.size(); i=nextPathNumber.getAndIncrement()){
				renameAndMergeOneFile(inputs.get(i), ros);
			}
		}
		
		final ConcurrentReadOutputStream ros;
		final ArrayList<InputPair> inputs;
	}

	private static final class InputPair{
		InputPair(String first_, String second_){
			first=first_;
			second=second_;
		}

		final String first, second;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/
	
	protected ArrayList<String> readPaths=new ArrayList<String>();
	private final String[] explicitMates;
	
	protected String out1, out2;
	
	protected String extin;
	protected String extout;
	
	/*--------------------------------------------------------------*/

	protected AtomicLong readsProcessedA=new AtomicLong(0);
	protected AtomicLong basesProcessedA=new AtomicLong(0);
	
	protected AtomicLong nextListNumber=new AtomicLong(0);
	
	protected AtomicInteger nextPathNumber=new AtomicInteger(0);

	private long maxReads=-1;
	
	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	private PrintStream outstream=System.err;
	public static boolean verbose=false;
	public boolean errorState=false;
	private boolean overwrite=true;
	private final boolean ordered=false;
	private boolean setInterleaved=false;
	
	private boolean printedInterleavedMessage=false;
}
