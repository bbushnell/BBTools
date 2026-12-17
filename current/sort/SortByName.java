package sort;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.PriorityQueue;
import java.util.concurrent.atomic.AtomicLong;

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
import stream.Streamer;
import stream.StreamerFactory;
import stream.Writer;
import stream.WriterFactory;
import stream.ConcurrentReadInputStream;
import stream.CrisContainer;
import stream.FASTQ;
import stream.FastaReadInputStream;
import stream.Read;
import stream.SamLine;
import stream.SamReadInputStream;
import structures.ListNum;
import tax.AccessionToTaxid;
import tax.GiToTaxid;
import tax.TaxTree;
import tracker.ReadStats;
import var2.ScafMap;

/**
 * Sorts reads by name or another selected comparator, spilling to sorted temp files when
 * needed and merging those spills into final output. Random mode is limited to bounded
 * in-memory runs because merge inputs do not serialize random keys. The static merge entry
 * points also merge sorted inputs for MergeSorted; in that mode, delete=t removes
 * successfully merged original inputs as well as SortByName's ordinary temp spills.
 * 
 * @author Brian Bushnell
 * @date September 21, 2016
 *
 */
public class SortByName {
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Code entrance from the command line.
	 * @param args Command line arguments
	 */
	public static void main(String[] args){
		Timer t=new Timer();
		final boolean oldFI=FASTQ.FORCE_INTERLEAVED, oldTI=FASTQ.TEST_INTERLEAVED;
		SortByName x=new SortByName(args);
		x.process(t);
		FASTQ.FORCE_INTERLEAVED=oldFI;
		FASTQ.TEST_INTERLEAVED=oldTI;
		
		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}
	
	/**
	 * Constructor.
	 * @param args Command line arguments
	 */
	public SortByName(String[] args){
		
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		
		boolean setInterleaved=false; //Whether interleaved was explicitly set.
		
		//Set shared static variables
		Shared.capBuffers(4);
		Shared.setBufferData(1000000);
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());
		FASTQ.TEST_INTERLEAVED=true; //TEST_INTERLEAVED must explicitly be disabled with int=f to sort corrupt files.
		FASTQ.FORCE_INTERLEAVED=false;
		
		//Create a parser object
		Parser parser=new Parser();
		boolean ascending=true;
		boolean setAscending=false;
		
		//Parse each argument
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			
			//Break arguments into their constituent parts, in the form of "a=b"
			String[] split=arg.split("=");
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			
			if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(a.equals("verbose2")){
				assert(false) : "Verbose2 is disabled.";
//				verbose2=Parse.parseBoolean(b);
			}else if(a.equals("delete")){
				delete=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("deleteearly")){
				deleteEarly=Parse.parseBoolean(b);
			}else if(a.equals("allowtemp") || a.equals("usetemp") || 
					a.equals("temp") || a.equals("tempfiles")){
				allowTempFiles=Parse.parseBoolean(b);
			}else if(a.equals("memmult") || a.equals("mult")){
				memBlockMult=(float) Double.parseDouble(b);
			}else if(a.equals("memlimit")){
				memTotalMult=(float) Double.parseDouble(b);
			}else if(a.equals("ascending")){
				ascending=Parse.parseBoolean(b);
				setAscending=true;
			}else if(a.equals("descending")){
				ascending=!Parse.parseBoolean(b);
				setAscending=true;
			}else if(a.equals("length")){
				if(Parse.parseBoolean(b)){
					comparator=ReadLengthComparator.comparator;
				}
			}else if(a.equals("name")){
				if(Parse.parseBoolean(b)){
					comparator=ReadComparatorName.comparator;
				}
			}else if(a.equals("quality")){
				if(Parse.parseBoolean(b)){
					comparator=ReadQualityComparator.comparator;
				}
			}else if(a.equals("position") || a.equals("coordinate")){
				if(Parse.parseBoolean(b)){
					comparator=ReadComparatorPosition.comparator;
				}
			}else if(a.equals("list") || a.equals("names")){
				comparator=new ReadComparatorList(b);
			}else if(a.equals("random") || a.equals("shuffle")){
				if(Parse.parseBoolean(b)){
					comparator=ReadComparatorRandom.comparator;
				}
			}else if(a.equals("taxa")){
				if(Parse.parseBoolean(b)){
					comparator=ReadComparatorTaxa.comparator;
				}
			}else if(a.equals("topo") || a.equals("topological") || a.equals("alphabetic") || a.equals("sequence") || a.equals("lexographic")){
				if(Parse.parseBoolean(b)){
					comparator=ReadComparatorTopological.comparator;
				}
			}else if(a.equals("flowcell")){
				if(Parse.parseBoolean(b)){
					comparator=ReadComparatorFlowcell.comparator;
				}
			}else if(a.equals("crispr")){
				if(Parse.parseBoolean(b)){
					ReadComparatorCrispr.loadNet();
					comparator=ReadComparatorCrispr.comparator;
				}
			}else if(a.equalsIgnoreCase("clump") || a.equalsIgnoreCase("clumpify")){
				if(Parse.parseBoolean(b)){
					comparator=ReadComparatorClump.comparator;
				}
			}else if(a.equals("table") || a.equals("gi") || a.equals("gitable")){
				if(b==null || "ignore".equalsIgnoreCase(b) || "skip".equalsIgnoreCase(b)){
					giTableFile=null;
					TaxTree.CRASH_IF_NO_GI_TABLE=false;
				}else{giTableFile=b;}
			}else if(a.equals("accession")){
				accessionFile=b;
			}else if(a.equals("maxfiles") || a.equals("files")){
				maxFiles=Integer.parseInt(b);
				assert(maxFiles>1 && maxFiles<=10000000) : "Invalid value for maxfiles: "+maxFiles+"; range is 2-10000000";
				setMaxFiles=true;
			}else if(a.equals("genkmer")){
				genKmer=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("tree") || a.equalsIgnoreCase("usetree") || a.equalsIgnoreCase("taxtree")){
				useTree=TaxTree.parseTreeFlag(b);
			}else if(i==0 && !arg.contains("=") && parser.in1==null &&
				FileFormat.isSequence(arg) && new File(arg).isFile()){
				parser.in1=arg;
			}else if(i==1 && !arg.contains("=") && parser.out1==null && parser.in1!=null &&
				(FileFormat.isSequence(arg))){
				parser.out1=arg;
			}else if(a.equals("parse_flag_goes_here")){
				//Set a variable here
			}else if(parser.parse(arg, a, b)){//Parse standard flags in the parser
				//do nothing
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
				//				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}
		if("auto".equalsIgnoreCase(giTableFile)){giTableFile=TaxTree.defaultTableFile();}
		if("auto".equalsIgnoreCase(accessionFile)){accessionFile=TaxTree.defaultAccessionFile();}
		
		if(comparator.getClass()==ReadComparatorTopological.class && genKmer){
			comparator=ReadComparatorTopological5Bit.comparator;
		}else{
			genKmer=false;
		}
		
		clump=(comparator.getClass()==ReadComparatorClump.class);
		
		if(setAscending || comparator.getClass()!=ReadLengthComparator.class){
			comparator=comparator.getComparator(ascending);
		}
		SamLine.SET_FROM_OK=true;
		
		if(comparator.getClass()==ReadComparatorRandom.class){
			if(allowTempFiles){throwRandomMergeUnsupported("SortByName temp-file mode");}
			ListNum.setDeterministicRandomSeed(-1);
			ListNum.setDeterministicRandom(true);
		}
		
		{//Process parser fields
			Parser.processQuality();
			
			maxReads=parser.maxReads;
			
			overwrite=ReadStats.overwrite=parser.overwrite;
			append=ReadStats.append=parser.append;
			setInterleaved=parser.setInterleaved;
			
			in1=parser.in1;
			in2=parser.in2;
			qfin1=parser.qfin1;
			qfin2=parser.qfin2;

			out1=parser.out1;
			out2=parser.out2;
			
			extin=parser.extin;
			extout=parser.extout;
			
			minlen=parser.minReadLength;
		}
		if(!Tools.isNullFileName(parser.qfout1) || !Tools.isNullFileName(parser.qfout2)){
			throw new IllegalArgumentException("Separate quality output (qfout/qfout2) is not supported by SortByName; write FASTQ to retain qualities.");
		}
		if(maxFiles<2){throw new IllegalArgumentException("maxfiles must be at least 2 so recursive merges make progress: "+maxFiles);}
		//SRT-113: invalid memory fractions can create impossible spill and wait thresholds.
		if(!(memBlockMult>0 && memBlockMult<=1)){
			throw new IllegalArgumentException("memmult must be a finite fraction in (0, 1]: "+memBlockMult);
		}
		if(!(memTotalMult>=0 && memTotalMult<Float.POSITIVE_INFINITY)){
			throw new IllegalArgumentException("memlimit must be finite and nonnegative: "+memTotalMult);
		}
		
//		assert(false) : setInterleaved+", "+FASTQ.FORCE_INTERLEAVED+", "+FASTQ.TEST_INTERLEAVED;
//		assert(!FASTQ.FORCE_INTERLEAVED) : setInterleaved+", "+FASTQ.FORCE_INTERLEAVED+", "+FASTQ.TEST_INTERLEAVED;
//		assert(!FASTQ.TEST_INTERLEAVED) : setInterleaved+", "+FASTQ.FORCE_INTERLEAVED+", "+FASTQ.TEST_INTERLEAVED;
		
		//Do input file # replacement
		if(in1!=null && in2==null && in1.indexOf('#')>-1 && !new File(in1).exists()){
			in2=in1.replace("#", "2");
			in1=in1.replace("#", "1");
		}
		
		//Do output file # replacement
		if(out1!=null && out2==null && out1.indexOf('#')>-1){
			out2=out1.replace("#", "2");
			out1=out1.replace("#", "1");
		}
		
		//Adjust interleaved detection based on the number of input files
		if(in2!=null){
			if(FASTQ.FORCE_INTERLEAVED){outstream.println("Reset INTERLEAVED to false because paired input files were specified.");}
			FASTQ.FORCE_INTERLEAVED=FASTQ.TEST_INTERLEAVED=false;
		}
		
		assert(FastaReadInputStream.settingsOK());
		
		//Ensure there is an input file
		if(in1==null){throw new RuntimeException("Error - at least one input file is required.");}
		
		//Adjust the number of threads for input file reading
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
			ByteFile.FORCE_MODE_BF2=true;
		}
		
		//Ensure out2 is not set without out1
		if(out1==null && out2!=null){throw new RuntimeException("Error - cannot define out2 without defining out1.");}
		
		//Adjust interleaved settings based on number of output files
		if(!setInterleaved){
			if(in2==null && out2!=null){
				FASTQ.FORCE_INTERLEAVED=true;
				FASTQ.TEST_INTERLEAVED=false;
			}else if(in2!=null){
				FASTQ.FORCE_INTERLEAVED=false;
				FASTQ.TEST_INTERLEAVED=false;
			}
		}
		
		//Ensure output files can be written
		if(!Tools.testOutputFiles(overwrite, append, false, out1, out2)){
			outstream.println((out1==null)+", "+(out2==null)+", "+out1+", "+out2);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output files "+out1+", "+out2+"\n");
		}
		
		//Ensure input files can be read
		if(!Tools.testInputFiles(false, true, in1, in2)){
			throw new RuntimeException("\nCan't read some input files.\n");  
		}
		
		//Ensure that no file was specified multiple times
		if(!Tools.testForDuplicateFiles(true, in1, in2, out1, out2)){
			throw new RuntimeException("\nSome file names were specified multiple times.\n");
		}

		//Create input FileFormat objects
		ffin1=FileFormat.testInput(in1, FileFormat.FASTQ, extin, true, true);
		ffin2=FileFormat.testInput(in2, FileFormat.FASTQ, extin, true, true);
		
		//Merge batches have dense ascending IDs; paired WriterFactory outputs require ordering.
		ffout1=FileFormat.testOutput(out1, FileFormat.FASTQ, extout, true, overwrite, append, out2!=null);
		ffout2=FileFormat.testOutput(out2, FileFormat.FASTQ, extout, true, overwrite, append, out2!=null);
		
		tempExt=Tools.getTempExt(ffin1, ffout1, extout);
		
		if((comparator.getClass()==ReadComparatorTaxa.class)){
			if(!useTree){
				throw new RuntimeException("Taxa sorting requires a TaxTree; tree=f disables the required loader.");
			}
			if(giTableFile!=null){
				outstream.println("Loading gi table.");
				GiToTaxid.initialize(giTableFile);
			}
			if(accessionFile!=null){
				outstream.println("Loading accession table.");
				AccessionToTaxid.load(accessionFile);
			}
			if(useTree){
				ReadComparatorTaxa.tree=TaxTree.loadTaxTree(outstream, true, false);
				if(ReadComparatorTaxa.tree==null){
					throw new RuntimeException("Taxa sorting requires a TaxTree; use tree=t and provide treefile=<file>.");
				}
				assert(ReadComparatorTaxa.tree.nameMap()!=null);
			}
		}
		
		qualityObserved=!ffin1.fasta();
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Create read streams and process all data */
	void process(Timer t){
		
		System.err.println("Sorting by "+comparator.name()+" "+(comparator.ascending() ? "ascending." : "descending."));
		
		//Create a read input stream
		final Streamer cris;
		{
			useSharedHeader=(ffin1.samOrBam());
			cris=StreamerFactory.getReadInputStream(maxReads, useSharedHeader, ffin1, ffin2, qfin1, qfin2, -1);
			cris.start(); //Start the stream
			if(verbose){outstream.println("Started cris");}
		}
		boolean paired=cris.paired();
		if(!ffin1.samOrBam()){outstream.println("Input is being processed as "+(paired ? "paired" : "unpaired"));}
		
//		//Optionally create a read output stream
//		final Writer ros;
//		if(ffout1!=null){
//			final int buff=4;
//
//			if(cris.paired() && out2==null && (in1!=null && !ffin1.samOrBam() && !ffout1.samOrBam())){
//				outstream.println("Writing interleaved.");
//			}
//
//			ros=Writer.getStream(ffout1, ffout2, qfout1, qfout2, buff, null, false);
//			ros.start(); //Start the stream
//		}else{ros=null;}
		
		//Reset counters
		readsProcessed=0;
		basesProcessed=0;
		
		//Process the read stream
		processInner(cris);
		
		if(verbose){outstream.println("Finished; closing streams.");}
		cris.close();
		
		
		//Write anything that was accumulated by ReadStats
		errorState|=ReadStats.writeAll();
		//Close the read streams
		errorState|=ReadWrite.closeStreams(cris);
		
		//Report timing and results
		t.stop();
		outstream.println(Tools.timeReadsBasesProcessed(t, readsProcessed, basesProcessed, 8));
		
		//Throw an exception of there was an error in a thread
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}
	
	/** Iterate through the reads */
	public void processInner(final Streamer cris){
		//Do anything necessary prior to processing
		final int ziplevel0=ReadWrite.ZIPLEVEL;
		ReadWrite.ZIPLEVEL=Tools.mid(1, ReadWrite.ZIPLEVEL, 2);
		
		ArrayList<Read> storage=new ArrayList<Read>();
		
		final long maxMem=Shared.memAvailable(1);
		final long memLimit=(long)(maxMem*memTotalMult);//Crashed once at old 0.75 value
		final long currentLimit=(long)(maxMem*memBlockMult);
		final int readLimit=2000000000;
		long currentMem=0;
		long bytesDumped=0;
		long dumps=0;
//		IntList dumpCount=new IntList();
		AtomicLong outstandingMem=new AtomicLong();
		
		if(verbose){outstream.println("maxMem="+maxMem+", memLimit="+memLimit+
				", currentMem="+currentMem+", currentLimit="+currentLimit);}
		
		if(comparator.getClass()==ReadComparatorPosition.class){
			if(ReadComparatorPosition.scafMap==null){
				ReadComparatorPosition.scafMap=ScafMap.waitForSamHeader(null);
			}
		}
		if(useSharedHeader && ffout1!=null && ffout1.samOrBam()){
			if(verbose){outstream.println("Fetching header.");}
			ArrayList<byte[]> header=SamReadInputStream.getSharedHeader(true);
			if(verbose){outstream.println("Fetched header.");}

			if(header!=null){
				byte[] hd;
				if(comparator.getClass()==ReadComparatorPosition.class){
					hd="@HD\tVN:1.4\tSO:coordinate".getBytes();
				}else if(comparator.getClass()==ReadComparatorName.class){
					hd="@HD\tVN:1.4\tSO:queryname".getBytes();
				}else{
					hd="@HD\tVN:1.4\tSO:unsorted".getBytes();
				}
				if(header.size()>0 && Tools.startsWith(header.get(0), "@HD")){
					header.set(0, hd);
				}else{
					header.add(0, hd);
				}
			}
		}
		
		{
			if(verbose){outstream.println("Fetching reads.");}
			//Grab the first ListNum of reads
			ListNum<Read> ln=cris.nextList();
			//Grab the actual read list from the ListNum
			ArrayList<Read> reads=(ln!=null ? ln.list : null);
			
			//Check to ensure pairing is as expected
			if(reads!=null && !reads.isEmpty()){
				Read r=reads.get(0);
				assert((ffin1==null || ffin1.samOrBam()) || (r.mate!=null)==cris.paired());
			}
			
			//As long as there is a nonempty read list...
			while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning
				if(verbose2){outstream.println("Fetched "+reads.size()+" reads.");}
				
				//Loop through each read in the list
				for(int idx=0; idx<reads.size(); idx++){
					final Read r1=reads.get(idx);
					final Read r2=r1.mate;
					
					//Track the initial length for statistics
					final int initialLength1=r1.length();
					final int initialLength2=(r1.mateLength());
					
					//Increment counters
					readsProcessed+=r1.pairCount();
					basesProcessed+=initialLength1+initialLength2;
					maxLengthObserved=Tools.max(maxLengthObserved, initialLength1, initialLength2);
					
					if(minlen<1 || initialLength1>=minlen || initialLength2>=minlen){
						if(genKmer){ReadComparatorTopological5Bit.genKmer(r1);}
						else if(clump){ReadComparatorClump.set(r1);}
						currentMem+=r1.countBytes()+(r2==null ? 0 : r2.countBytes());
						storage.add(r1);
					}
				}
				
				if(allowTempFiles && (currentMem>=currentLimit || storage.size()>=readLimit)){
					if(verbose){outstream.println("currentMem: "+currentMem+" >= "+currentLimit+", dumping. ");}
					outstandingMem.addAndGet(currentMem);
//					dumpCount.add(storage.size());
					sortAndDump(storage, currentMem, outstandingMem, null, null, false);
					storage=new ArrayList<Read>();
					bytesDumped+=currentMem;
					dumps++;
					currentMem=0;
					if(verbose){outstream.println("Waiting on memory; outstandingMem="+outstandingMem);}
					waitOnMemory(outstandingMem, memLimit);
					if(verbose){outstream.println("Done waiting; outstandingMem="+outstandingMem);}
				}
				
				//Fetch a new list
				ln=cris.nextList();
				reads=(ln!=null ? ln.list : null);
			}
		}
		
		outstream.println("Finished reading input.");
		
		outstandingMem.addAndGet(currentMem);
		if(dumps==0){
			ReadWrite.ZIPLEVEL=ziplevel0;
			outstream.println("Sorting.");
			if(out1!=null){
				sortAndDump(storage, currentMem, outstandingMem, out1, out2, useSharedHeader);
				storage=null;
				waitOnMemory(outstandingMem, 0);
			}else{
				Timer t=new Timer();
				Shared.sort(storage, comparator);//For timing/testing.
				t.stop("Sort Time: \t\t\t");
			}
		}else{
//			dumpCount.add(storage.size());
			sortAndDump(storage, currentMem, outstandingMem, null, null, false);
			storage=null;
			waitOnMemory(outstandingMem, 0);
			outstream.println("Merging "+(dumps+1)+" files.");
			ReadWrite.ZIPLEVEL=ziplevel0;
			errorState|=mergeAndDump(outTemp, /*dumpCount, */useSharedHeader, false, cris.paired());//[SortByName#001]: capture merge errorState (was discarded)
		}
		
	}
	
	/** Legacy method until Clumpify uses Streamer */
	@Deprecated
	public void processInner(final ConcurrentReadInputStream cris){
		//Do anything necessary prior to processing
		final int ziplevel0=ReadWrite.ZIPLEVEL;
		ReadWrite.ZIPLEVEL=Tools.mid(1, ReadWrite.ZIPLEVEL, 2);
		
		ArrayList<Read> storage=new ArrayList<Read>();
		
		final long maxMem=Shared.memAvailable(1);
		final long memLimit=(long)(maxMem*memTotalMult);//Crashed once at old 0.75 value
		final long currentLimit=(long)(maxMem*memBlockMult);
		final int readLimit=2000000000;
		long currentMem=0;
		long bytesDumped=0;
		long dumps=0;
//		IntList dumpCount=new IntList();
		AtomicLong outstandingMem=new AtomicLong();
		
		if(verbose){outstream.println("maxMem="+maxMem+", memLimit="+memLimit+
				", currentMem="+currentMem+", currentLimit="+currentLimit);}
		
		if(comparator.getClass()==ReadComparatorPosition.class){
			if(ReadComparatorPosition.scafMap==null){
				ReadComparatorPosition.scafMap=ScafMap.waitForSamHeader(null);
			}
		}
		if(useSharedHeader && ffout1!=null && ffout1.samOrBam()){
			ArrayList<byte[]> header=SamReadInputStream.getSharedHeader(true);

			if(header!=null){
				byte[] hd;
				if(comparator.getClass()==ReadComparatorPosition.class){
					hd="@HD\tVN:1.4\tSO:coordinate".getBytes();
				}else if(comparator.getClass()==ReadComparatorName.class){
					hd="@HD\tVN:1.4\tSO:queryname".getBytes();
				}else{
					hd="@HD\tVN:1.4\tSO:unsorted".getBytes();
				}
				if(header.size()>0 && Tools.startsWith(header.get(0), "@HD")){
					header.set(0, hd);
				}else{
					header.add(0, hd);
				}
			}
		}
		
		{
			//Grab the first ListNum of reads
			ListNum<Read> ln=cris.nextList();
			//Grab the actual read list from the ListNum
			ArrayList<Read> reads=(ln!=null ? ln.list : null);
			
			//Check to ensure pairing is as expected
			if(reads!=null && !reads.isEmpty()){
				Read r=reads.get(0);
				assert((ffin1==null || ffin1.samOrBam()) || (r.mate!=null)==cris.paired());
			}
			
			//As long as there is a nonempty read list...
			while(ln!=null && reads!=null && reads.size()>0){//ln!=null prevents a compiler potential null access warning
				if(verbose2){outstream.println("Fetched "+reads.size()+" reads.");}
				
				//Loop through each read in the list
				for(int idx=0; idx<reads.size(); idx++){
					final Read r1=reads.get(idx);
					final Read r2=r1.mate;
					
					//Track the initial length for statistics
					final int initialLength1=r1.length();
					final int initialLength2=(r1.mateLength());
					
					//Increment counters
					readsProcessed+=r1.pairCount();
					basesProcessed+=initialLength1+initialLength2;
					maxLengthObserved=Tools.max(maxLengthObserved, initialLength1, initialLength2);
					
					if(minlen<1 || initialLength1>=minlen || initialLength2>=minlen){
						if(genKmer){ReadComparatorTopological5Bit.genKmer(r1);}
						else if(clump){ReadComparatorClump.set(r1);}
						currentMem+=r1.countBytes()+(r2==null ? 0 : r2.countBytes());
						storage.add(r1);
					}
				}
				
				if(allowTempFiles && (currentMem>=currentLimit || storage.size()>=readLimit)){
					if(verbose){outstream.println("currentMem: "+currentMem+" >= "+currentLimit+", dumping. ");}
					outstandingMem.addAndGet(currentMem);
//					dumpCount.add(storage.size());
					sortAndDump(storage, currentMem, outstandingMem, null, null, false);
					storage=new ArrayList<Read>();
					bytesDumped+=currentMem;
					dumps++;
					currentMem=0;
					if(verbose){outstream.println("Waiting on memory; outstandingMem="+outstandingMem);}
					waitOnMemory(outstandingMem, memLimit);
					if(verbose){outstream.println("Done waiting; outstandingMem="+outstandingMem);}
				}
				
				//Notify the input stream that the list was used
				cris.returnList(ln);
//				if(verbose){outstream.println("Returned a list.");}
				
				//Fetch a new list
				ln=cris.nextList();
				reads=(ln!=null ? ln.list : null);
			}
			
			//Notify the input stream that the final list was used
			if(ln!=null){
				cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
			}
		}
		
		outstream.println("Finished reading input.");
		
		outstandingMem.addAndGet(currentMem);
		if(dumps==0){
			ReadWrite.ZIPLEVEL=ziplevel0;
			outstream.println("Sorting.");
			if(out1!=null){
				sortAndDump(storage, currentMem, outstandingMem, out1, out2, useSharedHeader);
				storage=null;
				waitOnMemory(outstandingMem, 0);
			}else{
				Timer t=new Timer();
				Shared.sort(storage, comparator);//For timing/testing.
				t.stop("Sort Time: \t\t\t");
			}
		}else{
//			dumpCount.add(storage.size());
			sortAndDump(storage, currentMem, outstandingMem, null, null, false);
			storage=null;
			waitOnMemory(outstandingMem, 0);
			outstream.println("Merging "+(dumps+1)+" files.");
			ReadWrite.ZIPLEVEL=ziplevel0;
			errorState|=mergeAndDump(outTemp, /*dumpCount, */useSharedHeader, false, cris.paired());//[SortByName#001]: capture merge errorState (was discarded)
		}
		
	}

	/**
	 * Blocks execution until outstanding memory usage drops below target threshold.
	 * Uses synchronized waiting with periodic checks to manage memory pressure
	 * during concurrent sorting operations.
	 *
	 * @param outstandingMem Atomic counter tracking outstanding memory usage
	 * @param target Target memory threshold in bytes
	 */
	private void waitOnMemory(AtomicLong outstandingMem, long target){
		if(outstandingMem.get()>target){
			if(verbose){outstream.println("Syncing; outstandingMem="+outstandingMem);}
			while(outstandingMem.get()>target){
				try{
					synchronized(outstandingMem){
						outstandingMem.wait(2000);
					}
				}catch(InterruptedException e){
					// TODO Auto-generated catch block
					e.printStackTrace();
				}
			}
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Calculates maximum observed read size including quality data and safety margin.
	 * Used for memory allocation calculations during merge operations.
	 * @return Maximum expected read size in bytes including overhead
	 */
	private final long maxSizeObserved(){//Includes some extra for a margin of error
		return Tools.max(maxSizeObservedStatic(), Tools.max(maxLengthObserved, 150)*(qualityObserved ? 2 : 1)+500);
	}
	/**
	 * Static version of maximum observed read size calculation.
	 * Includes quality data multiplier and safety margin for memory planning.
	 * @return Maximum expected read size in bytes including overhead
	 */
	final static long maxSizeObservedStatic(){//Includes some extra for a margin of error
		return Tools.max(maxLengthObservedStatic, 150)*(qualityObservedStatic ? 2 : 1)+500;
	}
	/**
	 * Calculates memory requirements for merging multiple sorted files.
	 * Accounts for buffer sizes, file count, and overhead multipliers.
	 *
	 * @param maxSizeObserved Maximum read size in bytes
	 * @param inFiles Number of input files to merge
	 * @return Required memory in bytes for merge operation
	 */
	private static long mergeMemNeeded(long maxSizeObserved, int inFiles){
		return (long)(maxSizeObserved*2*(inFiles+1)*1.6);
	}
	/**
	 * Determines maximum number of files that can be merged simultaneously
	 * based on available memory and read size constraints.
	 * @param maxSizeObserved Maximum read size in bytes
	 * @return Maximum number of files for single merge operation
	 */
	private static int maxMergeFiles(long maxSizeObserved){
		final long memAvailable=Shared.memAvailableAdvanced();
		return maxMergeFiles(maxSizeObserved, memAvailable);
	}

	/** Returns the per-pass merge fan-in for the observed read size and available memory. */
	private static int maxMergeFiles(long maxSizeObserved, long memAvailable){
		final long files=Math.max(3, memAvailable/Math.max(maxSizeObserved, 500))-1;
		return (int)Math.min(files, 10000);
	}
	/**
	 * Reduces buffer sizes when memory is insufficient for merge operations.
	 * Caps buffer length and count to prevent out-of-memory conditions.
	 *
	 * @param maxSizeObserved Maximum read size in bytes
	 * @param inFiles Number of input files being merged
	 * @param outstream Print stream for status messages
	 */
	private static void adjustBuffers(long maxSizeObserved, int inFiles, PrintStream outstream){
		if(Shared.numBuffers()<3){return;}
		long memNeeded=mergeMemNeeded(maxSizeObserved, inFiles);
		long memAvailable=Shared.memAvailableAdvanced();
		if(memNeeded>memAvailable*0.8){
			outstream.println("Reduced buffers prior to merging due to low memory.");
			Shared.capBufferLen(40);
			Shared.capBuffers(2);
		}
	}
	
	/*--------------------------------------------------------------*/
	
	/**
	 * Recursively merges file lists when the number exceeds maximum merge capacity.
	 * Splits large file lists into groups, merges each group, and repeats until
	 * the result fits within merge limits.
	 *
	 * @param inList List of input file names to merge
	 * @param allowSubprocess Whether to allow subprocess execution for merging
	 * @return Reduced list of merged temporary files
	 */
	private ArrayList<String> mergeRecursive(final ArrayList<String> inList, boolean allowSubprocess){
		assert(maxFiles>1);
		
		ArrayList<String> currentList=inList;
		final int oldZL=ReadWrite.ZIPLEVEL;
		final boolean deleteAfterMerge=(delete && deleteEarly);
		final int limit=Tools.min(mergeFileLimit, maxFiles, maxMergeFiles(maxSizeObserved()));
		while(currentList.size()>limit){
			ReadWrite.ZIPLEVEL=Tools.min(ReadWrite.ZIPLEVEL, 4);
			final int size=currentList.size();
			final int groups=(size+limit-1)/limit;
			assert(groups>0 && groups<size);
			ArrayList<ArrayList<String>> listList=new ArrayList<ArrayList<String>>();
			ArrayList<String> outList=new ArrayList<String>();
			for(int i=0; i<groups; i++){
				listList.add(new ArrayList<String>());
			}
			for(int i=0; i<size; i++){
				listList.get(i%groups).add(currentList.get(i));
			}
			for(ArrayList<String> subList : listList){
				String temp=getTempFile();
				FileFormat ffoutTemp=FileFormat.testOutput(temp, FileFormat.FASTQ, null, true, false, false, false);
				mergeRecursiveInner(subList, ffoutTemp, null, deleteAfterMerge, allowSubprocess);
				outList.add(temp);
			}
			if(delete && !deleteEarly){//delete them now that this pass is finished
				System.err.println("Deleting "+size+" temp files...");
				for(ArrayList<String> subList : listList){
					for(String fname : subList){new File(fname).delete();}
				}
				System.err.println(" done.");
			}
			currentList=outList;
		}
		ReadWrite.ZIPLEVEL=oldZL;
		return currentList;
	}
	
	/**
	 * Inner recursive merge operation that handles a single merge pass.
	 * Delegates to the main merge and dump method with specified parameters.
	 *
	 * @param inList Input file list for this merge pass
	 * @param ffoutTemp1 Output file format for primary temp file
	 * @param ffoutTemp2 Output file format for secondary temp file
	 * @param deleteAfterMerge Whether to delete input files after merging
	 * @param allowSubprocess Whether subprocess execution is permitted
	 */
	public void mergeRecursiveInner(ArrayList<String> inList, FileFormat ffoutTemp1, FileFormat ffoutTemp2, boolean deleteAfterMerge, boolean allowSubprocess){
		errorState|=mergeAndDump(inList, /*null, */ffoutTemp1, ffoutTemp2, deleteAfterMerge, useSharedHeader, allowSubprocess, outstream, maxSizeObserved());
	}
	
	/**
	 * Creates a unique temporary file name for intermediate sort results.
	 * Uses system temp file creation with sort-specific prefix and extension.
	 * @return Path to newly created temporary file
	 */
	private String getTempFile(){
		String temp;
		File dir=new File(".");//(Shared.tmpdir()==null ? null : new File(Shared.tmpdir()));
		if(dir!=null && !dir.exists()){dir.mkdirs();}
		try{
			temp=File.createTempFile("sort_temp_", tempExt, dir).toString();
		}catch(IOException e){
			// TODO Auto-generated catch block
			e.printStackTrace();
			KillSwitch.kill(e.getMessage());
			return null;
		}
		return temp;
	}
	
	/**
	 * Merges sorted files and writes final output, handling recursive merging if needed.
	 * Checks if file count exceeds merge limits and performs recursive merging first.
	 *
	 * @param fnames List of sorted file names to merge
	 * @param useHeader Whether to preserve SAM/BAM headers
	 * @param allowSubprocess Whether subprocess execution is permitted
	 * @param paired Whether the input stream supplied attached mates, stored interleaved in spills
	 * @return true if errors occurred during merge operation
	 */
	private boolean mergeAndDump(ArrayList<String> fnames, /*IntList dumpCount, */boolean useHeader,
			boolean allowSubprocess, boolean paired){
		final boolean oldTest=FASTQ.TEST_INTERLEAVED, oldForce=FASTQ.FORCE_INTERLEAVED;
		//Spills store attached mates in one file, even when the original inputs were separate.
		//Use the actual input pairing mode throughout recursive merges, then restore caller settings.
		FASTQ.TEST_INTERLEAVED=false;
		FASTQ.FORCE_INTERLEAVED=paired;
		try{
			final long maxSizeObserved=maxSizeObserved();
			final int limit=Tools.min(mergeFileLimit, maxFiles, maxMergeFiles(maxSizeObserved));
			if(fnames.size()>limit){
				outstream.println("Performing recursive merge to reduce open files.");
				fnames=mergeRecursive(fnames, allowSubprocess);
			}
			return mergeAndDump(fnames, /*dumpCount,*/ ffout1, ffout2, delete, useHeader, allowSubprocess, outstream, maxSizeObserved);
		}finally{
			FASTQ.TEST_INTERLEAVED=oldTest;
			FASTQ.FORCE_INTERLEAVED=oldForce;
		}
	}
	
	/**
	 * Static method for merging multiple sorted files into final output.
	 * Creates priority queue of file containers, performs k-way merge using
	 * comparators, and manages concurrent output streams and file cleanup.
	 *
	 * @param fnames List of input file names to merge
	 * @param ffout1 Primary output file format
	 * @param ffout2 Secondary output file format
	 * @param deleteAfterMerge Whether to delete input files after successful merge
	 * @param useHeader Whether to preserve SAM/BAM headers in output
	 * @param allowSubprocess Whether subprocess execution is permitted
	 * @param outstream Print stream for status messages
	 * @param maxSizeObserved Maximum read size for memory calculations
	 * @return true if errors occurred during merge operation
	 * @throws IllegalArgumentException if random/shuffle mode is selected
	 */
	public static boolean mergeAndDump(ArrayList<String> fnames, FileFormat ffout1, FileFormat ffout2, 
			boolean deleteAfterMerge, boolean useHeader, boolean allowSubprocess, PrintStream outstream, final long maxSizeObserved){
		
		if(randomComparator(comparator)){throwRandomMergeUnsupported("merge");}
		final int oldBuffers=Shared.numBuffers();
		final int oldBufferLen=Shared.bufferLen();
		if(!FileFormat.isFastaFile(fnames.get(0))){
			synchronized(SortByName.class){
				qualityObservedStatic=true;
			}
		}
		
		adjustBuffers(maxSizeObserved, fnames.size(), outstream);
		
		System.err.println("Merging "+fnames);
//		outstream.println("zl="+ReadWrite.ZIPLEVEL);
//		outstream.println("ztd="+ReadWrite.ZIP_THREAD_DIVISOR);
//		outstream.println("mzt="+ReadWrite.MAX_ZIP_THREADS);
//		outstream.println("pigz="+ReadWrite.USE_PIGZ);
		
		ListNum.setDeterministicRandom(false);
		boolean errorState=false;
		final Writer ros;
		if(ffout1!=null){
			final int buff=1;
			ros=WriterFactory.getStream(ffout1, ffout2, null, null, buff, null, useHeader, -1);
			ros.start(); //Start the stream
			if(verbose){System.err.println("Made ros.");}
		}else{ros=null;}
		
		ArrayList<CrisContainer> cclist=new ArrayList<CrisContainer>(fnames.size());
		PriorityQueue<CrisContainer> q=new PriorityQueue<CrisContainer>(fnames.size());
		for(int i=0; i<fnames.size(); i++){
			String fname=fnames.get(i);
//			int size=(dumpCount==null ? -1 : dumpCount.get(i));
			CrisContainer cc=new CrisContainer(fname, /*size, */comparator, allowSubprocess);
			cclist.add(cc);
			if(cc.peek()!=null){
				q.add(cc);
			}
		}
		
		mergeAndDump(q, ros, outstream);
		if(verbose){
			outstream.println("Finished processing "+fnames);
		}
		
		for(CrisContainer cc : cclist){
			errorState|=cc.close();
		}
		if(ros!=null){errorState|=ros.poisonAndWait();}
		if(deleteAfterMerge && !errorState){
			for(String fname : fnames){
				new File(fname).delete();
			}
		}
		
		Shared.setBufferLen(oldBufferLen);
		Shared.setBuffers(oldBuffers);

		return errorState;
	}

	/** Sets the static comparator used by the static merge methods, so external drivers
	 * (e.g. MergeSorted) can choose the sort order that mergeAndDump applies. */
	public static void setComparator(ReadComparator c){comparator=c;}

	/** Returns true when the selected comparator uses transient random keys. */
	static boolean randomComparator(ReadComparator c){return c.getClass()==ReadComparatorRandom.class;}

	/** Throws for random/shuffle paths that would merge materialized reads without random keys. */
	static void throwRandomMergeUnsupported(String mode){
		throw new IllegalArgumentException(
				"Random/shuffle mode is not supported for "+mode+
				" because random keys are not preserved in merged files; use shuffle2.sh.");
	}

	/**
	 * Core k-way merge algorithm using priority queue of read containers.
	 * Continuously polls lowest reads from queue, sorts batches, and outputs
	 * results while maintaining sort order across file boundaries.
	 *
	 * @param q Priority queue of CrisContainer objects for k-way merge
	 * @param ros Concurrent read output stream for writing results
	 * @param outstream Print stream for debug and status messages
	 */
	private static void mergeAndDump(final PriorityQueue<CrisContainer> q, final Writer ros, PrintStream outstream){
		
//		for(CrisContainer cc : q){
//			assert(!cc.cris().paired()) : FASTQ.TEST_INTERLEAVED+", "+FASTQ.FORCE_INTERLEAVED+
//				", "+cc.cris().fname()+", "+cc.cris().getClass();
//		}
		if(verbose){System.err.println("Merge And Dump.");}
		
		long maxLen=0;
		long id=0;
		
		final int limit=100000;
		ArrayList<Read> buffer=new ArrayList<Read>(2*limit);
		while(!q.isEmpty()){
			if(verbose2){outstream.println("q size: "+q.size());}
			for(int i=0; !q.isEmpty() && (buffer.size()<limit || i<1); i++){//For loop to force it to run at least once
				CrisContainer cc=q.poll();
				if(verbose2){outstream.println("Polled a cc.");}
				ArrayList<Read> list=cc.fetch();
				if(verbose2){outstream.println("Grabbed "+list.size()+" reads.");}
				buffer.addAll(list);
				if(verbose2){outstream.println("Buffer size: "+buffer.size());}
				if(cc.hasMore()){
					if(verbose2){outstream.println("Returned cc.");}
					q.add(cc);
				}else{
					if(verbose2){outstream.println("Discarded cc.");}
				}
			}
			Shared.sort(buffer, comparator);
			if(verbose2){outstream.println("Sorted buffer.");}
//			if(repair){
//				assert(false) : "TODO";
//			}
			
			for(int i=1; i<buffer.size(); i++){
				Read a=buffer.get(i-1);
				Read b=buffer.get(i);
				assert(comparator.compare(a, b)<=0) : "\n"+a+"\n"+b;
//				assert(a.mate==null) : "\n"+a+"\n"+b;
			}
			
			final Read peek=(q.isEmpty() ? null : q.peek().peek());
			final int maxIndex=(peek==null ? buffer.size() : indexOfLowestAbovePivot(buffer, peek));
			ArrayList<Read> list=new ArrayList<Read>();
			long listBases=0;//[sort/SortByName#002]
			for(int index=0; index<maxIndex; index++){
				Read r=buffer.get(index);
				assert(peek==null || comparator.compare(peek, r)>=0) :
					"\nEmitted read should sort before or tie with the next queued pivot.\n"+peek+"\n"+r;
				list.add(r);
				listBases+=r.length()+r.mateLength();//[sort/SortByName#002]
				maxLen=Tools.max(maxLen, r.length());
				if(list.size()>=MAX_BLOCK_READS || listBases>=MAX_BLOCK_BASES){//[sort/SortByName#002]: double-bound so a chromosome-scale block never overflows the writer's 2GB byte[]
					if(ros!=null){ros.add(list, id++);}
					list=new ArrayList<Read>();
					listBases=0;
				}
			}
			if(ros!=null && !list.isEmpty()){ros.add(list, id++);}
			
			ArrayList<Read> oldbuffer=buffer;
			buffer=new ArrayList<Read>(2*limit);
			for(int i=maxIndex, size=oldbuffer.size(); i<size; i++){
				buffer.add(oldbuffer.get(i));
			}
			if(verbose2){outstream.println("Buffer contains "+buffer.size()+" reads.");}
		}
		
		assert(buffer.isEmpty());
		synchronized(SortByName.class){
			maxLengthObservedStatic=Tools.max(maxLengthObservedStatic, maxLen);
		}
		if(verbose){System.err.println("Finished Merge And Dump.");}
	}

//
//	final Read peek=(q.isEmpty() ? null : q.peek().peek());
//
//	final int maxIndex=(peek==null ? buffer.size() : indexOfLowestAbovePivot(buffer, peek));
//
//	for(int index=0; index<maxIndex; index++){
//		Read r=buffer.get(index);
//		list.add(r);
//		if(list.size()>=200){
//			if(ros!=null){ros.add(list, 0);}
//			list=new ArrayList<Read>(200);
//		}
//	}
//
//	if(!list.isEmpty()){
//		if(ros!=null){ros.add(list, 0);}
//		list=null;
//	}
////	if(verbose2){outstream.println("Stopped at index "+index+".");}
//
//	ArrayList<Read> oldbuffer=buffer;
//	buffer=new ArrayList<Read>(2*limit);
//	for(int i=maxIndex, size=oldbuffer.size(); i<size; i++){
//		buffer.add(oldbuffer.get(i));
//	}
//	if(verbose2){outstream.println("Buffer contains "+buffer.size()+" reads.");}
//}
	
	/**
	 * Finds the index of the first read that sorts after the pivot read.
	 * Used to determine batch boundaries during merge operations to maintain
	 * sort order when outputting partial results.
	 *
	 * @param list Sorted list of reads to search
	 * @param pivot Reference read for comparison
	 * @return Index of first read greater than pivot
	 */
	private static final int indexOfLowestAbovePivot(final ArrayList<Read> list, final Read pivot){
		int low=0, high=list.size();
		while(low<high){
			final int mid=(low+high)>>>1;
			final Read r=list.get(mid);
			final int x=comparator.compare(pivot, r);
			if(x<0){high=mid;}
			else{low=mid+1;}
		}
//		for(int i=1; i<list.size(); i++){
//			assert(comparator.compare(list.get(i-1), list.get(i))<=0) : i+"\n"+list.get(i-1)+"\n"+ list.get(i)+"\n";
//		}
		assert(low>=list.size() || comparator.compare(pivot, list.get(low))<0) :
			"mergeAndDump needs the first remaining read to sort after the pivot: "+
			comparator.compare(pivot, list.get(low))+"\n"+
			low+", "+list.size()+"\n"+pivot.id+"\n"+list.get(low).id;
		assert(low==0 || comparator.compare(pivot, list.get(low-1))>=0) :
			"mergeAndDump may emit only reads that sort before or tie with the pivot: "+
			comparator.compare(pivot, list.get(low-1))+"\n"+
			low+", "+list.size()+"\n"+pivot.id+"\n"+list.get(low-1).id;
		return low;
	}
	
	/**
	 * Creates a background thread to sort reads and write them to temporary files.
	 * Manages temporary file creation and launches WriteThread for asynchronous
	 * sorting and output operations.
	 *
	 * @param storage List of reads to sort and output
	 * @param currentMem Current memory usage in bytes
	 * @param outstandingMem Atomic counter for tracking memory usage
	 * @param fname1 Primary output file name (null for temp file)
	 * @param fname2 Secondary output file name (null for temp file)
	 * @param useHeader Whether to preserve SAM/BAM headers
	 */
	private void sortAndDump(final ArrayList<Read> storage, final long currentMem, final AtomicLong outstandingMem, String fname1, String fname2, boolean useHeader){
		assert(currentMem>=0 && currentMem<Long.MAX_VALUE) :
			"sortAndDump adds one completion token to the caller's byte reservation; currentMem="+currentMem;
		final FileFormat wtffout1=(fname1==null ? null : ffout1);
		final FileFormat wtffout2=(fname1==null ? null : ffout2);
		String temp1=fname1;
		String temp2=fname2;
		if(temp1==null){
			synchronized(outTemp){
				if(verbose2){outstream.println("Synced to outTemp to make a temp file.");}
				temp1=getTempFile();
				if(verbose2){outstream.println("Temp file: "+temp1);}
				outTemp.add(temp1);
			}
		}

		if(verbose || true){outstream.println("Created a WriteThread for "+temp1+(temp2==null ? "" : ", "+temp2));}
		final long releaseMem=currentMem+1;
		outstandingMem.incrementAndGet();
		boolean started=false;
		try{
			WriteThread wt=new WriteThread(storage, releaseMem, outstandingMem, temp1, temp2,
					wtffout1, wtffout2, useHeader, outstream);
			//[sort/SortByName#001 FIXED]: WriteThread is now a NON-static inner class whose `errorState` IS this instance's
			//errorState (its shadowing field removed, and SortByName.errorState made volatile). So a crashed WriteThread (disk
			//full / IO error / sort assertion) now sets the tool's errorState, which process()'s `if(errorState){throw}` checks
			//after waitOnMemory has observed all writer accounting releases -> a failed background write becomes a LOUD "output may be corrupt" crash
			//instead of silently dropping the reads of a partial/missing temp file. (Also un-swallows the poisonAndWait error.)
			wt.start();
			started=true;
		}finally{
			if(!started){
				synchronized(outstandingMem){
					outstandingMem.addAndGet(-releaseMem);
					outstandingMem.notify();
				}
			}
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Background thread for sorting and writing read data to temporary files.
	 * Handles concurrent sorting operations to maximize throughput and manage
	 * memory pressure during large dataset processing.
	 */
	private class WriteThread extends Thread{//NON-static [SortByName#001]: so `errorState` below is the outer instance's, propagating failures

		/**
		 * Constructor for WriteThread with all required parameters.
		 * Initializes thread state for background sorting and file output operations.
		 *
		 * @param storage_ List of reads to be sorted and written
		 * @param currentMem_ Memory plus completion token to release
		 * @param outstandingMem_ Atomic counter for memory tracking
		 * @param fname1_ Primary output file name
		 * @param fname2_ Secondary output file name
		 * @param ffout1_ Primary output descriptor for direct output, null for a temp spill
		 * @param ffout2_ Secondary output descriptor for direct output, null for a temp spill
		 * @param useHeader_ Whether to preserve SAM/BAM headers
		 * @param outstream_ Print stream for status messages
		 */
		public WriteThread(final ArrayList<Read> storage_, final long currentMem_,
				final AtomicLong outstandingMem_, String fname1_, String fname2_,
				FileFormat ffout1_, FileFormat ffout2_, boolean useHeader_, PrintStream outstream_){
			storage=storage_;
			currentMem=currentMem_;
			outstandingMem=outstandingMem_;
			fname1=fname1_;
			fname2=fname2_;
			ffout1=ffout1_;
			ffout2=ffout2_;
			useHeader=useHeader_;
			outstream=outstream_;
		}
		
		@Override
		public void run(){
			try{
				if(verbose){outstream.println("Started a WriteThread.");}
				//This writer also submits dense ascending batch IDs, including the direct-output path.
				final FileFormat ff1=(ffout1==null ?
					FileFormat.testOutput(fname1, FileFormat.FASTQ, null, true, false, false, fname2!=null) : ffout1);
				final FileFormat ff2=(ffout2==null ?
					FileFormat.testOutput(fname2, FileFormat.FASTQ, null, true, false, false, fname2!=null) : ffout2);
				final Writer ros;
				if(ff1!=null){
					final int buff=4;
					ros=WriterFactory.getStream(ff1, ff2, null, null, buff, null, useHeader, -1);
					ros.start(); //Start the stream
				}else{ros=null;}

				if(verbose){outstream.println("Started a ros.");}

				// Critical section that was likely crashing
				Shared.sort(storage, comparator);

				if(verbose){outstream.println("Sorted reads.");}

				ArrayList<Read> buffer=new ArrayList<Read>();
				long bufferBases=0;//[sort/SortByName#002]
				long id=0;
				for(int i=0, lim=storage.size(); i<lim; i++){
					Read r=storage.set(i, null);
					buffer.add(r);
					bufferBases+=r.length()+r.mateLength();//[sort/SortByName#002]
					if(buffer.size()>=MAX_BLOCK_READS || bufferBases>=MAX_BLOCK_BASES){//[sort/SortByName#002]: double-bound (reads AND bases)
						if(ros!=null){ros.add(buffer, id);}
						id++;
						buffer=new ArrayList<Read>();
						bufferBases=0;
					}
				}
				if(ros!=null && buffer.size()>0){ros.add(buffer, id);}
				if(ros.poisonAndWait()){errorState=true;}//[SortByName#001]: monotonic (only ever SETS true) — a |= RMW on the shared volatile could let one WriteThread's success revert another's error (G11 catch)
				if(verbose){outstream.println("Closed ros.");}
			}catch(Throwable e){
				// Catching Throwable ensures we catch Assertions and RuntimeExceptions
				System.err.println("Error in WriteThread:");
				e.printStackTrace();
				errorState=true;
			}finally{
				// ALWAYS release memory/completion accounting and notify, even if we crashed
				synchronized(outstandingMem){
					outstandingMem.addAndGet(-currentMem);
					if(verbose){outstream.println("Decremented outstandingMem: "+outstandingMem);}
					outstandingMem.notify();
					if(verbose){outstream.println("Notified outstandingMem.");}
				}
			}
		}
		
		/** List of reads to be sorted by this thread */
		final ArrayList<Read> storage;
		/** Memory plus completion token released by this thread */
		final long currentMem;
		/** Atomic counter tracking outstanding memory across all threads */
		final AtomicLong outstandingMem;
		/** Primary output file name for this sorting thread */
		final String fname1;
		/** Secondary output file name for this sorting thread */
		final String fname2;
		/** Primary direct-output descriptor, or null to create a temp-spill descriptor */
		final FileFormat ffout1;
		/** Secondary direct-output descriptor, or null to create a temp-spill descriptor */
		final FileFormat ffout2;
		/** Whether to preserve SAM/BAM headers in output */
		final boolean useHeader;
		//[SortByName#001]: WriteThread's own errorState field REMOVED so `errorState` in run() resolves to the outer
		//SortByName.errorState (volatile), propagating background-write failures to the tool instead of a dead field.
		/** Print stream for this thread's status messages */
		final PrintStream outstream;

	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Primary input file path */
	private String in1=null;
	/** Secondary input file path */
	private String in2=null;
	
	/** Primary quality input file path */
	private String qfin1=null;
	/** Secondary quality input file path */
	private String qfin2=null;

	/** Primary output file path */
	private String out1=null;
	/** Secondary output file path */
	private String out2=null;
	
	/** List of temporary file names created during sorting */
	private ArrayList<String> outTemp=new ArrayList<String>();
	
	/** Override input file extension */
	private String extin=null;
	/** Override output file extension */
	private String extout=null;
	
	/** File extension for temporary files */
	private String tempExt=null;

	/** Path to GI to taxonomy ID mapping table file */
	private String giTableFile=null;;
	/** Path to accession to taxonomy ID mapping file */
	private String accessionFile=null;
	/** Whether taxa sorting may load a taxonomic tree */
	private boolean useTree=true;
	
	/*--------------------------------------------------------------*/

	/** Maximum read length observed during processing */
	long maxLengthObserved=0;
	/** Static maximum read length observed across all instances */
	private static long maxLengthObservedStatic=0;
	/** Whether quality scores are present in input data */
	private final boolean qualityObserved;
	/** Static flag indicating if quality scores have been observed */
	private static boolean qualityObservedStatic;
	
	/** Number of reads processed */
	protected long readsProcessed=0;
	/** Number of bases processed */
	protected long basesProcessed=0;

	/** Quit after processing this many input reads; -1 means no limit */
	private long maxReads=-1;

	/** Whether to delete successful merge inputs, normally temporary spills */
	private boolean delete=true;
	/** Whether to delete temporary files immediately after use */
	private boolean deleteEarly=false;
	
	/** Whether to preserve shared SAM/BAM headers */
	private boolean useSharedHeader=false;
	
	/** Whether temporary files are allowed for external sorting */
	private boolean allowTempFiles=true;
	
	/** Minimum read length to include in sorting */
	private int minlen=0;

	/** Memory multiplier for individual sort blocks (0.30 default) */
	private float memBlockMult=0.30f; //Crashed once at old default 0.35
	/** Memory multiplier for total memory usage (0.65 default) */
	private float memTotalMult=0.65f; //Crashed once at old default 0.75
	
	/** Max files to merge per pass */
	private int maxFiles=12;
	/** Whether maxFiles was explicitly set by user */
	private boolean setMaxFiles=false;
	
	/** Static limit for merge file operations (24) */
	private static int mergeFileLimit=24;

	/** [sort/SortByName#002] Output blocks handed to the writer are DOUBLE-bounded: at most this many
	 * reads OR this many bases, whichever comes first.  FastqWriter formats each block into a single
	 * byte[] capped at Integer.MAX_VALUE (~2GB); a read-count-only bound overflows it on chromosome-scale
	 * scaffolds (a 200-read block of RefSeq plant/vertebrate contigs can clear 2GB).  100Mbp/block stays
	 * far under the cap for both FASTA (~100MB) and FASTQ (~200MB). */
	private static final int MAX_BLOCK_READS=100000;
	private static final long MAX_BLOCK_BASES=100000000L;//100 Mbp
	
	/** Whether to generate k-mer data for topological sorting */
	private boolean genKmer=true;
	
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
	
	/** Whether clump-based sorting comparator is being used */
	private final boolean clump;
	
	/** Static comparator used for sorting reads (default: ReadComparatorName) */
	private static ReadComparator comparator=ReadComparatorName.comparator;
	
	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Print status messages to this output stream */
	private PrintStream outstream=System.err;
	/** Print verbose messages */
	public static boolean verbose=false;
	/** Print verbose messages */
	public static final boolean verbose2=false;
	/** True if an error was encountered. Volatile [SortByName#001]: written by background WriteThreads (non-static inner
	 * class) and read by process() after waitOnMemory observes accounting release; volatile guarantees the failure is visible. */
	public volatile boolean errorState=false;
	/** Overwrite existing output files */
	private boolean overwrite=true;
	/** Append to existing output files */
	private boolean append=false;
	
}
