package clump2;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.concurrent.atomic.AtomicLongArray;

import fileIO.FileFormat;
import fileIO.ReadWrite;
import sort.SortByName;
import stream.Streamer;
import stream.StreamerFactory;
import stream.Writer;
import stream.Read;
import structures.ListNum;

/**
 * Drains a read stream into borrowed, already-started output streams. Owns input
 * closure during processing; output closure remains the caller's responsibility.
 * Supports optional name sorting through a temporary FASTQ file and distribution
 * by pivot. Instances are single-use and require exclusive input consumption.
 *
 * @author Brian Bushnell
 * @date January 2025
 */
public class StreamToOutput{
	
	/**
	 * Creates a StreamToOutput from file format specifications.
	 * Creates, retains and starts the input stream immediately.
	 *
	 * @param ffin1 Primary input file format
	 * @param ffin2 Secondary input file format (may be null for single-end)
	 * @param rosa_ Array of output streams for read distribution
	 * @param outIds_ Shared next-batch IDs aligned with every destination writer
	 * @param old K-mer comparator for hashing (may be incremented)
	 * @param sortByName_ Whether to sort reads by name before processing
	 * @param incrementComparator Whether to increment the seed and decrement the border
	 */
	public StreamToOutput(FileFormat ffin1, FileFormat ffin2, Writer[] rosa_, AtomicLongArray outIds_, KmerComparator old, boolean sortByName_, boolean incrementComparator){
		assert(rosa_==null || (outIds_!=null && outIds_.length()==rosa_.length)) : "Writer batch IDs must align with the shared destination array";
		cris=StreamerFactory.getReadInputStream(-1, false, ffin1, ffin2, null, null, -1);
		cris.start();
		rosa=rosa_;
		outIds=outIds_;
		kc=(incrementComparator ? new KmerComparator(old.k, old.seed+1, old.border-1, old.hashes, false, false) : old);
		sortByName=sortByName_;
	}
	
	/**
	 * Creates a StreamToOutput from an existing input stream.
	 * Transfers input consumption/closure to this bridge without starting it.
	 *
	 * @param cris_ Already-started input stream to process
	 * @param rosa_ Array of output streams for read distribution
	 * @param outIds_ Shared next-batch IDs aligned with every destination writer
	 * @param old K-mer comparator for hashing (may be incremented)
	 * @param sortByName_ Whether to sort reads by name before processing
	 * @param incrementComparator Whether to increment the seed and decrement the border
	 */
	public StreamToOutput(Streamer cris_, Writer[] rosa_, AtomicLongArray outIds_, KmerComparator old, boolean sortByName_, boolean incrementComparator){
		assert(rosa_==null || (outIds_!=null && outIds_.length()==rosa_.length)) : "Writer batch IDs must align with the shared destination array";
		cris=cris_;
		rosa=rosa_;
		outIds=outIds_;
		kc=(incrementComparator ? new KmerComparator(old.k, old.seed+1, old.border-1, old.hashes, false, false) : old);
		sortByName=sortByName_;
	}
	
	/**
	 * Main processing method that streams reads from input to outputs.
	 * Optionally sorts reads by name using temporary files before distribution.
	 * Routes to single or multi-stream processing based on output array size.
	 * With no destinations, still consumes/counts reads and closes the input.
	 * @return true if errors occurred during processing, false otherwise
	 */
	public boolean process(){
		//The optional sort spills as needed and writes a temporary FASTQ. SortByName's
		//Streamer processInner accepts our input stream but does not close it.
		File temp=null;
		try{
			if(sortByName){
				try{
					temp=File.createTempFile("temp_namesort_", ".fq.gz");
				}catch(IOException e){
					throw new RuntimeException("Could not create a temporary name-sort file", e);
				}
				//stdin.fq supplies required input metadata only: processInner consumes cris,
				//so no stdin reader is created. Preserve its pairing in the temporary file reader.
				SortByName sbn=new SortByName(new String[] {"in=stdin.fq", "out="+temp.getAbsolutePath(),
						"overwrite=t", "interleaved="+cris.paired()});
				sbn.processInner(cris);
				errorState|=sbn.errorState;
				errorState|=ReadWrite.closeStream(cris);
				cris=null;
				if(errorState){return true;}
				FileFormat ff=FileFormat.testInput(temp.getAbsolutePath(), null, false);
				cris=StreamerFactory.getReadInputStream(-1, false, ff, null, null, null, -1);
				cris.start();
			}
			if(rosa==null || rosa.length<=1){
				processSingle(cris);
			}else{
				processMulti(cris);
			}
		}finally{
			errorState|=ReadWrite.closeStream(cris);
			if(temp!=null){temp.delete();}
		}
		return errorState;
	}
	
	/**
	 * Drains reads to one output stream, or counts them when no output is supplied.
	 * Forwards whole batches without distribution when an output is present.
	 * Tracks read and base counts during processing.
	 * @param cris Input stream to read from
	 */
	public void processSingle(Streamer cris){
		
		ListNum<Read> ln=cris.nextList();
		ArrayList<Read> reads=(ln!=null ? ln.list : null);
		
		while(ln!=null && reads!=null){//Streamer permits empty nonterminal batches.
			if(rosa!=null && rosa.length>0){rosa[0].add(reads, outIds.getAndIncrement(0));}
			
			for(Read r : reads){
				readsIn+=r.pairCount();
				basesIn+=r.pairLength();
			}
			
			cris.returnList(ln);
			
			ln=cris.nextList();
			reads=(ln!=null ? ln.list : null);
		}
		
		if(ln!=null){
			cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
		}
	}
	
	/**
	 * Processes reads for multiple output stream scenario.
	 * Distributes reads across output streams based on k-mer hash values.
	 * Uses modulo operation to assign reads to groups deterministically.
	 * @param cris Input stream to read from
	 */
	public void processMulti(Streamer cris){
		final int groups=rosa.length;
		
		@SuppressWarnings("unchecked")
		final ArrayList<Read>[] out=new ArrayList[groups];
		for(int i=0; i<out.length; i++){
			out[i]=new ArrayList<Read>();
		}
		
		ListNum<Read> ln=cris.nextList();
		ArrayList<Read> reads=(ln!=null ? ln.list : null);
		
		while(ln!=null && reads!=null){//Streamer permits empty nonterminal batches.
			for(Read r : reads){
				//Fixed [clump/StreamToOutput#001]: hash the selected pivot just as the normal
				//KmerSort hash-and-split path does. KmerSort3 supplies next-pass comparator
				//selection when repartitioning; raw-pivot modulo used different destinations.
				//Clumpify2 inherited this fix from the original clump package.
				//Base composition could bias group sizes under raw modulo. On a later pass, even
				//equal pivots could land in different groups depending on which output path wrote
				//them. This could reduce clumping and correction; all reads were still written.
				//This path assumes a read with bases and a valid pivot; fillShort supplies one for short reads.
				long kmer=kc.hash(r, null, 0, false);
				int group=(int)(kc.hash(kmer)%groups);
				out[group].add(r);
				
				readsIn+=r.pairCount();
				basesIn+=r.pairLength();
			}
			for(int group=0; group<groups; group++){
				rosa[group].add(out[group], outIds.getAndIncrement(group));
				out[group]=new ArrayList<Read>();
			}
			
			cris.returnList(ln);
			
			ln=cris.nextList();
			reads=(ln!=null ? ln.list : null);
		}
		
		if(ln!=null){
			cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
		}
	}
	
	/** Total number of reads transferred, including linked mates. */
	long readsIn=0;
	/** Total number of bases transferred, including linked mates. */
	long basesIn=0;
	
//	final FileFormat ffin1;
//	final FileFormat ffin2;
	/** Input stream for reading sequence data */
	Streamer cris;
	/** Array of output streams for distributing processed reads */
	Writer[] rosa;
	/** Destination IDs shared with all producers using the same writers. */
	final AtomicLongArray outIds;
	/** K-mer comparator used for hashing reads during multi-stream distribution */
	final KmerComparator kc;
	/** Whether to sort reads by name before processing */
	final boolean sortByName;
	
	/** Tracks whether any errors occurred during processing */
	boolean errorState=false;
	
}
