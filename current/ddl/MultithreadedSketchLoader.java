package ddl;

import java.util.concurrent.atomic.AtomicReference;

import cardinality.CardinalityTracker;
import cardinality.DynamicDemiLog;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import stream.Read;
import stream.Streamer;
import stream.StreamerFactory;
import structures.ListNum;

/**
 * Utility class for loading a CardinalityTracker (sketch) from a sequence file
 * using multiple worker threads.
 *
 * Threading pattern mirrors LogLogWrapper: one Streamer feeds read batches to
 * N worker threads, each holding its own per-thread tracker.  After all threads
 * finish, the per-thread trackers are merged into a single result via add().
 *
 * When maxThreads == 1, the calling thread hashes the Streamer's batches
 * without starting a sketch worker.
 *
 * @author Brian Bushnell, Noire
 * @date May 2026
 */
public class MultithreadedSketchLoader {

	/*--------------------------------------------------------------*/
	/*----------------           Public API          ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Loads a sequence file and returns a populated CardinalityTracker.
	 *
	 * @param fname       Path to the input sequence file (FASTA or FASTQ).
	 * @param trackerType Tracker type string accepted by CardinalityTracker.makeTracker()
	 *                    (e.g. "DDL", "DynamicDemiLog", "BBLog").  Null uses the
	 *                    current default (Parser.loglogType).
	 * @param buckets     Number of buckets; will be rounded up to the next power of 2.
	 * @param k           K-mer length for hashing.
	 * @param seed        Hash seed.  Use 0 for the library default, 12345L to match
	 *                    DDLCompare's current behaviour.
	 * @param minProb     Minimum per-base probability for quality filtering; 0 disables.
	 * @param makeCounts  If true and tracker is DDL, allocate count/GC arrays for
	 *                    composition analysis.
	 * @param maxThreads  Maximum sketch worker threads. 1 hashes on the calling thread.
	 * @return A fully populated CardinalityTracker ready for cardinality() or comparison.
	 */
	public static CardinalityTracker loadTrackerFromSequence(
			final String fname,
			final String trackerType,
			final int buckets,
			final int k,
			final long seed,
			final float minProb,
			final boolean makeCounts,
			final int maxThreads) {

		final FileFormat ff=FileFormat.testInput(fname, FileFormat.FASTA, null, true, true);
		final CardinalityTracker result=createTracker(trackerType, buckets, k, seed, minProb, makeCounts);
		final Streamer input=StreamerFactory.getReadInputStream(-1, false, ff, null, -1);
		final AtomicReference<Throwable> failure=new AtomicReference<>();
		Throwable primary=null;
		try{
			if(maxThreads<=1){
				input.start();
				consume(input, result, failure);
			}else{
				final SketchThread[] workers=new SketchThread[maxThreads]; // Multi-threaded path: N worker threads share one Streamer.
				for(int t=0; t<maxThreads; t++){
					workers[t]=new SketchThread(createTracker(trackerType, buckets, k, seed, minProb, makeCounts),
						input, failure);
				}
				input.start();
				runWorkers(workers);
				if(failure.get()==null){
					for(SketchThread worker : workers){result.add(worker.tracker);}
				}
			}
			if(failure.get()!=null){throw new IllegalStateException("Could not sketch input: "+fname, failure.get());}
		}catch(RuntimeException | Error e){
			primary=e;
			throw e;
		}finally{
			try{
				if(ReadWrite.closeStream(input) && primary==null){
					throw new IllegalStateException("Error reading sketch input: "+fname);
				}
			}catch(RuntimeException | Error closing){
				if(primary==null){throw closing;}
				if(primary!=closing){primary.addSuppressed(closing);}
			}
		}
		return result;
	}

	/**
	 * Convenience overload: seed=0, minProb=0, makeCounts=false.
	 */
	public static CardinalityTracker loadTrackerFromSequence(
			final String fname,
			final String trackerType,
			final int buckets,
			final int maxThreads) {
		return loadTrackerFromSequence(fname, trackerType, buckets, 31, 0L, 0f, false, maxThreads);
	}

	/*--------------------------------------------------------------*/
	/*----------------        Implementation         ----------------*/
	/*--------------------------------------------------------------*/

	/** Returns every borrowed batch. A hashing error leaves the reader free to reach EOF. */
	private static void consume(Streamer input, CardinalityTracker tracker, AtomicReference<Throwable> failure){
		for(ListNum<Read> batch=input.nextList(); batch!=null; batch=input.nextList()){
			try{
				if(!batch.isEmpty() && failure.get()==null){
					for(Read read : batch){tracker.hash(read);}
				}
			}catch(RuntimeException | Error e){
				failure.compareAndSet(null, e);
			}finally{
				input.returnList(batch);
			}
		}
	}

	/** Waits for every started worker before closing the shared input. */
	private static void runWorkers(SketchThread[] workers){
		int started=0;
		InterruptedException interrupted=null;
		try{
			for(SketchThread worker : workers){
				worker.start();
				started++;
			}
		}finally{
			for(int t=0; t<started; t++){
				while(workers[t].isAlive()){
					try{workers[t].join();}
					catch(InterruptedException e){interrupted=e;}
				}
			}
			if(interrupted!=null){Thread.currentThread().interrupt();}
		}
		if(interrupted!=null){
			throw new IllegalStateException("Interrupted while waiting for sketch workers", interrupted);
		}
	}

	/** Creates a tracker, routing through DynamicDemiLog.create when makeCounts is needed. */
	private static CardinalityTracker createTracker(
			final String trackerType, final int buckets, final int k,
			final long seed, final float minProb, final boolean makeCounts) {
		if(makeCounts && ("DDL".equalsIgnoreCase(trackerType) || "DynamicDemiLog".equalsIgnoreCase(trackerType))){
			return DynamicDemiLog.create(buckets, k, seed, minProb, true);
		}
		return CardinalityTracker.makeTracker(trackerType, buckets, k, seed, minProb);
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes         ----------------*/
	/*--------------------------------------------------------------*/

	/** Worker thread: pulls batches from the shared Streamer and hashes k-mers
	 *  into its own per-thread CardinalityTracker. */
	private static class SketchThread extends Thread {

		SketchThread(CardinalityTracker tracker_, Streamer input_, AtomicReference<Throwable> failure_){
			tracker=tracker_;
			input=input_;
			failure=failure_;
		}

		@Override
		public void run() {
			try{
				consume(input, tracker, failure);
			}catch(RuntimeException | Error e){
				failure.compareAndSet(null, e);
			}
		}

		/** Per-thread tracker; merged into the combined result after join(). */
		final CardinalityTracker tracker;
		private final Streamer input;
		private final AtomicReference<Throwable> failure;
	}

}
