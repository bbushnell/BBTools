package kmer;

import java.util.concurrent.atomic.AtomicInteger;

import shared.Shared;
import shared.Tools;
import structures.SuperLongList;

/**
 * Creates k-mer frequency histograms from hash tables with multi-threaded and
 * single-threaded processing strategies.
 * In count-valued tables, bin c counts distinct keys having count c. In the dense
 * API, values at or above histMax accumulate in the last bin. The raw API preserves
 * values supplied by each table's SuperLongList traversal. List-valued backends
 * define their own scalar view. The caller must exclude table mutations during traversal.
 * Worker failures are propagated after all workers terminate, without returning
 * a partial histogram.
 *
 * @author Brian Bushnell
 * @date 2013
 */
public final class HistogramMaker{

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Fills a histogram array with k-mer frequency counts from the provided tables.
	 * Allocates the array and selects direct or worker processing from the configured
	 * thread count and table count. Input table references must be non-null and stable.
	 *
	 * @param tables Array of k-mer tables to process
	 * @param histMax Nonnegative final bin index; histMax+1 must be an allocatable array length
	 * @return New histogram of length histMax+1, including overflow in its final bin
	 */
	public static long[] fillHistogram(final AbstractKmerTable[] tables, final int histMax){
		if(Shared.threads()>2){
			return fillHistogram_MT(tables, histMax);
		}else{
			return fillHistogram_ST(tables, histMax);
		}
	}

	/**
	 * Collects unclipped scalar values using each table's SuperLongList traversal.
	 * The caller must exclude table mutations until this method returns. The result
	 * is a new caller-owned mutable summary; its overflow list is not sorted.
	 * This does not replace the dense API: some backends omit nonpositive values
	 * from their raw traversal even when the dense traversal counts those cells.
	 * Worker selection and failure propagation follow the dense API's policy.
	 *
	 * @param tables Stable array of non-null tables to process
	 * @param denseLimit Dense-array sizing hint, clamped to 5000..100000; not a count cutoff
	 * @return Exact supplied values, retaining one long per value at or above the dense limit
	 */
	public static SuperLongList fillHistogramRaw(final AbstractKmerTable[] tables, final int denseLimit){
		assert(tables!=null) : "Raw histogram traversal requires an array of stable tables.";
		int threads=Shared.threads();
		threads=(threads>2 ? Tools.min((threads>20 ? threads/2 : threads), (tables.length+1)/2, 32) : 1);
		if(threads<2){
			final SuperLongList result=new SuperLongList(Tools.mid(5000, denseLimit, 100000));
			for(AbstractKmerTable table : tables){table.fillHistogram(result);}
			return result;
		}
		final FillThread[] array=new FillThread[threads];
		final AtomicInteger next=new AtomicInteger(0);
		for(int i=0; i<threads; i++){array[i]=new FillThread(tables, denseLimit, next);}
		for(FillThread pt : array){pt.start();}
		Throwable failure=null;
		for(FillThread pt : array){
			while(pt.getState()!=Thread.State.TERMINATED){
				try{
					pt.join();
				}catch(InterruptedException e){
					//All accumulators must be quiescent before failure propagation or reduction.
					e.printStackTrace();
				}
			}
			if(failure==null){failure=pt.failure;}
		}
		rethrowFailure(failure);
		final SuperLongList result=new SuperLongList(Tools.mid(5000, denseLimit, 100000));
		for(FillThread pt : array){
			result.add(pt.sll);
			pt.sll=null;
		}
		return result;
	}

	/**
	 * Single-threaded histogram filling implementation.
	 * Processes tables sequentially to generate frequency distribution.
	 *
	 * @param tables Array of k-mer tables to process
	 * @param histMax Maximum histogram bin value
	 * @return Array containing frequency counts for each histogram bin
	 */
	private static long[] fillHistogram_ST(final AbstractKmerTable[] tables, final int histMax){
		long[] ca=new long[histMax+1];
		for(AbstractKmerTable set : tables){
			set.fillHistogram(ca, histMax);
		}
		return ca;
	}

	/**
	 * Distributes table processing across worker threads and accumulates results.
	 * Workers claim tables with a shared atomic counter. Only the calling thread
	 * combines their private accumulators, after every worker succeeds.
	 * Caps workers at 32 and half the table count rounded up; configured counts above 20
	 * are halved first. Falls back to direct traversal if fewer than two workers result.
	 * Interrupted joins are logged and retried.
	 *
	 * @param tables Array of k-mer tables to process
	 * @param histMax Maximum histogram bin value
	 * @return Array containing accumulated frequency counts from all threads
	 */
	private static long[] fillHistogram_MT(final AbstractKmerTable[] tables, final int histMax){
		int threads=Shared.threads();
		threads=Tools.min((threads>20 ? threads/2 : threads), (tables.length+1)/2, 32);
		if(threads<2){return fillHistogram_ST(tables, histMax);}

		final FillThread[] array=new FillThread[threads];
		final AtomicInteger next=new AtomicInteger(0);
		for(int i=0; i<threads; i++){array[i]=new FillThread(tables, histMax, next);}
		for(int i=0; i<threads; i++){array[i].start();}

		//Wait for completion of all threads before propagating a failure or reducing the private accumulators.
		final long[] ca=new long[histMax+1];
		Throwable failure=null;
		for(FillThread pt : array){

			//Wait until this thread has terminated
			while(pt.getState()!=Thread.State.TERMINATED){
				try{
					pt.join();
				}catch(InterruptedException e){
					//Keep waiting so every owned accumulator is quiescent before reduction.
					e.printStackTrace();
				}
			}

			//Track whether any threads failed
			if(failure==null){failure=pt.failure;}
		}
		rethrowFailure(failure);
		//Accumulate per-thread statistics
		for(FillThread pt : array){
			pt.sll.addTo(ca);
			pt.sll=null;
		}
		return ca;
	}

	/** Preserves the first worker exception/error after every owned worker has terminated. */
	private static void rethrowFailure(final Throwable failure){
		if(failure==null){return;}
		if(failure instanceof RuntimeException){throw (RuntimeException)failure;}
		if(failure instanceof Error){throw (Error)failure;}
		throw new RuntimeException("K-mer histogram worker failed.", failure);
	}

	/*--------------------------------------------------------------*/
	/*----------------        Inner Classes         ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Worker thread for parallel histogram generation.
	 * Processes assigned k-mer tables and accumulates histogram data
	 * in a thread-local SuperLongList for later aggregation.
	 */
	private static class FillThread extends Thread{

		/**
		 * Borrows the tables/counter and allocates a private accumulator; does not start.
		 * @param tables_ Shared array of k-mer tables to process
		 * @param histMax_ Dense-accumulator sizing hint, clamped to 5000..100000
		 * @param next_ Atomic counter for work distribution among threads
		 */
		FillThread(final AbstractKmerTable[] tables_, int histMax_, AtomicInteger next_){
			tables=tables_;
			next=next_;
			sll=new SuperLongList(Tools.mid(5000, histMax_, 100000));
		}

		/** Claims tables and accumulates their values, retaining any failure for the caller. */
		@Override
		public void run(){
			try{
				for(int tnum=next.getAndIncrement(); tnum<tables.length; tnum=next.getAndIncrement()){
					tables[tnum].fillHistogram(sll);
				}
			}catch(Throwable t){failure=t;}
		}

		/** Shared array of k-mer tables to process */
		final AbstractKmerTable[] tables;
		/** Atomic counter for thread-safe work distribution */
		final AtomicInteger next;
		/** Thread-local histogram accumulator for collecting frequency data */
		SuperLongList sll;
		/** Failure published to the coordinator instead of returning a partial histogram. */
		volatile Throwable failure;

	}

}
