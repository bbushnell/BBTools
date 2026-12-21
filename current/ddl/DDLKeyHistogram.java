package ddl;

import java.util.ArrayList;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;

import cardinality.DynamicDemiLog;
import shared.Timer;

/**
 * Histograms the frequency of DDL sketch bucket values across an entire
 * sketch set, binned by the top N bits of the 16-bit value.  Each bucket
 * stores a 16-bit value (0..65535); value 0 means an empty bucket and is
 * excluded.  Low values dominate the index when it holds many tiny/dense
 * sketches (like mitochondria), so this reveals how much of the index the
 * lowest values occupy and thus how much could be dropped to shrink it.
 *
 * Usage: DDLKeyHistogram <sketch.tsv.gz> [bits=6] [k=25] [t=32]
 *
 * @author Noire
 * @date August 3, 2026
 */
public class DDLKeyHistogram {

	public static void main(String[] args){
		String inFile=null;
		int k=25, threads=32, bits=6;
		for(String arg : args){
			String[] split=arg.split("=");
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(a.equals("k")){k=Integer.parseInt(b);}
			else if(a.equals("t") || a.equals("threads")){threads=Integer.parseInt(b);}
			else if(a.equals("bits")){bits=Integer.parseInt(b);}
			else if(a.equals("exponent") || a.equals("ebits")){DynamicDemiLog.setExponent(Integer.parseInt(b));}
			else if(inFile==null){inFile=arg;}
		}
		if(inFile==null){
			System.err.println("Usage: DDLKeyHistogram <sketch.tsv.gz> [bits=6] [k=25] [t=32]");
			System.exit(1);
		}
		if(bits<1 || bits>16){throw new IllegalArgumentException("bits must be in [1,16]: "+bits);}
		if(threads<1){throw new IllegalArgumentException("Threads must be positive: "+threads);}

		Timer t=new Timer();
		System.err.println("Loading "+inFile+"...");
		final ArrayList<DDLRecord> records=DDLLoaderMT.loadFile(inFile, k, threads);
		System.err.println("Loaded "+records.size()+" records.");

		final int n=records.size();
		final int buckets=n==0 ? 0 : records.get(0).ddl.buckets;
		final boolean uniformWidth=records.stream().allMatch(record -> record.ddl.buckets==buckets);
		final int nBins=1<<bits;
		final int shift=16-bits;
		final int workerCount=Math.min(threads, n);

		System.err.println("Histogramming "+n+" records with "+workerCount+" threads...");

		final long[] hist=histogram(records, nBins, shift, workerCount);
		long totalNonzero=0;
		for(long count : hist){totalNonzero+=count;}

		t.stop();
		System.err.println("Done in "+t+".");

		final double denom=(totalNonzero>0 ? totalNonzero : 1);
		final StringBuilder sb=new StringBuilder();
		sb.append("Bin\tRangeLow\tRangeHigh\tCount\tFraction\tCumulative\n");
		long cumulative=0;
		for(int bin=0; bin<nBins; bin++){
			final int lo=bin<<shift;
			final int hi=((bin+1)<<shift)-1;
			cumulative+=hist[bin];
			sb.append(bin).append('\t').append(lo).append('\t').append(hi).append('\t')
				.append(hist[bin]).append('\t')
				.append(String.format("%.6f", hist[bin]/denom)).append('\t')
				.append(String.format("%.6f", cumulative/denom)).append('\n');
		}
		System.out.print(sb);

		System.err.println("Total records:       "+n);
		System.err.println("Buckets per record:  "+(uniformWidth ? Integer.toString(buckets) : "mixed"));
		System.err.println("Total non-zero cells: "+totalNonzero);
	}

	private static long[] histogram(ArrayList<DDLRecord> records, int nBins, int shift, int workerCount){
		final long[] hist=new long[nBins];
		if(workerCount==0){return hist;}

		final AtomicInteger nextQuery=new AtomicInteger(0);
		final ExecutorService executor=Executors.newFixedThreadPool(workerCount);
		try{
			final ArrayList<Future<long[]>> workers=new ArrayList<>(workerCount);
			for(int wi=0; wi<workerCount; wi++){
				workers.add(executor.submit(()->{
					final long[] local=new long[nBins];
					while(!Thread.currentThread().isInterrupted()){
						final int qi=nextQuery.getAndIncrement();
						if(qi>=records.size()){break;}
						for(char value : records.get(qi).ddl.maxArray()){
							if(value!=0){local[value>>>shift]++;}
						}
					}
					return local;
				}));
			}
			for(Future<long[]> worker : workers){
				final long[] local=worker.get();
				for(int bin=0; bin<nBins; bin++){hist[bin]+=local[bin];}
			}
		}catch(InterruptedException e){
			Thread.currentThread().interrupt();
			throw new IllegalStateException("Interrupted while tallying DDL registers", e);
		}catch(ExecutionException e){
			throw new IllegalStateException("DDL histogram worker failed", e.getCause());
		}finally{
			executor.shutdownNow();
		}
		return hist;
	}
}
