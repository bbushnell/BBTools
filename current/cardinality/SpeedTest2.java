package cardinality;

import parse.Parse;
import rand.FastRandomXoshiro;
import java.util.concurrent.atomic.AtomicLong;
import java.util.concurrent.atomic.AtomicReference;

/**
 * Cache-pressure throughput benchmark for cardinality estimators.
 * Each thread maintains N simultaneous estimators, cycling through them
 * every add. Simulates real-world deployment with many active sketches.
 *
 * @author Brian Bushnell, Chloe
 */
public class SpeedTest2 {

	public static void main(String[] args){
		CardinalityTracker.clampToAdded=false;

		int buckets=2048;
		int memBytes=0;
		int sim=128;
		long maxCard=40_000_000L;
		int threads=Runtime.getRuntime().availableProcessors();
		String typeFilter=null;

		for(int i=0; i<args.length; i++){
			final String arg=args[i].toLowerCase();
			final int eq=arg.indexOf('=');
			if(eq<0){continue;}
			final String key=arg.substring(0, eq);
			final String val=arg.substring(eq+1);
			if(key.equals("buckets") || key.equals("b")){buckets=Integer.parseInt(val);}
			else if(key.equals("mem")){memBytes=(int)Parse.parseKMGBinary(val);}
			else if(key.equals("sim") || key.equals("simultaneous")){sim=Integer.parseInt(val);}
			else if(key.equals("maxcard") || key.equals("card")){maxCard=Long.parseLong(val);}
			else if(key.equals("threads") || key.equals("t")){threads=Integer.parseInt(val);}
			else if(key.equals("type") || key.equals("loglogtype")){typeFilter=val;}
			else{throw new RuntimeException("Unknown parameter '"+args[i]+"'");}
		}

		final int totalSim=threads*sim;
		final String[] allTypes={"avll", "exa", "udll6m", "ull", "dll4", "ll6", "hll4", "hlll", "htc4", "htb"};
		final String[] allLabels={"AVLL", "EXA", "UDLL", "ULL", "DLL4", "LL6", "HLL4", "HLLL", "HTC4", "HTB"};

		System.err.println("SpeedTest2: "+(memBytes>0 ? "mem="+memBytes : "buckets="+buckets)+
			" sim/thread="+sim+" totalSim="+totalSim+" maxCard="+maxCard+" threads="+threads+
			(typeFilter!=null ? " type="+typeFilter : " type=ALL"));
		System.out.println("Type\tBuckets\tM_adds/s\tAvgCard\tExpectedCard\tSimultaneous");

		for(int i=0; i<allTypes.length; i++){
			if(typeFilter!=null && !allTypes[i].equals(typeFilter)){continue;}
			final int b=(memBytes>0 ? CardinalityTracker.memToBuckets(allTypes[i], memBytes) : buckets);
			runTest(allLabels[i], allTypes[i], b, sim, maxCard, threads);
		}
	}

	static void runTest(String label, String type, int buckets,
			int sim, long maxCard, int threads){
		final int k=31;
		final AtomicLong cardSum=new AtomicLong(0);
		final AtomicReference<Throwable> error=new AtomicReference<>();
		final int totalSim=threads*sim;
		final CardinalityTracker[][] allCts=new CardinalityTracker[threads][];

		final Thread[] workers=new Thread[threads];
		final long t0=System.nanoTime();

		for(int ti=0; ti<threads; ti++){
			final int threadId=ti;
			workers[ti]=new Thread(()->{
				final FastRandomXoshiro rng=new FastRandomXoshiro(threadId*982451653L+123456789L);
				final CardinalityTracker[] cts=new CardinalityTracker[sim];
				allCts[threadId]=cts;
				final long[] masks=new long[sim];
				for(int i=0; i<sim; i++){
					cts[i]=DDLCalibrationDriver.makeInstance(type, buckets, k, 0, 0);
					masks[i]=rng.nextLong();
				}

				for(long c=0; c<maxCard; c++){
					final long base=rng.nextLong();
					for(int i=0; i<sim; i++){
						cts[i].add(base^masks[i]);
					}
				}

				long localCardSum=0;
				for(int i=0; i<sim; i++){
					cts[i].lastCardinality=-1;
					localCardSum+=cts[i].cardinality();
				}
				cardSum.addAndGet(localCardSum);
			});
			workers[ti].setUncaughtExceptionHandler((t, e)->error.compareAndSet(null, e));
			workers[ti].start();
		}

		for(Thread w : workers){
			try{w.join();}catch(InterruptedException e){Thread.currentThread().interrupt();}
		}
		if(error.get()!=null){throw new RuntimeException("SpeedTest2 worker failed", error.get());}

		final long t1=System.nanoTime();
		final double elapsedSec=(t1-t0)/1e9;
		final double totalAdds=(double)totalSim*maxCard;
		final double mAddsPerSec=totalAdds/elapsedSec/1e6;
		final double avgCard=(double)cardSum.get()/totalSim;

		long totalReads=0, totalWrites=0;
		for(CardinalityTracker[] cts : allCts){
			if(cts==null){continue;}
			for(CardinalityTracker ct : cts){
				totalReads+=ct.registerReads();
				totalWrites+=ct.registerWrites();
			}
		}

		System.out.printf("%s\t%d\t%.1f\t%.0f\t%d\t%d%n", label, buckets, mAddsPerSec, avgCard, maxCard, totalSim);
		System.err.printf("  %s: %d buckets, %.1f M adds/s (%.1f s, avg card=%.0f, %d simultaneous)%n",
			label, buckets, mAddsPerSec, elapsedSec, avgCard, totalSim);
		if(totalReads>0||totalWrites>0){
			System.err.printf("    reads=%.6f%% writes=%.6f%% (of %.0f total adds)%n",
				100.0*totalReads/totalAdds, 100.0*totalWrites/totalAdds, totalAdds);
		}
	}

}
