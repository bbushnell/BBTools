package ddl;

import java.math.BigDecimal;
import java.util.Arrays;
import java.util.Locale;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;
import cardinality.CardinalityTracker;
import cardinality.DynamicDemiLog;
import rand.FastRandomXoshiro;
import shared.Tools;

/**
 * Benchmark driver for DDL paper experiments. Generates random data internally,
 * builds sketches, and measures collision rates, similarity accuracy, and speed.
 * No file I/O — everything is synthetic.
 *
 * Modes:
 *   collision — N random sketches, all-pairs comparison, report false match rates
 *   ani      — generate pairs at known mutation rates, compare estimated vs true ANI
 *   speed    — time sketch construction over many reps
 *   scaling  — one reference sketch vs sketches of varying sizes
 *   cdf      — average CDF of sorted register values at multiple cardinalities
 *   cdftest  — build template, estimate cardinality via CDF shift, compare to Hybrid
 *
 * Usage: DDLBenchmark mode=collision type=ddl n=50 size=5000000 buckets=2048 k=31
 *        DDLBenchmark mode=ani type=ddl size=5000000 buckets=2048 k=31
 *        DDLBenchmark mode=speed type=ddl size=5000000 buckets=2048 k=31 reps=20
 *        DDLBenchmark mode=scaling type=ddl refsize=5000000 buckets=2048 k=31
 *        DDLBenchmark mode=cdf type=ddl n=10000 buckets=2048 sizes=100000,500000,1000000,2000000,5000000,10000000
 *
 * @author Noire
 * @date May 12, 2026
 */
public class DDLBenchmark {

	public static void main(String[] args){
		String mode="collision";
		String type="ddl";
		int n=50, size=5000000, buckets=2048, k=31, reps=20, refsize=5000000;
		long seed=12345L;
		Double minrate=null, maxrate=null, ratestep=null;
		int trials=20, refn=10000;
		String sizesStr=null;
		String in1=null, in2=null;
		int threads=1;

		for(String arg : args){
			String[] ab=arg.split("=", 2);
			String a=ab[0].toLowerCase(Locale.ROOT), b=ab.length>1 ? ab[1] : "";
			if(a.equals("mode")){mode=b.toLowerCase(Locale.ROOT);}
			else if(a.equals("type") || a.equals("loglogtype")){type=b;}
			else if(a.equals("n")){n=Integer.parseInt(b);}
			else if(a.equals("size")){size=Integer.parseInt(b);}
			else if(a.equals("sizes")){sizesStr=b;}
			else if(a.equals("refsize")){refsize=Integer.parseInt(b);}
			else if(a.equals("buckets")){buckets=Integer.parseInt(b);}
			else if(a.equals("k")){k=Integer.parseInt(b);}
			else if(a.equals("reps")){reps=Integer.parseInt(b);}
			else if(a.equals("seed")){seed=Long.parseLong(b);}
			else if(a.equals("minrate")){minrate=Double.parseDouble(b);}
			else if(a.equals("maxrate")){maxrate=Double.parseDouble(b);}
			else if(a.equals("ratestep")){ratestep=Double.parseDouble(b);}
			else if(a.equals("trials")){trials=Integer.parseInt(b);}
			else if(a.equals("refn")){refn=Integer.parseInt(b);}
			else if(a.equals("exponent") || a.equals("ebits")){DynamicDemiLog.setExponent(Integer.parseInt(b));}
			else if(a.equals("in") || a.equals("in1")){in1=b;}
			else if(a.equals("in2")){in2=b;}
			else if(a.equals("t") || a.equals("threads")){threads=Integer.parseInt(b);}
			else if(in1==null && b.isEmpty()){in1=arg;}
			else if(in2==null && b.isEmpty()){in2=arg;}
		}

		if(mode.equals("pairwise")){pairwiseTest(in1, in2, k, buckets, threads, System.err);}
		else if(mode.equals("collision")){collisionTest(type, n, size, buckets, k, seed);}
		else if(mode.equals("ani")){aniTest(type, size, buckets, k, seed, minrate, maxrate, ratestep, trials);}
		else if(mode.equals("speed")){speedTest(type, size, buckets, k, reps, seed);}
		else if(mode.equals("scaling")){scalingTest(type, refsize, buckets, k, seed, trials, sizesStr);}
		else if(mode.equals("cdf")){
			int[] sizes;
			if(sizesStr!=null){
				String[] parts=sizesStr.split(",");
				sizes=new int[parts.length];
				for(int i=0; i<parts.length; i++){sizes[i]=Integer.parseInt(parts[i].trim());}
			}else{
				sizes=new int[]{100000, 200000, 500000, 1000000, 2000000, 5000000, 10000000};
			}
			cdfTest(type, n, sizes, buckets, k, seed);
		}
		else if(mode.equals("cdftest")){
			int[] sizes;
			if(sizesStr!=null){
				String[] parts=sizesStr.split(",");
				sizes=new int[parts.length];
				for(int i=0; i<parts.length; i++){sizes[i]=Integer.parseInt(parts[i].trim());}
			}else{
				sizes=new int[]{10000, 50000, 100000, 500000, 1000000, 2000000, 5000000, 10000000, 50000000};
			}
			cdfEstimateTest(type, n, sizes, buckets, k, seed, refsize, refn);
		}
		else{throw new IllegalArgumentException("Unknown mode: "+mode);}
	}

	/** Builds a sketch from random 64-bit values (simulating unique k-mers). */
	private static CardinalityTracker buildSketch(String type, int buckets, int k,
			long sketchSeed, int numElements){
		CardinalityTracker ct=CardinalityTracker.makeTracker(type, buckets, k, sketchSeed, 0f);
		final FastRandomXoshiro rng=new FastRandomXoshiro(sketchSeed);
		for(int i=0; i<numElements; i++){
			ct.hashAndStore(rng.nextLong());
		}
		return ct;
	}

	/** Builds a sketch from a base sketch's elements plus mutations. */
	private static CardinalityTracker buildMutatedSketch(String type, int buckets, int k,
			long baseSeed, int numElements, double mutRate, long mutSeed){
		CardinalityTracker ct=CardinalityTracker.makeTracker(type, buckets, k, baseSeed, 0f);
		final FastRandomXoshiro baseRng=new FastRandomXoshiro(baseSeed);
		final FastRandomXoshiro mutRng=new FastRandomXoshiro(mutSeed);
		for(int i=0; i<numElements; i++){
			final long baseVal=baseRng.nextLong();
			if(mutRng.nextFloat()<mutRate){
				ct.hashAndStore(mutRng.nextLong());
			}else{
				ct.hashAndStore(baseVal);
			}
		}
		return ct;
	}

	private static int[] compareBuckets(int[] a, int[] b){
		int lower=0, equal=0, higher=0, bothEmpty=0;
		for(int i=0; i<a.length; i++){
			if(a[i]==0 && b[i]==0){bothEmpty++; continue;}
			if(a[i]<b[i]){lower++;}
			else if(a[i]>b[i]){higher++;}
			else{equal++;}
		}
		return new int[]{lower, equal, higher, bothEmpty};
	}

	private static float wkid(int lower, int equal, int higher){
		int div=Math.min(equal+lower, equal+higher);
		if(div<6){div=6;}
		if(equal<=0){return 0;}
		return Math.min(1f, (float)equal/div);
	}

	private static float ani(int lower, int equal, int higher, int k){
		float w=wkid(lower, equal, higher);
		return w>0 ? (float)Math.exp(Math.log(w)/k) : 0;
	}

	/** Restore a DDL stored value to approximate hash magnitude. */
	private static long restore(int stored){
		final int eBits=DynamicDemiLog.exponentBits();
		final int mBits=16-eBits;
		final int mMask=(1<<mBits)-1;
		final int nlz=stored>>>mBits;
		final int lowbits=(~stored)&mMask;
		final long mantissa=(1L<<mBits)|lowbits;
		final int shift=(63-mBits)-nlz;
		if(shift<0 || shift>63){return 0;}
		return mantissa<<shift;
	}

	/** Mode: collision — N random unrelated sketches, all-pairs, report false match stats. */
	private static void collisionTest(String type, int n, int size, int buckets, int k, long seed){
		if(n<0 || size<0 || buckets<1 || k<1){
			throw new IllegalArgumentException("Expected nonnegative n and size, and positive buckets and k");
		}
		System.err.println("Collision test: type="+type+" n="+n+" size="+size+
			" buckets="+buckets+" k="+k);

		CardinalityTracker[] sketches=new CardinalityTracker[n];
		int[][] bucketVals=new int[n][];
		for(int i=0; i<n; i++){
			sketches[i]=buildSketch(type, buckets, k, seed+i*99991L, size);
			bucketVals[i]=sketches[i].bucketValues();
			if(bucketVals[i]==null){
				System.err.println("Type '"+type+"' does not support bucketValues().");
				return;
			}
		}
		System.err.println("Built "+n+" sketches.");
		if(n>0){System.err.println("Registers per sketch: "+bucketVals[0].length);}

		long totalPairs=0, totalEqual=0;
		int maxEqual=0;
		double sumWkid=0, sumAni=0;

		System.out.println("IdxA\tIdxB\tEqual\tLower\tHigher\tBothEmpty\tWKID\tANI");
		for(int a=0; a<n; a++){
			for(int b=a+1; b<n; b++){
				int[] cmp=compareBuckets(bucketVals[a], bucketVals[b]);
				int lower=cmp[0], equal=cmp[1], higher=cmp[2], bothEmpty=cmp[3];
				float w=wkid(lower, equal, higher);
				float an=ani(lower, equal, higher, k);
				totalPairs++;
				totalEqual+=equal;
				if(equal>maxEqual){maxEqual=equal;}
				sumWkid+=w;
				sumAni+=an;
				if(equal>0){
					System.out.println(a+"\t"+b+"\t"+equal+"\t"+lower+"\t"+higher+"\t"+
						bothEmpty+"\t"+String.format("%.6f",w)+"\t"+String.format("%.6f",an));
				}
			}
		}

		System.err.println("Pairs: "+totalPairs);
		System.err.println("Total false matches: "+totalEqual);
		if(totalPairs==0){
			System.err.println("No pairs; match averages, maximum and rate are unavailable.");
			return;
		}
		System.err.println("Avg false matches/pair: "+String.format("%.4f",(double)totalEqual/totalPairs));
		System.err.println("Max false matches in any pair: "+maxEqual);
		System.err.println("Avg collision rate/bucket: "+String.format("%.6f",
			totalEqual/((double)totalPairs*bucketVals[0].length)));
		System.err.println("Avg WKID: "+String.format("%.6f",sumWkid/totalPairs));
		System.err.println("Avg ANI: "+String.format("%.6f",sumAni/totalPairs));
	}

	/** Mode: ani — generate pairs at known mutation rates, measure accuracy. */
	private static void aniTest(String type, int size, int buckets, int k, long seed,
			Double minrate, Double maxrate, Double ratestep, int trials){
		if(size<0 || trials<0 || buckets<1 || k<1){
			throw new IllegalArgumentException("Expected nonnegative size and trials, and positive buckets and k");
		}
		final double[] rates;
		if(minrate!=null || maxrate!=null || ratestep!=null){
			if(minrate==null || maxrate==null || ratestep==null
					|| !Double.isFinite(minrate) || !Double.isFinite(maxrate) || !Double.isFinite(ratestep)
					|| minrate<0 || maxrate>1 || maxrate<minrate || ratestep<=0){
				throw new IllegalArgumentException("Expected 0 <= minrate <= maxrate <= 1 and a positive finite ratestep");
			}
			final BigDecimal steps=BigDecimal.valueOf(maxrate).subtract(BigDecimal.valueOf(minrate))
				.divideToIntegralValue(BigDecimal.valueOf(ratestep));
			if(steps.compareTo(BigDecimal.valueOf(Integer.MAX_VALUE))>=0){
				throw new IllegalArgumentException("Too many ANI rates");
			}
			final int nRates=steps.intValueExact()+1;
			rates=new double[nRates];
			for(int i=0; i<nRates; i++){
				rates[i]=Math.min(maxrate, minrate+i*ratestep);
			}
		}else{
			rates=new double[]{0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.07,
				0.10, 0.15, 0.20, 0.30, 0.50};
		}
		int trialsPerRate=trials;

		System.err.println("ANI accuracy test: type="+type+" size="+size+
			" buckets="+buckets+" k="+k+" trials="+trialsPerRate+
			" rates="+rates.length+" ("+String.format("%.4f",rates[0])+
			" to "+String.format("%.4f",rates[rates.length-1])+")");

		System.out.println("MutRate\tTrueANI\tTrial\tEqual\tLower\tHigher\tEstWKID\tEstANI\tANIerr");
		for(double rate : rates){
			double trueANI=1.0-rate;
			for(int trial=0; trial<trialsPerRate; trial++){
				long baseSeed=seed+trial*777L;
				CardinalityTracker base=buildSketch(type, buckets, k, baseSeed, size);
				CardinalityTracker mutant=buildMutatedSketch(type, buckets, k,
					baseSeed, size, rate, seed+trial*333L+1000000L);

				int[] bv1=base.bucketValues();
				int[] bv2=mutant.bucketValues();
				if(bv1==null || bv2==null){
					System.err.println("Type '"+type+"' does not support bucketValues().");
					return;
				}
				int[] cmp=compareBuckets(bv1, bv2);
				float w=wkid(cmp[0], cmp[1], cmp[2]);
				float an=ani(cmp[0], cmp[1], cmp[2], k);
				double err=an-trueANI;
				System.out.println(String.format("%.3f\t%.3f\t%d\t%d\t%d\t%d\t%.6f\t%.6f\t%+.6f",
					rate, trueANI, trial, cmp[1], cmp[0], cmp[2], w, an, err));
			}
		}
	}

	/** Mode: speed — time sketch construction. */
	private static void speedTest(String type, int size, int buckets, int k, int reps, long seed){
		if(size<0 || reps<0 || buckets<1 || k<1){
			throw new IllegalArgumentException("Expected nonnegative size and reps, and positive buckets and k");
		}
		System.err.println("Speed test: type="+type+" size="+size+
			" buckets="+buckets+" k="+k+" reps="+reps);
		final String header="Type\tSize\tBuckets\tReps\tTotalSec\tPerRepSec\tAddsPerSec";
		if(reps==0){
			System.out.println(header);
			System.err.println("No timed repetitions; speed summary is unavailable.");
			return;
		}

		// Warmup
		final int registerCount=buildSketch(type, buckets, k, seed, size).buckets;
		for(int i=1; i<3; i++){buildSketch(type, buckets, k, seed+i, size);}

		long t0=System.nanoTime();
		for(int i=0; i<reps; i++){
			buildSketch(type, buckets, k, seed+i*13L, size);
		}
		long elapsed=System.nanoTime()-t0;
		double seconds=elapsed*1e-9;
		double perRep=seconds/reps;
		String addsPerSec=(elapsed==0 ? "N/A" : String.format("%.0f", size/perRep));

		System.out.println(header);
		System.out.println(String.format("%s\t%d\t%d\t%d\t%.3f\t%.6f\t%s",
			type, size, registerCount, reps, seconds, perRep, addsPerSec));
	}

	/** Mode: scaling — ref sketch vs sketches of varying sizes, multi-trial averaged. */
	private static void scalingTest(String type, int refsize, int buckets, int k, long seed, int samples,
			String sizesStr){
		if(refsize<0 || samples<0 || buckets<1 || k<1){
			throw new IllegalArgumentException("Expected nonnegative refsize and trials, and positive buckets and k");
		}
		final int[] sizes;
		if(sizesStr==null){
			sizes=new int[]{2000, 4000, 8000, 16000, 32000, 64000, 128000, 256000,
				512000, 1000000, 2000000, 4000000, 8000000, 16000000, 32000000, 64000000};
		}else{
			String[] parts=sizesStr.split(",", -1);
			sizes=new int[parts.length];
			for(int i=0; i<parts.length; i++){
				sizes[i]=Integer.parseInt(parts[i].trim());
				if(sizes[i]<0){throw new IllegalArgumentException("Scaling sizes must be nonnegative");}
			}
		}

		System.err.println("Scaling test: type="+type+" refsize="+refsize+
			" buckets="+buckets+" k="+k+" samples="+samples);
		System.err.println("Scaling sample sizes: "+Arrays.toString(sizes));
		final String header="Size\tMode\tEqual\tLower\tHigher\tBothEmpty\tWKID\tANI\tGeoWKID";
		if(samples==0){
			System.out.println(header);
			System.err.println("No scaling samples; averages are unavailable.");
			return;
		}
		System.err.println("The subset series extends the reference stream at sizes above refsize.");
		System.err.println("GeoWKID summarizes only trials with positive WKID.");

		final int S=sizes.length;
		final double[][] rndStats=new double[S][7];
		final double[][] subStats=new double[S][7];
		final int[] rndGeoCount=new int[S];
		final int[] subGeoCount=new int[S];

		for(int t=0; t<samples; t++){
			final long trialSeed=seed+t*982451653L;
			final CardinalityTracker ref=buildSketch(type, buckets, k, trialSeed, refsize);
			final int[] refVals=ref.bucketValues();
			if(refVals==null){
				System.err.println("Type '"+type+"' does not support bucketValues().");
				return;
			}

			for(int si=0; si<S; si++){
				final int size=sizes[si];

				{// Random (unrelated)
					final CardinalityTracker rnd=buildSketch(type, buckets, k, trialSeed+size*7L+99999L, size);
					final int[] cmp=compareBuckets(refVals, rnd.bucketValues());
					final float w=wkid(cmp[0], cmp[1], cmp[2]);
					final float an=ani(cmp[0], cmp[1], cmp[2], k);
					rndStats[si][0]+=cmp[1]; rndStats[si][1]+=cmp[0];
					rndStats[si][2]+=cmp[2]; rndStats[si][3]+=cmp[3];
					rndStats[si][4]+=w; rndStats[si][5]+=an;
					if(w>0){rndStats[si][6]+=Math.log(w); rndGeoCount[si]++;}
				}

				{// Subset (shared elements — same seed as ref, fewer elements)
					final CardinalityTracker sub=buildSketch(type, buckets, k, trialSeed, size);
					final int[] cmp=compareBuckets(refVals, sub.bucketValues());
					final float w=wkid(cmp[0], cmp[1], cmp[2]);
					final float an=ani(cmp[0], cmp[1], cmp[2], k);
					subStats[si][0]+=cmp[1]; subStats[si][1]+=cmp[0];
					subStats[si][2]+=cmp[2]; subStats[si][3]+=cmp[3];
					subStats[si][4]+=w; subStats[si][5]+=an;
					if(w>0){subStats[si][6]+=Math.log(w); subGeoCount[si]++;}
				}
			}
			if((t+1)%10==0){System.err.println("  trial "+(t+1)+"/"+samples);}
		}

		final double n=samples;
		System.out.println(header);
		for(int si=0; si<S; si++){
			final double rndGeo=rndGeoCount[si]>0 ? Math.exp(rndStats[si][6]/rndGeoCount[si]) : 0;
			System.out.println(String.format("%d\trandom\t%.1f\t%.1f\t%.1f\t%.1f\t%.6f\t%.6f\t%.6f",
				sizes[si], rndStats[si][0]/n, rndStats[si][1]/n, rndStats[si][2]/n, rndStats[si][3]/n,
				rndStats[si][4]/n, rndStats[si][5]/n, rndGeo));
			final double subGeo=subGeoCount[si]>0 ? Math.exp(subStats[si][6]/subGeoCount[si]) : 0;
			System.out.println(String.format("%d\tsubset\t%.1f\t%.1f\t%.1f\t%.1f\t%.6f\t%.6f\t%.6f",
				sizes[si], subStats[si][0]/n, subStats[si][1]/n, subStats[si][2]/n, subStats[si][3]/n,
				subStats[si][4]/n, subStats[si][5]/n, subGeo));
		}
	}

	/**
	 * Mode: cdf — build many DDLs at each cardinality, average the CDF of sorted
	 * register values. Outputs three representations: raw stored value, fractional
	 * NLZ (stored/2^m), and restored hash magnitude. Parallelized via streams.
	 */
	private static void cdfTest(String type, int n, int[] sizes, int buckets, int k, long seed){
		validateCdfInputs(n, sizes, buckets, k);
		final int eBits=DynamicDemiLog.exponentBits();
		final int mBits=16-eBits;
		final int mScale=1<<mBits;

		System.err.println("CDF test: type="+type+" n="+n+" buckets="+buckets+
			" k="+k+" exponent="+eBits+" mantissa="+mBits+
			" cardinalities="+sizes.length);

		System.out.println("Cardinality\tRank\tAvgScore\tStdScore\tAvgFractNLZ\tAvgLogRestored");
		if(n==0){
			System.err.println("No CDF sketches; rank summaries are unavailable.");
			return;
		}

		for(int size : sizes){
			System.err.println("  Building "+n+" sketches at cardinality="+size+"...");
			final long t0=System.nanoTime();

			final AtomicInteger progress=new AtomicInteger(0);

			final int[][] allSorted=IntStream.range(0, n).parallel()
				.mapToObj(i -> {
					CardinalityTracker ct=buildSketch(type, buckets, k,
						seed+i*99991L+size*7919L, size);
					int[] vals=ct.bucketValues();
					if(vals==null){throw new IllegalArgumentException("Type '"+type+"' does not support bucketValues().");}
					Arrays.sort(vals);
					int done=progress.incrementAndGet();
					if(done%2000==0){System.err.println("    "+done+"/"+n);}
					return vals;
				})
				.toArray(int[][]::new);

			final int width=allSorted[0].length;
			int offset=width;
			for(int[] vals : allSorted){
				int first=0;
				while(first<offset && vals[first]==0){first++;}
				offset=first;
			}
			final int filled=width-offset;
			final double[] sumScore=new double[filled];
			final double[] sumSqScore=new double[filled];
			final double[] sumFractNLZ=new double[filled];
			final double[] sumLogRestored=new double[filled];
			final int[] logSamples=new int[filled];

			for(int i=0; i<n; i++){
				int[] vals=allSorted[i];
				for(int r=0; r<filled; r++){
					int v=vals[offset+r];
					sumScore[r]+=v;
					sumSqScore[r]+=(double)v*v;
					sumFractNLZ[r]+=(double)v/mScale;
					long restored=(v==0 ? 0 : restore(v));
					if(restored!=0){
						// The restored magnitude uses all 64 bits, including Java's sign bit.
						final double magnitude=(restored<0 ? (restored&Long.MAX_VALUE)+0x1.0p63 : restored);
						sumLogRestored[r]+=Math.log(magnitude);
						logSamples[r]++;
					}
				}
			}

			double elapsed=(System.nanoTime()-t0)*1e-9;
			System.err.println("  Done in "+String.format("%.1f",elapsed)+"s, ranks with samples="+filled+"/"+width);

			for(int r=0; r<filled; r++){
				double avg=sumScore[r]/n;
				double variance=sumSqScore[r]/n-avg*avg;
				double std=Math.sqrt(Math.max(0,variance));
				double avgFNLZ=sumFractNLZ[r]/n;
				String avgLogR=(logSamples[r]==0 ? "N/A" : String.format("%.4f",sumLogRestored[r]/logSamples[r]));
				System.out.println(size+"\t"+r+"\t"+
					String.format("%.3f",avg)+"\t"+
					String.format("%.3f",std)+"\t"+
					String.format("%.5f",avgFNLZ)+"\t"+
					avgLogR);
			}
		}
	}

	/** Mode: pairwise — compare two genome files and print detailed statistics. */
	public static void pairwiseTest(String file1, String file2, int k, int buckets,
			int threads, java.io.PrintStream outstream){
		if(file1==null || file1.isEmpty() || file2==null || file2.isEmpty()){
			throw new IllegalArgumentException("Pairwise mode requires two input paths");
		}
		if(k<1 || buckets<1){throw new IllegalArgumentException("Expected positive k and buckets");}
		shared.Timer t=new shared.Timer();

		DynamicDemiLog ddlA=(DynamicDemiLog)MultithreadedSketchLoader.loadTrackerFromSequence(
			file1, "DDL", buckets, k, 12345L, 0f, false, Math.max(1, threads));
		DynamicDemiLog ddlB=(DynamicDemiLog)MultithreadedSketchLoader.loadTrackerFromSequence(
			file2, "DDL", buckets, k, 12345L, 0f, false, Math.max(1, threads));

		long cardA=ddlA.cardinality(), cardB=ddlB.cardinality();
		int[] cmp=ddlA.compareToDetailed(ddlB);
		int lower=cmp[0], equal=cmp[1], higher=cmp[2], bothEmpty=cmp[3];

		float w=DynamicDemiLog.wkid(lower, equal, higher);
		float cAB=DynamicDemiLog.containmentAB(lower, equal, higher);
		float cBA=DynamicDemiLog.containmentBA(lower, equal, higher);
		float an=DynamicDemiLog.ani(lower, equal, higher, k);
		float compAB=DynamicDemiLog.completeness(lower, equal, higher);
		float compBA=DynamicDemiLog.completenessBA(lower, equal, higher);

		final int mbits=16-DynamicDemiLog.exponentBits();
		int ll6lower=0, ll6equal=0, ll6higher=0;
		char[] arrA=ddlA.maxArray(), arrB=ddlB.maxArray();
		for(int i=0; i<arrA.length; i++){
			int ea=arrA[i]>>mbits, eb=arrB[i]>>mbits;
			if(ea==0 && eb==0){}
			else if(ea<eb){ll6lower++;}
			else if(ea==eb){ll6equal++;}
			else{ll6higher++;}
		}
		float ll6wkid=DynamicDemiLog.wkid(ll6lower, ll6equal, ll6higher);
		float ll6ani=DynamicDemiLog.ani(ll6lower, ll6equal, ll6higher, k);

		t.stop();

		System.out.println("File1:\t"+file1);
		System.out.println("File2:\t"+file2);
		System.out.println("Cardinality1:\t"+cardA);
		System.out.println("Cardinality2:\t"+cardB);
		System.out.println("K:\t"+k);
		System.out.println("Buckets:\t"+arrA.length);
		System.out.println("Lower:\t"+lower);
		System.out.println("Equal:\t"+equal);
		System.out.println("Higher:\t"+higher);
		System.out.println("BothEmpty:\t"+bothEmpty);
		System.out.println("WKID:\t"+String.format("%.6f", w));
		System.out.println("WKID(1in2):\t"+String.format("%.6f", cAB));
		System.out.println("WKID(2in1):\t"+String.format("%.6f", cBA));
		System.out.println("ANI:\t"+String.format("%.6f", an));
		System.out.println("Completeness(1->2):\t"+String.format("%.6f", compAB));
		System.out.println("Completeness(2->1):\t"+String.format("%.6f", compBA));
		System.out.println("LL6_Equal:\t"+ll6equal);
		System.out.println("LL6_WKID:\t"+String.format("%.6f", ll6wkid));
		System.out.println("LL6_ANI:\t"+String.format("%.6f", ll6ani));
		System.out.println("Time:\t"+t);

		outstream.println(String.format("ANI: %.2f%%  WKID: %.4f  Comp(1->2): %.4f  Comp(2->1): %.4f  (%d/%d buckets match)",
			an*100, w, compAB, compBA, equal, lower+equal+higher));
	}

	/** MeanM cardinality estimate from raw bucket values (CF-free). */
	private static double estimateMeanM(int[] vals){
		int filled=0;
		double sumRestored=0;
		for(int v : vals){
			if(v>0){
				filled++;
				long r=restore(v);
				if(r>0){sumRestored+=(double)r;}
			}
		}
		if(filled==0){return 0;}
		final int B=vals.length;
		double meanD=sumRestored/filled;
		final double twoTo64=(double)(1L<<62)*4.0;
		double raw=twoTo64/meanD;
		return raw*filled*(filled+B)/(2.0*B);
	}

	/**
	 * Mode: cdftest — build CDF templates in multiple representations, test 12
	 * estimator variants (3 representations × 4 weightings) vs MeanM.
	 *
	 * Representations: fractNLZ (log), restored (linear), invRestored (harmonic)
	 * Weightings: uniform, invVar, hann, trimmed10
	 */
	private static void cdfEstimateTest(String type, int n, int[] testSizes,
			int buckets, int k, long seed, int refSize, int refN){
		validateCdfInputs(n, testSizes, buckets, k);
		if(refSize<0 || refN<0){throw new IllegalArgumentException("Expected nonnegative refsize and refn");}
		// Estimator names
		final String[] names={"Fnlz_IV","MLE_U","MLE_IV","MLE_Hn","MLE_Tr","MeanM"};
		final int NE=names.length;
		final StringBuilder header=new StringBuilder("TrueCard");
		for(String name : names){header.append('\t').append(name);}
		final int mBits=16-DynamicDemiLog.exponentBits();
		final double mScale=1<<mBits;
		final double twoTo64=(double)(1L<<62)*4.0;
		final int trimPct=10;

		System.err.println("CDF estimate test: template="+refN+"x"+refSize+
			" test="+n+" per cardinality, buckets="+buckets+
			" exponent="+DynamicDemiLog.exponentBits());
		if(n==0 || refN<2 || refSize==0){
			System.out.println(header);
			System.err.println("CDF error summaries require test samples and at least two nonempty template sketches.");
			return;
		}

		// Phase 1: build templates in three representations
		System.err.println("Phase 1: building templates from "+refN+" DDLs at card="+refSize+"...");
		final long t0=System.nanoTime();

		final double[] tmplFnlz, tmplFnlzVar, tmplRest, tmplRestVar, tmplInvR, tmplInvRVar;
		final int registerCount, tmplFilled;
		{
			final int[][] allSorted=IntStream.range(0, refN).parallel()
				.mapToObj(i -> {
					CardinalityTracker ct=buildSketch(type, buckets, k,
						seed+i*99991L+refSize*31337L, refSize);
					int[] vals=ct.bucketValues();
					Arrays.sort(vals);
					return vals;
				})
				.toArray(int[][]::new);

			registerCount=allSorted[0].length;
			for(int[] values : allSorted){checkRegisterCount(values, registerCount);}
			int offset=0;
			while(offset<registerCount && allSorted[0][offset]==0){offset++;}
			tmplFilled=registerCount-offset;
			if(tmplFilled==0){
				System.out.println(header);
				System.err.println("No occupied template ranks; CDF error summaries are unavailable.");
				return;
			}
			tmplFnlz=new double[registerCount];
			tmplFnlzVar=new double[registerCount];
			tmplRest=new double[registerCount];
			tmplRestVar=new double[registerCount];
			tmplInvR=new double[registerCount];
			tmplInvRVar=new double[registerCount];

			for(int r=0; r<tmplFilled; r++){
				double sf=0, sr=0, si=0;
				for(int i=0; i<refN; i++){
					int v=allSorted[i][offset+r];
					sf+=v/mScale;
					double rest=(double)restore(v);
					sr+=rest;
					si+=(rest>0 ? 1.0/rest : 0);
				}
				tmplFnlz[r]=sf/refN;
				tmplRest[r]=sr/refN;
				tmplInvR[r]=si/refN;
			}
			for(int r=0; r<tmplFilled; r++){
				double sf=0, sr=0, si=0;
				for(int i=0; i<refN; i++){
					int v=allSorted[i][offset+r];
					double df=v/mScale-tmplFnlz[r]; sf+=df*df;
					double rest=(double)restore(v);
					double dr=rest-tmplRest[r]; sr+=dr*dr;
					double inv=(rest>0 ? 1.0/rest : 0);
					double di=inv-tmplInvR[r]; si+=di*di;
				}
				tmplFnlzVar[r]=Math.max(sf/(refN-1), 1e-30);
				tmplRestVar[r]=Math.max(sr/(refN-1), 1e-30);
				tmplInvRVar[r]=Math.max(si/(refN-1), 1e-30);
			}
		}

		final int trimLo=(int)((long)registerCount*trimPct/100), trimHi=registerCount-trimLo;
		if(registerCount!=buckets){System.err.println("  Registers per sketch: "+registerCount);}
		// Hann weights
		final double[] hannW=new double[tmplFilled];
		for(int r=0; r<tmplFilled; r++){
			hannW[r]=0.5-0.5*Math.cos(2.0*Math.PI*r/tmplFilled);
		}

		double tmplElapsed=(System.nanoTime()-t0)*1e-9;
		System.err.println("  Template built in "+String.format("%.1f",tmplElapsed)+
			"s, filled="+tmplFilled);

		// Build template for d' = M - restored (for MLE weighting)
		final double M=(double)(1L<<62)*4.0; // 2^64 (restore() range is ~[0, 2^64))
		final double[] tmplLogDp=new double[tmplFilled]; // avg log(d'/M)
		final double[] tmplLogDpVar=new double[tmplFilled]; // var of log(d'/M)
		{
			final int[][] allSorted2=IntStream.range(0, refN).parallel()
				.mapToObj(i -> {
					CardinalityTracker ct=buildSketch(type, buckets, k,
						seed+i*99991L+refSize*31337L, refSize);
					int[] vals=ct.bucketValues();
					checkRegisterCount(vals, registerCount);
					Arrays.sort(vals);
					return vals;
				})
				.toArray(int[][]::new);
			int offset=0;
			while(offset<registerCount && allSorted2[0][offset]==0){offset++;}
			for(int r=0; r<tmplFilled; r++){
				double sum=0;
				for(int i=0; i<refN; i++){
					double rest=(double)restore(allSorted2[i][offset+r]);
					double dp=M-rest;
					if(dp<=0){dp=1;}
					sum+=Math.log(dp/M);
				}
				tmplLogDp[r]=sum/refN;
			}
			for(int r=0; r<tmplFilled; r++){
				double sumSq=0;
				for(int i=0; i<refN; i++){
					double rest=(double)restore(allSorted2[i][offset+r]);
					double dp=M-rest;
					if(dp<=0){dp=1;}
					double d=Math.log(dp/M)-tmplLogDp[r];
					sumSq+=d*d;
				}
				tmplLogDpVar[r]=Math.max(sumSq/(refN-1), 1e-30);
			}
		}
		System.err.println("  d' template built.");

		// Phase 2: test
		System.out.println(header);
		System.err.println("CDF estimate table reports mean absolute percentage error.");

		for(int testSize : testSizes){
			System.err.println("  Testing card="+testSize+" ("+n+" trials)...");
			if(testSize==0){
				StringBuilder row=new StringBuilder("0");
				for(int e=0; e<NE; e++){row.append("\tN/A");}
				System.out.println(row);
				System.err.println("  Relative error is unavailable at zero reference cardinality.");
				continue;
			}
			final long t1=System.nanoTime();
			final int ts=testSize;

			final double[][] results=IntStream.range(0, n).parallel()
				.mapToObj(i -> {
					CardinalityTracker ct=buildSketch(type, buckets, k,
						seed+i*77777L+ts*13L+999999L, ts);
					int[] rawVals=ct.bucketValues();
					checkRegisterCount(rawVals, registerCount);
					int[] vals=rawVals.clone();
					Arrays.sort(vals);

					int offset=0;
					while(offset<registerCount && vals[offset]==0){offset++;}
					int filled=registerCount-offset;
					int usable=Math.min(filled, tmplFilled);

					// FnlzIV: shift in fractNLZ, inverse variance weighted
					double sumFW=0, sumFWD=0;
					// MLE variants: n = -sumW / sumWL where L = log(d'/M)
					double[] sumMW=new double[4]; // uniform, invVar, hann, trimmed
					double[] sumMWL=new double[4];

					for(int r=0; r<usable; r++){
						int v=vals[offset+r];

						// FnlzIV
						double fnlz=v/mScale;
						double diff=fnlz-tmplFnlz[r];
						double wf=1.0/tmplFnlzVar[r];
						sumFW+=wf; sumFWD+=wf*diff;

						// MLE: log(d'/M) where d' = M - restored
						double rest=(double)restore(v);
						double dp=M-rest;
						if(dp<=0){dp=1;}
						double logDpM=Math.log(dp/M);

						boolean inTrim=(r>=trimLo && r<Math.min(trimHi, usable));

						// uniform
						sumMW[0]+=1; sumMWL[0]+=logDpM;
						// invVar (from template)
						double wiv=1.0/tmplLogDpVar[r];
						sumMW[1]+=wiv; sumMWL[1]+=wiv*logDpM;
						// hann
						double wh=hannW[r];
						sumMW[2]+=wh; sumMWL[2]+=wh*logDpM;
						// trimmed
						if(inTrim){sumMW[3]+=1; sumMWL[3]+=logDpM;}
					}

					double[] ests=new double[NE];
					// FnlzIV
					double shiftF=(sumFW>0) ? sumFWD/sumFW : 0;
					ests[0]=refSize*Math.pow(2, shiftF);
					// MLE variants: N = (-sumW / sumWL) * B
					for(int wt=0; wt<4; wt++){
						double nEst=(sumMWL[wt]!=0) ? -sumMW[wt]/sumMWL[wt] : 0;
						ests[1+wt]=nEst*registerCount;
					}
					// MeanM
					ests[5]=estimateMeanM(rawVals);
					return ests;
				})
				.toArray(double[][]::new);

			double testElapsed=(System.nanoTime()-t1)*1e-9;

			double[] sumAbs=new double[NE];
			double[] sumErr=new double[NE];
			double[] maxAbs=new double[NE];

			for(int i=0; i<n; i++){
				for(int e=0; e<NE; e++){
					double err=(results[i][e]-testSize)/(double)testSize;
					sumErr[e]+=err;
					sumAbs[e]+=Math.abs(err);
					maxAbs[e]=Math.max(maxAbs[e], Math.abs(err));
				}
			}

			StringBuilder sb=new StringBuilder();
			sb.append(String.format("  card=%-10d %5.1fs  MeanAbsErr:", testSize, testElapsed));
			StringBuilder row=new StringBuilder().append(testSize);
			for(int e=0; e<NE; e++){
				double percent=100*sumAbs[e]/n;
				String cell=Double.isFinite(percent) ? String.format("%.3f", percent) : "N/A";
				sb.append(' ').append(names[e]).append('=').append(cell);
				if(Double.isFinite(percent)){sb.append('%');}
				row.append('\t').append(cell);
			}
			System.out.println(row);
			System.err.println(sb);
		}
	}

	private static void checkRegisterCount(int[] values, int expected){
		if(values.length!=expected){
			throw new IllegalStateException("CDF register count "+values.length+" does not match "+expected);
		}
	}

	private static void validateCdfInputs(int n, int[] sizes, int buckets, int k){
		if(n<0 || buckets<1 || k<1){
			throw new IllegalArgumentException("Expected nonnegative n and positive buckets and k");
		}
		for(int size : sizes){
			if(size<0){throw new IllegalArgumentException("CDF sizes must be nonnegative");}
		}
	}
}
