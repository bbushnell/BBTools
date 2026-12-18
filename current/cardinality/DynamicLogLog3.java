package cardinality;

import parse.Parser;
import shared.Tools;
import structures.LongList;

/**
 * DynamicLogLog3: 3-bit packed variant of DynamicLogLog using relative NLZ storage.
 * <p>
 * Packs 10 buckets into each int, 3 bits per bucket.
 * Encoding: 0 = floor-level; 1-7 = (relNlz + 1), where relNlz = absoluteNlz - globalNLZ - 1.
 * No mantissa — coarser precision per bucket, but allows more buckets for the same memory.
 * Overflow (relNlz >= 7) clamped to stored=7 and absorbed by CF matrix.
 * <p>
 * Memory: 3 bits/bucket × 8192 buckets = 24576 bits = 3072 bytes (~3KB).
 * 10 buckets per int; 2 bits per int wasted (bits 30-31 always zero).
 * Paper description: "3 bits per bucket."
 * <p>
 * Key invariants:
 * - maxArray[i/10] holds bucket i at bit position (i%10)*3, 3 bits wide.
 * - Bucket value 0 = floor-level; value 1-7 = (relNlz+1).
 * - absoluteNlz = stored + globalNLZ, always (no special cases).
 * - globalNLZ = -1 means nothing seen; stored=0 buckets are empty when globalNLZ == -1.
 * - minZeroCount tracks empty + tier-0 (stored=1) buckets; advances globalNLZ floor when 0.
 *
 * @author Brian Bushnell, Chloe
 * @date March 2026
 */
public final class DynamicLogLog3 extends CardinalityTracker {

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Default constructor: 2048 buckets, k=31. */
	DynamicLogLog3(){
		this(2048, 31, -1, 0);
	}

	/** Construct from parsed command-line arguments. */
	DynamicLogLog3(Parser p){
		super(p);
		maxArray=new int[(buckets+9)/10];
		minZeroCount=buckets;
		xOverflow=buckets*Math.log(2.0*buckets)/256.0;
		overflowExpFactor=Math.exp(-xOverflow/buckets);
		storedOverflow=new int[64];
		if(FAST_COUNT){nlzCounts=new int[66];}
	}

	/**
	 * Full constructor.
	 * @param buckets_ Number of buckets (rounded to power of 2)
	 * @param k_ Hash prefix length
	 * @param seed Random seed (-1 for default)
	 * @param minProb_ Minimum probability threshold
	 */
	DynamicLogLog3(int buckets_, int k_, long seed, float minProb_){
		super(buckets_, k_, seed, minProb_);
		maxArray=new int[(buckets+9)/10];
		minZeroCount=buckets;
		xOverflow=buckets*Math.log(2.0*buckets)/256.0;
		overflowExpFactor=Math.exp(-xOverflow/buckets);
		storedOverflow=new int[64];
		if(FAST_COUNT){nlzCounts=new int[66];}
	}

	/** Create an independent copy with a fresh seed. */
	@Override
	public DynamicLogLog3 copy(){return new DynamicLogLog3(buckets, k, -1, minProb);}

	/*--------------------------------------------------------------*/
	/*----------------        Packed Access         ----------------*/
	/*--------------------------------------------------------------*/

	/** Reads the 3-bit stored value for bucket i (0=empty, 1-7=relNlz+1). */
	private int readBucket(final int i){
		return (maxArray[i/10]>>>((i%10)*3))&0x7;
	}

	/** Writes a 3-bit stored value for bucket i. val must be in [0,7]. */
	private void writeBucket(final int i, final int val){
		final int wordIdx=i/10;
		final int shift=(i%10)*3;
		maxArray[wordIdx]=(maxArray[wordIdx]&~(0x7<<shift))|((val&0x7)<<shift);
	}

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/** Return cached or freshly computed cardinality estimate. */
	@Override
	public final long cardinality(){
		if(lastCardinality>=0){return lastCardinality;}
		final CardStats s=summarize();
		double rawHyb=s.hybridDLL();
		if(IGNORE_OVERFLOW && USE_IO_BIAS){rawHyb=ioBiasCorrect(rawHyb, buckets);}
		long card=(long)(rawHyb);
		card=Math.max(card, s.microCardinality());
		card=Math.min(clampToAdded ? added : Long.MAX_VALUE, card);
		lastCardinality=card;
		return card;
	}

	/** Merge another tracker of the same class into this one. */
	@Override
	public final void add(CardinalityTracker log){
		assert(log.getClass()==this.getClass());
		add((DynamicLogLog3)log);
	}

	/**
	 * Merges another DynamicLogLog3 into this one.
	 * <p>
	 * Correct merge sequence:
	 * <ol>
	 *   <li>Re-frame both instances to newGlobalNLZ = max(this.globalNLZ, log.globalNLZ).
	 *       Buckets whose absNlz falls below the new floor correctly become floor-level (stored=0),
	 *       mirroring what countAndDecrement() would do one step at a time.
	 *       Note: Math.max(0,...) is correct here — NOT Math.max(1,...).
	 *       A below-floor bucket is genuinely floor-level in the new frame.</li>
	 *   <li>Take per-bucket max of the re-framed values.</li>
	 *   <li>Scan to recount filledBuckets and minZeroCount, then advance the floor
	 *       (possibly multiple times) if minZeroCount==0, exactly as hashAndStore does.</li>
	 * </ol>
	 * <p>
	 * <b>Multi-threaded accuracy warning:</b> Using clonal per-thread estimator copies
	 * (one DLL3 per thread, merged at the end) nondeterministically reduces accuracy
	 * and this cannot be compensated for.  The cause is architectural: each per-thread
	 * copy sees only a fraction of the data, so its sliding globalNLZ window promotes
	 * less aggressively than a single estimator seeing all data.  This increases net
	 * overflow events across the merged result.  With DLL3's narrow 7-tier range, the
	 * effect is severe: on a 12M-kmer dataset, t=1 gives ~10.8M, t=2 ~10.0M, t=4 ~8.2M,
	 * t=8 ~6.3M — roughly halving with each doubling of threads.
	 * For parallel use on the same stream, prefer a single synchronized instance.
	 */
	public void add(DynamicLogLog3 log){
		added+=log.added;
		lastCardinality=-1;
		microIndex|=log.microIndex;
		if(maxArray!=log.maxArray){
			final int newGlobalNLZ=Math.max(globalNLZ, log.globalNLZ);
			for(int i=0; i<buckets; i++){
				final int sA=readBucket(i);
				final int sB=log.readBucket(i);
				// Convert to new relative frame: newStored = stored + (oldGlobalNLZ - newGlobalNLZ)
				final int nA=(sA==0 ? 0 : Math.max(0, Math.min(sA+(globalNLZ-newGlobalNLZ), 7)));
				final int nB=(sB==0 ? 0 : Math.max(0, Math.min(sB+(log.globalNLZ-newGlobalNLZ), 7)));
				writeBucket(i, Math.max(nA, nB));
			}
			if(newGlobalNLZ>globalNLZ){eeMask=log.eeMask;}
			globalNLZ=newGlobalNLZ;
			filledBuckets=0;
			minZeroCount=0;
			if(FAST_COUNT){java.util.Arrays.fill(nlzCounts, 0);}
			for(int i=0; i<buckets; i++){
				final int s=readBucket(i);
				if(s>0){
					filledBuckets++;
					if(FAST_COUNT){final int absNlz=s+globalNLZ; if(absNlz>=0 && absNlz<64){nlzCounts[absNlz+1]++;}}
				}else if(FAST_COUNT && globalNLZ>=0 && globalNLZ<64){
					nlzCounts[globalNLZ+1]++;
				}
				if(s==0 || (!EARLY_PROMOTE && s==1)){minZeroCount++;}
			}
			while(minZeroCount==0 && globalNLZ<wordlen){
				globalNLZ++;
				eeMask>>>=1;
				minZeroCount=countAndDecrement();
			}
		}
	}

	/**
	 * Hash a value and store it in the appropriate bucket.
	 * Pipeline: hash → NLZ → relNlz = nlz - globalNLZ - 1 → newStored = relNlz+1 clamped to [1,7].
	 * Updates the bucket if newStored exceeds the existing value, then
	 * advances globalNLZ floor if minZeroCount reaches zero.
	 */
	@Override
	public final void hashAndStore(final long number){
		final long rawKey=number^hashXor;
		final long key=Tools.hash64shift(rawKey);

		if(Long.compareUnsigned(key, eeMask)>0){return;}
		branch1++;
		final int nlz=Long.numberOfLeadingZeros(key);
		final int bucket=(int)(key&bucketMask);
		final int relNlz=nlz-globalNLZ-1;

		final long micro=(key>>bucketBits)&0x3FL;
		microIndex|=(1L<<micro);
		if(LAZY_ALLOCATE){// optional micro-index gate for low cardinality
			if(Long.bitCount(microIndex)<MICRO_CUTOFF_BITS){return;}// lazy array allocation
		}

		// Stored = relNlz+1, clamped to [1,7] for overflow
		if(IGNORE_OVERFLOW && relNlz+1>7){return;} // silently ignore overflow
		final int newStored=Math.min(relNlz+1, 7);
		final int oldStored=readBucket(bucket);

		if(newStored<=oldStored){return;}
		lastCardinality=-1;

		writeBucket(bucket, newStored);
		if(oldStored==0){filledBuckets++;}

		if(FAST_COUNT){
			// Remove old slot from nlzCounts
			final int oldAbsNlz=oldStored+globalNLZ;
			if(oldAbsNlz>=0 && oldAbsNlz<64){
				nlzCounts[oldAbsNlz+1]--;
			}else{
				nlzCounts[0]--; // was truly empty (globalNLZ==-1 and stored==0)
			}
			// Add new slot
			final int newAbsNlz=newStored+globalNLZ;
			if(newAbsNlz<64){nlzCounts[newAbsNlz+1]++;}
		}

		// minZeroCount decrements when a bucket leaves the tracked-zero category.
		// EARLY_PROMOTE=false (classic): tracks empty+tier-0; advances when all buckets >= 2.
		// EARLY_PROMOTE=true  (new):     tracks empty only;    advances when all buckets >= 1.
		final int oldRelNlz=(oldStored==0 ? 0 : oldStored-1);
		final boolean shouldDecrement=EARLY_PROMOTE ? oldStored==0 : (relNlz>oldRelNlz && oldRelNlz==0);
		if(shouldDecrement && --minZeroCount<1){
			while(minZeroCount==0 && globalNLZ<wordlen){
				// Record overflow estimate before advancing: count buckets at stored=7
				// (the max tier, absNlz=6+globalNLZ). Half of those are estimated overflow victims.
				if(USE_STORED_OVERFLOW){
					final int nextCorrTier=8+globalNLZ;
					if(nextCorrTier<64){
						// Count buckets at stored=7 (current max tier = absNlz 6+globalNLZ+1).
						// Half are estimated overflow victims that should be in the next tier.
						// The raw topCount includes some overflow from previous eras; partially
						// adjust using half the previous correction to avoid over/undercorrection.
						int topCount=0;
						for(int i=0; i<buckets; i++){if(readBucket(i)==7){topCount++;}}
						// No cascading adjustment — raw topCount/2 only
						storedOverflow[nextCorrTier]=topCount/2;
					}
				}
				globalNLZ++;
				eeMask>>>=1;
				minZeroCount=countAndDecrement();
			}
		}
	}

	/**
	 * Decrements all non-empty stored values by 1 (tier shift after globalNLZ advance).
	 * EARLY_PROMOTE: stored=1→0 becomes empty (filledBuckets decremented); lcMin compensates.
	 * Classic: stored=2→1 becomes new tier-0; stored=1→0 doesn't happen (minZeroCount
	 *   tracks stored=0 AND stored=1, so advance only fires when all are stored>=2).
	 * Returns count of buckets entering the tracked-zero category after decrement.
	 */
	private int countAndDecrement(){
		int newMinZeroCount=0;
		for(int w=0; w<maxArray.length; w++){
			int word=maxArray[w];
			if(word==0){continue;}
			int result=0;
			for(int b=0; b<10; b++){
				final int shift=b*3;
				int stored=(word>>>shift)&0x7;
				if(stored>0){
					stored--; // decrement relative tier
					if(EARLY_PROMOTE){
						if(stored==0){newMinZeroCount++; filledBuckets--;} // new empty after decrement
					}else{
						if(stored==1){newMinZeroCount++;} // new tier-0 after decrement (classic)
					}
				}
				result|=(stored<<shift);
			}
			maxArray[w]=result;
		}
		return newMinZeroCount;
	}

	/** Number of buckets with stored > 0 (at or above floor level). */
	public int filledBuckets(){return filledBuckets;}
	/** Fraction of buckets that are occupied (stored > 0). */
	public double occupancy(){return (double)filledBuckets/buckets;}

	/** Not used; CF correction handled via CF_MATRIX. */
	@Override
	public final float[] compensationFactorLogBucketsArray(){return null;}

	/**
	 * Scans the bucket array once to populate the absolute NLZ histogram (nlzCounts),
	 * then delegates all sum computation to CardinalityStats.fromNlzCounts().
	 * <p>
	 * absoluteNlz = stored + globalNLZ, always. When globalNLZ == -1 (nothing seen),
	 * all floor-level buckets (stored=0) have absNlz = -1 &lt; 0 and are excluded from counts.
	 */
	private CardStats summarize(){
		if(!FAST_COUNT){
			if(nlzCounts==null){nlzCounts=new int[66];}
			else{java.util.Arrays.fill(nlzCounts, 0);}
			int filledCount=0;
			for(int i=0; i<buckets; i++){
				final int stored=readBucket(i);
				final int absNlz=stored+globalNLZ;
				if(absNlz>=0 && absNlz<64){
					nlzCounts[absNlz+1]++;
					filledCount++;
				}
			}
			nlzCounts[0]=buckets-filledCount;
		}else{
			// FAST_COUNT=true: nlzCounts already maintained incrementally.
			// Recompute nlzCounts[0] to ensure empties are counted.
			int sum=0;
			for(int t=1; t<66; t++){sum+=nlzCounts[t];}
			nlzCounts[0]=buckets-sum;
		}
		final boolean doDebug=DEBUG_ONCE;
		if(doDebug){
			DEBUG_ONCE=false;
			System.err.println("DEBUG summarize(): globalNLZ="+globalNLZ+" filledBuckets="+filledBuckets+" buckets="+buckets);
			System.err.println("  CORRECT_OVERFLOW="+CORRECT_OVERFLOW+" xOverflow="+xOverflow+" expFactor="+overflowExpFactor);
			System.err.println("  nlzCounts (nonzero):");
			for(int t=0; t<66; t++){if(nlzCounts[t]>0){System.err.println("    tier "+(t-1)+": "+nlzCounts[t]);}}
		}
		final int[] counts;
		if(CORRECT_OVERFLOW && globalNLZ>=0){
			// Overflow for tier T accumulates BEFORE T is active; X_T is frozen when T activates.
			// Correction applies across all currently-active tiers in [max(7,globalNLZ+1), 6+globalNLZ+1].
			// Floor-level tier (absNlz=globalNLZ) counted only when globalNLZ>=0.
			final int lo=Math.max(7, globalNLZ+1);
			final int hi=Math.min(6+globalNLZ+1, 63);
			// Build reverse-cumulative array over nlz indices [1..65] (absNlz 0..64)
			// cumRaw[t] = sum of nlzCounts[t+1..65]  (i.e., buckets with absNlz >= t)
			final int[] cumRaw=new int[64];
			cumRaw[63]=nlzCounts[64]; // absNlz=63 stored at index 64
			for(int t=62; t>=0; t--){cumRaw[t]=cumRaw[t+1]+nlzCounts[t+1];}

			// Correct in cumulative space: each tier independently.
			// correctedCum[t] = cumRaw[t] + (B - cumRaw[t]) * (1 - exp(-X_t/B))
			final int[] corrCum=cumRaw.clone();
			for(int t=lo; t<=hi; t++){
				final double x=(USE_STORED_OVERFLOW && storedOverflow[t]>0)
					? storedOverflow[t]*OVERFLOW_SCALE : xOverflow*OVERFLOW_SCALE;
				final int addToCum=(int)Math.round(
					(buckets-cumRaw[t])*(1.0-Math.exp(-x/buckets)));
				corrCum[t]+=addToCum;
			}

			// Current-era ongoing overflow: the max tier (hi) always has ~50%
			// overflow from values with absNlz > hi clamped to stored=7.
			// Split the max tier: half stays, half goes to virtual tier hi+1.
			final int maxHi=Math.min(hi+1, 63);
			if(corrCum[hi]>0 && maxHi>hi){
				corrCum[maxHi]=corrCum[hi]/2;
			}

			// Derive corrected counts[] in the new int[66] format.
			counts=nlzCounts.clone();
			if(lo>0){counts[lo]=corrCum[lo-1]-corrCum[lo];} // absNlz=lo-1 at index lo
			for(int t=lo; t<maxHi; t++){counts[t+1]=corrCum[t]-corrCum[t+1];}
			counts[maxHi+1]=corrCum[maxHi];
			// Recompute empties
			int corrSum=0;
			for(int t=1; t<66; t++){corrSum+=counts[t];}
			counts[0]=buckets-corrSum;
			if(doDebug){
				System.err.println("  After correction [lo="+lo+" hi="+hi+"] (nonzero):");
				for(int t=0; t<66; t++){if(counts[t]>0){System.err.println("    tier "+(t-1)+": "+counts[t]);}}
			}
		}else{
			counts=nlzCounts;
		}
		lastRawNlz=nlzCounts.clone();
		lastCorrNlz=(counts==nlzCounts) ? lastRawNlz : counts;
		// DLL3 is counts-only: no history, luck, or mantissa bits. buckets=null.
		return new CardStats(null, counts, 0, 0, 0, 0,
				buckets, microIndex, added, CF_MATRIX, CF_BUCKETS, 0,
				terminalMeanCF(), terminalMeanPlusCF());
	}

	/**
	 * Compute all estimator values and return as a legacy-format array.
	 * Applies IO-bias correction if IGNORE_OVERFLOW and USE_IO_BIAS are both set.
	 */
	@Override
	public double[] rawEstimates(){
		final CardStats s=summarize();
		final double hybridEst=s.hybridDLL();
		double[] r=AbstractCardStats.buildLegacyArray(s, hybridEst);
		if(IGNORE_OVERFLOW && USE_IO_BIAS){
			final double mult=ioBiasMult(hybridEst, buckets);
			for(int i=0; i<r.length; i++){r[i]*=mult;}
		}
		return r;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Packed 3-bit bucket array: 10 buckets per int, 0=empty, 1-7=relNlz+1. */
	private final int[] maxArray;
	/** Expected ghost overflow count per max tier: B*ln(2B)/256. Constant for given B. */
	private final double xOverflow;
	/** exp(-xOverflow/B): precomputed decay factor for overflow correction formula. */
	private final double overflowExpFactor;
	/** Per-tier stored overflow estimates. Recorded at each tier transition:
	 *  storedOverflow[t] = corrected count at tier t-1 / 2 at the moment t becomes active.
	 *  Used instead of constant xOverflow when USE_STORED_OVERFLOW=true. */
	private final int[] storedOverflow;
	/** Global floor tier: -1 means nothing seen; >=0 means all buckets have absNlz >= globalNLZ. absNlz = stored + globalNLZ. */
	private int globalNLZ=-1;
	/** Count of (floor-level + tier-0) buckets; triggers globalNLZ floor advance when 0. */
	private int minZeroCount;
	/** Count of buckets with stored > 0. */
	private int filledBuckets=0;
	/** Early-exit mask: hashes above this threshold are skipped (below floor). */
	private long eeMask=-1L;
	// sortBuf inherited from CardinalityTracker (lazy, gated by USE_SORTBUF)
	// lastCardinality inherited from CardinalityTracker

	/** Compatibility accessor: returns globalNLZ+1 to match legacy minZeros convention. */
	public int getMinZeros(){return globalNLZ+1;}
	/** Direct access to stored per-tier overflow estimates for calibration. */
	public int[] getStoredOverflow(){return storedOverflow;}
	/** Last raw and corrected nlzCounts from summarize(). Set after each rawEstimates() call. */
	int[] lastRawNlz, lastCorrNlz;

	/** Debug branch counters: branch1=hashes passing eeMask, branch2=unused. */
	public long branch1=0, branch2=0;
	/** Fraction of added hashes that passed the eeMask filter. */
	public double branch1Rate(){return branch1/(double)Math.max(1, added);}
	/** Fraction of branch1 hashes that hit branch2 path (currently unused, always 0). */
	public double branch2Rate(){return branch2/(double)Math.max(1, branch1);}

	/*--------------------------------------------------------------*/
	/*----------------           Statics            ----------------*/
	/*--------------------------------------------------------------*/

	/** Maximum NLZ value (64-bit hash). */
	private static final int wordlen=64;
	/** When true, nlzCounts is maintained incrementally in hashAndStore() rather than rebuilt
	 *  in summarize(). Eliminates the O(buckets) scan per rawEstimates() call — ~32x speedup
	 *  for CF table generation. Disabled in production (false) to avoid the per-add overhead. */
	public static final boolean FAST_COUNT=false;
	/** Social promotion threshold.
	 * In DLL3, this field is parsed but has no effect (DLL3 uses classic promotion). */
	public static int PROMOTE_THRESHOLD=0;
	/** When true, advance tier as soon as all buckets are nonzero (stored>=1) rather than >=2.
	 * At advance, subtracts 1 from all buckets, which may reset some to empty (stored=0).
	 * This is safe because lcMin (tier-compensated LC) handles post-advance zero buckets correctly.
	 * Reduces tier-7+ overflow pollution in DLL3; requires new CF table generation when changed. */
	public static boolean EARLY_PROMOTE=true;
	/** When true, corrects the systematic underestimate caused by 3-bit relNlz overflow
	 *  clamping at tier 7+. Uses cumulative-space Poisson correction with per-DDL stored
	 *  overflow estimates. Each tier is corrected independently in reverse-cumulative space. */
	public static boolean CORRECT_OVERFLOW=true;
	/** Scale factor for overflow correction boost.  1.0 is theoretically correct and
	 *  may be best for gaussian weighting (mode 3), but for error-rate-based blending
	 *  (mode 2), 1.7 minimizes peak error and 1.8 minimizes terminal error.
	 *  Found empirically via agent investigation. */
	public static double OVERFLOW_SCALE=1.7;
	/** When true, use per-tier stored overflow estimates (recorded at tier transitions)
	 *  instead of the constant xOverflow formula. More accurate because it uses actual state. */
	public static boolean USE_STORED_OVERFLOW=true;
	/** When true, hashes that would overflow the register are silently ignored.
	 *  Eliminates overflow corruption at the cost of delayed information.
	 *  Per-tier bias correction absorbs the resulting systematic underestimate. */
	public static boolean IGNORE_OVERFLOW=false;
	/** When true, apply per-tier IO_BIAS correction in IO mode. */
	public static boolean USE_IO_BIAS=true;

	/** Per-tier bias constants for IO mode. Indexed by (tier-IO_TIER_MIN)/IO_TIER_STEP.
	 *  tier = log2(estimate/buckets). Supports full-tier (21 values, step=1.0) or
	 *  half-tier (41 values, step=0.5) resolution. Linearly interpolated at lookup time.
	 *  Can be overridden at runtime via iobfile= flag. */
	private static double[] IO_BIAS={
		-0.002749, -0.004939, -0.006770, -0.007435, -0.007526, -0.007514, -0.007539, -0.007539, // tiers -8..-4.5
		-0.007556, -0.007599, -0.007678, -0.007834, -0.008077, -0.008466, -0.009060, -0.010011, // tiers -4..-0.5
		-0.011557, -0.014347, -0.019485, -0.027160, -0.037882, -0.052132, -0.065746, -0.078961, // tiers 0..3.5
		-0.091309, -0.103986, -0.115524, -0.127406, -0.137337, -0.146300, -0.151435, -0.154761, // tiers 4..7.5
		-0.154962, -0.155730, -0.155373, -0.156127, -0.155717, -0.156405, -0.156029, -0.156713, // tiers 8..11.5
		-0.156288                                                                                 // tier 12
	};
	static double IO_TIER_STEP=0.5; // 1.0=full tiers (21 entries), 0.5=half tiers (41 entries)
	static final int IO_TIER_MIN=-8, IO_TIER_MAX=12;

	/** Load IO_BIAS table from a file. Accepts 21 values (full-tier, step=1.0) or
	 *  41 values (half-tier, step=0.5). Auto-detects resolution from value count.
	 *  Lines starting with # are comments. Empty lines are skipped. */
	public static void loadIOBias(String path){
		try{
			java.util.ArrayList<Double> vals=new java.util.ArrayList<>();
			java.io.BufferedReader br=new java.io.BufferedReader(new java.io.FileReader(path));
			for(String line=br.readLine(); line!=null; line=br.readLine()){
				line=line.trim();
				if(line.isEmpty() || line.startsWith("#")){continue;}
				String[] parts=line.split("\\s+");
				vals.add(Double.parseDouble(parts[0]));
			}
			br.close();
			final int fullCount=IO_TIER_MAX-IO_TIER_MIN+1; // 21
			final int halfCount=(IO_TIER_MAX-IO_TIER_MIN)*2+1; // 41
			if(vals.size()==fullCount){
				IO_TIER_STEP=1.0;
			}else if(vals.size()==halfCount){
				IO_TIER_STEP=0.5;
			}else{
				throw new RuntimeException("IO_BIAS file "+path+" has "+vals.size()+" values, expected "+fullCount+" or "+halfCount);
			}
			IO_BIAS=new double[vals.size()];
			for(int i=0; i<vals.size(); i++){IO_BIAS[i]=vals.get(i);}
		}catch(java.io.IOException e){throw new RuntimeException("Failed to load IO_BIAS from "+path, e);}
	}

	/** Set IO_BIAS table directly from an array. */
	public static void setIOBias(double[] bias){IO_BIAS=bias;}

	/** Returns IO-bias-corrected estimate: raw / (1 + bias[tier]). */
	static double ioBiasCorrect(double raw, int buckets){
		return raw*ioBiasMult(raw, buckets);
	}

	/** Returns the multiplicative correction factor for IO mode.
	 *  Linearly interpolates between adjacent IO_BIAS entries. */
	static double ioBiasMult(double raw, int buckets){
		if(raw<=0){return 1;}
		double ftier=Math.log(raw/buckets)/Math.log(2);
		// Convert continuous tier to array index space
		double fidx=(ftier-IO_TIER_MIN)/IO_TIER_STEP;
		int lo=(int)Math.floor(fidx);
		lo=Math.max(0, Math.min(IO_BIAS.length-1, lo));
		int hi=Math.min(lo+1, IO_BIAS.length-1);
		double frac=fidx-Math.floor(fidx);
		double bias=IO_BIAS[lo]+(IO_BIAS[hi]-IO_BIAS[lo])*frac;
		return 1.0/(1.0+bias);
	}

	/** Set to true externally to trigger one debug dump from summarize(), then auto-clears. */
	public static boolean DEBUG_ONCE=false;

	/** Default resource file for DLL3 correction factors. */
	public static final String CF_FILE="?cardinalityCorrectionDLL3.tsv.gz";
	/** Bucket count used to build CF_MATRIX (for interpolation). */
	private static int CF_BUCKETS=8192;
	/** Per-class correction factor matrix; null until initializeCF() is called. */
	private static float[][] CF_MATRIX=initializeCF(CF_BUCKETS);
	/** Loads the DLL3 correction factor matrix from CF_FILE. */
	public static float[][] initializeCF(int buckets){
		CF_BUCKETS=buckets;
		return CF_MATRIX=CorrectionFactor.loadFile(CF_FILE, buckets);
	}
	public static void setCFMatrix(float[][] matrix, int buckets){
		CF_MATRIX=matrix; CF_BUCKETS=buckets;
	}

	/** Asymptotic meanRaw/trueCard ratio, measured 128k ddls 128t (May 9 2026). */
	@Override public float terminalMeanCF(){return 0.729667f;}

}
