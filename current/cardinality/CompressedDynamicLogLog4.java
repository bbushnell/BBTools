package cardinality;

import shared.Tools;

/**
 * CompressedDynamicLogLog4: 4-bit nibble-packed cardinality estimator
 * with mantissa-compressed tiers and 1-bit history.
 * <p>
 * Bits per bucket: 4 (8 per int, nibble-packed)
 *   - Bits [3:1]: tier part (0=floor-level, 1-7=relTier 0-6)
 *   - Bit [0]: history bit (sub-tier observation marker)
 * <p>
 * Tier compression: single hash with 16-bit mantissa threshold at
 * (2-sqrt(2)) fraction for log-uniform half-NLZ steps.
 * halfNlz = 2*NLZ + mantissa, tier = halfNlz/3.
 * Each tier = 2*sqrt(2) probability ratio.
 * TIER_SCALE = 1.5 for DLC formulas.
 * <p>
 * History bit: set when an element's sub-tier position (halfNlz%3)
 * reaches 2 (top of tier). Enables LDLC estimation via CardStats Phase 2a.
 * <p>
 * At same memory as UDLL6 (6-bit), CDLL4 has 50% more buckets.
 * Error scales as 1/sqrt(B), so the bucket advantage partially
 * compensates for fewer history bits (1 vs 2).
 *
 * @author Brian Bushnell, Chloe
 * @date April 2026
 */
public final class CompressedDynamicLogLog4 extends CardinalityTracker {

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Default constructor: 2048 buckets, k=31. */
	CompressedDynamicLogLog4(){
		this(2048, 31, -1, 0);
	}

	/** Construct from parsed command-line arguments. */
	CompressedDynamicLogLog4(parse.Parser p){
		super(p);
		maxArray=new int[(buckets+7)>>>3];
		minZeroCount=buckets;
	}

	/**
	 * Full constructor.
	 * @param buckets_ Number of buckets
	 * @param k_ Hash prefix length
	 * @param seed Random seed (-1 for default)
	 * @param minProb_ Minimum probability threshold
	 */
	CompressedDynamicLogLog4(int buckets_, int k_, long seed, float minProb_){
		super(buckets_, k_, seed, minProb_);
		maxArray=new int[(buckets+7)>>>3];
		minZeroCount=buckets;
	}

	/** Create an independent copy with a fresh seed. */
	@Override
	public CompressedDynamicLogLog4 copy(){return new CompressedDynamicLogLog4(buckets, k, -1, minProb);}

	/*--------------------------------------------------------------*/
	/*----------------        Nibble Access         ----------------*/
	/*--------------------------------------------------------------*/

	/** Read 4-bit nibble for bucket i: bits [3:1]=tierPart, bit[0]=histBit. */
	int readNibble(final int i){
		return (maxArray[i>>>3]>>>((i&7)<<2))&0xF;
	}

	/** Write 4-bit nibble val into bucket i's slot. */
	private void writeNibble(final int i, final int val){
		final int wordIdx=i>>>3;
		final int shift=(i&7)<<2;
		maxArray[wordIdx]=(maxArray[wordIdx]&~(0xF<<shift))|((val&0xF)<<shift);
	}

	/** Extract 3-bit tierPart (bits [3:1]) from a nibble. */
	private static int tierPart(int nibble){return nibble>>>1;}
	/** Extract 1-bit history (bit [0]) from a nibble. */
	private static int histBit(int nibble){return nibble&1;}
	/** Pack tierPart and history bit into a 4-bit nibble. */
	private static int makeNibble(int tierPart, int hist){return (tierPart<<1)|hist;}

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Build NLZ histogram and per-bucket packed state for CardStats.
	 * Converts each bucket's (tierPart, hist) to absolute tier,
	 * emitting into nlzCounts[absTier+1] and packedBuckets[i].
	 * Masks hist=0 at absTier=0 to avoid invalid SBS state indices.
	 * @return CardStats with all estimator values computed
	 */
	private CardStats summarize(){
		if(nlzCounts==null){nlzCounts=new int[66];}
		else{java.util.Arrays.fill(nlzCounts, 0);}
		if(packedBuckets==null){packedBuckets=new char[buckets];}
		else{java.util.Arrays.fill(packedBuckets, (char)0);}

		int filledCount=0;
		for(int i=0; i<buckets; i++){
			final int nib=readNibble(i);
			final int tp=tierPart(nib);
			final int hist=histBit(nib);
			final int absTier=tp+globalNLZ;
			if(absTier<0){continue;} // empty bucket (tp=0, globalNLZ=-1)
			filledCount++;
			if(absTier<64){
				nlzCounts[absTier+1]++;
				// Mask hist=0 at absTier=0: sbsStateIndex treats (bin=0, hist!=0) as
				// structurally invalid (drops the bucket from SBS). CDLL4's first-insert
				// rule sets hist=1 at tier=0, so without masking SBS drops ~65% of buckets.
				final int emitHist=(absTier==0) ? 0 : hist;
				packedBuckets[i]=(char)(((absTier+1)<<1)|emitHist);
			}
		}
		nlzCounts[0]=buckets-filledCount;

		// Debug: count history bit distribution
		if(DEBUG_HIST && filledCount>0){
			int h0=0, h1=0;
			for(int i=0; i<buckets; i++){
				int nib=readNibble(i);
				if(tierPart(nib)>0){
					if(histBit(nib)==0) h0++; else h1++;
				}
			}
			System.err.println("CDLL4 hist: h0="+h0+" h1="+h1+
				" P(0)="+String.format("%.3f", (double)h0/(h0+h1))+
				" globalNLZ="+globalNLZ+" filled="+filledCount);
		}

		return new CardStats(packedBuckets, nlzCounts, 0, 1, 0, 0,
				buckets, microIndex, added, CF_MATRIX, CF_BUCKETS, 0,
				Integer.MAX_VALUE, null, terminalMeanCF(), terminalMeanPlusCF(), 1.5);
	}

	@Override
	public final long cardinality(){
		final long limit=clampToAdded ? added : Long.MAX_VALUE;
		if(lastCardinality>=0 && (lastCardinalityLimit==limit
				|| (lastCardinality<lastCardinalityLimit && lastCardinality<=limit))){
			return lastCardinality;
		}
		final CardStats s=summarize();
		final double rawHyb=s.hybridDLL();
		long card=(long)(rawHyb);
		card=Math.max(card, s.microCardinality());
		card=Math.min(limit, card);
		lastCardinality=card;
		lastCardinalityLimit=limit;
		return card;
	}

	private void invalidateEstimates(){
		lastCardinality=-1;
		lastSummarized=null;
	}

	@Override
	public final void add(CardinalityTracker log){
		assert(log.getClass()==this.getClass());
		add((CompressedDynamicLogLog4)log);
	}

	/**
	 * Merge another CDLL4 into this one.
	 * Adjusts each bucket's tierPart to the new common globalNLZ,
	 * then takes the max tier; at equal tiers, ORs the history bits.
	 */
	public void add(CompressedDynamicLogLog4 log){
		added+=log.added;
		invalidateEstimates();
		microIndex|=log.microIndex;
		if(maxArray!=log.maxArray){
			final int newGlobalNLZ=Math.max(globalNLZ, log.globalNLZ);
			for(int i=0; i<buckets; i++){
				final int nA=adjustNibble(readNibble(i), globalNLZ, newGlobalNLZ);
				final int nB=adjustNibble(log.readNibble(i), log.globalNLZ, newGlobalNLZ);
				final int tpA=tierPart(nA), tpB=tierPart(nB);
				final int merged;
				if(tpA>tpB){merged=nA;}
				else if(tpB>tpA){merged=nB;}
				else{merged=makeNibble(tpA, histBit(nA)|histBit(nB));}
				writeNibble(i, merged);
			}
			if(newGlobalNLZ>globalNLZ){eeMask=log.eeMask;}
			globalNLZ=newGlobalNLZ;
			filledBuckets=0; minZeroCount=0;
			for(int i=0; i<buckets; i++){
				final int tp=tierPart(readNibble(i));
				if(tp>0){filledBuckets++;}
				if(tp==0 || (!EARLY_PROMOTE && tp==1)){minZeroCount++;}
			}
			while(minZeroCount==0 && globalNLZ<wordlen){
				advanceFloor();
				minZeroCount=countAndDecrement();
			}
		}
	}

	/**
	 * Adjust a nibble from oldFloor to newFloor, shifting tierPart accordingly.
	 * Floor-level nibbles (nib <= 1) are preserved as-is; history is retained.
	 */
	private static int adjustNibble(int nib, int oldFloor, int newFloor){
		if(nib<=1){return nib;} // floor-level: preserve as-is
		final int tp=tierPart(nib);
		final int hist=histBit(nib);
		final int newTp=Math.max(0, Math.min(tp+(oldFloor-newFloor), 7));
		return makeNibble(newTp, hist);
	}

	@Override
	public final void hashAndStore(final long number){
		final long rawKey=number^hashXor;
		final long key=Tools.hash64shift(rawKey);
		if(!DISABLE_EEMASK && Long.compareUnsigned(key, eeMask)>0){/*cntEarlyExit++;*/ return;}

		final int rawNlz=Long.numberOfLeadingZeros(key);
		final int mBits;
		if(rawNlz>=43){
			mBits=(int)((key<<(rawNlz-42))&0xFFFFF); // zero-extend remaining bits
		}else{
			mBits=(int)((key>>>(42-rawNlz))&0xFFFFF);
		}
		final int mantissa=(mBits>=MANTISSA_THRESHOLD) ? 1 : 0;
		final int halfNlz=2*rawNlz+mantissa;
		final int absTier=halfNlz/3;
		final int relTier=absTier-(globalNLZ+1);
		// Allow relTier == -1 through: needed for history (delta == -1)
		if(relTier<-1){/*cntBelowFloor++;*/ return;}

		final int bucket=(int)(key&bucketMask);
		final long micro=(key>>bucketBits)&0x3FL;
		final long microBit=1L<<micro;
		if((microIndex&microBit)==0){
			microIndex|=microBit;
			invalidateEstimates();
		}
		if(LAZY_ALLOCATE){
			if(Long.bitCount(microIndex)<MICRO_CUTOFF_BITS){return;}
		}

		final int oldNibble=readNibble(bucket);
		final int oldTierPart=tierPart(oldNibble);
		final int oldHist=histBit(oldNibble);

		if(relTier>=0){
			final int newTierPart=Math.min(relTier+1, 7);
			if(newTierPart>oldTierPart){
				// Tier advance: delta==1 → set hist, delta>=2 → clear hist.
				// For floor-level (tierPart=0): effective old tier = globalNLZ,
				// so delta = absTier - globalNLZ = relTier+1.
				final int delta=(oldTierPart>0) ? (newTierPart-oldTierPart) : (relTier+1);
				final int newHist=(delta==1) ? 1 : 0;
				//if(newHist==1){cntAdvanceSet++;}else{cntAdvanceClear++;}
				invalidateEstimates();
				writeNibble(bucket, makeNibble(newTierPart, newHist));
				if(oldTierPart==0){filledBuckets++;}

				final int oldRelTier=(oldTierPart==0 ? 0 : oldTierPart-1);
				final boolean shouldDecrement=EARLY_PROMOTE ? oldTierPart==0
					: (relTier>oldRelTier && oldRelTier==0);
				if(shouldDecrement && --minZeroCount<1){
					while(minZeroCount==0 && globalNLZ<wordlen){
						advanceFloor();
						minZeroCount=countAndDecrement();
					}
				}
				return;
			}
			// delta == -1: element from previous tier, set history
			if(newTierPart==oldTierPart-1){
				if(oldHist==0){/*cntDeltaNeg1Set++;*/ invalidateEstimates(); writeNibble(bucket, oldNibble|1);}
				else{/*cntDeltaNeg1Skip++;*/}
			}
		}else{
			// relTier == -1: element from one tier below floor
			if(oldTierPart<=1){
				if(oldHist==0){/*cntDeltaNeg1Set++;*/ invalidateEstimates(); writeNibble(bucket, oldNibble|1);}
				else{/*cntDeltaNeg1Skip++;*/}
			}
		}
	}

	/** Advance the global floor by one tier and update eeMask.
	 *  eeMask is relaxed by 1 tier to allow delta==-1 elements through for history. */
	private void advanceFloor(){
		globalNLZ++;
		// Relaxed: use minNlz for globalNLZ instead of (globalNLZ+1)
		final int relaxedTier=Math.max(0, globalNLZ);
		final int minNlz=(3*relaxedTier)/2;
		eeMask=(minNlz>=64) ? 0 : ~0L>>>minNlz;
	}

	/**
	 * Decrement all registers after a global floor advance.
	 * Subtracts 2 from each nibble >= 2 (decrements tierPart, preserves history bit).
	 * Nibbles < 2 are floor-level and left unchanged.
	 * @return New minZeroCount (buckets eligible for next floor advance)
	 */
	private int countAndDecrement(){
		int newMinZeroCount=0;
		for(int w=0; w<maxArray.length; w++){
			int word=maxArray[w];
			if(word==0){continue;}
			int result=0;
			for(int b=0; b<8; b++){
				final int shift=b<<2;
				int nib=(word>>>shift)&0xF;
				if(nib>=2){
					// Subtract 2: decrements tierPart by 1, preserves history bit
					nib-=2;
					final int tp=nib>>>1;
					if(EARLY_PROMOTE){
						if(tp==0){newMinZeroCount++; filledBuckets--;}
					}else{
						if(tp<=1){newMinZeroCount++;}
					}
				}
				// nib<2: already floor-level, leave as-is
				result|=(nib<<shift);
			}
			maxArray[w]=result;
		}
		return newMinZeroCount;
	}

	/** Number of buckets with tierPart > 0. */
	public int filledBuckets(){return filledBuckets;}
	/** Fraction of buckets that are occupied (tierPart > 0). */
	public double occupancy(){return (double)filledBuckets/buckets;}

	/** Not used; CF correction handled via CF_MATRIX. */
	@Override
	public final float[] compensationFactorLogBucketsArray(){return null;}

	/**
	 * Compute all estimator values and return as a legacy-format array.
	 * Caches the CardStats for retrieval by consumeLastSummarized().
	 */
	@Override
	public double[] rawEstimates(){
		final CardStats s=summarize();
		lastSummarized=s;
		final double hybridEst=s.hybridDLL();
		double[] legacy=AbstractCardStats.buildLegacyArray(s, hybridEst);
		double[] ext=new double[legacy.length+2];
		System.arraycopy(legacy, 0, ext, 0, legacy.length);
		return ext;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Packed storage: 8 × 4-bit nibbles per 32-bit int. */
	private final int[] maxArray;
	/** Global floor tier: -1 means nothing seen; >=0 means all buckets have absTier >= globalNLZ. absTier = tierPart + globalNLZ. */
	private int globalNLZ=-1;
	/** Buckets at the global floor eligible for next advance. */
	private int minZeroCount;
	/** Count of buckets with tierPart > 0. */
	private int filledBuckets=0;
	/** Early-exit mask: relaxed by 1 tier below floor to allow history updates. */
	private long eeMask=-1L;

	/** Compatibility accessor: returns globalNLZ+1 to match legacy minZeros convention. */
	public int getMinZeros(){return globalNLZ+1;}
	/** Reusable NLZ histogram buffer (index 0=empty, 1-65=absTier 0-64). */
	private int[] nlzCounts;
	/** Reusable per-bucket packed state for CardStats: (absTier+1)<<1 | hist. */
	private char[] packedBuckets;
	/** Cached CardStats from last rawEstimates() call. */
	private CardStats lastSummarized;
	/** Upper bound used when caching the last estimate. */
	private long lastCardinalityLimit=Long.MAX_VALUE;

	/** Return and clear the cached CardStats. Used by calibration drivers. */
	public CardStats consumeLastSummarized(){
		final CardStats cs=lastSummarized;
		lastSummarized=null;
		return cs;
	}

	/*--------------------------------------------------------------*/
	/*----------------           Statics            ----------------*/
	/*--------------------------------------------------------------*/

	/** Maximum NLZ value (64-bit hash). */
	private static final int wordlen=64;
	/** Mantissa threshold for log-uniform half-NLZ steps: (2-sqrt(2)) * 1048576. */
	private static final int MANTISSA_THRESHOLD=(int)Math.round((2.0-Math.sqrt(2.0))*1048576);

	/** If true, stored=0 triggers floor advance (vs stored<=1 when false). */
	public static boolean EARLY_PROMOTE=true;
	/** Debug flag: print history bit distribution on each summarize. */
	public static boolean DEBUG_HIST=false;
	/** Debug flag: bypass eeMask filtering. Not for production. */
	public static boolean DISABLE_EEMASK=false;

	/** Auto-loaded v4 CF table resource path. */
	public static final String CF_FILE="?cardinalityCorrectionCDLL4.tsv.gz";
	/** SBS (per-state LC) correction table, 1-bit history with half-NLZ tier geometry.
	 *  Set by CardinalityParser for loglogtype=cdll4 before loadSbsTable(). */
	public static final String SBS_FILE="?cardinalityCorrectionCDLL4_LC1BitHist.tsv.gz";
	/** Bucket count the CF_MATRIX was generated for. */
	private static int CF_BUCKETS=2048;
	/** Per-cardinality correction factor table, set by initializeCF or setCFMatrix. */
	private static float[][] CF_MATRIX=initializeCF(CF_BUCKETS);
	/** Load the CF table from the resource file, scaled to the given bucket count. */
	public static float[][] initializeCF(int buckets){
		CF_BUCKETS=buckets;
		try{
			return CF_MATRIX=CorrectionFactor.loadFile(CF_FILE, buckets);
		}catch(RuntimeException e){
			System.err.println("CDLL4: No CF table found; running without CF.");
			return CF_MATRIX=null;
		}
	}

	/** Terminal CFs, measured 128k ddls 128t (May 9 2026). */
	@Override public float terminalMeanCF(){return 0.883437f;}
	@Override public float terminalMeanPlusCF(){return 1.067044f;}

	/** HC weight for LDLC blend. Calibrated by Eru, 2026-04-22. */
	@Override public double ldlcHcWeight(){return 0.30;}
	/** HLDLC weight. Calibrated by Eru, 2026-04-22: 32k DDLs, 2048 buckets. */
	@Override public float hldlcWeight(){return OVERRIDE_HLDLC_WEIGHT>=0 ? OVERRIDE_HLDLC_WEIGHT : 0.56f;}

}
