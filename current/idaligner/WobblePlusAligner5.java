package idaligner;

import java.util.Arrays;
import java.util.concurrent.atomic.AtomicLong;

import shared.Shared;
import shared.Tools;
import structures.RingBuffer;

/**
 * Wobble sequence aligner optimized for high-identity sequences.
 * Uses only 2 arrays without traceback to calculate ANI (Average Nucleotide Identity).
 * Features dynamic band adjustment, drift tracking, and position encoding.
 * Limited to sequences ≤2Mbp with 21-bit position encoding.
 *
 * Algorithm features:
 * - Band center drifts toward highest scoring regions
 * - Dynamic bandwidth adjustment based on local alignment quality
 * - Glocal alignment with wide initial band that narrows
 * - Exact identity calculation without traceback
 *
 * @author Brian Bushnell
 * @contributor Isla
 * @date May 7, 2025
 */
public class WobblePlusAligner5 implements IDAligner{

	/**
	 * Program entry point that delegates to Test class for standardized testing.
	 * Uses reflection to determine the calling class and invoke Test.testAndPrint.
	 *
	 * @param args Command-line arguments passed to test framework
	 * @param <C> IDAligner implementation type
	 * @throws Exception If class reflection or test execution fails
	 */
	public static <C extends IDAligner> void main(String[] args) throws Exception {
	    StackTraceElement[] stackTrace = Thread.currentThread().getStackTrace();
		@SuppressWarnings("unchecked")
		Class<C> c=(Class<C>)Class.forName(stackTrace[(stackTrace.length<3 ? 1 : 2)].getClassName());
		Test.testAndPrint(c, args);
	}
	
	/*--------------------------------------------------------------*/
	/*----------------             Init             ----------------*/
	/*--------------------------------------------------------------*/

	public WobblePlusAligner5() {}

	/*--------------------------------------------------------------*/
	/*----------------            Methods           ----------------*/
	/*--------------------------------------------------------------*/

	/** Returns the aligner name identifier */
	@Override
	public final String name() {return "Wobble+5";}
	/**
	 * Aligns two sequences and returns identity.
	 * @param a First sequence
	 * @param b Second sequence
	 * @return Identity score (0.0-1.0)
	 */
	@Override
	public final float align(byte[] a, byte[] b) {return alignStatic(a, b, null);}
	/**
	 * Aligns two sequences and returns identity with position information.
	 *
	 * @param a First sequence
	 * @param b Second sequence
	 * @param pos Output array for alignment start/stop positions
	 * @return Identity score (0.0-1.0)
	 */
	@Override
	public final float align(byte[] a, byte[] b, int[] pos) {return alignStatic(a, b, pos);}
	/**
	 * Aligns two sequences with minimum score threshold.
	 *
	 * @param a First sequence
	 * @param b Second sequence
	 * @param pos Output array for alignment start/stop positions
	 * @param minScore Minimum score threshold (currently unused)
	 * @return Identity score (0.0-1.0)
	 */
	@Override
	public final float align(byte[] a, byte[] b, int[] pos, int minScore) {return alignStatic(a, b, pos);}
	/**
	 * Aligns sequences within a specified reference window.
	 *
	 * @param a Query sequence
	 * @param b Reference sequence
	 * @param pos Output array for alignment start/stop positions
	 * @param rStart Reference window start position
	 * @param rStop Reference window end position
	 * @return Identity score (0.0-1.0)
	 */
	@Override
	public final float align(byte[] a, byte[] b, int[] pos, int rStart, int rStop) {return alignStatic(a, b, pos, rStart, rStop);}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Determines optimal bandwidth for alignment based on sequence divergence.
	 * Tests prefix alignment to estimate substitution rate and adjusts band accordingly.
	 * Uses adaptive formula considering sequence length and early mismatch density.
	 *
	 * @param query Query sequence
	 * @param ref Reference sequence
	 * @return Optimal bandwidth for banded alignment
	 */
	private static int decideBandwidth(byte[] query, byte[] ref) {
		int subs=0, qLen=query.length, rLen=ref.length;
		int bandwidth=Tools.mid(7, 1+Math.max(qLen, rLen)/24, 22+(int)Math.sqrt(rLen)/8);
		for(int i=0, minlen=Math.min(qLen, rLen); i<minlen && subs<bandwidth; i++) {
			subs+=(query[i]!=ref[i] ? 1 : 0);}
		return Math.min(subs+1, bandwidth);
	}

	/**
	 * Core static alignment method implementing banded dynamic programming.
	 * Uses dynamic bandwidth adjustment, drift tracking, and position encoding.
	 * Sequences may be swapped to ensure query ≤ reference if posVector is null.
	 *
	 * Features:
	 * - Long integer encoding for efficient base comparison
	 * - Dynamic band adjustment based on local alignment quality
	 * - RingBuffer for tracking recent scoring history
	 * - Optional SIMD acceleration for band processing
	 *
	 * @param query0 Query sequence
	 * @param ref0 Reference sequence
	 * @param posVector Optional int[2] array for returning {rStart, rStop} coordinates.
	 * If null, sequences may be swapped for optimization
	 * @return Identity score (0.0-1.0)
	 */
	public static final float alignStatic(byte[] query0, byte[] ref0, int[] posVector) {
		// Swap to ensure query is not longer than ref
		if(posVector==null && query0.length>ref0.length) {
			byte[] temp=query0;
			query0=ref0;
			ref0=temp;
		}

		final long[] query=Factory.encodeLong(query0, (byte)15);
		final long[] ref=Factory.encodeLong(ref0, (byte)31);
		
		assert(ref.length<=POSITION_MASK) : "Ref is too long: "+ref.length+">"+POSITION_MASK;
		final int qLen=query.length;
		final int rLen=ref.length;
		long mloops=0;
		Visualizer viz=(output==null ? null : new Visualizer(output, POSITION_BITS, DEL_BITS));
		
		// Banding parameters
		final int bandWidth0=decideBandwidth(query0, ref0);
		final int maxDrift=2, ringSize=(bandWidth0*5)/4;
		final RingBuffer ring=new RingBuffer(ringSize);

		// Create arrays for current and previous rows
		long[] prev=new long[rLen+1], curr=new long[rLen+1];
		Arrays.fill(curr, BAD);

		{// Initialize first row with starting position in the lower bits
			final long mult=(GLOBAL ? DEL_INCREMENT : 1);
			for(int j=0; j<=rLen; j++){prev[j]=j*mult;}
		}

		// Initialize band limits for use outside main loop
		int bandStart=1, bandEnd=rLen-1;
		int center=0;
		// Band end of the row currently in prev[] (row 0 is initialized through rLen)
		int prevBandEnd=rLen;
		
		// Best scoring position
		int maxPos=0;
		long maxScore=2*SUB;
		
		// Fill alignment matrix
		for(int i=1; i<=qLen; i++){
			// Calculate bonus bandwidth due to low local alignment quality
			final int oldMaxScore=(int)(ring.getOldestUnchecked()>>SCORE_SHIFT);
			final int recentMissingScore=(oldMaxScore+ringSize)-(int)(maxScore>>SCORE_SHIFT);
			final int scoreBonus=Math.max(0, Math.min(ringSize*2, recentMissingScore*2));
			
			// Bonus bandwidth near the top row
			final int bandWidth=bandWidth0+Math.max(10+bandWidth0*8-maxDrift*i, scoreBonus);
			final int quarterBand=bandWidth/4;
			// Center drift for this round
			final int drift=Tools.mid(-1, maxPos-center, maxDrift);
			// New band center
			center=center+1+drift;
			bandStart=Math.max(bandStart, center-bandWidth+quarterBand);
			bandEnd=Math.min(rLen, center+bandWidth+quarterBand);

			//Correctness: prev[] cells beyond the previous row's band still hold values
			//from two rows ago (double buffering); a re-widened band exposes them.
			//Clearing before the SIMD/scalar dispatch covers both paths.
			if(bandEnd>prevBandEnd){Arrays.fill(prev, prevBandEnd+1, bandEnd+1, BAD);}
			
			//Clear stale data to the left of the band
			curr[bandStart-1]=BAD;

			// Clear first column score
			curr[0]=i*INS;
			
			//Cache the query
			final long q=query[i-1];
			
			//Swap row best scores
//			prevRowScore=maxScore; //Not needed
			maxScore=BAD;
			maxPos=0;
			if(Shared.SIMD && simd.Vector.simd256) {
				simd.SIMDAlign.alignBandVector(q, ref, bandStart, bandEnd, prev, curr);
			}else {
				// Process only cells within the band
				for(int j=bandStart; j<=bandEnd; j++){
					final long r=ref[j-1];

					// Branchless score calculation
					final boolean isMatch=(q==r);
					final boolean hasN=((q|r)>=15);
					final long scoreAdd=isMatch ? MATCH : (hasN ? N_SCORE : SUB);

					// Read adjacent scores
					final long pj1=prev[j-1], pj=prev[j];
					final long diagScore=pj1+scoreAdd;// Match/Sub
					final long upScore=pj+INS;

					// Find max using conditional expressions
					final long maxDiagUp=Math.max(diagScore, upScore);//This is fine

					// Write score to current cell
					curr[j]=maxDiagUp;
				}
			}
			
			//Tail loop for deletions
			long leftCell=curr[bandStart-1];
			if(Shared.SIMD && simd.Vector.simd256) {
				for(int j=bandStart; j<=bandEnd; j++){
					final long maxDiagUp=curr[j];
					final long leftScore=leftCell+DEL_INCREMENT;
					leftCell=(maxDiagUp&SCORE_MASK)>=leftScore ? maxDiagUp : leftScore;
					curr[j]=leftCell;

					// Track best score in row
					final boolean better=((leftCell&SCORE_MASK)>maxScore);
					maxScore=better ? leftCell : maxScore;
					maxPos=better ? j : maxPos;
				}
			}else {
				for(int j=bandStart; j<=bandEnd; j++){
					final long maxDiagUp=curr[j];
					final long leftScore=leftCell+DEL_INCREMENT;
					leftCell=(maxDiagUp&SCORE_MASK)>=leftScore ? maxDiagUp : leftScore;
					curr[j]=leftCell;

					// Track best score in row
					final boolean better=((leftCell&SCORE_MASK)>maxScore);
					maxScore=better ? leftCell : maxScore;
					maxPos=better ? j : maxPos;
				}
			}
//			assert(!Shared.SIMD || maxPos==posFromSimd || 
//					((curr[maxPos])&SCORE_MASK)==((curr[posFromSimd])&SCORE_MASK)) : 
//						maxPos+", "+posFromSimd+", "+curr[maxPos]+", "+curr[posFromSimd];
			
			if(viz!=null) {viz.print(curr, bandStart, bandEnd, rLen);}
			mloops+=(bandEnd-bandStart+1);
			
			// Swap rows
			long[] temp=prev;
			prev=curr;
			curr=temp;
			prevBandEnd=bandEnd;
			ring.add(maxScore);
		}
		if(viz!=null) {viz.shutdown();}// Terminate visualizer
		if(GLOBAL) {maxPos=rLen;maxScore=prev[rLen-1]+DEL_INCREMENT;}//The last cell may be empty 
		loops.addAndGet(mloops);
		return postprocess(maxScore, maxPos, qLen, rLen, posVector);
	}
	
	/**
	 * Extracts alignment statistics from encoded score and calculates identity.
	 * Solves system of equations to determine match/substitution/indel counts.
	 * Handles global alignment adjustments and coordinate calculation.
	 *
	 * System of equations:
	 * 1. M + S + I = qLen
	 * 2. M + S + D = refAlnLength
	 * 3. Score = M - S - I - D
	 *
	 * @param maxScore Encoded score containing position and deletion information
	 * @param maxPos Ending position of optimal alignment
	 * @param qLen Query sequence length
	 * @param rLen Reference sequence length
	 * @param posVector Optional output array for coordinates and statistics
	 * @return Calculated identity score (matches / total aligned bases)
	 */
	private static float postprocess(long maxScore, int maxPos, int qLen, int rLen, int[] posVector) {
		// For conversion to global alignments
		if(GLOBAL && maxPos<rLen) {
			int dif=rLen-maxPos;
			maxPos+=dif;
			maxScore+=(dif*DEL_INCREMENT);
		}
		
		// Extract alignment information
		final int originPos=(int)(maxScore&POSITION_MASK);
		final int endPos=maxPos;

		// Calculate alignment statistics
		final int deletions=(int)((maxScore & DEL_MASK) >> POSITION_BITS);
		final int refAlnLength=(endPos-originPos);
		final int rawScore=(int)(maxScore >> SCORE_SHIFT);
		
		if(posVector!=null){
			posVector[0]=originPos;
			posVector[1]=endPos-1;
			if(posVector.length>2) {posVector[2]=rawScore;}
			if(posVector.length>3) {posVector[3]=deletions;}
		}
		
		// Solve the system of equations:
		// 1. M + S + I = qLen
		// 2. M + S + D = refAlnLength
		// 3. Score = M - S - I - D
		
		// Calculate operation counts
		final int insertions=Math.max(0, qLen+deletions-refAlnLength);
		final float matches=((rawScore+qLen+deletions)/2f);
		final float substitutions=Math.max(0, qLen-matches-insertions);
		final float identity=matches/(matches+substitutions+insertions+deletions);

		if(PRINT_OPS) {
			System.err.println("originPos="+originPos);
			System.err.println("endPos="+endPos);
			System.err.println("qLen="+qLen);
			System.err.println("matches="+matches);
			System.err.println("refAlnLength="+refAlnLength);
			System.err.println("rawScore="+rawScore);
			System.err.println("deletions="+deletions);
			System.err.println("matches="+matches);
			System.err.println("substitutions="+substitutions);
			System.err.println("insertions="+insertions);
			System.err.println("identity="+identity);
		}
		
		return identity;
	}

	/**
	 * Aligns query to a window of the reference sequence.
	 * Extracts specified region and performs alignment, then adjusts coordinates.
	 *
	 * @param query Query sequence
	 * @param ref Reference sequence
	 * @param posVector Output array for alignment coordinates
	 * @param refStart Reference window start position
	 * @param refEnd Reference window end position
	 * @return Identity score (0.0-1.0)
	 */
	public static final float alignStatic(final byte[] query, final byte[] ref, 
			final int[] posVector, int refStart, int refEnd) {
		refStart=Math.max(refStart, 0);
		refEnd=Math.min(refEnd, ref.length-1);
		final int rlen=refEnd-refStart+1;
		final byte[] region=(rlen==ref.length ? ref : Arrays.copyOfRange(ref, refStart, refEnd+1));
		if(region!=ref){Tools.toUpperCase(region);}
		final float id=alignStatic(query, region, posVector);
		if(posVector!=null) {
			assert(posVector[1]>=0) : id+", "+Arrays.toString(posVector)+", "+refStart;
			posVector[0]+=refStart;
			posVector[1]+=refStart;
		}
		return id;
	}

	private static AtomicLong loops=new AtomicLong(0);
	public long loops() {return loops.get();}
	public void setLoops(long x) {loops.set(x);}
	public static String output=null;

	/*--------------------------------------------------------------*/
	/*----------------          Constants           ----------------*/
	/*--------------------------------------------------------------*/

	// Bit field definitions
	private static final int POSITION_BITS=21;
	private static final int DEL_BITS=21;
	private static final int SCORE_SHIFT=POSITION_BITS+DEL_BITS;

	// Masks
	private static final long POSITION_MASK=(1L << POSITION_BITS)-1;
	private static final long DEL_MASK=((1L << DEL_BITS)-1) << POSITION_BITS;
	private static final long SCORE_MASK=~(POSITION_MASK | DEL_MASK);

	// Scoring constants
	private static final long MATCH=1L << SCORE_SHIFT;
	private static final long SUB=(-1L) << SCORE_SHIFT;
	private static final long INS=(-1L) << SCORE_SHIFT;
	private static final long DEL=(-1L) << SCORE_SHIFT;
	private static final long N_SCORE=0L;
	private static final long BAD=Long.MIN_VALUE/2;
	private static final long DEL_INCREMENT=DEL+(1L<<POSITION_BITS);

	// Run modes
	private static final boolean PRINT_OPS=false;
	public static final boolean GLOBAL=false;

}
