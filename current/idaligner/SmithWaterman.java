package idaligner;

import java.util.Arrays;
import shared.Tools;
import java.util.concurrent.atomic.AtomicLong;

/**
 * Smith-Waterman local sequence alignment algorithm.
 * Based on GlocalAligner but modified for local alignment by resetting negative scores to zero.
 * Finds optimal local alignment between two sequences.
 *
 * @author Brian Bushnell
 * @contributor Chloe (based on GlocalAligner.java)
 * @date September 26, 2025
 */
public class SmithWaterman implements IDAligner{

	/** Main() passes the args and class to Test to avoid redundant code */
	public static <C extends IDAligner> void main(String[] args) throws Exception {
	    StackTraceElement[] stackTrace = Thread.currentThread().getStackTrace();
		@SuppressWarnings("unchecked")
		Class<C> c=(Class<C>)Class.forName(stackTrace[(stackTrace.length<3 ? 1 : 2)].getClassName());
		Test.testAndPrint(c, args);
	}

	/*--------------------------------------------------------------*/
	/*----------------             Init             ----------------*/
	/*--------------------------------------------------------------*/

	public SmithWaterman() {}

	/*--------------------------------------------------------------*/
	/*----------------            Methods           ----------------*/
	/*--------------------------------------------------------------*/

	@Override
	public final String name() {return "SmithWaterman";}
	@Override
	public final float align(byte[] a, byte[] b) {return alignStatic(a, b, null);}
	@Override
	public final float align(byte[] a, byte[] b, int[] pos) {return alignStatic(a, b, pos);}
	@Override
	public final float align(byte[] a, byte[] b, int[] pos, int minScore) {return alignStatic(a, b, pos);}
	@Override
	public final float align(byte[] a, byte[] b, int[] pos, int rStart, int rStop) {return alignStatic(a, b, pos, rStart, rStop);}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * @param query Query sequence
	 * @param ref Reference sequence
	 * @param posVector Optional int[2] for returning the zero-based inclusive reference bounds of the optimal alignment.
	 * If the posVector is null, sequences may be swapped so that the query is shorter.
	 * @return Identity of the highest-scoring local alignment, or 0 with coordinates {0,-1} if none scores above zero.
	 */
	public static final float alignStatic(byte[] query, byte[] ref, int[] posVector) {
		// Swap to ensure query is not longer than ref
		if(posVector==null && query.length>ref.length) {
			byte[] temp=query;
			query=ref;
			ref=temp;
		}

		assert(ref.length<=POSITION_MASK) : "Ref is too long: "+ref.length+">"+POSITION_MASK;
		final int qLen=query.length;
		final int rLen=ref.length;
		long mloops=0;
		Visualizer viz=(output==null ? null : new Visualizer(output, POSITION_BITS, INS_BITS));

		// Create arrays for current and previous rows
		long[] prev=new long[rLen+1], curr=new long[rLen+1];

		{// Initialize first row - in Smith-Waterman, all initial scores are zero (no global alignment penalty)
			for(int j=0; j<=rLen; j++){prev[j]=INS_MASK|j;}//Zero score; a new alignment starts after this prefix.
		}

		// Track global maximum score and position for local alignment
		long globalMaxScore=INS_MASK;
		int globalMaxJ=0;

		// Fill alignment matrix
		for(int i=1; i<=qLen; i++){
			// Clear first column score - in Smith-Waterman, first column is zero (no global alignment penalty)
			curr[0]=INS_MASK;

			//Cache the query
			final byte q=query[i-1];

			for(int j=1; j<=rLen; j++){
				final byte r=ref[j-1];

				// Branchless score calculation
				final boolean isMatch=(q==r && q!='N');
				final boolean hasN=(q=='N' || r=='N');
				final long scoreAdd=isMatch ? MATCH : (hasN ? N_SCORE : SUB);

				// Read adjacent scores
				final long pj1=prev[j-1], pj=prev[j], cj1=curr[j-1];
				final long diagScore=pj1+scoreAdd;// Match/Sub
				final long upScore=pj+INS_INCREMENT;
				final long leftScore=cj1+DEL;

				// Compare packed cells: score first, then fewer insertions, then later reference start.
				final long maxDiagUp=Math.max(diagScore, upScore);
				final long maxThree=Math.max(maxDiagUp, leftScore);

				// KEY SMITH-WATERMAN MODIFICATION: Restart at this reference column if no positive score remains
				final long maxValue=Math.max(INS_MASK|j, maxThree);

				curr[j]=maxValue;

				// Track global maximum for local alignment
				if((maxValue&SCORE_MASK) > (globalMaxScore&SCORE_MASK)) {
					globalMaxScore=maxValue;
					globalMaxJ=j;
				}
			}
			if(viz!=null) {viz.print(curr, 1, rLen, rLen);}
			mloops+=rLen;

			// Swap rows
			long[] temp=prev;
			prev=curr;
			curr=temp;
		}
		if(viz!=null) {viz.shutdown();}
		loops.addAndGet(mloops);

		// For Smith-Waterman, use the global maximum found during computation
		return postprocess(globalMaxScore, globalMaxJ, posVector);
	}

	/**
	 * Use alignment information to calculate identity and starting coordinate.
	 * @param maxScore Packed cell containing the highest score found during alignment
	 * @param maxPos Exclusive reference end of the first cell to attain the highest score
	 * @param posVector Optional array for returning reference start/stop coordinates.
	 * @return Identity
	 */
	private static final float postprocess(long maxScore, int maxPos, int[] posVector) {
		// Extract alignment information
		final long bestScore=maxScore;
		final int originPos=(int)(bestScore&POSITION_MASK);
		final int endPos=maxPos;
		if(posVector!=null){
			posVector[0]=originPos;
			posVector[1]=endPos-1;
		}

		// Each alignment column either consumes a reference base or is an insertion in the query.
		final int insertions=(int)((INS_MASK-(bestScore & INS_MASK)) >> POSITION_BITS);
		final int refAlnLength=endPos-originPos;
		final int columns=refAlnLength+insertions;
		final int rawScore=(int)(bestScore >> SCORE_SHIFT);
		// A match scores +1, an N scores 0, and a substitution or gap scores -1.
		// Thus (columns+score)/2 counts matches, with half credit for N as before.
		final float matches=(columns+rawScore)*0.5f;
		final float identity=(columns==0 ? 0 : matches/columns);

		if(PRINT_OPS) {
			System.err.println("originPos="+originPos);
			System.err.println("endPos="+endPos);
			System.err.println("refAlnLength="+refAlnLength);
			System.err.println("rawScore="+rawScore);
			System.err.println("matches="+matches);
			System.err.println("insertions="+insertions);
			System.err.println("columns="+columns);
			System.err.println("identity="+identity);
		}

		return identity;
	}

	/**
	 * Lightweight wrapper for aligning to a window of the reference.
	 * @param query Query sequence
	 * @param ref Reference sequence
	 * @param posVector Optional int[2] for returning {rStart, rStop} of the optimal alignment.
	 * If the posVector is null, sequences may be swapped so that the query is shorter.
	 * @param refStart Alignment window start.
	 * @param refEnd Alignment window stop.
	 * @return Identity (0.0-1.0).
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
	private static final int INS_BITS=21;
	private static final int SCORE_SHIFT=POSITION_BITS+INS_BITS;

	// Masks
	private static final long POSITION_MASK=(1L << POSITION_BITS)-1;
	private static final long INS_MASK=((1L << INS_BITS)-1) << POSITION_BITS;//All ones represents zero insertions.
	private static final long SCORE_MASK=~(POSITION_MASK | INS_MASK);

	// Scoring constants
	private static final long MATCH=1L << SCORE_SHIFT;
	private static final long SUB=(-1L) << SCORE_SHIFT;
	private static final long INS=(-1L) << SCORE_SHIFT;
	private static final long DEL=(-1L) << SCORE_SHIFT;
	private static final long N_SCORE=0L;
	private static final long BAD=Long.MIN_VALUE/2;
	private static final long INS_INCREMENT=INS-(1L<<POSITION_BITS);

	// Run modes
	private static final boolean PRINT_OPS=false;
	public static boolean GLOBAL=false;

}
