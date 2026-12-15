package prot;

import java.util.Arrays;

/**
 * Stop-left greedy K4 island claiming on the bound PODSUM scoring surface.
 * Reference rows and encoded sequences are borrowed, never modified. Query preparation
 * owns all capacity growth; scoring an admitted candidate allocates no heap objects.
 *
 * Scores a query/reference pair by extending four-residue seed blocks from the
 * stop toward the start with the supplied PODSUM matrix and gap penalty.
 * A worker prepares the query once and borrows each reference row while scoring it.
 *
 * @author Brian Bushnell, Fischl
 */
public final class FamilyPseudoAlignment{

	private FamilyPseudoAlignment(){}

	/*--------------------------------------------------------------*/
	/*----------------            Scoring           ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Returns the largest stop-ending raw score, including the empty suffix at zero.
	 * Equal positive maxima retain the shortest suffix. Diagnostics in work describe
	 * this pair only and remain valid until the next invocation on that workspace.
	 * @param referenceEncoded Encoded reference residues
	 * @param referenceRow Reference K4 row sorted by key, with stop-nearest positions first within each key
	 * @param work Workspace already prepared for the query
	 * @return Nonnegative raw score of the best suffix
	 */
	public static int trimmedRaw(final byte[] referenceEncoded,final int[] referenceRow,
			final Workspace work){
		require(work!=null && work.matrix!=null && referenceEncoded!=null && referenceRow!=null,
			"Pseudo scoring requires a prepared query and borrowed reference sequence/K4 row");
		require(referenceEncoded.length>=2 && referenceEncoded.length<=65535,
			"Pseudo reference must contain dimer tokens and fit the K4 uint16 coordinate domain");
		for(int i=0;i<referenceEncoded.length;i++){
			require(standard(referenceEncoded[i]),"PODSUM pseudo scoring rejects invalid reference residues");
		}
		work.clearPair();
		final int n=work.queryTokens;
		Arrays.fill(work.seedDiagonal,0,n,UNSET);
		collectSeeds(referenceEncoded.length,referenceRow,work);
		work.blocksInitial=work.seedCount;work.noSeed=work.seedCount==0;
		if(work.seedCount==0){
			Arrays.fill(work.owners,0,n,referenceEncoded.length-1-n);
		}else{
			makeBlocks(work);
			chooseBoundaries(referenceEncoded,work);
			fillOwners(work);
		}
		long raw=0, best=0;
		int bestStart=n;
		for(int q=n-1;q>=0;q--){
			raw+=tokenScore(q,work.owners[q],referenceEncoded,work);
			if(q+1<n && work.owners[q]!=work.owners[q+1]){
				raw-=(long)work.gap*Math.abs(work.owners[q+1]-work.owners[q]);
			}
			if(raw>best){best=raw;bestStart=q;}
		}
		work.wholeRaw=Math.toIntExact(raw);
		work.trimmedStart=bestStart;
		work.trimmedRaw=Math.toIntExact(best);
		return work.trimmedRaw;
	}

	/** Merge sorted key runs, retaining their first (stop-nearest) occurrence only. */
	private static void collectSeeds(final int referenceLength,final int[] referenceRow,final Workspace work){
		assert(work.queryRow!=null) : "prepareQuery binds the immutable sorted K4 query row before scoring";
		int q=0,r=0;
		while(q<work.queryRowSize && r<referenceRow.length){
			final int qKey=work.queryRow[q]>>>16,rKey=referenceRow[r]>>>16;
			if(qKey<rKey){q=nextKey(work.queryRow,q,work.queryRowSize);}
			else if(qKey>rKey){r=nextKey(referenceRow,r,referenceRow.length);}
			else{
				final int qs=work.queryLength-(work.queryRow[q]&65535);
				final int rs=referenceLength-(referenceRow[r]&65535);
				require(qs>=0 && qs+3<=work.queryTokens && rs>=0 && rs+4<=referenceLength,
					"K4 seed coordinates must describe complete four-residue words");
				require(work.seedDiagonal[qs]==UNSET,
					"One query start emits one K4 key; competing keys cannot claim the same seed start");
				work.seedDiagonal[qs]=rs-qs;work.seedCount++;
				q=nextKey(work.queryRow,q,work.queryRowSize);
				r=nextKey(referenceRow,r,referenceRow.length);
			}
		}
	}

	/** Scatter by query start avoids comparison sorting and object blocks.
	 * Each initial block is [q,q+3). Merging consecutive equal diagonals preserves
	 * strictly increasing starts AND ends. Thus containment/equal spans cannot arise
	 * for this frozen K4 seed contract; those oracle counters are necessarily zero.
	 */
	private static void makeBlocks(final Workspace work){
		assert(work.seedCount>0) : "Only seeded pairs enter fixed-length K4 block construction";
		int count=0;
		for(int q=0;q<work.queryTokens;q++){
			final int diagonal=work.seedDiagonal[q];
			if(diagonal==UNSET){continue;}
			if(count>0 && work.diagonals[count-1]==diagonal){
				work.ends[count-1]=q+3;work.blocksMerged++;
			}else{
				work.starts[count]=q;work.ends[count]=q+3;work.diagonals[count]=diagonal;count++;
			}
		}
		for(int i=1;i<count;i++){
			assert(work.starts[i]>work.starts[i-1] && work.ends[i]>work.ends[i-1]) :
				"Unique fixed-width K4 starts and consecutive-only merging forbid containment/equal spans";
		}
		work.blockCount=count;
	}

	/** Greedy stop-left contests use running score differences; constant terms cancel.
	 * Gaps between consecutive blocks are disjoint; overlaps span at most two tokens.
	 * Consequently total contest work is linear in query length plus seed count.
	 */
	private static void chooseBoundaries(final byte[] reference,final Workspace work){
		assert(work.blockCount>0) : "A seeded pair retains at least one K4 block";
		for(int i=work.blockCount-2;i>=0;i--){
			final int originalLeft=Math.min(work.ends[i],work.starts[i+1]);
			final int originalRight=Math.max(work.ends[i],work.starts[i+1]);
			final int left=Math.max(0,originalLeft);
			int right=Math.min(work.queryTokens,originalRight);
			if(i+1<work.blockCount-1){
				final int previous=right;right=Math.min(right,work.boundaries[i+1]);
				if(right<previous){work.constrainedContests++;}
			}
			require(left<=right,"Stop-left pseudo boundaries must retain a nonempty inclusive contest domain");
			work.contestedGaps++;
			if(work.starts[i+1]<work.ends[i]){work.overlappedContests++;}
			int best=left;
			long running=0,bestScore=0;
			for(int boundary=left+1;boundary<=right;boundary++){
				final int q=boundary-1;
				running+=(long)tokenScore(q,work.diagonals[i],reference,work)-
					tokenScore(q,work.diagonals[i+1],reference,work);
				if(running>=bestScore){bestScore=running;best=boundary;}
			}
			if(best!=(left+right+1)/2){work.breakpointNotMidpoint++;}
			work.boundaries[i]=best;
		}
	}

	/** Fill the owned trace; zero-span middle blocks disappear before gap charging. */
	private static void fillOwners(final Workspace work){
		assert(work.blockCount>0) : "Owner composition requires the seeded block chain";
		for(int i=0;i<work.blockCount;i++){
			final int left=i==0 ? 0 : work.boundaries[i-1];
			final int right=i+1==work.blockCount ? work.queryTokens : work.boundaries[i];
			require(right>=left,"Pseudo owner boundaries must not cross");
			if(right==left && i>0 && i+1<work.blockCount){work.droppedSqueezed++;}
			Arrays.fill(work.owners,left,right,work.diagonals[i]);
		}
	}

	/** Outside-reference query tokens cost one gap; paired tokens use the bound alphabet. */
	private static int tokenScore(final int q,final int diagonal,final byte[] reference,final Workspace work){
		assert(q>=0 && q<work.queryTokens) : "K4 contests and owned suffixes stay inside query token bounds";
		final int r=q+diagonal;
		if(r<0 || r+1>=reference.length){return -work.gap;}
		final int symbol=work.matrix.mappedSymbol(20*reference[r]+reference[r+1]);
		return work.matrix.score(work.querySymbols[q],symbol);
	}

	private static int nextKey(final int[] row,final int start,final int limit){
		assert(start>=0 && start<limit && limit<=row.length) : "The sorted row merge advances only existing key runs";
		final int key=row[start]>>>16;
		int next=start+1;
		while(next<limit && (row[next]>>>16)==key){next++;}
		return next;
	}

	private static boolean standard(final byte residue){return residue>=0 && residue<20;}
	private static void require(final boolean valid,final String message){
		if(!valid){throw new IllegalArgumentException(message);}
	}

	/*--------------------------------------------------------------*/
	/*----------------          Worker State        ----------------*/
	/*--------------------------------------------------------------*/

	/** Reusable primitive scratch and last-pair diagnostics, owned by one query worker. */
	public static final class Workspace{
		/**
		 * Borrow a sorted K4 row until the next prepare call. This is the
		 * only growth point; candidate scoring never resizes or creates token objects.
		 * Encodes the overlapping query tokens and grows scratch for this query; the
		 * encoded query array is consumed during this call, not retained until the next.
		 * @param encoded Encoded query residues
		 * @param row K4 row sorted by key, with stop-nearest positions first within each key
		 * @param rowSize Number of live entries in the row
		 * @param scoring Dimer substitution matrix used for this query
		 * @param gapPenalty Positive cost of an unpaired query token or a one-residue diagonal shift
		 */
		public void prepareQuery(final byte[] encoded,final int[] row,final int rowSize,
				final DimerSubstitutionMatrix scoring,final int gapPenalty){
			require(encoded!=null && encoded.length>=2 && encoded.length<=65535 && row!=null &&
				rowSize>=0 && rowSize<=row.length && scoring!=null && gapPenalty>0,
				"Pseudo query requires dimer tokens, a bounded K4 row, scoring matrix and positive gap");
			final int needed=encoded.length-1;
			if(querySymbols.length<needed){
				final int capacity=Math.max(needed,querySymbols.length*2);
				querySymbols=new int[capacity];seedDiagonal=new int[capacity];
				starts=new int[capacity];ends=new int[capacity];diagonals=new int[capacity];
				boundaries=new int[capacity];owners=new int[capacity];
			}
			for(int i=0;i<encoded.length;i++){
				require(standard(encoded[i]),"PODSUM pseudo scoring rejects invalid query residues");
			}
			for(int i=0;i<needed;i++){querySymbols[i]=scoring.mappedSymbol(20*encoded[i]+encoded[i+1]);}
			queryLength=encoded.length;queryTokens=needed;queryRow=row;queryRowSize=rowSize;
			matrix=scoring;gap=gapPenalty;
		}

		private void clearPair(){
			assert(queryTokens>0) : "prepareQuery establishes the dimer token domain before pair diagnostics reset";
			wholeRaw=trimmedRaw=seedCount=blockCount=blocksMerged=0;
			blocksInitial=0;noSeed=false;
			droppedContained=droppedSqueezed=equalSpanDifferentDiagonal=0;
			contestedGaps=overlappedContests=constrainedContests=breakpointNotMidpoint=0;
			trimmedStart=queryTokens;
		}

		public int wholeRaw,trimmedRaw,trimmedStart,seedCount,blockCount,blocksMerged;
		public int blocksInitial;
		public boolean noSeed;
		public int droppedContained,droppedSqueezed,equalSpanDifferentDiagonal;
		public int contestedGaps,overlappedContests,constrainedContests,breakpointNotMidpoint;
		private int[] querySymbols=new int[128],seedDiagonal=new int[128];
		private int[] starts=new int[128],ends=new int[128],diagonals=new int[128];
		private int[] boundaries=new int[128],owners=new int[128];
		private int[] queryRow;
		private int queryRowSize,queryLength,queryTokens,gap;
		private DimerSubstitutionMatrix matrix;
	}

	private static final int UNSET=Integer.MIN_VALUE;
}
