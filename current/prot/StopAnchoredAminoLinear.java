package prot;

import java.util.Arrays;

/** Explicit opt-in stop-anchored protein scoring. Existing callers are untouched.
 * GLOCAL delegates to the historical query-global/reference-local aligner.
 * QUERY_SUFFIX consumes the entire family and a nonempty suffix of the query;
 * only the upstream query prefix is free. Internal and terminal gaps cost GAP.
 * Both encoded input arrays are borrowed read-only. Per-thread scratch is never
 * exposed; returned alignments and optional paths belong to the caller.
 * @author Keqing, Qiqi
 */
public final class StopAnchoredAminoLinear{

	private StopAnchoredAminoLinear(){}

	/** The no-mode API keeps the old scoring convention; suffix scoring is opt-in. */
	public static Score score(final ProteinSequence query, final ProteinSequence family){
		return score(query, family, Mode.GLOCAL, false);
	}

	/** Normalizes by the self score of the consumed query region, excluding a free
	 * prefix in QUERY_SUFFIX mode. Raw negative scores remain negative; no clipping
	 * or current family thresholds are applied. Nonpositive denominators fail. */
	public static Score score(final ProteinSequence query, final ProteinSequence family,
			final Mode mode, final boolean recordPath){
		require(query!=null && family!=null, "Scoring requires both query and family sequences");
		final AAAlignment a=align(query.enc, family.enc, mode, recordPath);
		int self=0;
		for(int i=a.qStart; i<=a.qStop; i++){self=Math.addExact(self, Blosum62.score(query.enc[i], query.enc[i]));}
		require(self>0, "Consumed query self score must be positive for a finite ratio: query="+query.id+" self="+self);
		return new Score(mode, a, self);
	}

	/** Defaults to exactly the existing glocal implementation, without a path. */
	public static AAAlignment align(final byte[] query, final byte[] family){
		return align(query, family, Mode.GLOCAL, false);
	}

	/** Encoded residues must be standard amino acids or the existing X code.
	 * Coordinates are zero-based inclusive in the original arrays. In suffix mode,
	 * family coverage is global and both right ends are consumed. "Anchored" does
	 * not require the last residues to be identical or forbid charged terminal gaps. */
	public static AAAlignment align(final byte[] query, final byte[] family,
			final Mode mode, final boolean recordPath){
		validate(query, "query"); validate(family, "family");
		require(mode!=null, "Alignment mode must be explicit or use the default overload");
		if(mode==Mode.GLOCAL){return GlocalAminoLinear.align(query, family, recordPath);}
		final int m=query.length, n=family.length, stride=Math.addExact(n, 1);
		final int cells=Math.multiplyExact(Math.addExact(m, 1), stride);
		// BLOSUM62 has maximum11; a whole path has at most m+n columns. Leave
		// headroom for recurrence arithmetic instead of silently overflowing scores.
		require(11L*(m+(long)n)<Integer.MAX_VALUE/2, "Alignment dimensions exceed safe integer-score bounds");
		final Scratch s=SCRATCH.get(); s.ensure(cells);
		fill(query, family, s.matrix, stride);
		return trace(query, family, s.matrix, stride, recordPath);
	}

	/** Same linear recurrence as GlocalAminoLinear, with reversed free-end policy:
	 * H[0,j]=-j*GAP consumes the family prefix; H[i,0]=0 skips query prefix.
	 * The endpoint is H[m,n], never the best internal column or a zero reset. */
	private static void fill(final byte[] q, final byte[] t, final int[] h, final int stride){
		assert(stride==t.length+1 && h.length>=(long)(q.length+1)*stride) : "Scratch must fit every traceback cell";
		for(int j=0; j<=t.length; j++){h[j]=-j*GAP;}
		for(int i=1; i<=q.length; i++){
			final int current=i*stride, previous=current-stride;
			final int[] scores=GlocalAminoScoreOnly.ROWS[q[i-1]];
			int diagonal=h[previous], left=0; h[current]=0;
			for(int j=1; j<=t.length; j++){
				final int above=h[previous+j];
				int best=diagonal+scores[t[j-1]];
				final int up=above-GAP, across=left-GAP;
				if(up>best){best=up;} if(across>best){best=across;}
				h[current+j]=best; diagonal=above; left=best;
			}
		}
	}

	/** Deterministic ties are diagonal, query insertion, then family insertion.
	 * Stop at family column0: remaining query prefix is outside the alignment. */
	private static AAAlignment trace(final byte[] q, final byte[] t, final int[] h,
			final int stride, final boolean recordPath){
		int i=q.length, j=t.length, identical=0, mismatch=0, gaps=0, columns=0, traceScore=0;
		final int best=h[i*stride+j];
		boolean queryGap=false, familyGap=false;
		final byte[] ops=recordPath ? new byte[Math.addExact(q.length, t.length)] : null;
		int op=ops==null ? 0 : ops.length;
		while(j>0){
			if(i>0 && h[i*stride+j]==h[(i-1)*stride+j-1]+Blosum62.score(q[i-1], t[j-1])){
				if(q[i-1]==t[j-1] && Blosum62.isStandard(q[i-1])){identical++;}else{mismatch++;}
				traceScore+=Blosum62.score(q[i-1], t[j-1]); columns++;
				queryGap=familyGap=false; if(ops!=null){ops[--op]='m';} i--; j--;
			}else if(i>0 && h[i*stride+j]==h[(i-1)*stride+j]-GAP){
				if(!familyGap){gaps++;} familyGap=true; queryGap=false;
				traceScore-=GAP; columns++; if(ops!=null){ops[--op]='I';} i--;
			}else{
				assert(h[i*stride+j]==h[i*stride+j-1]-GAP) : "Suffix traceback must reproduce a recorded predecessor at "+i+","+j;
				if(!queryGap){gaps++;} queryGap=true; familyGap=false;
				traceScore-=GAP; columns++; if(ops!=null){ops[--op]='D';} j--;
			}
		}
		// With BLOSUM62 minimum -4 and GAP=4, a terminal diagonal is never worse
		// than deleting the entire family; diagonal-first ties consume query data.
		require(i<q.length, "A scored suffix must consume query residues; check BLOSUM/gap policy if this fails");
		assert(traceScore==best && columns>=t.length && identical+mismatch<=columns) :
			"Free prefix contributes zero; consumed columns must reconstruct the endpoint score and whole family";
		return new AAAlignment(best, i, q.length-1, 0, t.length-1, identical, mismatch, gaps, columns,
			ops==null ? null : Arrays.copyOfRange(ops, op, ops.length));
	}

	private static void validate(final byte[] sequence, final String role){
		require(sequence!=null && sequence.length>0, "Nonempty encoded "+role+" required");
		for(int i=0; i<sequence.length; i++){
			final byte residue=sequence[i];
			require(Blosum62.isStandard(residue) || residue==Blosum62.X_CODE,
				"Invalid encoded "+role+" residue at "+i+": "+residue);
		}
	}
	private static void require(final boolean ok, final String why){if(!ok){throw new IllegalArgumentException(why);}}

	public enum Mode{GLOCAL, QUERY_SUFFIX}

	/** Explicit token-space QUERY_SUFFIX scorer; never selected by the residue APIs above.
	 * A worker owns an immutable table copy and reusable scratch and is single-threaded.
	 * Every optimum contains at least one paired symbol, even for wholly negative tables.
	 */
	public static final class SymbolWorker{
		public SymbolWorker(int[][] table, int gap_){
			require(table!=null && table.length>0 && table.length<=400 && gap_>0,
				"Symbol scoring needs a square alphabet of1..400 symbols and positive linear gap");
			gap=gap_;alphabetSize=table.length;
			scores=new int[alphabetSize][];
			long bound=gap;
			for(int i=0; i<alphabetSize; i++){
				require(table[i]!=null && table[i].length==alphabetSize, "Symbol score table must be square");
				scores[i]=table[i].clone();
				for(int value:scores[i]){bound=Math.max(bound, Math.abs((long)value));}
			}
			maxMagnitude=bound;
		}

		/** The encoded interval's arrays are borrowed read-only; result coordinates are SYMBOLS.
		 * Both intervals use the full 400-symbol alphabet. Start and end indices are inclusive
		 * and relative to the first dimer of each interval. */
		public SymbolAlignment align(OverlappingDimerSequence query, OverlappingDimerSequence reference, boolean recordPath){
			require(query!=null && reference!=null && alphabetSize==400, "Dimer intervals require a400-symbol worker");
			return align(query.symbols, reference.symbols, recordPath);
		}

		/** Whole reference versus query suffix, both right ends consumed, no score-zero reset.
		 * Empty input has explicit INPUT_TOO_SHORT state; invalid codes always fail.
		 * Inputs remain caller-owned and must not change during this call.
		 */
		public SymbolAlignment align(char[] query, char[] reference, boolean recordPath){
			validate(query);validate(reference);
			return alignSymbols(query, query.length, reference, reference.length, recordPath);
		}

		/** Unsigned packed classes. Widen once into reused scratch, then use the identical kernel.
		 * No residue interpretation or sentinel codes; all 256 byte values can be symbols
		 * when the matrix has 256 classes. The char-array overload uses the same kernel.
		 */
		public SymbolAlignment align(byte[] query, byte[] reference, boolean recordPath){
			require(alphabetSize<=256 && query!=null && reference!=null, "Byte alignment needs explicit arrays and at most256 classes");
			if(byteQuery.length<query.length){byteQuery=new char[query.length];}
			if(byteReference.length<reference.length){byteReference=new char[reference.length];}
			widen(query, byteQuery);widen(reference, byteReference);
			return alignSymbols(byteQuery, query.length, byteReference, reference.length, recordPath);
		}
		private void widen(byte[] input, char[] output){
			for(int i=0; i<input.length; i++){
				final int symbol=input[i]&255;
				require(symbol<alphabetSize, "Unsigned byte class exceeds the supplied scoring alphabet");
				output[i]=(char)symbol;
			}
		}
		private SymbolAlignment alignSymbols(char[] query, int m, char[] reference, int n, boolean recordPath){
			if(m==0 || n==0){return new SymbolAlignment(gap, alphabetSize);}
			require(maxMagnitude*(m+(long)n)<Integer.MAX_VALUE,
				"Symbol path and self scores must fit signed int without overflow");
			final int stride=Math.addExact(n, 1), cells=Math.multiplyExact(Math.addExact(m, 1), stride);
			if(matrix.length<cells){matrix=new int[cells];}
			fillSymbols(query, m, reference, n, stride);
			return traceSymbols(query, m, reference, n, stride, recordPath);
		}

		/** P[i,j] is the optimum ALREADY containing a pair. Before the first pair,
		 * U[i,j]=-j*gap: any query prefix is free and reference prefix gaps cost.
		 * Query-only moves before the first pair cannot improve U with positive gap.
		 * P's row0/column0 are unreachable and NEVER read. Entry U->P is explicit,
		 * so a better unpaired optimum cannot hide the best eligible negative path.
		 */
		private void fillSymbols(char[] q, int m, char[] r, int n, int stride){
			for(int i=1; i<=m; i++){
				final int current=i*stride, previous=current-stride;
				final int[] row=scores[q[i-1]];
				for(int j=1; j<=n; j++){
					final int emission=row[r[j-1]];
					int best=-(j-1)*gap+emission;
					if(i>1 && j>1){best=Math.max(best, matrix[previous+j-1]+emission);}
					if(i>1){best=Math.max(best, matrix[previous+j]-gap);}
					if(j>1){best=Math.max(best, matrix[current+j-1]-gap);}
					matrix[current+j]=best;
				}
			}
		}

		/** Tie order: eligible diagonal, first-pair diagonal, I, D. Prefix D columns
		 * precede the first pair and are charged; the remaining query prefix is free.
		 */
		private SymbolAlignment traceSymbols(char[] q, int m, char[] r, int n, int stride, boolean recordPath){
			int i=m, j=n, paired=0, equal=0, columns=0, gaps=0, reconstructed=0;
			final int best=matrix[i*stride+j];
			final byte[] ops=recordPath ? new byte[Math.addExact(i, j)] : null;
			int op=ops==null ? 0 : ops.length;
			byte previous=0;
			while(i>0 && j>0){
				final int value=matrix[i*stride+j], emission=scores[q[i-1]][r[j-1]];
				final boolean eligibleDiagonal=i>1 && j>1 && value==matrix[(i-1)*stride+j-1]+emission;
				final boolean firstPair=value==-(j-1)*gap+emission;
				if(eligibleDiagonal || firstPair){
					paired++;if(q[i-1]==r[j-1]){equal++;}
					columns++;reconstructed+=emission;previous='m';
					if(ops!=null){ops[--op]='m';} i--;j--;
					if(!eligibleDiagonal){
						if(j>0){gaps++;columns+=j;reconstructed-=j*gap;}
						while(j>0){if(ops!=null){ops[--op]='D';} j--;}
						break;
					}
				}else if(i>1 && value==matrix[(i-1)*stride+j]-gap){
					if(previous!='I'){gaps++;} previous='I';columns++;reconstructed-=gap;
					if(ops!=null){ops[--op]='I';} i--;
				}else{
					require(j>1 && value==matrix[i*stride+j-1]-gap, "Symbol traceback must reproduce an eligible predecessor");
					if(previous!='D'){gaps++;} previous='D';columns++;reconstructed-=gap;
					if(ops!=null){ops[--op]='D';} j--;
				}
			}
			require(paired>0 && j==0 && i<m && reconstructed==best,
				"Eligible suffix traceback must contain a pair, consume reference and reconstruct signed score");
			int self=0;
			for(int k=i; k<m; k++){self+=scores[q[k]][q[k]];}
			return new SymbolAlignment(best, i, m-1, n-1, paired, equal, gaps, columns, self, gap, alphabetSize,
				ops==null ? null : Arrays.copyOfRange(ops, op, ops.length));
		}

		private void validate(char[] sequence){
			require(sequence!=null, "Symbol alignment requires explicit input arrays");
			for(char symbol:sequence){require(symbol<alphabetSize, "Encoded symbol exceeds the supplied scoring alphabet");}
		}
		public final int gap, alphabetSize;
		private final long maxMagnitude;
		private final int[][] scores;
		private int[] matrix=new int[0];
		private char[] byteQuery=new char[0], byteReference=new char[0];
	}

	/** All coordinates, identities and columns here refer to TOKENS, not residues.
	 * No BLOSUM bitscore/E-value or calibrated family-acceptance API is provided.
	 * INPUT_TOO_SHORT numeric fields are inactive and have no score interpretation.
	 */
	public static final class SymbolAlignment{
		private SymbolAlignment(int gap_, int alphabet_){
			state=State.INPUT_TOO_SHORT;rawScore=pairedSymbols=equalSymbols=gapRuns=columns=querySelfScore=0;
			queryStart=queryEnd=referenceStart=referenceEnd=-1;gap=gap_;alphabetSize=alphabet_;path=null;
		}
		private SymbolAlignment(int raw_, int start_, int end_, int refEnd_, int paired_, int equal_,
				int gaps_, int columns_, int self_, int gap_, int alphabet_, byte[] path_){
			state=State.ALIGNED;rawScore=raw_;queryStart=start_;queryEnd=end_;referenceStart=0;referenceEnd=refEnd_;
			pairedSymbols=paired_;equalSymbols=equal_;gapRuns=gaps_;columns=columns_;querySelfScore=self_;
			gap=gap_;alphabetSize=alphabet_;path=path_;
		}
		public boolean normalizationAvailable(){return state==State.ALIGNED && querySelfScore>0;}
		/** Signed, unclamped ratio; arbitrary substitution tables can produce ratios greater than 1.
		 * The denominator is the self score of the consumed query suffix. A substitution
		 * against another symbol can score higher than a self match.
		 * @throws IllegalStateException if there is no alignment or the self score is nonpositive */
		public double scoreRatio(){
			if(!normalizationAvailable()){throw new IllegalStateException("Positive consumed-query self score required for normalization");}
			return rawScore/(double)querySelfScore;
		}
		public enum State{ALIGNED, INPUT_TOO_SHORT}
		public final State state;
		public final int rawScore, queryStart, queryEnd, referenceStart, referenceEnd;
		public final int pairedSymbols, equalSymbols, gapRuns, columns, querySelfScore, gap, alphabetSize;
		/** Optional caller-owned token path in left-to-right order. */
		public final byte[] path;
	}

	/** Values retain the mode that produced them; do not mix with old calibrated
	 * cutoffs. QUERY_SUFFIX requires its own measured acceptance policy. */
	public static final class Score{
		private Score(final Mode mode_, final AAAlignment alignment_, final int self_){
			mode=mode_; alignment=alignment_; querySelfScore=self_;
			identityPct=alignment.pident(); scoreRatio=alignment.rawScore/(double)self_;
			require(Double.isFinite(identityPct) && identityPct>=0 && identityPct<=100 && Double.isFinite(scoreRatio),
				"Alignment API must return finite metrics in the stated coordinates");
		}
		public final Mode mode;
		public final AAAlignment alignment;
		public final int querySelfScore;
		public final double identityPct, scoreRatio;
	}
	private static final class Scratch{
		void ensure(final int cells){assert(cells>0) : "A nonempty DP matrix must contain cells"; if(matrix.length<cells){matrix=new int[cells];}}
		int[] matrix=new int[0];
	}
	public static final int GAP=GlocalAminoScoreOnly.GAP;
	private static final ThreadLocal<Scratch> SCRATCH=ThreadLocal.withInitial(Scratch::new);
}
