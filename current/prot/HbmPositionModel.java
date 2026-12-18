package prot;

import java.util.Arrays;

/** Immutable position scores; integer DP uses selected score units times64.
 * Derived legacy profiles retain BLOSUM62 units and the historical gap cost.
 */
public final class HbmPositionModel {
	public static final int SCALE=64, GAP=GlocalAminoLinear.GAP*SCALE;
	private final int[][] scores;
	private final int length;
	private final byte[] consensus;
	private final int gap;
	private HbmPositionModel(int[][] scores_){
		this(scores_,null);
	}
	private HbmPositionModel(int[][] scores_,byte[] consensus_){
		this(scores_,consensus_,GAP);
	}
	private HbmPositionModel(int[][] scores_,byte[] consensus_,int gap_){
		if(gap_<1 || gap_>6400){throw new IllegalArgumentException("Gap exceeds bounded fixed-point DP range");}
		gap=gap_;
		if(scores_.length!=22 || scores_[0].length<1){throw new IllegalArgumentException("Position matrix must have 22 rows and nonzero length");}
		length=scores_[0].length; scores=new int[22][];
		if(consensus_!=null && consensus_.length!=length){throw new IllegalArgumentException("Profile consensus length differs from score columns");}
		consensus=consensus_==null ? null : consensus_.clone();
		for(int a=0; a<22; a++){
			if(scores_[a].length!=length){throw new IllegalArgumentException("Ragged position matrix");}
			if(a!=20){for(int value : scores_[a]){if(value< -6400 || value>6400){throw new IllegalArgumentException("Position score exceeds DP bound");}}}
			scores[a]=scores_[a].clone();
		}
	}
	/** Derives detached score tables; neither graphs nor their arrays escape this call. */
	static HbmPositionModel[] derive(AAGraph[] graphs,String kind,double beta,boolean clip){
		return derive(graphs,kind,beta,clip,-4);
	}
	/** The floor is in half-bit score units before fixed-point rounding; the ceiling remains 11. */
	static HbmPositionModel[] derive(AAGraph[] graphs,String kind,double beta,boolean clip,double clipMin){
		validateFloor(clipMin);
		if(!kind.equals("expected") && !kind.equals("logodds") && !kind.equals("consensus")){throw new IllegalArgumentException("Unknown position score kind: "+kind);}
		if(!(beta>0 && beta<1)){throw new IllegalArgumentException("Smoothing mixture must be in (0,1)");}
		final double[] background=backgroundProbabilities(graphs);
		final HbmPositionModel[] models=new HbmPositionModel[graphs.length];
		for(int i=0; i<graphs.length; i++){models[i]=deriveOne(graphs[i],kind,beta,clip,background,clipMin);}
		return models;
	}
	/** Fresh global-background vector, using exactly the original assay's REF-count rule. */
	static double[] backgroundProbabilities(AAGraph[] graphs){
		final double[] background=new double[20]; double total=20;
		Arrays.fill(background,1);//Finite background even if a training alphabet omits a residue.
		for(AAGraph g : graphs){for(AAGraphNode node : g.ref){for(int a=0; a<20; a++){background[a]+=node.count[a]; total+=node.count[a];}}}
		for(int a=0; a<20; a++){background[a]/=total;}
		return background;
	}
	static HbmPositionModel deriveOne(AAGraph graph,String kind,double beta,boolean clip,double[] background){
		return deriveOne(graph,kind,beta,clip,background,-4);
	}
	public static HbmPositionModel deriveOne(AAGraph graph,String kind,double beta,boolean clip,double[] background,double clipMin){
		final int[][] counts=new int[graph.ref.length][];
		for(int j=0; j<counts.length; j++){counts[j]=graph.ref[j].count;}
		return deriveColumns(graph.pivot,counts,kind,beta,clip,background,clipMin);
	}
	/** Carries selected counts once; it never adds another scaffold observation. */
	static HbmPositionModel deriveTraversal(AAGraph.Traversal traversal,double[] background){
		final int[][] counts=new int[traversal.length()][22];
		for(int j=0; j<counts.length; j++){for(int a=0; a<22; a++){counts[j][a]=traversal.count(j,a);}}
		return deriveColumns(traversal.consensus(),counts,"logodds",0.01,true,background,-4);
	}
	private static HbmPositionModel deriveColumns(byte[] pivot,int[][] counts,String kind,double beta,boolean clip,double[] background,double clipMin){
		validateFloor(clipMin);
		if(!(beta>0 && beta<1) || (!kind.equals("expected") && !kind.equals("logodds") && !kind.equals("consensus"))){throw new IllegalArgumentException("Invalid profile kind or smoothing mixture");}
		if(background.length!=20){throw new IllegalArgumentException("Profile background needs 20 real-residue probabilities");}
		double sum=0;
		for(double p : background){if(!(p>0 && p<=1) || !Double.isFinite(p)){throw new IllegalArgumentException("Invalid background probability: "+p);}sum+=p;}
		if(Math.abs(sum-1)>1e-9){throw new IllegalArgumentException("Profile background probabilities must sum to one: "+sum);}
		assert(pivot.length==counts.length) : "Derived emission columns must share the pivot coordinate frame";
		final int[][] table=new int[22][counts.length];
		Arrays.fill(table[20],Integer.MIN_VALUE/4);//Encoded stop is not a query residue.
		for(int j=0; j<counts.length; j++){
			long count=0; for(int a=0; a<20; a++){count+=counts[j][a];}
			for(int a=0; a<22; a++){
				if(a==20){continue;}
				double value=0;
				if(kind.equals("consensus")){value=Blosum62.score((byte)a,pivot[j]);}
				else if(kind.equals("expected")){
					for(int b=0; b<20; b++){
						final double p=count==0 ? background[b] : counts[j][b]/(double)count;
						value+=p*Blosum62.score((byte)a,(byte)b);
					}
				}else if(a!=Blosum62.X_CODE){
					final double p=count==0 ? background[a] : counts[j][a]/(double)count;
					value=2*Math.log(((1-beta)*p+beta*background[a])/background[a])/Math.log(2);
					if(clip){value=Math.max(clipMin,Math.min(11,value));}
				}
				if(!Double.isFinite(value) || Math.abs(value)>100){throw new IllegalArgumentException("Invalid position score: "+value);}
				table[a][j]=(int)Math.round(SCALE*value);
			}
		}
		return new HbmPositionModel(table,pivot);
	}
	/** Fails before graph accumulation if scores belong to a different reference frame. */
	void requireConsensus(byte[] expected){
		if(consensus==null || !Arrays.equals(consensus,expected)){throw new IllegalArgumentException("Position profile is not bound to the supplied consensus");}
	}
	/** Adds neutral background columns for the consensus-growth pass, matching an X-padded pivot. */
	HbmPositionModel padded(int pad){
		if(pad<0 || (long)length+2L*pad>Integer.MAX_VALUE-8 || consensus==null){throw new IllegalArgumentException("Invalid padding or unbound profile");}
		if(pad==0){return this;}
		final int n=length+2*pad;
		final byte[] pivot=new byte[n]; Arrays.fill(pivot,Blosum62.X_CODE);
		System.arraycopy(consensus,0,pivot,pad,length);
		final int[][] table=new int[22][n]; Arrays.fill(table[20],Integer.MIN_VALUE/4);
		for(int a=0; a<22; a++){System.arraycopy(scores[a],0,table[a],pad,length);}
		return new HbmPositionModel(table,pivot,gap);
	}
	private static void validateFloor(double clipMin){
		if(!Double.isFinite(clipMin) || clipMin< -100 || clipMin>0){
			throw new IllegalArgumentException("clipmin must be finite and in [-100,0] to preserve the bounded DP score range: "+clipMin);
		}
	}
	/** Fixture factory copies every row, preserving the model's immutability. */
	public static HbmPositionModel fromScores(int[][] table){return new HbmPositionModel(table);}
	/** Direct BLOSUM62 consensus scorer, matching deriveOne(..., "consensus", ...). */
	public static HbmPositionModel fromConsensus(byte[] consensus){
		return fromConsensus(consensus,ProteinSubstitutionMatrix.BLOSUM62);
	}
	/** Direct consensus scores with an explicit immutable substitution/gap binding. */
	public static HbmPositionModel fromConsensus(byte[] consensus,ProteinSubstitutionMatrix matrix){
		if(matrix==null){throw new IllegalArgumentException("Consensus model requires a substitution matrix");}
		final int[][] table=consensusTable(consensus,matrix);
		return new HbmPositionModel(table,consensus,matrix.linearGap*SCALE);
	}
	public int scoreAt(byte aa,int position){return scores[aa][position];}
	public int length(){return length;}
	/** Fixed-point penalty in the same units as scoreAt and alignment scores. */
	public int gapPenalty(){return gap;}
	private static int[][] consensusTable(byte[] consensus,ProteinSubstitutionMatrix matrix){
		if(consensus==null || consensus.length<1){throw new IllegalArgumentException("Consensus profile needs at least one residue");}
		final int[][] table=new int[22][consensus.length];
		fillConsensus(table,consensus,matrix);
		return table;
	}
	private static void fillConsensus(int[][] table,byte[] consensus,ProteinSubstitutionMatrix matrix){
		assert(table.length==22) : "Consensus scorers use the full 22-symbol encoded amino-acid alphabet";
		Arrays.fill(table[20], 0, consensus.length, Integer.MIN_VALUE/4);
		for(int j=0; j<consensus.length; j++){
			final byte pivot=consensus[j];
			if(pivot<0 || pivot>21 || pivot==20){throw new IllegalArgumentException("Invalid consensus residue: "+pivot);}
			for(int a=0; a<22; a++){
				if(a!=20){table[a][j]=SCALE*matrix.score((byte)a,pivot);}
			}
		}
	}
	private static final class Scratch{
		int[] matrix=new int[0];
		int[] scoreRow=new int[0];
		int[] bandStarts=new int[0],bandEnds=new int[0],bandRowBases=new int[0];
		void ensure(int n){if(matrix.length<n){matrix=new int[n];}}
		void ensureScoreRow(int n){if(scoreRow.length<n){scoreRow=new int[n];}}
		void ensureBandRows(int n){if(bandStarts.length<n){bandStarts=new int[n];bandEnds=new int[n];bandRowBases=new int[n];}}
	}
	private static final ThreadLocal<Scratch> SCRATCH=ThreadLocal.withInitial(Scratch::new);
	/** Same optimum as the default dense align(query,false), without retaining traceback cells.
	 * The instance gap is required: fromConsensus may bind a custom matrix's gap.
	 * Input limits remain identical to align so every ranked query can be recorded.
	 */
	public int score(byte[] query){
		final int m=query.length,n=length,stride=n+1;
		if(m<1 || (long)(m+1)*stride>Integer.MAX_VALUE-8 || ((long)m+n)*6400>Integer.MAX_VALUE/2){
			throw new IllegalArgumentException("Empty/oversized profile alignment: "+m+" x "+n);
		}
		final Scratch scratch=SCRATCH.get();scratch.ensureScoreRow(stride);
		final int[] h=scratch.scoreRow;
		assert(h.length>=stride) : "Score recurrence needs one cell per profile column plus the same gap boundary as align";
		Arrays.fill(h,0,stride,0);
		for(int i=1;i<=m;i++){
			final byte a=query[i-1];
			if(a<0 || a>21 || a==20){throw new IllegalArgumentException("Invalid encoded query residue: "+a);}
			final int[] row=scores[a];
			int diag=h[0],left=h[0]=-i*gap;
			for(int j=1;j<=n;j++){
				final int up=h[j];
				int value=diag+row[j-1];
				final int u=up-gap;if(u>value){value=u;}
				final int l=left-gap;if(l>value){value=l;}
				h[j]=value;left=value;diag=up;
			}
		}
		// Exclude column zero exactly as the full-matrix endpoint scan does.
		int best=h[1];
		for(int j=2;j<=n;j++){if(h[j]>best){best=h[j];}}
		return best;
	}
	/** Same glocal recurrence, end scan and tie order as GlocalAminoLinear; only emissions differ. */
	public Result align(byte[] query,boolean record){
		return align(query,record,0);
	}
	/**
	 * Fixed length-ratio band, as a fraction of the model width; zero/one select dense alignment.
	 * The caller owns this policy; ordinary consensus construction keeps the dense overload.
	 *
	 * Values strictly between zero and one reject disconnected rows.
	 */
	public Result align(byte[] query,boolean record,double bandFraction){
		return align(query,record,scores,length,gap,bandFraction);
	}
	private static Result align(byte[] query,boolean record,int[][] scores,int length,int gap,double bandFraction){
		if(!Double.isFinite(bandFraction) || bandFraction<0 || bandFraction>1){
			throw new IllegalArgumentException("HBM band fraction must be finite and in [0,1]");
		}
		final int m=query.length,n=length,stride=n+1;
		if(m<1 || (long)(m+1)*stride>Integer.MAX_VALUE-8 || ((long)m+n)*6400>Integer.MAX_VALUE/2){
			throw new IllegalArgumentException("Empty/oversized profile alignment: "+m+" x "+n);
		}
		if(bandFraction>0 && bandFraction<1){
			return alignCompactBand(query,record,scores,n,gap,bandFraction);
		}
		final Scratch scratch=SCRATCH.get(); scratch.ensure((m+1)*stride);
		final int[] h=scratch.matrix;
		Arrays.fill(h,0,stride,0);
		for(int i=1; i<=m; i++){
			final byte a=query[i-1];
			if(a<0 || a>21 || a==20){throw new IllegalArgumentException("Invalid encoded query residue: "+a);}
			final int[] row=scores[a];
			final int cur=i*stride,prev=cur-stride;
			h[cur]=-i*gap;
			int diag=h[prev],left=h[cur];
			for(int j=1; j<=n; j++){
				final int up=h[prev+j];
				int value=diag+row[j-1];
				final int u=up-gap; if(u>value){value=u;}
				final int l=left-gap; if(l>value){value=l;}
				h[cur+j]=value; left=value; diag=up;
			}
		}
		int bestJ=1,best=h[m*stride+1];
		for(int j=2; j<=n; j++){if(h[m*stride+j]>best){best=h[m*stride+j];bestJ=j;}}
		//TODO: Probable bug - an all-insertion optimum consumes no reference but start/end
		//still describe one column; sufficiently low custom gap penalties can permit this.
		int i=m,j=bestJ,start=bestJ-1;
		final byte[] ops=record ? new byte[m+n] : null; int at=record ? ops.length : 0;
		while(i>0){
			if(j>0 && h[i*stride+j]==h[(i-1)*stride+j-1]+scores[query[i-1]][j-1]){
				start=j-1; if(record){ops[--at]='m';} i--; j--;
			}else if(h[i*stride+j]==h[(i-1)*stride+j]-gap){
				if(record){ops[--at]='I';} i--;
			}else{
				if(j<1 || h[i*stride+j]!=h[i*stride+j-1]-gap){throw new AssertionError("Profile traceback has no valid predecessor");}
				start=j-1; if(record){ops[--at]='D';} j--;
			}
		}
		return new Result(best,start,bestJ-1,record ? Arrays.copyOfRange(ops,at,ops.length) : null);
	}
	/**
	 * Stores each active band row, its left boundary and the right padding needed
	 * by the next row. Column coordinates remain model-relative. The padding is
	 * unreachable, so the fill loop needs no membership test per cell.
	 *
	 * The scratch is thread-local.
	 */
	private static Result alignCompactBand(byte[] query,boolean record,int[][] scores,int n,int gap,double fraction){
		final int m=query.length;
		if(((long)m+n)*6400>=Integer.MAX_VALUE/4){throw new IllegalArgumentException("Banded alignment score range is too large");}
		final Scratch scratch=SCRATCH.get();scratch.ensureBandRows(m+1);
		final int[] starts=scratch.bandStarts,ends=scratch.bandEnds,bases=scratch.bandRowBases;
		starts[0]=1;ends[0]=n;
		final int width=Math.max(1,(int)Math.ceil(n*fraction)),leftWidth=(width-1)/2;
		for(int i=1;i<=m;i++){
			final int center=Math.max(1,(int)(((long)i*n+m/2)/m));
			starts[i]=Math.max(1,center-leftWidth);ends[i]=Math.min(n,center+width-leftWidth-1);
			if(starts[i]>ends[i-1]+1){throw new IllegalArgumentException("HBM band is too narrow to connect adjacent rows");}
			assert(starts[i]>=starts[i-1]) : "Fixed length-ratio bands move monotonically; compact predecessor padding relies on that geometry";
		}
		long cells=0;
		for(int i=0;i<=m;i++){
			final int low=i==0?starts[1]-1:starts[i]-1;
			final int high=i==0?ends[1]:Math.max(ends[i],i<m?ends[i+1]:ends[i]);
			bases[i]=(int)cells-low;
			cells+=high-low+1L;
			if(cells>Integer.MAX_VALUE-8){throw new IllegalArgumentException("Compact HBM traceback exceeds array capacity");}
		}
		assert(cells<=(m+1L)*(n+1L)) : "Every stored row is a subset of the original DP grid, including boundaries";
		scratch.ensure((int)cells);
		final int[] h=scratch.matrix;
		Arrays.fill(h,0,ends[1]-starts[1]+2,0);
		final int impossible=Integer.MIN_VALUE/2;
		for(int i=1;i<=m;i++){
			final byte a=query[i-1];
			if(a<0 || a>21 || a==20){throw new IllegalArgumentException("Invalid encoded query residue: "+a);}
			final int[] row=scores[a];
			final int cur=bases[i],prev=bases[i-1],lo=starts[i],hi=ends[i];
			h[cur+lo-1]=lo==1?-i*gap:impossible;
			int diag=h[prev+lo-1],left=h[cur+lo-1];
			for(int j=lo;j<=hi;j++){
				final int up=h[prev+j];
				int value=diag+row[j-1];
				final int u=up-gap;if(u>value){value=u;}
				final int l=left-gap;if(l>value){value=l;}
				h[cur+j]=value;left=value;diag=up;
			}
			if(i<m && ends[i+1]>hi){Arrays.fill(h,cur+hi+1,cur+ends[i+1]+1,impossible);}
		}
		int bestJ=starts[m],best=h[bases[m]+bestJ];
		for(int j=bestJ+1;j<=ends[m];j++){if(h[bases[m]+j]>best){best=h[bases[m]+j];bestJ=j;}}
		int i=m,j=bestJ,start=bestJ-1;
		final byte[] ops=record?new byte[m+n]:null;int at=record?ops.length:0;
		while(i>0){
			assert(j>=starts[i] && j<=ends[i] || j==0 && starts[i]==1) :
				"Traceback must stay in computed cells or the ordinary left gap boundary";
			final int cur=bases[i],prev=bases[i-1];
			if(j>0 && h[cur+j]==h[prev+j-1]+scores[query[i-1]][j-1]){
				start=j-1;if(record){ops[--at]='m';}i--;j--;
			}else if(h[cur+j]==h[prev+j]-gap){
				if(record){ops[--at]='I';}i--;
			}else{
				if(j<1 || h[cur+j]!=h[cur+j-1]-gap){throw new AssertionError("Compact HBM traceback has no valid predecessor");}
				start=j-1;if(record){ops[--at]='D';}j--;
			}
		}
		// Preserve the existing all-insertion coordinate convention noted in the reference.
		return new Result(best,start,bestJ-1,record?Arrays.copyOfRange(ops,at,ops.length):null);
	}
	/**
	 * Aligns bounded C-terminal windows, with free left clipping on both sequences.
	 * Both right ends are consumed; terminal gaps retain their ordinary penalties.
	 * Returns null when no positive-scoring suffix reaches both ends. This is an
	 * alignment primitive, not a stop-validation gate: callers must check aligned
	 * span and terminal support. Coordinates refer to the original query/profile.
	 */
	public TailResult alignTail(byte[] query, int maxLength, boolean record){
		return alignTail(query, maxLength, record, true);
	}
	/** Right-pinned bounded tail alignment, with optional query left clipping. */
	public TailResult alignTail(byte[] query, int maxLength, boolean record, boolean trimLeft){
		return alignTail(query,maxLength,record,trimLeft,scores,length,gap);
	}
	/** Right-pinned overlap: only top/left boundary starts are free; interior scores
	 * never restart at zero. Returns the signed endpoint score and traces to a boundary,
	 * even through nonpositive cells. A gap-only optimum has zero span on one side;
	 * consumers must apply their span gates rather than invent a paired overlap.
	 */
	public TailResult alignTailOverhang(byte[] query,int maxLength,boolean record){
		return alignTail(query,maxLength,record,true,scores,length,gap,true);
	}

	/** Left-pinned bounded head alignment, with optional query right clipping. */
	public TailResult alignHead(byte[] query, int maxLength, boolean record, boolean trimRight){
		return alignHead(query,maxLength,record,trimRight,scores,length,gap);
	}

	private static TailResult alignTail(byte[] query, int maxLength, boolean record, boolean trimLeft,
			int[][] scores,int length,int gap){
		return alignTail(query,maxLength,record,trimLeft,scores,length,gap,false);
	}
	private static TailResult alignTail(byte[] query,int maxLength,boolean record,boolean trimLeft,
			int[][] scores,int length,int gap,boolean overhangOnly){
		return alignTail(query,maxLength,record,trimLeft,scores,length,gap,overhangOnly,0,6400);
	}
	/** Alphabet zero retains residue validation; positive alphabets use unsigned packed symbols. */
	private static TailResult alignTail(byte[] query,int maxLength,boolean record,boolean trimLeft,
			int[][] scores,int length,int gap,boolean overhangOnly,int alphabet,long magnitude){
		return alignTail(query,query==null ? 0 : query.length,maxLength,record,trimLeft,scores,length,gap,overhangOnly,alphabet,magnitude);
	}
	/** Shared production byte kernel over an explicit active prefix; capacity is never sequence. */
	private static TailResult alignTail(byte[] query,int queryLength,int maxLength,boolean record,boolean trimLeft,
			int[][] scores,int length,int gap,boolean overhangOnly,int alphabet,long magnitude){
		assert(!overhangOnly || trimLeft) : "Boundary-only overlap requires free starts on both top and left edges";
		if(query==null || queryLength<1 || queryLength>query.length || maxLength<1){
			throw new IllegalArgumentException("Tail alignment requires a nonempty query and positive window limit");
		}
		final int m=Math.min(queryLength, maxLength), n=Math.min(length, maxLength);
		final int qOffset=queryLength-m, rOffset=length-n, stride=n+1;
		if((long)(m+1)*stride>Integer.MAX_VALUE-8 || ((long)m+n)*magnitude>Integer.MAX_VALUE/2){
			throw new IllegalArgumentException("Oversized tail alignment: "+m+" x "+n);
		}
		final Scratch scratch=SCRATCH.get(); scratch.ensure((m+1)*stride);
		final int[] h=scratch.matrix;
		Arrays.fill(h, 0, stride, 0);
		for(int i=1; i<=m; i++){
			final int a=alphabet==0 ? query[qOffset+i-1] : query[qOffset+i-1]&255;
			if(alphabet==0 ? a<0 || a>21 || a==20 : a>=alphabet){
				throw new IllegalArgumentException("Invalid encoded tail symbol: "+a+" alphabet="+alphabet);
			}
			final int[] row=scores[a];
			final int cur=i*stride, prev=cur-stride;
			int diag=h[prev], left=h[cur]=trimLeft ? 0 : -i*gap;
			for(int j=1; j<=n; j++){
				final int up=h[prev+j];
				int value=trimLeft && !overhangOnly ? Math.max(0, diag+row[rOffset+j-1]) : diag+row[rOffset+j-1];
				value=Math.max(value, up-gap);
				value=Math.max(value, left-gap);
				h[cur+j]=value; left=value; diag=up;
			}
		}
		final int score=h[m*stride+n];
		if(!overhangOnly && score<=0){return null;}
		int i=m, j=n;
		final byte[] ops=record ? new byte[m+n] : null;
		int at=record ? ops.length : 0;
		while(i>0 && (trimLeft ? j>0 && (overhangOnly || h[i*stride+j]>0) : true)){
			final int symbol=alphabet==0 ? query[qOffset+i-1] : query[qOffset+i-1]&255;
			if(j>0 && h[i*stride+j]==h[(i-1)*stride+j-1]+scores[symbol][rOffset+j-1]){
				if(record){ops[--at]='m';} i--; j--;
			}else if(h[i*stride+j]==h[(i-1)*stride+j]-gap){
				if(record){ops[--at]='I';} i--;
			}else{
				if(j<1 || h[i*stride+j]!=h[i*stride+j-1]-gap){throw new AssertionError("Tail traceback has no valid predecessor");}
				if(record){ops[--at]='D';} j--;
			}
		}
		assert(overhangOnly || i<m && j<n) : "Positive tail evidence must consume residues from both sequences";
		assert(!overhangOnly || i==0 || j==0) : "Overlap traceback must reach a free boundary, never an interior restart";
		return new TailResult(score, qOffset+i, queryLength-1, rOffset+j, length-1,
			record ? Arrays.copyOfRange(ops, at, ops.length) : null);
	}
	/** Signed monomer placement over free-left, right-pinned windows, requiring at least one pair.
	 * The paired state cannot start on a boundary or as a gap-only path. A restart is
	 * available only immediately before a real residue pair. Positive optima retain
	 * the ordinary tail score and diagonal/insertion/deletion tie order; a nonpositive
	 * optimum still has a valid trace. This is for consensus placement, not acceptance.
	 */
	private static TailResult alignTailPlacement(byte[] query,int maxLength,boolean record,
			int[][] scores,int length,int gap){
		if(query==null || query.length<1 || maxLength<1){
			throw new IllegalArgumentException("Tail placement requires a nonempty query and positive window limit");
		}
		final int m=Math.min(query.length,maxLength),n=Math.min(length,maxLength),stride=n+1;
		final int qOffset=query.length-m,rOffset=length-n;
		if((long)(m+1)*stride>Integer.MAX_VALUE-8 || ((long)m+n)*6400>Integer.MAX_VALUE/2){
			throw new IllegalArgumentException("Oversized tail placement: "+m+" x "+n);
		}
		final int impossible=-Integer.MAX_VALUE/2;
		final Scratch scratch=SCRATCH.get();scratch.ensure((m+1)*stride);
		final int[] h=scratch.matrix;
		Arrays.fill(h,0,stride,impossible);
		for(int i=1;i<=m;i++){
			final int aa=query[qOffset+i-1];
			if(aa<0 || aa>21 || aa==20){throw new IllegalArgumentException("Invalid encoded placement residue: "+aa);}
			final int[] row=scores[aa];
			final int cur=i*stride,prev=cur-stride;
			int diag=h[prev],left=h[cur]=impossible;
			for(int j=1;j<=n;j++){
				final int up=h[prev+j];
				int value=Math.max(0,diag)+row[rOffset+j-1];
				value=Math.max(value,up-gap);
				value=Math.max(value,left-gap);
				h[cur+j]=value;left=value;diag=up;
			}
		}
		final int score=h[m*stride+n];
		int i=m,j=n,paired=0;
		final byte[] ops=record ? new byte[m+n] : null;
		int at=record ? ops.length : 0;
		while(i>0 && j>0){
			final int previous=h[(i-1)*stride+j-1];
			if(h[i*stride+j]==Math.max(0,previous)+scores[query[qOffset+i-1]][rOffset+j-1]){
				if(record){ops[--at]='m';}i--;j--;paired++;
				if(previous<=0){break;}
			}else if(h[i*stride+j]==h[(i-1)*stride+j]-gap){
				if(record){ops[--at]='I';}i--;
			}else{
				if(h[i*stride+j]!=h[i*stride+j-1]-gap){throw new AssertionError("Placement traceback has no valid predecessor");}
				if(record){ops[--at]='D';}j--;
			}
		}
		assert(paired>0 && i<m && j<n) : "Every monomer placement must contain a real pair and consume both suffixes";
		return new TailResult(score,qOffset+i,query.length-1,rOffset+j,length-1,
			record ? Arrays.copyOfRange(ops,at,ops.length) : null);
	}

	/** Signed token placement maximizes over paths containing a real pair, not over gap-only paths.
	 * Free starts exist only before a paired column. Every stored finite state therefore already
	 * contains a pair; zero and negative endpoint scores remain valid. Packed input stays unsigned
	 * without widening, and the diagonal/insertion/deletion tie order matches positive tail scoring.
	 */
	private static TailResult alignSymbolTailPlacement(final byte[] packed, final char[] wide,
			final int queryLength, final int maxTokens, final boolean record,
			final int[][] scores, final int length, final int gap, final long magnitude){
		assert((packed==null)!=(wide==null)) : "Signed symbol placement requires exactly one validated representation";
		if(maxTokens<1){throw new IllegalArgumentException("Token placement requires a positive window limit");}
		final int m=Math.min(queryLength, maxTokens), n=Math.min(length, maxTokens), stride=n+1;
		final int qOffset=queryLength-m, rOffset=length-n;
		if((long)(m+1)*stride>Integer.MAX_VALUE-8 || ((long)m+n)*magnitude>Integer.MAX_VALUE/2){
			throw new IllegalArgumentException("Oversized token placement: "+m+" x "+n);
		}
		final int impossible=-Integer.MAX_VALUE/2;
		final Scratch scratch=SCRATCH.get(); scratch.ensure((m+1)*stride);
		final int[] h=scratch.matrix;
		Arrays.fill(h, 0, stride, impossible);
		for(int i=1; i<=m; i++){
			final int symbol=packed==null ? wide[qOffset+i-1] : packed[qOffset+i-1]&255;
			final int[] row=scores[symbol];
			final int cur=i*stride, prev=cur-stride;
			int diag=h[prev], left=h[cur]=impossible;
			for(int j=1; j<=n; j++){
				final int up=h[prev+j];
				int value=Math.max(0, diag)+row[rOffset+j-1];
				value=Math.max(value, up-gap);
				value=Math.max(value, left-gap);
				h[cur+j]=value; left=value; diag=up;
			}
		}
		final int score=h[m*stride+n];
		int i=m, j=n, paired=0;
		final byte[] ops=record ? new byte[m+n] : null;
		int at=record ? ops.length : 0;
		while(i>0 && j>0){
			final int symbol=packed==null ? wide[qOffset+i-1] : packed[qOffset+i-1]&255;
			final int previous=h[(i-1)*stride+j-1];
			if(h[i*stride+j]==Math.max(0, previous)+scores[symbol][rOffset+j-1]){
				if(record){ops[--at]='m';} i--; j--; paired++;
				if(previous<=0){break;}
			}else if(h[i*stride+j]==h[(i-1)*stride+j]-gap){
				if(record){ops[--at]='I';} i--;
			}else{
				if(h[i*stride+j]!=h[i*stride+j-1]-gap){throw new AssertionError("Token placement traceback has no valid predecessor");}
				if(record){ops[--at]='D';} j--;
			}
		}
		assert(paired>0 && i<m && j<n) : "Paired-state token placement must consume both suffixes and at least one real pair";
		return new TailResult(score, qOffset+i, queryLength-1, rOffset+j, length-1,
			record ? Arrays.copyOfRange(ops, at, ops.length) : null);
	}

	/** Boundary-to-boundary overlap with free terminal overhangs on both sequences.
	 * Interior cells never restart. Tied endpoints prefer smaller query end, then
	 * smaller reference end; traceback prefers pair, insertion, then deletion.
	 * Null means no positive overlap, not permission to substitute a local hit.
	 */
	private static TailResult alignSymbolFreeEnds(final byte[] packed, final char[] wide,
			final int queryLength, final boolean record, final int[][] scores,
			final int length, final int gap, final long magnitude){
		assert((packed==null)!=(wide==null)) : "Free-end alignment requires one validated symbol representation";
		final int m=queryLength, n=length;
		final long cells=(m+1L)*(n+1L);
		if(m<1 || n<1 || cells>Integer.MAX_VALUE-8 || ((long)m+n)*magnitude>Integer.MAX_VALUE/2){
			throw new IllegalArgumentException("Empty/oversized free-end symbol alignment: "+m+" x "+n);
		}
		final int stride=n+1;
		final Scratch scratch=SCRATCH.get();
		scratch.ensure((int)cells);
		final int[] h=scratch.matrix;
		Arrays.fill(h, 0, stride, 0);
		int best=0, bestI=0, bestJ=0;
		for(int i=1; i<=m; i++){
			final int symbol=packed==null ? wide[i-1] : packed[i-1]&255;
			final int[] row=scores[symbol];
			final int cur=i*stride, prev=cur-stride;
			int diag=h[prev], left=h[cur]=0;
			for(int j=1; j<=n; j++){
				final int up=h[prev+j];
				int value=diag+row[j-1];
				value=Math.max(value, up-gap);
				value=Math.max(value, left-gap);
				h[cur+j]=value; left=value; diag=up;
			}
			if(i<m && h[cur+n]>best){best=h[cur+n]; bestI=i; bestJ=n;}
		}
		final int last=m*stride;
		for(int j=1; j<=n; j++){
			if(h[last+j]>best){best=h[last+j]; bestI=m; bestJ=j;}
		}
		if(best<=0){return null;}
		int i=bestI, j=bestJ, paired=0;
		final byte[] ops=record ? new byte[m+n] : null;
		int at=record ? ops.length : 0;
		while(i>0 && j>0){
			final int symbol=packed==null ? wide[i-1] : packed[i-1]&255;
			if(h[i*stride+j]==h[(i-1)*stride+j-1]+scores[symbol][j-1]){
				if(record){ops[--at]='m';} i--; j--; paired++;
			}else if(h[i*stride+j]==h[(i-1)*stride+j]-gap){
				if(record){ops[--at]='I';} i--;
			}else{
				if(h[i*stride+j]!=h[i*stride+j-1]-gap){
					throw new AssertionError("Free-end traceback has no scored predecessor");
				}
				if(record){ops[--at]='D';} j--;
			}
		}
		assert(paired>0 && (i==0 || j==0) && (bestI==m || bestJ==n)) :
			"A positive overlap must contain a pair and reach both free boundaries; internal clipping is forbidden";
		return new TailResult(best, i, bestI-1, j, bestJ-1,
			record ? Arrays.copyOfRange(ops, at, ops.length) : null);
	}

	/** Endpoint-free Smith-Waterman over the same copied symbol emissions. */
	private static TailResult alignSymbolLocal(final byte[] packed, final char[] wide,
			final int queryLength, final boolean record, final int[][] scores,
			final int length, final int gap, final long magnitude){
		assert((packed==null)!=(wide==null)) : "Local symbol alignment requires exactly one validated representation";
		final int m=queryLength,n=length,stride=n+1;
		if((long)(m+1)*stride>Integer.MAX_VALUE-8 || ((long)m+n)*magnitude>Integer.MAX_VALUE/2){
			throw new IllegalArgumentException("Oversized local symbol alignment: "+m+" x "+n);
		}
		final Scratch scratch=SCRATCH.get();scratch.ensure((m+1)*stride);
		final int[] h=scratch.matrix;
		Arrays.fill(h,0,stride,0);
		int best=0,bestI=0,bestJ=0;
		for(int i=1;i<=m;i++){
			final int symbol=packed==null ? wide[i-1] : packed[i-1]&255;
			final int[] row=scores[symbol];
			final int cur=i*stride,prev=cur-stride;
			int diag=h[prev],left=h[cur]=0;
			for(int j=1;j<=n;j++){
				final int up=h[prev+j];
				int value=Math.max(0,diag+row[j-1]);
				value=Math.max(value,up-gap);value=Math.max(value,left-gap);
				h[cur+j]=value;left=value;diag=up;
				if(value>best){best=value;bestI=i;bestJ=j;}
			}
		}
		if(best<=0){return null;}
		int i=bestI,j=bestJ;
		final byte[] ops=record ? new byte[m+n] : null;
		int at=record ? ops.length : 0;
		while(i>0 && j>0 && h[i*stride+j]>0){
			final int symbol=packed==null ? wide[i-1] : packed[i-1]&255;
			if(h[i*stride+j]==h[(i-1)*stride+j-1]+scores[symbol][j-1]){
				if(record){ops[--at]='m';}i--;j--;
			}else if(h[i*stride+j]==h[(i-1)*stride+j]-gap){
				if(record){ops[--at]='I';}i--;
			}else{
				if(h[i*stride+j]!=h[i*stride+j-1]-gap){throw new AssertionError("Local symbol traceback has no valid predecessor");}
				if(record){ops[--at]='D';}j--;
			}
		}
		assert(i<bestI && j<bestJ) : "Positive local token evidence consumes symbols from both sequences";
		return new TailResult(best,i,bestI-1,j,bestJ-1,
			record ? Arrays.copyOfRange(ops,at,ops.length) : null);
	}

	/** Char-symbol counterpart of the production byte tail recurrence, including zero reset and ties. */
	private static TailResult alignSymbolTail(char[] query,int queryLength,int maxLength,boolean record,boolean trimLeft,
			int[][] scores,int length,int gap,long magnitude){
		if(query==null || queryLength<1 || queryLength>query.length || maxLength<1){
			throw new IllegalArgumentException("Symbol tail alignment requires nonempty input and positive window");
		}
		final int m=Math.min(queryLength,maxLength),n=Math.min(length,maxLength);
		final int qOffset=queryLength-m,rOffset=length-n,stride=n+1;
		if((long)(m+1)*stride>Integer.MAX_VALUE-8 || ((long)m+n)*magnitude>Integer.MAX_VALUE/2){
			throw new IllegalArgumentException("Oversized symbol tail alignment: "+m+" x "+n);
		}
		final Scratch scratch=SCRATCH.get();scratch.ensure((m+1)*stride);
		final int[] h=scratch.matrix;
		Arrays.fill(h,0,stride,0);
		for(int i=1;i<=m;i++){
			final int[] row=scores[query[qOffset+i-1]];
			final int cur=i*stride,prev=cur-stride;
			int diag=h[prev],left=h[cur]=trimLeft ? 0 : -i*gap;
			for(int j=1;j<=n;j++){
				final int up=h[prev+j];
				int value=trimLeft ? Math.max(0,diag+row[rOffset+j-1]) : diag+row[rOffset+j-1];
				value=Math.max(value,up-gap);value=Math.max(value,left-gap);
				h[cur+j]=value;left=value;diag=up;
			}
		}
		final int score=h[m*stride+n];
		if(score<=0){return null;}
		int i=m,j=n;
		final byte[] ops=record ? new byte[m+n] : null;
		int at=record ? ops.length : 0;
		while(i>0 && (trimLeft ? j>0 && h[i*stride+j]>0 : true)){
			if(j>0 && h[i*stride+j]==h[(i-1)*stride+j-1]+scores[query[qOffset+i-1]][rOffset+j-1]){
				if(record){ops[--at]='m';}i--;j--;
			}else if(h[i*stride+j]==h[(i-1)*stride+j]-gap){
				if(record){ops[--at]='I';}i--;
			}else{
				if(j<1 || h[i*stride+j]!=h[i*stride+j-1]-gap){throw new AssertionError("Symbol tail traceback has no valid predecessor");}
				if(record){ops[--at]='D';}j--;
			}
		}
		assert(i<m && j<n) : "Positive production tail evidence consumes symbols from both sequences";
		return new TailResult(score,qOffset+i,queryLength-1,rOffset+j,length-1,
			record ? Arrays.copyOfRange(ops,at,ops.length) : null);
	}
	private static TailResult alignHead(byte[] query, int maxLength, boolean record, boolean trimRight,
			int[][] scores,int length,int gap){
		if(query==null || query.length<1 || maxLength<1){
			throw new IllegalArgumentException("Head alignment requires a nonempty query and positive window limit");
		}
		final int m=Math.min(query.length, maxLength), n=Math.min(length, maxLength), stride=n+1;
		if((long)(m+1)*stride>Integer.MAX_VALUE-8 || ((long)m+n)*6400>Integer.MAX_VALUE/2){
			throw new IllegalArgumentException("Oversized head alignment: "+m+" x "+n);
		}
		final Scratch scratch=SCRATCH.get(); scratch.ensure((m+1)*stride);
		final int[] h=scratch.matrix;
		Arrays.fill(h, 0, stride, 0);
		for(int i=1; i<=m; i++){
			final byte a=query[m-i];
			if(a<0 || a>21 || a==20){throw new IllegalArgumentException("Invalid encoded head residue: "+a);}
			final int[] row=scores[a];
			final int cur=i*stride, prev=cur-stride;
			int diag=h[prev], left=h[cur]=trimRight ? 0 : -i*gap;
			for(int j=1; j<=n; j++){
				final int up=h[prev+j];
				int value=trimRight ? Math.max(0, diag+row[n-j]) : diag+row[n-j];
				value=Math.max(value, up-gap);
				value=Math.max(value, left-gap);
				h[cur+j]=value; left=value; diag=up;
			}
		}
		final int score=h[m*stride+n];
		if(score<=0){return null;}
		int i=m, j=n;
		final byte[] ops=record ? new byte[m+n] : null;
		int at=record ? ops.length : 0;
		while(i>0 && (trimRight ? j>0 && h[i*stride+j]>0 : true)){
			if(j>0 && h[i*stride+j]==h[(i-1)*stride+j-1]+scores[query[m-i]][n-j]){
				if(record){ops[--at]='m';} i--; j--;
			}else if(h[i*stride+j]==h[(i-1)*stride+j]-gap){
				if(record){ops[--at]='I';} i--;
			}else{
				if(j<1 || h[i*stride+j]!=h[i*stride+j-1]-gap){throw new AssertionError("Head traceback has no valid predecessor");}
				if(record){ops[--at]='D';} j--;
			}
		}
		assert(i<m && j<n) : "Positive head evidence must consume residues from both sequences";
		final byte[] path=record ? Arrays.copyOfRange(ops, at, ops.length) : null;
		if(path!=null){reverseInPlace(path);}
		return new TailResult(score, 0, m-1-i, 0, n-1-j, path);
	}
	private static void reverseInPlace(byte[] array){
		for(int left=0,right=array.length-1; left<right; left++,right--){
			final byte b=array[left]; array[left]=array[right]; array[right]=b;
		}
	}
	/**
	 * Exact bottom-right score of {@link #alignTail}, with zero replacing its null result.
	 * Uses the same suffix offsets, zero boundaries/floor, integer emissions and gap penalty.
	 * Only the preceding row and current left cell affect a fill; no geometry is returned.
	 * For raw-score ranking ONLY: callers needing spans/density/trace must keep alignTail.
	 * Reuses one thread-local row, with no result or per-candidate allocation after growth.
	 */
	public int scoreTail(byte[] query,int maxLength){
		if(query==null || query.length<1 || maxLength<1){
			throw new IllegalArgumentException("Tail alignment requires a nonempty query and positive window limit");
		}
		final int m=Math.min(query.length, maxLength), n=Math.min(length, maxLength);
		final int qOffset=query.length-m, rOffset=length-n, stride=n+1;
		// Keep alignTail's domain even though rolling storage alone could support larger matrices.
		if((long)(m+1)*stride>Integer.MAX_VALUE-8 || ((long)m+n)*6400>Integer.MAX_VALUE/2){
			throw new IllegalArgumentException("Oversized tail alignment: "+m+" x "+n);
		}
		final ScoreScratch scratch=SCORE_SCRATCH.get();
		if(scratch.row.length<stride){scratch.row=new int[stride];}
		final int[] h=scratch.row;
		Arrays.fill(h, 0, stride, 0);
		for(int i=1; i<=m; i++){
			final byte a=query[qOffset+i-1];
			if(a<0 || a>21 || a==20){throw new IllegalArgumentException("Invalid encoded tail residue: "+a);}
			final int[] row=scores[a];
			int diag=0, left=0;
			for(int j=1; j<=n; j++){
				final int up=h[j];
				int value=Math.max(0, diag+row[rOffset+j-1]);
				value=Math.max(value, up-gap);
				value=Math.max(value, left-gap);
				h[j]=value; left=value; diag=up;
			}
		}
		assert(h[n]>=0 && (long)h[n]<=6400L*Math.min(m,n)) : "Zero floor and bounded emissions cap a suffix score; gap steps cannot increase it";
		return h[n];
	}
	private static final class ScoreScratch{int[] row=new int[0];}
	private static final ThreadLocal<ScoreScratch> SCORE_SCRATCH=ThreadLocal.withInitial(ScoreScratch::new);

	/** Worker-local reusable consensus scorer with immutable substitution/gap units. */
	public static final class ConsensusScorer {
		public ConsensusScorer(){
			this(ProteinSubstitutionMatrix.BLOSUM62);
		}
		/** Workers may use different immutable matrices concurrently. */
		public ConsensusScorer(ProteinSubstitutionMatrix matrix_){
			if(matrix_==null){throw new IllegalArgumentException("Consensus scorer requires a substitution matrix");}
			matrix=matrix_;gap=matrix.linearGap*SCALE;
			scores=new int[22][];
			for(int i=0; i<scores.length; i++){scores[i]=new int[0];}
		}

		/** Replaces the active consensus in-place without reallocating existing large rows. */
		public ConsensusScorer resetConsensus(byte[] consensus){
			length=0;
			if(consensus==null || consensus.length<1){
				throw new IllegalArgumentException("Consensus profile needs at least one residue");
			}
			for(int i=0; i<scores.length; i++){
				if(scores[i].length<consensus.length){scores[i]=new int[consensus.length];}
			}
			fillConsensus(scores,consensus,matrix);
			if(active.length<consensus.length){active=new byte[consensus.length];}
			System.arraycopy(consensus, 0, active, 0, consensus.length);
			length=consensus.length;
			return this;
		}

		public Result align(byte[] query,boolean record){
			requireReady();
			return HbmPositionModel.align(query,record,scores,length,gap,0);
		}

		public TailResult alignTail(byte[] query,int maxLength,boolean record,boolean trimLeft){
			requireReady();
			return HbmPositionModel.alignTail(query,maxLength,record,trimLeft,scores,length,gap);
		}

		/** Signed right-pinned/free-left monomer placement with at least one paired residue.
		 * Unlike similarity scoring, valid zero and negative placements are returned.
		 */
		public TailResult alignTailPlacement(byte[] query,int maxLength,boolean record){
			requireReady();
			return HbmPositionModel.alignTailPlacement(query,maxLength,record,scores,length,gap);
		}

		/** Signed boundary-only overlap with the same immutable matrix and reusable rows. */
		public TailResult alignTailOverhang(byte[] query,int maxLength,boolean record){
			requireReady();
			return HbmPositionModel.alignTail(query,maxLength,record,true,scores,length,gap,true);
		}

		public TailResult alignHead(byte[] query,int maxLength,boolean record,boolean trimRight){
			requireReady();
			return HbmPositionModel.alignHead(query,maxLength,record,trimRight,scores,length,gap);
		}

		public int length(){return length;}

		public boolean matchesConsensus(byte[] consensus){
			if(consensus==null || consensus.length!=length){return false;}
			for(int i=0; i<length; i++){if(consensus[i]!=active[i]){return false;}}
			return true;
		}

		private void requireReady(){
			if(length<1){throw new IllegalStateException("Reusable consensus scorer is not initialized");}
		}

		public final ProteinSubstitutionMatrix matrix;
		private final int gap;
		private final int[][] scores;
		private byte[] active=new byte[0];
		private int length;
	}

	/** Worker-local PODSUM profile over the production tail recurrence. Results use TOKEN coordinates
	 * and matrix units times SCALE. Byte queries execute the existing byte kernel with unsigned
	 * indices; no query or reference is widened. Char queries use its matching char recurrence.
	 * This primitive applies no identity, span, normalization or biological acceptance policy.
	 */
	public static final class SymbolConsensusScorer{
		/** Binds an immutable PODSUM matrix and an explicit gap in its eighth-bit units. */
		public SymbolConsensusScorer(DimerSubstitutionMatrix matrix,int gap_){
			this(copySymbolScores(matrix),gap_);
		}
		/** Detached table constructor also permits exact residue-kernel parity fixtures. */
		public SymbolConsensusScorer(int[][] table,int gap_){
			if(table==null || table.length<1 || table.length>400 || gap_<1){
				throw new IllegalArgumentException("Symbol profile needs1..400 square rows and positive gap");
			}
			alphabetSize=table.length;gap=Math.multiplyExact(gap_,SCALE);
			emissions=new int[alphabetSize][];scores=new int[alphabetSize][];
			long bound=gap;
			for(int i=0;i<alphabetSize;i++){
				if(table[i]==null || table[i].length!=alphabetSize){throw new IllegalArgumentException("Ragged symbol matrix");}
				emissions[i]=new int[alphabetSize];scores[i]=new int[0];
				for(int j=0;j<alphabetSize;j++){
					final int value=Math.multiplyExact(table[i][j],SCALE);
					emissions[i][j]=value;bound=Math.max(bound,Math.abs((long)value));
				}
			}
			magnitude=bound;
			assert(magnitude>=gap && scores.length==emissions.length) : "Profile rows and overflow bound cover every selected emission";
		}
		/** Detaches the immutable resource once per worker before fixed-point profile construction. */
		private static int[][] copySymbolScores(DimerSubstitutionMatrix matrix){
			if(matrix==null){throw new IllegalArgumentException("Explicit PODSUM matrix required");}
			final int[][] table=new int[matrix.alphabetSize][matrix.alphabetSize];
			for(int i=0;i<table.length;i++){for(int j=0;j<table.length;j++){table[i][j]=matrix.score(i,j);}}
			return table;
		}
		/** Loads a complete char reference into reusable position-score rows. */
		public SymbolConsensusScorer resetConsensus(char[] reference){
			return resetConsensus(reference,reference==null ? 0 : reference.length);
		}
		/** Loads only [0,count); unused buffer capacity cannot become reference tokens. */
		public SymbolConsensusScorer resetConsensus(char[] reference,int count){
			length=0;validate(reference,count);reserve(count);
			for(int a=0;a<alphabetSize;a++){
				final int[] row=scores[a],source=emissions[a];
				for(int j=0;j<count;j++){row[j]=source[reference[j]];}
			}
			length=count;return this;
		}
		/** Loads a complete unsigned-byte reference without widening it. */
		public SymbolConsensusScorer resetConsensus(byte[] reference){
			return resetConsensus(reference,reference==null ? 0 : reference.length);
		}
		/** Loads only the active unsigned-byte prefix; failed reset invalidates the old profile. */
		public SymbolConsensusScorer resetConsensus(byte[] reference,int count){
			length=0;validate(reference,count);reserve(count);
			for(int a=0;a<alphabetSize;a++){
				final int[] row=scores[a],source=emissions[a];
				for(int j=0;j<count;j++){row[j]=source[reference[j]&255];}
			}
			length=count;return this;
		}
		/** Aligns a complete char query; null means no positive production-tail result. */
		public TailResult alignTail(char[] query,int maxTokens,boolean record,boolean trimLeft){
			return alignTail(query,query==null ? 0 : query.length,maxTokens,record,trimLeft);
		}
		/** Token coordinates refer to [0,count), before optional right-window cropping. */
		public TailResult alignTail(char[] query,int count,int maxTokens,boolean record,boolean trimLeft){
			requireReady();validate(query,count);
			return alignSymbolTail(query,count,maxTokens,record,trimLeft,scores,length,gap,magnitude);
		}
		/** Endpoint-free local char-symbol diagnostic using the same emissions and gap. */
		public TailResult alignLocal(char[] query,boolean record){
			return alignLocal(query,query==null ? 0 : query.length,record);
		}
		/** Uses only the active char prefix; this diagnostic does not pin either endpoint. */
		public TailResult alignLocal(char[] query,int count,boolean record){
			requireReady();validate(query,count);
			return alignSymbolLocal(null,query,count,record,scores,length,gap,magnitude);
		}
		/** Aligns a complete packed query through the production byte kernel. */
		public TailResult alignTail(byte[] query,int maxTokens,boolean record,boolean trimLeft){
			return alignTail(query,query==null ? 0 : query.length,maxTokens,record,trimLeft);
		}
		/** Uses only the active packed prefix, retaining unsigned indices in fill and traceback. */
		public TailResult alignTail(byte[] query,int count,int maxTokens,boolean record,boolean trimLeft){
			requireReady();validate(query,count);
			return HbmPositionModel.alignTail(query,count,maxTokens,record,trimLeft,scores,length,gap,false,alphabetSize,magnitude);
		}
		/** Endpoint-free local packed-symbol diagnostic using the same emissions and gap. */
		public TailResult alignLocal(byte[] query,boolean record){
			return alignLocal(query,query==null ? 0 : query.length,record);
		}
		/** Uses only the active packed prefix, retaining unsigned indices in fill and traceback. */
		public TailResult alignLocal(byte[] query,int count,boolean record){
			requireReady();validate(query,count);
			return alignSymbolLocal(query,null,count,record,scores,length,gap,magnitude);
		}
		/** Free terminal overhangs over both full active sequences, without local restarts. */
		public TailResult alignFreeEnds(final char[] query, final int count, final boolean record){
			requireReady(); validate(query, count);
			return alignSymbolFreeEnds(null, query, count, record, scores, length, gap, magnitude);
		}
		/** Packed symbols remain unsigned; buffer capacity beyond count is never aligned. */
		public TailResult alignFreeEnds(final byte[] query, final int count, final boolean record){
			requireReady(); validate(query, count);
			return alignSymbolFreeEnds(query, null, count, record, scores, length, gap, magnitude);
		}
		/** Free-left, right-pinned char placement; signed scores still contain a real token pair. */
		public TailResult alignTailPlacement(char[] query,int maxTokens,boolean record){
			return alignTailPlacement(query,query==null ? 0 : query.length,maxTokens,record);
		}
		/** Only the active char prefix participates; coordinates retain its original bounded offsets. */
		public TailResult alignTailPlacement(char[] query,int count,int maxTokens,boolean record){
			requireReady();validate(query,count);
			return alignSymbolTailPlacement(null,query,count,maxTokens,record,scores,length,gap,magnitude);
		}
		/** Free-left, right-pinned packed placement; bytes remain unsigned without widening. */
		public TailResult alignTailPlacement(byte[] query,int maxTokens,boolean record){
			return alignTailPlacement(query,query==null ? 0 : query.length,maxTokens,record);
		}
		/** Signed placement over the active packed prefix, independent of unused buffer capacity. */
		public TailResult alignTailPlacement(byte[] query,int count,int maxTokens,boolean record){
			requireReady();validate(query,count);
			return alignSymbolTailPlacement(query,null,count,maxTokens,record,scores,length,gap,magnitude);
		}
		private void reserve(int size){
			assert(size>0) : "Only validated nonempty symbol references reach profile allocation";
			for(int i=0;i<alphabetSize;i++){if(scores[i].length<size){scores[i]=new int[size];}}
		}
		/** Rejects invalid active symbols before profile/DP mutation, without inspecting stale capacity. */
		private void validate(char[] symbols,int count){
			if(symbols==null || count<1 || count>symbols.length){throw new IllegalArgumentException("Nonempty explicit symbol interval required");}
			for(int i=0;i<count;i++){
				if(symbols[i]>=alphabetSize){throw new IllegalArgumentException("Char symbol outside alphabet: "+(int)symbols[i]);}
			}
		}
		/** Byte values are classes0..255, never signed residues or ambiguity sentinels. */
		private void validate(byte[] symbols,int count){
			if(alphabetSize>256 || symbols==null || count<1 || count>symbols.length){
				throw new IllegalArgumentException("Packed symbols require nonempty input and at most256 classes");
			}
			for(int i=0;i<count;i++){
				final int symbol=symbols[i]&255;
				if(symbol>=alphabetSize){throw new IllegalArgumentException("Unsigned byte symbol outside alphabet: "+symbol);}
			}
		}
		private void requireReady(){if(length<1){throw new IllegalStateException("Symbol profile is not initialized");}}
		public int length(){return length;}
		public final int alphabetSize;
		private final int gap;
		private final long magnitude;
		private final int[][] emissions,scores;
		private int length;
	}

	/** Diagnostic-only alternative to ask whether an unpaired terminal optimum had a paired-end substitute.
	 * The DP window, free left clipping and scoring are unchanged, but the final traceback step is forced
	 * to pair the last query residue to the last model column. Production tail assignment does not use this.
	 */
	public TailResult alignTailTerminalPair(byte[] query, int maxLength, boolean record){
		if(query==null || query.length<1 || maxLength<1){
			throw new IllegalArgumentException("Tail alignment requires a nonempty query and positive window limit");
		}
		final int m=Math.min(query.length, maxLength), n=Math.min(length, maxLength);
		final int qOffset=query.length-m, rOffset=length-n, stride=n+1;
		if((long)(m+1)*stride>Integer.MAX_VALUE-8 || ((long)m+n)*6400>Integer.MAX_VALUE/2){
			throw new IllegalArgumentException("Oversized tail alignment: "+m+" x "+n);
		}
		final Scratch scratch=SCRATCH.get(); scratch.ensure((m+1)*stride);
		final int[] h=scratch.matrix;
		Arrays.fill(h, 0, stride, 0);
		for(int i=1; i<=m; i++){
			final byte a=query[qOffset+i-1];
			if(a<0 || a>21 || a==20){throw new IllegalArgumentException("Invalid encoded tail residue: "+a);}
			final int[] row=scores[a];
			final int cur=i*stride, prev=cur-stride;
			int diag=h[prev], left=h[cur]=0;
			for(int j=1; j<=n; j++){
				final int up=h[prev+j];
				int value=Math.max(0, diag+row[rOffset+j-1]);
				value=Math.max(value, up-gap);
				value=Math.max(value, left-gap);
				h[cur+j]=value; left=value; diag=up;
			}
		}
		final int score=h[(m-1)*stride+n-1]+scores[query[query.length-1]][length-1];
		if(score<=0){return null;}
		int i=m-1, j=n-1;
		final byte[] ops=record ? new byte[m+n] : null;
		int at=record ? ops.length : 0;
		if(record){ops[--at]='m';}
		while(i>0 && j>0 && h[i*stride+j]>0){
			if(h[i*stride+j]==h[(i-1)*stride+j-1]+scores[query[qOffset+i-1]][rOffset+j-1]){
				if(record){ops[--at]='m';} i--; j--;
			}else if(h[i*stride+j]==h[(i-1)*stride+j]-gap){
				if(record){ops[--at]='I';} i--;
			}else{
				if(h[i*stride+j]!=h[i*stride+j-1]-gap){throw new AssertionError("Tail traceback has no valid predecessor");}
				if(record){ops[--at]='D';} j--;
			}
		}
		return new TailResult(score, qOffset+i, query.length-1, rOffset+j, length-1,
			record ? Arrays.copyOfRange(ops, at, ops.length) : null);
	}
	/** Scores every operation, including terminal insertions, on an existing full-query trace. */
	public int scorePath(byte[] query,int start,byte[] path){
		if(path==null){throw new IllegalArgumentException("Profile rescoring requires a recorded path");}
		for(byte a : query){if(a<0 || a>21 || a==20){throw new IllegalArgumentException("Invalid encoded query residue: "+a);}}
		int q=0,r=start; long sum=0;
		for(byte op : path){
			if(op=='m'){
				if(q>=query.length || r<0 || r>=length){throw new IllegalArgumentException("Profile path overran a sequence");}
				sum+=scores[query[q++]][r++];
			}else if(op=='I'){sum-=gap;q++;}
			else if(op=='D'){sum-=gap;r++;}
			else{throw new IllegalArgumentException("Unknown traceback operation: "+op);}
		}
		if(q!=query.length || r>length){throw new IllegalArgumentException("Trace does not consume the full query within the model");}
		if(sum<Integer.MIN_VALUE || sum>Integer.MAX_VALUE){throw new ArithmeticException("Profile path score overflow");}
		return (int)sum;
	}
	/** Scores are fixed-point profile units, with no BLOSUM-specific E-value interpretation. */
	public static final class TailResult{
		public TailResult(int score_, int queryStart_, int queryEnd_, int start_, int end_, byte[] path_){
			score=score_; queryStart=queryStart_; queryEnd=queryEnd_; start=start_; end=end_; path=path_;
		}
		public final int score, queryStart, queryEnd, start, end;
		public final byte[] path;
	}
	/** Scores are fixed-point profile units, with no BLOSUM-specific E-value interpretation. */
	public static final class Result{
		public Result(int score_,int start_,int end_,byte[] path_){score=score_;start=start_;end=end_;path=path_;}
		public final int score,start,end;
		public final byte[] path;
	}
}
