package prot;

import java.util.Arrays;
import java.util.HashSet;

/**
 * Experimental highest-score eligible selection on a caller-supplied shortlist.
 * Positional scores determine ordering; whole-path identity and paired coverage
 * inside the family core determine eligibility. No production score cutoff is reused.
 * Instances are immutable; each calling thread owns its Scratch and query bytes.
 * @author Keqing, Yoimiya
 */
public final class HbmCompetitiveGate {

	/** Binds detached references and cores to immutable positional profiles. */
	public HbmCompetitiveGate(String[] ids, byte[][] refs, HbmPositionModel[] profiles, int[] starts, int[] ends){
		this(ids,refs,profiles,null,starts,ends);
	}

	/**
	 * Binds verified graph consensus immediately while deferring score-matrix construction.
	 *
	 * Retains the provider's shared lazy cache. The constructor copies reference
	 * arrays and core coordinates.
	 */
	public static HbmCompetitiveGate withOnDemandProfiles(String[] ids,byte[][] refs,HbmBundleLoader.PositionModels profiles,int[] starts,int[] ends){
		return new HbmCompetitiveGate(ids,refs,null,profiles,starts,ends);
	}

	private HbmCompetitiveGate(String[] ids,byte[][] refs,HbmPositionModel[] profiles,HbmBundleLoader.PositionModels lazy,int[] starts,int[] ends){
		bandFraction=0;denseFamilies=null;
		require(ids!=null && refs!=null && (profiles!=null || lazy!=null) && starts!=null && ends!=null, "Null competitive library component");
		final int n=ids.length;
		require(n>0 && refs.length==n && (profiles==null ? lazy.familyCount() : profiles.length)==n && starts.length==n && ends.length==n, "Competitive library dimensions differ");
		repIds=ids.clone();models=profiles==null ? null : profiles.clone();lazyModels=lazy;
		coreStart=starts.clone();coreEnd=ends.clone();references=new byte[n][];
		final HashSet<String> seen=new HashSet<String>();
		for(int i=0; i<n; i++){
			require(ids[i]!=null && !ids[i].isEmpty() && seen.add(ids[i]), "Blank or duplicate competitive family ID at "+i);
			for(int j=0; j<ids[i].length(); j++){require(ids[i].charAt(j)>32 && ids[i].charAt(j)<127, "Competitive IDs must be printable ASCII tokens for deterministic ties");}
			require(refs[i]!=null && (models==null || models[i]!=null) && starts[i]>=0 && ends[i]>=starts[i] && ends[i]<refs[i].length, "Invalid competitive core at "+i);
			references[i]=refs[i].clone();
			if(models==null){lazyModels.requireConsensus(i,references[i]);}else{models[i].requireConsensus(references[i]);}
		}
	}

	/**
	 * Detached alignment policy over the same verified immutable library; null means no exceptions.
	 *
	 * Copies the optional dense-exception mask. Fractions between zero and one select
	 * a full-query band, while zero and one select dense alignment. Tail entry points
	 * use their own policy.
	 */
	public HbmCompetitiveGate withBand(final double fraction,final boolean[] dense){
		require(Double.isFinite(fraction) && fraction>=0 && fraction<=1,
			"HBM band fraction must be finite and in [0,1]; zero/one select dense alignment");
		require(dense==null || dense.length==references.length,
			"Dense-family exceptions must use the gate's complete HBM-rank roster");
		return new HbmCompetitiveGate(this,fraction,dense);
	}
	private HbmCompetitiveGate(final HbmCompetitiveGate source,final double fraction,final boolean[] dense){
		assert(source!=null) : "Policy views are created only by an already validated competitive gate";
		repIds=source.repIds;references=source.references;models=source.models;lazyModels=source.lazyModels;
		coreStart=source.coreStart;coreEnd=source.coreEnd;bandFraction=fraction;
		denseFamilies=dense==null ? null : dense.clone();
	}
	/** Declared global fraction, independent of any family's dense exception. */
	public double bandFraction(){return bandFraction;}
	/** Effective fraction for diagnostics/tests; a dense exception always reports zero. */
	public double bandFraction(final int rank){
		require(rank>=0 && rank<references.length,"Band policy needs a bound HBM family rank");
		return denseFamilies!=null && denseFamilies[rank] ? 0 : bandFraction;
	}

	/**
	 * Returns a family index, or -1 when no shortlisted family passes both gates.
	 * Every length-feasible candidate is aligned once, retaining its path. Sort
	 * those results by descending score and then ascending ASCII-ID and check eligibility in that order,
	 * reusing the saved paths instead of performing a second alignment. Retaining
	 * that evaluation order also preserves which malformed paths are inspected.
	 * Result fields and counters in work are reset on every call. The shortlist
	 * must contain distinct valid indexes; its construction is the caller's job.
	 */
	public int select(byte[] query, int[] shortlist, int count, Scratch work){
		return select(query, shortlist, count, work, null);
	}

	/**
	 * Optional diagnostics retain only bounded primitive evidence, never paths.
	 * The ordinary call retains its early return. Capture computes later metrics
	 * without changing the first eligible winner or aligning length rejections.
	 *
	 * Capture uses original shortlist order. Saved paths are released in finally,
	 * including on failure. Use scratch and capture only after successful return.
	 */
	public int select(byte[] query, int[] shortlist, int count, Scratch work, Candidates capture){
		require(query!=null && query.length>0 && shortlist!=null && work!=null, "Competitive selection requires query, shortlist and scratch");
		require(count>=0 && count<=shortlist.length && count<=work.order.length && work.seen.length==references.length,
			"Competitive shortlist/scratch dimensions differ");
		work.reset();
		if(capture!=null){capture.reset(shortlist, count);}
		try{
			int feasible=0;
			for(int k=0; k<count; k++){
				final int rank=shortlist[k];
				if(rank<0 || rank>=references.length || work.seen[rank]==work.generation){throw new IllegalArgumentException("Duplicate or invalid competitive family index: "+rank);}
				work.seen[rank]=work.generation;
				final int coreLength=coreEnd[rank]-coreStart[rank]+1;
				if(!lengthCanPass(query.length, coreLength)){work.lengthRejected++; continue;}
				final HbmPositionModel.Result result=model(rank).align(query,true,bandFraction(rank)); work.scored++; work.recorded++;
				int at=feasible;
				while(at>0 && better(result.score, repIds[rank], work.alignments[at-1].score, repIds[work.order[at-1]])){
					work.alignments[at]=work.alignments[at-1]; work.order[at]=work.order[at-1];
					work.positions[at]=work.positions[at-1]; at--;
				}
				work.alignments[at]=result; work.order[at]=rank; work.positions[at]=k; feasible++;
			}
			for(int k=0; k<feasible; k++){
				final int rank=work.order[k];
				final HbmPositionModel.Result result=work.alignments[k];
				final Metrics m=work.winner<0 ? work.metrics : work.candidateMetrics;
				metrics(query, references[rank], result, coreStart[rank], coreEnd[rank], m);
				work.retainRecorded(rank,result.score,m);
				if(capture!=null){capture.record(work.positions[k], result, m);}
				if(work.winner<0 && passes(m)){
					work.winner=rank; work.score64=result.score; work.start=result.start; work.end=result.end;
					if(capture==null){return rank;}
				}
			}
			if(work.winner<0){work.metrics.clear();}
			return work.winner;
		}finally{
			//Paths live only for this query, including early winners and errors.
			Arrays.fill(work.alignments, null);
		}
	}

	/** Evaluates one fixed family using a recorded full-query path.
	 * This is the cascade refinement callback, not a new shortlist or selection policy.
	 * Retains primitive metrics in scratch, not the path itself. An aligned candidate
	 * that fails eligibility clears winner metrics but retains lastRecorded evidence;
	 * a length rejection produces no recorded alignment evidence.
	 * scored is zero here; recorded counts the candidate evaluation. In select(),
	 * scored and recorded both count the same retained paths and must not be added.
	 */
	public int selectOneRecorded(byte[] query,int rank,Scratch work){
		require(query!=null && query.length>0 && rank>=0 && rank<references.length && work!=null
			&& work.order.length>=1 && work.seen.length==references.length,
			"Single-family refinement requires a bound family and its worker-owned scratch");
		work.reset();
		final int coreLength=coreEnd[rank]-coreStart[rank]+1;
		if(!lengthCanPass(query.length,coreLength)){work.lengthRejected=1;return -1;}
		final HbmPositionModel.Result result=model(rank).align(query,true,bandFraction(rank));work.recorded=1;
		metrics(query,references[rank],result,coreStart[rank],coreEnd[rank],work.metrics);
		work.retainRecorded(rank,result.score,work.metrics);
		final boolean accepted=passes(work.metrics);
		if(!accepted){work.metrics.clear();return -1;}
		work.winner=rank;work.score64=result.score;work.start=result.start;work.end=result.end;
		return rank;
	}

	/** Separate bounded-tail entry point; ordinary select() retains its full-query rules. */
	public boolean tailLengthCanPass(int queryLength, int rank, HbmTailGate.Policy policy){
		require(queryLength>0 && rank>=0 && rank<references.length && policy!=null,
			"Tail feasibility requires a positive query, bound family rank and policy");
		//HbmTailGate.evaluate divides pairedCore by the core/window intersection,
		//not full query length: an arbitrarily long left query prefix may clip.
		final int cappedStart=Math.max(coreStart[rank], references[rank].length-policy.maxLength);
		final int coreLength=Math.max(0, coreEnd[rank]-cappedStart+1);
		final int maxPaired=Math.min(Math.min(queryLength, policy.maxLength), coreLength);
		return coreLength>0 && maxPaired>=policy.minPaired
			&& (float)(maxPaired/(double)coreLength)>=policy.minCoverage;
	}

	/** Separate bounded-tail entry point; ordinary select() retains its full-query rules. */
	public HbmPositionModel.TailResult alignTail(byte[] query, int rank, int cap, boolean record){
		require(rank>=0 && rank<references.length, "Tail family rank exceeds the bound reference");
		return model(rank).alignTail(query, cap, record);
	}
	public int evaluateTail(byte[] query, int rank, HbmPositionModel.TailResult alignment,
			HbmTailGate.Policy policy, HbmTailGate.Metrics metrics){
		require(rank>=0 && rank<references.length, "Tail family rank exceeds the bound reference");
		final int status=HbmTailGate.evaluate(query, references[rank], alignment, coreStart[rank], coreEnd[rank], policy, metrics);
		if(policy.profileEvidence && alignment!=null){
			metrics.terminalScore64=tailWindowScore(query, rank, alignment, policy.terminalWindow);
			if(status==HbmTailGate.SUPPORTED && metrics.terminalScore64<=0){return metrics.status=HbmTailGate.UNSUPPORTED_END;}
		}
		return status;
	}

	/** Diagnostic score along the recorded path for the last window query residues.
	 * Includes deletions at/after the window boundary and trailing gaps. Clipped
	 * query residues contribute nothing. This is not an independent local alignment
	 * or an acceptance rule; units are profile half-bits times64, including clipping.
	 */
	public int tailWindowScore(byte[] query, int rank, HbmPositionModel.TailResult a, int window){
		require(query!=null && query.length>0 && rank>=0 && rank<references.length && window>0
			&& a!=null && a.path!=null && a.path.length>0, "Tail-window score needs a recorded path, positive window and valid family");
		int q=a.queryStart, r=a.start;
		final int first=Math.max(0, query.length-window), n=references[rank].length;
		require(q>=0 && q<query.length && r>=0 && r<n && a.queryEnd==query.length-1 && a.end==n-1,
			"Tail-window coordinates must consume both sequence ends");
		final HbmPositionModel profile=model(rank);
		long score=0;
		for(byte op : a.path){
			final boolean include=q>=first;
			if(op=='m'){
				require(q<query.length && r<n, "Paired tail-window column exceeds sequence bounds");
				if(include){score+=profile.scoreAt(query[q], r);} q++; r++;
			}else if(op=='I'){if(include){score-=HbmPositionModel.GAP;} q++;}
			else if(op=='D'){if(include){score-=HbmPositionModel.GAP;} r++;}
			else{throw new IllegalArgumentException("Unknown tail-window operation: "+(char)op);}
			require(q<=query.length && r<=n, "Tail-window gap exceeds sequence bounds");
		}
		require(q==query.length && r==n && score>=Integer.MIN_VALUE && score<=Integer.MAX_VALUE,
			"Tail-window path must consume both ends and preserve the integer score range");
		return (int)score;
	}

	/** Paired columns cannot exceed either query length or core length, even with gaps. */
	public static boolean lengthCanPass(int queryLength, int coreLength){
		require(queryLength>0 && coreLength>0, "Positive sequence lengths are required for coverage");
		return (float)(Math.min(queryLength, coreLength)/(double)Math.max(queryLength, coreLength))>=MIN_COVERAGE;
	}

	/**
	 * Whole-path identity includes gap columns and excludes X identities, matching
	 * AAAlignment.pident. Coverage follows ProteinSearcher.constructionCoreMetrics:
	 * paired m columns inside the core, divided by each length or their maximum.
	 * Both metrics are rounded to float32 before the inclusive construction gates.
	 */
	public static void metrics(byte[] query, byte[] ref, HbmPositionModel.Result alignment, int first, int last, Metrics out){
		require(query!=null && ref!=null && query.length>0 && alignment!=null && alignment.path!=null && alignment.path.length>0 && out!=null,
			"Competitive metrics require nonempty sequences and a recorded full-query path");
		require(first>=0 && last>=first && last<ref.length && alignment.start>=0 && alignment.end>=alignment.start && alignment.end<ref.length,
			"Competitive path/core coordinates exceed the reference");
		int q=0, r=alignment.start, identities=0, paired=0;
		for(byte op : alignment.path){
			if(op=='m'){
				require(q<query.length && r<ref.length, "Competitive paired column exceeds sequence bounds");
				if(query[q]==ref[r] && query[q]>=0 && query[q]<20){identities++;}
				if(r>=first && r<=last){paired++;}
				q++; r++;
			}else if(op=='I'){q++;}
			else if(op=='D'){r++;}
			else{throw new IllegalArgumentException("Unknown competitive path operation: "+(char)op);}
			require(q<=query.length && r<=ref.length, "Competitive path exceeds sequence bounds");
		}
		final int coreLength=last-first+1;
		require(q==query.length && r==alignment.end+1 && paired<=query.length && paired<=coreLength,
			"Competitive path must consume the full query and declared reference span exactly");
		out.identity=(float)(100.0*identities/alignment.path.length);
		out.coverageQ=(float)(paired/(double)query.length); out.coverageT=(float)(paired/(double)coreLength);
		out.coverage=(float)(paired/(double)Math.max(query.length, coreLength)); out.paired=paired;
	}

	public static boolean passes(Metrics m){return m.identity>=MIN_IDENTITY && m.coverage>=MIN_COVERAGE;}
	static boolean better(int score, String id, int oldScore, String oldId){return score>oldScore || (score==oldScore && id.compareTo(oldId)<0);}
	private static void require(boolean ok, String message){if(!ok){throw new IllegalArgumentException(message);}}
	private HbmPositionModel model(final int rank){return models==null ? lazyModels.model(rank) : models[rank];}
	/**
	 * Counts actual score matrices, so repeated refinement calls are not mistaken for distinct families.
	 *
	 * Includes all eager matrices and completed lazy derivations, including
	 * those shared with other policy views.
	 */
	public int materializedProfileCount(){return lazyModels==null ? references.length : lazyModels.materializedCount();}

	/** Reusable metrics; valid as winner evidence only when select returns a nonnegative index. */
	public static final class Metrics{
		public float identity, coverageQ, coverageT, coverage;
		public int paired;
		void clear(){identity=coverageQ=coverageT=coverage=Float.NaN; paired=0;}
	}

	/**
	 * Reused by one caller; entries are in original shortlist order, zero based.
	 * After a successful capture, aligned=false means the fixed length-feasibility test rejected the candidate.
	 * Only the first count entries are valid. Later select calls overwrite them.
	 *
	 * A failure may leave partial evidence.
	 */
	public static final class Candidates{
		public Candidates(final int capacity){
			require(capacity>0, "Candidate evidence requires a positive bounded shortlist capacity");
			ranks=new int[capacity]; score64=new int[capacity]; start=new int[capacity]; end=new int[capacity];
			aligned=new boolean[capacity]; identity=new float[capacity]; coverageQ=new float[capacity];
			coverageT=new float[capacity]; coverage=new float[capacity];
		}
		private void reset(final int[] shortlist, final int n){
			require(n<=ranks.length, "Candidate evidence must fit the actual shortlist without truncation");
			count=n; System.arraycopy(shortlist, 0, ranks, 0, n);
			Arrays.fill(aligned, 0, n, false); Arrays.fill(score64, 0, n, Integer.MIN_VALUE);
			Arrays.fill(start, 0, n, -1); Arrays.fill(end, 0, n, -1);
			Arrays.fill(identity, 0, n, Float.NaN); Arrays.fill(coverageQ, 0, n, Float.NaN);
			Arrays.fill(coverageT, 0, n, Float.NaN); Arrays.fill(coverage, 0, n, Float.NaN);
		}
		private void record(final int position, final HbmPositionModel.Result result, final Metrics m){
			assert(position>=0 && position<count && !aligned[position]) : "Each feasible shortlist candidate contributes evidence exactly once";
			aligned[position]=true; score64[position]=result.score; start[position]=result.start; end[position]=result.end;
			identity[position]=m.identity; coverageQ[position]=m.coverageQ;
			coverageT[position]=m.coverageT; coverage[position]=m.coverage;
		}
		public int count;
		public final int[] ranks, score64, start, end;
		public final boolean[] aligned;
		public final float[] identity, coverageQ, coverageT, coverage;
	}

	/** One per worker; select overwrites prior results, arrays and counts. No per-candidate sorting objects. */
	public static final class Scratch{
		public Scratch(int families, int shortlistCapacity){
			require(families>0 && shortlistCapacity>0 && shortlistCapacity<=families, "Invalid competitive scratch capacity");
			seen=new int[families]; order=new int[shortlistCapacity]; positions=new int[shortlistCapacity];
			alignments=new HbmPositionModel.Result[shortlistCapacity];
		}
		private void reset(){
			if(generation==Integer.MAX_VALUE){Arrays.fill(seen, 0); generation=0;} generation++;
			winner=-1; score64=Integer.MIN_VALUE; start=end=-1; scored=recorded=lengthRejected=0; metrics.clear();
			lastRecordedRank=-1; lastRecordedScore64=lastRecordedPaired=0;
			lastRecordedIdentity=lastRecordedCoverageQ=lastRecordedCoverageT=lastRecordedCoverage=0;
		}
		/** Retains measured evidence even when eligibility rejects the candidate.
		 * Capture may continue after the winner, so the supplied metrics can be the
		 * separate candidate scratch rather than the preserved winner's metrics.
		 */
		private void retainRecorded(final int rank,final int score,final Metrics measured){
			require(recorded>0 && rank>=0 && rank<seen.length && measured!=null,
				"Retained evidence must come from an existing recorded alignment of a bound family");
			lastRecordedRank=rank; lastRecordedScore64=score; lastRecordedPaired=measured.paired;
			lastRecordedIdentity=measured.identity; lastRecordedCoverageQ=measured.coverageQ;
			lastRecordedCoverageT=measured.coverageT; lastRecordedCoverage=measured.coverage;
		}
		public int winner=-1, score64=Integer.MIN_VALUE, start=-1, end=-1, scored, recorded, lengthRejected;
		public int lastRecordedRank=-1, lastRecordedScore64,lastRecordedPaired;
		public float lastRecordedIdentity,lastRecordedCoverageQ,lastRecordedCoverageT,lastRecordedCoverage;
		public final Metrics metrics=new Metrics();
		private final Metrics candidateMetrics=new Metrics();
		private final int[] seen, order, positions;
		private final HbmPositionModel.Result[] alignments;
		private int generation;
	}

	public static final float MIN_IDENTITY=40.612846f, MIN_COVERAGE=0.8f;
	private final String[] repIds;
	private final byte[][] references;
	private final HbmPositionModel[] models;
	private final HbmBundleLoader.PositionModels lazyModels;
	private final int[] coreStart, coreEnd;
	private final double bandFraction;
	private final boolean[] denseFamilies;
}
