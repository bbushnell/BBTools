package prot.cluster;

import java.util.Arrays;

/** Immutable similarity decision or signed placement, with explicit residue/token trace units. */
public final class TailAlignmentDecision {

	/** Accepted candidates sort by better normalized score, then identity, score and stable ID. */
	public static int compareAccepted(TailAlignmentDecision a,int familyIdA,
			TailAlignmentDecision b,int familyIdB){
		if(!a.accepted() || !b.accepted()){
			throw new IllegalArgumentException("Best-match comparison requires two accepted candidates");
		}
		int c=Double.compare(b.scoreRatio, a.scoreRatio);
		if(c!=0){return c;}
		c=Double.compare(b.identity, a.identity);
		if(c!=0){return c;}
		if(a.score!=b.score){return a.score>b.score ? -1 : 1;}
		return familyIdA<familyIdB ? -1 : familyIdA==familyIdB ? 0 : 1;
	}

	static TailAlignmentDecision reject(Reason reason){
		return new TailAlignmentDecision(reason,-1,-1,-1,-1,0,0,0,0,0,0,0,0,0,0,null);
	}

	static TailAlignmentDecision of(Reason reason,int score,int queryStart,int queryEnd,
			int referenceStart,int referenceEnd,int columns,int paired,int identities,
			int alignedSelfScore,int denominatorSelfScore,double identity,double scoreRatio,
			byte[] path){
		return new TailAlignmentDecision(reason,score,queryStart,queryEnd,referenceStart,
			referenceEnd,span(queryStart,queryEnd),span(referenceStart,referenceEnd),
			columns,paired,identities,alignedSelfScore,denominatorSelfScore,identity,
			scoreRatio,path);
	}

	private TailAlignmentDecision(Reason reason_,int score_,int queryStart_,int queryEnd_,
			int referenceStart_,int referenceEnd_,int querySpan_,int referenceSpan_,
			int columns_,int paired_,int identities_,int alignedSelfScore_,
			int denominatorSelfScore_,double identity_,double scoreRatio_,byte[] path_){
		this(reason_,score_,queryStart_,queryEnd_,referenceStart_,referenceEnd_,querySpan_,referenceSpan_,
			columns_,paired_,identities_,alignedSelfScore_,denominatorSelfScore_,identity_,scoreRatio_,path_,0,false);
	}

	static TailAlignmentDecision of(Reason reason,int score,int queryStart,int queryEnd,
			int referenceStart,int referenceEnd,int columns,int paired,int identities,
			int alignedSelfScore,int denominatorSelfScore,double identity,double scoreRatio,
			byte[] path,double information,boolean informationMeasured){
		return new TailAlignmentDecision(reason,score,queryStart,queryEnd,referenceStart,referenceEnd,
			span(queryStart,queryEnd),span(referenceStart,referenceEnd),columns,paired,identities,
			alignedSelfScore,denominatorSelfScore,identity,scoreRatio,path,information,informationMeasured);
	}

	private TailAlignmentDecision(Reason reason_,int score_,int queryStart_,int queryEnd_,
			int referenceStart_,int referenceEnd_,int querySpan_,int referenceSpan_,
			int columns_,int paired_,int identities_,int alignedSelfScore_,
			int denominatorSelfScore_,double identity_,double scoreRatio_,byte[] path_,
			double information_,boolean informationMeasured_){
		this(reason_,score_,queryStart_,queryEnd_,referenceStart_,referenceEnd_,querySpan_,referenceSpan_,
			columns_,paired_,identities_,alignedSelfScore_,denominatorSelfScore_,identity_,scoreRatio_,path_,
			information_,informationMeasured_,PathUnit.RESIDUE,queryStart_,queryEnd_,referenceStart_,referenceEnd_);
	}

	/** A token trace has residue bounding coordinates but is never a residue placement path.
	 * Token endpoints and residue bounds are inclusive. Token index i covers residues i and i+1,
	 * so the residue interval ends one position beyond the last token index. */
	static TailAlignmentDecision ofTokens(Reason reason,int score,int queryStart,int queryEnd,
			int referenceStart,int referenceEnd,int columns,int paired,int identities,
			int alignedSelfScore,int denominatorSelfScore,double identity,double scoreRatio,byte[] path){
		final int queryBoundEnd=queryStart<0 ? -1 : Math.addExact(queryEnd,1);
		final int referenceBoundEnd=referenceStart<0 ? -1 : Math.addExact(referenceEnd,1);
		return new TailAlignmentDecision(reason,score,queryStart,queryBoundEnd,referenceStart,referenceBoundEnd,
			span(queryStart,queryBoundEnd),span(referenceStart,referenceBoundEnd),columns,paired,identities,
			alignedSelfScore,denominatorSelfScore,identity,scoreRatio,path,0,false,PathUnit.DIMER_TOKEN,
			queryStart,queryEnd,referenceStart,referenceEnd);
	}

	/** Stores both coordinate frames so a caller cannot infer residue pairing from token bounds. */
	private TailAlignmentDecision(Reason reason_,int score_,int queryStart_,int queryEnd_,
			int referenceStart_,int referenceEnd_,int querySpan_,int referenceSpan_,
			int columns_,int paired_,int identities_,int alignedSelfScore_,
			int denominatorSelfScore_,double identity_,double scoreRatio_,byte[] path_,
			double information_,boolean informationMeasured_,PathUnit pathUnit_,int pathQueryStart_,
			int pathQueryEnd_,int pathReferenceStart_,int pathReferenceEnd_){
		if(reason_==null){throw new IllegalArgumentException("Tail gate reason is required");}
		if(pathUnit_==null){throw new IllegalArgumentException("Trace coordinate units are required");}
		if(!Double.isFinite(information_) || information_<0 || !informationMeasured_ && information_!=0){
			throw new IllegalArgumentException("Information must be finite, nonnegative and zero when unmeasured");
		}
		information=information_;informationMeasured=informationMeasured_;
		reason=reason_; score=score_; queryStart=queryStart_; queryEnd=queryEnd_;
		referenceStart=referenceStart_; referenceEnd=referenceEnd_; querySpan=querySpan_;
		referenceSpan=referenceSpan_; columns=columns_; paired=paired_;
		identities=identities_; alignedSelfScore=alignedSelfScore_;
		denominatorSelfScore=denominatorSelfScore_; identity=identity_;
		scoreRatio=scoreRatio_;
		scoreRatioAvailable=alignedSelfScore_>0 && denominatorSelfScore_>0;
		path=path_==null ? null : path_.clone();
		pathUnit=pathUnit_;
		pathQueryStart=pathQueryStart_;pathQueryEnd=pathQueryEnd_;
		pathReferenceStart=pathReferenceStart_;pathReferenceEnd=pathReferenceEnd_;
	}

	private static int span(int start,int end){return start<0 || end<start ? 0 : end-start+1;}

	/** True only when the pair passed every configured gate. */
	public boolean accepted(){return reason==Reason.ACCEPT;}
	/** A structurally validated residue or token placement is never a similarity acceptance decision. */
	public boolean placement(){return reason==Reason.PLACEMENT;}

	/** Defensive path copy for fixture checks and graph construction. */
	public byte[] path(){return path==null ? null : path.clone();}
	byte[] pathUnsafe(){return path;}

	public final Reason reason;
	/** General bounds/spans always describe residues; token paths have a separate coordinate frame. */
	public final int score, queryStart, queryEnd, referenceStart, referenceEnd;
	/** Bounding spans are measured in original residues. */
	public final int querySpan, referenceSpan;
	/** Columns, paired and identities count operations in pathUnit, not inferred residue pairs.
	 * These are the total trace columns, the columns consuming both inputs, and the identities,
	 * respectively, in the unit specified by {@link #pathUnit}. */
	public final int columns, paired, identities;
	public enum PathUnit{RESIDUE,DIMER_TOKEN}
	public final PathUnit pathUnit;
	public final int pathQueryStart,pathQueryEnd,pathReferenceStart,pathReferenceEnd;
	public final int alignedSelfScore, denominatorSelfScore;
	public final double identity;
	/** Normalized similarity when available; otherwise inactive zero storage, never a measured ratio. */
	public final double scoreRatio;
	/** Signed placements can be valid when self normalization is unavailable; strict acceptance cannot. */
	public final boolean scoreRatioAvailable;
	public final double information;
	public final boolean informationMeasured;
	private final byte[] path;

	public enum Reason {
		ACCEPT,
		NO_ALIGNMENT,
		QUERY_SPAN_SHORT,
		REFERENCE_SPAN_SHORT,
		IDENTITY_LOW,
		SCORE_RATIO_LOW,
		NONPOSITIVE_SCORE,
		PAIRED_SPAN_SHORT,
		PLACEMENT
	}

	@Override
	public String toString(){
		return reason+" score="+score+" query="+queryStart+"-"+queryEnd+
			" reference="+referenceStart+"-"+referenceEnd+" columns="+columns+
			" paired="+paired+" identities="+identities+" identity="+identity+
			" alignedSelf="+alignedSelfScore+" denominatorSelf="+denominatorSelfScore+
			" scoreRatio="+(placement() && !scoreRatioAvailable ? "unavailable" : Double.toString(scoreRatio))+
			(pathUnit==PathUnit.RESIDUE ? "" : " pathUnit="+pathUnit);
	}

	@Override
	public int hashCode(){
		int hash=reason.hashCode();
		hash=31*hash+score;
		hash=31*hash+queryStart;
		hash=31*hash+queryEnd;
		hash=31*hash+referenceStart;
		hash=31*hash+referenceEnd;
		hash=31*hash+columns;
		hash=31*hash+paired;
		hash=31*hash+identities;
		hash=31*hash+alignedSelfScore;
		hash=31*hash+denominatorSelfScore;
		long bits=Double.doubleToLongBits(identity);
		hash=31*hash+(int)(bits^(bits>>>32));
		bits=Double.doubleToLongBits(scoreRatio);
		hash=31*hash+(int)(bits^(bits>>>32));
		hash=31*hash+Arrays.hashCode(path);
		if(informationMeasured){
			bits=Double.doubleToLongBits(information);
			hash=31*hash+(int)(bits^(bits>>>32));
			hash=31*hash+1;
		}
		if(pathUnit!=PathUnit.RESIDUE){
			hash=31*hash+pathUnit.ordinal();
			hash=31*hash+pathQueryStart;hash=31*hash+pathQueryEnd;
			hash=31*hash+pathReferenceStart;hash=31*hash+pathReferenceEnd;
		}
		return hash;
	}

	@Override
	public boolean equals(Object other){
		if(this==other){return true;}
		if(!(other instanceof TailAlignmentDecision)){return false;}
		final TailAlignmentDecision t=(TailAlignmentDecision)other;
		return pathUnit==t.pathUnit && pathQueryStart==t.pathQueryStart && pathQueryEnd==t.pathQueryEnd &&
			pathReferenceStart==t.pathReferenceStart && pathReferenceEnd==t.pathReferenceEnd &&
			reason==t.reason && score==t.score && queryStart==t.queryStart &&
			queryEnd==t.queryEnd && referenceStart==t.referenceStart &&
			referenceEnd==t.referenceEnd && querySpan==t.querySpan &&
			referenceSpan==t.referenceSpan && columns==t.columns && paired==t.paired &&
			identities==t.identities && alignedSelfScore==t.alignedSelfScore &&
			denominatorSelfScore==t.denominatorSelfScore &&
			Double.doubleToLongBits(identity)==Double.doubleToLongBits(t.identity) &&
			Double.doubleToLongBits(scoreRatio)==Double.doubleToLongBits(t.scoreRatio) &&
			informationMeasured==t.informationMeasured &&
			Double.doubleToLongBits(information)==Double.doubleToLongBits(t.information) &&
			Arrays.equals(path,t.path);
	}
}
