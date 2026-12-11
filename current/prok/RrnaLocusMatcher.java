package prok;

import java.util.ArrayList;

/** Public adapter to the frozen legacy rRNA grader's reciprocal one-to-one engine.
 * One instance represents one physical assembly and one RNA type. Coordinates
 * are positive, inclusive GFF coordinates; callers retain their own row metadata.
 * @author Brian Bushnell, Yoimiya
 */
public final class RrnaLocusMatcher {

	/** Adds one query interval in stable input order. */
	public void addCall(final String seqid, final int start, final int stop, final char strand){
		calls.add(locus(seqid, start, stop, strand));
	}

	/** Adds one eligible reference interval in stable input order. */
	public void addTruth(final String seqid, final int start, final int stop, final char strand){
		truth.add(locus(seqid, start, stop, strand));
	}

	/** Uses exactly the engine called by LegacyRrnaGffGrader, with half of BOTH
	 * interval lengths required. Unmatched queries with any qualifying edge are
	 * duplicates, separately reported by the legacy grader rather than ordinary FP. */
	public Result match(){
		final NcrnaGffFamilyGrader.MatchResult m=NcrnaGffFamilyGrader.matchOneToOne(calls, truth, 0.5f);
		int duplicates=0;
		for(final boolean b:m.callIsDuplicate){if(b){duplicates++;}}
		assert(m.matched<=calls.size() && m.matched<=truth.size()) : "One-to-one matching cannot consume more intervals than either input";
		return new Result(m.matched, truth.size()-m.matched, calls.size()-m.matched-duplicates, duplicates,
			m.callMatchedTruthIdx.clone());
	}

	/** Validates retained sequence identity before invoking the legacy coordinate checks. */
	private static NcrnaGffFamilyGrader.Locus locus(final String seqid, final int start, final int stop, final char strand){
		if(seqid==null || seqid.isEmpty() || seqid.equals(".")){throw new IllegalArgumentException("A locus requires its exact GFF sequence identity");}
		return new NcrnaGffFamilyGrader.Locus(seqid, "single_type", start, stop, strand);
	}

	/** Immutable counts; the query-to-truth map is returned defensively. */
	public static final class Result {
		private Result(final int tp_, final int fn_, final int fp_, final int duplicates_, final int[] map_){
			tp=tp_; fn=fn_; fp=fp_; duplicates=duplicates_; map=map_;
		}
		public int[] callToTruth(){return map.clone();}
		public final int tp, fn, fp, duplicates;
		private final int[] map;
	}

	private final ArrayList<NcrnaGffFamilyGrader.Locus> calls=new ArrayList<NcrnaGffFamilyGrader.Locus>();
	private final ArrayList<NcrnaGffFamilyGrader.Locus> truth=new ArrayList<NcrnaGffFamilyGrader.Locus>();
}
