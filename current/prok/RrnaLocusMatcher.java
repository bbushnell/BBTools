package prok;

import java.util.ArrayList;

/**
 * Public adapter to the frozen legacy rRNA grader's reciprocal one-to-one engine.
 * One instance represents one physical assembly and one RNA type. Coordinates
 * are positive, inclusive GFF coordinates; callers retain their own row metadata.
 *
 * Accumulates intervals for the reciprocal one-to-one engine used by
 * {@link LegacyRrnaGffGrader}. Each instance starts empty and belongs to one
 * physical assembly and RNA type; callers select eligible rows before adding
 * them and retain their metadata. Assembly/type membership is not checked here.
 * Coordinates are positive, 1-based inclusive GFF coordinates on a linear sequence.
 * Sequence identities and strands must match exactly; '.' matches only '.'.
 * Additions retain their insertion indices, including repeated identical intervals.
 * Matching keeps both input lists and returns an independent result snapshot.
 * There is no reset; use a new instance for another assembly or type. Instances
 * are mutable and unsynchronized, so additions and matching require exclusive use.
 *
 * @author Brian Bushnell, Yoimiya
 */
public final class RrnaLocusMatcher{

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Adds one query interval in stable input order.
	 *
	 * Assigns the next zero-based call index.
	 *
	 * @param seqid Exact sequence identity; nonnull, nonempty and not "."
	 * @param start Inclusive first base, at least 1
	 * @param stop Inclusive last base, at least start
	 * @param strand Literal '+', '-' or '.'; no wildcard interpretation
	 * @throws IllegalArgumentException If identity, coordinates or strand are invalid
	 */
	public void addCall(final String seqid, final int start, final int stop, final char strand){
		calls.add(locus(seqid, start, stop, strand));
	}

	/**
	 * Adds one eligible reference interval in stable input order.
	 *
	 * Assigns the next zero-based truth index.
	 *
	 * @param seqid Exact sequence identity; nonnull, nonempty and not "."
	 * @param start Inclusive first base, at least 1
	 * @param stop Inclusive last base, at least start
	 * @param strand Literal '+', '-' or '.'; no wildcard interpretation
	 * @throws IllegalArgumentException If identity, coordinates or strand are invalid
	 */
	public void addTruth(final String seqid, final int start, final int stop, final char strand){
		truth.add(locus(seqid, start, stop, strand));
	}

	/**
	 * Uses exactly the engine called by LegacyRrnaGffGrader, with half of BOTH
	 * interval lengths required. Unmatched queries with any qualifying edge are
	 * duplicates, separately reported by the legacy grader rather than ordinary FP.
	 *
	 * Matches all accumulated calls and references using maximum-cardinality
	 * one-to-one matching. A qualifying pair has the same sequence and strand,
	 * with overlap at least 0.5 times each inclusive interval length. Calls are
	 * processed in insertion order; candidate edges use decreasing overlap, then
	 * truth insertion order for ties. Augmenting paths may reassign earlier pairs.
	 * Unmatched queries with any qualifying edge count as duplicates, separately
	 * from ordinary false positives. Matching neither removes nor clears inputs;
	 * later additions are included in the next match without changing prior results.
	 *
	 * @return Independent counts and call-to-truth mapping for the current inputs
	 */
	public Result match(){
		final NcrnaGffFamilyGrader.MatchResult m=NcrnaGffFamilyGrader.matchOneToOne(calls, truth, 0.5f);
		int duplicates=0;
		for(final boolean b:m.callIsDuplicate){if(b){duplicates++;}}
		assert(m.matched<=calls.size() && m.matched<=truth.size()) : "One-to-one matching cannot consume more intervals than either input";
		return new Result(m.matched, truth.size()-m.matched, calls.size()-m.matched-duplicates, duplicates,
			m.callMatchedTruthIdx.clone());
	}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Validates retained sequence identity before invoking the legacy coordinate checks.
	 *
	 * The common family label carries no caller metadata or eligibility filtering.
	 */
	private static NcrnaGffFamilyGrader.Locus locus(final String seqid, final int start, final int stop, final char strand){
		if(seqid==null || seqid.isEmpty() || seqid.equals(".")){throw new IllegalArgumentException("A locus requires its exact GFF sequence identity");}
		return new NcrnaGffFamilyGrader.Locus(seqid, "single_type", start, stop, strand);
	}

	/*--------------------------------------------------------------*/
	/*----------------        Inner Classes         ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Immutable counts; the query-to-truth map is returned defensively.
	 *
	 * The counts conserve the query and reference interval totals. The returned
	 * mapping is independent of later matches.
	 */
	public static final class Result{
		/** Takes ownership of the private map copy supplied by match(). */
		private Result(final int tp_, final int fn_, final int fp_, final int duplicates_, final int[] map_){
			tp=tp_; fn=fn_; fp=fp_; duplicates=duplicates_; map=map_;
		}
		/** Returns a fresh array indexed by original call insertion order. Each value
		 * is the zero-based truth insertion index, or -1 for any unmatched call,
		 * including duplicates. Changing the returned array cannot change this result.
		 */
		public int[] callToTruth(){return map.clone();}
		/** Number of one-to-one matched pairs. */
		public final int tp;
		/** Number of unmatched reference intervals. */
		public final int fn;
		/** Number of unmatched queries with no qualifying reference edge. */
		public final int fp;
		/** Number of unmatched queries with at least one qualifying reference edge. */
		public final int duplicates;
		/** Owned call-index to truth-index mapping, with -1 for unmatched queries. */
		private final int[] map;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Owned query loci in insertion order; retained across matching calls. */
	private final ArrayList<NcrnaGffFamilyGrader.Locus> calls=new ArrayList<NcrnaGffFamilyGrader.Locus>();
	/** Owned eligible reference loci in insertion order; retained across matches. */
	private final ArrayList<NcrnaGffFamilyGrader.Locus> truth=new ArrayList<NcrnaGffFamilyGrader.Locus>();
}
