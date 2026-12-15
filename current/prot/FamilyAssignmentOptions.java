package prot;

/** Immutable formula, filter and selection binding shared by construction and runtime assignment.
 * Candidate sources provide raw split hits and descriptors provide family-specific gates; this
 * object only carries caller-selected arithmetic and global traversal policy.
 * Referenced normalization, alignment and GC policies are borrowed without copying;
 * keep them stable while workers share this binding. No per-query scratch is stored here.
 */
public final class FamilyAssignmentOptions{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Legacy linear-GC binding with query coverage, diagonal filtering and pseudo ranking disabled. */
	public FamilyAssignmentOptions(final double memberWeightA_, final double consensusWeightB_,
			final double diagonalWeightC_, final double hitFloor_, final int shortlist_,
			final boolean bestAlignedCompatibility_, final boolean scalarGates_, final boolean gcEnabled_,
			final FamilyTailCascade.ScalarBounds scalarBounds_, final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_, final double gcLambda_, final int minQueryLength_, final int maxQueryLength_){
		this(memberWeightA_, consensusWeightB_, diagonalWeightC_, hitFloor_, shortlist_,
			bestAlignedCompatibility_, scalarGates_, gcEnabled_, scalarBounds_, alignmentMetric_,
			hydroWeight_, gcLambda_, 0, QueryCoverageRoutes.IDENTITY, minQueryLength_, maxQueryLength_);
	}

	/** Legacy linear-GC binding with the query-coverage floor applied only to identity acceptance. */
	public FamilyAssignmentOptions(final double memberWeightA_, final double consensusWeightB_,
			final double diagonalWeightC_, final double hitFloor_, final int shortlist_,
			final boolean bestAlignedCompatibility_, final boolean scalarGates_, final boolean gcEnabled_,
			final FamilyTailCascade.ScalarBounds scalarBounds_, final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_, final double gcLambda_, final double queryCoverage_,
			final int minQueryLength_, final int maxQueryLength_){
		this(memberWeightA_, consensusWeightB_, diagonalWeightC_, hitFloor_, shortlist_,
			bestAlignedCompatibility_, scalarGates_, gcEnabled_, scalarBounds_, alignmentMetric_,
			hydroWeight_, gcLambda_, queryCoverage_, QueryCoverageRoutes.IDENTITY, minQueryLength_, maxQueryLength_);
	}

	/** Bind global admission/ranking settings and an explicit query-coverage route.
	 * The legacy GC adapter leaves family filtering to descriptors and starts with exponent one.
	 * Diagonal filtering and pseudo ranking remain disabled until a derived binding enables them.
	 * @param memberWeightA_ Nonnegative multiplier for member-sketch hits.
	 * @param consensusWeightB_ Nonnegative multiplier for consensus-sketch hits.
	 * @param diagonalWeightC_ Nonnegative multiplier for the adapter's diagonal ranking score.
	 * @param hitFloor_ Nonnegative floor on weighted member-plus-consensus hits.
	 * @param shortlist_ Positive cap on the ordinary ranked alignment shortlist.
	 * @param bestAlignedCompatibility_ Select the historical best-aligned compatibility policy.
	 * @param scalarGates_ Enable available family scalar-interval gates.
	 * @param gcEnabled_ Enable the historical descriptor-driven GC policy.
	 * @param scalarBounds_ Nonnull borrowed population normalization for combined25 features.
	 * @param alignmentMetric_ Nonnull borrowed alignment geometry and scoring policy.
	 * @param hydroWeight_ Nonnegative weight of the hydrophobicity ranking term.
	 * @param gcLambda_ Nonnegative GC ranking coefficient; must be zero when GC is disabled.
	 * @param queryCoverage_ Minimum aligned query fraction in [0,1]; zero disables this floor.
	 * @param queryCoverageRoutes_ Identity-only or both identity and score acceptance routes.
	 * @param minQueryLength_ Positive inclusive query-length minimum, in amino acids.
	 * @param maxQueryLength_ Inclusive query-length maximum, no smaller than the minimum.
	 * @throws IllegalArgumentException If a required binding or parameter domain is invalid.
	 */
	public FamilyAssignmentOptions(final double memberWeightA_, final double consensusWeightB_,
			final double diagonalWeightC_, final double hitFloor_, final int shortlist_,
			final boolean bestAlignedCompatibility_, final boolean scalarGates_, final boolean gcEnabled_,
			final FamilyTailCascade.ScalarBounds scalarBounds_, final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_, final double gcLambda_, final double queryCoverage_,
			final QueryCoverageRoutes queryCoverageRoutes_, final int minQueryLength_, final int maxQueryLength_){
		this(memberWeightA_, consensusWeightB_, diagonalWeightC_, hitFloor_, shortlist_, bestAlignedCompatibility_,
			scalarGates_, FamilyGcPolicy.legacyAssignment(gcEnabled_, gcLambda_, 1), scalarBounds_, alignmentMetric_,
			hydroWeight_, queryCoverage_, queryCoverageRoutes_, minQueryLength_, maxQueryLength_);
	}

	/** Full immutable binding; existing signatures retain the historical linear GC penalty. */
	private FamilyAssignmentOptions(final double memberWeightA_, final double consensusWeightB_,
			final double diagonalWeightC_, final double hitFloor_, final int shortlist_,
			final boolean bestAlignedCompatibility_, final boolean scalarGates_, final FamilyGcPolicy gcPolicy_,
			final FamilyTailCascade.ScalarBounds scalarBounds_, final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_, final double queryCoverage_,
			final QueryCoverageRoutes queryCoverageRoutes_, final int minQueryLength_, final int maxQueryLength_){
		this(memberWeightA_, consensusWeightB_, diagonalWeightC_, hitFloor_, shortlist_, bestAlignedCompatibility_,
			scalarGates_, gcPolicy_, scalarBounds_, alignmentMetric_, hydroWeight_, queryCoverage_,
			queryCoverageRoutes_, minQueryLength_, maxQueryLength_, 0, 0, false, 0);
	}

	/** Carry diagonal-admission settings while retaining the historical ranking key. */
	private FamilyAssignmentOptions(final double memberWeightA_, final double consensusWeightB_,
			final double diagonalWeightC_, final double hitFloor_, final int shortlist_,
			final boolean bestAlignedCompatibility_, final boolean scalarGates_, final FamilyGcPolicy gcPolicy_,
			final FamilyTailCascade.ScalarBounds scalarBounds_, final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_, final double queryCoverage_,
			final QueryCoverageRoutes queryCoverageRoutes_, final int minQueryLength_, final int maxQueryLength_,
			final int diagonalFilterHits_, final int diagonalFilterSpan_,
			final boolean diagonalFilterTiered_, final double diagonalFilterBelowHits_){
		this(memberWeightA_, consensusWeightB_, diagonalWeightC_, hitFloor_, shortlist_, bestAlignedCompatibility_,
			scalarGates_, gcPolicy_, scalarBounds_, alignmentMetric_, hydroWeight_, queryCoverage_, queryCoverageRoutes_,
			minQueryLength_, maxQueryLength_, diagonalFilterHits_, diagonalFilterSpan_, diagonalFilterTiered_,
			diagonalFilterBelowHits_, PseudoRank.OFF, 0);
	}

	/** Complete immutable policy; every derived view preserves the pseudo ranking selection. */
	private FamilyAssignmentOptions(final double memberWeightA_, final double consensusWeightB_,
			final double diagonalWeightC_, final double hitFloor_, final int shortlist_,
			final boolean bestAlignedCompatibility_, final boolean scalarGates_, final FamilyGcPolicy gcPolicy_,
			final FamilyTailCascade.ScalarBounds scalarBounds_, final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_, final double queryCoverage_, final QueryCoverageRoutes queryCoverageRoutes_,
			final int minQueryLength_, final int maxQueryLength_, final int diagonalFilterHits_,
			final int diagonalFilterSpan_, final boolean diagonalFilterTiered_, final double diagonalFilterBelowHits_,
			final PseudoRank pseudoRank_, final double pseudoWeight_){
		require(pseudoRank_!=null, "Pseudo ranking requires an explicit mode, including OFF");
		requireFiniteNonnegative(pseudoWeight_, "pseudoWeight");
		require(pseudoRank_==PseudoRank.ADDITIVE || pseudoWeight_==0,
			"Only additive pseudo ranking accepts a nonzero weight");
		require(pseudoRank_==PseudoRank.OFF || alignmentMetric_!=null &&
			alignmentMetric_.scoring.kind==FamilyAlignmentScoring.Kind.PODSUM && diagonalWeightC_==0,
			"Pseudo ranking requires PODSUM and cannot silently combine with diagonal ranking");
		pseudoRank=pseudoRank_;pseudoWeight=pseudoWeight_;
		requireFiniteNonnegative(memberWeightA_, "memberWeightA");
		requireFiniteNonnegative(consensusWeightB_, "consensusWeightB");
		requireFiniteNonnegative(diagonalWeightC_, "diagonalWeightC");
		requireFiniteNonnegative(hitFloor_, "hitFloor");
		require(shortlist_>0, "shortlist must be positive");
		require(alignmentMetric_!=null, "alignmentMetric is required");
		requireFiniteNonnegative(hydroWeight_, "hydroWeight");
		require(gcPolicy_!=null, "Assignment must carry an explicit GC policy, including OFF");
		gcPolicy_.requireExecutable();
		require(!gcPolicy_.corrected() || gcPolicy_.minimumAa==minQueryLength_ && gcPolicy_.maximumAa==maxQueryLength_,
			"Corrected GC interval must match the exact assignment query interval");
		require(Double.isFinite(queryCoverage_) && queryCoverage_>=0 && queryCoverage_<=1,
			"Query coverage must be finite in [0,1]");
		require(queryCoverageRoutes_!=null, "Query coverage routes are required");
		require(scalarBounds_!=null, "Combined25 assignment requires population scalarBounds");
		require(minQueryLength_>=1 && maxQueryLength_>=minQueryLength_,
			"Query length bounds must be a positive inclusive interval");
		require(diagonalFilterHits_>=0 && diagonalFilterSpan_>=0,
			"Diagonal row filter requires nonnegative X/Y thresholds");
		require(!diagonalFilterTiered_ || Double.isFinite(diagonalFilterBelowHits_) && diagonalFilterBelowHits_>0,
			"A diagonal admission tier requires a finite positive weighted-hit boundary");
		memberWeightA=memberWeightA_;
		consensusWeightB=consensusWeightB_;
		diagonalWeightC=diagonalWeightC_;
		hitFloor=hitFloor_;
		shortlist=shortlist_;
		bestAlignedCompatibility=bestAlignedCompatibility_;
		scalarGates=scalarGates_;
		gcPolicy=gcPolicy_;
		gcEnabled=gcPolicy.enabled();
		scalarBounds=scalarBounds_;
		alignmentMetric=alignmentMetric_;
		hydroWeight=hydroWeight_;
		gcLambda=gcPolicy.lambda;
		gcExponent=gcPolicy.exponent;
		queryCoverage=queryCoverage_;
		queryCoverageRoutes=queryCoverageRoutes_;
		minQueryLength=minQueryLength_;
		maxQueryLength=maxQueryLength_;
		diagonalFilterHits=diagonalFilterHits_;
		diagonalFilterSpan=diagonalFilterSpan_;
		diagonalFilterTiered=diagonalFilterTiered_;
		diagonalFilterBelowHits=diagonalFilterBelowHits_;
	}

	/*--------------------------------------------------------------*/
	/*----------------       Derived Bindings       ----------------*/
	/*--------------------------------------------------------------*/

	/** Explicit shared selection mode for historical best-aligned compatibility runs.
	 * Change only the historical best-aligned selection flag; return this when unchanged. */
	public FamilyAssignmentOptions withBestAlignedCompatibility(final boolean enabled){
		return enabled==bestAlignedCompatibility ? this :
			new FamilyAssignmentOptions(memberWeightA, consensusWeightB, diagonalWeightC, hitFloor, shortlist,
				enabled, scalarGates, gcPolicy, scalarBounds, alignmentMetric, hydroWeight,
				queryCoverage, queryCoverageRoutes, minQueryLength, maxQueryLength,
				diagonalFilterHits, diagonalFilterSpan, diagonalFilterTiered, diagonalFilterBelowHits, pseudoRank, pseudoWeight);
	}

	/** Change only the GC exponent; this does not enable GC for a construction or caller route. */
	public FamilyAssignmentOptions withGcExponent(final double value){
		return withGcPolicy(gcPolicy.withExponent(value));
	}

	/** Replace the complete GC binding without losing filtering, interval or provenance semantics. */
	public FamilyAssignmentOptions withGcPolicy(final FamilyGcPolicy policy){
		require(policy!=null, "Cannot replace assignment GC with an absent policy");
		return gcPolicy.same(policy) ? this : new FamilyAssignmentOptions(memberWeightA, consensusWeightB,
			diagonalWeightC, hitFloor, shortlist, bestAlignedCompatibility, scalarGates, policy, scalarBounds,
			alignmentMetric, hydroWeight, queryCoverage, queryCoverageRoutes, minQueryLength, maxQueryLength,
			diagonalFilterHits, diagonalFilterSpan, diagonalFilterTiered, diagonalFilterBelowHits, pseudoRank, pseudoWeight);
	}

	/** Replace the nonnegative diagonal X/Y thresholds, preserving any existing hit tier.
	 * Zero hits disables this filter even when span is nonzero; unchanged thresholds return this. */
	public FamilyAssignmentOptions withDiagonalFilter(final int hits, final int span){
		return hits==diagonalFilterHits && span==diagonalFilterSpan ? this :
			new FamilyAssignmentOptions(memberWeightA, consensusWeightB, diagonalWeightC, hitFloor, shortlist,
				bestAlignedCompatibility, scalarGates, gcPolicy, scalarBounds, alignmentMetric, hydroWeight,
				queryCoverage, queryCoverageRoutes, minQueryLength, maxQueryLength, hits, span,
				diagonalFilterTiered, diagonalFilterBelowHits, pseudoRank, pseudoWeight);
	}

	/** Limits X/Y rejection to candidates strictly below this weighted admission-H boundary. */
	public FamilyAssignmentOptions withDiagonalFilterBelow(final double hits){
		require(Double.isFinite(hits) && hits>0, "diagonalfilterbelow must be finite and positive");
		return diagonalFilterTiered && hits==diagonalFilterBelowHits ? this :
			new FamilyAssignmentOptions(memberWeightA, consensusWeightB, diagonalWeightC, hitFloor, shortlist,
				bestAlignedCompatibility, scalarGates, gcPolicy, scalarBounds, alignmentMetric, hydroWeight,
				queryCoverage, queryCoverageRoutes, minQueryLength, maxQueryLength,
				diagonalFilterHits, diagonalFilterSpan, true, hits, pseudoRank, pseudoWeight);
	}

	/** Select the shared ranking key without changing admission, shortlist or final gates.
	 * Returns a new binding. Only ADDITIVE accepts nonzero weight;
	 * any enabled mode requires PODSUM and zero diagonal weight. */
	public FamilyAssignmentOptions withPseudoRanking(final PseudoRank mode, final double weight){
		return new FamilyAssignmentOptions(memberWeightA, consensusWeightB, diagonalWeightC, hitFloor, shortlist,
			bestAlignedCompatibility, scalarGates, gcPolicy, scalarBounds, alignmentMetric, hydroWeight,
			queryCoverage, queryCoverageRoutes, minQueryLength, maxQueryLength, diagonalFilterHits,
			diagonalFilterSpan, diagonalFilterTiered, diagonalFilterBelowHits, mode, weight);
	}

	/** OFF retains the historical pivot; SOLE uses raw pseudo score; ADDITIVE adds a weighted raw term. */
	public enum PseudoRank{
		OFF, SOLE, ADDITIVE;
		/** Parse case-insensitively; null selects OFF and unknown names fail explicitly. */
		public static PseudoRank parse(final String text){
			if(text==null || text.equalsIgnoreCase("off")){return OFF;}
			if(text.equalsIgnoreCase("sole")){return SOLE;}
			if(text.equalsIgnoreCase("additive")){return ADDITIVE;}
			throw new IllegalArgumentException("pseudorank must be off, sole or additive: "+text);
		}
	}

	/** Uses the exact H already checked by admission; equality exempts a candidate from X/Y. */
	public boolean appliesDiagonalFilter(final double hits){
		assert(Double.isFinite(hits) && hits>=0) : "FamilyAssignment admission validates weighted H before tier filtering";
		return diagonalFilterEnabled() && (!diagonalFilterTiered || hits<diagonalFilterBelowHits);
	}

	/** A positive hit threshold enables diagonal filtering; span alone does not. */
	public boolean diagonalFilterEnabled(){
		return diagonalFilterHits>0;
	}

	/** Acceptance routes guarded by the minimum aligned query fraction.
	 * IDENTITY leaves score acceptance independent of that floor; BOTH also guards the score route. */
	public enum QueryCoverageRoutes{
		IDENTITY, BOTH;
		/** Parse case-insensitively; null selects IDENTITY and unknown names fail explicitly. */
		public static QueryCoverageRoutes parse(final String text){
			if(text==null){return IDENTITY;}
			if(text.equalsIgnoreCase("identity")){return IDENTITY;}
			if(text.equalsIgnoreCase("both")){return BOTH;}
			throw new IllegalArgumentException("querycoverageroutes must be identity or both: "+text);
		}
	}

	/** Reject a nonfinite or negative coefficient before a binding reaches a query worker. */
	private static void requireFiniteNonnegative(final double value, final String name){
		require(Double.isFinite(value) && value>=0, name+" must be finite and nonnegative");
	}

	/** Configuration errors remain checked when Java assertions are disabled. */
	private static void require(final boolean valid, final String message){
		if(!valid){throw new IllegalArgumentException(message);}
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Alternative pseudo-alignment ranking policy; OFF retains the ordinary pivot. */
	public final PseudoRank pseudoRank;
	/** Nonnegative additive pseudo-score coefficient; zero for every other mode. */
	public final double pseudoWeight;
	/** Nonnegative coefficient of member-sketch hits in weighted admission evidence. */
	public final double memberWeightA;
	/** Nonnegative coefficient of consensus-sketch hits in weighted admission evidence. */
	public final double consensusWeightB;
	/** Nonnegative coefficient of the adapter's diagonal ranking score. */
	public final double diagonalWeightC;
	/** Minimum weighted member-plus-consensus hit evidence before ranking. */
	public final double hitFloor;
	/** Nonnegative coefficient of the hydrophobicity ranking term. */
	public final double hydroWeight;
	/** Compatibility aliases derived only from gcPolicy; new adapters pass the whole policy. */
	public final double gcLambda;
	/** Compatibility alias of gcPolicy.exponent; changing it requires a derived binding. */
	public final double gcExponent;
	/** Minimum aligned query fraction; zero disables the route-local coverage floor. */
	public final double queryCoverage;
	/** Positive maximum size of the ordinary ranked alignment shortlist. */
	public final int shortlist;
	/** Inclusive query-length minimum in amino acids. */
	public final int minQueryLength;
	/** Inclusive query-length maximum in amino acids. */
	public final int maxQueryLength;
	/** Nonnegative diagonal X/Y thresholds; zero hit threshold disables the filter. */
	public final int diagonalFilterHits, diagonalFilterSpan;
	/** Restrict diagonal filtering to weighted hits strictly below diagonalFilterBelowHits. */
	public final boolean diagonalFilterTiered;
	/** Meaningful only when diagonalFilterTiered is true. */
	public final double diagonalFilterBelowHits;
	/** Which acceptance routes enforce queryCoverage. */
	public final QueryCoverageRoutes queryCoverageRoutes;
	/** Request historical best-aligned compatibility selection. */
	public final boolean bestAlignedCompatibility;
	/** Enable available family scalar-interval checks. */
	public final boolean scalarGates;
	/** Compatibility alias of gcPolicy.enabled(), not a separate policy choice. */
	public final boolean gcEnabled;
	/** Borrowed executable GC binding, including the historical descriptor-driven adapter. */
	public final FamilyGcPolicy gcPolicy;
	/** Borrowed population normalization; no defensive copy is made. */
	public final FamilyTailCascade.ScalarBounds scalarBounds;
	/** Borrowed alignment geometry and scoring policy. */
	public final FamilyAlignmentMetric alignmentMetric;
}
