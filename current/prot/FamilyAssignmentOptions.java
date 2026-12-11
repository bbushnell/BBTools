package prot;

/** Immutable formula, filter and selection binding shared by construction and runtime assignment.
 * Candidate sources provide raw split hits and descriptors provide family-specific gates; this
 * object only carries caller-selected arithmetic and global traversal policy.
 */
public final class FamilyAssignmentOptions{

	public FamilyAssignmentOptions(final double memberWeightA_,final double consensusWeightB_,
			final double diagonalWeightC_,final double hitFloor_,final int shortlist_,
			final boolean bestAlignedCompatibility_,final boolean scalarGates_,final boolean gcEnabled_,
			final FamilyTailCascade.ScalarBounds scalarBounds_,final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_,final double gcLambda_,final int minQueryLength_,final int maxQueryLength_){
		this(memberWeightA_,consensusWeightB_,diagonalWeightC_,hitFloor_,shortlist_,
			bestAlignedCompatibility_,scalarGates_,gcEnabled_,scalarBounds_,alignmentMetric_,
			hydroWeight_,gcLambda_,0,QueryCoverageRoutes.IDENTITY,minQueryLength_,maxQueryLength_);
	}

	public FamilyAssignmentOptions(final double memberWeightA_,final double consensusWeightB_,
			final double diagonalWeightC_,final double hitFloor_,final int shortlist_,
			final boolean bestAlignedCompatibility_,final boolean scalarGates_,final boolean gcEnabled_,
			final FamilyTailCascade.ScalarBounds scalarBounds_,final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_,final double gcLambda_,final double queryCoverage_,
			final int minQueryLength_,final int maxQueryLength_){
		this(memberWeightA_,consensusWeightB_,diagonalWeightC_,hitFloor_,shortlist_,
			bestAlignedCompatibility_,scalarGates_,gcEnabled_,scalarBounds_,alignmentMetric_,
			hydroWeight_,gcLambda_,queryCoverage_,QueryCoverageRoutes.IDENTITY,minQueryLength_,maxQueryLength_);
	}

	public FamilyAssignmentOptions(final double memberWeightA_,final double consensusWeightB_,
			final double diagonalWeightC_,final double hitFloor_,final int shortlist_,
			final boolean bestAlignedCompatibility_,final boolean scalarGates_,final boolean gcEnabled_,
			final FamilyTailCascade.ScalarBounds scalarBounds_,final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_,final double gcLambda_,final double queryCoverage_,
			final QueryCoverageRoutes queryCoverageRoutes_,final int minQueryLength_,final int maxQueryLength_){
		this(memberWeightA_,consensusWeightB_,diagonalWeightC_,hitFloor_,shortlist_,bestAlignedCompatibility_,
			scalarGates_,FamilyGcPolicy.legacyAssignment(gcEnabled_,gcLambda_,1),scalarBounds_,alignmentMetric_,
			hydroWeight_,queryCoverage_,queryCoverageRoutes_,minQueryLength_,maxQueryLength_);
	}

	/** Full immutable binding; existing signatures retain the historical linear GC penalty. */
	private FamilyAssignmentOptions(final double memberWeightA_,final double consensusWeightB_,
			final double diagonalWeightC_,final double hitFloor_,final int shortlist_,
			final boolean bestAlignedCompatibility_,final boolean scalarGates_,final FamilyGcPolicy gcPolicy_,
			final FamilyTailCascade.ScalarBounds scalarBounds_,final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_,final double queryCoverage_,
			final QueryCoverageRoutes queryCoverageRoutes_,final int minQueryLength_,final int maxQueryLength_){
		this(memberWeightA_,consensusWeightB_,diagonalWeightC_,hitFloor_,shortlist_,bestAlignedCompatibility_,
			scalarGates_,gcPolicy_,scalarBounds_,alignmentMetric_,hydroWeight_,queryCoverage_,
			queryCoverageRoutes_,minQueryLength_,maxQueryLength_,0,0,false,0);
	}

	private FamilyAssignmentOptions(final double memberWeightA_,final double consensusWeightB_,
			final double diagonalWeightC_,final double hitFloor_,final int shortlist_,
			final boolean bestAlignedCompatibility_,final boolean scalarGates_,final FamilyGcPolicy gcPolicy_,
			final FamilyTailCascade.ScalarBounds scalarBounds_,final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_,final double queryCoverage_,
			final QueryCoverageRoutes queryCoverageRoutes_,final int minQueryLength_,final int maxQueryLength_,
			final int diagonalFilterHits_,final int diagonalFilterSpan_,
			final boolean diagonalFilterTiered_,final double diagonalFilterBelowHits_){
		this(memberWeightA_,consensusWeightB_,diagonalWeightC_,hitFloor_,shortlist_,bestAlignedCompatibility_,
			scalarGates_,gcPolicy_,scalarBounds_,alignmentMetric_,hydroWeight_,queryCoverage_,queryCoverageRoutes_,
			minQueryLength_,maxQueryLength_,diagonalFilterHits_,diagonalFilterSpan_,diagonalFilterTiered_,
			diagonalFilterBelowHits_,PseudoRank.OFF,0);
	}

	/** Complete immutable policy; every derived view preserves the pseudo ranking selection. */
	private FamilyAssignmentOptions(final double memberWeightA_,final double consensusWeightB_,
			final double diagonalWeightC_,final double hitFloor_,final int shortlist_,
			final boolean bestAlignedCompatibility_,final boolean scalarGates_,final FamilyGcPolicy gcPolicy_,
			final FamilyTailCascade.ScalarBounds scalarBounds_,final FamilyAlignmentMetric alignmentMetric_,
			final double hydroWeight_,final double queryCoverage_,final QueryCoverageRoutes queryCoverageRoutes_,
			final int minQueryLength_,final int maxQueryLength_,final int diagonalFilterHits_,
			final int diagonalFilterSpan_,final boolean diagonalFilterTiered_,final double diagonalFilterBelowHits_,
			final PseudoRank pseudoRank_,final double pseudoWeight_){
		require(pseudoRank_!=null,"Pseudo ranking requires an explicit mode, including OFF");
		requireFiniteNonnegative(pseudoWeight_,"pseudoWeight");
		require(pseudoRank_==PseudoRank.ADDITIVE || pseudoWeight_==0,
			"Only additive pseudo ranking accepts a nonzero weight");
		require(pseudoRank_==PseudoRank.OFF || alignmentMetric_!=null &&
			alignmentMetric_.scoring.kind==FamilyAlignmentScoring.Kind.PODSUM && diagonalWeightC_==0,
			"Pseudo ranking requires PODSUM and cannot silently combine with diagonal ranking");
		pseudoRank=pseudoRank_;pseudoWeight=pseudoWeight_;
		requireFiniteNonnegative(memberWeightA_,"memberWeightA");
		requireFiniteNonnegative(consensusWeightB_,"consensusWeightB");
		requireFiniteNonnegative(diagonalWeightC_,"diagonalWeightC");
		requireFiniteNonnegative(hitFloor_,"hitFloor");
		require(shortlist_>0,"shortlist must be positive");
		require(alignmentMetric_!=null,"alignmentMetric is required");
		requireFiniteNonnegative(hydroWeight_,"hydroWeight");
		require(gcPolicy_!=null,"Assignment must carry an explicit GC policy, including OFF");
		gcPolicy_.requireExecutable();
		require(!gcPolicy_.corrected() || gcPolicy_.minimumAa==minQueryLength_ && gcPolicy_.maximumAa==maxQueryLength_,
			"Corrected GC interval must match the exact assignment query interval");
		require(Double.isFinite(queryCoverage_) && queryCoverage_>=0 && queryCoverage_<=1,
			"Query coverage must be finite in [0,1]");
		require(queryCoverageRoutes_!=null,"Query coverage routes are required");
		require(scalarBounds_!=null,"Combined25 assignment requires population scalarBounds");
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

	/** Explicit shared selection mode for historical best-aligned compatibility runs. */
	public FamilyAssignmentOptions withBestAlignedCompatibility(final boolean enabled){
		return enabled==bestAlignedCompatibility ? this :
			new FamilyAssignmentOptions(memberWeightA,consensusWeightB,diagonalWeightC,hitFloor,shortlist,
				enabled,scalarGates,gcPolicy,scalarBounds,alignmentMetric,hydroWeight,
				queryCoverage,queryCoverageRoutes,minQueryLength,maxQueryLength,
				diagonalFilterHits,diagonalFilterSpan,diagonalFilterTiered,diagonalFilterBelowHits,pseudoRank,pseudoWeight);
	}

	/** Change only the GC exponent; this does not enable GC for a construction or caller route. */
	public FamilyAssignmentOptions withGcExponent(final double value){
		return withGcPolicy(gcPolicy.withExponent(value));
	}

	/** Replace the complete GC binding without losing filtering, interval or provenance semantics. */
	public FamilyAssignmentOptions withGcPolicy(final FamilyGcPolicy policy){
		require(policy!=null,"Cannot replace assignment GC with an absent policy");
		return gcPolicy.same(policy) ? this : new FamilyAssignmentOptions(memberWeightA,consensusWeightB,
			diagonalWeightC,hitFloor,shortlist,bestAlignedCompatibility,scalarGates,policy,scalarBounds,
			alignmentMetric,hydroWeight,queryCoverage,queryCoverageRoutes,minQueryLength,maxQueryLength,
			diagonalFilterHits,diagonalFilterSpan,diagonalFilterTiered,diagonalFilterBelowHits,pseudoRank,pseudoWeight);
	}

	public FamilyAssignmentOptions withDiagonalFilter(final int hits,final int span){
		return hits==diagonalFilterHits && span==diagonalFilterSpan ? this :
			new FamilyAssignmentOptions(memberWeightA,consensusWeightB,diagonalWeightC,hitFloor,shortlist,
				bestAlignedCompatibility,scalarGates,gcPolicy,scalarBounds,alignmentMetric,hydroWeight,
				queryCoverage,queryCoverageRoutes,minQueryLength,maxQueryLength,hits,span,
				diagonalFilterTiered,diagonalFilterBelowHits,pseudoRank,pseudoWeight);
	}

	/** Limits X/Y rejection to candidates strictly below this weighted admission-H boundary. */
	public FamilyAssignmentOptions withDiagonalFilterBelow(final double hits){
		require(Double.isFinite(hits) && hits>0,"diagonalfilterbelow must be finite and positive");
		return diagonalFilterTiered && hits==diagonalFilterBelowHits ? this :
			new FamilyAssignmentOptions(memberWeightA,consensusWeightB,diagonalWeightC,hitFloor,shortlist,
				bestAlignedCompatibility,scalarGates,gcPolicy,scalarBounds,alignmentMetric,hydroWeight,
				queryCoverage,queryCoverageRoutes,minQueryLength,maxQueryLength,
				diagonalFilterHits,diagonalFilterSpan,true,hits,pseudoRank,pseudoWeight);
	}

	/** Select the shared ranking key without changing admission, shortlist or final gates. */
	public FamilyAssignmentOptions withPseudoRanking(final PseudoRank mode,final double weight){
		return new FamilyAssignmentOptions(memberWeightA,consensusWeightB,diagonalWeightC,hitFloor,shortlist,
			bestAlignedCompatibility,scalarGates,gcPolicy,scalarBounds,alignmentMetric,hydroWeight,
			queryCoverage,queryCoverageRoutes,minQueryLength,maxQueryLength,diagonalFilterHits,
			diagonalFilterSpan,diagonalFilterTiered,diagonalFilterBelowHits,mode,weight);
	}

	/** OFF retains the historical pivot; SOLE uses raw pseudo score; ADDITIVE adds a weighted raw term. */
	public enum PseudoRank{
		OFF,SOLE,ADDITIVE;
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

	public boolean diagonalFilterEnabled(){
		return diagonalFilterHits>0;
	}

	public enum QueryCoverageRoutes{
		IDENTITY, BOTH;
		public static QueryCoverageRoutes parse(final String text){
			if(text==null){return IDENTITY;}
			if(text.equalsIgnoreCase("identity")){return IDENTITY;}
			if(text.equalsIgnoreCase("both")){return BOTH;}
			throw new IllegalArgumentException("querycoverageroutes must be identity or both: "+text);
		}
	}

	private static void requireFiniteNonnegative(final double value,final String name){
		require(Double.isFinite(value) && value>=0,name+" must be finite and nonnegative");
	}

	private static void require(final boolean valid,final String message){
		if(!valid){throw new IllegalArgumentException(message);}
	}

	public final PseudoRank pseudoRank;
	public final double pseudoWeight;
	public final double memberWeightA;
	public final double consensusWeightB;
	public final double diagonalWeightC;
	public final double hitFloor;
	public final double hydroWeight;
	/** Compatibility aliases derived only from gcPolicy; new adapters pass the whole policy. */
	public final double gcLambda;
	public final double gcExponent;
	public final double queryCoverage;
	public final int shortlist;
	public final int minQueryLength;
	public final int maxQueryLength;
	public final int diagonalFilterHits,diagonalFilterSpan;
	public final boolean diagonalFilterTiered;
	/** Meaningful only when diagonalFilterTiered is true. */
	public final double diagonalFilterBelowHits;
	public final QueryCoverageRoutes queryCoverageRoutes;
	public final boolean bestAlignedCompatibility;
	public final boolean scalarGates;
	public final boolean gcEnabled;
	public final FamilyGcPolicy gcPolicy;
	public final FamilyTailCascade.ScalarBounds scalarBounds;
	public final FamilyAlignmentMetric alignmentMetric;
}
