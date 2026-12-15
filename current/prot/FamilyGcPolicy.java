package prot;

/**
 * Immutable GC arithmetic and interpretation shared by assignment adapters.
 * Historical constructors remain explicitly legacy; they cannot silently acquire
 * corrected filtering. Corrected windows bind one immutable length-conditioned
 * variance table and explicit shrinkage/endpoint parameters. No family-size
 * exemption or candidate-time population scan is part of that policy.
 * Scores and filters protein families by coding-sequence GC fraction.
 * @author Brian Bushnell, Fischl
 */
public final class FamilyGcPolicy{

	/*--------------------------------------------------------------*/
	/*----------------         Construction         ----------------*/
	/*--------------------------------------------------------------*/

	/** Explicitly disabled GC, preserving the historical omitted exponent. */
	public static FamilyGcPolicy disabled(){return OFF;}

	/** Compatibility for old assignment constructors whose descriptors own filtering.
	 * This incomplete legacy adapter is not a fitted policy. */
	static FamilyGcPolicy legacyAssignment(final boolean enabled, final double lambda, final double exponent){
		return new FamilyGcPolicy(enabled ? Mode.LEGACY_DESCRIPTOR : Mode.OFF,
			lambda, exponent, 0, 0, 0, 0);
	}

	/** Identifies the exact historical sample-SD/minimum-size behavior without relabeling it. */
	public static FamilyGcPolicy legacy(final double lambda, final double exponent,
			final boolean filter, final double z, final int minimumMembers){
		return new FamilyGcPolicy(filter ? Mode.LEGACY_SAMPLE : Mode.LEGACY_PENALTY,
			lambda, exponent, z, minimumMembers, 0, 0);
	}

	/** Globally penalty-only corrected policy; no family-size-dependent component exists. */
	public static FamilyGcPolicy penaltyOnly(final double lambda, final double exponent,
			final int minimumAa, final int maximumAa){
		return new FamilyGcPolicy(Mode.CORRECTED_PENALTY, lambda, exponent, 0, 0, minimumAa, maximumAa);
	}

	/**
	 * Binds a supplied pooled variance table with the first implementation defaults.
	 * Uses default shrinkage and clamped endpoints; the explicit overload allows configuration.
	 */
	public static FamilyGcPolicy pooled(final double lambda, final double exponent,
			final double z, final int minimumAa, final int maximumAa, final FamilyGcVariancePrior prior){
		return pooled(lambda, exponent, z, minimumAa, maximumAa, prior,
			DEFAULT_SHRINKAGE, FamilyGcVariancePrior.Endpoints.CLAMP);
	}

	/** All phases borrow this same table and parameter tuple; no prior is inferred from family size. */
	public static FamilyGcPolicy pooled(final double lambda, final double exponent,
			final double z, final int minimumAa, final int maximumAa, final FamilyGcVariancePrior prior,
			final double shrinkage, final FamilyGcVariancePrior.Endpoints endpoints){
		return new FamilyGcPolicy(Mode.CORRECTED_POOLED_VARIANCE, lambda, exponent, z, 0,
			minimumAa, maximumAa, prior, shrinkage, endpoints);
	}

	/** Records the requested filter while its statistical rule awaits an explicit decision.
	 * Binding it to a scorer fails; this is never a zero-width or disabled-filter fallback. */
	public static FamilyGcPolicy unresolvedFilter(final double lambda, final double exponent,
			final double z, final int minimumAa, final int maximumAa){
		return new FamilyGcPolicy(Mode.UNRESOLVED_FILTER, lambda, exponent, z, 0, minimumAa, maximumAa);
	}

	/** Validates all state once; enum modes distinguish missing decisions from numeric values. */
	private FamilyGcPolicy(final Mode mode_, final double lambda_, final double exponent_,
			final double z_, final int minimumMembers_, final int minimumAa_, final int maximumAa_){
		this(mode_, lambda_, exponent_, z_, minimumMembers_, minimumAa_, maximumAa_, null, 0, null);
	}

	/** Inactive fields cannot conceal a second table or a stale shrinkage setting. */
	private FamilyGcPolicy(final Mode mode_, final double lambda_, final double exponent_,
			final double z_, final int minimumMembers_, final int minimumAa_, final int maximumAa_,
			final FamilyGcVariancePrior prior_, final double shrinkage_,
			final FamilyGcVariancePrior.Endpoints endpoints_){
		require(mode_!=null,"GC policy must name its interpretation");
		require(Double.isFinite(lambda_) && lambda_>=0,"GC coefficient must be finite and nonnegative");
		validateExponent(exponent_);
		require(Double.isFinite(z_) && z_>=0,"GC window multiplier must be finite and nonnegative");
		final boolean legacy=mode_==Mode.LEGACY_SAMPLE || mode_==Mode.LEGACY_PENALTY;
		final boolean pooled=mode_==Mode.CORRECTED_POOLED_VARIANCE;
		final boolean corrected=mode_==Mode.CORRECTED_PENALTY || mode_==Mode.UNRESOLVED_FILTER || pooled;
		require(legacy ? minimumMembers_>=2 : minimumMembers_==0,
			"Minimum family size is historical metadata only; corrected policies cannot exempt small families");
		require(corrected ? minimumAa_>0 && maximumAa_>=minimumAa_ : minimumAa_==0 && maximumAa_==0,
			"Corrected GC requires an explicit coding-DNA interval; legacy interval provenance remains external");
		require(mode_!=Mode.OFF || lambda_==0,"Disabled GC cannot retain an active coefficient");
		require(legacy || mode_==Mode.UNRESOLVED_FILTER || pooled || z_==0,
			"An inactive GC window cannot retain an unbound multiplier");
		require(Double.isFinite(shrinkage_) && shrinkage_>=0,
			"Variance shrinkage must be finite and nonnegative");
		require(pooled ? prior_!=null && endpoints_!=null : prior_==null && endpoints_==null && shrinkage_==0,
			"Only pooled-variance filtering may carry a prior and shrinkage/endpoint parameters");
		if(pooled){
			require(minimumAa_>=prior_.minimumAa && maximumAa_<=prior_.maximumAa,
				"The policy interval must lie within its supplied prior's physical support");
			require(prior_.surface==null || endpoints_==FamilyGcVariancePrior.Endpoints.CLAMP,
				"Separable SD surfaces require supported-knot clamping");
		}
		prior=prior_; shrinkage=shrinkage_; endpoints=endpoints_;
		mode=mode_; lambda=lambda_; exponent=exponent_; z=z_;
		minimumMembers=minimumMembers_; minimumAa=minimumAa_; maximumAa=maximumAa_;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Shared binding        ----------------*/
	/*--------------------------------------------------------------*/

	/** Rejects an unresolved statistical choice before any query or candidate is scored. */
	public void requireExecutable(){
		require(mode!=Mode.UNRESOLVED_FILTER,
			"Corrected GC filtering requires explicit length-dependent shrinkage parameters; bind a versioned prior table before enabling the filter");
	}

	/** Every corrected family needs its measured mean, even when it has one member. */
	public void requireFamilyObservation(final boolean available){
		requireExecutable();
		require(!corrected() || available,
			"Corrected GC requires measured family observations; missing or small families cannot bypass GC");
	}

	/** A full descriptor must carry the same policy as the query's assignment binding.
	 * Disabled and old descriptor-owned callers preserve their historical API behavior. */
	public void requireDescriptor(final FamilyGcPolicy observed, final boolean available,
			final boolean rowFilterEnabled){
		requireExecutable();
		if(!enabled() || mode==Mode.LEGACY_DESCRIPTOR){return;}
		require(same(observed),"Family descriptor GC policy is absent or differs from the bound assignment policy");
		requireFamilyObservation(available);
		require(mode!=Mode.CORRECTED_POOLED_VARIANCE || rowFilterEnabled,
			"Corrected pooled GC filtering must be active for every family, including singletons");
		require(filterEnabled() || !rowFilterEnabled,
			"A family descriptor cannot enable filtering under a globally penalty-only policy");
	}

	/** Selection-policy copies retain every GC field rather than rebuilding a partial tuple. */
	public FamilyGcPolicy withExponent(final double value){
		validateExponent(value);
		return value==exponent ? this : new FamilyGcPolicy(mode, lambda, value, z, minimumMembers, minimumAa, maximumAa, prior, shrinkage, endpoints);
	}

	/** True only for an explicitly enabled policy; lambda zero can still accompany a filter. */
	public boolean enabled(){return mode!=Mode.OFF;}
	/** Corrected semantics never interpret minimumMembers as an activation threshold. */
	public boolean corrected(){return mode==Mode.CORRECTED_PENALTY || mode==Mode.UNRESOLVED_FILTER ||
		mode==Mode.CORRECTED_POOLED_VARIANCE;}
	/** The legacy constructor adapter has not supplied a complete window policy. */
	public boolean complete(){return mode!=Mode.LEGACY_DESCRIPTOR;}

	/** A complete policy owns whether filtering exists; unresolved filters cannot execute. */
	public boolean filterEnabled(){
		requireExecutable();
		require(complete(),"Legacy descriptor-owned GC has no complete filter policy");
		return mode==Mode.LEGACY_SAMPLE || mode==Mode.CORRECTED_POOLED_VARIANCE;
	}

	/** Historical size exemption is isolated here and labeled in the policy version.
	 * Corrected windows apply to every positive member count. */
	public boolean filtersMembers(final long members){
		require(members>0,"GC filtering requires a live model's positive member count");
		return filterEnabled() && (corrected() || members>=minimumMembers);
	}

	/*--------------------------------------------------------------*/
	/*----------------     Shared arithmetic       ----------------*/
	/*--------------------------------------------------------------*/

	/** Computes the effective spread once at model binding, not once per candidate.
	 * Singleton SD is explicitly unavailable zero storage and never an observed variance. */
	public double effectiveSd(final long members, final double meanLength, final double sampleSd){
		require(prior==null || prior.surface==null,
			"A length-by-GC surface requires measured family mean GC");
		return effectiveSd(members, meanLength, sampleSd, false, 0);
	}

	/** Mean GC is an explicit prior coordinate, never a substitute for member-count reliability. */
	public double effectiveSd(final long members, final double meanLength, final double meanGc, final double sampleSd){
		require(Double.isFinite(meanGc) && meanGc>=0 && meanGc<=1,
			"Effective GC spread needs a measured mean fraction in [0,1]");
		return effectiveSd(members, meanLength, sampleSd, true, meanGc);
	}

	/** Both APIs preserve the original variance arithmetic; old callers cannot guess a GC coordinate. */
	private double effectiveSd(final long members, final double meanLength, final double sampleSd,
			final boolean hasMeanGc, final double meanGc){
		require(mode==Mode.CORRECTED_POOLED_VARIANCE,
			"Effective pooled spread requires the explicit pooled-variance policy");
		require(members>0 && Double.isFinite(meanLength) && meanLength>=minimumAa && meanLength<=maximumAa,
			"Pooled GC spread requires positive membership and a measured length in the policy interval");
		require(Double.isFinite(sampleSd) && sampleSd>=0 && sampleSd<=1 && (members>1 || sampleSd==0),
			"Observed sample SD must be finite; a singleton supplies only unavailable zero storage");
		final double populationVariance=hasMeanGc ? prior.variance(meanLength, meanGc, endpoints) :
			prior.variance(meanLength, endpoints);
		if(members==1){return Math.sqrt(populationVariance);}
		final double ownVariance=sampleSd*sampleSd;
		require(ownVariance<=.5+1e-12,
			"Sample variance of at least two GC fractions in [0,1] cannot exceed one half");
		final double weight=ownWeight(members);
		if(weight==1){return sampleSd;}
		final double variance=weight*ownVariance+(1-weight)*populationVariance;
		assert(Double.isFinite(variance) && variance>=0) :
			"A convex combination of validated sample and pooled variances must be finite and nonnegative";
		return Math.sqrt(variance);
	}

	/**
	 * The first default gives no own variance at n1, mixed at n30 and nearly own at n1000.
	 * Returns the weight of the sample variance. A singleton uses the prior alone.
	 */
	public double ownWeight(final long members){
		require(mode==Mode.CORRECTED_POOLED_VARIANCE && members>0,
			"Member-count shrinkage belongs to a pooled policy and a positive-count family");
		if(members==1){return 0;}
		final double degrees=members-1;
		return degrees/(degrees+shrinkage);
	}

	/** Parameter changes retain the immutable table and all other interpretation fields. */
	public FamilyGcPolicy withShrinkage(final double value){
		require(mode==Mode.CORRECTED_POOLED_VARIANCE, "Only a pooled policy has a shrinkage parameter");
		return pooled(lambda, exponent, z, minimumAa, maximumAa, prior, value, endpoints);
	}

	/** A table swap changes no model observation or policy coefficient. */
	public FamilyGcPolicy withPrior(final FamilyGcVariancePrior value){
		require(mode==Mode.CORRECTED_POOLED_VARIANCE, "Only a pooled policy may replace its variance table");
		return pooled(lambda, exponent, z, minimumAa, maximumAa, value, shrinkage, endpoints);
	}

	/** Explicitly binds a view interval while preserving the same pooled table and coefficients. */
	public FamilyGcPolicy forInterval(final int minimum, final int maximum){
		require(mode==Mode.CORRECTED_POOLED_VARIANCE, "Only a pooled policy may bind a new supported view interval");
		return minimum==minimumAa && maximum==maximumAa ? this :
			pooled(lambda, exponent, z, minimum, maximum, prior, shrinkage, endpoints);
	}

	/** Endpoint behavior is part of complete policy identity and follows every copy. */
	public FamilyGcPolicy withEndpoints(final FamilyGcVariancePrior.Endpoints value){
		require(mode==Mode.CORRECTED_POOLED_VARIANCE, "Only a pooled policy has table endpoint behavior");
		return pooled(lambda, exponent, z, minimumAa, maximumAa, prior, shrinkage, value);
	}

	/** Shared ranking arithmetic; p1 deliberately preserves the original multiply order. */
	public static double rankingPenalty(final double lambda, final double exponent,
			final double queryGc, final double familyGc){
		validateExponent(exponent);
		require(Double.isFinite(lambda) && lambda>=0 && Double.isFinite(queryGc) && queryGc>=0 && queryGc<=1 &&
			Double.isFinite(familyGc) && familyGc>=0 && familyGc<=1,
			"GC ranking requires finite coefficients and measured fractions");
		final double distance=Math.abs(queryGc-familyGc);
		return lambda*(exponent==1 ? distance : Math.pow(distance, exponent));
	}

	/** A zero or undefined exponent cannot masquerade as a disabled ranking term. */
	public static void validateExponent(final double value){
		require(Double.isFinite(value) && value>0,"GC exponent must be finite and strictly positive");
	}

	/** Equality is policy equality, not evidence of equal family rosters or input observations. */
	public boolean same(final FamilyGcPolicy other){
		return this==other || other!=null && mode==other.mode && bits(lambda)==bits(other.lambda) &&
			bits(exponent)==bits(other.exponent) && bits(z)==bits(other.z) && minimumMembers==other.minimumMembers &&
			minimumAa==other.minimumAa && maximumAa==other.maximumAa && bits(shrinkage)==bits(other.shrinkage) &&
			endpoints==other.endpoints && (prior==other.prior || prior!=null && prior.same(other.prior));
	}

	private static long bits(final double value){return Double.doubleToLongBits(value);}
	private static void require(final boolean valid, final String why){
		if(!valid){throw new IllegalArgumentException(why);}
	}

	/*--------------------------------------------------------------*/
	/*----------------             State            ----------------*/
	/*--------------------------------------------------------------*/

	/** LEGACY modes exist solely to identify old API/artifact behavior during migration. */
	public enum Mode{OFF, LEGACY_DESCRIPTOR, LEGACY_SAMPLE, LEGACY_PENALTY, CORRECTED_PENALTY, UNRESOLVED_FILTER, CORRECTED_POOLED_VARIANCE}
	public final Mode mode;
	/** Ranking coefficient, power of the absolute GC difference, and filter-window SD multiplier. */
	public final double lambda, exponent, z;
	public final double shrinkage;
	public final FamilyGcVariancePrior prior;
	public final FamilyGcVariancePrior.Endpoints endpoints;
	/** Prior weight in the pooled-variance calculation, in degrees of freedom. */
	public static final double DEFAULT_SHRINKAGE=30;
	public final int minimumMembers, minimumAa, maximumAa;
	/** Policy interpretation version; FamilyGcPolicyCodec stores the complete pooled value. */
	public static final int VERSION=2;
	private static final FamilyGcPolicy OFF=new FamilyGcPolicy(Mode.OFF, 0, 1, 0, 0, 0, 0);
}
