package prot;

import java.util.HashSet;

import structures.IntHashMap;

/** Immutable, live-roster-bound tail-GC ranking penalty and optional versioned GC window.
 * The caller supplies rows joined to the accepted family report and collection map;
 * this class validates their identities/counts but does not establish file provenance.
 * Query availability is an argument to every score, never retained worker state.
 * @author Keqing, Qiqi, Fischl
 */
public final class FamilyGcPenalty{

	/** Arrays follow live-family ordinal order; physical ranks and stable IDs may have gaps.
	 * Missing means have an explicit false flag and finite zero storage, never NaN.
	 * The coefficient is a finite, nonnegative multiplier of GC fractions in [0,1].
	 */
	public FamilyGcPenalty(int[] stableIds_,int[] ranks_,String[] ids_,long[] members_,
			boolean[] available_,double[] means_,double coefficient_){
		this(stableIds_,ranks_,ids_,members_,available_,means_,new double[ids_==null ? 0 : ids_.length],coefficient_,false,0,30);
	}

	/** Sample SD describes the same member nucleotide-tail interval as the mean.
	 * Filtering uses a literal closed interval; missing data and small families are neutral. */
	public FamilyGcPenalty(int[] stableIds_,int[] ranks_,String[] ids_,long[] members_,
			boolean[] available_,double[] means_,double[] sampleSd_,double coefficient_,
			boolean filter_,double z_,int minimumMembers_){
		this(stableIds_, ranks_, ids_, members_, available_, means_, sampleSd_, coefficient_, filter_, z_, minimumMembers_, 1);
	}

	/** Explicit positive exponent changes ranking only; the sample-SD filter is independent. */
	public FamilyGcPenalty(int[] stableIds_, int[] ranks_, String[] ids_, long[] members_,
			boolean[] available_, double[] means_, double[] sampleSd_, double coefficient_,
			boolean filter_, double z_, int minimumMembers_, double exponent_){
		this(stableIds_, ranks_, ids_, members_, available_, means_, sampleSd_,
			FamilyGcPolicy.legacy(coefficient_, exponent_, filter_, z_, minimumMembers_));
	}

	/** Binds one complete policy to actual model observations; no SD decision is inferred.
	 * Corrected penalty-only policies require every live family's measured mean. */
	public FamilyGcPenalty(int[] stableIds_, int[] ranks_, String[] ids_, long[] members_,
			boolean[] available_, double[] means_, double[] sampleSd_, FamilyGcPolicy policy_){
		this(stableIds_, ranks_, ids_, members_, available_, means_, sampleSd_, null, policy_);
	}

	/** Pooled filtering needs measured mean member lengths, never a consensus/median proxy.
	 * Effective SD is computed once and retained with this immutable roster snapshot.
	 * The variance prior is evaluated at each family's mean observed member length. */
	public FamilyGcPenalty(int[] stableIds_, int[] ranks_, String[] ids_, long[] members_,
			boolean[] available_, double[] means_, double[] sampleSd_, double[] meanLengths_, FamilyGcPolicy policy_){
		require(policy_!=null && policy_.enabled() && policy_.complete(),
			"A GC roster requires one enabled complete policy; absent GC uses no roster binding");
		policy_.requireExecutable();
		policy=policy_;
		require(stableIds_!=null && ranks_!=null && ids_!=null && members_!=null && available_!=null && means_!=null,
			"GC binding requires complete identity, count, availability and mean arrays");
		final int n=ids_.length;
		require(n>0 && stableIds_.length==n && ranks_.length==n && members_.length==n && available_.length==n && means_.length==n,
			"Every GC array must describe the same nonempty live roster");
		require(sampleSd_!=null && sampleSd_.length==n,"GC sample SD must cover the same roster");
		stableIds=stableIds_.clone();ranks=ranks_.clone();ids=ids_.clone();members=members_.clone();
		available=available_.clone(); means=means_.clone();
		sampleSd=sampleSd_.clone();
		final boolean pooled=policy.mode==FamilyGcPolicy.Mode.CORRECTED_POOLED_VARIANCE;
		require(meanLengths_==null ? !pooled : meanLengths_.length==n,
			"Pooled GC filtering requires measured mean member lengths covering the complete roster");
		meanLengths=meanLengths_==null ? null : meanLengths_.clone();
		effectiveSd=pooled ? new double[n] : sampleSd;
		final IntHashMap seenStable=new IntHashMap(),seenRanks=new IntHashMap();
		final HashSet<String> seenIds=new HashSet<String>();
		for(int i=0;i<n;i++){
			policy.requireFamilyObservation(available[i]);
			require(stableIds[i]>=0 && seenStable.get(stableIds[i])<0,"Duplicate or negative stable GC family ID at ordinal "+i);
			require(ranks[i]>=0 && seenRanks.get(ranks[i])<0,"Duplicate or negative physical GC rank at ordinal "+i);
			require(ids[i]!=null && !ids[i].isEmpty() && ids[i].indexOf('\t')<0 && ids[i].indexOf('\n')<0 && ids[i].indexOf('\r')<0 && seenIds.add(ids[i]),
				"GC family labels must be unique nonempty table tokens at ordinal "+i);
			require(members[i]>0,"GC binding contains an empty family in the live roster at ordinal "+i);
			require(Double.isFinite(means[i]) && means[i]>=0 && means[i]<=1,"GC mean must be finite in [0,1] at ordinal "+i);
			require(available[i] || means[i]==0,"Unavailable GC mean must use explicit zero storage at ordinal "+i);
			require(Double.isFinite(sampleSd[i]) && sampleSd[i]>=0 && sampleSd[i]<=1,"GC sample SD must be finite in [0,1]");
			require(available[i] || sampleSd[i]==0,"Unavailable GC must use zero SD storage");
			require(members[i]>1 || sampleSd[i]==0,"A singleton has no sample SD");
			if(meanLengths!=null){
				require(Double.isFinite(meanLengths[i]) && meanLengths[i]>0,
					"Mean family lengths must be actual positive finite member observations");
			}
			if(pooled){effectiveSd[i]=policy.effectiveSd(members[i], meanLengths[i], means[i], sampleSd[i]);}
			seenStable.put(stableIds[i],i);seenRanks.put(ranks[i],i);
		}
	}

	/** Verify the actual classifier roster before attaching this immutable binding.
	 * Stable numeric IDs are validated by the report/map join; the classifier exposes
	 * display IDs, physical ranks and counts, which must also match exactly here.
	 */
	public void requireRoster(FamilyTailCascade.LoadedClassifier classifier){
		require(classifier!=null && classifier.familyCount()==ids.length,"GC binding and classifier must have the same live family count");
		for(int i=0;i<ids.length;i++){
			requireRow(i,classifier.familyRankAt(i),classifier.familyIdAt(i),classifier.familyMembersAt(i));
		}
	}

	/** Derived search views may replace gates, but not the identity/count order of GC means. */
	void requireRoster(FamilyReference[] families){
		require(families!=null && families.length==ids.length,"GC binding must cover the complete derived live roster");
		for(int i=0;i<families.length;i++){
			final FamilyReference family=families[i];
			require(family!=null,"GC binding cannot retain an absent live family");
			requireRow(i,family.rank,family.id,family.members);
		}
	}

	/** Array form supports a validated resident roster before classifier construction. */
	public void requireRoster(int[] actualRanks,String[] actualIds,long[] actualMembers){
		require(actualRanks!=null && actualIds!=null && actualMembers!=null && actualRanks.length==ids.length &&
			actualIds.length==ids.length && actualMembers.length==ids.length,"GC binding requires one matching row per live family");
		for(int i=0;i<ids.length;i++){requireRow(i,actualRanks[i],actualIds[i],actualMembers[i]);}
	}

	/** Preserve baseline bits exactly for zero weight or unavailable query/family GC.
	 * Finite negative adjusted scores are valid ranking values, never clipped or gated.
	 * Unavailable query GC uses finite zero storage; a measured zero remains distinct.
	 */
	public double score(double baseline,int ordinal,boolean queryAvailable,double queryGc){
		requireOrdinal(ordinal);
		require(Double.isFinite(baseline),"GC ranking requires an already finite native baseline score");
		require(Double.isFinite(queryGc) && queryGc>=0 && queryGc<=1,"Query GC must be a finite fraction in [0,1]");
		require(queryAvailable || queryGc==0,"Unavailable query GC must not carry a previous query's value");
		if(policy.lambda==0 || !queryAvailable || !available[ordinal]){return baseline;}
		final double score=baseline-rankingPenalty(policy.lambda, policy.exponent, queryGc, means[ordinal]);
		require(Double.isFinite(score),"GC penalty overflowed the finite native ranking domain");
		return score;
	}

	/** One arithmetic path for legacy caller and shared caller/construction ranking.
	 * Keep the p=1 multiply exactly as before; Math.pow is only for explicit other powers. */
	public static double rankingPenalty(final double lambda, final double power, final double queryGc, final double familyGc){
		return FamilyGcPolicy.rankingPenalty(lambda, power, queryGc, familyGc);
	}

	/** Omission preserves historical linear ranking; explicit invalid powers fail at binding. */
	public static double parseExponent(final String text){
		final double value=text==null ? 1 : Double.parseDouble(text);
		validateExponent(value);
		return value;
	}

	/** Reject a disabled/undefined power instead of silently changing the rank curve. */
	public static void validateExponent(final double value){
		FamilyGcPolicy.validateExponent(value);
	}

	/** Returns a new immutable policy over the same validated roster, leaving the original unchanged. */
	public FamilyGcPenalty withExponent(final double value){
		validateExponent(value);
		return value==policy.exponent ? this : new FamilyGcPenalty(stableIds, ranks, ids, members, available, means,
			sampleSd, meanLengths, policy.withExponent(value));
	}

	public int families(){return ids.length;}
	/** No epsilon or special widening for zero SD. */
	public boolean passes(int ordinal,boolean queryAvailable,double queryGc){
		requireOrdinal(ordinal);
		require(Double.isFinite(queryGc) && queryGc>=0 && queryGc<=1 && (queryAvailable || queryGc==0),
			"GC filter requires explicit availability and a finite query fraction");
		if(!queryAvailable || !available[ordinal] || !policy.filtersMembers(members[ordinal])){return true;}
		final double radius=policy.z*effectiveSd[ordinal];
		return queryGc>=means[ordinal]-radius && queryGc<=means[ordinal]+radius;
	}
	public boolean filterEnabled(){return policy.filterEnabled();}
	/** True only for a measured row under the bound filter; corrected policies include every family size. */
	public boolean filterEnabledAt(int ordinal){
		requireOrdinal(ordinal);
		return available[ordinal] && policy.filtersMembers(members[ordinal]);
	}
	/** Inclusive lower GC filter edge for a row where filterEnabledAt returned true. */
	public double lowerAt(int ordinal){
		require(filterEnabledAt(ordinal),"GC lower bound is defined only for an active family filter");
		return means[ordinal]-policy.z*effectiveSd[ordinal];
	}
	/** Inclusive upper GC filter edge for a row where filterEnabledAt returned true. */
	public double upperAt(int ordinal){
		require(filterEnabledAt(ordinal),"GC upper bound is defined only for an active family filter");
		return means[ordinal]+policy.z*effectiveSd[ordinal];
	}
	/** Raw observed SD remains available for reporting; singleton zero is unavailable storage. */
	public double sampleSdAt(int ordinal){requireOrdinal(ordinal);return sampleSd[ordinal];}
	/** The immutable effective SD is the same value used by direct and shared assignment.
	 * The snapshot caches the pooled SD when the bound policy requests pooling. */
	public double effectiveSdAt(int ordinal){requireOrdinal(ordinal); return effectiveSd[ordinal];}
	/** Mean length is absent in historical bindings rather than silently replaced with a proxy. */
	public boolean hasMeanLengths(){return meanLengths!=null;}
	/** Reads a measured mean only from a binding that actually retained it. */
	public double meanLengthAt(int ordinal){
		requireOrdinal(ordinal); require(meanLengths!=null, "This historical GC binding has no measured mean lengths");
		return meanLengths[ordinal];
	}
	public double coefficient(){return policy.lambda;}
	public double exponent(){return policy.exponent;}
	/** Exact immutable policy borrowed by the shared assignment adapter. */
	public FamilyGcPolicy policy(){return policy;}
	public boolean meanAvailableAt(int ordinal){requireOrdinal(ordinal);return available[ordinal];}
	public double meanAt(int ordinal){
		requireOrdinal(ordinal);require(available[ordinal],"An unavailable GC mean is not a measured zero");return means[ordinal];
	}
	public int stableIdAt(int ordinal){requireOrdinal(ordinal);return stableIds[ordinal];}

	private void requireRow(int ordinal,int rank,String id,long count){
		require(rank==ranks[ordinal] && ids[ordinal].equals(id) && count==members[ordinal],
			"GC identity/rank/member count differs from the live roster at ordinal "+ordinal);
	}
	private void requireOrdinal(int ordinal){
		if(ordinal<0 || ordinal>=ids.length){throw new IllegalArgumentException("GC scoring requires a live family ordinal: "+ordinal);}
	}
	private static void require(boolean valid,String message){if(!valid){throw new IllegalArgumentException(message);}}

	private final int[] stableIds,ranks;
	private final String[] ids;
	private final long[] members;
	private final boolean[] available;
	private final double[] means;
	private final double[] sampleSd, effectiveSd, meanLengths;
	private final FamilyGcPolicy policy;
}
