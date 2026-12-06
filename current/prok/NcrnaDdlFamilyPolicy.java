package prok;

import parse.LineParser1;
import prok.NcrnaTextIO.Input;

/** Immutable optional DDL ranking policy on one loaded family's exact model axis.
 * A separate small table permits cutoff sweeps without copying profile payloads.
 * No query scratch or native k-mer index is allocated by this shared resource.
 * @author Brian, Raiden
 */
public final class NcrnaDdlFamilyPolicy{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	private NcrnaDdlFamilyPolicy(final NcrnaFamily family_, final String path, final String profiles){
		family=family_;
		topFraction=0;
		queryReferenceKeys=null;
		final LineParser1 p=new LineParser1('\t');
		try(Input in=new Input(path)){
			RrnaResourceIO.header(in.reader, "family\tminhits\ttopn\tpatience", path);
			final byte[] row=in.reader.nextLine();
			require(row!=null, "DDL policy requires one explicit family row: "+path);
			p.set(row);
			require(p.terms()==4 && p.termEquals(family.name, 0),
				"DDL policy must name exactly the loaded registered family: "+path);
			minimumHits=p.parseInt(1);
			topN=p.parseInt(2);
			patience=p.parseInt(3);
			require(in.reader.nextLine()==null, "One DDL policy cannot override multiple families or repeat rows: "+path);
		}
		NcrnaPatience.validate(patience);
		validateTopN(topN);
		pair=NcrnaDdlProfileResource.loadFamily(profiles, family.name, family.modelNames, family.library);
		resource=pair.memberOnly;
		buildCpuNanos=pair.buildCpuNanos;
		buildWallNanos=pair.buildWallNanos;
		require(topN>0 && minimumHits>0 && minimumHits<=pair.memberOnly.buckets(),
			"DDL admission cutoff must fit its actual resource bins and shortlist must be positive: "+path);
	}

	/** Native cap and patience have already received the ordinary policy overrides. */
	private NcrnaDdlFamilyPolicy(final NcrnaFamily family_, final int bins, final int minimumHits_,
			final NcrnaDdlScheme scheme, final NcrnaDdlSplit split, final long hashMask,
			final boolean filter, final float topFraction_){
		family=family_;
		minimumHits=minimumHits_;
		NcrnaDdlAdmission.validateTopFraction(topFraction_);
		topFraction=topFraction_;
		topN=family.indexTopN;
		patience=family.modelPatience;
		validateTopN(topN);
		NcrnaPatience.validate(patience);
		NcrnaDdlSketchBuilder.validateBins(bins);
		require(minimumHits>0 && minimumHits<=bins, "Consensus admission must fit its actual sketch width");
		final long cpu=NcrnaCpuProfile.cpuNow();
		final long wall=System.nanoTime();
		resource=NcrnaDdlProfileResource.fromConsensus(family.name, family.modelNames, family.library, bins, scheme, split, hashMask);
		// Leave query filtering opt-in: it did not improve the measured SRP-large tradeoff.
		queryReferenceKeys=filter ? NcrnaDdlReferenceKeys.forResource(resource) : null;
		buildCpuNanos=cpu<0 ? -1 : NcrnaCpuProfile.cpuNow()-cpu;
		buildWallNanos=System.nanoTime()-wall;
		pair=null;
		System.err.println("ncRNA DDL word scheme: family="+family.name+" scheme="+resource.scheme().name
			+" short/long-bin-split="+resource.split().name);
		System.err.println("ncRNA DDL hash mask: family="+family.name+" mask="+resource.seed());
		if(filter){System.err.println("ncRNA DDL query filter: family="+family.name+" compressedPostingPresence=true extraKeyPayloadBytes=0");}
		if(topFraction>0){System.err.println("ncRNA DDL relative admission: family="+family.name+" topFraction="+topFraction);}
	}

	/*--------------------------------------------------------------*/
	/*----------------         Static Methods       ----------------*/
	/*--------------------------------------------------------------*/

	/** Unbounded legacy DDL walks have different rescue semantics, not just a larger cap. */
	public static void validateTopN(final int topN){
		TrnaKmerIndex.validateTopN(topN);
		require(topN>0 && topN<Integer.MAX_VALUE,
			"Generic DDL caps must be finite; the historical unlimited flag also changes rescue winner/early-exit behavior");
	}

	/** Absent profiles preserve the shipped path. A partial declaration fails loudly. */
	public static NcrnaDdlFamilyPolicy find(final NcrnaFamily family,
			final FamilyResourceResolver resolver, final FamilyResourceResolver.Overrides overrides){
		require(family!=null && resolver!=null, "Optional DDL resources bind a loaded family's real model axis");
		final FamilyResourceResolver.Handle profiles=resolver.optionalTable(family.name, "ddl_profiles", overrides);
		final FamilyResourceResolver.Handle policy=resolver.optionalTable(family.name, "ddl_policy", overrides);
		return loadStored(family, profiles, policy);
	}

	/** Load a previously resolved pair after the consensus library fixes the model axis. */
	static NcrnaDdlFamilyPolicy loadStored(final NcrnaFamily family, final FamilyResourceResolver.Handle profiles,
			final FamilyResourceResolver.Handle policy){
		assert(family!=null) : "Stored profiles validate against the loaded consensus model names and sequences";
		require((profiles==null)==(policy==null), "DDL profiles and their explicit admission policy must be present together: "+family.name);
		return profiles==null ? null : new NcrnaDdlFamilyPolicy(family, policy.path, profiles.path);
	}

	/** Explicit experimental load; an existing stored-profile policy cannot be replaced silently. */
	public static NcrnaDdlFamilyPolicy consensus(final NcrnaFamily family, final int bins, final int minimumHits){
		require(family!=null, "Consensus ranking requires a loaded registered family");
		return consensus(family, bins, minimumHits, NcrnaFamilyRegistry.get(family.name).ddlScheme);
	}

	public static NcrnaDdlFamilyPolicy consensus(final NcrnaFamily family, final int bins, final int minimumHits,
			final NcrnaDdlScheme scheme){
		return consensus(family, bins, minimumHits, scheme, NcrnaDdlSplit.QUARTER_SHORT);
	}

	public static NcrnaDdlFamilyPolicy consensus(final NcrnaFamily family, final int bins, final int minimumHits,
			final NcrnaDdlScheme scheme, final NcrnaDdlSplit split){
		return consensus(family, bins, minimumHits, scheme, split, NcrnaDdlProfileResource.DEFAULT_CONSENSUS_HASH_MASK);
	}

	/** Explicit per-family mask; native and stored-profile routes remain unchanged. */
	public static NcrnaDdlFamilyPolicy consensus(final NcrnaFamily family, final int bins, final int minimumHits,
			final NcrnaDdlScheme scheme, final NcrnaDdlSplit split, final long hashMask){
		return consensus(family, bins, minimumHits, scheme, split, hashMask, false, 0);
	}

	/** Independent optional query filtering and relative admission; omitted controls stay off. */
	public static NcrnaDdlFamilyPolicy consensus(final NcrnaFamily family, final int bins, final int minimumHits,
			final NcrnaDdlScheme scheme, final NcrnaDdlSplit split, final long hashMask,
			final boolean filter, final float topFraction){
		require(family!=null && family.ddlPolicy==null,
			"Consensus ranking requires its exact loaded family without a simultaneous stored-profile policy");
		return new NcrnaDdlFamilyPolicy(family, bins, minimumHits, scheme, split, hashMask, filter, topFraction);
	}

	private static void require(final boolean valid, final String why){
		if(!valid){throw new IllegalArgumentException(why);}
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Identity binds the exact library arrays used to validate both profile indexes. */
	public final NcrnaFamily family;
	public final NcrnaDdlProfileResource.ConsensusPair pair;
	public final NcrnaDdlProfileResource resource;
	public final int minimumHits, topN, patience;
	public final float topFraction;
	/** One shared wrapper over the existing index; null is the exact historical query path. */
	public final NcrnaDdlReferenceKeys queryReferenceKeys;
	/** CPU is -1 unless the existing CPU profiler is enabled. Both include the shared index. */
	public final long buildCpuNanos, buildWallNanos;
}
