package prot;

import java.util.HashMap;
import java.util.List;

/**
 * Immutable necessary-condition filter for a clipped CDS's existing family.
 * Uses the pinned serving length window and maximum possible mutual-core
 * overlap. Passing preserves an old label under D253's explicit approximation;
 * it does not establish actual alignment, kmer or HBM acceptance.
 *
 * Checks whether a clipped coding sequence can retain its existing family label
 * during coordinate replay. The immutable filter uses the serving profile's
 * length window and an upper bound on mutual overlap with the family core.
 * <p>
 * Replay applies this check to already-assigned clipped parts that meet its
 * partial-length rule. A failed check drops the family contribution while
 * the part still contributes to coding-sequence counts. Intact parts retain
 * their existing labels. Alignment, k-mer and HBM acceptance belong to the
 * serving assignment pipeline.
 * </p>
 *
 * @author Nilou
 */
final class MagQCCoordinateFamilyFilter{

	/**
	 * Loads native schema7/profile/core bindings once, without running a search or scoring HBM models.
	 *
	 * Loads the bound schema-7 thresholds and copies the rank-indexed values
	 * needed for replay. The consensus and feature family list must follow
	 * the profile's representative order. The core table is checked against
	 * the profile's core-coordinate pin and the consensus lengths.
	 *
	 * @param releaseConfigPath Filesystem path to the serving release configuration
	 * @param expectedConfigSha80 Lowercase 20-hex-character pin of the configuration's stored bytes
	 * @return Filter owning its threshold arrays and the verified configuration, profile, core and family-list pins
	 * @throws IllegalArgumentException If a required option, pin, family binding or threshold is invalid
	 */
	static MagQCCoordinateFamilyFilter load(final String releaseConfigPath, final String expectedConfigSha80){
		verify(releaseConfigPath, expectedConfigSha80);
		final HashMap<String,String> options=MagQCAssemblyBatch.parseOptions(new String[]{"config="+releaseConfigPath});
		final String profile=required(options, "profile"), profilePin=required(options, "profilesha80");
		final String roster=required(options, "roster"), consensus=required(options, "ref"), corePath=required(options, "core");
		final FamilyAcceptanceConfig cfg=FamilyAcceptanceConfig.loadSchema7(profile, profilePin, roster, consensus,
			required(options, "rolemanifest"), corePath, required(options, "coveringsets"), required(options, "sidecar"),
			required(options, "hbmbundle"), required(options, "hbmprovenance"));
		final String familyPath=required(options, "familylist"), familyPin=required(options, "familylistsha80");
		verify(familyPath, familyPin);
		final HbmRosterLoader families=HbmRosterLoader.load(familyPath);
		if(families.size()!=cfg.nFamilies){throw new IllegalArgumentException("Feature/profile family widths differ");}
		final List<ProteinSequence> proteins=ProteinSearch.readFasta(consensus);
		if(proteins.size()!=cfg.nFamilies){throw new IllegalArgumentException("Consensus/profile family widths differ");}
		final String[] reps=new String[cfg.nFamilies]; final int[] lengths=new int[cfg.nFamilies];
		final int[] lo=new int[cfg.nFamilies], hi=new int[cfg.nFamilies]; final double[] overlap=new double[cfg.nFamilies];
		for(int i=0; i<cfg.nFamilies; i++){
			if(!proteins.get(i).id.equals(cfg.repId(i))){throw new IllegalArgumentException("Consensus/profile family order differs at rank "+i);}
			if(!families.repIdByRank[i].equals(cfg.repId(i))){throw new IllegalArgumentException("Feature/profile family order differs at rank "+i);}
			reps[i]=cfg.repId(i); lengths[i]=proteins.get(i).length();
			lo[i]=cfg.lqLo(i); hi[i]=cfg.lqHi(i); overlap[i]=cfg.minCoreMutualOverlap(i);
		}
		final FamilyCoreCoordinates core=FamilyCoreCoordinates.load(corePath, roster, consensus, reps, lengths, cfg.coreFamilyListSha80);
		if(!core.artifactSha80.equals(cfg.coreCoordinatesSha80)){throw new IllegalArgumentException("Core changed after profile binding");}
		verify(consensus, cfg.consensusRefSha256); verify(profile, profilePin); verify(familyPath, familyPin);
		verify(releaseConfigPath, expectedConfigSha80);
		return new MagQCCoordinateFamilyFilter(lo, hi, core.coreLength, overlap,
			expectedConfigSha80, cfg.profileArtifactSha80, core.artifactSha80, familyPin);
	}

	/**
	 * Defensive copies keep loader-owned arrays from changing an accepted filter.
	 *
	 * Length bounds are inclusive amino-acid counts. Core lengths must be positive
	 * and mutual overlap cutoffs finite fractions in [0,1].
	 */
	private MagQCCoordinateFamilyFilter(final int[] lo_, final int[] hi_, final int[] core_, final double[] overlap_,
			final String configPin, final String profilePin, final String corePin, final String familyPin){
		if(lo_==null || hi_==null || core_==null || overlap_==null || lo_.length==0
				|| hi_.length!=lo_.length || core_.length!=lo_.length || overlap_.length!=lo_.length){
			throw new IllegalArgumentException("Coordinate family thresholds require equal nonempty rank arrays");
		}
		lo=lo_.clone(); hi=hi_.clone(); core=core_.clone(); overlap=overlap_.clone();
		for(int i=0; i<lo.length; i++){
			if(lo[i]<1 || hi[i]<lo[i] || core[i]<1 || !Double.isFinite(overlap[i]) || overlap[i]<0 || overlap[i]>1){
				throw new IllegalArgumentException("Invalid bound family length/overlap at rank "+i);
			}
		}
		configSha80=DigestSuffix.requireSuffix(configPin, "coordinate filter config");
		profileSha80=DigestSuffix.requireSuffix(profilePin, "coordinate filter profile");
		coreSha80=DigestSuffix.requireSuffix(corePin, "coordinate filter core");
		familyListSha80=DigestSuffix.requireSuffix(familyPin, "coordinate filter family order");
	}

	/**
	 * Tests Eru's approved one-sided approximation (07:27:55UTC October1).
	 * Lq=floor((retainedNt-3)/3) follows the pinned toAAs length convention;
	 * actual re-called boundaries and any additional terminal-star trim are not
	 * modeled. Only clipped physical CDS rows should call this method.
	 *
	 * Tests whether a clipped part's original family remains possible.
	 * D253 uses the one-sided approximation approved October 1 at
	 * 07:27:55 UTC. Its query length is {@code floor((retainedNt - 3) / 3)}
	 * after removing one codon, following the pinned {@code toAAs} length
	 * convention. The original annotation provides the family rank. Effects
	 * from re-called boundaries and additional terminal-star trimming fall
	 * outside this length approximation.
	 * The query must fit the inclusive length window. Even complete coverage
	 * of the shorter sequence can achieve mutual overlap at most
	 * {@code min(query, core) / max(query, core)}. Compare that bound with
	 * the profile's binary32 cutoff widened to double.
	 *
	 * @param rank Zero-based rank of the original assignment in the bound family order
	 * @param retainedNt Nucleotides retained from the clipped coding-sequence part
	 * @return Whether the length and maximum possible overlap both meet their serving thresholds
	 * @throws IllegalArgumentException If the family rank is outside the bound order or the retained length is negative
	 */
	boolean passes(final int rank, final int retainedNt){
		if(rank<0 || rank>=lo.length || retainedNt<0){throw new IllegalArgumentException("Invalid family rank or retained CDS length");}
		if(retainedNt<3){return false;}
		final int query=(retainedNt-3)/3;
		if(query<lo[rank] || query>hi[rank]){return false;}
		final double maximum=Math.min(query, core[rank])/(double)Math.max(query, core[rank]);
		return maximum>=overlap[rank];
	}

	/**
	 * Rank count for binding the filter to a coordinate table's family vocabulary.
	 *
	 * The family-list pin identifies the order.
	 *
	 * @return Number of family ranks
	 */
	int familyCount(){return lo.length;}

	/** Reuses the native release-option diagnostic for a missing resource. */
	private static String required(final HashMap<String,String> options, final String key){
		return MagQCNetworkHarness.required(options, key);
	}

	/** Pin failures stop before any family-label decision can use mismatched resources. */
	private static void verify(final String path, final String pin){
		if(!DigestSuffix.file(path).equals(DigestSuffix.requireSuffix(pin, "coordinate filter input"))){
			throw new IllegalArgumentException("Coordinate family input hash mismatch: "+path);
		}
	}

	/** Pins of the loaded release config, schema-7 profile, core coordinates and feature family list. */
	final String configSha80, profileSha80, coreSha80, familyListSha80;
	/** Inclusive query bounds and bound core lengths, all in amino acids. */
	private final int[] lo, hi, core;
	/** Widened float cutoffs for mutual core overlap by rank. */
	private final double[] overlap;
}
