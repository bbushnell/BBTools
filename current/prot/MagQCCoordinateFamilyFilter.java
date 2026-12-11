package prot;

import java.util.HashMap;
import java.util.List;

/**
 * Immutable necessary-condition filter for a clipped CDS's existing family.
 * Uses the pinned serving length window and maximum possible mutual-core
 * overlap. Passing preserves an old label under D253's explicit approximation;
 * it does not establish actual alignment, kmer or HBM acceptance.
 * @author Nilou
 */
final class MagQCCoordinateFamilyFilter {

	/** Loads native schema7/profile/core bindings once, without running a search or scoring HBM models. */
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

	/** Defensive copies keep loader-owned arrays from changing an accepted filter. */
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
	 */
	boolean passes(final int rank, final int retainedNt){
		if(rank<0 || rank>=lo.length || retainedNt<0){throw new IllegalArgumentException("Invalid family rank or retained CDS length");}
		if(retainedNt<3){return false;}
		final int query=(retainedNt-3)/3;
		if(query<lo[rank] || query>hi[rank]){return false;}
		final double maximum=Math.min(query, core[rank])/(double)Math.max(query, core[rank]);
		return maximum>=overlap[rank];
	}

	/** Rank count for binding the filter to a coordinate table's family vocabulary. */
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

	final String configSha80,profileSha80,coreSha80,familyListSha80;
	private final int[] lo,hi,core;
	private final double[] overlap;
}
