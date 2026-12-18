package prot;

import java.util.Arrays;
import java.util.HashMap;

import prok.CallGenes;
import structures.ByteBuilder;

/**
 * Explicit feature-calling policy shared by source capture and grading inputs.
 * Fixed label truth never enters this API. Existing release configs retain legacy calling.
 *
 * Selects the feature-calling policy for assembly capture and grading.
 * Releases that omit the profile and RNA roster keep the historical caller
 * and report headers. Profile selection uses only deployment options.
 * Grading can use captured caller metadata to establish which RNA families
 * were available when the assembly was processed.
 *
 * @author Brian Bushnell, Yoimiya
 */
public final class MagQCCallerProfile{

	private MagQCCallerProfile(){}

	/**
	 * An absent profile preserves the historical caller and report bytes.
	 *
	 * Validates the caller options and returns whether to use an embedded profile.
	 * The profile and RNA roster must name a matching trained or public-default
	 * pair. Both pairs require two passes and deployment taxonomy classification.
	 *
	 * @param options parsed release options
	 * @return false when both caller options are absent
	 * @throws IllegalArgumentException if the profile, roster, or caller options conflict
	 */
	public static boolean enabled(final HashMap<String, String> options){
		assert(options!=null) : "Caller policy validation requires the parsed release options";
		final String profile=options.get("callerprofile"), roster=options.get("callerrna");
		if(profile==null){
			if(roster!=null){throw new IllegalArgumentException("callerrna requires callerprofile");}
			return false;
		}
		if(!(PROFILE.equals(profile) && RNA_ROSTER.equals(roster)) &&
			!(PUBLIC_PROFILE.equals(profile) && PUBLIC_RNA_ROSTER.equals(roster))){
			throw new IllegalArgumentException("Caller profile and RNA roster must name one matched trained or public-default policy");
		}
		if(!"2".equals(options.get("passes")) || !"taxonomy".equals(options.get("pgmmode"))){
			throw new IllegalArgumentException("The version1.9 feature caller requires passes=2 pgmmode=taxonomy");
		}
		if(options.containsKey("taxdomain") || options.containsKey("taxphylum")){
			throw new IllegalArgumentException("The version1.9 feature caller requires deployment classification, not a taxonomy override");
		}
		return true;
	}

	/**
	 * These are ordinary CallGenes options, also used by the independent CLI qualification.
	 *
	 * Returns a new argument array for the trained embedded profile.
	 * The same {@link CallGenes} options are used in the independent CLI check.
	 */
	public static String[] callerArguments(){
		return callerArguments(false);
	}

	/**
	 * The diagnostic changes only CDS cutoffs and the three newer RNA defaults, retaining two passes.
	 *
	 * Builds arguments for the selected embedded caller.
	 * The trained profile pins its CDS cutoffs. The public comparison uses the
	 * caller's default CDS cutoffs and enables three additional RNA families.
	 * Both use two passes.
	 *
	 * @param publicDefaults whether to use the public comparison policy
	 * @return a new array of caller arguments
	 */
	public static String[] callerArguments(final boolean publicDefaults){
		// This trained profile predates the three new ordinary defaults. Keep its
		// 17-family input contract fixed while standalone CallGenes retains them.
		final String[] trained=new String[]{"passes=2", "taxonomy=t", "annotation=off", "cds=t", "trna=t",
			"16s=t", "23s=t", "5s=t", "18s=f", "euk=f", "s18=f", "its=f",
			"ncrna=t", "tmrna=t", "sixs=t", "fmn=t", "sam1=t", "tpp=t", "glycine=t", "cobalamin=t",
			"samiv=f", "msik=f", "zmpztp=f",
			// These are the effective CDS settings used to train this profile.
			// Pin them before caller startup so later public defaults cannot alter the model's observations.
			"e1=0.35", "f1=0.08", "minorfscore=50", "minstartscore=-0.10"};
		if(!publicDefaults){return trained;}
		// Omit the four trained scalar overrides so the merged public caller supplies its defaults.
		final String[] current=Arrays.copyOf(trained, trained.length-4);
		int changed=0;
		for(int i=0; i<current.length; i++){
			if(current[i].equals("samiv=f") || current[i].equals("msik=f") || current[i].equals("zmpztp=f")){
				current[i]=current[i].substring(0, current[i].length()-1)+"t";
				changed++;
			}
		}
		if(changed!=3){throw new IllegalStateException("Public comparison must enable exactly the three newer RNA families");}
		return current;
	}

	/**
	 * Resolve once; a missing/default-off family cannot silently narrow the locked roster.
	 *
	 * Deterministic calling sets the process-wide SIMD_FMA and SIMD_FEED_FORWARD
	 * flags to false before opening the profile. The caller owns the returned profile.
	 * If roster validation fails, this method closes it.
	 *
	 * @return the open profile, or null for the historical caller
	 */
	static CallGenes.EmbeddedProfile open(final HashMap<String, String> options){
		if(!enabled(options)){return null;}
		// Gene-calling boundary nets use the same CellNet kernels as downstream inference.
		// Source maps must honor the numerical policy already applied by MagQCAssemblyBatch.
		if(parse.Parse.parseBoolean(options.get("deterministic"))){
			shared.Shared.SIMD_FMA=false;
			shared.Shared.SIMD_FEED_FORWARD=false;
		}
		final boolean publicDefaults=PUBLIC_PROFILE.equals(options.get("callerprofile"));
		final CallGenes.EmbeddedProfile profile=CallGenes.openEmbeddedProfile(callerArguments(publicDefaults));
		try{
			final String[] actual=profile.rnaFamilies(), expected=expectedRnaFamilies(publicDefaults);
			if(!Arrays.equals(actual, expected)){
				throw new IllegalStateException("Loaded RNA roster differs from "+RNA_ROSTER+": "+Arrays.toString(actual));
			}
			return profile;
		}catch(RuntimeException|Error failure){
			try{profile.close();}catch(RuntimeException|Error cleanup){failure.addSuppressed(cleanup);}
			throw failure;
		}
	}

	/** Returns a sorted copy of the RNA family names for the trained profile. */
	public static String[] expectedRnaFamilies(){
		return expectedRnaFamilies(false);
	}

	/**
	 * Returns a sorted array of the exact RNA family names for the selected profile.
	 *
	 * @param publicDefaults whether to include the three additional public families
	 * @return a new sorted roster
	 */
	public static String[] expectedRnaFamilies(final boolean publicDefaults){
		final String[] names={"tRNA", "16S", "23S", "prok5S", "rnasep", "srp_small", "srp_large",
			"tmrna", "sixs_rf00013", "sixs_rf01685", "fmn", "sam1", "tpp", "glycine",
			"cobalamin_rf00174", "cobalamin_rf01482", "cobalamin_rf01689"};
		if(!publicDefaults){
			Arrays.sort(names);
			return names;
		}
		final String[] current=Arrays.copyOf(names, names.length+3);
		current[names.length]="samiv";
		current[names.length+1]="msik";
		current[names.length+2]="zmpztp";
		Arrays.sort(current);
		return current;
	}

	/**
	 * These callers compete normally but have no predictor column in the frozen 1.9.3 model.
	 *
	 * Identifies the extra public RNA families. Their calls participate in
	 * feature selection. The frozen 1.9.3 predictor inputs retain the trained roster.
	 */
	static boolean additionalPublicRna(final String family){
		return "samiv".equals(family) || "msik".equals(family) || "zmpztp".equals(family);
	}

	/**
	 * A recorded complete roster distinguishes measured zero counts from omitted RNA calling.
	 *
	 * Checks that pinned capture metadata records the complete trained RNA roster.
	 * Each required header must occur once with its expected value. The digest
	 * suffix is checked before and after reading. A complete declaration lets
	 * grading distinguish a measured zero from an unavailable observation.
	 *
	 * @param metadata file containing the capture headers
	 * @param pin recorded digest suffix for the metadata file
	 * @throws IllegalArgumentException if the file or required declarations are invalid
	 */
	public static void requireCapturedRnaRoster(final java.nio.file.Path metadata, final String pin){
		if(metadata==null || !DigestSuffix.file(metadata.toString()).equals(DigestSuffix.requireSuffix(pin, "captured caller metadata"))){
			throw new IllegalArgumentException("Captured RNA availability requires unchanged pinned caller metadata");
		}
		final String[] keys={"#callerprofile", "#callerrna", "#caller_annotation", "#caller_18s", "#caller_rna_loaded"};
		final String[] expected={PROFILE, RNA_ROSTER, "off", "f", String.join(",", expectedRnaFamilies())};
		final boolean[] seen=new boolean[keys.length];
		final parse.LineParser1 parser=new parse.LineParser1('\t');
		final fileIO.ByteFile input=fileIO.ByteFile.makeByteFile1(metadata.toString(), false);
		try{
			for(byte[] row=input.nextLine(); row!=null; row=input.nextLine()){
				if(row.length==0){continue;}
				parser.set(row);
				for(int i=0; i<keys.length; i++){
					if(parser.termEquals(keys[i], 0)){
						if(seen[i] || parser.terms()!=2 || !parser.termEquals(expected[i], 1)){
							throw new IllegalArgumentException("Captured caller metadata has a missing, repeated or incomplete RNA declaration: "+keys[i]);
						}
						seen[i]=true;
						break;
					}
				}
			}
		}finally{if(input.close()){throw new IllegalArgumentException("Cannot finish reading captured caller metadata");}}
		for(int i=0; i<seen.length; i++){
			if(!seen[i]){throw new IllegalArgumentException("Captured caller metadata lacks "+keys[i]+"; missing RNA cannot be treated as zero");}
		}
		if(!DigestSuffix.file(metadata.toString()).equals(pin)){throw new IllegalArgumentException("Captured caller metadata changed while it was read");}
		assert(seen.length==expected.length) : "Each required RNA declaration has one exact expected value before availability is published";
	}

	/**
	 * Persist the effective selection alongside captures and reports; retain legacy headers verbatim.
	 *
	 * Publication requires the complete sorted roster and resolved resource identities.
	 * Only an enabled profile emits these caller headers.
	 */
	static void append(final ByteBuilder out, final HashMap<String, String> options, final String[] loaded,
			final ResourceIdentity resources){
		if(!enabled(options)){return;}
		if(loaded==null || resources==null || !Arrays.equals(loaded,
			expectedRnaFamilies(PUBLIC_PROFILE.equals(options.get("callerprofile"))))){
			throw new IllegalStateException("Do not publish caller metadata before the complete locked roster loads");
		}
		out.append("#callerprofile\t").append(options.get("callerprofile")).nl()
			.append("#callerrna\t").append(options.get("callerrna")).nl()
			.append("#caller_deterministic\t").append(parse.Parse.parseBoolean(options.get("deterministic"))).nl()
			.append("#caller_annotation\toff\n#caller_18s\tf\n#caller_rna_loaded\t");
		for(int i=0; i<loaded.length; i++){
			if(i>0){out.append(',');}
			out.append(loaded[i]);
		}
		out.nl();
		resources.append(out);
	}

	/**
	 * Each actual RNA payload/manifest and selected PGM is hashed once during serial startup.
	 * Capture consumers retain these explicit identities; a roster name alone is not a resource pin.
	 *
	 * Records digest suffixes during serial startup, once per normalized
	 * absolute path, for resolved RNA payloads and manifests and selected models.
	 * A roster names the families. The suffix and path identify each concrete
	 * resource used by the caller. The metadata rows list these in path order.
	 */
	static final class ResourceIdentity{
		ResourceIdentity(final CallGenes.EmbeddedProfile profile){
			if(profile==null || profile.resourcePaths().length==0){throw new IllegalArgumentException("Loaded RNA resource resolutions are required");}
			try{digest=java.security.MessageDigest.getInstance("SHA-256");}
			catch(java.security.NoSuchAlgorithmException e){throw new IllegalStateException(e);}
			add(profile.resourcePaths());
			add(profile.fallbackModelPaths());
		}
		/** Records each previously unseen path that fits a metadata field. */
		void add(final String[] paths){
			assert(paths!=null && paths.length>0) : "Resource/model identity comes from successful ordinary resolution";
			for(final String path:paths){
				final String resolved=java.nio.file.Paths.get(path).toAbsolutePath().normalize().toString();
				for(int i=0; i<resolved.length(); i++){
					if(Character.isISOControl(resolved.charAt(i))){throw new IllegalArgumentException("Resource path must fit one metadata field");}
				}
				if(!pins.containsKey(resolved)){pins.put(resolved, DigestSuffix.file(resolved, digest, buffer));}
			}
		}
		/** Emits one caller resource row per path in sorted order. */
		void append(final ByteBuilder out){
			if(pins.isEmpty()){throw new IllegalStateException("Caller metadata must identify its resolved resource payloads");}
			for(final java.util.Map.Entry<String, String> entry:pins.entrySet()){
				out.append("#caller_resource\t").append(entry.getValue()).tab().append(entry.getKey()).nl();
			}
		}
		private final java.util.TreeMap<String, String> pins=new java.util.TreeMap<String, String>();
		private final java.security.MessageDigest digest;
		private final byte[] buffer=new byte[1<<20];
	}

	public static final String PROFILE="prok-v19";
	public static final String RNA_ROSTER="all-prok-20261120";
	public static final String PUBLIC_PROFILE="prok-v19-public-20261210";
	public static final String PUBLIC_RNA_ROSTER="all-prok-20261210";
}
