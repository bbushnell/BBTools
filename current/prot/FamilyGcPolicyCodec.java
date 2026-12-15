package prot;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.Map;

import ddl.DDLFamilySearch.StructuralInputs;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import parse.LineParser1;
import parse.Parse;
import structures.ByteBuilder;

/**
 * Versioned policy serialization with embedded variance tables or explicit SD factor files.
 * Construction, preparation, evaluation and callers can read the same immutable
 * value instead of independently rebuilding a partial coefficient tuple. Factor
 * paths are loaded and tracked; in-memory policy equality also compares all values.
 * Reads and writes GC policies as ordered files or compact classifier metadata.
 * @author Brian Bushnell, Fischl
 */
public final class FamilyGcPolicyCodec{

	/*--------------------------------------------------------------*/
	/*----------------             Read             ----------------*/
	/*--------------------------------------------------------------*/

	/** Loads explicit corrected policies; historical sample-SD artifacts keep their legacy readers. */
	public static FamilyGcPolicy read(final Path path)throws IOException{
		return read(path, new StructuralInputs());
	}

	/**
	 * Phase owners retain this existing tracker for their final input-stability check.
	 * Tracks the policy and any external factor files, then verifies them before returning.
	 */
	public static FamilyGcPolicy read(final Path path, final StructuralInputs tracked)throws IOException{
		require(tracked!=null, "GC policy loading requires an explicit stability tracker");
		final FamilyGcPolicy policy=readFile(tracked.track(path), tracked);
		tracked.verify(); return policy;
	}

	/** Reads the full payload once from the already tracked immutable policy artifact. */
	private static FamilyGcPolicy readFile(final Path path, final StructuralInputs tracked)throws IOException{
		require(path!=null, "A complete GC policy requires an explicit input path");
		final ByteFile input=ByteFile.makeByteFile1(path.toString(), false);
		final LineParser1 parser=new LineParser1('\t');
		try{
			final byte[] header=input.nextLine();
			final boolean version3=Arrays.equals(header, HEADER_V3_BYTES);
			final boolean factors=Arrays.equals(header, HEADER_V4_BYTES);
			require(factors || version3 || Arrays.equals(header, HEADER_BYTES), "Unsupported GC policy format/version");
			final String mode=text(input, parser, "mode");
			require(factors ? mode.equals("separable_sd") :
				mode.equals("pooled_variance") || version3 && mode.equals("penalty_only"),
				"This policy format does not silently reinterpret a legacy GC mode");
			final double lambda=number(input, parser, "lambda"), exponent=number(input, parser, "exponent");
			if(mode.equals("penalty_only")){
				final int minimum=integer(input, parser, "minimum_aa"), maximum=integer(input, parser, "maximum_aa");
				require(input.nextLine()==null, "Penalty-only policy cannot carry a window or prior");
				return FamilyGcPolicy.penaltyOnly(lambda, exponent, minimum, maximum);
			}
			final double z=number(input, parser, "z");
			final int minimum=integer(input, parser, "minimum_aa"), maximum=integer(input, parser, "maximum_aa");
			final double shrinkage=number(input, parser, "shrinkage");
			final FamilyGcVariancePrior.Endpoints endpoints=FamilyGcVariancePrior.Endpoints.valueOf(
				text(input, parser, "endpoints"));
			final FamilyGcVariancePrior prior;
			if(factors){
				final String id=text(input, parser, "prior_id"), derivation=text(input, parser, "prior_derivation");
				final Path shortFile=path.getParent().resolve(text(input, parser, "short_factors"));
				final Path tailFile=path.getParent().resolve(text(input, parser, "tails_factors"));
				final double floor=number(input, parser, "sd_floor_fraction");
				require(input.nextLine()==null, "Unexpected trailing separable GC policy fields");
				prior=FamilyGcVariancePrior.readFactors(id, derivation, shortFile, tailFile, floor, tracked);
			}else{prior=readPrior(input, parser);}
			return FamilyGcPolicy.pooled(lambda, exponent, z, minimum, maximum, prior, shrinkage, endpoints);
		}finally{require(!input.close(), "Could not completely read GC policy: "+path);}
	}

	/** Loads a replaceable prior table without choosing lambda, exponent, Z or shrinkage. */
	public static FamilyGcVariancePrior readPrior(final Path path)throws IOException{
		return readPrior(path, new StructuralInputs());
	}

	/** A separately supplied fitted/empirical table uses the same versioned table section. */
	public static FamilyGcVariancePrior readPrior(final Path path, final StructuralInputs tracked)throws IOException{
		require(tracked!=null, "Prior table loading requires an explicit stability tracker");
		final Path actual=tracked.track(path);
		final ByteFile input=ByteFile.makeByteFile1(actual.toString(), false);
		final FamilyGcVariancePrior prior;
		try{prior=readPrior(input, new LineParser1('\t'));}
		finally{require(!input.close(), "Could not completely read GC prior: "+path);}
		tracked.verify(); return prior;
	}

	/**
	 * Shared table section is identical standalone and embedded inside a complete policy.
	 * Reads the declared length/variance knots and requires end of input after the last knot.
	 */
	private static FamilyGcVariancePrior readPrior(final ByteFile input, final LineParser1 parser){
		require(Arrays.equals(input.nextLine(), PRIOR_HEADER_BYTES), "Unsupported GC variance prior format/version");
		final String id=text(input, parser, "prior_id"), derivation=text(input, parser, "prior_derivation");
		final int priorMin=integer(input, parser, "prior_minimum_aa"), priorMax=integer(input, parser, "prior_maximum_aa");
		final int knots=integer(input, parser, "knots");
		require(knots>0, "The declared GC variance table must contain knots");
		require(Arrays.equals(input.nextLine(), KNOT_HEADER_BYTES), "GC policy requires the declared length/variance columns");
		final double[] lengths=new double[knots], variances=new double[knots];
		for(int i=0; i<knots; i++){
			final byte[] line=input.nextLine(); require(line!=null, "GC policy ended before its declared knot count");
			parser.set(line); require(parser.terms()==2, "GC prior knots require exactly length and variance");
			lengths[i]=decimal(parser, 0); variances[i]=decimal(parser, 1);
		}
		require(input.nextLine()==null, "Unexpected trailing GC policy rows or excess knots");
		return new FamilyGcVariancePrior(id, derivation, priorMin, priorMax, lengths, variances);
	}

	/**
	 * Ordered unique fields make missing, repeated and reordered policy parts visible.
	 * Advances to the next required two-column field and checks its name and nonempty value.
	 */
	private static void field(final ByteFile input, final LineParser1 parser, final String key){
		final byte[] line=input.nextLine(); require(line!=null, "GC policy is missing field: "+key);
		parser.set(line);
		require(parser.terms()==2 && parser.termEquals(key, 0) && !parser.termEquals("", 1),
			"GC policy requires exactly one ordered value for field: "+key);
	}

	/** Strings are retained policy labels, not per-member biological parsing allocations. */
	private static String text(final ByteFile input, final LineParser1 parser, final String key){
		field(input, parser, key); return parser.parseString(1);
	}

	/** Strict integer conversion rejects overflow in the small fixed metadata header. */
	private static int integer(final ByteFile input, final LineParser1 parser, final String key){
		return Integer.parseInt(text(input, parser, key));
	}

	/** Policy doubles round-trip exactly, including legitimate exponent-form values. */
	private static double number(final ByteFile input, final LineParser1 parser, final String key){
		field(input, parser, key); return decimal(parser, 1);
	}

	/** The existing Java-compatible parser preserves serialized double bits without global flags. */
	private static double decimal(final LineParser1 parser, final int field){
		assert(field>=0 && field<parser.terms()) : "Policy field shape is checked before numeric conversion";
		parser.setBounds(field); return Parse.parseDoubleSlow(parser.line(), parser.a(), parser.b());
	}

	/*--------------------------------------------------------------*/
	/*----------------             Write            ----------------*/
	/*--------------------------------------------------------------*/

	/** Writes a complete new policy file; never overwrites an existing artifact. */
	public static void write(final Path path, final FamilyGcPolicy policy){
		require(path!=null, "GC policy output requires an explicit path");
		requireCorrected(policy);
		policy.requireExecutable();
		final boolean factors=policy.prior!=null && policy.prior.surface!=null;
		if(factors){
			require(policy.prior.shortFactors!=null && policy.prior.tailFactors!=null,
				"Separable policy serialization requires explicit SHORT and TAILS factor-file references");
		}
		final ByteStreamWriter writer=new ByteStreamWriter(path.toString(), false, false, true);
		writer.start();
		try{
			final boolean pooled=policy.filterEnabled();
			writer.println(factors ? HEADER_V4 : pooled ? HEADER : HEADER_V3);
			writer.println("mode\t"+(factors ? "separable_sd" : pooled ? "pooled_variance" : "penalty_only"));
			writer.println("lambda\t"+Double.toString(policy.lambda));
			writer.println("exponent\t"+Double.toString(policy.exponent));
			if(pooled){writer.println("z\t"+Double.toString(policy.z));}
			writer.println("minimum_aa\t"+policy.minimumAa);
			writer.println("maximum_aa\t"+policy.maximumAa);
			if(pooled){
				writer.println("shrinkage\t"+Double.toString(policy.shrinkage));
				writer.println("endpoints\t"+policy.endpoints.name());
				if(factors){
					writer.println("prior_id\t"+policy.prior.id);
					writer.println("prior_derivation\t"+policy.prior.derivation);
					writer.println("short_factors\t"+policy.prior.shortFactors);
					writer.println("tails_factors\t"+policy.prior.tailFactors);
					writer.println("sd_floor_fraction\t"+Double.toString(policy.prior.surface.floor));
				}else{writePrior(writer, policy.prior);}
			}
		}finally{require(!writer.poisonAndWait(), "Could not finish GC policy: "+path);}
	}

	/** Emits a standalone table for an explicit later policy/table swap; no window is selected. */
	public static void writePrior(final Path path, final FamilyGcVariancePrior prior){
		require(path!=null && prior!=null, "Prior output requires an explicit path and immutable table");
		require(prior.surface==null, "Separable SD factors use the explicit policy-file reference route");
		final ByteStreamWriter writer=new ByteStreamWriter(path.toString(), false, false, true);
		writer.start();
		try{writePrior(writer, prior);}
		finally{require(!writer.poisonAndWait(), "Could not finish GC prior: "+path);}
	}

	/** Embedding and swapping tables share one exact serialized representation. */
	private static void writePrior(final ByteStreamWriter writer, final FamilyGcVariancePrior prior){
		assert(writer!=null && prior!=null) : "Validated policy/table writers supply a complete immutable prior";
		writer.println(PRIOR_HEADER);
		writer.println("prior_id\t"+prior.id);
		writer.println("prior_derivation\t"+prior.derivation);
		writer.println("prior_minimum_aa\t"+prior.minimumAa);
		writer.println("prior_maximum_aa\t"+prior.maximumAa);
		writer.println("knots\t"+prior.knots());
		writer.println(KNOT_HEADER);
		final ByteBuilder row=new ByteBuilder();
		for(int i=0; i<prior.knots(); i++){
			row.clear().appendSlow(prior.lengthAt(i)).tab().appendSlow(prior.varianceAt(i)).nl();
			writer.print(row);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------       Embedded policy        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Complete compact metadata stores actual table values, never a label standing in for a table.
	 * Encodes penalty-only policies or pooled policies with inline knots as gc_policy_ fields.
	 */
	public static LinkedHashMap<String, String> fields(final FamilyGcPolicy policy){
		requireCorrected(policy);
		require(policy.prior==null || policy.prior.surface==null,
			"Separable SD factors require a policy file; compact embedding is not implemented");
		final LinkedHashMap<String, String> out=new LinkedHashMap<String, String>();
		out.put(PREFIX+"version", "3");
		out.put(PREFIX+"mode", policy.filterEnabled() ? "pooled_variance" : "penalty_only");
		out.put(PREFIX+"lambda", Double.toString(policy.lambda));
		out.put(PREFIX+"exponent", Double.toString(policy.exponent));
		out.put(PREFIX+"minimum_aa", Integer.toString(policy.minimumAa));
		out.put(PREFIX+"maximum_aa", Integer.toString(policy.maximumAa));
		if(policy.filterEnabled()){
			out.put(PREFIX+"z", Double.toString(policy.z));
			out.put(PREFIX+"shrinkage", Double.toString(policy.shrinkage));
			out.put(PREFIX+"endpoints", policy.endpoints.name());
			out.put(PREFIX+"prior_id", policy.prior.id);
			out.put(PREFIX+"prior_derivation", policy.prior.derivation);
			out.put(PREFIX+"prior_minimum_aa", Integer.toString(policy.prior.minimumAa));
			out.put(PREFIX+"prior_maximum_aa", Integer.toString(policy.prior.maximumAa));
			out.put(PREFIX+"knots", Integer.toString(policy.prior.knots()));
			for(int i=0; i<policy.prior.knots(); i++){
				out.put(PREFIX+"length_"+i, Double.toString(policy.prior.lengthAt(i)));
				out.put(PREFIX+"variance_"+i, Double.toString(policy.prior.varianceAt(i)));
			}
		}
		return out;
	}

	/** Any field in the namespace selects explicit corrected semantics, including malformed partial input. */
	public static boolean hasFields(final Map<String, String> source){
		require(source!=null, "GC metadata requires its containing header");
		for(String key:source.keySet()){if(key.startsWith(PREFIX)){return true;}}
		return false;
	}

	/** Copies only GC fields; callers use this for forwarding and truthful effective-policy reporting. */
	public static LinkedHashMap<String, String> policyFields(final Map<String, String> source){
		require(source!=null, "GC metadata requires its containing header");
		final LinkedHashMap<String, String> out=new LinkedHashMap<String, String>();
		for(Map.Entry<String, String> entry:source.entrySet()){
			if(entry.getKey().startsWith(PREFIX)){out.put(entry.getKey(), entry.getValue());}
		}
		return out;
	}

	/** Removes the complete namespace for an explicit GC-off path, never for fitted-parent validation. */
	public static void removeFields(final Map<String, String> source){
		for(String key:policyFields(source).keySet()){source.remove(key);}
	}

	/** Decodes all fields and rejects unknown or excess entries, so a typo cannot disable part of a policy. */
	public static FamilyGcPolicy readFields(final Map<String, String> source){
		final Map<String, String> values=policyFields(source);
		require("3".equals(value(values, "version")), "Unsupported embedded GC policy version");
		final String mode=value(values, "mode");
		final double lambda=Double.parseDouble(value(values, "lambda"));
		final double exponent=Double.parseDouble(value(values, "exponent"));
		final int minimum=Integer.parseInt(value(values, "minimum_aa"));
		final int maximum=Integer.parseInt(value(values, "maximum_aa"));
		final FamilyGcPolicy result;
		if(mode.equals("penalty_only")){
			result=FamilyGcPolicy.penaltyOnly(lambda, exponent, minimum, maximum);
		}else{
			require(mode.equals("pooled_variance"), "Unsupported embedded GC policy mode");
			final int knots=Integer.parseInt(value(values, "knots"));
			require(knots>0 && knots<=(values.size()-14)/2,
				"GC knot count must fit the supplied complete metadata before allocating arrays");
			final double[] lengths=new double[knots], variances=new double[knots];
			for(int i=0; i<knots; i++){
				lengths[i]=Double.parseDouble(value(values, "length_"+i));
				variances[i]=Double.parseDouble(value(values, "variance_"+i));
			}
			final FamilyGcVariancePrior prior=new FamilyGcVariancePrior(value(values, "prior_id"),
				value(values, "prior_derivation"), Integer.parseInt(value(values, "prior_minimum_aa")),
				Integer.parseInt(value(values, "prior_maximum_aa")), lengths, variances);
			result=FamilyGcPolicy.pooled(lambda, exponent, Double.parseDouble(value(values, "z")),
				minimum, maximum, prior, Double.parseDouble(value(values, "shrinkage")),
				FamilyGcVariancePrior.Endpoints.valueOf(value(values, "endpoints")));
		}
		require(values.keySet().equals(fields(result).keySet()), "Unknown or incomplete embedded GC policy fields");
		return result;
	}

	/** A corrected binding cannot inherit any part of the historical coefficient/window tuple. */
	public static void rejectLegacyFields(final Map<String, String> values){
		for(String key:LEGACY_FIELDS){
			require(!values.containsKey(key), "Complete GC policy cannot be mixed with legacy option: "+key);
		}
	}

	/** Checks the actual observation interval rather than changing a supplied policy to make it fit. */
	public static void requireInterval(final FamilyGcPolicy policy, final int minimum, final int maximum){
		requireCorrected(policy);
		require(policy.minimumAa==minimum && policy.maximumAa==maximum,
			"Complete GC policy interval differs from the family observation interval");
	}

	/** Required metadata never acquires an inferred value when a field is absent. */
	private static String value(final Map<String, String> values, final String name){
		final String text=values.get(PREFIX+name);
		require(text!=null && !text.isEmpty(), "Missing embedded GC policy field: "+name);
		return text;
	}

	/** Rejects unresolved or legacy semantics before serialization or production binding. */
	private static void requireCorrected(final FamilyGcPolicy policy){
		require(policy!=null && policy.corrected() && policy.complete(), "Require a complete corrected GC policy");
		policy.requireExecutable();
	}

	/*--------------------------------------------------------------*/
	/*----------------           Constants          ----------------*/
	/*--------------------------------------------------------------*/

	private static void require(final boolean valid, final String why){
		if(!valid){throw new IllegalArgumentException(why);}
	}
	private FamilyGcPolicyCodec(){}
	private static final String HEADER="#family_gc_policy\tversion=2";
	private static final String HEADER_V3="#family_gc_policy\tversion=3";
	private static final byte[] HEADER_V3_BYTES=HEADER_V3.getBytes(StandardCharsets.US_ASCII);
	private static final String HEADER_V4="#family_gc_policy\tversion=4";
	private static final byte[] HEADER_V4_BYTES=HEADER_V4.getBytes(StandardCharsets.US_ASCII);
	private static final String PREFIX="gc_policy_";
	private static final String[] LEGACY_FIELDS={"familygclambda","familygcp","gcfilter","gc_z",
		"gc_minimum_members","familygcfilter","familygcz"};
	private static final String PRIOR_HEADER="#family_gc_variance_prior\tversion=1";
	private static final byte[] PRIOR_HEADER_BYTES=PRIOR_HEADER.getBytes(StandardCharsets.US_ASCII);
	private static final String KNOT_HEADER="mean_length_aa\tmean_sample_variance";
	private static final byte[] HEADER_BYTES=HEADER.getBytes(StandardCharsets.US_ASCII);
	private static final byte[] KNOT_HEADER_BYTES=KNOT_HEADER.getBytes(StandardCharsets.US_ASCII);
}
