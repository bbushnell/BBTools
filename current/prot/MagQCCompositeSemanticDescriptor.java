package prot;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;

import fileIO.ByteFile;
import parse.LineParser1;
import parse.PreParser;
import shared.Shared;
import structures.ByteBuilder;

/**
 * Ordered composite coordinates from authenticated schema5/6 subnet bundles.
 * This describes input meaning and provenance, not inherited checkpoint statistics,
 * a training population, or permission to fit or transfer a model.
 *
 * Writes deterministic JSON for the ordered composite inputs and outputs of
 * schema 5, 6, and 7 subnet bundles. The descriptor binds column meaning and
 * provenance to the bundle and the resources that define its inputs.
 * Checkpoint statistics, training rows, and model fit or transfer decisions
 * have their own contracts.
 *
 * @author Yoimiya
 */
public final class MagQCCompositeSemanticDescriptor{

	public static final String SCHEMA="magqc_composite_ordered_semantic_descriptor_v1";
	public static final String POLICY="magqc_prepared_composite_semantic_v1";

	/**
	 * Schema5 aliases come from the accepted identity join, never ordinal shifts.
	 *
	 * Builds the schema 5 descriptor in the original bundle order. The family
	 * projection resolves original representatives to permanent IDs, and the
	 * alias join resolves member identities by name.
	 */
	public static ByteBuilder oldDescriptor(final MagQCNetBundle bundle, final String bundlePin,
			final MagQCFamilyProjectionTables projection, final String projectionPin,
			final Map<String, String> aliases, final String aliasPin, final MagQCExpectedCopyBinding binding) throws IOException{
		require(bundle!=null && bundle.trackedRatio() && bundle.ordinarySize()==131 && bundle.size()==132,
			"Old composite descriptors require the complete schema5 bundle");
		require(projection!=null && aliases!=null && aliases.size()==131,
			"Old composite coordinates need the permanent-family projection and complete131-member identity join");
		final HashMap<String, Integer> idsByRepresentative=new HashMap<String, Integer>();
		for(int i=0; i<projection.familyCount; i++){
			require(idsByRepresentative.put(projection.representative(i), projection.familyId(i))==null,
				"Permanent family projection contains a duplicate representative");
		}
		final String familyValues=bundle.metadata("family_list_values");
		require(familyValues!=null, "Schema5 composite lacks the original ordered family representatives");
		final String[] representatives=familyValues.split(",", -1);
		require(representatives.length==4537, "Schema5 composite requires the original4537 family columns");
		final int[] ids=new int[representatives.length];
		for(int i=0; i<ids.length; i++){
			final Integer id=idsByRepresentative.get(representatives[i]);
			require(id!=null, "Old family representative has no permanent identity: "+representatives[i]);
			ids[i]=id;
		}
		final String[] actual=new String[131];
		for(int i=0; i<actual.length; i++){actual[i]=bundle.subnet(i).id;}
		final String[] members=resolveMembers(actual, aliases);
		return descriptor(bundle, bundlePin, ids, ids, members, projectionPin, aliasPin, binding, 10247);
	}

	/**
	 * Sampling-origin names and canonical bundle names are distinct admitted vocabularies.
	 * Both spellings may resolve the same identity, but never twice within one bundle.
	 *
	 * Resolves sampling-origin or canonical member names in the supplied order.
	 * The result must cover each canonical member exactly once, and any name
	 * present in both vocabularies must resolve unambiguously.
	 */
	public static String[] resolveMembers(final String[] actual, final Map<String, String> aliases){
		require(actual!=null && aliases!=null && actual.length==aliases.size(), "Identity join needs complete canonical coverage");
		unique(aliases.keySet().toArray(new String[0]), "old-origin");
		unique(aliases.values().toArray(new String[0]), "canonical subnet");
		final HashSet<String> canonical=new HashSet<String>(aliases.values()), seen=new HashSet<String>();
		final String[] result=new String[actual.length];
		for(int i=0; i<actual.length; i++){
			final String id=actual[i], mapped=aliases.get(id);
			require(id!=null && (mapped!=null || canonical.contains(id)), "Identity join omits actual bundle member "+id);
			require(mapped==null || !canonical.contains(id) || mapped.equals(id), "Ambiguous old-origin/canonical interpretation for "+id);
			result[i]=mapped==null ? id : mapped;
			require(seen.add(result[i]), "Repeated canonical member after alias resolution: "+result[i]);
		}
		require(seen.equals(canonical), "Identity join does not exhaust canonical membership");
		return result;
	}

	/**
	 * Schema6 raw pairs follow enabled full-reference ranks, not family IDs sorted numerically.
	 *
	 * Builds the schema 6 or 7 descriptor from the bundle's authenticated input
	 * view. Raw family pairs follow ascending enabled full-reference ranks.
	 * Schema 7 includes the generic RNA columns.
	 */
	public static ByteBuilder newDescriptor(final MagQCNetBundle bundle, final String bundlePin,
			final MagQCExpectedCopyBinding binding) throws IOException{
		require(bundle!=null && (bundle.v19Layout() || bundle.v193Layout()) && bundle.ordinarySize()==132 && bundle.size()==133,
			"New composite descriptors require the complete schema6 bundle");
		final MagQCNetBundle.V19Inputs inputs=bundle.v19Inputs();
		final int[] allIds=new int[inputs.familyCount()];
		for(int i=0; i<allIds.length; i++){allIds[i]=inputs.familyId(i);}
		final int[] ranks=bundle.v19EnabledFamilyRanks(), ids=new int[ranks.length];
		final boolean[] enabled=inputs.enabledFamilies();
		for(int i=0; i<ranks.length; i++){
			require(ranks[i]>=0 && ranks[i]<enabled.length && enabled[ranks[i]] && (i==0 || ranks[i]>ranks[i-1]),
				"Schema6 raw pair order must match ascending enabled full-reference ranks");
			ids[i]=inputs.familyId(ranks[i]);
		}
		final String[] members=new String[inputs.ordinarySize()];
		for(int i=0; i<members.length; i++){members[i]=inputs.id(i);}
		return descriptor(bundle, bundlePin, ids, allIds, members, inputs.projectionPin(), null, binding, bundle.v193Layout() ? 18051 : 18025);
	}

	/**
	 * The actual formatter emits four learned values, two ratios, then two magnifiers.
	 *
	 * Uses the uncapped layout after validating the expected-copy binding.
	 */
	private static ByteBuilder descriptor(final MagQCNetBundle bundle, final String bundlePin,
			final int[] families, final int[] allFamilies, final String[] members, final String projectionPin,
			final String aliasPin, final MagQCExpectedCopyBinding binding, final int expectedWidth) throws IOException{
		require(bundle.metadata("subnet_output_cap_profile")==null,
			"Capped composite inputs need their own semantics; this descriptor admits only the uncapped formatter");
		final MagQCNetBundle.FrozenInputs frozen=bundle.requireFrozenInputs();
		final MagQCV14Contract contract=bundle.v14Contract();
		require(binding!=null && binding.numFam()==allFamilies.length && binding.size()==members.length &&
			binding.familyListSha256().equals(bundle.metadata("family_list_sha256")) &&
			binding.releaseManifestSha256().equals(bundle.metadata("ordinary_release_manifest_sha80")),
			"Composite semantic arithmetic needs the actual bundle-bound expected-copy population mapping");
		require(contract.ordinaryExtra==10, "Composite suffix requires all ten observed V14 features");
		unique(members, "canonical subnet");
		final HashSet<Integer> familyIds=new HashSet<Integer>();
		for(final int id:families){require(id>=0 && familyIds.add(id), "Raw composite family IDs must be nonnegative and unique");}
		final String familyScope=familyScope(families), observationScope=familyScope(allFamilies);
		final String markerScope=markerScope(bundle, binding, allFamilies);
		final boolean genericRna=bundle.v193Layout();
		final int width=8*members.length+2*families.length+frozen.phyla().size()+17+10+1+22
			+(genericRna ? 2*MagQCObservationLayout.GENERIC_COUNT : 0);
		require(width==expectedWidth, "Composite descriptor width differs from its explicit formatter version: "+width);
		final ByteBuilder bb=new ByteBuilder("{\n");
		field(bb, "schema", SCHEMA);
		field(bb, "kind", "composite");
		bb.append("  \"fixture\": ").append(contract.fixture ? "true" : "false").append(",\n");
		field(bb, "policy", POLICY);
		field(bb, "input_layout", genericRna ? MagQCVectorMaker.JOINT_V193_COMPOSITE_LAYOUT : bundle.v19Layout() ? MagQCVectorMaker.JOINT_V19_COMPOSITE_LAYOUT : MagQCVectorMaker.JOINT_V17_COMPOSITE_LAYOUT);
		field(bb, "bundle_sha80", DigestSuffix.requireSuffix(bundlePin, "composite bundle"));
		field(bb, "projection_receipt_sha80", DigestSuffix.requireSuffix(projectionPin, "composite family projection"));
		if(aliasPin!=null){field(bb, "alias_mapping_sha80", DigestSuffix.requireSuffix(aliasPin, "old subnet identity join"));}
		field(bb, "family_list_sha80", DigestSuffix.requireSuffix(bundle.metadata("family_list_sha256"), "composite family list"));
		field(bb, "requiredness_sha80", contract.requirednessPin);
		field(bb, "size_markers_sha80", contract.markersPin);
		field(bb, "modeled_family_universe_sha80", familyScope);
		field(bb, "observation_family_universe_sha80", observationScope);
		field(bb, "marker_population_operands_sha80", markerScope);
		field(bb, "expected_copy_table_sha80", DigestSuffix.requireSuffix(binding.tableSha256(), "expected-copy table"));
		field(bb, "expected_copy_population_sha80", DigestSuffix.requireSuffix(binding.declarationSha256(), "expected-copy populations"));
		bb.append("  \"input_width\": ").append(width).append(",\n  \"output_width\": 10,\n  \"inputs\": [\n");
		final Rows rows=new Rows(bb);
		final String[] learned=MagQCNetBundle.ordinarySixOutputNames();
		for(int i=0; i<members.length; i++){
			require(bundle.subnet(i).expectedOutputs==6, "Composite ordinary member must have six learned outputs");
			require(binding.subnetId(i).equals(bundle.subnet(i).id), "Expected-copy binding order differs from actual bundle order");
			for(int j=0; j<4; j++){rows.member(members[i], learned[j], "learned");}
			final String operands=binding.semanticSha80(i, allFamilies);
			rows.arithmetic(members[i], "observed_expected", operands);
			rows.arithmetic(members[i], "excess_expected", operands);
			for(int j=4; j<6; j++){rows.member(members[i], learned[j], "learned");}
		}
		for(final int id:families){
			rows.add("{\"kind\":\"family_presence\",\"family_id\":"+id+"}");
			rows.add("{\"kind\":\"family_excess\",\"family_id\":"+id+",\"cap\":16,\"divisor\":16}");
		}
		for(final String phylum:frozen.phyla()){rows.named("phylum_one_hot", "phylum", phylum);}
		final double[] scales={frozen.meanLog2Bp, 0, 0, frozen.meanLog2Cds, 0, frozen.meanGeneLength, frozen.meanGeneLengthStd, 0, 0};
		for(int i=0; i<CONTEXT.length; i++){
			rows.add("{\"kind\":\"context_scalar\",\"name\":"+q(CONTEXT[i])+
				(scales[i]==0 ? "" : ",\"numerator_scale\":0.5,\"divisor\":"+Double.toString(scales[i]))+
				(i==4 ? ",\"family_universe_sha80\":"+q(familyScope) : "")+"}");
		}
		for(final String domain:DOMAINS){rows.named("domain_one_hot", "domain", domain);}
		for(final String name:RNA){
			rows.rna(name);
		}
		if(genericRna){
			for(int i=0; i<MagQCObservationLayout.GENERIC_COUNT; i++){
				rows.rna(MagQCObservationLayout.nonproteinKey(MagQCObservationLayout.EXTENDED_COUNT+i));
			}
		}
		rows.add("{\"kind\":\"composite_ratio\",\"name\":\"mapped_to_cds\",\"observation_family_universe_sha80\":"+q(observationScope)+"}");
		final String[] extras=MagQCV14Features.COLUMNS.split("\\t", -1);
		for(int i=0; i<extras.length; i++){
			String scope=i>=2 && i<=8 ? ",\"family_universe_sha80\":"+q(familyScope) : "";
			if(i==3){scope+=",\"marker_population_operands_sha80\":"+q(markerScope);}
			if(i>=4 && i<=8){scope+=",\"requiredness_sha80\":"+q(contract.requirednessPin);}
			if(i==8){scope+=",\"minimum_presence\":0.5,\"minimum_multicopy_carriers\":0.5";}
			rows.add("{\"kind\":\"v14_observation_extra\",\"name\":"+q(extras[i])+scope+"}");
		}
		final MagQCNetBundle.Subnet size=bundle.subnet(bundle.ordinarySize());
		require("size".equals(size.id) && size.expectedOutputs==10, "Composite suffix must use the terminal ten-output size member");
		for(final String name:MagQCV14Contract.NAMES){rows.named("size_output", "name", name);}
		rows.add("{\"kind\":\"composite_ratio\",\"name\":\"log2_observed_to_predicted_bp\",\"size_head\":\"size_lin\",\"linear_bp_scale\":"+Double.toString(contract.linearScale)+"}");
		rows.add("{\"kind\":\"v17_ratio\",\"name\":"+q(MagQCV17Features.COLUMN)+",\"family_universe_sha80\":"+q(familyScope)+"}");
		require(rows.count==width, "Ordered composite descriptor did not exhaust the formatter width");
		bb.append("\n  ],\n  \"outputs\": [\n");
		final Rows outputs=new Rows(bb);
		for(final String name:OUTPUTS){outputs.named("composite_output", "name", name);}
		return bb.append("\n  ]\n}\n");
	}

	/**
	 * Metadata is small; uniqueness is checked once rather than tolerated by a later join.
	 *
	 * Appends indexed JSON rows and checks identity uniqueness within the current array.
	 */
	private static final class Rows{
		Rows(final ByteBuilder bb_){assert(bb_!=null) : "Descriptor rows need one owner buffer"; bb=bb_;}
		void add(final String semantic){
			require(seen.add(semantic), "Repeated composite semantic identity: "+semantic);
			if(count>0){bb.append(",\n");}
			bb.append("    {\"index\":").append(count++).append(",\"semantic\":").append(semantic).append('}');
		}
		void named(final String kind, final String key, final String value){
			require(value!=null && !value.isEmpty(), "Composite semantic names must be explicit");
			add("{\"kind\":"+q(kind)+","+q(key)+":"+q(value)+"}");
		}
		void member(final String id, final String name, final String source){
			require(id!=null && name!=null, "Subnet semantic coordinates require member and output identity");
			add("{\"kind\":\"subnet_feature\",\"member\":"+q(id)+",\"name\":"+q(name)+",\"source\":"+q(source)+"}");
		}
		void arithmetic(final String id, final String name, final String operands){
			require(operands!=null, "Expected-copy coordinates require actual compiled operands");
			add("{\"kind\":\"subnet_feature\",\"member\":"+q(id)+",\"name\":"+q(name)+",\"source\":\"arithmetic\",\"operands_sha80\":"+q(operands)+"}");
		}
		/** Same direct count transform for old and newly appended RNA identities. */
		void rna(final String name){
			named("ncrna_presence", "name", name);
			add("{\"kind\":\"ncrna_clipped_scaled_count\",\"name\":"+q(name)+",\"cap\":32,\"divisor\":32}");
		}
		final ByteBuilder bb;
		final HashSet<String> seen=new HashSet<String>();
		int count;
	}

	/**
	 * The accepted four-column join is a keyed mapping, not a source-order declaration.
	 *
	 * Checks file size before opening and the digest suffix before and after parsing.
	 * The first two columns supply unique source and destination names.
	 */
	public static Map<String, String> aliases(final Path path, final String pin) throws IOException{
		require(path!=null && Files.size(path)<=1<<20, "Subnet identity mapping must be a bounded named file");
		checkPin(path, pin);
		final LinkedHashMap<String, String> result=new LinkedHashMap<String, String>();
		final ByteFile input=ByteFile.makeByteFile(path.toString(), false);
		final LineParser1 p=new LineParser1('\t');
		try{
			final byte[] header=input.nextLine();
			require(header!=null && Arrays.equals(header, "old_origin\tnew_member\tpopulation_type\tpopulation_name".getBytes(java.nio.charset.StandardCharsets.UTF_8)),
				"Subnet identity mapping header differs from the accepted four-column contract");
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				p.set(line);
				require(p.terms()==4, "Malformed subnet identity mapping row");
				final String old=p.parseString(0), current=p.parseString(1);
				require(!old.isEmpty() && !current.isEmpty() && result.put(old, current)==null, "Missing or duplicate old subnet identity");
			}
		}finally{require(!input.close(), "Subnet identity mapping reader failed while closing");}
		unique(result.values().toArray(new String[0]), "mapped subnet");
		checkPin(path, pin);
		return result;
	}

	/** Verifies the named bundle and writes a new descriptor for the explicitly selected version. */
	public static void main(final String[] args) throws Exception{
		final PreParser pp=new PreParser(args, MagQCCompositeSemanticDescriptor.class, false);
		try{
			final Map<String, String> a=new LinkedHashMap<String, String>();
			for(final String arg:pp.args){
				final int equals=arg.indexOf('=');
				require(equals>0, "Arguments must be key=value");
				final String key=arg.substring(0, equals).toLowerCase(Locale.ROOT);
				require(KEYS.contains(key) && a.put(key, arg.substring(equals+1))==null, "Unknown or duplicate argument "+key);
			}
			final String version=required(a, "version"); require(version.equals("5") || version.equals("6") || version.equals("193"), "Select version=5, version=6 or version=193 explicitly");
			final Path bundlePath=Paths.get(required(a, "bundle")), out=Paths.get(required(a, "out"));
			require(!Files.exists(out), "Refusing to overwrite an existing composite descriptor");
			final String bundlePin=required(a, "bundlesha80");
			checkPin(bundlePath, bundlePin);
			final MagQCNetBundle bundle=version.equals("5") ? MagQCNetBundle.loadV17(bundlePath)
				: version.equals("193") ? MagQCNetBundle.loadV193(bundlePath) : MagQCNetBundle.loadV19(bundlePath);
			final String table=required(a, "expectedcopytable"), tablePin=required(a, "expectedcopytablesha80");
			final ByteBuilder descriptor;
			if(version.equals("5")){
				final String projectionPin=required(a, "projectionreceiptsha80"), aliasPin=required(a, "aliasessha80");
				final MagQCFamilyProjectionTables projection=new MagQCFamilyProjectionTables(Paths.get(required(a, "projectionreceipt")), projectionPin);
				final MagQCExpectedCopyBinding binding=MagQCExpectedCopyBinding.bind(table, tablePin, bundle,
					required(a, "subnetpopulations"), required(a, "subnetpopulationssha80"), 4537);
				descriptor=oldDescriptor(bundle, bundlePin, projection, projectionPin, aliases(Paths.get(required(a, "aliases")), aliasPin), aliasPin, binding);
			}else{
				require(!a.containsKey("aliases") && !a.containsKey("aliasessha80") && !a.containsKey("projectionreceipt") && !a.containsKey("projectionreceiptsha80") &&
					!a.containsKey("subnetpopulations") && !a.containsKey("subnetpopulationssha80"),
					"Schema6 composite identities come from its authenticated embedded projection, not old mapping arguments");
				descriptor=newDescriptor(bundle, bundlePin, version.equals("193") ?
					MagQCExpectedCopyBinding.bindV193(table, tablePin, bundle) : MagQCExpectedCopyBinding.bindV19(table, tablePin, bundle));
			}
			checkPin(bundlePath, bundlePin);
			Files.write(out, descriptor.toBytes(), StandardOpenOption.CREATE_NEW, StandardOpenOption.WRITE);
			System.out.println("MAGQC_COMPOSITE_SEMANTIC_DESCRIPTOR_PASS version="+version);
		}finally{Shared.closeStream(pp.outstream);}
	}

	/**
	 * A set of participating permanent IDs is part of the arithmetic, not its physical ranks.
	 *
	 * Digests the sorted permanent IDs to bind arithmetic to its participating family set.
	 */
	private static String familyScope(final int[] ids){
		require(ids!=null && ids.length>0, "Derived-feature arithmetic needs its actual family universe");
		final int[] sorted=ids.clone();
		Arrays.sort(sorted);
		final ByteBuilder bb=new ByteBuilder("sorted_permanent_family_ids_v1\n");
		for(int i=0; i<sorted.length; i++){
			require(sorted[i]>=0 && (i==0 || sorted[i]>sorted[i-1]), "Family universe contains invalid or repeated IDs");
			bb.append(sorted[i]).nl();
		}
		return DigestSuffix.bytes(bb.toBytes());
	}
	/**
	 * The predicted-phylum ratio uses declared phylum marker sets and an all-family fallback.
	 *
	 * Digests the named phylum marker sets in phylum order. The descriptor also
	 * binds the modeled family universe used when a marker set is unavailable.
	 */
	private static String markerScope(final MagQCNetBundle bundle, final MagQCExpectedCopyBinding binding, final int[] ids){
		require(bundle!=null && binding!=null, "Marker arithmetic requires the bound bundle and declared populations");
		final java.util.TreeMap<String, String> populations=new java.util.TreeMap<String, String>();
		for(int i=0; i<bundle.ordinarySize(); i++){
			final MagQCNetBundle.Subnet subnet=bundle.subnet(i);
			if(!subnet.id.startsWith("marker_qc_") || !binding.populationType(i).equals("phylum")){continue;}
			require(subnet.type.equals("famset") && subnet.familyRanks!=null, "Phylum markers need explicit protein subsets");
			final int[] members=new int[subnet.familyRanks.length];
			for(int j=0; j<members.length; j++){members[j]=ids[subnet.familyRanks[j]];}
			require(populations.put(binding.populationName(i), familyScope(members))==null, "Phylum marker population is repeated");
		}
		final ByteBuilder bb=new ByteBuilder("phylum_marker_family_sets_v1\n");
		for(final Map.Entry<String, String> entry:populations.entrySet()){bb.append(entry.getKey()).tab().append(entry.getValue()).nl();}
		return DigestSuffix.bytes(bb.toBytes());
	}

	private static void unique(final String[] names, final String label){
		final HashSet<String> seen=new HashSet<String>();
		for(final String name:names){require(name!=null && !name.isEmpty() && seen.add(name), "Missing or repeated "+label+" identity");}
	}
	private static void checkPin(final Path path, final String pin) throws IOException{
		require(DigestSuffix.file(path.toString()).equals(DigestSuffix.requireSuffix(pin, "composite descriptor input")), "Composite descriptor input changed: "+path);
	}
	private static String required(final Map<String, String> a, final String key){
		final String value=a.get(key); require(value!=null && !value.isEmpty(), "Missing required argument "+key); return value;
	}
	private static void require(final boolean condition, final String message){if(!condition){throw new IllegalArgumentException(message);}}
	private static String q(final String value){return MagQCV19SemanticDescriptor.quoteJson(value);}
	private static void field(final ByteBuilder bb, final String key, final String value){bb.append("  ").append(q(key)).append(": ").append(q(value)).append(",\n");}
	private static final HashSet<String> KEYS=new HashSet<String>(Arrays.asList("version", "bundle", "bundlesha80", "out", "projectionreceipt", "projectionreceiptsha80", "aliases", "aliasessha80",
		"expectedcopytable", "expectedcopytablesha80", "subnetpopulations", "subnetpopulationssha80"));
	private static final String[] CONTEXT={"scaled_log2_bp", "gc_fraction", "coding_fraction", "scaled_log2_cds", "log2_richness", "scaled_mean_gene_length", "scaled_gene_length_sd", "hh", "caga"};
	private static final String[] DOMAINS={"bacteria", "archaea", "fungi", "plant", "animal", "protist", "virus", "other"};
	private static final String[] RNA={"r16", "r23", "r5", "rother", "trna"};
	private static final String[] OUTPUTS={"gene_completeness", "gene_contamination", "bp_completeness", "bp_contamination", "gene_completeness_error", "gene_contamination_error", "contamination_ge_0.01", "completeness_gt_0.99", "magnified_completeness", "magnified_contamination"};
}
