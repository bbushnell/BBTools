package prot;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardOpenOption;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;

import parse.PreParser;
import shared.Shared;
import structures.ByteBuilder;

/**
 * Ordered semantic descriptor for the schema6/7 ordinary training inputs.
 * This is a layout-only contract: it binds the exact columns emitted by
 * MagQCVectorMaker.formatPreparedSubnetInputBin, without inherited effective
 * statistics from a checkpoint and without new-population fitted statistics.
 *
 * Writes deterministic JSON describing the ordered input and output columns
 * for schema 6 and 7 ordinary subnets and the size subnet. Descriptors bind
 * the released formatter layout to authenticated bundle metadata. Their
 * identity covers column definitions and order. Checkpoint and population-fitted
 * statistics are handled separately.
 * The ordinary layout follows {@code MagQCVectorMaker.formatPreparedSubnetInputBin}.
 *
 * @author Nilou
 */
public final class MagQCV19SemanticDescriptor{

	public static final String SCHEMA="magqc_v19_ordered_semantic_descriptor_v1";
	public static final String POLICY="magqc_v19_formatPreparedSubnetInputBin_semantic_v1";
	public static final String SIZE_POLICY="magqc_v19_formatPreparedSizeInputBin_semantic_v1";
	public static final long MAX_DESCRIPTOR_BYTES=1L<<20;

	/**
	 * Size observations are independent of the selected row population and contain no truth labels.
	 * Order follows MagQCVectorMaker.appendPreparedSizeInputs, including the clipped/scaled RNA count channel.
	 *
	 * Describes the 214 inputs and ten outputs of the size subnet. Input identity
	 * comes from the formatter, authenticated marker table, and bundle metadata.
	 * Input layout is independent of which rows are selected. Output entries name
	 * the model heads.
	 * The observation-only size inputs follow
	 * {@code MagQCVectorMaker.appendPreparedSizeInputs}, including its
	 * clipped and scaled RNA count. Truth labels never enter the input layout.
	 */
	public static ByteBuilder sizeDescriptor(final MagQCNetBundle.V19Inputs inputs, final String markersPath,
			final String markersPin){
		if(inputs==null || markersPath==null || !inputs.contract.markersPin.equals(markersPin)){
			throw new IllegalArgumentException("Size descriptor requires the marker resource already bound by the V19 context");
		}
		final String familyPin=DigestSuffix.requireSuffix(inputs.metadata("family_list_sha256"), "V19 family list");
		final MagQCSizeFeatures markers=inputs.v193Layout() ?
			MagQCSizeFeatures.loadV193(markersPath, markersPin, inputs.contract.requirednessPin, familyPin, inputs.familyCount()) :
			MagQCSizeFeatures.load(markersPath, markersPin, inputs.contract.requirednessPin, familyPin, inputs.familyCount());
		markers.requireEnabled(inputs.enabledFamilies());
		final int[] ranks=markers.markerRanks(), ids=new int[ranks.length];
		for(int i=0; i<ranks.length; i++){ids[i]=inputs.familyId(ranks[i]);}
		final ByteBuilder bb=new ByteBuilder("{\n");
		field(bb, 1, "schema", SCHEMA, true);
		field(bb, 1, "policy", SIZE_POLICY, true);
		field(bb, 1, "kind", "subnet", true);
		field(bb, 1, "member", "size", true);
		field(bb, 1, "member_index", inputs.ordinarySize(), true);
		field(bb, 1, "input_width", 214, true);
		field(bb, 1, "output_width", 10, true);
		field(bb, 1, "target_width", 5, true);
		field(bb, 1, "size_markers_sha80", markersPin, true);
		field(bb, 1, "requiredness_sha80", inputs.contract.requirednessPin, true);
		v19(bb, inputs);
		bb.append(",\n");
		indent(bb, 1).append(q("inputs")).append(": [\n");
		int index=0;
		// TODO: Before warm V193 size training, bind refreshed requiredness semantics
		// as in inputs(); name-only size extras can otherwise inherit stale statistics.
		// The current fresh pack deliberately admits only rrna, not size.
		for(final String name:MagQCV14Features.COLUMNS.split("\\t", -1)){
			input(bb, index++, "v14_observation_extra", "name", name, null, 0);
		}
		for(int i=0; i<ranks.length; i++){
			rowPrefix(bb, index++).append(q("family_rank")).append(':').append(ranks[i])
				.append(',').append(q("semantic")).append(":{").append(q("kind")).append(':').append(q("size_marker_presence"))
				.append(',').append(q("family_id")).append(':').append(ids[i]).append("}}");
		}
		// The fraction changes meaning when its marker set changes; it cannot inherit by name alone.
		//
		// Binds the fraction to the sorted permanent marker IDs.
		final int[] sorted=ids.clone();
		java.util.Arrays.sort(sorted);
		rowPrefix(bb, index++).append(q("semantic")).append(":{").append(q("kind")).append(':').append(q("size_marker_fraction"))
			.append(',').append(q("family_ids")).append(":[");
		for(int i=0; i<sorted.length; i++){
			if(i>0){bb.append(',');}
			bb.append(sorted[i]);
		}
		bb.append("]}}");
		for(final String name:new String[]{"scaled_log2_bp", "gc_fraction", "coding_fraction", "scaled_log2_cds",
			"log2_richness", "scaled_mean_gene_length", "scaled_gene_length_sd", "hh", "caga"}){
			input(bb, index++, "context_scalar", "name", name, null, 0);
		}
		for(final String name:new String[]{"bacteria", "archaea", "fungi", "plant", "animal", "protist", "virus", "other"}){
			input(bb, index++, "domain_one_hot", "domain", name, null, 0);
		}
		for(final String phylum:inputs.frozenInputs().phyla()){input(bb, index++, "phylum_one_hot", "phylum", phylum, null, 0);}
		for(final String name:new String[]{"r16", "r23", "r5", "rother", "trna"}){
			input(bb, index++, "ncrna_presence", "name", name, null, 0);
			// initializeTrainingV19 selects ENC_RAW; appendCountTwo uses min(count,32)/32.
			// Ordinary subnet RNA inputs are unscaled counts, so their semantic identity cannot be reused.
			//
			// The size formatter uses separate presence and count columns.
			rowPrefix(bb, index++).append(q("semantic")).append(":{").append(q("kind")).append(':').append(q("ncrna_clipped_scaled_count"))
				.append(',').append(q("name")).append(':').append(q(name))
				.append(',').append(q("cap")).append(":32,").append(q("divisor")).append(":32}}");
		}
		input(bb, index++, "v17_ratio", "name", MagQCV17Features.COLUMN, null, 0);
		if(index!=214){throw new IllegalStateException("Size descriptor differs from the authenticated214-column formatter: "+index);}
		bb.append("\n  ],\n  ").append(q("outputs")).append(": [\n");
		final String[] names=MagQCSizeFeatures.OUTPUT_NAMES.split(",", -1);
		assert(names.length==10) : "Size training exposes five value heads followed by their five error heads";
		for(int i=0; i<names.length; i++){
			rowPrefix(bb, i).append(q("semantic")).append(":{").append(q("kind")).append(':').append(q("size_output"))
				.append(',').append(q("name")).append(':').append(q(names[i])).append("}}");
		}
		return bb.append("\n  ]\n}\n");
	}

	/**
	 * Validates exact size-column identity before packing or fitting statistics.
	 *
	 * Compares the pinned size descriptor with regenerated bytes.
	 */
	public static void validateSize(final Path path, final String pin, final MagQCNetBundle.V19Inputs inputs,
			final String markersPath, final String markersPin) throws IOException{
		final byte[] observed=readSmall(path);
		if(!DigestSuffix.bytes(observed).equals(DigestSuffix.requireSuffix(pin, "size descriptor")) ||
			!java.util.Arrays.equals(observed, sizeDescriptor(inputs, markersPath, markersPin).toBytes())){
			throw new IOException("Size semantic descriptor does not match the pinned214-input/10-output layout: "+path);
		}
	}

	/**
	 * Writes the deterministic descriptor generated from the authenticated V19 inputs.
	 *
	 * Creates a new descriptor file for an ordinary subnet using authenticated V19 inputs.
	 */
	public static void write(final Path out, final MagQCNetBundle.V19Inputs inputs, final int member) throws IOException{
		if(out==null){throw new IllegalArgumentException("Semantic descriptor output path is required");}
		if(Files.exists(out)){throw new IOException("Refusing to replace existing semantic descriptor: "+out);}
		Files.write(out, descriptor(inputs, member).toBytes(), StandardOpenOption.CREATE_NEW, StandardOpenOption.WRITE);
	}

	/**
	 * Validates an externally supplied descriptor by regenerating the exact layout for this member.
	 *
	 * Checks both the indexed digest suffix and the exact regenerated descriptor for this member.
	 */
	public static void validate(final Path path, final String pin,
			final MagQCNetBundle.V19Inputs inputs, final int member) throws IOException{
		if(path==null){throw new IllegalArgumentException("Semantic descriptor path is required");}
		final String expectedPin=DigestSuffix.requireSuffix(pin, "V19 semantic descriptor");
		final byte[] observed=readSmall(path);
		if(!DigestSuffix.bytes(observed).equals(expectedPin)){
			throw new IOException("V19 semantic descriptor changed from its index pin: "+path);
		}
		final byte[] expected=descriptor(inputs, member).toBytes();
		if(!java.util.Arrays.equals(observed, expected)){
			throw new IOException("V19 semantic descriptor does not match formatPreparedSubnetInputBin order for "
				+inputs.id(member));
		}
	}

	/** Finds the exact ordinary member name in bundle order. */
	public static int memberIndex(final MagQCNetBundle.V19Inputs inputs, final String memberName){
		if(inputs==null || memberName==null || memberName.isEmpty()){
			throw new IllegalArgumentException("A V19 member name is required");
		}
		for(int i=0; i<inputs.ordinarySize(); i++){if(inputs.id(i).equals(memberName)){return i;}}
		throw new IllegalArgumentException("Unknown V19 ordinary member: "+memberName);
	}

	/**
	 * Returns the exact canonical JSON bytes for one V19 ordinary member.
	 *
	 * Uses the formatter's column order.
	 */
	public static ByteBuilder descriptor(final MagQCNetBundle.V19Inputs inputs, final int member){
		if(inputs==null){throw new IllegalArgumentException("V19 semantic descriptor requires authenticated inputs");}
		final int[] ranks=inputs.familyRanks(member);
		final String type=inputs.type(member);
		final int observations=observationWidth(type, ranks);
		final int expectedWidth=observations+inputs.frozenInputs().phyla().size()+MagQCVectorMaker.SHARED_CONTEXT_WIDTH
			+MagQCV14Features.WIDTH+1;
		if(inputs.inputWidth(member)!=expectedWidth){throw new IllegalArgumentException("V19 descriptor width differs for "
			+inputs.id(member)+": descriptor="+expectedWidth+" v19="+inputs.inputWidth(member));}
		final ByteBuilder bb=new ByteBuilder();
		bb.append("{\n");
		field(bb, 1, "schema", SCHEMA, true);
		field(bb, 1, "policy", POLICY, true);
		field(bb, 1, "kind", "subnet", true);
		field(bb, 1, "member", inputs.id(member), true);
		field(bb, 1, "member_index", member, true);
		field(bb, 1, "population_type", inputs.populationType(member), true);
		field(bb, 1, "population_name", inputs.populationName(member), true);
		field(bb, 1, "input_width", inputs.inputWidth(member), true);
		field(bb, 1, "output_width", 6, true);
		v19(bb, inputs);
		bb.append(",\n");
		inputs(bb, inputs, member, type, ranks);
		bb.append(",\n");
		outputs(bb);
		bb.append("\n}\n");
		return bb;
	}

	private static void v19(final ByteBuilder bb, final MagQCNetBundle.V19Inputs inputs){
		indent(bb, 1).append(q("v19")).append(": {\n");
		field(bb, 2, "ordinary_release_manifest_sha80", inputs.metadata("ordinary_release_manifest_sha80"), true);
		field(bb, 2, "membership_layout_sha80", inputs.metadata("membership_layout_sha80"), true);
		field(bb, 2, "family_input_layout_sha80", inputs.metadata("family_input_layout_sha80"), true);
		field(bb, 2, "context_contract_sha80", inputs.metadata("context_contract_sha80"), true);
		field(bb, 2, "projection_receipt_sha80", inputs.projectionPin(), true);
		field(bb, 2, "frozen_family_columns", inputs.familyCount(), true);
		field(bb, 2, "frozen_phylum_columns", inputs.frozenInputs().phyla().size(), true);
		field(bb, 2, "shared_context_width", MagQCVectorMaker.SHARED_CONTEXT_WIDTH, true);
		field(bb, 2, "v14_extra_width", MagQCV14Features.WIDTH, true);
		field(bb, 2, "v17_ratio_column", MagQCV17Features.COLUMN, true);
		field(bb, 2, "v17_ratio_definition", MagQCV17Features.DEFINITION, false);
		indent(bb, 1).append('}');
	}

	private static void inputs(final ByteBuilder bb, final MagQCNetBundle.V19Inputs inputs,
			final int member, final String type, final int[] ranks){
		indent(bb, 1).append(q("inputs")).append(": [\n");
		int index=0;
		if("famset".equals(type)){
			for(final int rank:ranks){
				familyInput(bb, index++, rank, inputs.familyId(rank));
			}
		}else if("rrna".equals(type) || "rna_v193".equals(type)){
			for(int i=0; i<MagQCObservationLayout.specialCount(type); i++){
				final String name=MagQCObservationLayout.nonproteinKey(MagQCObservationLayout.rnaV193Index(i));
				input(bb, index++, "ncrna_count", "name", name, null, 0);
			}
		}else if("ncrna".equals(type)){
			final String[] names={"r16", "r23", "r5", "rother", "trna"};
			for(final String name:names){input(bb, index++, "ncrna_count", "name", name, null, 0);}
		}else if("trna_anticodon".equals(type)){
			for(int i=0; i<64; i++){input(bb, index++, "structural_anticodon_count", "anticodon_rank", i, null, 0);}
			input(bb, index++, "trna_unknown_anticodon_count", "name", "unknown", null, 0);
		}else{throw new IllegalArgumentException("Unsupported V19 ordinary observation type: "+type);}
		for(final String phylum:inputs.frozenInputs().phyla()){
			input(bb, index++, "phylum_one_hot", "phylum", phylum, null, 0);
		}
		final String[] context={"scaled_log2_bp", "gc_fraction", "coding_fraction", "scaled_log2_cds",
			"log2_richness", "scaled_mean_gene_length", "scaled_gene_length_sd", "hh", "caga"};
		for(final String name:context){
			if(inputs.v193Layout() && "log2_richness".equals(name)){
				definedInput(bb, index++, "context_scalar", name, null);
			}else{
				input(bb, index++, "context_scalar", "name", name, null, 0);
			}
		}
		final String[] domain={"bacteria", "archaea", "fungi", "plant", "animal", "protist", "virus", "other"};
		for(final String name:domain){input(bb, index++, "domain_one_hot", "domain", name, null, 0);}
		final String[] v14=MagQCV14Features.COLUMNS.split("\\t", -1);
		for(final String name:v14){
			if(inputs.v193Layout() && (name.startsWith("requiredness_") || "multicopy_ratio".equals(name))){
				definedInput(bb, index++, "v14_observation_extra", name, inputs.contract.requirednessPin);
			}else if(inputs.v193Layout() && ("called_to_tracked".equals(name) || "called_to_phylum_markers".equals(name))){
				definedInput(bb, index++, "v14_observation_extra", name, null);
			}else{input(bb, index++, "v14_observation_extra", "name", name, null, 0);}
		}
		if(inputs.v193Layout()){
			definedInput(bb, index++, "v17_ratio", MagQCV17Features.COLUMN, null);
		}else{
			input(bb, index++, "v17_ratio", "name", MagQCV17Features.COLUMN, null, 0);
		}
		bb.append('\n');
		indent(bb, 1).append(']');
		if(index!=inputs.inputWidth(member)){throw new IllegalStateException("Semantic descriptor emitted "
			+index+" inputs for "+inputs.id(member)+" but V19 declares "+inputs.inputWidth(member));}
	}

	private static void outputs(final ByteBuilder bb){
		final String[] names=MagQCNetBundle.ordinarySixOutputNames();
		indent(bb, 1).append(q("outputs")).append(": [\n");
		for(int i=0; i<names.length; i++){
			rowPrefix(bb, i).append(q("semantic")).append(":{").append(q("kind")).append(':').append(q("ordinary_output"))
				.append(',').append(q("name")).append(':').append(q(names[i])).append("}}");
		}
		bb.append('\n');
		indent(bb, 1).append(']');
	}

	private static void familyInput(final ByteBuilder bb, final int index, final int rank, final int familyId){
		rowPrefix(bb, index).append(q("family_rank")).append(':').append(rank)
			.append(',').append(q("semantic")).append(":{")
			.append(q("kind")).append(':').append(q("family_count"))
			.append(',').append(q("family_id")).append(':').append(familyId).append("}}");
	}

	/**
	 * The retained family projection is unchanged; five population-derived values
	 * instead bind the current requiredness bytes so a new table cannot silently
	 * inherit the parent's effective statistics merely by keeping a column name.
	 *
	 * Records a definition tag for a schema 7 column.
	 */
	private static void definedInput(final ByteBuilder bb, final int index, final String kind, final String name,
			final String requiredness){
		rowPrefix(bb, index).append(q("semantic")).append(":{").append(q("kind")).append(':').append(q(kind))
			.append(',').append(q("name")).append(':').append(q(name)).append(',').append(q("definition")).append(':')
			.append(q(requiredness==null ? "magqc_v19_raw_retained_training_v1" : "magqc_requiredness_population_v1"));
		if(requiredness!=null){
			DigestSuffix.requireSuffix(requiredness, "requiredness semantic identity");
			bb.append(',').append(q("requiredness_sha80")).append(':').append(q(requiredness));
		}
		bb.append("}}");
	}

	private static void input(final ByteBuilder bb, final int index, final String kind,
			final String key, final String value, final String key2, final int value2){
		rowPrefix(bb, index).append(q("semantic")).append(":{").append(q("kind")).append(':').append(q(kind))
			.append(',').append(q(key)).append(':').append(q(value));
		if(key2!=null){bb.append(',').append(q(key2)).append(':').append(value2);}
		bb.append("}}");
	}

	private static void input(final ByteBuilder bb, final int index, final String kind,
			final String key, final int value, final String key2, final int value2){
		rowPrefix(bb, index).append(q("semantic")).append(":{").append(q("kind")).append(':').append(q(kind))
			.append(',').append(q(key)).append(':').append(value);
		if(key2!=null){bb.append(',').append(q(key2)).append(':').append(value2);}
		bb.append("}}");
	}

	private static ByteBuilder rowPrefix(final ByteBuilder bb, final int index){
		if(index>0){bb.append(",\n");}
		return indent(bb, 2).append("{").append(q("index")).append(':').append(index).append(',');
	}

	private static int observationWidth(final String type, final int[] ranks){
		if("famset".equals(type)){return ranks==null ? -1 : ranks.length;}
		if("rrna".equals(type) || "rna_v193".equals(type)){return MagQCObservationLayout.specialCount(type);}
		if("ncrna".equals(type)){return 5;}
		if("trna_anticodon".equals(type)){return 65;}
		throw new IllegalArgumentException("Unsupported V19 ordinary observation type: "+type);
	}

	private static void field(final ByteBuilder bb, final int depth, final String key, final String value, final boolean comma){
		indent(bb, depth).append(q(key)).append(": ").append(q(value)).append(comma ? ",\n" : "\n");
	}
	private static void field(final ByteBuilder bb, final int depth, final String key, final int value, final boolean comma){
		indent(bb, depth).append(q(key)).append(": ").append(value).append(comma ? ",\n" : "\n");
	}
	private static ByteBuilder indent(final ByteBuilder bb, final int depth){for(int i=0; i<depth; i++){bb.append("  ");} return bb;}
	/** Quotes a JSON string with the same escaping used in the descriptor. */
	public static String quoteJson(final String value){return q(value);}
	private static String q(final String value){
		final StringBuilder sb=new StringBuilder(value.length()+2); sb.append('"');
		for(int i=0; i<value.length(); i++){
			final char c=value.charAt(i);
			if(c=='"' || c=='\\'){
				sb.append('\\').append(c);
			}else if(c=='\n'){
				sb.append("\\n");
			}else if(c=='\r'){
				sb.append("\\r");
			}else if(c=='\t'){
				sb.append("\\t");
			}else if(c<0x20 || c>0x7e){
				unicode(sb, c);
			}else{
				sb.append(c);
			}
		}
		return sb.append('"').toString();
	}

	private static void unicode(final StringBuilder sb, final char c){
		sb.append("\\u");
		for(int shift=12; shift>=0; shift-=4){sb.append(HEX[(c>>shift)&15]);}
	}

	private static final char[] HEX="0123456789abcdef".toCharArray();

	public static void main(final String[] args) throws Exception{
		final PreParser pp=new PreParser(args, MagQCV19SemanticDescriptor.class, false);
		try{
			final LinkedHashMap<String, String> map=new LinkedHashMap<String, String>();
			for(final String arg:pp.args){
				final int equals=arg.indexOf('=');
				if(equals<=0){throw new IllegalArgumentException("Arguments must be key=value: "+arg);}
				final String key=arg.substring(0, equals).toLowerCase(Locale.ROOT);
				if(map.put(key, arg.substring(equals+1))!=null){
					throw new IllegalArgumentException("Duplicate argument: "+key);
				}
			}
			final Path out=Paths.get(required(map, "out"));
			final String memberName=required(map, "member");
			final boolean v193=map.containsKey("v193inputs") && parse.Parse.parseBoolean(map.get("v193inputs"));
			final MagQCNetBundle.V19Inputs inputs=v193 ? MagQCNetBundle.openV193Inputs(map) : MagQCNetBundle.openV19Inputs(map);
			if("size".equals(memberName)){
				final ByteBuilder descriptor=sizeDescriptor(inputs, required(map, "sizemarkers"), required(map, "sizemarkerssha80"));
				Files.write(out, descriptor.toBytes(), StandardOpenOption.CREATE_NEW, StandardOpenOption.WRITE);
				System.out.println("MAGQC_V19_SEMANTIC_DESCRIPTOR_PASS member=size inputs=214");
				return;
			}
			final int member=memberIndex(inputs, memberName);
			write(out, inputs, member);
			System.out.println("MAGQC_V19_SEMANTIC_DESCRIPTOR_PASS member="+inputs.id(member)+" inputs="+inputs.inputWidth(member));
		}finally{Shared.closeStream(pp.outstream);}
	}

	private static String required(final Map<String, String> map, final String key){
		final String value=map.get(key);
		if(value==null || value.isEmpty()){throw new IllegalArgumentException("Missing required argument "+key+"=<value>");}
		return value;
	}

	/** Enforces the descriptor byte limit before opening the file and while reading it. */
	private static byte[] readSmall(final Path path) throws IOException{
		final long size=Files.size(path);
		if(size>MAX_DESCRIPTOR_BYTES){
			throw new IOException("V19 semantic descriptor is too large: "+path+" bytes="+size);
		}
		final ByteArrayOutputStream out=new ByteArrayOutputStream((int)Math.max(32, size));
		try(InputStream in=Files.newInputStream(path)){
			final byte[] buffer=new byte[8192];
			long total=0;
			for(int len=in.read(buffer); len>=0; len=in.read(buffer)){
				total+=len;
				if(total>MAX_DESCRIPTOR_BYTES){
					throw new IOException("V19 semantic descriptor grew beyond "+MAX_DESCRIPTOR_BYTES+" bytes: "+path);
				}
				out.write(buffer, 0, len);
			}
		}
		return out.toByteArray();
	}
}
