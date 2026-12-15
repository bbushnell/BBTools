package prok;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.Files;
import java.nio.file.attribute.FileTime;
import java.util.Arrays;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Locale;

import dna.Data;
import fileIO.ByteFile;
import map.LongHashMap;
import parse.LineParser1;
import shared.Tools;
import structures.IntList;
import structures.LongList;

/**
 * Immutable B-trained moments, family priors and construction-correction context.
 * Network-training membership and construction membership are separate inputs.
 * This class never reads query annotations or derives truth from a candidate.
 *
 * Normalization moments and family priors are bound to the loaded HEADS and
 * LONG-TAILS rosters. The benchmark adapter uses saved physical-stop contributions
 * to correct the priors. The deployment adapter uses global priors directly.
 * Each candidate at a stop uses the same {@link StopContext}.
 *
 * @author Fischl
 */
public final class R4BStartResources {

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Bind one coherent family namespace and the original B stage-one moments. */
	public R4BStartResources(final Moments scalar_, final Moments slots_, final Moments extension_,
			final String[] heads_, final String[] tails_, final Counts[] totals_, final Top2[] expected_){
		this(scalar_, slots_, extension_, heads_, tails_, totals_, expected_, null, 0);
	}

	private R4BStartResources(final Moments scalar_, final Moments slots_, final Moments extension_,
			final String[] heads_, final String[] tails_, final Counts[] totals_, final Top2[] expected_,
			final int[] priorLiveOrdinals_, final int priorTotalsVersion_){
		require(scalar_!=null && scalar_.width()==76 && slots_!=null && slots_.width()==44 &&
			extension_!=null && extension_.width()==39, "B packing requires base76/base44/extension39 moments");
		require(heads_!=null && tails_!=null && totals_!=null && expected_!=null &&
			heads_.length>0 && heads_.length==totals_.length && tails_.length==expected_.length,
			"B resources require coherent HEADS/LONG-TAILS rosters and sufficient statistics");
		scalar=scalar_; slots=slots_; extension=extension_;
		heads=heads_.clone(); tails=tails_.clone(); totals=totals_.clone(); expected=expected_.clone();
		priorLiveOrdinals=priorLiveOrdinals_==null ? null : priorLiveOrdinals_.clone();
		priorTotalsVersion=priorTotalsVersion_;
		validateRoster(heads); validateRoster(tails);
		for(Counts counts:totals){require(counts!=null, "Missing B family totals; bind known zero explicitly");}
		for(Top2 top:expected){
			require(top!=null && top.best<heads.length && top.runner<heads.length,
				"Construction aggregate is incomplete or uses another HEADS roster");
		}
	}

	/**
	 * Loads the three moment tables, family totals, and expected-family map.
	 * The supplied ID arrays must be the rosters of the loaded packages.
	 * The physical-stop correction tables are loaded separately.
	 * Physical input membership and own-CDS targets are separately bound, never inferred here.
	 */
	public static R4BStartResources read(final Path base76, final Path base44, final Path new39,
			final Path familyTotals, final Path expectedMap, final String[] headIds, final String[] tailIds,
			final int expectedPriorFamilies) throws IOException{
		require(headIds!=null && tailIds!=null && headIds.length>0 && tailIds.length>0,
			"Global B resources require explicit live HEADS and LONG-TAILS rosters");
		validateRoster(headIds); validateRoster(tailIds);
		final PriorTable priors=readPriors(familyTotals, headIds, expectedPriorFamilies);
		return new R4BStartResources(Moments.read(base76, BASE_MARKER, BASE_NAMES),
			Moments.read(base44, BASE_MARKER, Arrays.copyOf(BASE_NAMES, 44)),
			Moments.read(new39, EXTENSION_MARKER, EXTENSION_NAMES), headIds, tailIds,
			priors.totals, readExpected(expectedMap, headIds, tailIds), priors.liveOrdinals, priors.version);
	}

	/**
	 * Bind one explicit package that stores global B moments plus A/B physical-stop priors.
	 * Loads a benchmark manifest with both A and B physical-stop contributions.
	 */
	public static PriorLookup readPackage(final String name, final String[] headIds,
			final String[] tailIds) throws IOException{
		final ResourcePackage pack=ResourcePackage.read(name);
		final R4BStartResources resources=readGlobals(pack, headIds, tailIds);
		final ConstructionLookup construction=resources.readAConstruction(
			pack.path("ainvocationmap", "a_invocation_map"),
			pack.path("atargets", "a_targets"),
			pack.path("acontributions", "a_contributions"),
			pack.integer("expectedainputs", "expected_a_inputs"),
			pack.number("expectedatargets", "expected_a_targets"),
			pack.number("expectedacontributions", "expected_a_contributions"));
		final PriorLookup lookup=resources.readBPriors(construction,
			pack.path("identities", "b_identities", "physical_identities"),
			pack.path("bmanifest", "b_manifest"),
			pack.path("bgroups", "b_groups"),
			pack.path("bcontributions", "b_contributions"),
			pack.integer("expectedbinputs", "expected_b_inputs"),
			pack.number("expectedbgroups", "expected_b_groups"),
			pack.number("expectedbcontributions", "expected_b_contributions"));
		pack.requireEmpty();
		return lookup;
	}

	/**
	 * Load general-input priors without A FASTAs, annotations or physical-stop contribution tables.
	 * The manifest contains only the five global tables and expectedpriorfamilies.
	 * Known training inputs may receive optimistic global priors through this explicit policy.
	 * Every input receives the global estimates, including inputs that contributed to them.
	 */
	public static PriorLookup readDeploymentPackage(final String name, final String[] headIds,
			final String[] tailIds) throws IOException{
		final ResourcePackage pack=ResourcePackage.read(name);
		final R4BStartResources resources=readGlobals(pack, headIds, tailIds);
		pack.requireEmpty();
		return new PriorLookup(null, resources, PriorPolicy.DEPLOY_GLOBAL_NO_SUBTRACTION);
	}

	/** Loads the global tables for both prior policies with exact moment/schema/roster
	 * validation, retaining the unmodified global statistics.
	 */
	private static R4BStartResources readGlobals(final ResourcePackage pack, final String[] headIds,
			final String[] tailIds) throws IOException{
		return read(pack.path("base76", "scalar76", "base76moments"),
			pack.path("base44", "slot44", "base44moments"),
			pack.path("new39", "extension39", "new39moments"),
			pack.path("familytotals", "family_totals"),
			pack.path("expectedmap", "expected_map", "tailexpectedhead"),
			headIds, tailIds, pack.integer("expectedpriorfamilies", "expected_prior_families"));
	}

	/** Protect every explicit R4 B package input before ordinary caller outputs open. */
	public static void protectOutputs(final String name, final String[] outputs) throws IOException{
		protectOutputs(name, outputs, PriorPolicy.BENCHMARK_EXACT);
	}

	/** Protect the global-only deployment inputs without requiring benchmark physical files. */
	public static void protectDeploymentOutputs(final String name, final String[] outputs) throws IOException{
		protectOutputs(name, outputs, PriorPolicy.DEPLOY_GLOBAL_NO_SUBTRACTION);
	}

	/** Validate the selected manifest shape before checking output collisions. */
	private static void protectOutputs(final String name, final String[] outputs, final PriorPolicy policy) throws IOException{
		if(name==null){return;}
		final ResourcePackage pack=ResourcePackage.read(name);
		pack.validateAll(policy);
		final ArrayList<String> files=pack.files();
		if(!Tools.testInputFiles(false, true, files.toArray(new String[files.size()]))){
			throw new IllegalArgumentException("Cannot read R4 B start resource package: "+name);
		}
		if(outputs!=null){for(String output:outputs){if(output!=null){files.add(output);}}}
		Tools.testForDuplicateFiles(true, files.toArray(new String[files.size()]));
		if(!Tools.testOutputFiles(false, false, false, outputs)){
			throw new IllegalArgumentException("Cannot protect outputs from R4 B start resources");
		}
	}

	/**
	 * Translate the materializer's dense family index; it is not a live family ordinal.
	 * Maps a row index in the family totals table to a live HEADS family ordinal.
	 */
	public int priorLiveOrdinal(final int familyIndex){
		require(priorLiveOrdinals!=null && familyIndex>=0 && familyIndex<priorLiveOrdinals.length,
			"Prior contribution requires a family index from the bound B family_totals table");
		return priorLiveOrdinals[familyIndex];
	}

	/** Unseen live families have zero observations in the complete frozen B totals table. */
	private static PriorTable readPriors(final Path path, final String[] heads, final int expectedRows){
		require(path!=null && expectedRows>=0 && expectedRows<=heads.length,
			"Explicit B family totals path and accepted row census required");
		final String[] sorted=heads.clone(); Arrays.sort(sorted);
		final int[] ordinalBySorted=new int[heads.length], live=new int[heads.length];
		for(int i=0; i<heads.length; i++){ordinalBySorted[Arrays.binarySearch(sorted, heads[i])]=i;}
		final Counts[] totals=new Counts[heads.length]; Arrays.fill(totals, Counts.ZERO);
		final boolean[] seen=new boolean[heads.length];
		final ByteFile input=ByteFile.makeByteFile1(path.toString(), false);
		final LineParser1 parser=new LineParser1('\t'); int rows=0;
		int a48Version=0;
		try{
			byte[] line=input.nextLine();
			a48Version=R4BGlobalTablesA48.familyTotalsVersion(line);
			final boolean a48=a48Version>0;
			if(a48Version>0){line=input.nextLine();}
			require(equal(line, TOTAL_HEADER), "Wrong B family totals columns");
			for(byte[] row=input.nextLine(); row!=null; row=input.nextLine()){
				parser.set(row);
				require(parser.terms()==8 && R4BGlobalTablesA48.parseInt(parser, 0, a48)==rows && rows<heads.length,
					"B family indices must be dense, unique and within the loaded HEADS roster");
				final int sortedIndex=Arrays.binarySearch(sorted, parser.parseString(1));
				require(sortedIndex>=0, "B totals name a HEADS family absent from the loaded package");
				final int ordinal=ordinalBySorted[sortedIndex];
				require(!seen[ordinal], "Repeated HEADS family in B totals"); seen[ordinal]=true;
				live[rows++]=ordinal;
				totals[ordinal]=new Counts(parseFamilyTotalCounter(parser, 2, a48Version),
					parseFamilyTotalCounter(parser, 3, a48Version),
					parseFamilyTotalCounter(parser, 4, a48Version),
					parseFamilyTotalCounter(parser, 5, a48Version),
					parseFamilyTotalCounter(parser, 6, a48Version),
					R4BGlobalTablesA48.parseSignedDeltaSum(parser, 7, a48Version));
			}
		}finally{require(!input.close(), "B family totals reader failed");}
		require(rows==expectedRows, "B family totals are incomplete or differ from the accepted resource census");
		return new PriorTable(totals, Arrays.copyOf(live, rows), a48Version);
	}

	private static long parseFamilyTotalCounter(final LineParser1 parser, final int term, final int a48Version){
		return a48Version==3 ? R4BGlobalTablesA48.parseUnsigned24(parser, term) :
			R4BGlobalTablesA48.parseLong(parser, term, a48Version>0);
	}

	/** Read the existing ten-column expected-family sidecar with exact long support counts. */
	private static Top2[] readExpected(final Path path, final String[] heads, final String[] tails){
		require(path!=null, "Explicit expected HEADS sidecar path required");
		final Top2[] expected=new Top2[tails.length];
		final ByteFile input=ByteFile.makeByteFile1(path.toString(), false);
		final LineParser1 parser=new LineParser1('\t'); int rows=0;
		try{
			byte[] line=input.nextLine();
			final boolean a48=R4BGlobalTablesA48.isExpectedMarker(line);
			if(a48){line=input.nextLine();}
			while(line!=null && line.length>0 && line[0]=='#'){
				require(!R4BGlobalTablesA48.isExpectedMarker(line), "Expected HEADS A48 marker must be first");
				line=input.nextLine();
			}
			require(equal(line, EXPECTED_HEADER), "Wrong expected HEADS sidecar columns");
			for(line=input.nextLine(); line!=null; line=input.nextLine()){
				if(line.length==0){continue;}
				if(line[0]=='#'){
					require(!R4BGlobalTablesA48.isExpectedMarker(line),
						"Expected HEADS A48 marker must be first");
					continue;
				}
				parser.set(line); require(parser.terms()==10, "Expected HEADS sidecar requires ten columns");
				final int tail=R4BGlobalTablesA48.parseInt(parser, 0, a48);
				final int best=a48 ? R4BGlobalTablesA48.parseOrdinalPlusOne(parser, 2) : parser.parseInt(2);
				final int runner=a48 ? R4BGlobalTablesA48.parseOrdinalPlusOne(parser, 5) : parser.parseInt(5);
				final long support=R4BGlobalTablesA48.parseLong(parser, 4, a48);
				final long runnerSupport=R4BGlobalTablesA48.parseLong(parser, 7, a48);
				require(tail>=0 && tail<tails.length && expected[tail]==null && parser.termEquals(tails[tail], 1),
					"Expected sidecar has a repeated or foreign LONG-TAILS identity");
				final Top2 top=new Top2(best, support, runner, runnerSupport);
				checkFamily(parser, 3, best, heads); checkFamily(parser, 6, runner, heads);
				require(R4BGlobalTablesA48.parseLong(parser, 8, a48)==support-runnerSupport &&
					parser.termEquals(support>0 && support==runnerSupport ? "true" : "false", 9),
					"Expected-family support gap or ambiguity differs from actual counts");
				expected[tail]=top; rows++;
			}
		}finally{require(!input.close(), "Expected HEADS sidecar reader failed");}
		require(rows==tails.length, "Expected HEADS sidecar must cover the complete live LONG-TAILS roster");
		return expected;
	}

	private static void checkFamily(final LineParser1 parser, final int field, final int ordinal, final String[] names){
		require(ordinal==-1 ? parser.termEquals(".", field) : ordinal>=0 && ordinal<names.length &&
			parser.termEquals(names[ordinal], field), "Expected sidecar HEADS ID and ordinal disagree");
	}

	private static final class PriorTable {
		PriorTable(final Counts[] totals_, final int[] liveOrdinals_, final int version_){
			totals=totals_; liveOrdinals=liveOrdinals_; version=version_;
		}
		final Counts[] totals;
		final int[] liveOrdinals;
		final int version;
	}

	private static final class ResourcePackage {
		private ResourcePackage(final Path manifest_){manifest=manifest_;}

		static ResourcePackage read(final String name) throws IOException{
			require(name!=null, "R4 B start resources require an explicit package manifest");
			final String resolved=Data.findPath(name, false);
			require(resolved!=null, "Missing R4 B start resource package: "+name);
			Path path=Paths.get(resolved);
			if(Files.isDirectory(path)){path=path.resolve("r4b.config");}
			require(Files.isRegularFile(path), "Missing R4 B start resource manifest: "+path);
			final ResourcePackage pack=new ResourcePackage(path.toAbsolutePath().normalize());
			final ByteFile input=ByteFile.makeByteFile1(pack.manifest.toString(), false);
			try{
				for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
					final String text=new String(line, StandardCharsets.UTF_8).trim();
					if(text.isEmpty() || text.startsWith("#")){continue;}
					final int equals=text.indexOf('=');
					require(equals>0 && equals<text.length()-1, "R4 B manifest requires key=value: "+text);
					final String key=text.substring(0, equals).trim().toLowerCase(Locale.ROOT).replace("_", "");
					final String value=text.substring(equals+1).trim();
					require(!key.isEmpty() && !value.isEmpty() && pack.options.put(key, value)==null,
						"Empty or duplicate R4 B manifest option: "+key);
				}
			}finally{require(!input.close(), "R4 B manifest reader failed");}
			return pack;
		}

		void validateAll(final PriorPolicy policy) throws IOException{
			path("base76", "scalar76", "base76moments");
			path("base44", "slot44", "base44moments");
			path("new39", "extension39", "new39moments");
			path("familytotals", "family_totals");
			path("expectedmap", "expected_map", "tailexpectedhead");
			integer("expectedpriorfamilies", "expected_prior_families");
			if(policy==PriorPolicy.DEPLOY_GLOBAL_NO_SUBTRACTION){requireEmpty(); return;}
			path("ainvocationmap", "a_invocation_map");
			path("atargets", "a_targets");
			path("acontributions", "a_contributions");
			path("identities", "b_identities", "physical_identities");
			path("bmanifest", "b_manifest");
			path("bgroups", "b_groups");
			path("bcontributions", "b_contributions");
			integer("expectedainputs", "expected_a_inputs");
			number("expectedatargets", "expected_a_targets");
			number("expectedacontributions", "expected_a_contributions");
			integer("expectedbinputs", "expected_b_inputs");
			number("expectedbgroups", "expected_b_groups");
			number("expectedbcontributions", "expected_b_contributions");
			requireEmpty();
		}

		Path path(final String... keys) throws IOException{
			final String value=take(keys);
			final Path path=Paths.get(value);
			final Path resolved=(path.isAbsolute() ? path : manifest.getParent().resolve(path))
				.toAbsolutePath().normalize();
			require(Files.isRegularFile(resolved), "Missing R4 B package payload: "+resolved);
			files.add(resolved); return resolved;
		}

		int integer(final String... keys){
			final long value=number(keys);
			require(value<=Integer.MAX_VALUE, "R4 B package count exceeds integer range");
			return (int)value;
		}

		long number(final String... keys){
			final String key=keys[0], value=take(keys);
			final long parsed=Long.parseLong(value);
			require(parsed>=0, "R4 B package count must be nonnegative: "+key);
			return parsed;
		}

		ArrayList<String> files(){
			final ArrayList<String> list=new ArrayList<String>(files.size()+1);
			list.add(manifest.toString());
			for(Path path:files){list.add(path.toString());}
			return list;
		}

		void requireEmpty(){
			require(options.isEmpty(), "Unknown R4 B package option: "+options.keySet());
		}

		private String take(final String... keys){
			for(String key:keys){
				final String value=options.remove(key.toLowerCase(Locale.ROOT).replace("_", ""));
				if(value!=null){return value;}
			}
			throw new IllegalArgumentException("Missing R4 B package option: "+keys[0]);
		}

		private final Path manifest;
		private final ArrayList<Path> files=new ArrayList<Path>();
		private final HashMap<String,String> options=new HashMap<String,String>();
	}

	/** Load the accepted A construction package once, joining its actual invocation map.
	 * Historical truth columns are validated as metadata but never used as lookup keys.
	 * Counts come from the bound package receipt, not a prefix inferred from current calls.
	 */
	public ConstructionLookup readAConstruction(final Path invocationMap, final Path targets,
			final Path contributions, final int expectedInputs, final long expectedTargets,
			final long expectedContributions) throws IOException{
		require(invocationMap!=null && targets!=null && contributions!=null && expectedInputs>0 &&
			expectedTargets>=0 && expectedContributions>=0, "Complete A construction paths and censuses required");
		final InputCorrections[] inputs=new InputCorrections[expectedInputs];
		final HashMap<Path,InputCorrections> byPath=new HashMap<Path,InputCorrections>();
		final HashMap<String,Boolean> originalIds=new HashMap<String,Boolean>();
		final LongHashMap positions=new LongHashMap();
		final LineParser1 parser=new LineParser1('\t');
		final ByteFile map=ByteFile.makeByteFile1(invocationMap.toString(), false); int inputRows=0;
		try{
			require(equal(map.nextLine(), "#q271_capture_A_invocation_map\tversion=1") &&
				equal(map.nextLine(), A_MAP_HEADER), "Wrong accepted A invocation-map schema");
			for(byte[] line=map.nextLine(); line!=null; line=map.nextLine()){
				parser.set(line); require(parser.terms()==9, "A invocation map requires nine fields");
				final int ordinal=parser.parseInt(0), position=parser.parseInt(1);
				final String original=parser.parseString(2);
				require(ordinal>=0 && ordinal<inputs.length && inputs[ordinal]==null && position>0 &&
					!positions.contains(position) && !original.isEmpty() && originalIds.put(original, Boolean.TRUE)==null,
					"Repeated or invalid A input/manifest identity");
				positions.put(position, ordinal);
				final InputCorrections input=new InputCorrections(Paths.get(parser.parseString(7)), parser.parseString(8), ordinal, position, original);
				require(byPath.put(input.realPath, input)==null, "Two A invocations bind the same physical FASTA");
				inputs[ordinal]=input; inputRows++;
			}
		}finally{require(!map.close(), "A invocation-map read failed");}
		require(inputRows==expectedInputs, "A invocation-map census differs from the bound resource");
		final HashMap<String,PendingCorrection> pending=new HashMap<String,PendingCorrection>();
		final Correction[] knownZero=new Correction[heads.length+1];
		final ByteFile table=ByteFile.makeByteFile1(targets.toString(), false); long targetRows=0;
		try{
			require(equal(table.nextLine(), "#capture4_own_cds_targets\tversion=1") &&
				equal(table.nextLine(), A_TARGET_HEADER), "Wrong accepted A construction target schema");
			for(byte[] line=table.nextLine(); line!=null; line=table.nextLine()){
				parser.set(line); require(parser.terms()==13, "A construction targets require thirteen fields");
				final int ordinal=parser.parseInt(1), strand=parser.parseInt(5), stop=parser.parseInt(6), head=parser.parseInt(12);
				require(ordinal>=0 && ordinal<inputs.length, "A construction target names a foreign invocation");
				final InputCorrections input=inputs[ordinal];
				require(parser.parseLong(0)==targetRows && parser.termEquals(input.original, 2) &&
					parser.parseInt(3)==input.position && parser.parseInt(7)>=0 &&
					(parser.termEquals("0", 8) || parser.termEquals("1", 8)), "A target provenance differs from its bound input");
				final ContigCorrections contig=input.contig(parser, 4);
				final long key=stopKey(strand, stop); require(!contig.index.contains(key),
					"Multiple construction CDS records share one physical stop; do not select one using query truth");
				final int index=contig.add(key, parser.parseInt(7));
				checkFamily(parser, 11, head, heads);
				if(parser.termStartsWith("UNKNOWN_", 10)){
					require(head==-1 && parser.termEquals(".", 9), "Unknown construction target carries resolved membership");
					contig.values[index]=Correction.UNKNOWN;
				}else{
					require(!parser.termEquals(".", 9), "Known construction target requires its saved query identity");
					if(parser.termEquals("KNOWN_CONTRIBUTION", 10)){
						require(head>=0, "Positive construction contribution requires an assigned HEADS family");
						final String query=parser.parseString(9);
						require(pending.put(query, new PendingCorrection(contig, index, head))==null,
							"Construction query maps to more than one physical stop");
					}else{
						require(head<0 ? parser.termEquals("KNOWN_ZERO_NO_ASSIGNED_HEADS", 10) :
							parser.termEquals("KNOWN_ZERO_NO_ASSIGNED_TAILS", 10), "Unknown construction resolution state");
						if(knownZero[head+1]==null){knownZero[head+1]=new Correction(true, head, NO_INTS, NO_LONGS);}
						contig.values[index]=knownZero[head+1];
					}
				}
				targetRows++;
			}
		}finally{require(!table.close(), "A construction target reader failed");}
		require(targetRows==expectedTargets, "A construction target census differs from the bound package");
		final ByteFile deltas=ByteFile.makeByteFile1(contributions.toString(), false); long deltaRows=0;
		try{
			require(equal(deltas.nextLine(), "#capture4_own_cds_delta\tversion=1") &&
				equal(deltas.nextLine(), DELTA_HEADER), "Wrong construction contribution schema");
			for(byte[] line=deltas.nextLine(); line!=null; line=deltas.nextLine()){
				parser.set(line); require(parser.terms()==6, "Construction contributions require six fields");
				final PendingCorrection own=pending.get(parser.parseString(0));
				final int tail=parser.parseInt(2), head=parser.parseInt(4); final long count=parser.parseLong(5);
				require(own!=null && head==own.head && count>0, "Construction delta lacks its exact known target/head");
				checkFamily(parser, 1, tail, tails); require(tail>=0, "Construction delta requires a real LONG-TAILS family");
				checkFamily(parser, 3, head, heads); expected[tail].excluding(head, count);
				own.add(tail, count); deltaRows++;
			}
		}finally{require(!deltas.close(), "Construction contribution reader failed");}
		require(deltaRows==expectedContributions, "Construction delta census differs from the bound package");
		for(PendingCorrection own:pending.values()){own.finish();}
		for(InputCorrections input:inputs){input.finish();}
		return new ConstructionLookup(byPath);
	}

	/** Bind once per actual input, then share immutable per-contig primitive stop tables. */
	public static final class ConstructionLookup {
		private ConstructionLookup(final HashMap<Path,InputCorrections> inputs_){inputs=inputs_;}
		public InputCorrections bind(final Path actualInput) throws IOException{
			require(actualInput!=null, "Construction lookup requires the actual input path");
			final InputCorrections input=inputs.get(actualInput.toRealPath());
			require(input!=null, "Actual FASTA is absent from the explicitly bound A construction package");
			input.verify(); return input;
		}
		private final HashMap<Path,InputCorrections> inputs;
	}

	public static final class InputCorrections {
		private InputCorrections(final Path path, final String annotation, final int ordinal_, final int position_, final String original_) throws IOException{
			require(path.isAbsolute() && Files.isRegularFile(path), "A map requires an existing absolute physical FASTA");
			require(Paths.get(annotation).isAbsolute(), "A map annotation path is explicit provenance, never a feature input");
			annotationPath=Paths.get(annotation).normalize().toString();
			realPath=path.toRealPath(); size=Files.size(realPath); mtime=Files.getLastModifiedTime(realPath);
			ordinal=ordinal_; position=position_; original=original_;
		}
		/** Caller supplies the canonical FASTA token, never a candidate-dependent truth/start key. */
		public Correction correction(final String canonicalContig, final int strand, final int stop){
			require(sealed && canonicalContig!=null, "Construction input must be fully validated before lookup");
			canonicalToken(canonicalContig);
			final long key=stopKey(strand, stop);
			final ContigCorrections contig=contigs.get(canonicalContig);
			final int index=contig==null ? -1 : contig.index.get(key);
			return index<0 ? Correction.UNKNOWN : contig.values[index];
		}
		private int savedTruth(final String canonicalContig, final long key){
			final ContigCorrections contig=contigs.get(canonicalContig);
			final int index=contig==null ? -1 : contig.index.get(key);
			return index<0 ? -1 : contig.truths[index];
		}
		public void verify() throws IOException{
			require(Files.size(realPath)==size && Files.getLastModifiedTime(realPath).equals(mtime),
				"Bound physical FASTA changed while loading/using construction corrections");
		}
		private ContigCorrections contig(final LineParser1 parser, final int field){
			if(lastContig!=null && parser.termEquals(lastContig.name, field)){return lastContig;}
			final String name=parser.parseString(field); require(!name.isEmpty(), "Missing canonical construction contig");
			for(int i=0; i<name.length(); i++){require(!Character.isWhitespace(name.charAt(i)), "Construction contig must be a canonical token");}
			ContigCorrections value=contigs.get(name);
			if(value==null){value=new ContigCorrections(name); contigs.put(name, value);}
			lastContig=value; return value;
		}
		private void finish() throws IOException{
			for(ContigCorrections contig:contigs.values()){
				for(int i=0; i<contig.size; i++){require(contig.values[i]!=null, "Construction target lacks a completed correction");}
				contig.values=Arrays.copyOf(contig.values, contig.size);
				contig.truths=Arrays.copyOf(contig.truths, contig.size);
			}
			verify(); lastContig=null; sealed=true;
		}
		public final Path realPath;
		private final long size;
		private final FileTime mtime;
		private final int ordinal, position;
		private final String original, annotationPath;
		private final HashMap<String,ContigCorrections> contigs=new HashMap<String,ContigCorrections>();
		private ContigCorrections lastContig;
		private boolean sealed;
	}

	private static final class ContigCorrections {
		ContigCorrections(final String name_){name=name_;}
		int add(final long key, final int historicalTruth){
			assert(!index.contains(key)) : "Physical stop uniqueness is checked before construction insertion";
			if(size==values.length){
				values=Arrays.copyOf(values, Math.multiplyExact(size, 2)); truths=Arrays.copyOf(truths, values.length);
			}
			truths[size]=historicalTruth;
			index.put(key, size); return size++;
		}
		final String name;
		final LongHashMap index=new LongHashMap();
		Correction[] values=new Correction[8];
		int[] truths=new int[8];
		int size;
	}

	private static final class PendingCorrection {
		PendingCorrection(final ContigCorrections contig_, final int index_, final int head_){contig=contig_; index=index_; head=head_;}
		void add(final int tail, final long count){
			for(int i=0; i<tails.size; i++){require(tails.array[i]!=tail, "Duplicate own-query LONG-TAILS contribution");}
			tails.add(tail); counts.add(count);
		}
		void finish(){
			require(tails.size>0, "KNOWN_CONTRIBUTION target has no saved contribution");
			for(int i=1; i<tails.size; i++){
				final int tail=tails.array[i]; final long count=counts.array[i]; int j=i-1;
				while(j>=0 && tails.array[j]>tail){tails.array[j+1]=tails.array[j]; counts.array[j+1]=counts.array[j]; j--;}
				tails.array[j+1]=tail; counts.array[j+1]=count;
			}
			contig.values[index]=new Correction(true, head, tails.toArray(), counts.toArray());
		}
		final ContigCorrections contig;
		final int index, head;
		final IntList tails=new IntList(1);
		final LongList counts=new LongList(1);
	}

	private static long stopKey(final int strand, final int stop){
		require((strand==0 || strand==1) && stop>=0, "Physical stop lookup requires strand0/1 and nonnegative codon-left coordinate");
		return ((long)stop<<1)|strand;
	}

	/** Import current B-stop priors through the accepted physical-pair identity table.
	 * GFF paths participate only as recorded identity strings; no GFF content is read.
	 * All B input/group/contribution rows are checked; only A-overlapping stops are retained.
	 */
	public PriorLookup readBPriors(final ConstructionLookup a, final Path identities, final Path bManifest,
			final Path groups, final Path contributions, final int expectedBInputs, final long expectedGroups,
			final long expectedContributions) throws IOException{
		require(a!=null && identities!=null && bManifest!=null && groups!=null && contributions!=null &&
			expectedBInputs>0 && expectedGroups>=0 && expectedContributions>=0 && priorLiveOrdinals!=null,
			"B prior lookup requires complete identity/resource bindings and loaded family-index translation");
		require(priorTotalsVersion!=3,
			"Signed24 family totals are deployment-only and cannot be subtracted in benchmark-exact B priors");
		final HashMap<Path,InputPriors> byPath=new HashMap<Path,InputPriors>();
		final HashMap<String,InputPriors> aByPair=new HashMap<String,InputPriors>();
		final HashMap<String,String> pairPaths=new HashMap<String,String>(), pathPairs=new HashMap<String,String>();
		final BGenome[] genomes=new BGenome[expectedBInputs];
		final LongHashMap byNamespace=new LongHashMap();
		final LineParser1 parser=new LineParser1('\t');
		final ByteFile identity=ByteFile.makeByteFile1(identities.toString(), false); int aRows=0, bRows=0;
		try{
			require(equal(identity.nextLine(), "#q271_physical_input_identity_bindings\tversion=1") &&
				equal(identity.nextLine(), IDENTITY_HEADER), "Wrong canonical physical-pair identity schema");
			for(byte[] line=identity.nextLine(); line!=null; line=identity.nextLine()){
				parser.set(line); require(parser.terms()==15, "Physical identity binding requires fifteen columns");
				final String pair=parser.parseString(6), fasta=parser.parseString(13), gff=parser.parseString(14);
				require(!pair.isEmpty() && Paths.get(fasta).isAbsolute() && Paths.get(gff).isAbsolute(), "Missing physical-pair identity");
				final String paths=fasta+'\t'+gff, oldPaths=pairPaths.put(pair, paths), oldPair=pathPairs.put(paths, pair);
				require((oldPaths==null || oldPaths.equals(paths)) && (oldPair==null || oldPair.equals(pair)),
					"Physical pair IDs and exact FASTA/GFF path pairs must be one-to-one");
				if(parser.termEquals("A", 0)){
					final InputCorrections input=a.inputs.get(Paths.get(fasta));
					require(input!=null && parser.parseInt(1)==0 && parser.termEquals(input.annotationPath, 12),
						"Current A map does not match the accepted physical FASTA/declared-GFF binding");
					final InputPriors prior=new InputPriors(input);
					require(byPath.put(input.realPath, prior)==null && aByPair.put(pair, prior)==null,
						"A input or physical pair appears more than once in the identity table"); aRows++;
				}else{
					require(parser.termEquals("B", 0) && bRows<genomes.length, "Unexpected corpus or excess B identity rows");
					final int slice=parser.parseInt(1), input=parser.parseInt(2), position=parser.parseInt(4);
					final long namespace=genomeKey(slice, input);
					require(position>0 && !byNamespace.contains(namespace), "Repeated or invalid B input namespace");
					genomes[bRows]=new BGenome(pair, fasta, gff, parser.parseString(3), position);
					byNamespace.put(namespace, bRows++);
				}
			}
		}finally{require(!identity.close(), "Physical identity reader failed");}
		require(aRows==a.inputs.size() && bRows==expectedBInputs, "Canonical physical identity census differs from A/B bindings");
		final ByteFile manifest=ByteFile.makeByteFile1(bManifest.toString(), false); int manifestRows=0;
		final LongHashMap positions=new LongHashMap();
		try{
			require(equal(manifest.nextLine(), "#capture4_b_own_cds_manifest\tversion=1") &&
				equal(manifest.nextLine(), B_MANIFEST_HEADER), "Wrong current B input manifest schema");
			for(byte[] line=manifest.nextLine(); line!=null; line=manifest.nextLine()){
				parser.set(line); require(parser.terms()==11, "Current B manifest requires eleven columns");
				final int at=byNamespace.get(genomeKey(parser.parseInt(0), parser.parseInt(1)));
				require(at>=0, "Current B input is absent from the physical identity binding");
				final BGenome genome=genomes[at];
				require(!genome.seen && parser.termEquals(genome.original, 2) && parser.parseInt(3)==genome.position &&
					parser.termEquals(genome.fasta, 4) && parser.termEquals(genome.gff, 5) && !positions.contains(genome.position),
					"Current B manifest differs from accepted physical-pair membership or repeats an input");
				positions.put(genome.position, at); genome.seen=true; manifestRows++;
				genome.selected=aByPair.get(genome.pair);
				if(genome.selected!=null){genome.selected.genomePresent=true;}
			}
		}finally{require(!manifest.close(), "Current B manifest reader failed");}
		require(manifestRows==expectedBInputs, "Incomplete B manifest cannot prove A genome absence");
		final LongHashMap selectedGroups=new LongHashMap();
		final ArrayList<StopPrior> selected=new ArrayList<StopPrior>();
		final ByteFile groupFile=ByteFile.makeByteFile1(groups.toString(), false); long groupRows=0;
		try{
			require(equal(groupFile.nextLine(), "#q271_stop_groups\tversion=1") &&
				equal(groupFile.nextLine(), GROUP_HEADER), "Wrong current B group schema");
			for(byte[] line=groupFile.nextLine(); line!=null; line=groupFile.nextLine()){
				parser.set(line); require(parser.terms()==12 && parser.parseLong(0)==groupRows,
					"Current B groups must retain their own complete dense global namespace");
				final int genomeIndex=byNamespace.get(genomeKey(parser.parseInt(1), parser.parseInt(2)));
				require(genomeIndex>=0, "B group input is absent from its complete manifest");
				final BGenome genome=genomes[genomeIndex];
				require(parser.termEquals(genome.original, 3) && parser.parseInt(4)==genome.position &&
					parser.parseInt(8)>=0 && parser.parseInt(9)>0 && (parser.termEquals("0", 10) || parser.termEquals("1", 10)),
					"B group provenance/count differs from its bound input");
				final long key=stopKey(parser.parseInt(6), parser.parseInt(7));
				if(genome.selected!=null){
					final ContigPriors contig=genome.selected.contig(parser, 5);
					final int historicalTruth=genome.selected.source.savedTruth(contig.name, key);
					require(historicalTruth<0 || historicalTruth==parser.parseInt(8),
						"Saved A/B truth metadata conflicts at an otherwise identical physical stop");
					require(!contig.index.contains(key), "Ambiguous duplicate B membership for one physical A stop");
					final StopPrior prior=new StopPrior(); contig.index.put(key, contig.values.size()); contig.values.add(prior);
					selectedGroups.put(groupRows, selected.size()); selected.add(prior);
				}
				groupRows++;
			}
		}finally{require(!groupFile.close(), "B group reader failed");}
		require(groupRows==expectedGroups, "Incomplete B group table cannot prove stop absence");
		final ByteFile delta=ByteFile.makeByteFile1(contributions.toString(), false); long deltaRows=0, lastGroup=-1;
		final long[] lastGroupForFamily=new long[heads.length]; Arrays.fill(lastGroupForFamily, -1);
		try{
			require(equal(delta.nextLine(), "#q271_family_stop_contributions\tversion=1") &&
				equal(delta.nextLine(), PRIOR_HEADER), "Wrong B whole-stop contribution schema");
			for(byte[] line=delta.nextLine(); line!=null; line=delta.nextLine()){
				parser.set(line); require(parser.terms()==8, "B whole-stop contributions require eight columns");
				final long group=parser.parseLong(0); final int family=priorLiveOrdinal(parser.parseInt(1));
				require(group>=0 && group<groupRows && group>=lastGroup && lastGroupForFamily[family]!=group,
					"Contribution group is unbound, out of producer order or repeats a family within one stop");
				lastGroup=group; lastGroupForFamily[family]=group;
				final long n=parser.parseLong(2), c=parser.parseLong(3), d=parser.parseLong(4),
					up=parser.parseLong(5), down=parser.parseLong(6);
				final double sum=Double.parseDouble(parser.parseString(7));
				Counts.validate(n, c, d, up, down, sum);
				final Counts total=totals[family];
				Counts.validate(total.seen-n, total.correct-c, total.deltaSeen-d, total.up-up, total.down-down, total.delta-sum);
				final int at=selectedGroups.get(group);
				if(at>=0){selected.get(at).add(family, new Counts(n, c, d, up, down, sum));}
				deltaRows++;
			}
		}finally{require(!delta.close(), "B whole-stop contribution reader failed");}
		require(deltaRows==expectedContributions, "Incomplete B contribution table cannot imply zero subtraction");
		for(StopPrior prior:selected){prior.finish();}
		for(InputPriors input:byPath.values()){input.source.verify(); input.lastContig=null; input.sealed=true;}
		return new PriorLookup(byPath, this, PriorPolicy.BENCHMARK_EXACT);
	}

	public static final class PriorLookup {
		private PriorLookup(final HashMap<Path,InputPriors> inputs_, final R4BStartResources resources_,
				final PriorPolicy policy_){
			require(resources_!=null && policy_!=null &&
				(policy_==PriorPolicy.BENCHMARK_EXACT)==(inputs_!=null), "Prior lookup policy must match its physical binding");
			inputs=inputs_; resources=resources_; policy=policy_;
		}
		/** Live input is FASTA only. Benchmark membership uses the exact frozen physical binding;
		 * deployment accepts a general physical FASTA without asserting membership or absence.
		 */
		public InputPriors bind(final Path actualInput) throws IOException{
			require(actualInput!=null, "B prior lookup requires the actual input path");
			if(policy==PriorPolicy.DEPLOY_GLOBAL_NO_SUBTRACTION){
				final Path physical=actualInput.toRealPath();
				require(Files.isRegularFile(physical), "Deployment priors require an existing physical FASTA input");
				return new InputPriors(physical);
			}
			final InputPriors input=inputs.get(actualInput.toRealPath());
			require(input!=null, "Actual input lacks an explicit A/B physical membership binding");
			input.source.verify(); return input;
		}
		R4BStartResources resources(){return resources;}
		public final PriorPolicy policy;
		private final HashMap<Path,InputPriors> inputs;
		private final R4BStartResources resources;
	}

	public static final class InputPriors {
		private InputPriors(final InputCorrections source_){
			source=source_; actualInput=source_.realPath; policy=PriorPolicy.BENCHMARK_EXACT;
		}
		private InputPriors(final Path actualInput_){
			source=null; actualInput=actualInput_; policy=PriorPolicy.DEPLOY_GLOBAL_NO_SUBTRACTION; sealed=true;
		}
		/** The deployment policy deliberately makes no membership or own-CDS claim. */
		public StopContext context(final String contig, final String actualFullHeader, final int strand, final int stop){
			require(sealed, "The selected prior policy must be fully validated before context lookup");
			if(policy==PriorPolicy.DEPLOY_GLOBAL_NO_SUBTRACTION){
				return new StopContext(contig, actualFullHeader, strand, stop, PriorMembership.NOT_EVALUATED,
					NO_INTS, NO_COUNTS, Correction.UNKNOWN, policy);
			}
			final long key=stopKey(strand, stop);
			final ContigPriors table=contigs.get(contig); final int at=table==null ? -1 : table.index.get(key);
			final StopPrior prior=at<0 ? null : table.values.get(at);
			return new StopContext(contig, actualFullHeader, strand, stop,
				!genomePresent ? PriorMembership.GENOME_ABSENT_FROM_B : prior==null ?
				PriorMembership.STOP_ABSENT_FROM_B : PriorMembership.STOP_PRESENT_IN_B,
				prior==null ? NO_INTS : prior.families, prior==null ? NO_COUNTS : prior.counts,
				source.correction(contig, strand, stop));
		}
		private ContigPriors contig(final LineParser1 parser, final int field){
			if(lastContig!=null && parser.termEquals(lastContig.name, field)){return lastContig;}
			final String name=parser.parseString(field); canonicalToken(name);
			ContigPriors result=contigs.get(name);
			if(result==null){result=new ContigPriors(name); contigs.put(name, result);}
			lastContig=result; return result;
		}
		private final InputCorrections source;
		public final Path actualInput;
		public final PriorPolicy policy;
		private final HashMap<String,ContigPriors> contigs=new HashMap<String,ContigPriors>();
		private ContigPriors lastContig;
		private boolean genomePresent, sealed;
	}

	private static final class BGenome {
		BGenome(final String pair_, final String fasta_, final String gff_, final String original_, final int position_){
			pair=pair_; fasta=fasta_; gff=gff_; original=original_; position=position_;
		}
		final String pair, fasta, gff, original;
		final int position;
		boolean seen;
		InputPriors selected;
	}
	private static final class ContigPriors {
		ContigPriors(final String name_){name=name_;}
		final String name;
		final LongHashMap index=new LongHashMap();
		final ArrayList<StopPrior> values=new ArrayList<StopPrior>();
	}
	private static final class StopPrior {
		void add(final int family, final Counts value){
			if(buildFamilies==null){buildFamilies=new IntList(2); buildCounts=new ArrayList<Counts>();}
			for(int i=0; i<buildFamilies.size; i++){require(buildFamilies.array[i]!=family, "Repeated B family contribution for one stop");}
			buildFamilies.add(family); buildCounts.add(value);
		}
		void finish(){
			if(buildFamilies==null){return;}
			families=buildFamilies.toArray(); counts=buildCounts.toArray(new Counts[buildCounts.size()]);
			for(int i=1; i<families.length; i++){
				final int family=families[i]; final Counts value=counts[i]; int j=i-1;
				while(j>=0 && families[j]>family){families[j+1]=families[j]; counts[j+1]=counts[j]; j--;}
				families[j+1]=family; counts[j+1]=value;
			}
			buildFamilies=null; buildCounts=null;
		}
		int[] families=NO_INTS;
		Counts[] counts=NO_COUNTS;
		private IntList buildFamilies;
		private ArrayList<Counts> buildCounts;
	}
	private static long genomeKey(final int slice, final int input){
		require(slice>=0 && slice<4 && input>=0, "B namespace requires original slice0..3 and nonnegative input ordinal");
		return ((long)slice<<32)|input;
	}
	private static void canonicalToken(final String name){
		require(name!=null && !name.isEmpty(), "Canonical physical contig token is required");
		for(int i=0; i<name.length(); i++){require(!Character.isWhitespace(name.charAt(i)), "Contig must be a canonical token");}
	}

	/** Reject duplicate or missing nominal IDs once, outside the candidate hot path. */
	private static void validateRoster(final String[] names){
		final String[] sorted=names.clone();
		for(String name:sorted){require(name!=null && !name.isEmpty() && !name.equals("."), "Missing family identity");}
		Arrays.sort(sorted);
		for(int i=1; i<sorted.length; i++){
			require(!sorted[i].equals(sorted[i-1]), "Duplicate family identity: "+sorted[i]);
		}
	}

	/** Check the context once for a whole same-stop group before any candidate is packed. */
	public void validate(final StopContext context){
		require(context!=null, "Explicit physical-stop context is required, even when correction is unknown");
		for(int i=0; i<context.priorFamilies.length; i++){
			final int family=context.priorFamilies[i];
			require(family<heads.length, "Prior contribution uses another HEADS roster");
			validateSubtraction(totals[family], context.priorCounts[i]);
		}
		final Correction own=context.correction;
		require(own.ownHead<heads.length, "Construction contribution uses another HEADS roster");
		for(int i=0; i<own.tails.length; i++){
			require(own.tails[i]<expected.length, "Construction contribution uses another LONG-TAILS roster");
			expected[own.tails[i]].excluding(own.ownHead, own.counts[i]);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------       Numeric projection     ----------------*/
	/*--------------------------------------------------------------*/

	/** Fill the eight fixed633 priors from B totals minus only a bound B-stop contribution. */
	void priors(final GeneCaller.HeadStartCandidateEvent event, final StopContext context,
			final double[] values, final boolean[] present){
		assert(values.length>=41 && present.length>=41) : "Prior fields occupy original scalar33..40";
		validateHead(event.headAssigned, event.headLiveFamilyOrdinal, event.headFamilyId);
		final int family=event.headAssigned ? event.headLiveFamilyOrdinal : -1;
		final Counts total=family<0 ? Counts.ZERO : totals[family];
		final int index=family<0 ? -1 : Arrays.binarySearch(context.priorFamilies, family);
		final Counts own=index<0 ? Counts.ZERO : context.priorCounts[index];
		validateSubtraction(total, own);
		final long seen=total.seen-own.seen, correct=total.correct-own.correct;
		final long deltaSeen=total.deltaSeen-own.deltaSeen, up=total.up-own.up, down=total.down-own.down;
		final double sum=total.delta-own.delta;
		Arrays.fill(values, 33, 41, 0);
		Arrays.fill(present, 33, 41, false);
		values[33]=seen>0 ? 1 : 0; values[39]=deltaSeen>0 ? 1 : 0;
		present[33]=present[39]=true;
		if(seen>0){
			values[34]=Math.log1p(seen); values[35]=(double)correct/seen;
			present[34]=present[35]=true;
		}
		if(deltaSeen>0){
			values[36]=(double)up/deltaSeen; values[37]=(double)down/deltaSeen;
			values[38]=sum/deltaSeen; values[40]=Math.log1p(deltaSeen);
			present[36]=present[37]=present[38]=present[40]=true;
		}
	}

	/** Apply the accepted Top2 correction; unavailable raw LONG relations are never reinterpreted. */
	void relation(final GeneCaller.HeadStartCandidateEvent event, final StopContext context,
			final double[] values, final boolean[] present){
		assert(values.length==39 && present.length==39) : "Corrected relation occupies extension36..38";
		final Correction own=context.correction;
		validateHead(event.headAssigned, event.headLiveFamilyOrdinal, event.headFamilyId);
		Top2 aggregate=null;
		if(event.tailExpectedHeadAvailable){
			require(event.tailFamilyAssigned && event.tailLiveFamilyOrdinal>=0 &&
				event.tailLiveFamilyOrdinal<tails.length && tails[event.tailLiveFamilyOrdinal].equals(event.tailFamilyId),
				"Expected relation must bind an observed exact LONG-TAILS identity");
			aggregate=expected[event.tailLiveFamilyOrdinal];
			require(aggregate.support>0 && aggregate.best==event.tailExpectedHeadLiveFamilyOrdinal &&
				heads[aggregate.best].equals(event.tailExpectedHeadFamilyId), "Observed expected HEADS differs from bound aggregate");
			require(event.headMatchesTailExpected==(event.headAssigned && event.headLiveFamilyOrdinal==aggregate.best ? 1 : 0),
				"Observed raw expected-family match is inconsistent");
		}else{
			require(event.tailExpectedHeadLiveFamilyOrdinal==-1 && absent(event.tailExpectedHeadFamilyId) &&
				event.headMatchesTailExpected==-1, "Unavailable relation cannot carry a measured family or match");
		}
		if(context.policy==PriorPolicy.DEPLOY_GLOBAL_NO_SUBTRACTION){
			// These three projections are not inputs to clean/plain/LOG tier networks.
			// Keep raw availability/match; correction is explicitly NOT_APPLIED in the context.
			values[36]=aggregate==null ? 0 : 1;
			values[37]=aggregate==null ? 0 : event.headMatchesTailExpected;
			values[38]=0;
			present[36]=true; present[37]=aggregate!=null; present[38]=false;
			return;
		}
		values[36]=values[37]=0; values[38]=own.known ? 1 : 0;
		present[36]=own.known; present[37]=false; present[38]=true;
		if(!own.known || aggregate==null){return;}
		final int at=Arrays.binarySearch(own.tails, event.tailLiveFamilyOrdinal);
		final int winner=aggregate.excluding(own.ownHead, at<0 ? 0 : own.counts[at]);
		if(winner>=0){
			values[36]=1; values[37]=event.headAssigned && event.headLiveFamilyOrdinal==winner ? 1 : 0;
			present[37]=true;
		}
	}

	/** Nominal family identity must agree with the live ordinal, never become a numeric ID feature. */
	private void validateHead(final boolean assigned, final int ordinal, final String id){
		if(assigned){require(ordinal>=0 && ordinal<heads.length && heads[ordinal].equals(id), "Observed HEADS ID/ordinal mismatch");}
		else{require(ordinal==-1 && absent(id), "Unassigned HEADS carries an identity");}
	}

	/** Validate every neighbour's family binding before group-relative arithmetic. */
	void validateEvent(final GeneCaller.HeadStartCandidateEvent event){
		require(event!=null, "Null candidate in a complete same-stop group");
		validateHead(event.headAssigned, event.headLiveFamilyOrdinal, event.headFamilyId);
	}

	private static boolean absent(final String id){return id==null || id.equals(".");}

	/** Subtraction must preserve the sufficient-statistic domain, including an empty delta denominator. */
	private static void validateSubtraction(final Counts total, final Counts own){
		require(own.seen<=total.seen && own.correct<=total.correct && own.deltaSeen<=total.deltaSeen &&
			own.up<=total.up && own.down<=total.down, "B-stop contribution exceeds its bound family total");
		Counts.validate(total.seen-own.seen, total.correct-own.correct, total.deltaSeen-own.deltaSeen,
			total.up-own.up, total.down-own.down, total.delta-own.delta);
	}

	/*--------------------------------------------------------------*/
	/*----------------       Immutable resources    ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Retained original B stage-one moments; missing values remain literal positive zero.
	 * The means and standard deviations normalize present values; normalization fills
	 * missing values with positive zero.
	 */
	public static final class Moments {
		public Moments(final double[] means_, final double[] deviations_){
			require(means_!=null && deviations_!=null && means_.length==deviations_.length && means_.length>0,
				"Moment arrays require equal positive widths");
			means=means_.clone(); deviations=deviations_.clone();
			for(int i=0; i<means.length; i++){
				require(Double.isFinite(means[i]) && Double.isFinite(deviations[i]) && deviations[i]>=0.001,
					"B moment is nonfinite or below the fixed633 SD floor at "+i);
			}
		}

		/**
		 * Read the exact original feature order and, for decimal input, double text precision
		 * using native byte I/O. Marked A48 input instead uses raw64 fields.
		 */
		public static Moments read(final Path path, final String marker, final String[] names) throws IOException{
			require(path!=null && marker!=null && names!=null && names.length>0, "Explicit moment path/schema required");
			final double[] mean=new double[names.length], sd=new double[names.length];
			final ByteFile input=ByteFile.makeByteFile1(path.toString(), false);
			final LineParser1 parser=new LineParser1('\t');
			try{
				byte[] line=input.nextLine();
				final boolean a48=R4BGlobalTablesA48.isNormalizerMarker(line);
				if(a48){line=input.nextLine();}
				require(equal(line, marker), "Wrong B normalizer format/version: "+path);
				require(equal(input.nextLine(), "feature\tpresent\tmean\tpopulation_sd_floor_0.001"),
					"Wrong B moment columns");
				for(int i=0; i<names.length; i++){
					final byte[] row=input.nextLine();
					require(row!=null, "Missing B moment row "+i); parser.set(row);
					require(parser.terms()==4 && parser.termEquals(names[i], 0), "B moment feature order differs at "+i);
					require(R4BGlobalTablesA48.parseLong(parser, 1, a48)>=0,
						"Negative present-only moment support");
					if(a48){
						mean[i]=R4BGlobalTablesA48.parseRaw64(parser, 2);
						sd[i]=R4BGlobalTablesA48.parseRaw64(parser, 3);
					}else{
						// The generic fast decimal parser need not reproduce every Double.toString exponent.
						mean[i]=Double.parseDouble(parser.parseString(2));
						sd[i]=Double.parseDouble(parser.parseString(3));
					}
				}
				require(input.nextLine()==null, "Extra B moment rows: "+path);
			}finally{require(!input.close(), "B moment reader failed: "+path);}
			return new Moments(mean, sd);
		}

		public int width(){return means.length;}
		public float normalize(final int index, final double value, final boolean present){
			assert(index>=0 && index<means.length) : "Moment index must retain its original B feature position";
			if(!present){return 0;}
			final double normalized=(value-means[index])/deviations[index];
			if(!Double.isFinite(normalized)){throw new IllegalArgumentException("Nonfinite B stage-one input at "+index);}
			return (float)Math.max(-10, Math.min(10, normalized));
		}
		private final double[] means, deviations;
	}

	/** Integer counts and an unreduced double delta sum for one family or whole-stop contribution. */
	public static final class Counts {
		public Counts(final long n, final long c, final long d, final long u, final long down_, final double sum){
			validate(n, c, d, u, down_, sum);
			seen=n; correct=c; deltaSeen=d; up=u; down=down_; delta=sum;
		}
		private static void validate(final long n, final long c, final long d, final long u, final long down, final double sum){
			require(n>=0 && c>=0 && c<=n && d>=0 && d<=n && u>=0 && down>=0 && down<=d && u<=d-down &&
				Double.isFinite(sum) && (d>0 || sum==0), "Invalid B family sufficient statistics");
		}
		public final long seen, correct, deltaSeen, up, down;
		public final double delta;
		public static final Counts ZERO=new Counts(0, 0, 0, 0, 0, 0);
	}

	/** Top two construction HEADS counts for one LONG-TAILS family, including the frozen tie rule. */
	public static final class Top2 {
		public Top2(final int b, final long n, final int r, final long m){
			require(b>=-1 && r>=-1 && n>=0 && m>=0 && n>=m && (b>=0)==(n>0) && (r>=0)==(m>0) &&
				(b<0 || r<0 || b!=r && (n!=m || b<r)), "Invalid construction Top2 identity/support/tie order");
			best=b; support=n; runner=r; runnerSupport=m;
		}
		public int excluding(final int ownHead, final long deletion){
			require(deletion>=0 && (deletion==0 || ownHead>=0 && deletion<=(ownHead==best ? support : runnerSupport)),
				"Own-CDS contribution exceeds compatible construction support");
			if(ownHead!=best || deletion==0){return best;}
			final long left=support-deletion;
			if(runnerSupport>left || runnerSupport==left && runnerSupport>0 && runner<best){return runner;}
			return left==0 ? -1 : best;
		}
		public final int best, runner;
		public final long support, runnerSupport;
	}

	/** Exact construction metadata for one physical CDS, shared by every rival at its stop. */
	public static final class Correction {
		public Correction(final boolean known_, final int ownHead_, final int[] tails_, final long[] counts_){
			require(tails_!=null && counts_!=null && tails_.length==counts_.length && ownHead_>=-1 &&
				(known_ || ownHead_==-1 && tails_.length==0), "Unknown correction cannot claim a construction contribution");
			known=known_; ownHead=ownHead_; tails=tails_.clone(); counts=counts_.clone();
			for(int i=0; i<tails.length; i++){
				require(known && ownHead>=0 && tails[i]>=0 && counts[i]>0 && (i==0 || tails[i]>tails[i-1]),
					"Construction deltas require sorted unique LONG-TAILS ordinals and positive exact counts");
			}
		}
		public final boolean known;
		private final int ownHead;
		private final int[] tails;
		private final long[] counts;
		public static final Correction UNKNOWN=new Correction(false, -1, new int[0], new long[0]);
	}

	/** Explicit prior membership: absence needs a complete B membership binding, not a missing file. */
	public enum PriorMembership { GENOME_ABSENT_FROM_B, STOP_ABSENT_FROM_B, STOP_PRESENT_IN_B, NOT_EVALUATED }

	/** Deployment is a distinct policy, never a fabricated known-zero benchmark correction. */
	public enum PriorPolicy { BENCHMARK_EXACT, DEPLOY_GLOBAL_NO_SUBTRACTION }
	/** Diagnostic metadata outside the frozen numeric layout: distinguishes known and
	 * unknown corrections from corrections not applied under the selected policy.
	 */
	public enum CorrectionState { KNOWN, UNKNOWN, NOT_APPLIED }

	/** Validated input adapter supplies this immutable context; no truth coordinate is accepted. */
	public static final class StopContext {
		public StopContext(final String contig_, final String actualFullHeader_, final int strand_, final int stop_,
				final PriorMembership membership_, final int[] families_, final Counts[] counts_, final Correction correction_){
			this(contig_, actualFullHeader_, strand_, stop_, membership_, families_, counts_, correction_, PriorPolicy.BENCHMARK_EXACT);
		}

		/** Only validated input factories may construct a deployment context. */
		private StopContext(final String contig_, final String actualFullHeader_, final int strand_, final int stop_,
				final PriorMembership membership_, final int[] families_, final Counts[] counts_,
				final Correction correction_, final PriorPolicy policy_){
			require(contig_!=null && !contig_.isEmpty() && actualFullHeader_!=null && (strand_==0 || strand_==1) && stop_>=0 &&
				membership_!=null && families_!=null && counts_!=null && families_.length==counts_.length && correction_!=null,
				"Complete physical-stop and independent membership bindings are required");
			require(policy_!=null && (policy_==PriorPolicy.DEPLOY_GLOBAL_NO_SUBTRACTION)==(membership_==PriorMembership.NOT_EVALUATED),
				"Unevaluated membership requires the explicit deployment policy");
			require(policy_!=PriorPolicy.DEPLOY_GLOBAL_NO_SUBTRACTION || correction_==Correction.UNKNOWN && families_.length==0,
				"Deployment must not claim known correction or subtract a physical-stop contribution");
			canonicalToken(contig_);
			require(actualFullHeader_.startsWith(contig_) && (actualFullHeader_.length()==contig_.length() ||
				Character.isWhitespace(actualFullHeader_.charAt(contig_.length()))), "Actual FASTA header differs from the canonical contig token");
			require(membership_==PriorMembership.STOP_PRESENT_IN_B || families_.length==0,
				"An absent B stop cannot supply a subtraction contribution");
			contig=contig_; actualFullHeader=actualFullHeader_; strand=strand_; stop=stop_;
			membership=membership_; priorFamilies=families_.clone(); priorCounts=counts_.clone(); correction=correction_;
			policy=policy_;
			correctionState=policy==PriorPolicy.DEPLOY_GLOBAL_NO_SUBTRACTION ? CorrectionState.NOT_APPLIED :
				correction.known ? CorrectionState.KNOWN : CorrectionState.UNKNOWN;
			for(int i=0; i<priorFamilies.length; i++){
				require(priorFamilies[i]>=0 && priorCounts[i]!=null && (i==0 || priorFamilies[i]>priorFamilies[i-1]),
					"B-stop family contributions require sorted unique live HEADS identities");
			}
		}
		public boolean matches(final GeneCaller.HeadStartCandidateEvent event){
			return event!=null && event.strand==strand && event.stopLeft==stop &&
				(contig.equals(event.contig) || actualFullHeader.equals(event.contig));
		}
		public final String contig, actualFullHeader;
		public final int strand, stop;
		public final PriorMembership membership;
		public final PriorPolicy policy;
		public final CorrectionState correctionState;
		private final int[] priorFamilies;
		private final Counts[] priorCounts;
		private final Correction correction;
	}

	private static boolean equal(final byte[] line, final String expected){
		return line!=null && Arrays.equals(line, expected.getBytes(StandardCharsets.UTF_8));
	}
	private static void require(final boolean ok, final String message){if(!ok){throw new IllegalArgumentException(message);}}

	final Moments scalar, slots, extension;
	private final String[] heads, tails;
	private final Counts[] totals;
	private final Top2[] expected;
	private final int[] priorLiveOrdinals;
	private final int priorTotalsVersion;
	private static final String BASE_MARKER="#q271_all_fit_normalizer\tversion=1";
	private static final String EXTENSION_MARKER="#capture4_new39_fit_normalizer\tversion=1";
	static final String TOTAL_HEADER="family_index\thead_family_id\tseen\tcorrect\tdelta_seen\tupstream\tdownstream\tsigned_delta_sum";
	static final String EXPECTED_HEADER="tail_family_ordinal\ttail_family_id\texpected_head_family_ordinal\t"+
		"expected_head_family_id\tsupport\trunner_up_head_family_ordinal\trunner_up_head_family_id\trunner_up_support\tsupport_gap\tambiguous";
	private static final int[] NO_INTS=new int[0];
	private static final long[] NO_LONGS=new long[0];
	private static final Counts[] NO_COUNTS=new Counts[0];
	private static final String IDENTITY_HEADER="corpus\tslice\tinput_ordinal\tmanifest_ordinal\tmanifest_position\tphysical_fasta_id\t"+
		"physical_input_pair_id\tsource\tsource_genome_id\tsource_taxid\thead_inputpath_uri\tfasta\tgff\tfasta_realpath\tgff_realpath";
	private static final String B_MANIFEST_HEADER="slice\tinput_ordinal\tmanifest_ordinal\tmanifest_position\tfasta_real\tgff_real\t"+
		"targets\tcontributions\ttarget_rows\tcontribution_rows\troster_position_1based";
	private static final String GROUP_HEADER="group\tslice\tinput_ordinal\tmanifest_ordinal\tmanifest_position\tcontig\tstrand\tstop_left\t"+
		"truth_start_left\tcandidate_count\ttrue_start_absent\told20th_descriptive_only";
	private static final String PRIOR_HEADER="group\tfamily_index\tseen\tcorrect\tdelta_seen\tupstream\tdownstream\tsigned_delta_sum";
	private static final String A_MAP_HEADER="input_ordinal\tmanifest_row\tmanifest_ordinal\ttid\tphylum\tdeclared_table\textracted_identity\tfasta\tgff";
	private static final String A_TARGET_HEADER="group\tinput_ordinal\tmanifest_ordinal\tmanifest_position\tcontig\tstrand\tstop_left\t"+
		"truth_start_left\ttrue_start_absent\tquery_id\tresolution\thead_family_id\thead_live_ordinal";
	private static final String DELTA_HEADER="query_id\ttail_family_id\ttail_live_ordinal\thead_family_id\thead_live_ordinal\town_occurrences";
	private static final String[] BASE_NAMES={
		"group_size", "frame", "start_codon", "stop_codon", "start_truncated", "stop_truncated", "real_stop",
		"candidate_aa_length", "start_score", "stop_score", "kmer_score", "avg_kmer_score", "native_orf_score", "head_state",
		"head_available", "head_assigned", "head_family_members", "head_identity_measured", "head_blosum_measured",
		"head_margin_measured", "head_identity", "head_blosum", "head_margin", "head_raw_score", "head_self_score",
		"head_query_span", "head_ref_span", "head_left_free_geometry_available", "head_left_free_query_skipped",
		"head_left_free_family_skipped", "head_left_free_score_gain_available", "head_left_free_raw_score_gain", "head_ratio",
		"has_family_prior", "log1p_family_seen", "family_correct_rate", "up_bias", "down_bias", "mean_signed_delta_codons",
		"has_family_delta_prior", "log1p_family_delta_seen", "actual_genome_gc", "log1p_all_annotated_cds_mean_span_aa_equiv",
		"log1p_all_annotated_cds_sd_span_aa_equiv", "upstream_has_neighbor", "upstream_delta_codons", "upstream_log_length_ratio",
		"upstream_start_score_delta", "upstream_native_orf_score_delta", "upstream_head_available", "upstream_head_assigned",
		"upstream_head_identity_delta", "upstream_head_ratio_delta", "upstream_head_margin_delta", "upstream_same_family",
		"downstream_has_neighbor", "downstream_delta_codons", "downstream_log_length_ratio", "downstream_start_score_delta",
		"downstream_native_orf_score_delta", "downstream_head_available", "downstream_head_assigned", "downstream_head_identity_delta",
		"downstream_head_ratio_delta", "downstream_head_margin_delta", "downstream_same_family", "native_minus_stop_best",
		"start_minus_stop_best", "native_rank_fraction", "coding_rank_fraction", "aa_length_over_longest", "is_native_best",
		"is_longest", "has_stop_assigned_margin", "assigned_margin_minus_stop_best", "log1p_stop_assigned_count"};
	private static final String[] EXTENSION_NAMES={
		"best_measured_head_available", "best_measured_head_identity", "best_measured_head_blosum", "best_measured_head_raw_score",
		"best_measured_head_alignment_calls", "runner_up_measured_head_available", "runner_up_measured_head_identity",
		"runner_up_measured_head_blosum", "runner_up_measured_head_raw_score", "runner_up_measured_head_alignment_calls",
		"best_measured_head_margin", "best_measured_head_shortfall", "runner_up_measured_head_margin", "runner_up_measured_head_shortfall",
		"best_to_runner_up_head_blosum_gap", "best_to_runner_up_head_identity_gap", "best_to_runner_up_head_raw_score_gap",
		"best_measured_head_base_margin", "best_measured_head_base_shortfall", "best_measured_head_m90_available",
		"best_measured_head_m90_margin", "best_measured_head_m90_shortfall", "runner_up_measured_head_base_margin",
		"runner_up_measured_head_base_shortfall", "runner_up_measured_head_m90_available", "runner_up_measured_head_m90_margin",
		"runner_up_measured_head_m90_shortfall", "stop_assigned_head_count", "stop_same_head_family_count", "stop_margin_measured_count",
		"stop_margin_rank", "stop_margin_rank_ties", "stop_ratio_measured_count", "stop_ratio_rank", "stop_ratio_rank_ties",
		"tail_family_assigned", "tail_expected_head_corrected_available", "head_matches_tail_expected_corrected", "tail_expected_head_relation_measured"};
}
