package test.prok;

import java.io.PrintStream;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.lang.reflect.Field;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;

import map.LongHashSet;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import prok.CallGenes;
import prok.GeneCaller;
import prok.FamilyResourceResolver;
import prok.NcrnaConsensusDdlSelection;
import prok.NcrnaDdlScheme;
import prok.NcrnaDdlSplit;
import prok.NcrnaDdlProfileResource;
import prok.NcrnaFamily;
import prok.NcrnaFamilyLoader;
import shared.Shared;

/** Finite cold-selection and retained-consensus-policy guards.
 * Loads shipped consensus/seed resources, never genomes or an aligner.
 * @author Brian Bushnell, Raiden
 */
public final class NcrnaConsensusDdlSelectionTest{

	public static void main(final String[] args) throws IOException{
		final PreParser pp=new PreParser(args, NcrnaConsensusDdlSelectionTest.class, false);
		final PrintStream outstream=pp.outstream;
		try{
			parseArgs(pp.args);
			selectionAndAliases();
			invalidSelections();
			constructorReset();
			loadedAndRetainedPolicies();
			selectedQueryControls();
			selectedBinAllocation();
			selectedHashMasks();
			hashMaskQueryParity();
			ordinaryAndStoredRanking();
			outstream.println("NCRNA_CONSENSUS_DDL_SELECTION_FIXTURES_PASS");
		}finally{Shared.closeStream(outstream);}
	}

	/** One isolated resource root exercises the loader's actual ranking precedence. */
	private static void ordinaryAndStoredRanking() throws IOException{
		final FamilyResourceResolver resolver=new FamilyResourceResolver();
		final NcrnaFamilyLoader.Options options=new NcrnaFamilyLoader.Options();
		options.endpoints=false;
		setRankingFlag(options, "ordinaryDdl", true);
		final NcrnaFamily ordinary=NcrnaFamilyLoader.load("sam1", options, resolver);
		check(ordinary.ddlPolicy!=null && ordinary.ddlPolicy.resource.consensusOnly()
			&& ordinary.ddlPolicy.resource.buckets()==512 && ordinary.ddlPolicy.minimumHits==3
			&& ordinary.ddlPolicy.topFraction==.2f && ordinary.indexTopN==101 && ordinary.modelPatience==16,
			"An ordinary load must apply the selected SAM-I settings to the installed library");

		final String[] files={"consensus.fa", "models.hbmc", "seeds.fa.gz", "manifest.tsv", "ddl_profiles.tsv", "ddl_policy.tsv"};
		final String[] roles={"consensus", "models", "seeds"};
		final Path root=Files.createTempDirectory("stored-ddl-fixture-");
		try{
			for(int i=0; i<roles.length; i++){
				final Path original=Paths.get(resolver.resolve("sam1", roles[i], null).path).toAbsolutePath();
				Files.createSymbolicLink(root.resolve(files[i]), original);
			}
			final String manifest="#ncrna_family\t1\tsam1\nrole\tmodel\tend\tpath\tformat\tbytes\tsha80\n"
				+"consensus\t.\t.\tconsensus.fa\tfasta\t-\t-\n"
				+"models\t.\t.\tmodels.hbmc\thbm\t-\t-\nseeds\t.\t.\tseeds.fa.gz\tfasta\t-\t-\n";
			Files.write(root.resolve(files[3]), manifest.getBytes(StandardCharsets.US_ASCII));
			final int bins=256, models=ordinary.library.length;
			final NcrnaDdlProfileResource source=NcrnaDdlProfileResource.fromConsensus("sam1", ordinary.modelNames, ordinary.library, bins);
			final char[][] keys=new char[models][bins];
			final int[] members=new int[models];
			Arrays.fill(members, 1);
			for(int model=0; model<models; model++){
				for(int bin=0; bin<bins; bin++){keys[model][bin]=source.key(model, bin);}
			}
			NcrnaDdlProfileResource.writeFamily(root.resolve(files[4]).toString(), "sam1", keys, members, ordinary.modelNames,
				ordinary.library, bins, new LongHashSet(4), source.seed());
			Files.write(root.resolve(files[5]), "family\tminhits\ttopn\tpatience\nsam1\t1\t2\t4\n".getBytes(StandardCharsets.US_ASCII));
			options.resources.root=root.toString();
			final NcrnaFamily stored=NcrnaFamilyLoader.load("sam1", options, new FamilyResourceResolver());
			check(stored.ddlPolicy!=null && !stored.ddlPolicy.resource.consensusOnly()
				&& stored.ddlPolicy.topN==2 && stored.ddlPolicy.patience==4,
				"A stored-profile pair must retain its independent policy ahead of the ordinary consensus default");

			setRankingFlag(options, "ordinaryDdl", false);
			setRankingFlag(options, "nativeDdl", true);
			final NcrnaFamily nativeFamily=NcrnaFamilyLoader.load("sam1", options, new FamilyResourceResolver());
			check(nativeFamily.ddlPolicy==null && nativeFamily.indexTopN==238,
				"Explicit native mode must bypass both stored and consensus policies");

			setRankingFlag(options, "nativeDdl", false);
			options.consensusDdlBins=bins;
			options.consensusDdlMinHits=1;
			reject(()->NcrnaFamilyLoader.load("sam1", options, new FamilyResourceResolver()));
		}finally{
			for(final String file:files){Files.deleteIfExists(root.resolve(file));}
			Files.delete(root);
		}
	}

	/** Reach caller-only loader flags without exposing them as public API. */
	private static void setRankingFlag(final NcrnaFamilyLoader.Options options, final String name, final boolean enabled){
		try{
			final Field field=NcrnaFamilyLoader.Options.class.getDeclaredField(name);
			field.setAccessible(true);
			field.setBoolean(options, enabled);
		}catch(final ReflectiveOperationException e){throw new AssertionError("Cannot select the loader's ranking mode: "+name, e);}
	}

	/** Standard template parsing retains JVM/thread flags and rejects typos. */
	private static void parseArgs(final String[] args){
		final Parser parser=new Parser();
		for(final String arg:args){
			final String[] split=Parse.splitOnFirst(arg, '=');
			final String a=split[0].toLowerCase(java.util.Locale.ROOT);
			final String b=split.length>1 ? split[1] : null;
			if(!parser.parse(arg, a, b)){throw new IllegalArgumentException("Unknown parameter "+arg);}
		}
	}

	private static void selectionAndAliases(){
		final NcrnaConsensusDdlSelection selection=new NcrnaConsensusDdlSelection();
		selection.add("ssra:256:5,sam1:512:10");
		selection.add("tpp:1024:20");
		check(selection.size()==3, "Comma lists and repeated structured arguments must retain all distinct targets");
		final NcrnaFamilyLoader.Options tm=new NcrnaFamilyLoader.Options();
		tm.topN=23;
		tm.modelPatience=16;
		selection.apply("tmrna", tm);
		check(tm.consensusDdlBins==256 && tm.consensusDdlMinHits==5 && tm.topN==23 && tm.modelPatience==16,
			"Existing CLI aliases must bind canonical families without replacing resolved native policy");
		final NcrnaFamilyLoader.Options sam=new NcrnaFamilyLoader.Options();
		selection.apply("sam1", sam);
		check(sam.consensusDdlBins==512 && sam.consensusDdlMinHits==10,
			"Each selected family needs its own width and admission, not the last parsed tuple");
		final NcrnaFamilyLoader.Options nativeOptions=new NcrnaFamilyLoader.Options();
		selection.apply("rnasep", nativeOptions);
		check(nativeOptions.consensusDdlBins==0 && nativeOptions.consensusDdlMinHits==0,
			"Unselected families must retain native ranking without consensus allocation");
		reject(()->selection.add("tm-rna:512:10"));
		final NcrnaConsensusDdlSelection mixed=new NcrnaConsensusDdlSelection();
		mixed.add("tmrna:256:5:7+9,sam1:512:10:8+10");
		mixed.apply("tmrna", tm);
		mixed.apply("sam1", sam);
		check(tm.consensusDdlScheme==NcrnaDdlScheme.FORWARD7_MASKED9
			&& sam.consensusDdlScheme==NcrnaDdlScheme.FORWARD8_MASKED10,
			"Simultaneous members retain independent word schemes instead of a process-global selection");
	}

	private static void invalidSelections(){
		for(final String value:new String[]{"", "tmrna", "tmrna:256", "tmrna:256:5:1", "tmrna::5",
			"tmrna:256:5:", "tmrna:256:5:7+10", "tmrna:256:5:7+9:extra", "lsu:256:5:7+9",
			"tmrna:256:5:7+9:", "tmrna:256:5:7+9:75/25", "tmrna:256:5:7+9:50/50:extra",
			"tmrna:256:5,", ",tmrna:256:5", "unknown:256:5", "tRNA:256:5", "cobalamin:256:5",
			"tmrna:255:5", "tmrna:257:5", "tmrna:65536:5", "tmrna:256:0", "tmrna:256:257",
			"tmrna:4294967552:5", "tmrna:256:4294967301", "tmrna:2147483648:5", "tmrna:256:2147483648"}){
			reject(()->new NcrnaConsensusDdlSelection().add(value));
		}
	}

	/** Loaded flags, member-local fractions and retained-cache identities are explicit. */
	private static void selectedQueryControls(){
		final NcrnaConsensusDdlSelection selected=new NcrnaConsensusDdlSelection();
		selected.add("tmrna:512:4:7+9:25/75:-7046029254386353131:t:0.7");
		final NcrnaFamily family=load("tmrna", selected, 60, -1);
		check(family.ddlPolicy.queryReferenceKeys!=null && family.ddlPolicy.queryReferenceKeys.matchesResource(family.ddlPolicy.resource)
			&& family.ddlPolicy.topFraction==.7f && family.ddlPolicy.resource.seed()==-7046029254386353131L,
			"The actual loader must retain the selected member's filter,fraction and signed hash mask together");
		NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(family), selected, null, 0, 0);
		final NcrnaConsensusDdlSelection off=new NcrnaConsensusDdlSelection();
		off.add("tmrna:512:4:7+9:25/75:-7046029254386353131:f:0");
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(family), off, null, 0, 0));
		final NcrnaFamily historical=load("tmrna", off, 60, -1);
		check(historical.ddlPolicy.queryReferenceKeys==null && historical.ddlPolicy.topFraction==0,
			"Explicit off and zero retain the historical query and absolute-only admission");
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(historical), selected, null, 0, 0));
		final NcrnaFamilyLoader.Options unselected=new NcrnaFamilyLoader.Options();
		unselected.consensusDdlQueryFilter=true;
		reject(()->NcrnaFamilyLoader.load("tmrna", unselected, new FamilyResourceResolver()));
		for(final String suffix:new String[]{":", ":yes", ":f:", ":t:NaN", ":t:-0.1", ":f:1.1", ":f:0:extra"}){
			reject(()->new NcrnaConsensusDdlSelection().add("tmrna:512:4:7+9:25/75:12345"+suffix));
		}
	}

	/** Stop during parsing, before resource setup: this checks only constructor
	 * selection reset, not general same-JVM caller reconfiguration. */
	private static void constructorReset(){
		final SelectionSnapshot saved=new SelectionSnapshot();
		try{
			reject(()->new CallGenes(new String[]{"ncrnaconsensusddl=tmrna:256:5,sam1:512:10", "ncrnaddlbins=255"}));
			check(SelectionSnapshot.read("NCRNA_CONSENSUS_DDL_SELECTION")!=null,
				"The first constructor must parse the structured selection before the deliberate invalid-width stop");
			reject(()->new CallGenes(new String[]{"ncrnaddlbins=255"}));
			check(SelectionSnapshot.read("NCRNA_CONSENSUS_DDL_SELECTION")==null,
				"A fresh constructor must not inherit the preceding structured selection");
			reject(()->new CallGenes(new String[]{"ncrnaconsensusddl=tmrna", "ncrnaddlbins=255"}));
			check(Boolean.TRUE.equals(SelectionSnapshot.read("NCRNA_CONSENSUS_DDL_LEGACY")),
				"The legacy fixture must populate the single-family selection before testing reset");
			reject(()->new CallGenes(new String[]{"ncrnaddlbins=255"}));
			check(SelectionSnapshot.read("NCRNA_CONSENSUS_DDL_FAMILY")==null
				&& Boolean.FALSE.equals(SelectionSnapshot.read("NCRNA_CONSENSUS_DDL_LEGACY"))
				&& Integer.valueOf(0).equals(SelectionSnapshot.read("NCRNA_DDL_BINS"))
				&& Integer.valueOf(0).equals(SelectionSnapshot.read("NCRNA_DDL_MIN_HITS")),
				"Fresh constructors must reset the complete legacy selection before parsing new arguments");
		}finally{saved.restore();}
	}

	private static void loadedAndRetainedPolicies(){
		final NcrnaConsensusDdlSelection selection=new NcrnaConsensusDdlSelection();
		selection.add("tmrna:256:5,sam1:512:10");
		final NcrnaFamily tm=load("tmrna", selection, 23, 16);
		final NcrnaFamily sam=load("sam1", selection, 17, 4);
		check(tm.ddlPolicy.topN==23 && tm.ddlPolicy.patience==16
			&& sam.ddlPolicy.topN==17 && sam.ddlPolicy.patience==4,
			"The actual loader must build each consensus policy after native cap and patience overrides");
		NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(tm, sam), selection, null, 0, 0);
		retainedCacheInvocations(tm, sam, selection);
		NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(tm), null, "tmrna", 256, 5);
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(tm, sam), null, null, 0, 0));
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(tm), null, "tmrna", 512, 10));
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(tm), null, "tmrna", 256, 6));
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(tm, sam), null, "tmrna", 256, 5));
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(tm), selection, null, 0, 0));
		final NcrnaConsensusDdlSelection changed=new NcrnaConsensusDdlSelection();
		changed.add("tmrna:256:5,sam1:1024:20");
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(tm, sam), changed, null, 0, 0));
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(tm, sam, sam), selection, null, 0, 0));
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(tm, sam), selection, "tmrna", 256, 5));
		final NcrnaFamily nativeTm=load("tmrna", null, 60, -1);
		NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(nativeTm), null, null, 0, 0);
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(nativeTm, sam), selection, null, 0, 0));
		final NcrnaConsensusDdlSelection otherScheme=new NcrnaConsensusDdlSelection();
		otherScheme.add("tmrna:256:5:7+9,sam1:512:10");
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(tm, sam), otherScheme, null, 0, 0));
		final NcrnaFamily newTm=load("tmrna", otherScheme, 23, 16);
		check(newTm.ddlPolicy.resource.scheme()==NcrnaDdlScheme.FORWARD7_MASKED9,
			"The actual loader must carry a member's selected geometry into its consensus resource");
		NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(newTm, sam), otherScheme, null, 0, 0);
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(newTm, sam), selection, null, 0, 0));
	}

	/** Retain the real shared family cache across both rejection checks; the
	 * saved objects are restored only after the finite test, never between calls. */
	private static void retainedCacheInvocations(final NcrnaFamily tm, final NcrnaFamily sam,
			final NcrnaConsensusDdlSelection selection){
		final ArrayList<NcrnaFamily> saved=new ArrayList<NcrnaFamily>(GeneCaller.ncrnaFamilies);
		try{
			GeneCaller.ncrnaFamilies.clear();
			GeneCaller.ncrnaFamilies.add(tm);
			GeneCaller.ncrnaFamilies.add(sam);
			NcrnaConsensusDdlSelection.validateInvocation(GeneCaller.ncrnaFamilies, selection, null, 0, 0);
			reject(()->NcrnaConsensusDdlSelection.validateInvocation(GeneCaller.ncrnaFamilies, null, null, 0, 0));
			final NcrnaConsensusDdlSelection changed=new NcrnaConsensusDdlSelection();
			changed.add("tmrna:512:10,sam1:512:10");
			reject(()->NcrnaConsensusDdlSelection.validateInvocation(GeneCaller.ncrnaFamilies, changed, null, 0, 0));
			check(GeneCaller.ncrnaFamilies.size()==2 && GeneCaller.ncrnaFamilies.get(0)==tm
				&& GeneCaller.ncrnaFamilies.get(1)==sam,
				"Rejected invocations must leave the same retained resources available to the next guard");
			NcrnaConsensusDdlSelection.validateInvocation(GeneCaller.ncrnaFamilies, selection, null, 0, 0);
		}finally{
			GeneCaller.ncrnaFamilies.clear();
			GeneCaller.ncrnaFamilies.addAll(saved);
		}
	}

	private static NcrnaFamily load(final String name, final NcrnaConsensusDdlSelection selection,
			final int cap, final int patience){
		final NcrnaFamilyLoader.Options options=new NcrnaFamilyLoader.Options();
		options.endpoints=false;
		options.topN=cap;
		options.modelPatience=patience;
		if(selection!=null){selection.apply(name, options);}
		return NcrnaFamilyLoader.load(name, options, new FamilyResourceResolver());
	}

	/** Real group loading keeps an equal-split experiment separate from old controls. */
	private static void selectedBinAllocation(){
		final NcrnaConsensusDdlSelection quarter=new NcrnaConsensusDdlSelection();
		quarter.add("sixs_rf00013:512:4:7+9");
		final NcrnaConsensusDdlSelection half=new NcrnaConsensusDdlSelection();
		half.add("sixs_rf00013:512:4:7+9:50/50");
		final NcrnaFamily old=load("sixs_rf00013", quarter, 112, 1);
		final NcrnaFamily changed=load("sixs_rf00013", half, 112, 1);
		final NcrnaFamily nativeRare=load("sixs_rf01685", null, 5, Integer.MAX_VALUE);
		check(old.ddlPolicy.resource.split()==NcrnaDdlSplit.QUARTER_SHORT
			&& changed.ddlPolicy.resource.split()==NcrnaDdlSplit.HALF_SHORT && nativeRare.ddlPolicy==null,
			"Only the explicitly selected consensus member changes bin allocation; the rare sibling remains native");
		NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(old, nativeRare), quarter, null, 0, 0);
		NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(changed, nativeRare), half, null, 0, 0);
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(old, nativeRare), half, null, 0, 0));
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(changed, nativeRare), quarter, null, 0, 0));
		check(!old.ddlPolicy.resource.sameOrderingQuery(changed.ddlPolicy.resource),
			"Same family, width and word spans must not disguise a different immutable query/index allocation");
		final NcrnaFamilyLoader.Options disabled=new NcrnaFamilyLoader.Options();
		disabled.consensusDdlSplit=NcrnaDdlSplit.HALF_SHORT;
		reject(()->NcrnaFamilyLoader.load("sixs_rf00013", disabled, new FamilyResourceResolver()));
	}

	/** Seed perturbations must change only the named member and reach real resources. */
	private static void selectedHashMasks(){
		final NcrnaConsensusDdlSelection selection=new NcrnaConsensusDdlSelection();
		selection.add("sixs_rf00013:512:8:7+9:50/50:54321,sam1:512:4:7+9");
		final NcrnaFamilyLoader.Options common=new NcrnaFamilyLoader.Options();
		final NcrnaFamilyLoader.Options sam=new NcrnaFamilyLoader.Options();
		selection.apply("sixs_rf00013", common);
		selection.apply("sam1", sam);
		check(common.consensusDdlHashMask==54321 && sam.consensusDdlHashMask==12345,
			"One member's explicit mask must not perturb competitors or the omitted historical mask");
		final NcrnaFamily loaded=load("sixs_rf00013", selection, 42, 4);
		check(loaded.ddlPolicy.resource.seed()==54321,
			"The parsed member mask must reach the immutable resource consumed by query builders");
		final NcrnaConsensusDdlSelection onlyCommon=new NcrnaConsensusDdlSelection();
		onlyCommon.add("sixs_rf00013:512:8:7+9:50/50:54321");
		NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(loaded), onlyCommon, null, 0, 0);
		final NcrnaConsensusDdlSelection wrongMask=new NcrnaConsensusDdlSelection();
		wrongMask.add("sixs_rf00013:512:8:7+9:50/50");
		reject(()->NcrnaConsensusDdlSelection.validateInvocation(Arrays.asList(loaded), wrongMask, null, 0, 0));
		for(final String mask:new String[]{"", "extra", "9223372036854775808", "-9223372036854775809", "1:2"}){
			reject(()->new NcrnaConsensusDdlSelection().add("tmrna:512:17:7+9:25/75:"+mask));
		}
		final NcrnaConsensusDdlSelection signed=new NcrnaConsensusDdlSelection();
		signed.add("tmrna:512:17:7+9:25/75:-9223372036854775808");
		final NcrnaFamilyLoader.Options options=new NcrnaFamilyLoader.Options();
		signed.apply("tmrna", options);
		check(options.consensusDdlHashMask==Long.MIN_VALUE,
			"A hash mask is an exact signed 64-bit XOR operand, not a rounded float or sampling instruction");
	}

	/** Self-query counts catch a resource/query mask mismatch without another aligner. */
	private static void hashMaskQueryParity(){
		final byte[][] sequences={
			"ACGTTGCACTGACCATGGTACGACTTGCGATCAGTCCGATGATCGTAGCTAGGCTATCAGTTCGA".getBytes(StandardCharsets.US_ASCII),
			"GGGATCCCTTTAACGCGTTATAGCCGGATCATCGGTACTAACCTTGAGCGATTCGACCGTATGCCA".getBytes(StandardCharsets.US_ASCII)};
		final String[] names={"tmrna_mask_fixture_0", "tmrna_mask_fixture_1"};
		for(final NcrnaDdlScheme scheme:new NcrnaDdlScheme[]{NcrnaDdlScheme.FORWARD7_MASKED9, NcrnaDdlScheme.FORWARD8_MASKED10}){
			for(final NcrnaDdlSplit split:new NcrnaDdlSplit[]{NcrnaDdlSplit.QUARTER_SHORT, NcrnaDdlSplit.HALF_SHORT}){
				final NcrnaDdlProfileResource omitted=NcrnaDdlProfileResource.fromConsensus("tmrna", names, sequences, 512, scheme, split);
				final NcrnaDdlProfileResource explicit=NcrnaDdlProfileResource.fromConsensus("tmrna", names, sequences, 512, scheme, split, 12345);
				final NcrnaDdlProfileResource changed=NcrnaDdlProfileResource.fromConsensus("tmrna", names, sequences, 512, scheme, split, 54321);
				final int shortBins=512>>split.partitionBits;
				int shortChanges=0, longChanges=0;
				for(int model=0; model<sequences.length; model++){
					int occupied=0;
					for(int bin=0; bin<512; bin++){
						check(omitted.key(model, bin)==explicit.key(model, bin),
							"The explicit historical mask must preserve every omitted-default reference key");
						if(changed.key(model, bin)!=0){occupied++;}
						if(changed.key(model, bin)!=omitted.key(model, bin)){
							if(bin<shortBins){shortChanges++;}else{longChanges++;}
						}
					}
					final float[] scores=new float[sequences.length];
					changed.newScorer().score(sequences[model], scores);
					check(occupied>0 && scores[model]==occupied,
						"Self queries must use their resource's actual mask: every occupied reference bin matches itself");
				}
				check(shortChanges>0 && longChanges>0,
					"Changing the XOR mask must perturb both native word-length partitions, not only one");
				check(!omitted.sameOrderingQuery(changed),
					"Different hash masks must not be accepted as a shared immutable query axis");
			}
		}
	}

	private static void reject(final Runnable action){
		boolean rejected=false;
		try{action.run();}
		catch(final IllegalArgumentException expected){rejected=true;}
		check(rejected, "Malformed selection or mismatched retained consensus resources must fail before a worker starts");
	}
	private static void check(final boolean condition, final String reason){
		if(!condition){throw new AssertionError(reason);}
	}

	/** Test-local access avoids making private CLI bookkeeping a public API. */
	private static final class SelectionSnapshot{
		SelectionSnapshot(){
			for(int i=0; i<NAMES.length; i++){values[i]=read(NAMES[i]);}
		}
		void restore(){
			for(int i=0; i<NAMES.length; i++){
				try{field(NAMES[i]).set(null, values[i]);}
				catch(final IllegalAccessException e){throw new AssertionError("Cannot restore test-local consensus selection", e);}
			}
		}
		static Object read(final String name){
			try{return field(name).get(null);}
			catch(final IllegalAccessException e){throw new AssertionError("Cannot inspect test-local consensus selection: "+name, e);}
		}
		private static Field field(final String name){
			try{
				final Field field=CallGenes.class.getDeclaredField(name);
				field.setAccessible(true);
				return field;
			}catch(final NoSuchFieldException e){throw new AssertionError("CallGenes selection fixture must track its private fields: "+name, e);}
		}
		private final Object[] values=new Object[NAMES.length];
		private static final String[] NAMES={"NCRNA_CONSENSUS_DDL_FAMILY", "NCRNA_CONSENSUS_DDL_SELECTION",
			"NCRNA_CONSENSUS_DDL_LEGACY", "NCRNA_DDL_BINS", "NCRNA_DDL_MIN_HITS"};
	}
}
