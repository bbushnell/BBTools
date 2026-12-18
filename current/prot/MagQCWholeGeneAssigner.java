package prot;

import java.io.IOException;
import java.lang.management.ManagementFactory;
import java.lang.management.ThreadMXBean;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;

import ddl.DDLFamilySearch;
import ddl.DDLPentamerBlacklist;
import fileIO.ByteFile;
import map.IntHashMap;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import structures.ByteBuilder;

/**
 * Saved whole-gene cascade for the ordinary ProkCC assignment seam.
 * Models are shared read-only; each calling thread owns its assignment workspace.
 * Product workers share the comparison's selection code, with baseline rescoring and timing disabled.
 *
 * Loads the saved whole-gene family assignment cascade used by ProkCC.
 * Workers share the bound model data and each thread has its own mutable
 * workspace. Production and comparison workers use the same selection path.
 * Comparison workers can also time the query and measure its baseline family.
 *
 * @author Yoimiya
 */
public final class MagQCWholeGeneAssigner{

	/**
	 * Selects the default cascade or the explicitly requested exhaustive backend.
	 *
	 * Reports whether the selected mode is cascade, which is the default when the option is absent.
	 */
	public static boolean enabled(final Map<String, String> options){
		require(options!=null, "Family assignment requires the parsed caller options");
		final String mode=options.containsKey(MODE_KEY) ? options.get(MODE_KEY) : DEFAULT_MODE;
		require(CASCADE_MODE.equals(mode) || EXHAUSTIVE_MODE.equals(mode) || LEGACY_MODE.equals(mode),
			MODE_KEY+" must be cascade (the default) or exhaustive; the explicit value default is a legacy exhaustive alias");
		return CASCADE_MODE.equals(mode);
	}

	/**
	 * Shared policy default for production loading and the comparison command.
	 *
	 * Consumes the HBM-only option. Both callers default to HBM-only selection.
	 */
	public static boolean takeHbmOnly(final Map<String, String> options){
		require(options!=null, "HBM mode must be selected from the parsed assignment settings");
		final String value=options.remove("hbmonly");
		return value==null || Parse.parseBoolean(value);
	}
	static double takeHbmBand(final Map<String, String> options, final double defaultFraction){
		require(options!=null, "HBM band mode must be selected from the parsed assignment settings");
		return parseHbmBand(options.remove("hbmband"), defaultFraction);
	}
	private static String readHbmDenseFamilies(final Map<String, String> options, final String key){
		require(options!=null, "HBM dense-family settings require parsed assignment settings");
		final String value=options.get(key);
		require(value==null || !value.isEmpty(), "hbmdensefamilies must be default, none or a family_id list file");
		return value;
	}
	static HbmDenseFamilies takeHbmDenseFamilies(final Map<String, String> options, final String defaultSetting, final Path base){
		final String value=readHbmDenseFamilies(options, "hbmdensefamilies");
		options.remove("hbmdensefamilies");
		return HbmDenseFamilies.make(value==null ? defaultSetting : value, base);
	}
	static void normalizeWholeGeneKeyBits(final Map<String, String> options){
		require(options!=null, "Whole-gene key-bit settings require parsed assignment settings");
		if(!options.containsKey("keybits") && Integer.parseInt(options.get("width"))==2048){options.put("keybits", "14");}
		ddl.DDLKeyLayout.normalizeOption(options);
	}
	static void rejectObsoleteHbmBandProperty(){
		for(String name:new String[]{"bbtools.hbm.bandfraction", "bbtools.hbm.twostage",
			"bbtools.hbm.mixedbandkernel", "bbtools.hbm.fullbandmatrix"}){
			require(System.getProperty(name)==null,
				name+" is retired; use hbmband= for the supported policy or the recorded source for an old experiment");
		}
	}
	static void rejectRetiredControls(final Map<String, String> options){
		require(options!=null, "Retired controls are checked on the parsed assignment settings");
		for(String key:new String[]{"hbmpathtrace", "familyhitfloors", "familyidentityfloors"}){
			require(!options.containsKey(key), "Retired assignment experiment: "+key);
		}
	}
	private static boolean[] defaultHbmDenseFamilies(final int[] familyIds){
		final boolean[] dense=new boolean[familyIds.length];
		for(final int id:DEFAULT_HBM_DENSE_FAMILIES){
			int rank=-1;
			for(int i=0; i<familyIds.length; i++){if(familyIds[i]==id){rank=i; break;}}
			require(rank>=0 && !dense[rank], "Default HBM dense-family exception is absent from the bound roster: "+id);
			dense[rank]=true;
		}
		return dense;
	}
	/** Resolves the dense-alignment exceptions against the loaded family roster. */
	static final class HbmDenseFamilies{
		static HbmDenseFamilies make(final String setting, final Path base){
			require(setting!=null && !setting.isEmpty(), "hbmdensefamilies must be default, none or a family_id list file");
			if("default".equals(setting) || "none".equals(setting)){return new HbmDenseFamilies(setting);}
			final Path raw=Paths.get(setting);
			require(raw.isAbsolute() || base!=null, "A relative hbmdensefamilies file requires a base directory");
			return new HbmDenseFamilies((raw.isAbsolute() ? raw : base.resolve(raw)).normalize().toString());
		}
		private HbmDenseFamilies(final String setting_){
			setting=setting_;
			file="default".equals(setting) || "none".equals(setting) ? null : Paths.get(setting);
		}
		@Override
		public String toString(){
			return "default".equals(setting) ? Arrays.toString(DEFAULT_HBM_DENSE_FAMILIES).replace(" ", "") : setting;
		}
		boolean[] mask(final int[] familyIds, final DDLFamilySearch.StructuralInputs tracked) throws IOException{
			require(familyIds!=null && tracked!=null, "HBM dense-family exceptions require the bound roster and source tracker");
			if("none".equals(setting)){return null;}
			if("default".equals(setting)){return defaultHbmDenseFamilies(familyIds);}
			tracked.track(file);
			pin=DigestSuffix.file(file.toString());
			return MagQCRejectFamilyPolicy.load(file, familyIds);
		}
		void append(final ByteBuilder out, final boolean comments){
			if(file!=null){
				final String prefix=comments ? "#" : "";
				out.append(prefix).append("hbm_dense_families_path\t").append(file.toString()).nl();
				if(pin!=null){out.append(prefix).append("hbm_dense_families_sha80\t").append(pin).nl();}
			}
		}
		private final String setting;
		private final Path file;
		private String pin;
	}
	private static double parseHbmBand(final String value, final double defaultFraction){
		final double fraction=value==null ? defaultFraction : Double.parseDouble(value);
		require(Double.isFinite(fraction) && fraction>=0 && fraction<=1,
			"hbmband must be a finite fraction in [0,1]; 0 and 1 select dense alignment");
		return fraction;
	}

	/**
	 * Network-only callers parse release options without needing an assignment package.
	 *
	 * Supplied saved-resource options must be complete.
	 */
	public static void validateOptions(final Map<String, String> options){
		rejectObsoleteHbmBandProperty();
		rejectRetiredControls(options);
		enabled(options);
		parseHbmBand(options.get("hbmband"), DEFAULT_HBM_BAND_FRACTION);
		readHbmDenseFamilies(options, "hbmdensefamilies");
		int supplied=0;
		for(String key:RESOURCE_KEYS){if(options.containsKey(key)){supplied++;}}
		require(supplied==0 || supplied==RESOURCE_KEYS.length,
			"Saved family options require "+RESOURCE_KEY+", "+RESOURCE_PIN_KEY+" and "+CONFIG_KEY+" together");
		if(supplied>0){DigestSuffix.requireSuffix(options.get(RESOURCE_PIN_KEY), RESOURCE_PIN_KEY);}
	}

	/**
	 * Gene assignment must have its chosen backend's inputs; absence never falls back to exhaustive.
	 *
	 * Cascade assignment requires its complete saved-resource declaration.
	 */
	public static void validateForAssignment(final Map<String, String> options){
		validateOptions(options);
		require(!enabled(options) || options.containsKey(RESOURCE_KEY),
			"Cascade assignment requires "+RESOURCE_KEY+", "+RESOURCE_PIN_KEY+" and "+CONFIG_KEY+
			"; use "+MODE_KEY+"="+EXHAUSTIVE_MODE+" for the legacy backend");
	}

	/**
	 * Loads the same structural package and fixed policy used by the accepted comparator.
	 *
	 * Binds the package to the caller's HBM library.
	 */
	public static MagQCWholeGeneAssigner load(final ProteinFamilyAssigner hbm,
			final Map<String, String> options, final int threads) throws IOException{
		validateForAssignment(options);
		require(enabled(options) && hbm!=null && threads>0, "Cascade assignment needs the existing HBM library and workers");
		final String hbmBandFraction=options.get("hbmband");
		final String hbmDenseFamilies=readHbmDenseFamilies(options, "hbmdensefamilies");
		try{
			return load(hbm, Paths.get(shared.Resources.findOrThrow(need(options, RESOURCE_KEY))), need(options, RESOURCE_PIN_KEY),
				Paths.get(shared.Resources.findOrThrow(need(options, CONFIG_KEY))), threads, hbmBandFraction, hbmDenseFamilies);
		}catch(IOException e){
			throw e;
		}catch(RuntimeException e){
			throw e;
		}catch(Exception e){
			throw new IOException("Could not construct the saved whole-gene assignment index", e);
		}
	}

	private static MagQCWholeGeneAssigner load(final ProteinFamilyAssigner hbm, final Path resource,
			final String resourcePin, final Path configPath, final int threads, final String hbmBandFraction,
			final String hbmDenseFamilies) throws Exception{
		final DDLFamilySearch.StructuralInputs tracked=new DDLFamilySearch.StructuralInputs();
		tracked.track(configPath);
		final Settings settings=new Settings(configPath);
		final Path configBase=configPath.toAbsolutePath().getParent();
		final double effectiveHbmBandFraction=parseHbmBand(hbmBandFraction, settings.hbmBandFraction);
		final HbmDenseFamilies effectiveHbmDenseFamilies=hbmDenseFamilies==null ? settings.hbmDenseFamilies :
			HbmDenseFamilies.make(hbmDenseFamilies, configBase);
		require(settings.hbmPin.equals(hbm.modelPin()) && settings.identityPin.equals(hbm.identityPin()),
			"Cascade settings and the caller must use the same HBM package and permanent family identities");
		tracked.track(Paths.get(need(settings.controls, "blacklist")));
		tracked.track(Paths.get(need(settings.controls, "scalarbounds")));
		final SavedProfiles payload=readResource(resource, resourcePin, settings.recipe(), hbm, settings.members, threads, tracked);
		final FamilyReferenceLoader.Loaded families=payload.families;
		final FamilyReferenceLoader.StructuralMetadata metadata=payload.metadata;
		final DDLPentamerBlacklist blacklist=FamilyBlacklistBinding.load(settings.controls, FamilyCalibration.VerificationMode.STRUCTURAL);
		final FamilyTailCascade.ScalarBounds bounds=FamilyTailCascade.combinedBounds(settings.controls, FamilyCalibration.VerificationMode.STRUCTURAL);
		final FamilyAlignmentMetric metric=FamilyAlignmentMetric.LEGACY;
		final HashMap<String, String> resident=new HashMap<String, String>(settings.controls);
		for(String key:RESOLVED_KEYS){resident.remove(key);}
		final FamilyTailCascade.PreparedBinding prepared=new FamilyTailCascade.PreparedBinding(resident, bounds, metric.scoring, blacklist, tracked);
		final FamilyTailCascade.FixedOrdinaryPolicy policy=new FamilyTailCascade.FixedOrdinaryPolicy(
			metric, settings.identityLower, settings.scoreRatio, settings.positive, settings.strictRatio);
		// These bounds validate representable queries; they do not enter ranking arithmetic.
		final FamilyTailCascade.FixedClassifier classifier=FamilyTailCascade.loadStructural(prepared, threads,
			families, metadata, policy, 1, MAX_QUERY_AA, settings.ranking);
		final LengthBounds lengths=settings.lengthFilter ? new LengthBounds(hbm.familyCount(),
			settings.lengthSd, settings.lengthLeeway, settings.lengthFraction) : null;
		if(lengths!=null){
			for(FamilyReference family:families.all){if(family.members>0){
				lengths.setStatistics(family.rank, metadata.lengthMeans[family.rank], metadata.lengthSampleSds[family.rank]);
			}}
		}
		final MetricBounds metrics=new MetricBounds(metadata, settings);
		final MagQCCompositionCosine cosine=compositionCosine(classifier, metadata, settings.metricCosineWeight);
		final MagQCCandidateRejector rejectNet=MagQCCandidateRejector.load(settings.rejectNet, metadata, families, tracked);
		final MagQCPivotWeights pivot=MagQCPivotWeights.load(settings.pivotWeights, metadata);
		final MagQCWholeGeneAssigner loaded=new MagQCWholeGeneAssigner(hbm, classifier, settings, lengths,
			metrics, cosine, rejectNet, pivot, effectiveHbmBandFraction,
			effectiveHbmDenseFamilies, resourcePin, DigestSuffix.file(configPath.toString()), tracked);
		loaded.verify();
		return loaded;
	}

	/**
	 * Shared by product loading and the comparison driver; no original member payload is opened.
	 *
	 * Validates the completion marker, payload digests, recipe, and HBM roster.
	 * The original member paths are provenance in the saved recipe.
	 */
	static SavedProfiles readResource(final Path resource, final String expectedIdentityPin,
			final Map<String, String> expectedRecipe, final ProteinFamilyAssigner hbm, final long members,
			final int threads, final DDLFamilySearch.StructuralInputs tracked) throws Exception{
		require(resource!=null && expectedRecipe!=null && hbm!=null && members>0 && threads>0 && tracked!=null,
			"Saved resource loading needs an explicit recipe, HBM identity and source tracker");
		for(String name:RESOURCE_FILES){
			tracked.track(Paths.get(shared.Resources.findOrThrow(resource.resolve(name).toString())));
		}
		if(expectedIdentityPin!=null){
			require(DigestSuffix.file(resource.resolve("identity.tsv").toString()).equals(expectedIdentityPin),
				"Saved family identity table differs from the declared resource pin");
		}
		final java.util.ArrayList<byte[]> completion=ByteFile.toLines(resource.resolve("PASS").toString());
		require(completion.size()==1 && Arrays.equals(completion.get(0),
			"FAMILY_STRUCTURAL_RESOURCE_COMPLETE".getBytes(StandardCharsets.US_ASCII)), "Saved family resource is incomplete");
		final java.util.ArrayList<byte[]> identities=ByteFile.toLines(resource.resolve("identity.tsv").toString());
		require(identities.size()==PAYLOAD_FILES.length, "Saved family identity table must cover exactly its three payload files");
		for(int i=0; i<PAYLOAD_FILES.length; i++){
			final String name=PAYLOAD_FILES[i];
			require(Arrays.equals(identities.get(i), (DigestSuffix.file(resource.resolve(name).toString())+"\t"+name).getBytes(StandardCharsets.US_ASCII)),
				"Saved family payload changed: "+name);
		}
		final TreeMap<String, String> recipe=readRecipe(resource.resolve("recipe.txt"));
		final TreeMap<String, String> expected=new TreeMap<String, String>(expectedRecipe);
		// Relocating an auxiliary file changes no recipe when its recorded content pin still matches.
		for(String key:new String[]{"blacklist", "scalarbounds"}){recipe.remove(key); expected.remove(key);}
		require(recipe.equals(expected), "Saved family preparation differs from the requested assignment settings");
		final FamilyReferenceLoader.Loaded families=FamilyReferenceLoader.loadStructural(
			resource.resolve("families.tsv.gz").toString(), threads, hbm.familyCount());
		require(families.all.length==hbm.familyCount() && families.members==members,
			"Saved family roster and population must match the complete assignment package");
		final FamilyReferenceLoader.StructuralMetadata metadata=new FamilyReferenceLoader.StructuralMetadata(
			families, resource.resolve("member_metadata.tsv").toString());
		require(metadata.keyLayout==ddl.DDLKeyLayout.forBits(Integer.parseInt(recipe.getOrDefault("keybits", "16"))),
			"Saved member metadata must describe the same key layout as its preparation recipe");
		for(FamilyReference family:families.all){
			require(family.id.equals(Integer.toString(hbm.familyId(family.rank))) &&
				(family.members==0 || Arrays.equals(family.consensus.enc, hbm.library().refs[family.rank])),
				"Saved family identity or consensus differs from the HBM roster: "+family.id);
		}
		tracked.verify();
		return new SavedProfiles(families, metadata);
	}
	static final class SavedProfiles{
		SavedProfiles(final FamilyReferenceLoader.Loaded families_, final FamilyReferenceLoader.StructuralMetadata metadata_){
			families=families_; metadata=metadata_;
		}
		final FamilyReferenceLoader.Loaded families;
		final FamilyReferenceLoader.StructuralMetadata metadata;
	}

	private MagQCWholeGeneAssigner(final ProteinFamilyAssigner hbm, final FamilyTailCascade.FixedClassifier fixed,
			final Settings settings, final LengthBounds lengths, final MetricBounds metrics, final MagQCCompositionCosine cosine,
			final MagQCCandidateRejector rejectNet, final MagQCPivotWeights pivot,
			final double hbmBandFraction, final HbmDenseFamilies hbmDenseFamilies_, final String resourcePin_,
			final String configPin_, final DDLFamilySearch.StructuralInputs tracked_) throws IOException{
		hbmDenseFamilies=hbmDenseFamilies_;
		binding=new Binding(fixed, hbm.library().familyIds, hbm.library().refs,
			hbm.library().gate.withBand(hbmBandFraction, hbmDenseFamilies.mask(hbm.library().familyIds, tracked_)),
			settings.patience, settings.hitRatio, lengths, metrics, settings.extension, cosine, rejectNet, pivot, settings.hbmOnly);
		resourcePin=resourcePin_; configPin=configPin_; tracked=tracked_;
	}

	/** Creates a worker for production assignment. Give each calling thread its own worker. */
	public Worker newWorker(){return binding.newProductionWorker();}
	/** Reports whether the configured cascade requires query composition measurements. */
	boolean needsQueryMetrics(){return binding.rejectNet!=null || binding.cosine!=null || binding.metrics!=null && binding.metrics.enabled() ||
		binding.pivot!=null && binding.pivot.needsQueryMetrics();}

	/** Weight zero preserves the old resource contract without inspecting extra metadata or allocating transforms. */
	static MagQCCompositionCosine compositionCosine(final FamilyTailCascade.FixedClassifier fixed,
			final FamilyReferenceLoader.StructuralMetadata metadata, final double weight){
		require(Double.isFinite(weight) && weight>=0, "metriccosineweight must be finite and nonnegative");
		if(weight==0){return null;}
		require(fixed!=null && metadata!=null, "Enabled composition cosine requires measured saved-family metadata");
		final int n=metadata.lengthMeans.length;
		final double[][] vectors=new double[n][]; final boolean[] live=new boolean[n];
		for(int ordinal=0; ordinal<fixed.familyCount(); ordinal++){
			final int rank=fixed.familyRankAt(ordinal);
			require(rank>=0 && rank<n && !live[rank], "Composition rows require a unique physical family-rank join");
			if(fixed.familyMembersAt(ordinal)==0){continue;}
			require(metadata.hasDimers[rank], "Composition cosine requires measured HH/CAGA for every live family: "+rank);
			live[rank]=true; vectors[rank]=fixed.familyCombined25At(ordinal);
		}
		return new MagQCCompositionCosine(vectors, live, metadata.lengthMeans, metadata.gcMeans, metadata.hhMeans,
			metadata.cagaMeans, metadata.hasGc, weight);
	}
	public int familyCount(){return binding.familyCount();}
	boolean hbmOnly(){return binding.hbmOnly;}
	/** Rechecks the tracked inputs against the state captured when they were loaded. */
	public void verify(){
		try{
			tracked.verify();
		}catch(IOException failure){
			throw new java.io.UncheckedIOException("Saved family inputs changed or could not be verified", failure);
		}
	}
	static String[] resourceNames(){return RESOURCE_FILES.clone();}
	static Path[] auxiliaryInputs(final Map<String, String> options){
		final Path config=Paths.get(need(options, CONFIG_KEY)).toAbsolutePath();
		final HashMap<String, String> settings=readSettings(config);
		final MagQCCandidateRejector.Settings reject=MagQCCandidateRejector.take(settings, config.getParent());
		final int rejectInputs=reject==null ? 0 : 1+(reject.exempt==null ? 0 : 1)+(reject.scaler==null ? 0 : 1)+
			(reject.familyCutoffs==null ? 0 : 1);
		final Path[] inputs=new Path[2+rejectInputs]; int index=0;
		for(String key:new String[]{"blacklist", "scalarbounds"}){
			final Path input=Paths.get(need(settings, key));
			inputs[index++]=(input.isAbsolute() ? input : config.getParent().resolve(input)).normalize();
		}
		if(reject!=null){
			inputs[index++]=reject.model;
			if(reject.exempt!=null){inputs[index++]=reject.exempt;}
			if(reject.scaler!=null){inputs[index++]=reject.scaler;}
			if(reject.familyCutoffs!=null){inputs[index++]=reject.familyCutoffs;}
		}
		return inputs;
	}
	/** Appends the saved-resource identity and active assignment policy to the caller's report. */
	public void appendBindings(final ByteBuilder out){
		assert(out!=null) : "The caller report must retain the selected cascade resource and method identities";
		out.append("#family_assigner\tcascade\n#family_resource_sha80\t").append(resourcePin)
			.append("\n#family_assignment_config_sha80\t").append(configPin).nl();
		out.append("#hbm_band_fraction\t").append(Double.toString(binding.gate.bandFraction())).nl();
		out.append("#hbm_dense_families\t").append(hbmDenseFamilies.toString()).nl();
		hbmDenseFamilies.append(out, true);
		out.append("#hbm_only\t").append(binding.hbmOnly).append("\n#ordinary_gates_applied\t").append(!binding.hbmOnly).nl();
		if(binding.cosine!=null){binding.cosine.appendSummary(out, true);}
		if(binding.rejectNet!=null){binding.rejectNet.appendSummary(out, true);}
		if(binding.pivot!=null){binding.pivot.appendSummary(out, true);}
	}

	/**
	 * Whole-gene length admission indexed by physical HBM rank. Bounds can be built once from measured resident-member lengths or loaded from saved evidence.
	 *
	 * Whole-gene length bounds indexed by HBM roster rank and built from measured family lengths.
	 */
	public static final class LengthBounds{
		public LengthBounds(final int families, final double multiplier_, final double leeway_, final double fraction_){
			require(families>0 && Double.isFinite(multiplier_) && multiplier_>=0 &&
				Double.isFinite(leeway_) && leeway_>=0 && Double.isFinite(fraction_) && fraction_>=0,
				"Length bounds require a roster and nonnegative finite parameters");
			multiplier=multiplier_; leeway=leeway_; fraction=fraction_; fractionBinding=new boolean[families];
			mean=new double[families]; radius=new double[families]; sampleSd=new double[families]; Arrays.fill(mean, Double.NaN);
		}
		public void setFamily(final int rank, final byte[][] members, final long residues){
			require(rank>=0 && rank<mean.length && members!=null && Double.isNaN(mean[rank]), "Length statistics require a fresh family slot");
			if(members.length==0){require(residues==0, "An empty family must have zero residues"); return;}
			final double average=residues/(double)members.length;
			double squared=0; long observed=0;
			for(final byte[] member:members){
				require(member!=null && member.length>0, "Every assigned member needs its measured amino-acid length");
				final double delta=member.length-average;
				squared+=delta*delta; observed+=member.length;
			}
			require(observed==residues, "Measured member lengths differ from the prepared family");
			final double sd=members.length==1 ? 0 : Math.sqrt(squared/(members.length-1));
			setStatistics(rank, average, sd);
		}
		/** Retained exact doubles reproduce the same inclusive admission radius after reload. */
		public void setStatistics(final int rank, final double average, final double sd){
			require(rank>=0 && rank<mean.length && Double.isNaN(mean[rank]) &&
				Double.isFinite(average) && average>0 && Double.isFinite(sd) && sd>=0,
				"Length bounds require a fresh family slot and measured finite moments");
			final double spread=multiplier*sd, relative=fraction*average;
			fractionBinding[rank]=spread<relative;
			radius[rank]=leeway+Math.max(spread, relative);
			require(Double.isFinite(radius[rank]), "Invalid length admission radius");
			mean[rank]=average;
			sampleSd[rank]=sd;
		}
		public boolean accepts(final int rank, final int queryLength){
			assert queryLength>0 && rank>=0 && rank<mean.length && Double.isFinite(mean[rank]) :
				"Only live families with measured lengths can enter length admission";
			return Math.abs(queryLength-mean[rank])<=radius[rank];
		}
		public int fractionBindingFamilies(){
			int count=0; for(boolean binding:fractionBinding){if(binding){count++;}}return count;
		}
		private final double multiplier, leeway, fraction;
		private final boolean[] fractionBinding;
		final double[] mean, radius, sampleSd;
	}

	/** Whole-gene GC/HH/CAGA admission and ranking statistics indexed by physical HBM rank. */
	public static final class MetricBounds{
		MetricBounds(final FamilyReferenceLoader.StructuralMetadata metadata, final Settings settings){
			this(metadata, settings.gcFilter, settings.gcSd, settings.gcLeeway, settings.gcFraction,
				settings.hhFilter, settings.hhSd, settings.hhLeeway, settings.hhFraction,
				settings.cagaFilter, settings.cagaSd, settings.cagaLeeway, settings.cagaFraction,
				settings.metricRankWeight);
		}
		public MetricBounds(final FamilyReferenceLoader.StructuralMetadata metadata,
				final boolean gcFilter, final double gcSd, final double gcLeeway, final double gcFraction,
				final boolean hhFilter, final double hhSd, final double hhLeeway, final double hhFraction,
				final boolean cagaFilter, final double cagaSd, final double cagaLeeway, final double cagaFraction,
				final double metricRankWeight){
			require(metadata!=null, "Metric bounds require saved structural metadata");
			length=new Standardized("length", metadata.lengthMeans, metadata.lengthSampleSds, null,
				metricRankWeight>0, metricRankWeight);
			gc=gcFilter || metricRankWeight>0 ? new Standardized("gc", metadata.gcMeans,
				metadata.gcSampleSds, metadata.hasGc, gcFilter, metricRankWeight) : null;
			hh=hhFilter || metricRankWeight>0 ? new Standardized("hh", metadata.hhMeans,
				metadata.hhSampleSds, metadata.hasDimers, hhFilter, metricRankWeight) : null;
			caga=cagaFilter || metricRankWeight>0 ? new Standardized("caga", metadata.cagaMeans,
				metadata.cagaSampleSds, metadata.hasDimers, cagaFilter, metricRankWeight) : null;
			if(gcFilter){gc.configure(gcSd, gcLeeway, gcFraction);}
			if(hhFilter){hh.configure(hhSd, hhLeeway, hhFraction);}
			if(cagaFilter){caga.configure(cagaSd, cagaLeeway, cagaFraction);}
			enabled=gcFilter || hhFilter || cagaFilter || metricRankWeight>0;
			ranking=metricRankWeight>0;
		}
		boolean enabled(){return enabled;}
		boolean ranking(){return ranking;}
		boolean accepts(final int rank, final QueryMetrics query){
			require(query!=null, "GC/HH/CAGA filters require caller gene metrics");
			return (gc==null || !gc.filter || !query.hasGc || gc.accepts(rank, query.gc)) &&
				(hh==null || !hh.filter || hh.accepts(rank, query.hh)) &&
				(caga==null || !caga.filter || caga.accepts(rank, query.caga));
		}
		double rankPenalty(final int rank, final int queryLength, final QueryMetrics query){
			if(!ranking){return 0;}
			require(query!=null, "Metric ranking requires caller gene metrics");
			double penalty=length.rankPenalty(rank, queryLength);
			if(query.hasGc && gc!=null){penalty+=gc.rankPenalty(rank, query.gc);}
			if(hh!=null){penalty+=hh.rankPenalty(rank, query.hh);}
			if(caga!=null){penalty+=caga.rankPenalty(rank, query.caga);}
			return penalty;
		}
		private static final class Standardized{
			Standardized(final String name_, final double[] means_, final double[] sds_,
					final boolean[] present_, final boolean filter_, final double weight_){
				name=name_; means=means_; sds=sds_; present=present_; filter=filter_; weight=weight_;
				require(name!=null && means!=null && sds!=null && means.length==sds.length &&
					(present==null || present.length==means.length) && Double.isFinite(weight) && weight>=0,
					"Metric ranking needs aligned family moments: "+name);
			}
			void configure(final double multiplier_, final double leeway_, final double fraction_){
				require(Double.isFinite(multiplier_) && multiplier_>=0 && Double.isFinite(leeway_) && leeway_>=0 &&
					Double.isFinite(fraction_) && fraction_>=0, "Metric filter values must be finite and nonnegative: "+name);
				multiplier=multiplier_; leeway=leeway_; fraction=fraction_;
			}
			boolean accepts(final int rank, final double query){
				return !available(rank) || Math.abs(query-means[rank])<=
					leeway+Math.max(multiplier*sds[rank], fraction*Math.abs(means[rank]));
			}
			double rankPenalty(final int rank, final double query){
				if(!available(rank)){return 0;}
				final double scale=Math.max(sds[rank], EPSILON);
				return weight*Math.abs(query-means[rank])/scale;
			}
			boolean available(final int rank){
				require(rank>=0 && rank<means.length, "Metric rank lies outside the family roster: "+name);
				return present==null || present[rank];
			}
			private static final double EPSILON=1e-12;
			private final String name;
			private final double[] means, sds;
			private final boolean[] present;
			private final boolean filter;
			private final double weight;
			private double multiplier, leeway, fraction;
		}
		private final Standardized length, gc, hh, caga;
		private final boolean enabled, ranking;
	}

	/**
	 * Immutable per-query nucleotide moments that accompany the exact retained raw translation.
	 *
	 * Immutable measurements for the nucleotide sequence that produced the query translation.
	 */
	public static final class QueryMetrics{
		public QueryMetrics(final boolean hasGc_, final double gc_, final double hh_, final double caga_){
			require(!hasGc_ || Double.isFinite(gc_) && gc_>=0 && gc_<=1, "Query GC must be absent or a bounded fraction");
			require(Double.isFinite(hh_) && hh_>=0 && hh_<=1 && Double.isFinite(caga_) && caga_>=0 && caga_<=1,
				"Query HH/CAGA must be bounded fractions");
			hasGc=hasGc_; gc=gc_; hh=hh_; caga=caga_;
		}
		public final boolean hasGc;
		public final double gc, hh, caga;
	}

	/**
	 * Maps runtime live ordinals to the unchanged HBM roster by permanent numeric family ID.
	 * Callers retain all model objects unchanged until every worker has joined.
	 *
	 * Maps fixed-classifier ordinals to HBM roster ranks by permanent family ID.
	 * The constructor checks that both views agree on ranks and consensus bytes.
	 * It retains the classifier, gate, and bounds by reference. Callers must keep
	 * those model objects unchanged until all workers using them have finished.
	 */
	public static final class Binding{
		public Binding(final FamilyTailCascade.FixedClassifier fixed_, final ProteinFamilyAssigner hbm){
			this(fixed_, hbm, 0);
		}
		public Binding(final FamilyTailCascade.FixedClassifier fixed_, final ProteinFamilyAssigner hbm, final int patience_){
			this(fixed_, hbm, patience_, FamilyAssignment.NO_HIT_RATIO);
		}
		private Binding(final FamilyTailCascade.FixedClassifier fixed_, final ProteinFamilyAssigner hbm, final int patience_, final double minHitRatio_){
			this(fixed_, library(hbm).familyIds, library(hbm).refs, library(hbm).gate, patience_, minHitRatio_);
		}

		/** Explicit model components also support small real-alignment fixtures without a disk package. */
		public Binding(final FamilyTailCascade.FixedClassifier fixed_, final int[] hbmIds,
				final byte[][] hbmConsensus, final HbmCompetitiveGate gate_){
			this(fixed_, hbmIds, hbmConsensus, gate_, 0);
		}
		public Binding(final FamilyTailCascade.FixedClassifier fixed_, final int[] hbmIds,
				final byte[][] hbmConsensus, final HbmCompetitiveGate gate_, final int patience_){
			this(fixed_, hbmIds, hbmConsensus, gate_, patience_, FamilyAssignment.NO_HIT_RATIO);
		}
		public Binding(final FamilyTailCascade.FixedClassifier fixed_, final int[] hbmIds,
				final byte[][] hbmConsensus, final HbmCompetitiveGate gate_, final int patience_, final double minHitRatio_){
			this(fixed_, hbmIds, hbmConsensus, gate_, patience_, minHitRatio_, null);
		}
		public Binding(final FamilyTailCascade.FixedClassifier fixed_, final int[] hbmIds,
				final byte[][] hbmConsensus, final HbmCompetitiveGate gate_, final int patience_, final double minHitRatio_, final LengthBounds lengths_){
			this(fixed_, hbmIds, hbmConsensus, gate_, patience_, minHitRatio_, lengths_, FamilyAssignment.PatienceExtension.OFF);
		}
		public Binding(final FamilyTailCascade.FixedClassifier fixed_, final int[] hbmIds,
				final byte[][] hbmConsensus, final HbmCompetitiveGate gate_, final int patience_, final double minHitRatio_,
				final LengthBounds lengths_, final FamilyAssignment.PatienceExtension patienceExtension_){
			this(fixed_, hbmIds, hbmConsensus, gate_, patience_, minHitRatio_, lengths_, null, patienceExtension_);
		}
		public Binding(final FamilyTailCascade.FixedClassifier fixed_, final int[] hbmIds,
				final byte[][] hbmConsensus, final HbmCompetitiveGate gate_, final int patience_, final double minHitRatio_,
				final LengthBounds lengths_, final MetricBounds metrics_, final FamilyAssignment.PatienceExtension patienceExtension_){
			this(fixed_, hbmIds, hbmConsensus, gate_, patience_, minHitRatio_, lengths_, metrics_, patienceExtension_, null);
		}
		public Binding(final FamilyTailCascade.FixedClassifier fixed_, final int[] hbmIds,
				final byte[][] hbmConsensus, final HbmCompetitiveGate gate_, final int patience_, final double minHitRatio_,
				final LengthBounds lengths_, final MetricBounds metrics_, final FamilyAssignment.PatienceExtension patienceExtension_,
				final MagQCCompositionCosine cosine_){
			this(fixed_, hbmIds, hbmConsensus, gate_, patience_, minHitRatio_, lengths_, metrics_, patienceExtension_, cosine_, null);
		}
		Binding(final FamilyTailCascade.FixedClassifier fixed_, final int[] hbmIds,
				final byte[][] hbmConsensus, final HbmCompetitiveGate gate_, final int patience_, final double minHitRatio_,
				final LengthBounds lengths_, final MetricBounds metrics_, final FamilyAssignment.PatienceExtension patienceExtension_,
				final MagQCCompositionCosine cosine_, final MagQCCandidateRejector rejectNet_){
			this(fixed_, hbmIds, hbmConsensus, gate_, patience_, minHitRatio_, lengths_, metrics_, patienceExtension_, cosine_, rejectNet_, null);
		}
		public Binding(final FamilyTailCascade.FixedClassifier fixed_, final int[] hbmIds,
				final byte[][] hbmConsensus, final HbmCompetitiveGate gate_, final int patience_, final double minHitRatio_,
				final LengthBounds lengths_, final MetricBounds metrics_, final FamilyAssignment.PatienceExtension patienceExtension_,
				final MagQCCompositionCosine cosine_, final MagQCCandidateRejector rejectNet_, final MagQCPivotWeights pivot_){
			this(fixed_, hbmIds, hbmConsensus, gate_, patience_, minHitRatio_, lengths_, metrics_, patienceExtension_, cosine_, rejectNet_, pivot_, false);
		}
		public Binding(final FamilyTailCascade.FixedClassifier fixed_, final int[] hbmIds,
				final byte[][] hbmConsensus, final HbmCompetitiveGate gate_, final int patience_, final double minHitRatio_,
				final LengthBounds lengths_, final MetricBounds metrics_, final FamilyAssignment.PatienceExtension patienceExtension_,
				final MagQCCompositionCosine cosine_, final MagQCCandidateRejector rejectNet_, final MagQCPivotWeights pivot_, final boolean hbmOnly_){
			cosine=cosine_;
			rejectNet=rejectNet_;
			pivot=pivot_;
			hbmOnly=hbmOnly_;
			require(pivot==null || cosine==null && (metrics_==null || !metrics_.ranking()),
				"Pivot-component ablations are separate from composition-cosine and all-metric ranking experiments");
			require(rejectNet==null || patienceExtension_==FamilyAssignment.PatienceExtension.OFF,
				"The candidate reject net requires the fixed pre-alignment rank order");
			lengths=lengths_;
			metrics=metrics_;
			checkHitRatio(minHitRatio_); minHitRatio=minHitRatio_;
			checkPatienceExtension(patienceExtension_, patience_, minHitRatio_);
			patienceExtension=patienceExtension_;
			require(fixed_!=null && hbmIds!=null && hbmConsensus!=null && gate_!=null,
				"The fixed/HBM join requires both actual model rosters and the existing HBM gate");
			require(!hbmOnly || patience_>0 && patienceExtension_==FamilyAssignment.PatienceExtension.OFF,
				"HBM-only mode needs fixed positive patience");
			checkPatience(patience_, fixed_.shortlistCap()); patience=patience_;
			final int n=fixed_.familyCount();
			require(pivot==null || pivot.familyCount()==n, "Pivot statistics must cover the same fixed/HBM family roster");
			require(lengths==null || lengths.mean.length==n, "Length bounds must cover the same physical family roster");
			require(metrics==null || metrics.length.means.length==n, "Metric bounds must cover the same physical family roster");
			require(n>0 && hbmIds.length==n && hbmConsensus.length==n,
				"Fixed and HBM views must contain the same complete physical family population");
			fixed=fixed_; gate=gate_; familyIds=hbmIds.clone();
			fixedToHbm=new int[n]; hbmToFixed=new int[n]; Arrays.fill(hbmToFixed, -1);
			final IntHashMap byId=new IntHashMap(Math.multiplyExact(n, 2));
			for(int rank=0; rank<n; rank++){
				require(hbmIds[rank]>=0 && !byId.containsKey(hbmIds[rank]),
					"HBM permanent family IDs must be unique before joining classifier ordinals");
				byId.put(hbmIds[rank], rank);
			}
			for(int ordinal=0; ordinal<n; ordinal++){
				final String id=fixed.familyIdAt(ordinal);
				final int permanent=Integer.parseInt(id);
				require(Integer.toString(permanent).equals(id) && byId.containsKey(permanent),
					"Structural profile IDs must be canonical permanent HBM IDs: "+id);
				final int rank=byId.get(permanent);
				require(hbmToFixed[rank]<0 && fixed.familyRankAt(ordinal)==rank,
					"The fixed experiment preserves HBM roster ranks, not merely the set of names");
				require(!fixed.familyCalibrationAvailableAt(ordinal),
					"Whole-gene structure must not be mislabeled as fitted per-family calibration");
				require(Arrays.equals(fixed.familyConsensusAt(ordinal).enc, hbmConsensus[rank]),
					"Ordinary and HBM scoring must use the same unchanged consensus at rank "+rank);
				fixedToHbm[ordinal]=rank; hbmToFixed[rank]=ordinal;
			}
		}

		public Worker newWorker(){return new Worker(this);}
		/**
		 * Timed comparison can retain baseline labels without counterfactual re-alignment.
		 *
		 * This factory enables timing. Its flag controls optional baseline-family remeasurement.
		 */
		public Worker newComparisonWorker(final boolean baselineDiagnostics){return new Worker(this, baselineDiagnostics, true);}
		public Worker newProductionWorker(){return new Worker(this, false, false);}
		public int familyCount(){return familyIds.length;}
		/** Detached roster for input-identity validation; callers cannot mutate the bound model. */
		public int[] familyIds(){return familyIds.clone();}
		public int permanentId(final int rank){checkRank(rank); return familyIds[rank];}
		private void checkRank(final int rank){
			require(rank>=0 && rank<familyIds.length, "HBM rank lies outside the fixed comparison roster");
		}
		private static HbmCompetitiveAssign.Library library(final ProteinFamilyAssigner hbm){
			require(hbm!=null, "Comparison must borrow the actual loaded HBM library");
			return hbm.library();
		}
		private final FamilyTailCascade.FixedClassifier fixed;
		private final HbmCompetitiveGate gate;
		private final int patience;
		private final double minHitRatio;
		private final LengthBounds lengths;
		private final MetricBounds metrics;
		private final MagQCCompositionCosine cosine;
		private final MagQCCandidateRejector rejectNet;
		private final MagQCPivotWeights pivot;
		private final boolean hbmOnly;
		private final FamilyAssignment.PatienceExtension patienceExtension;
		private final int[] familyIds, fixedToHbm, hbmToFixed;
	}

	/*--------------------------------------------------------------*/
	/*----------------          Query Worker        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Single-threaded scratch. All counters refer to this query, not a historical model fit.
	 *
	 * Single-threaded worker with scratch and counters reused for one query at a time.
	 */
	public static final class Worker implements FamilyAssignment.ScoredAcceptance, FamilyAssignment.LengthAdmission, FamilyAssignment.RankAdmission{
		private Worker(final Binding binding_){this(binding_, true, true);}
		private Worker(final Binding binding_, final boolean diagnostics, final boolean timing){
			require(binding_!=null, "A worker requires the validated permanent-ID join");
			binding=binding_; fixed=binding.fixed.newWorker();
			compositionQuery=binding.cosine==null ? null : new MagQCCompositionCosine.Query();
			rejectNet=binding.rejectNet==null ? null : binding.rejectNet.newWorker();
			productionHbm=new HbmCompetitiveGate.Scratch(binding.familyCount(), 1);
			diagnosticHbm=diagnostics ? new HbmCompetitiveGate.Scratch(binding.familyCount(), 1) : null;
			ordinaryDiagnostic=diagnostics ? binding.fixed.policy.metric.newWorker() : null;
			cpu=timing ? ManagementFactory.getThreadMXBean() : null;
			require(cpu==null || cpu.isCurrentThreadCpuTimeSupported() && cpu.isThreadCpuTimeEnabled(),
				"Separate production/diagnostic CPU accounting requires enabled thread CPU time");
		}

		/**
		 * Reuses the same selection without baseline rescoring.
		 * {@link Binding#newProductionWorker()} constructs workers with query timing disabled.
		 *
		 * This overload uses no composition measurements.
		 */
		public int assign(final String queryId, final byte[] raw){
			return assign(queryId, raw, null);
		}

		/**
		 * Product entry with caller-side GC/HH/CAGA, used by metric filters and ranking.
		 *
		 * Returns the winning HBM rank or -1. Query timing follows the worker configuration.
		 */
		public int assign(final String queryId, final byte[] raw, final QueryMetrics metrics){
			compare(queryId, raw, metrics, -1, assignmentResult); return assignmentResult.winnerRank;
		}

		/** Exact shared member-sketch hits for one retained HBM family rank; diagnostic only. */
		public int sharedHits(final byte[] raw, final int oldRank){
			require(raw!=null && oldRank>=0 && oldRank<binding.familyCount(),
				"Old-family hit diagnostics require one raw query and a validated HBM rank");
			return fixed.memberHits(raw, binding.hbmToFixed[oldRank]);
		}

		/**
		 * Raw bytes are exactly those exported at the caller's translation seam.
		 * The caller checks row identity and normalized length against both retained tables.
		 * Result is reusable and overwritten; the input bytes are never changed.
		 *
		 * The caller supplies the baseline family rank or -1.
		 */
		public void compare(final String queryId, final byte[] raw, final int oldRank, final QueryResult out){
			compare(queryId, raw, null, oldRank, out);
		}

		public void compare(final String queryId, final byte[] raw, final QueryMetrics metrics, final int oldRank, final QueryResult out){
			compare(queryId, raw, metrics, oldRank, out, null);
		}

		void compare(final String queryId, final byte[] raw, final QueryMetrics metrics, final int oldRank,
				final QueryResult out, final AdmitTrace trace_){
			require(queryId!=null && raw!=null && raw.length>0 && out!=null && !busy,
				"Comparison requires one complete query and non-overlapping worker use");
			require(binding.metrics==null || !binding.metrics.enabled() || metrics!=null,
				"Metric admission or ranking requires GC/HH/CAGA for the exact query translation");
			require(binding.cosine==null || metrics!=null, "Composition cosine requires the exact query's GC/HH/CAGA");
			require(rejectNet==null || metrics!=null, "The candidate reject net requires the exact query's GC/HH/CAGA");
			require(binding.pivot==null || !binding.pivot.needsQueryMetrics() || metrics!=null,
				"A GC pivot weight requires the exact query's metrics, including its missing-GC flag");
			require(oldRank<0 || cpu!=null, "Baseline labels require an explicitly timed comparison worker");
			require(oldRank>=-1 && oldRank<binding.familyCount(),
				"The retained baseline winner must be absent or a validated HBM roster rank");
			busy=true;
			trace=trace_;
			try{
				out.clear(); selectedHbm.clear(); candidateOrdinary=null; hbmCalls=hbmLengthRejected=0;
				compositionPrepared=false;
				lengthRemoved=metricRemoved=0; oldFamilyRemoved=false; observedOldRank=oldRank; observedMetrics=metrics;
				newOrdinaryRawScore=0; newOrdinaryIdentity=newOrdinaryRatio=0;
				final long start=cpu==null ? 0 : System.nanoTime(), startCpu=cpu==null ? 0 : cpu.getCurrentThreadCpuTime();
				fixed.assign(queryId, raw, production, this);
				out.productionCpuNanos=cpu==null ? 0 : cpu.getCurrentThreadCpuTime()-startCpu;
				out.productionElapsedNanos=cpu==null ? 0 : System.nanoTime()-start;
				if(trace!=null){
					for(int position=0; position<production.admitted; position++){
						final int ordinal=production.rankedFamilyIdAt(position);
						final int rank=binding.fixedToHbm[ordinal];
						trace.rank(ordinal, rank, binding.familyIds[rank], position, production);
					}
				}
				out.ordinaryCalls=production.alignmentCalls;
				out.lengthRemoved=lengthRemoved; out.oldFamilyRemoved=oldFamilyRemoved;
				out.metricRemoved=metricRemoved;
				out.rejectNetRemoved=production.rankRejected;
				out.visitedPastCap=production.visitedPastCap; out.visitedBelowHitRatio=production.visitedBelowHitRatio;
				out.patienceChanged=production.strictFamilyIdAtExtension>=0 &&
					production.familyId!=production.strictFamilyIdAtExtension;
				out.hbmCalls=hbmCalls; out.hbmLengthRejected=hbmLengthRejected;
				out.admitted=production.admitted; out.shortlist=production.shortlist;
				out.winnerRank=production.familyId<0 ? -1 : binding.fixedToHbm[production.familyId];
				out.winnerFamilyId=out.winnerRank<0 ? -1 : binding.familyIds[out.winnerRank];
				out.winnerShortlistPosition=production.winnerRank;
				if(out.winnerRank>=0){
					require(selectedHbm.rank==out.winnerRank,
						"Winner evidence must be captured when shared assignment selects it, before later candidates reuse scratch");
					out.newHbm.copy(selectedHbm);
					out.newOrdinaryMeasured=!binding.hbmOnly;
					out.newOrdinaryRawScore=newOrdinaryRawScore; out.newOrdinaryIdentity=newOrdinaryIdentity; out.newOrdinaryRatio=newOrdinaryRatio;
				}
				require(production.refinementCalls==hbmCalls+hbmLengthRejected,
					"Every shared refinement must align or length-reject exactly one HBM family");
				if(oldRank>=0){
					if(ordinaryDiagnostic!=null){
						observeOld(queryId, raw, oldRank, out);
					}else{
						out.oldRank=oldRank; out.oldFamilyId=binding.familyIds[oldRank];
						out.oldDiagnosticsSkipped=true; out.oldDisposition="NOT_MEASURED";
					}
				}
				require(production.familyId<0 ? out.winnerRank<0 :
					out.winnerRank==binding.fixedToHbm[production.familyId],
					"Old-family observations must not replace or mutate the production winner");
			}finally{trace=null; busy=false;}
		}

		/** Refines one candidate within the shared engine's selection budget. */
		@Override
		public boolean accept(final ProteinSequence query, final int ordinal,
				final FamilyAssignment.ModelVersion token, final FamilyAlignmentMetric.Observation observed){
			require(busy && query!=null && token instanceof FamilyReference &&
				(binding.hbmOnly ? observed==null : observed!=null && observed.measured()),
				"Refinement must use the active captured family and the declared ordinary-evidence mode");
			require(ordinal>=0 && ordinal<binding.fixedToHbm.length,
				"Shared assignment IDs are live ordinals, never unvalidated permanent family numbers");
			final int rank=binding.fixedToHbm[ordinal];
			final FamilyReference family=(FamilyReference)token;
			require(family.rank==rank && family.id.equals(binding.fixed.familyIdAt(ordinal)),
				"HBM refinement must use the same captured family");
			final int winner=binding.gate.selectOneRecorded(query.enc, rank, productionHbm);
			hbmCalls+=productionHbm.scored+productionHbm.recorded; hbmLengthRejected+=productionHbm.lengthRejected;
			if(winner>=0){candidateOrdinary=observed;}
			return winner>=0;
		}

		@Override
		public int patience(){return binding.patience;}
		@Override
		public boolean hbmOnly(){return binding.hbmOnly;}
		@Override
		public double minHitRatio(){return binding.minHitRatio;}
		@Override
		public FamilyAssignment.PatienceExtension patienceExtension(){return binding.patienceExtension;}
		@Override
		public FamilyAssignment.RankAdmission rankAdmission(){return rejectNet==null ? null : this;}
		@Override
		public boolean reject(final int familyOrdinal, final int queryLength, final int admittedRank,
				final double hits, final double topHits, final double cosine, final double pivot){
			return rejectNet.rejects(binding.fixedToHbm[familyOrdinal], queryLength, observedMetrics,
				admittedRank, hits, topHits, cosine, pivot);
		}
		@Override
		public FamilyAssignment.LengthAdmission lengthAdmission(){
			return trace==null && binding.cosine==null && binding.lengths==null && binding.pivot==null &&
				(binding.metrics==null || !binding.metrics.enabled()) ? null : this;
		}
		@Override
		public boolean admit(final int familyOrdinal, final int queryLength){
			if(binding.cosine!=null && !compositionPrepared){
				binding.cosine.prepare(queryLength, observedMetrics, compositionQuery);
				compositionLength=queryLength; compositionPrepared=true;
			}
			final int rank=binding.fixedToHbm[familyOrdinal];
			if(binding.lengths!=null && !binding.lengths.accepts(rank, queryLength)){
				lengthRemoved++;
				// Old-family identity is observed only after the admission decision.
				if(rank==observedOldRank){oldFamilyRemoved=true;}
				if(trace!=null){trace.admit(familyOrdinal, rank, binding.familyIds[rank], false, false);}
				return false;
			}
			if(binding.metrics!=null && binding.metrics.enabled() && !binding.metrics.accepts(rank, observedMetrics)){
				metricRemoved++;
				if(rank==observedOldRank){oldFamilyRemoved=true;}
				if(trace!=null){trace.admit(familyOrdinal, rank, binding.familyIds[rank], true, false);}
				return false;
			}
			if(trace!=null){trace.admit(familyOrdinal, rank, binding.familyIds[rank], true, true);}
			return true;
		}
		@Override
		public double rankPenalty(final int familyOrdinal, final int queryLength){
			return binding.metrics==null || !binding.metrics.ranking() ? 0 :
				binding.metrics.rankPenalty(binding.fixedToHbm[familyOrdinal], queryLength, observedMetrics);
		}
		@Override
		public double rankPivot(final int familyOrdinal, final int queryLength, final double hits,
				final double median, final double cosine, final double pivot){
			return binding.pivot==null ? pivot : binding.pivot.score(binding.fixedToHbm[familyOrdinal],
				queryLength, hits, median, cosine, pivot, observedMetrics);
		}
		@Override
		public double rankCosine(final int familyOrdinal, final int queryLength, final double[] query,
				final double[] reference, final double qNorm, final double rNorm){
			if(binding.cosine==null){return FamilyTailCascade.combinedCosine(query, reference, qNorm, rNorm);}
			require(busy && compositionPrepared && compositionLength==queryLength,
				"Cosine ranking follows admission of the same normalized query, after terminal-stop removal");
			return binding.cosine.cosine(binding.fixedToHbm[familyOrdinal], query, reference, qNorm, rNorm, compositionQuery);
		}
		@Override
		public int score(){
			require(busy && productionHbm.winner>=0 && productionHbm.lastRecordedRank==productionHbm.winner,
				"Shared score ordering may consume only the current eligible recorded HBM alignment");
			return productionHbm.lastRecordedScore64;
		}
		/** Copy the winning evidence now; later candidates reuse both alignment scratch objects. */
		@Override
		public void selected(){
			require(busy && (binding.hbmOnly || candidateOrdinary!=null && candidateOrdinary.measured()) && productionHbm.winner>=0,
				"Shared winner capture must immediately follow HBM acceptance");
			selectedHbm.copy(productionHbm);
			if(candidateOrdinary!=null){
				newOrdinaryRawScore=candidateOrdinary.rawScore;
				newOrdinaryIdentity=candidateOrdinary.identityPct(); newOrdinaryRatio=candidateOrdinary.blosum();
			}
		}

		/**
		 * Isolated old-family measurement; neither the production worker nor its callback is reused.
		 *
		 * Uses separate diagnostic scratch after production selection.
		 */
		private void observeOld(final String queryId, final byte[] raw, final int oldRank, final QueryResult out){
			binding.checkRank(oldRank);
			final long start=System.nanoTime(), startCpu=cpu.getCurrentThreadCpuTime();
			final int ordinal=binding.hbmToFixed[oldRank];
			out.oldRank=oldRank; out.oldFamilyId=binding.familyIds[oldRank];
			for(int rank=0; rank<production.admitted; rank++){
				if(production.rankedFamilyIdAt(rank)==ordinal){out.oldAdmittedRank=rank; break;}
			}
			if(out.oldFamilyRemoved){
				out.oldDisposition="FAMILY_LENGTH_REJECT";
			}else if(out.oldAdmittedRank<0){
				out.oldDisposition="NOT_HIT_ADMITTED";
			}else{
				final int shortlistRank=production.shortlistRankOfAdmittedRank(out.oldAdmittedRank);
				out.oldDisposition=shortlistRank==FamilyAssignment.Result.REJECTED_BEFORE_SHORTLIST ? "REJECT_NET" :
					shortlistRank<0 ? "OUTSIDE_STRICT_CAP" : production.rankedOutcomeAt(shortlistRank).name();
			}
			final FamilyAssignment.Outcome extended=production.extendedOutcomeForFamilyId(ordinal);
			if(extended!=null){out.oldDisposition="PATIENCE_EXTENSION_"+extended.name();}
			final ProteinSequence query=new ProteinSequence(queryId, raw);
			ordinaryDiagnostic.measure(query, binding.fixed.familyConsensusAt(ordinal),
				ProteinSearcher.selfScore(query), ordinaryObservation);
			out.oldOrdinaryState=ordinaryObservation.state;
			if(ordinaryObservation.measured()){
				out.oldOrdinaryIdentity=ordinaryObservation.identityPct();
				out.oldOrdinaryRatio=ordinaryObservation.blosum();
				out.oldOrdinaryRawScore=ordinaryObservation.rawScore;
			}
			out.oldHbmPass=binding.gate.selectOneRecorded(query.enc, oldRank, diagnosticHbm)>=0;
			out.oldHbmCalls=diagnosticHbm.scored+diagnosticHbm.recorded;
			out.oldHbmLengthRejected=diagnosticHbm.lengthRejected;
			out.oldHbm.copy(diagnosticHbm);
			if(out.oldHbmPass){
				out.oldHbmIdentity=diagnosticHbm.metrics.identity;
				out.oldHbmCoverage=diagnosticHbm.metrics.coverage;
			}
			out.diagnosticCpuNanos=cpu.getCurrentThreadCpuTime()-startCpu;
			out.diagnosticElapsedNanos=System.nanoTime()-start;
		}

		private final Binding binding;
		private int lengthRemoved, metricRemoved, observedOldRank;
		private QueryMetrics observedMetrics;
		private final MagQCCandidateRejector.Worker rejectNet;
		private final MagQCCompositionCosine.Query compositionQuery;
		private boolean compositionPrepared;
		private int compositionLength;
		private AdmitTrace trace;
		private boolean oldFamilyRemoved;
		private final FamilyTailCascade.FixedWorker fixed;
		private final FamilyAssignment.Result production=new FamilyAssignment.Result(false, false, false, true);
		private final HbmCompetitiveGate.Scratch productionHbm, diagnosticHbm;
		private final AlignmentEvidence selectedHbm=new AlignmentEvidence();
		private FamilyAlignmentMetric.Observation candidateOrdinary;
		private final FamilyAlignmentMetric.Worker ordinaryDiagnostic;
		private final FamilyAlignmentMetric.Observation ordinaryObservation=new FamilyAlignmentMetric.Observation();
		private final ThreadMXBean cpu;
		private final QueryResult assignmentResult=new QueryResult();
		private int hbmCalls, hbmLengthRejected;
		private int newOrdinaryRawScore;
		private double newOrdinaryIdentity, newOrdinaryRatio;
		private boolean busy;
	}

	/** Optional comparison trace. The active worker owns the query key and batch buffer. */
	static final class AdmitTrace{
		AdmitTrace(final FamilyReferenceLoader.StructuralMetadata metadata_){
			require(metadata_!=null, "Admission traces require saved family metadata");
			metadata=metadata_;
		}

		void begin(final ByteBuilder out_, final LineParser1 rawParser, final int length_, final QueryMetrics metrics_){
			out=out_; length=length_; metrics=metrics_;
			key.clear();
			for(int field=0; field<2; field++){
				rawParser.setBounds(field);
				key.append(rawParser.line(), rawParser.a(), rawParser.b()-rawParser.a()).tab();
			}
			queryValues.clear().append(length).tab();
			if(metrics==null){
				queryValues.append("NA\tNA\tNA\t");
			}else{
				queryValues.append(metrics.hasGc ? Double.toString(metrics.gc) : "NA").tab()
					.append(Double.toString(metrics.hh)).tab().append(Double.toString(metrics.caga)).tab();
			}
		}

		void admit(final int ordinal, final int rank, final int id, final boolean lengthPass, final boolean metricPass){
			admissionRows++;
			prefix("admit", ordinal, rank, id, -1);
			out.append(lengthPass ? 1 : 0).tab();
			if(!lengthPass){
				out.append("NA\tlength");
			}else{
				out.append(metricPass ? 1 : 0).tab().append(metricPass ? "none" : "metric");
			}
			out.append("\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA").nl();
		}

		void rank(final int ordinal, final int rank, final int id, final int position, final FamilyAssignment.Result result){
			rankRows++;
			prefix("rank", ordinal, rank, id, position);
			out.append("1\t1\tnone\t")
				.append(Double.toString(result.rankedHitsAt(position))).tab()
				.append(Double.toString(result.rankedScoreAt(position))).tab()
				.append(Double.toString(result.rankedPivotScoreAt(position))).tab()
				.append(Double.toString(result.rankedCosineAt(position))).tab()
				.append(Double.toString(result.rankedDiagonalScoreAt(position))).tab()
				.append(result.rankedDiagonalMatchesAt(position)).tab()
				.append(result.rankedDiagonalCountY1At(position)).tab()
				.append(result.rankedDiagonalCountY3At(position)).tab()
				.append(result.rankedDiagonalCountY6At(position)).tab()
				.append(result.rankedDiagonalFilterHitsAt(position)).nl();
		}

		private void prefix(final String record, final int ordinal, final int rank, final int id, final int position){
			out.append(key).append(record).tab().append(rank).tab().append(id).tab();
			if(position<0){out.append("NA");}else{out.append(position);}
			out.tab().append(ordinal).tab().append(queryValues);
			delta(length, metadata.lengthMeans[rank], metadata.lengthSampleSds[rank]);
			if(metrics!=null && metrics.hasGc && metadata.hasGc[rank]){
				delta(metrics.gc, metadata.gcMeans[rank], metadata.gcSampleSds[rank]);
			}else{out.append("NA").tab();}
			if(metrics!=null && metadata.hasDimers[rank]){
				delta(metrics.hh, metadata.hhMeans[rank], metadata.hhSampleSds[rank]);
				delta(metrics.caga, metadata.cagaMeans[rank], metadata.cagaSampleSds[rank]);
			}else{out.append("NA\tNA\t");}
		}

		private void delta(final double query, final double mean, final double sd){
			out.append(Double.toString(MagQCCandidateRejector.standardized(query, mean, sd))).tab();
		}

		static final String HEADER="bin_id\tquery\trecord\thbm_rank\tfamily_id\tadmitted_rank\tfamily_ordinal\t"+
			"query_length\tquery_gc\tquery_hh\tquery_caga\tlength_delta\tgc_delta\thh_delta\tcaga_delta\t"+
			"length_pass\tmetric_pass\tremoved_by\thits\tscore\tpivot\tcosine\tdiagonal_score\t"+
			"diagonal_matches\tdiagonal_y1\tdiagonal_y3\tdiagonal_y6\tdiagonal_filter_hits\n";
		private final FamilyReferenceLoader.StructuralMetadata metadata;
		private final ByteBuilder key=new ByteBuilder(), queryValues=new ByteBuilder();
		private ByteBuilder out;
		private QueryMetrics metrics;
		private int length;
		long admissionRows, rankRows;
	}

	/**
	 * Present only for an actually recorded HBM path; a length rejection has rank=-1.
	 * Query coverage uses paired core columns, not all aligned query columns.
	 *
	 * Captures a recorded HBM alignment. Rank -1 represents absent alignment
	 * evidence, including a length rejection. Query coverage counts paired core
	 * columns against the full query length.
	 */
	public static final class AlignmentEvidence{
		private void clear(){rank=-1; score64=paired=0; identity=coverageQ=coverageT=coverage=0;}
		private void copy(final HbmCompetitiveGate.Scratch source){
			require(source!=null, "Alignment evidence must come from the existing HBM scratch");
			clear(); if(source.lastRecordedRank<0){return;}
			rank=source.lastRecordedRank; score64=source.lastRecordedScore64; paired=source.lastRecordedPaired;
			identity=source.lastRecordedIdentity; coverageQ=source.lastRecordedCoverageQ;
			coverageT=source.lastRecordedCoverageT; coverage=source.lastRecordedCoverage;
		}
		private void copy(final AlignmentEvidence source){
			require(source!=null && source.rank>=0, "Selected evidence must retain a real recorded family path");
			rank=source.rank; score64=source.score64; paired=source.paired; identity=source.identity;
			coverageQ=source.coverageQ; coverageT=source.coverageT; coverage=source.coverage;
		}
		public int rank=-1, score64, paired;
		public float identity, coverageQ, coverageT, coverage;
	}

	/**
	 * Absent old winners/measurements are represented by explicit states, not numerical estimates.
	 * Worker elapsed sums are not wall makespan; thread CPU excludes shared GC/JIT work.
	 *
	 * Reusable per-query result. Rank -1 and the measurement flags mark missing
	 * winners or evidence. Production and diagnostic timings are separate.
	 * Summed per-query elapsed times measure cumulative worker time. Measure
	 * wall-clock makespan separately. CPU time covers the calling thread,
	 * excluding shared garbage collection and JIT compilation work.
	 */
	public static final class QueryResult{
		private void clear(){
			winnerRank=winnerFamilyId=winnerShortlistPosition=oldRank=oldFamilyId=oldAdmittedRank=-1;
			admitted=shortlist=ordinaryCalls=hbmCalls=hbmLengthRejected=oldHbmCalls=oldHbmLengthRejected=rejectNetRemoved=0;
			visitedPastCap=visitedBelowHitRatio=patienceChanged=false;
			oldDiagnosticsSkipped=false;
			newOrdinaryMeasured=false;
			productionCpuNanos=productionElapsedNanos=diagnosticCpuNanos=diagnosticElapsedNanos=0;
			oldDisposition="NO_BASELINE_WINNER"; oldOrdinaryState=FamilyAlignmentMetric.State.NO_ALIGNMENT;
			oldOrdinaryIdentity=oldOrdinaryRatio=0; oldOrdinaryRawScore=0;
			oldHbmPass=false; oldHbmIdentity=oldHbmCoverage=0;
			newHbm.clear(); oldHbm.clear(); newOrdinaryRawScore=0; newOrdinaryIdentity=newOrdinaryRatio=0;
		}
		public int winnerRank=-1, winnerFamilyId=-1, winnerShortlistPosition=-1;
		public int admitted, shortlist, ordinaryCalls, hbmCalls, hbmLengthRejected;
		public int lengthRemoved;
		public int metricRemoved;
		public int rejectNetRemoved;
		public boolean oldFamilyRemoved;
		public boolean oldDiagnosticsSkipped;
		public boolean visitedPastCap, visitedBelowHitRatio, patienceChanged;
		public int oldRank=-1, oldFamilyId=-1, oldAdmittedRank=-1, oldHbmCalls, oldHbmLengthRejected;
		public String oldDisposition="NO_BASELINE_WINNER";
		public FamilyAlignmentMetric.State oldOrdinaryState=FamilyAlignmentMetric.State.NO_ALIGNMENT;
		public double oldOrdinaryIdentity, oldOrdinaryRatio;
		public int oldOrdinaryRawScore;
		public boolean oldHbmPass;
		public float oldHbmIdentity, oldHbmCoverage;
		public final AlignmentEvidence newHbm=new AlignmentEvidence(), oldHbm=new AlignmentEvidence();
		public int newOrdinaryRawScore;
		public boolean newOrdinaryMeasured;
		public double newOrdinaryIdentity, newOrdinaryRatio;
		public long productionCpuNanos, productionElapsedNanos, diagnosticCpuNanos, diagnosticElapsedNanos;
	}

	static void checkPatience(final int patience, final int shortlistCap){
		require(shortlistCap>0 && patience>=0 && patience<=shortlistCap,
			"HBM patience counts subsequent ranked candidates and must be within the configured shortlist: patience="+patience+", cap="+shortlistCap);
	}
	static void checkHitRatio(final double ratio){
		require(ratio>=0 && ratio<=1, "minhitratio is a fraction of the query's best hit count and must be in [0,1]");
	}
	static void checkPatienceExtension(final FamilyAssignment.PatienceExtension extension, final int patience, final double ratio){
		require(extension!=null && (extension==FamilyAssignment.PatienceExtension.OFF ||
			patience>0 && (!extension.ratio || ratio>0)),
			"patienceextension requires positive hbmpatience and, for ratio or both, positive minhitratio");
	}

	/**
	 * Reads the existing experiment settings; original member paths are provenance, never runtime inputs.
	 *
	 * Reads saved settings and retains the original member identities in the resource recipe.
	 */
	private static final class Settings{
		Settings(final Path path){
			final HashMap<String, String> all=readSettings(path);
			MagQCCandidateRejector.configureProduction(all);
			final Path base=path.toAbsolutePath().getParent();
			hbmOnly=takeHbmOnly(all);
			hbmBandFraction=takeHbmBand(all, DEFAULT_HBM_BAND_FRACTION);
			hbmDenseFamilies=takeHbmDenseFamilies(all, "default", base);
			pivotWeights=MagQCPivotWeights.take(all);
			rejectNet=MagQCCandidateRejector.take(all, path.toAbsolutePath().getParent());
			remove(all, "hbm"); hbmPin=remove(all, "hbmsha80"); identityPin=remove(all, "hbmidentitysha80");
			remove(all, "families"); remove(all, "chunks"); remove(all, "consensus");
			familyPin=remove(all, "familiessha80"); chunkPin=remove(all, "chunkssha80"); consensusPin=remove(all, "consensussha80");
			members=Long.parseLong(remove(all, "members")); require(members>0, "Saved family population must be positive");
			for(String key:new String[]{"buckets", "batches", "maxbucketmembers", "maxbucketbytes"}){remove(all, key);}
			identityLower=Double.parseDouble(remove(all, "ordinaryidentity")); scoreRatio=Double.parseDouble(remove(all, "ordinaryratio"));
			positive=Parse.parseBoolean(remove(all, "positivescore")); strictRatio=Parse.parseBoolean(remove(all, "strictratio"));
			ranking=remove(all, "ranking");
			patience=all.containsKey("hbmpatience") ? Integer.parseInt(remove(all, "hbmpatience")) : 0;
			hitRatio=all.containsKey("minhitratio") ? Double.parseDouble(remove(all, "minhitratio")) : FamilyAssignment.NO_HIT_RATIO;
			extension=all.containsKey("patienceextension") ? FamilyAssignment.PatienceExtension.valueOf(
				remove(all, "patienceextension").toUpperCase(Locale.ROOT)) : FamilyAssignment.PatienceExtension.OFF;
			lengthFilter=all.containsKey(LENGTH_SD);
			require(lengthFilter==all.containsKey(LENGTH_LEEWAY) && lengthFilter==all.containsKey(LENGTH_FRACTION),
				"Length admission requires its SD multiplier, additive leeway and mean fraction together");
			lengthSd=lengthFilter ? Double.parseDouble(remove(all, LENGTH_SD)) : 0;
			lengthLeeway=lengthFilter ? Double.parseDouble(remove(all, LENGTH_LEEWAY)) : 0;
			lengthFraction=lengthFilter ? Double.parseDouble(remove(all, LENGTH_FRACTION)) : 0;
			require(Double.isFinite(lengthSd) && lengthSd>=0 && Double.isFinite(lengthLeeway) && lengthLeeway>=0
				&& Double.isFinite(lengthFraction) && lengthFraction>=0, "Length policy values must be finite and nonnegative");
			gcFilter=all.containsKey(GC_SD); hhFilter=all.containsKey(HH_SD); cagaFilter=all.containsKey(CAGA_SD);
			requireFilterTriple(all, gcFilter, GC_SD, GC_LEEWAY, GC_FRACTION, "GC");
			requireFilterTriple(all, hhFilter, HH_SD, HH_LEEWAY, HH_FRACTION, "HH");
			requireFilterTriple(all, cagaFilter, CAGA_SD, CAGA_LEEWAY, CAGA_FRACTION, "CAGA");
			gcSd=gcFilter ? Double.parseDouble(remove(all, GC_SD)) : 0;
			gcLeeway=gcFilter ? Double.parseDouble(remove(all, GC_LEEWAY)) : 0;
			gcFraction=gcFilter ? Double.parseDouble(remove(all, GC_FRACTION)) : 0;
			hhSd=hhFilter ? Double.parseDouble(remove(all, HH_SD)) : 0;
			hhLeeway=hhFilter ? Double.parseDouble(remove(all, HH_LEEWAY)) : 0;
			hhFraction=hhFilter ? Double.parseDouble(remove(all, HH_FRACTION)) : 0;
			cagaSd=cagaFilter ? Double.parseDouble(remove(all, CAGA_SD)) : 0;
			cagaLeeway=cagaFilter ? Double.parseDouble(remove(all, CAGA_LEEWAY)) : 0;
			cagaFraction=cagaFilter ? Double.parseDouble(remove(all, CAGA_FRACTION)) : 0;
			metricRankWeight=all.containsKey(METRIC_RANK_WEIGHT) ? Double.parseDouble(remove(all, METRIC_RANK_WEIGHT)) : 0;
			metricCosineWeight=all.containsKey(METRIC_COSINE_WEIGHT) ? Double.parseDouble(remove(all, METRIC_COSINE_WEIGHT)) : 0;
			require(pivotWeights==null || metricRankWeight==0 && metricCosineWeight==0,
				"Pivot-component ablations cannot silently combine the older all-metric or composition-cosine ranker");
			require(Double.isFinite(metricCosineWeight) && metricCosineWeight>=0, "metriccosineweight must be finite and nonnegative");
			require(Double.isFinite(gcSd) && gcSd>=0 && Double.isFinite(gcLeeway) && gcLeeway>=0 &&
				Double.isFinite(gcFraction) && gcFraction>=0 && Double.isFinite(hhSd) && hhSd>=0 &&
				Double.isFinite(hhLeeway) && hhLeeway>=0 && Double.isFinite(hhFraction) && hhFraction>=0 &&
				Double.isFinite(cagaSd) && cagaSd>=0 && Double.isFinite(cagaLeeway) && cagaLeeway>=0 &&
				Double.isFinite(cagaFraction) && cagaFraction>=0 && Double.isFinite(metricRankWeight) &&
				metricRankWeight>=0, "Metric policy values must be finite and nonnegative");
			// ProkCC owns its query population and outputs; these comparison-only fields do not select families.
			for(String key:COMPARISON_IO_KEYS){all.remove(key);}
			for(String key:new String[]{"blacklist", "scalarbounds"}){
				final Path file=Paths.get(need(all, key));
				all.put(key, shared.Resources.findOrThrow((file.isAbsolute() ? file : base.resolve(file)).normalize().toString()));
			}
			controls=all;
			normalizeWholeGeneKeyBits(controls);
			require("off".equals(need(controls, "consensuslookup")) && !Parse.parseBoolean(need(controls, "consensussuppression")),
				"Saved whole-gene assignment uses unsuppressed single sketches");
			require("hitfourth_h020_c150".equals(ranking), "Saved whole-gene assignment requires its declared ranking formula");
		}
		TreeMap<String, String> recipe(){
			final TreeMap<String, String> out=new TreeMap<String, String>(controls);
			for(String key:new String[]{"top", "ddlreject", "ddlaccept"}){out.remove(key);}
			out.put("schema", "whole_gene_member_resource_v1");
			out.put("hbm_model_sha80", hbmPin); out.put("hbm_identity_sha80", identityPin);
			out.put("family_roster_sha80", familyPin); out.put("member_chunks_sha80", chunkPin);
			out.put("consensus_sha80", consensusPin); out.put("members", Long.toString(members));
			out.put("blacklist_content_sha80", DigestSuffix.file(need(controls, "blacklist")));
			out.put("scalarbounds_content_sha80", DigestSuffix.file(need(controls, "scalarbounds")));
			return out;
		}
		final HashMap<String, String> controls;
		final String hbmPin, identityPin, familyPin, chunkPin, consensusPin, ranking;
		final long members;
		final int patience;
		final double identityLower, scoreRatio, hitRatio, lengthSd, lengthLeeway, lengthFraction;
		final double gcSd, gcLeeway, gcFraction, hhSd, hhLeeway, hhFraction, cagaSd, cagaLeeway, cagaFraction, metricRankWeight;
		final double metricCosineWeight, hbmBandFraction;
		final MagQCCandidateRejector.Settings rejectNet;
		final MagQCPivotWeights.Settings pivotWeights;
		final HbmDenseFamilies hbmDenseFamilies;
		final boolean positive, strictRatio, lengthFilter, gcFilter, hhFilter, cagaFilter, hbmOnly;
		final FamilyAssignment.PatienceExtension extension;
	}

	private static void requireFilterTriple(final HashMap<String, String> all, final boolean enabled,
			final String sd, final String leeway, final String fraction, final String name){
		require(enabled==all.containsKey(leeway) && enabled==all.containsKey(fraction),
			name+" admission requires its SD multiplier, additive leeway and mean fraction together");
	}

	private static HashMap<String, String> readSettings(final Path path){
		require(path!=null, "Family assignment settings require an existing file");
		final String resolved=shared.Resources.findOrThrow(path.toAbsolutePath().toString());
		final HashMap<String, String> all=new HashMap<String, String>();
		for(String arg:Parser.parseConfig(new String[]{"config="+resolved})){
			final int split=arg.indexOf('=');
			require(split>0 && split<arg.length()-1, "Family settings require explicit key=value fields");
			final String key=arg.substring(0, split).toLowerCase(Locale.ROOT), value=arg.substring(split+1);
			require(all.put(key, value)==null, "Repeated family assignment setting: "+key);
		}
		rejectRetiredControls(all);
		return all;
	}

	private static TreeMap<String, String> readRecipe(final Path path){
		final TreeMap<String, String> out=new TreeMap<String, String>();
		final ByteFile input=ByteFile.makeByteFile1(path.toString(), false);
		try{
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				final String text=new String(line, StandardCharsets.UTF_8); final int split=text.indexOf('=');
				require(split>0 && split<text.length()-1 && out.put(text.substring(0, split), text.substring(split+1))==null,
					"Saved family recipe needs unique nonempty key=value fields");
			}
		}finally{require(!input.close(), "Failed to close saved family recipe");}
		return out;
	}
	private static String need(final Map<String, String> options, final String key){
		final String value=options.get(key); require(value!=null && !value.isEmpty(), "Missing family assignment setting: "+key); return value;
	}
	private static String remove(final Map<String, String> options, final String key){final String value=need(options, key); options.remove(key); return value;}
	private static void require(final boolean ok, final String why){if(!ok){throw new IllegalArgumentException(why);}}

	public static final String MODE_KEY="familyassigner", RESOURCE_KEY="familyresource", RESOURCE_PIN_KEY="familyresourcesha80", CONFIG_KEY="familyassignmentconfig";
	public static final String CASCADE_MODE="cascade", EXHAUSTIVE_MODE="exhaustive", DEFAULT_MODE=CASCADE_MODE;
	private static final String LEGACY_MODE="default";
	private static final double DEFAULT_HBM_BAND_FRACTION=0.5;
	private static final int[] DEFAULT_HBM_DENSE_FAMILIES={3513, 3823, 7628};
	private static final String[] RESOURCE_KEYS={RESOURCE_KEY, RESOURCE_PIN_KEY, CONFIG_KEY};
	private static final String[] RESOURCE_FILES={"families.tsv.gz", "member_metadata.tsv", "recipe.txt", "identity.tsv", "PASS"};
	private static final String[] PAYLOAD_FILES={"families.tsv.gz", "member_metadata.tsv", "recipe.txt"};
	private static final String[] RESOLVED_KEYS={"blacklist", "scalarbounds", "scalarboundssha80", "keytiebreak", "consensussuppression"};
	//TODO: Probable bug - comparison's resultsummary alias is not removed here, so it enters Settings.recipe()
	// and rejects an otherwise matching saved resource. The qualified C020 policy omits this output-only field.
	private static final String[] COMPARISON_IO_KEYS={"captureresult", "captureresultsha80", "capturetids", "binsources", "sourcecounts",
		"baselinediagnostics", "alignmentdetails", "in", "baseline", "rawsummary", "references",
		"out", "summaryout", "expectedbins", "samplebuckets", "samplequeries", "resourcein", "resourceout", "memberstats", "t", "threads"};
	private static final String LENGTH_SD="lengthsdmultiplier", LENGTH_LEEWAY="lengthleewayaa", LENGTH_FRACTION="lengthmeanfraction";
	private static final String GC_SD="gcfiltersdmultiplier", GC_LEEWAY="gcfilterleeway", GC_FRACTION="gcfiltermeanfraction";
	private static final String HH_SD="hhfiltersdmultiplier", HH_LEEWAY="hhfilterleeway", HH_FRACTION="hhfiltermeanfraction";
	private static final String CAGA_SD="cagafiltersdmultiplier", CAGA_LEEWAY="cagafilterleeway", CAGA_FRACTION="cagafiltermeanfraction";
	private static final String METRIC_RANK_WEIGHT="metricrankweight";
	private static final String METRIC_COSINE_WEIGHT="metriccosineweight";
	private static final int MAX_QUERY_AA=Integer.MAX_VALUE-8;
	private final Binding binding;
	private final String resourcePin, configPin;
	private final HbmDenseFamilies hbmDenseFamilies;
	private final DDLFamilySearch.StructuralInputs tracked;
}
