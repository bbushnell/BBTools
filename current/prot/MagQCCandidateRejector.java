package prot;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.Map;
import java.security.MessageDigest;
import java.util.zip.GZIPInputStream;

import ddl.DDLFamilySearch;
import fileIO.ByteFile;
import map.IntHashMap;
import ml.CellNet;
import ml.CellNetParser;
import parse.LineParser1;
import prot.MagQCRejectVariantFeatures.Family;
import prot.MagQCRejectVariantFeatures.Layout;
import shared.Resources;
import structures.ByteBuilder;

/**
 * Worker-local inference for the pre-alignment filter, with explicit diagnostic policy selection.
 *
 * The policy holds the validated model and optional scaler, exemptions and
 * per-family cutoffs. Each worker owns its inference model and input buffer.
 */
public final class MagQCCandidateRejector{

	public static final int INPUTS=17;
	public static final String SCHEMA_TAG="magqc_reject_schema";
	public static final String SCHEMA="c020_pre_alignment_v1";
	static final String LAYOUT_TAG="magqc_reject_layout";
	static final String MODEL_KEY="rejectnet";
	static final String THRESHOLD_KEY="rejectnetthreshold";
	static final String EXEMPT_KEY="rejectnetexempt";
	static final String SCALER_KEY="rejectnetscaler";
	static final String FAMILY_CUTOFFS_KEY="rejectnetfamilycutoffs";
	static final String SCALER_PIN_TAG="magqc_reject_scaler_sha80";
	private static final byte[] CUTOFF_HEADER="family_id\tcutoff".getBytes(StandardCharsets.US_ASCII);
	private static final String DEFAULT_THRESHOLD="0.15499973";
	private static final String[] DEFAULT_KEYS={MODEL_KEY, SCALER_KEY, EXEMPT_KEY, FAMILY_CUTOFFS_KEY};
	private static final String[] LEGACY_FILES={"reject_expanded_20261206.bbnet", "reject_expanded_20261206.scaler.tsv",
		"reject_expanded_20261206.exempt.tsv", "reject_expanded_20261206.cutoffs.tsv"};
	private static final String[] LEGACY_PINS={"c09b527e035a3c3d0c03", "415481ce2d3cd2559514",
		"2522161210c5822c5ec7", "facfe426b87d4878868c"};
	// Final 2048/compact14 fit uses all37,468 sources; its panel check is not independent.
	//
	// This 2048/compact14 policy was fitted on all 37,468 sources. The panel check includes data used in that fit.
	private static final String[] DEFAULT_FILES={"reject_2048_key14_20261206.bbnet", "reject_2048_key14_20261206.scaler.tsv",
		"reject_2048_key14_20261206.exempt.tsv", "reject_2048_key14_20261206.cutoffs.tsv"};
	private static final String[] DEFAULT_PINS={"65ad577ade86aefada0d", "efd9e5742f18140c6998",
		"605831760beca55c0a13", "7e260fbc9d059563593e"};

	/**
	 * Supply the accepted production policy only when no explicit model or off switch was given.
	 * Diagnostic comparison callers retain take()'s explicit-policy behavior.
	 *
	 * Supplies the packaged production policy when the settings omit the model key.
	 * An explicit model or off switch takes precedence. Callers that parse settings
	 * with {@code take} can select a policy directly.
	 */
	public static void configureProduction(final Map<String, String> settings){
		configureProduction(settings, null);
	}

	/**
	 * Explicit resource directory for package loaders and the same production-policy validation.
	 *
	 * Resolves the packaged policy using the key layout and sketch width in the
	 * settings. A supplied directory provides the package files. All four assets
	 * are verified before the settings map is updated.
	 */
	public static void configureProduction(final Map<String, String> settings, final Path directory){
		require(settings!=null, "Production reject selection requires the parsed family assignment settings");
		if(settings.containsKey(MODEL_KEY)){return;}
		require(!settings.containsKey(THRESHOLD_KEY) && !settings.containsKey(EXEMPT_KEY) &&
			!settings.containsKey(SCALER_KEY) && !settings.containsKey(FAMILY_CUTOFFS_KEY),
			"Custom reject thresholds, exemptions or scaling require an explicit rejectnet model");
		final int width=Integer.parseInt(settings.getOrDefault("width", "2048"));
		final int keyBits=Integer.parseInt(settings.getOrDefault("keybits", width==2048 ? "14" : "16"));
		ddl.DDLKeyLayout.forBits(keyBits);// Reject retired layouts before choosing any policy assets.
		final boolean current=width==2048 && keyBits==14;
		final String[] files=current ? DEFAULT_FILES : LEGACY_FILES, pins=current ? DEFAULT_PINS : LEGACY_PINS;
		final String[] paths=new String[files.length];
		for(int i=0; i<paths.length; i++){
			String requested=directory==null ? "?prokcc/"+files[i] : directory.resolve(files[i]).toAbsolutePath().normalize().toString();
			// Absolute resource requests do not receive Resources' '?' extension fallback.
			if(directory!=null && DEFAULT_KEYS[i].equals(FAMILY_CUTOFFS_KEY) && !Files.exists(Paths.get(requested))
				&& Files.isRegularFile(Paths.get(requested+".gz"))){requested+=".gz";}
			final Path path=Paths.get(Resources.findOrThrow(requested)).toAbsolutePath().normalize();
			require(Files.isRegularFile(path), "Default reject policy file is missing: "+path+"; use rejectnet=f in the assignment configuration to disable it");
			if(DEFAULT_KEYS[i].equals(FAMILY_CUTOFFS_KEY)){
				verifyDefaultCutoffs(path, pins[i]);
			}else{
				require(pins[i].equals(DigestSuffix.file(path.toString())),
						"Default reject policy file differs from the selected fitted policy: "+path);
			}
			paths[i]=path.toString();
		}
		// Validate the complete tuple before changing the caller's policy map.
		for(int i=0; i<paths.length; i++){settings.put(DEFAULT_KEYS[i], paths[i]);}
		settings.put(THRESHOLD_KEY, DEFAULT_THRESHOLD);
	}

	/**
	 * The fitted cutoff identity is the exact uncompressed TSV bytes. Resources
	 * may resolve that name to its packaged gzip; other policy assets retain their
	 * stored-byte contract. No line, numeric or whitespace normalization is used.
	 *
	 * Checks the digest suffix of the exact uncompressed cutoff TSV bytes.
	 * A packaged gzip is decoded for this check, preserving every TSV byte.
	 * The model, scaler, and exemption checks use the files as stored.
	 */
	public static void verifyDefaultCutoffs(final Path path, final String expected){
		DigestSuffix.requireSuffix(expected, "default cutoff TSV");
		require(path!=null && Files.isRegularFile(path), "Default cutoff file must exist: "+path);
		final String observed;
		if(path.toString().endsWith(".gz")){
			try{
				final MessageDigest digest=MessageDigest.getInstance("SHA-256");
				final byte[] buffer=new byte[65536];
				try(InputStream raw=Files.newInputStream(path); InputStream decoded=new GZIPInputStream(raw, 65536)){
					for(int n=decoded.read(buffer); n>=0; n=decoded.read(buffer)){if(n>0){digest.update(buffer, 0, n);}}
				}
				observed=DigestSuffix.fromDigest(digest.digest());
			}catch(Exception failure){throw new IllegalArgumentException("Cannot verify decoded default cutoff bytes: "+path, failure);}
		}else{observed=DigestSuffix.file(path.toString());}
		require(expected.equals(observed), "Default reject policy file differs from the selected fitted policy: "+path);
		assert(observed.length()==20) : "Default policy comparison must use the canonical SHA80 suffix without changing its fitted byte identity";
	}

	static final class Settings{
		private Settings(final Path model_, final float threshold_, final Path exempt_, final Path scaler_, final Path familyCutoffs_){
			model=model_; threshold=threshold_; exempt=exempt_; scaler=scaler_; familyCutoffs=familyCutoffs_;
		}
		final Path model, exempt, scaler, familyCutoffs;
		final float threshold;
	}

	/**
	 * Removes all five policy keys before validation. The keys stay consumed
	 * if validation or path resolution fails. Resolves relative paths against
	 * the configuration directory and returns null for absent or disabled policy.
	 */
	static Settings take(final Map<String, String> settings, final Path base){
		final String model=settings.remove(MODEL_KEY), threshold=settings.remove(THRESHOLD_KEY);
		final String exempt=settings.remove(EXEMPT_KEY), scaler=settings.remove(SCALER_KEY), familyCutoffs=settings.remove(FAMILY_CUTOFFS_KEY);
		if("f".equalsIgnoreCase(model) || "false".equalsIgnoreCase(model) || "off".equalsIgnoreCase(model)){
			return null;// The off switch also makes any retained policy-asset fields inactive.
		}
		require((model==null)==(threshold==null), "rejectnet and rejectnetthreshold must be supplied together");
		require(model!=null || exempt==null && scaler==null && familyCutoffs==null,
			"Reject net exemptions, scaler and family cutoffs require rejectnet");
		require(scaler==null || exempt!=null, "A scaled reject net requires an exempt-family list");
		if(model==null){return null;}
		final float cutoff=Float.parseFloat(threshold);
		require(Float.isFinite(cutoff), "rejectnetthreshold must be finite");
		return new Settings(resolve(base, model), cutoff, resolve(base, exempt), resolve(base, scaler), resolve(base, familyCutoffs));
	}

	private static Path resolve(final Path base, final String value){
		if(value==null){return null;}
		final Path supplied=Paths.get(value);
		return (supplied.isAbsolute() ? supplied : base.resolve(supplied)).toAbsolutePath().normalize();
	}

	static MagQCCandidateRejector load(final Settings settings,
			final FamilyReferenceLoader.StructuralMetadata metadata, final FamilyReferenceLoader.Loaded families,
			final DDLFamilySearch.StructuralInputs tracked) throws IOException{
		if(settings==null){return null;}
		require(metadata!=null && families!=null, "The candidate reject net requires saved family metadata");
		// Argument validation remains I/O-free; require resources when loading starts.
		for(Path path:new Path[]{settings.model, settings.exempt, settings.scaler, settings.familyCutoffs}){
			if(path!=null){Resources.findOrThrow(path.toString()); tracked.track(path);}
		}
		return new MagQCCandidateRejector(settings, metadata, families);
	}

	/** Loads a single-output network and validates its input schema or layout. */
	public static CellNet readModel(final Path path){
		require(Files.isRegularFile(path), "Candidate reject net file missing: "+path);
		final CellNet model=CellNetParser.load(path.toString(), false);
		require(model!=null && model.numOutputs()==1, "Candidate reject net must declare one output: "+path);
		layout(model);
		return model;
	}

	private static Layout layout(final CellNet model){
		final String schema=model.getTag(SCHEMA_TAG), tag=model.getTag(LAYOUT_TAG);
		if(tag==null){
			require(SCHEMA.equals(schema) && model.numInputs()==INPUTS,
					"Candidate reject net must declare "+SCHEMA+" and dimensions "+INPUTS+" to 1");
			return null;
		}
		require(schema==null, "Candidate reject net has two input schema declarations");
		final Layout layout=Layout.valueOf(tag);
		require((layout==Layout.A13_ABS || layout==Layout.B18_ABS || layout==Layout.B18_SIGNED || layout==Layout.C24) &&
				model.numInputs()==layout.width, "Candidate reject net layout or dimensions are unsupported: "+tag);
		return layout;
	}

	private MagQCCandidateRejector(final Settings settings, final FamilyReferenceLoader.StructuralMetadata metadata_,
			final FamilyReferenceLoader.Loaded families) throws IOException{
		template=readModel(settings.model);
		layout=layout(template);
		path=settings.model; threshold=settings.threshold; metadata=metadata_;
		exemptPath=settings.exempt;
		scalerPath=settings.scaler;
		final String fittedScalerPin=template.getTag(SCALER_PIN_TAG);
		require((fittedScalerPin==null)==(scalerPath==null), "The fitted model and its input scaler must be supplied together");
		if(scalerPath!=null){
			scalerPin=DigestSuffix.file(scalerPath.toString());
			require(scalerPin.equals(fittedScalerPin), "Input scaler differs from the fitted model");
			scaler=MagQCRejectFamilyPolicy.Scaler.load(scalerPath, template.numInputs());
		}else{scaler=null; scalerPin=null;}
		familyCutoffPath=settings.familyCutoffs;
		if(exemptPath!=null){
			final int[] familyIds=new int[metadata.lengthMeans.length];
			for(final FamilyReference family:families.all){familyIds[family.rank]=Integer.parseInt(family.id);}
			exempt=MagQCRejectFamilyPolicy.load(exemptPath, familyIds);
			exemptPin=DigestSuffix.file(exemptPath.toString());
		}else{exempt=null; exemptPin=null;}
		if(familyCutoffPath!=null){
			familyCutoffs=loadFamilyCutoffs(familyCutoffPath, families.live, metadata.lengthMeans.length, threshold, exempt);
			familyCutoffPin=DigestSuffix.file(familyCutoffPath.toString());
		}else{familyCutoffs=null; familyCutoffPin=null;}
		profiles=layout==null ? null : new Family[metadata.lengthMeans.length];
		if(profiles!=null){
			for(final FamilyReference family:families.all){
				if(family.members==0){continue;}
				final int rank=family.rank;
				final boolean gc=metadata.hasGc[rank], dimers=metadata.hasDimers[rank];
				profiles[rank]=new Family(metadata.lengthMeans[rank], metadata.lengthSampleSds[rank],
						gc ? metadata.gcMeans[rank] : Double.NaN, gc ? metadata.gcSampleSds[rank] : Double.NaN,
						dimers ? metadata.cagaMeans[rank] : Double.NaN, dimers ? metadata.cagaSampleSds[rank] : Double.NaN,
						dimers ? metadata.hhMeans[rank] : Double.NaN, dimers ? metadata.hhSampleSds[rank] : Double.NaN, family.members);
			}
		}
		modelPin=DigestSuffix.file(path.toString());
	}

	/**
	 * Public for the saved-roster fixture; cutoffs index physical ranks, not permanent IDs.
	 *
	 * Each row names a permanent ID and can lower the global cutoff once for a live,
	 * non-exempt family. Other ranks retain the global cutoff.
	 */
	public static float[] loadFamilyCutoffs(final Path path, final FamilyReference[] live, final int rankCount,
			final float global, final boolean[] exemptions) throws IOException{
		require(path!=null && live!=null && live.length>0 && rankCount>=live.length && Float.isFinite(global) &&
			(exemptions==null || exemptions.length==rankCount),
			"Family cutoffs require a live roster, finite global threshold and matching physical-rank exemptions");
		final IntHashMap ranks=new IntHashMap(live.length);
		for(final FamilyReference family:live){
			final int id=Integer.parseInt(family.id);
			require(id>=0 && ranks.get(id)<0 && family.rank>=0 && family.rank<rankCount,
				"Score cutoff must bind a unique permanent ID and its live physical rank: "+id+", rank="+family.rank);
			ranks.put(id, family.rank);
		}
		final float[] cutoffs=new float[rankCount];
		Arrays.fill(cutoffs, global);
		final ByteFile input=ByteFile.makeByteFile1(path.toString(), false);
		final LineParser1 parser=new LineParser1('\t');
		try{
			require(Arrays.equals(CUTOFF_HEADER, input.nextLine()), "Expected family_id and cutoff columns in "+path);
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				parser.set(line);
				require(parser.terms()==2, "Expected two score cutoff fields in "+path);
				final int familyId=parser.parseInt(0), rank=ranks.get(familyId);
				final float cutoff=Float.parseFloat(parser.parseString(1));
				require(rank>=0 && (exemptions==null || !exemptions[rank]) && cutoffs[rank]==global &&
						Float.isFinite(cutoff) && cutoff<global,
					"A cutoff must be a unique finite decrease for a live non-exempt family; family="+familyId+
					", cutoff="+cutoff+", global="+global+", path="+path);
				cutoffs[rank]=cutoff;
			}
		}finally{require(!input.close(), "Failed closing family score cutoffs "+path);}
		return cutoffs;
	}

	Worker newWorker(){return new Worker(this);}

	void appendSummary(final ByteBuilder out){appendSummary(out, false);}
	/** Writes the loaded policy paths and stored-file digest suffixes. */
	void appendSummary(final ByteBuilder out, final boolean comments){
		final String prefix=comments ? "#" : "";
		out.append(prefix).append("reject_net_path\t").append(path.toString()).nl();
		out.append(prefix).append("reject_net_sha80\t").append(modelPin).nl();
		out.append(prefix).append("reject_net_input_schema\t").append(layout==null ? SCHEMA : layout.name()).nl();
		out.append(prefix).append("reject_net_threshold\t").append(Float.toString(threshold)).nl();
		if(exempt!=null){
			out.append(prefix).append("reject_net_exempt_path\t").append(exemptPath.toString()).nl();
			out.append(prefix).append("reject_net_exempt_sha80\t").append(exemptPin).nl();
		}
		if(familyCutoffs!=null){
			int rows=0;
			for(final float cutoff:familyCutoffs){if(cutoff<threshold){rows++;}}
			out.append(prefix).append("reject_net_family_cutoffs_path\t").append(familyCutoffPath.toString()).nl();
			out.append(prefix).append("reject_net_family_cutoffs_sha80\t").append(familyCutoffPin).nl();
			out.append(prefix).append("reject_net_family_cutoffs_rows\t").append(rows).nl();
		}
		if(scaler!=null){
			out.append(prefix).append("reject_net_scaler_path\t").append(scalerPath.toString()).nl();
			out.append(prefix).append("reject_net_scaler_sha80\t").append(scalerPin).nl();
		}
	}

	/** Owns the mutable inference state for one assignment worker. */
	static final class Worker{
		Worker(final MagQCCandidateRejector owner_){
			owner=owner_; model=owner.template.copyDenseForInference();
			values=new float[model.numInputs()];
		}
		/** Rejects a non-exempt candidate when its finite score is below its cutoff. */
		boolean rejects(final int familyRank, final int queryLength, final MagQCWholeGeneAssigner.QueryMetrics metrics,
				final int admittedRank, final double hits, final double topHits, final double cosine, final double pivot){
			if(owner.exempt!=null && owner.exempt[familyRank]){return false;}
			if(owner.layout==null){
				fillLegacy(familyRank, queryLength, metrics, admittedRank, hits, topHits, cosine, pivot);
			}else{
				MagQCRejectVariantFeatures.fill(owner.layout, values, owner.profiles[familyRank], queryLength,
						metrics.hasGc ? metrics.gc : Double.NaN, metrics.caga, metrics.hh,
						admittedRank, hits, topHits, cosine, pivot);
			}
			if(owner.scaler!=null){owner.scaler.apply(values);}
			final float score=model.applyInput(values).feedForward();
			require(Float.isFinite(score), "Candidate reject net produced a non-finite score");
			return score<(owner.familyCutoffs==null ? owner.threshold : owner.familyCutoffs[familyRank]);
		}
		private void fillLegacy(final int familyRank, final int queryLength, final MagQCWholeGeneAssigner.QueryMetrics metrics,
				final int admittedRank, final double hits, final double topHits, final double cosine, final double pivot){
			final FamilyReferenceLoader.StructuralMetadata m=owner.metadata;
			final double length=standardized(queryLength, m.lengthMeans[familyRank], m.lengthSampleSds[familyRank]);
			final double gc=metrics.hasGc && m.hasGc[familyRank] ?
					standardized(metrics.gc, m.gcMeans[familyRank], m.gcSampleSds[familyRank]) : Double.NaN;
			final double hh=m.hasDimers[familyRank] ?
					standardized(metrics.hh, m.hhMeans[familyRank], m.hhSampleSds[familyRank]) : Double.NaN;
			final double caga=m.hasDimers[familyRank] ?
					standardized(metrics.caga, m.cagaMeans[familyRank], m.cagaSampleSds[familyRank]) : Double.NaN;
			features(values, hits, topHits, cosine, admittedRank, pivot, queryLength, length, gc, hh, caga);
		}
		private final MagQCCandidateRejector owner;
		private final CellNet model;
		private final float[] values;
	}

	/**
	 * Shared by the replay fitter and the live worker. NaN means a missing composition measurement.
	 *
	 * Fills the legacy input buffer for replay and live scoring. NaN is reserved
	 * for missing composition deltas. The length delta must be finite.
	 */
	public static void features(final float[] out, final double hits, final double topHits,
			final double cosine, final int admittedRank, final double pivot, final int queryLength,
			final double lengthDelta, final double gcDelta, final double hhDelta, final double cagaDelta){
		assert(out!=null && out.length>=INPUTS && queryLength>0 && admittedRank>=0 &&
			Double.isFinite(hits) && hits>=0 && Double.isFinite(topHits) && topHits>=0 &&
			Double.isFinite(cosine) && Double.isFinite(pivot) && Double.isFinite(lengthDelta)) :
			"The reject model expects17 inputs from an admitted, finite-ranked, nonempty query";
		out[0]=(float)(Math.log1p(hits)/4);
		out[1]=(float)Math.log(Math.max(hits, 1e-12)/Math.max(topHits, 1e-12));
		out[2]=(float)cosine;
		out[3]=(float)Math.log1p(admittedRank);
		out[4]=squash(pivot);
		out[5]=(float)Math.log(queryLength/128.0);
		delta(out, 6, lengthDelta);
		delta(out, 8, gcDelta);
		delta(out, 10, hhDelta);
		delta(out, 12, cagaDelta);
		out[14]=Double.isNaN(gcDelta) ? 1 : 0;
		out[15]=Double.isNaN(hhDelta) ? 1 : 0;
		out[16]=Double.isNaN(cagaDelta) ? 1 : 0;
	}

	private static void delta(final float[] out, final int offset, final double value){
		final float signed=Double.isNaN(value) ? 0 : squash(value);
		out[offset]=signed; out[offset+1]=Math.abs(signed);
	}

	private static float squash(final double value){
		return (float)(Math.copySign(Math.log1p(Math.abs(value)), value)/3);
	}

	/**
	 * The same denominator used in the candidate trace.
	 *
	 * Standardizes a measurement using the same standard deviation floor as the candidate trace.
	 */
	static double standardized(final double query, final double mean, final double sd){
		return (query-mean)/Math.max(sd, 1e-12);
	}

	private static void require(final boolean ok, final String text){
		if(!ok){throw new IllegalArgumentException(text);}
	}

	private final CellNet template;
	private final Path path;
	private final String modelPin;
	private final float threshold;
	private final FamilyReferenceLoader.StructuralMetadata metadata;
	private final Layout layout;
	private final boolean[] exempt;
	private final MagQCRejectFamilyPolicy.Scaler scaler;
	private final Path exemptPath, scalerPath, familyCutoffPath;
	private final String exemptPin, scalerPin, familyCutoffPin;
	private final float[] familyCutoffs;
	private final Family[] profiles;
}
