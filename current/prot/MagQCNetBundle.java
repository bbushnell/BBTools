package prot;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.OutputStream;
import java.io.OutputStreamWriter;
import java.io.BufferedOutputStream;
import java.nio.charset.Charset;
import java.nio.charset.StandardCharsets;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Base64;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import java.util.concurrent.atomic.AtomicInteger;

import fileIO.ReadWrite;
import ml.CellNet;
import ml.CellNetParser;
import stream.bam.BgzfInputStream;
import stream.bam.BgzfOutputStream;
import shared.Shared;
import shared.Resources;
import structures.ByteBuilder;

/**
 * Self-contained, deterministic container for the MAG-QC subnet model set.
 *
 * <p>The outer file is always gzip-compressed UTF-8 text, regardless of its
 * suffix.  Net payloads are base64 encoded so CellNet text is preserved byte
 * for byte and cannot be confused with bundle records.  The loader constructs
 * and validates an unpublished object first; callers only receive it after all
 * header, manifest, digest, block, and CellNet gates pass. */
public final class MagQCNetBundle {

    private static final Charset UTF8 = StandardCharsets.UTF_8;
    private static final String MAGIC = "MAGQC_BBNETS_V1";
    private static final String HASH_ALGORITHM = "SHA-256";
    /** New bundles use sha80; the old algorithm remains readable for historical artifacts. */
    private static final String CURRENT_HASH_ALGORITHM="SHA-256/80";
    /** Raw-count gene subnets with the C1 taxonomy vocabulary and frozen context scaling. */
    private static final String FROZEN_INPUT_SCHEMA="gene_subnet_inputs_v1";
    private static final int WRAP = 76;
	private static final int MAX_DECODE_WORKERS = 8;
    private static final String[] DOMAIN_VOCAB = {
        "bacteria", "archaea", "fungi", "plant", "animal", "protist", "virus", "other"
    };
    private static final String[] CONTEXT_ORDER = {
        "size", "gc", "coding", "genes", "l2rich", "glen", "glenstd", "hh", "caga",
        "domain_one_hot[8]"
    };
    /** Frozen four-output subnet contract (Part II.B), verbatim from the accepted
     * `two_stage_train.py` FOUR_OUTPUT_NAMES/FOUR_OUTPUT_UNITS constants, gate-proven at
     * bbtools-dev `264eaf8`. Order is fixed; a bundle entry's decoded names/units must equal
     * this exactly, not merely contain four non-empty strings. */
    private static final String[] FOUR_OUTPUT_NAMES = {
        "gene_completeness", "gene_contamination",
        "abs_residual_gene_completeness", "abs_residual_gene_contamination"
    };
    private static final String[] FOUR_OUTPUT_UNITS = {
        "fraction [0,1]",
        "fraction [0,1]",
        "absolute fraction-point error |pred-actual| for gene_completeness, same scale as column 0",
        "absolute fraction-point error |pred-actual| for gene_contamination, same scale as column 1"
    };
    private static final String SCHEMA2_OUTPUT_SEMANTICS =
        "per-subnet expected_outputs declares 1 (legacy) or 4 (learned); four-output entries carry "+
        "frozen output_names/output_units describing their own targets directly, with no derived "+
        "aggregator transform; legacy one-output entries remain consumed via the existing "+
        "[ratio,log_obs,log_pred,zero_flag] aggregator transform downstream, unchanged";
    private static final String FOUR_OUTPUT_CLAMP_RATIO =
        "no clamp applied by this API; output_units are target semantics";
	private static final String SCHEMA3_OUTPUT_SEMANTICS=
		"131 ordered four-output ordinary subnets; final size member has ten separately named outputs; composite width9984";
	private static final String SCHEMA4_OUTPUT_SEMANTICS=
		"131 ordered six-output ordinary subnets: blended values, errors in percentage points, raw magnifiers; unchanged ten-output size member; composite width10246";
	private static final String SCHEMA5_OUTPUT_SEMANTICS=
		"131 ordered six-output ordinary subnets and a retrained ten-output size member; CDS+rRNA+tRNA completeness; appended tracked_to_called input; composite width10247";
	private static final String SCHEMA6_OUTPUT_SEMANTICS=
		"132 ordered six-output ordinary subnets in full-reference coordinates; terminal size member; 8422 enabled raw-family pairs; composite width18025";
	private static final String SCHEMA7_OUTPUT_SEMANTICS=
		"132 ordered six-output ordinary subnets in full-reference coordinates with rrna widened to rna_v193; terminal size member; 8422 enabled raw-family pairs; composite width18051";
	private static final String[] SIX_OUTPUT_NAMES={"gene_completeness", "gene_contamination",
		"abs_residual_gene_completeness", "abs_residual_gene_contamination", "magnified_completeness", "magnified_contamination"};
	private static final String[] SIX_OUTPUT_UNITS={"fraction [0,1]", "fraction [0,1]",
		"absolute percentage-point error of served gene_completeness", "absolute percentage-point error of served gene_contamination",
		"raw log10 endpoint target [0,1]", "raw log10 endpoint target [0,1]"};
	private static final String SIX_OUTPUT_INTERPRETATION=
		"model-declared gene blend; inverse log errors in percentage points; raw magnified outputs unchanged";
	private static final String CAP_PROFILE="decoded_unit_v1";
	private static final String CAPPED_SCHEMA5_OUTPUT_SEMANTICS=SCHEMA5_OUTPUT_SEMANTICS+
		"; bounded subnet predictions capped after decoding; endpoint features re-encoded in original log units; linear size and its error uncapped";
	private static final String CAPPED_ORDINARY_INTERPRETATION=
		"model-declared gene blend capped to [0,1]; inverse log errors in percentage points; endpoint features decoded, capped and re-encoded in original log units";
	private static final String CAPPED_SIZE_INTERPRETATION=
		"bounded size outputs capped to [0,1]; size_lin and size_lin_error unchanged";
	/** Unknown profiles and older layouts fail before exposing any inference member. */
	private static boolean capProfile(final Map<String,String> metadata) throws IOException{
		final String profile=metadata.get("subnet_output_cap_profile");
		if(profile==null){return false;}
		if(!CAP_PROFILE.equals(profile) || !"5".equals(metadata.get("schema_version"))){
			throw new IOException("Unknown or incompatible subnet output cap profile");
		}
		return true;
	}

	/** The block interpretation is hash-bound and also makes older readers reject capped bundles. */
	private static String outputInterpretation(final int outputs, final boolean capped){
		if(capped){
			if(outputs!=6 && outputs!=10){throw new IllegalArgumentException("Cap interpretation requires six/ten outputs");}
			return outputs==6 ? CAPPED_ORDINARY_INTERPRETATION : CAPPED_SIZE_INTERPRETATION;
		}
		return outputs==6 ? SIX_OUTPUT_INTERPRETATION : FOUR_OUTPUT_CLAMP_RATIO;
	}
	/** Metadata-only diagnostics use the same frozen names/units as the schema4/5 loader. */
	static String[] ordinarySixOutputNames(){return SIX_OUTPUT_NAMES.clone();}
	static String[] ordinarySixOutputUnits(){return SIX_OUTPUT_UNITS.clone();}

    private final List<Subnet> subnets;
    private final Map<String, String> metadata;

    private MagQCNetBundle(List<Subnet> subnets, Map<String, String> metadata) {
        this.subnets = Collections.unmodifiableList(new ArrayList<Subnet>(subnets));
        this.metadata = Collections.unmodifiableMap(new LinkedHashMap<String, String>(metadata));
    }

    /** Inference-only CellNet subtype (root's prototype, `results/subnet_bundle_instance_dispatch_probe_20260909/`,
     * independently reviewed by Eru; released via `mag-qc/plans/THREAD_SAFE_BUNDLE_INFERENCE_20260909.md`
     * to replace the rejected static-DENSE-reset attempt, 2026-09-09). Constructs fresh,
     * structurally-empty cells via the public CellNet constructor, then copies weight/bias/input
     * state from the master net via setFrom(master,false) -- which does NOT call
     * makeWeightMatrices() (unlike copy()). This originally avoided the shared
     * ml.CellNet.DENSE global; CellNet now also owns its representation per instance.
     * The explicit constructor mode must agree with the master before setFrom().
     * feedForward() is overridden to dispatch directly on this
     * instance's OWN final denseMode flag -- this protects the DIRECT
     * netForCurrentThread().feedForward() call path MagQCVectorMaker already uses today, not
     * just the score()/scoreAll() wrappers, and involves no shared mutable state at inference
     * time, so no lock and no race between concurrently-scored different-format subnets.
     * Verified directly against BBTools source (2026-09-09): both the scalar
     * (ml.CellNet.feedForwardDense -> simd.Vector.feedForwardDense) and SIMD
     * (simd.SIMD.feedForward, reached when simdFF/Shared.SIMD/Shared.SIMD_FEED_FORWARD are all
     * true and width>=MINLEN32) dense code paths read only per-cell `weights`/`bias` -- exactly
     * what setFrom() populates -- never depending on makeWeightMatrices()'s separately-built
     * matrices; this construction is correct regardless of those flags' runtime values.
     * Inference only -- not for training, reserialization, or generic copy workflows. */
    private static final class InferenceNet extends CellNet {
        private final boolean denseMode;
        InferenceNet(CellNet master, int[] dims, long seed, float density, float density1,
                int blockSize, boolean denseMode) {
            this(master,dims,seed,density,density1,blockSize,denseMode,null);
        }
        InferenceNet(CellNet master, int[] dims, long seed, float density, float density1,
                int blockSize, boolean denseMode, MagQCPredictionContract interpretation) {
            this(master,dims,seed,density,density1,blockSize,denseMode,interpretation,null);
        }
        InferenceNet(CellNet master, int[] dims, long seed, float density, float density1,
                int blockSize, boolean denseMode, MagQCPredictionContract interpretation, MagQCSubnetOutputCaps caps_) {
            super(dims, seed, density, density1, blockSize, new ArrayList<String>(), denseMode);
            this.denseMode=denseMode;
            setFrom(master, false);
            prediction=interpretation;
            caps=caps_;
            reported=prediction!=null ? new float[prediction.outputNames().length] : caps==null ? null : new float[numOutputs()];
        }
        //TODO: BBTools repeatability issue: default SIMD produced different early/late
        // prepared-vector bytes in one JVM with unchanged flags and inputs (MAG-QC
        // v4 diagnostic, 2026-09-28); simd=f was exact. JIT/FMA cause is unconfirmed.
        // See records/BBTOOLS_BUGS_FOUND_v1.md; do not weaken exact reference tests.
        @Override public float feedForward() {
            final float raw=denseMode ? feedForwardDense() : feedForwardSparse();
            if(reported==null){return raw;}
            for(int i=0;i<numOutputs();i++){reported[i]=super.getOutput(i);}
            if(prediction!=null){prediction.apply(reported);}
            if(caps!=null){caps.apply(reported);}
            // The new subnet feature contract explicitly uses pp; composite reports
            // retain their own fraction-to-percentage conversion independently.
            if(prediction!=null){reported[2]*=100f; reported[3]*=100f;}
            return reported[0];
        }
        /** Exposes only model outputs; appended blend diagnostics are private scratch. */
        @Override public float getOutput(int index){
            if(index<0 || index>=numOutputs()){
                throw new IndexOutOfBoundsException("Subnet output "+index+" outside [0,"+numOutputs()+")");
            }
            return reported==null ? super.getOutput(index) : reported[index];
        }
        @Override public float[] getOutput(){return reported==null ? super.getOutput() : Arrays.copyOf(reported,numOutputs());}
        private final MagQCPredictionContract prediction;
        private final MagQCSubnetOutputCaps caps;
        private final float[] reported;
    }

	/**
	 * A parsed network and its own execution parameters, shared by subnet and
	 * composite containers. The master stays private; workers obtain independent
	 * inference-only copies whose dense/sparse dispatch uses their own representation.
	 */
	public static final class InferenceModel {
		private InferenceModel(CellNet master_,int[] dims_,long seed_,float[] densities,
				int blockSize_,boolean dense_){
			master=master_; dims=dims_.clone(); seed=seed_;
			density=densities[0]; density1=densities[1]; blockSize=blockSize_; dense=dense_;
		}

		/** Fresh private state for one worker; not a training or serialization copy. */
		public CellNet newWorker(){
			assert(dims[0]==master.numInputs() && dims[dims.length-1]==master.numOutputs()) :
				"Stored dimensions must still describe the private master before constructing worker cells";
			return new InferenceNet(master,dims,seed,density,density1,blockSize,dense);
		}

		/** Explicit dense execution for measured diagnostics; sparse reduction order may differ. */
		CellNet newDenseWorker(){
			assert(dims[0]==master.numInputs()) : "Dense worker must retain the parsed master's input shape";
			final CellNet worker=master.copyDenseForInference();
			// copyDenseForInference copies numerical state, not semantic header tags.
			for(final Map.Entry<String,String> tag:master.tags.entrySet()){worker.setTag(tag.getKey(),tag.getValue());}
			return worker;
		}

		int inputs(){return dims[0];}
		int outputs(){return dims[dims.length-1];}
		int[] dimensions(){return dims.clone();}

		private final CellNet master;
		private final int[] dims;
		private final long seed;
		private final int blockSize;
		private final float density,density1;
		private final boolean dense;
	}

	/**
	 * Parses without changing legacy parser globals, then captures the exact
	 * header parameters needed by the proven per-instance inference implementation.
	 * No mutable master or execution-shape array escapes the returned descriptor.
	 */
	public static InferenceModel parseInferenceModel(byte[] bytes,String id) throws Exception{
		if(bytes==null || bytes.length==0){throw new IOException(id+": empty inference network");}
		final CellNet master=parseNet(bytes,id);
		final int[] dims=parseDims(bytes,id);
		if(dims.length<2 || dims[0]!=master.numInputs() || dims[dims.length-1]!=master.numOutputs()){
			throw new IOException(id+": inference dimensions disagree with parsed network");
		}
		return new InferenceModel(master,dims,parseInferenceSeed(bytes),parseDensities(bytes,id),
			parseBlockSize(bytes,id),parseDenseFlag(bytes,id));
	}

	/** Matches CellNetParser's long seed, default zero, and last-header-wins behavior. */
	private static long parseInferenceSeed(byte[] bytes){
		long seed=0;
		for(String line:headerLines(bytes)){
			if(line.startsWith("#seed")){seed=Long.parseLong(line.substring(5).trim());}
		}
		return seed;
	}

    /**
     * One metadata record and a read-only master CellNet.
     *
     * Public metadata arrays are construction-time copies exposed to legacy readers,
     * who must treat them as read-only. Worker construction uses a separate private
     * execution-dimension copy.
     */
    public static final class Subnet {
        public final String id, type, name, looseNetName, looseSubsetName;
        public final int order, numObs, expectedInputs, expectedOutputs, seed;
        public final int[] familyRanks, dims;
        public final byte[] netBytes;
        public final String netSha256, subsetSha256;
        /** Null for legacy (expectedOutputs==1) entries; frozen FOUR_OUTPUT_NAMES/UNITS
         * contract for expectedOutputs==4 entries (validated exactly against that contract
         * at load time, not merely checked for presence). Private and array-typed: exposed only
         * through outputNames()/outputUnits(), which return a fresh defensive copy each call, so
         * a caller cannot mutate this validated object's contract in place after construction
         * (a `final` array field is not itself immutable -- only the reference is). */
        private final String[] outputNames, outputUnits;
        /** This entry's representation and density/density1/blockSize are read
         * from its own raw net bytes at construction time.
         * Used only to construct a fresh InferenceNet per thread; never mutated after
         * construction. See parseDenseFlag()/parseDensities()/parseBlockSize(). */
        private final boolean dense;
        private final float density, density1;
        private final int blockSize;
        /** A SEPARATE clone of the dims array used only for InferenceNet construction, independent
         * of the public `dims` field. `dims` is `public final` -- the reference cannot be
         * reassigned, but the ARRAY IT POINTS TO is still mutable in place (an external caller
         * holding this Subnet could do `subnet.dims[0]=...`), and netForCurrentThread() calls
         * new InferenceNet(...) fresh on every cold ThreadLocal miss, so a later mutation of the
         * public field would silently feed a corrupted shape into a FUTURE construction (even
         * though CellNet's own constructor also clones its dims_ parameter -- ml/CellNet.java:75 --
         * that only protects an ALREADY-CONSTRUCTED instance, not the next one built from this
         * Subnet). Root's review, 2026-09-09: verified real by reading CellNet's constructor
         * directly, not assumed. */
        private final int[] executionDims;
        private final CellNet master;
        private final ThreadLocal<CellNet> local = new ThreadLocal<CellNet>();

        private Subnet(String id, String type, String name, int order, int numObs,
                int expectedInputs, int expectedOutputs, int seed, int[] familyRanks,
                int[] dims, byte[] netBytes, String netSha256, String subsetSha256,
                String looseNetName, String looseSubsetName, CellNet master,
                String[] outputNames, String[] outputUnits, boolean dense,
                float density, float density1, int blockSize) {
            this(id,type,name,order,numObs,expectedInputs,expectedOutputs,seed,familyRanks,dims,netBytes,
                netSha256,subsetSha256,looseNetName,looseSubsetName,master,outputNames,outputUnits,dense,
                density,density1,blockSize,false);
        }
        private Subnet(String id, String type, String name, int order, int numObs,
                int expectedInputs, int expectedOutputs, int seed, int[] familyRanks,
                int[] dims, byte[] netBytes, String netSha256, String subsetSha256,
                String looseNetName, String looseSubsetName, CellNet master,
                String[] outputNames, String[] outputUnits, boolean dense,
                float density, float density1, int blockSize, boolean capped) {
            this.id=id; this.type=type; this.name=name; this.order=order; this.numObs=numObs;
            this.expectedInputs=expectedInputs; this.expectedOutputs=expectedOutputs; this.seed=seed;
            this.familyRanks=familyRanks==null ? null : familyRanks.clone(); this.dims=dims.clone();
            this.executionDims=dims.clone(); // independent clone -- see field javadoc
            this.netBytes=netBytes.clone(); this.netSha256=netSha256; this.subsetSha256=subsetSha256;
            this.looseNetName=looseNetName; this.looseSubsetName=looseSubsetName; this.master=master;
            this.outputNames=outputNames==null ? null : outputNames.clone();
            this.outputUnits=outputUnits==null ? null : outputUnits.clone();
            this.dense=dense; this.density=density; this.density1=density1; this.blockSize=blockSize;
            prediction=expectedOutputs==6 ? subnetPrediction(master) : null;
            if(capped && expectedOutputs!=6 && !("size".equals(type) && expectedOutputs==10)){
                throw new IllegalArgumentException(id+": cap policy requires six ordinary or ten size heads");
            }
            caps=!capped ? null : prediction==null ? MagQCSubnetOutputCaps.size() : MagQCSubnetOutputCaps.ordinary(prediction);
            if(expectedOutputs!=6 && MagQCPredictionContract.requiresLogDecoding(master.getTag("output_contract"))){
                throw new IllegalArgumentException(id+": log-error subnets require the explicit schema4 interpretation");
            }
        }

        /** Fresh defensive copy each call; null for legacy (expectedOutputs==1) entries. */
        public String[] outputNames() { return outputNames==null ? null : outputNames.clone(); }
        /** Fresh defensive copy each call; null for legacy (expectedOutputs==1) entries. */
        public String[] outputUnits() { return outputUnits==null ? null : outputUnits.clone(); }

        /** Returns this worker's lazy private inference copy; no mutable master is exposed.
         * This entry's own dense/sparse dispatch is baked into the
         * returned object's feedForward() override -- correct for direct virtual feedForward()
         * calls (as MagQCVectorMaker already makes) as well as the score()/scoreAll() wrappers. */
        public CellNet netForCurrentThread() {
            CellNet n=local.get();
            if(n==null) { n=new InferenceNet(master,executionDims,seed,density,density1,blockSize,dense,prediction,caps); local.set(n); }
            return n;
        }

        /** Creates one private inference copy for an owning replay worker.
         * Unlike {@link #netForCurrentThread()}, this never consults the bundle's
         * ThreadLocal.  The caller owns the returned instance for its whole worker
         * lifetime, so replay can construct all subnet state inside the worker thread
         * and reuse it for every row. Sparse serialization is expanded once into
         * dense inference arrays, preserving trained weights, biases and activations;
         * this does not allocate training matrices or use CellNet.copy(false). */
        public CellNet newReplayWorker() {
            final CellNet worker=master.copyDenseForInference();
            return prediction==null && caps==null ? worker : new InferenceNet(worker,executionDims,seed,density,density1,blockSize,true,prediction,caps);
        }

		/** Experimental opt-in only: snapshots immutable scalar replay parameters once.
		 * No current scoring/replay caller uses this factory. Returned templates expose
		 * only forward workers and defensive shape copies, never the private master.
		 * Actual-bundle bit parity and resource measurements remain integration gates. */
		public synchronized MagQCForwardTemplate experimentalForwardTemplate(){
			assert(executionDims[0]==expectedInputs && executionDims[executionDims.length-1]==expectedOutputs) :
				"Private frozen dimensions must match the validated bundle member";
			if(forwardTemplate==null){forwardTemplate=MagQCForwardTemplate.snapshot(master, prediction!=null, caps!=null);}
			return forwardTemplate;
		}

		/** Initialized only through the explicitly requested experimental factory. */
		private MagQCForwardTemplate forwardTemplate;

        /** New ordinary subnets must explicitly bind both served errors and both raw magnifiers. */
        private static MagQCPredictionContract subnetPrediction(CellNet master){
            final MagQCPredictionContract contract=MagQCPredictionContract.parseSubnet(
                master.getTag("magqc_prediction_contract"),master.getTag("output_contract"));
            if(!contract.hasBlend() || !contract.hasLogErrors() ||
                    !contract.errorReferenceName("gene_completeness").equals("gene_completeness") ||
                    !contract.errorReferenceName("gene_contamination").equals("gene_contamination")){
                throw new IllegalArgumentException("Schema4 ordinary subnets require served blends and log errors for both gene quantities");
            }
            return contract;
        }
        private final MagQCPredictionContract prediction;
        private final MagQCSubnetOutputCaps caps;

		/**
		 * Prepared serving uses one lazy dense instance per subnet behind this lock.
		 * Copy every output into caller-owned scratch before releasing the lock; no
		 * mutable network escapes. Arithmetic matches newReplayWorker(), including
		 * sparse-to-dense expansion. The original master remains immutable.
		 */
		public synchronized void scorePreparedSynced(float[] input, float[] output){
			if(input==null || input.length!=expectedInputs || output==null || output.length!=expectedOutputs){
				throw new IllegalArgumentException(id+": synchronized subnet input/output width mismatch");
			}
			if(sharedPreparedNet==null){sharedPreparedNet=newReplayWorker();}
			sharedPreparedNet.applyInput(input); sharedPreparedNet.feedForward();
			for(int i=0; i<output.length; i++){output[i]=sharedPreparedNet.getOutput(i);}
		}

		/** Guarded by this Subnet; only constructed for the optional locked mode. */
		private CellNet sharedPreparedNet;

        /** Applies one vector to the current worker's copy and returns output zero. Legacy,
         * single-output entries only -- throws UNCONDITIONALLY (not via assert, so this check
         * fires even without -ea) for any other output count, so a caller cannot silently read
         * output zero of a multi-output net and mistake it for the whole prediction. Use
         * scoreAll() for expectedOutputs>1. */
        public float score(float[] input) {
            if(expectedOutputs!=1) {
                throw new IllegalStateException(id+": score() is single-output only (this entry "+
                        "declares "+expectedOutputs+" outputs) -- use scoreAll() to avoid silently "+
                        "reading output zero of a multi-output prediction");
            }
            if(input==null || input.length!=expectedInputs) {
                throw new IllegalArgumentException(id+": expected "+expectedInputs+" inputs, got "+
                        (input==null ? "null" : input.length));
            }
            final CellNet n=netForCurrentThread();
            n.applyInput(input); n.feedForward();
            return n.getOutput(0);
        }

        /** Applies one vector to the current worker's copy and returns every output, in order,
         * as an independent snapshot array (CellNet.getOutput() already allocates and copies
         * per cell -- confirmed by reading ml.CellNet.java lines 1035-1043 -- so no further
         * defensive copy is needed here). Works for any output count, including legacy
         * single-output entries (returns a length-1 array). */
        public float[] scoreAll(float[] input) {
            if(input==null || input.length!=expectedInputs) {
                throw new IllegalArgumentException(id+": expected "+expectedInputs+" inputs, got "+
                        (input==null ? "null" : input.length));
            }
            final CellNet n=netForCurrentThread();
            n.applyInput(input); n.feedForward();
            return n.getOutput();
        }
    }

    public int size() { return subnets.size(); }
	/**
	 * Schema3 keeps the size member outside all ordinary expected-copy and six-output loops.
	 *
	 * The ordinary member count excludes the terminal size member in schemas 3–7.
	 */
	public int ordinarySize(){return v19Layout() || v193Layout() ? 132 : "3".equals(metadata("schema_version")) || eightFeatures() ? 131 : size();}
	/** Explicit opt-in identifies the new eight-feature ordinary-subnet layout. */
	public boolean eightFeatures(){return "4".equals(metadata("schema_version")) || trackedRatio();}
	/** Schema5 appends one explicitly defined observation to each network's old input prefix. */
	public boolean trackedRatio(){return "5".equals(metadata("schema_version"));}
	/** Schema6 keeps full-reference ranks while enabling only an explicit raw-family projection. */
	public boolean v19Layout(){return "6".equals(metadata("schema_version"));}
	/** Schema7 keeps V19 full-reference ranks and widens only the rrna member to rna_v193. */
	public boolean v193Layout(){return "7".equals(metadata("schema_version"));}
	/**
	 * Returns the validated full-reference family ranks for schema6 raw-family inputs.
	 *
	 * Schema 7 follows the same rule. Returns a new array of enabled roster ranks
	 * rather than compact raw-feature column indexes.
	 */
	public int[] v19EnabledFamilyRanks(){
		if(!v19Layout() && !v193Layout()){throw new IllegalStateException("Schema6/7 enabled full-reference ranks require a V19 bundle");}
		final int[] ranks;
		try{ranks=parseInts(req(metadata,"v19_enabled_family_ranks"),",","schema6 enabled full-reference ranks");}
		catch(IOException e){throw new IllegalStateException("Schema6 enabled full-reference ranks are malformed", e);}
		if(ranks.length!=8422){throw new IllegalStateException("Schema6 requires 8422 enabled full-reference ranks");}
		return ranks;
	}
	/**
	 * Reconstructs the authenticated training view without reopening deployment-time loose artifacts.
	 *
	 * Uses embedded metadata and member rank arrays. Public member arrays must
	 * remain unmodified.
	 */
	public V19Inputs v19Inputs() throws IOException{
		if(!v19Layout() && !v193Layout()){throw new IOException("A trained V19 input view requires schema6 or schema7");}
		final String projectionPin=req(metadata,"v19_projection_receipt_sha80");
		DigestSuffix.requireSuffix(projectionPin,"schema6 projection receipt");
		final int[] ids=parseInts(req(metadata,"v19_family_ids"),",","schema6 family ids");
		final int[] enabled=v19EnabledFamilyRanks();
		final boolean[] mask=parseV19Roles(req(metadata,"v19_family_eligibility"),
			req(metadata,"v19_legacy_membership"),enabled);
		final int[][] ranks=new int[ordinarySize()][];
		for(int i=0; i<ranks.length; i++){ranks[i]=subnet(i).familyRanks==null ? null : subnet(i).familyRanks.clone();}
		return new V19Inputs(new LinkedHashMap<String,String>(metadata),
			parseV19Membership(decode(req(metadata,"membership_layout_values_b64"),"schema6 membership")),
			ranks,ids,mask,requireFrozenInputs(),projectionPin);
	}
	MagQCV14Contract v14Contract() throws IOException{return new MagQCV14Contract(metadata);}
    public Subnet subnet(int index) { return subnets.get(index); }
    public Subnet subnet(String id) {
        for(Subnet s : subnets) if(s.id.equals(id)) return s;
        throw new IllegalArgumentException("Unknown subnet: "+id);
    }
    public String metadata(String key) { return metadata.get(key); }

	/** Shared inference may substitute only the decoded cap policy, never weights or frozen input metadata. */
	void requireCappedCopy(final MagQCNetBundle capped) throws IOException{
		if(capped==null || !trackedRatio() || !capped.trackedRatio() || size()!=132 || capped.size()!=132 ||
			capProfile(metadata) || !capProfile(capped.metadata) ||
			!SCHEMA5_OUTPUT_SEMANTICS.equals(metadata("output_semantics")) ||
			!CAPPED_SCHEMA5_OUTPUT_SEMANTICS.equals(capped.metadata("output_semantics"))){
			throw new IOException("Paired generation requires uncapped/capped schema5 bundles in that order");
		}
		final Map<String,String> a=new LinkedHashMap<String,String>(metadata),b=new LinkedHashMap<String,String>(capped.metadata);
		for(final String key:new String[]{"canonical_payload_sha256","output_semantics","subnet_output_cap_profile"}){
			a.remove(key);b.remove(key);
		}
		if(!a.equals(b)){throw new IOException("Capped copy changed frozen bundle metadata");}
		for(int i=0;i<size();i++){
			final Subnet x=subnet(i),y=capped.subnet(i);
			if(x.caps!=null || y.caps==null || !x.id.equals(y.id) || !x.type.equals(y.type) || !x.name.equals(y.name) ||
				x.order!=y.order || x.numObs!=y.numObs || x.expectedInputs!=y.expectedInputs || x.expectedOutputs!=y.expectedOutputs ||
				x.seed!=y.seed || !Arrays.equals(x.familyRanks,y.familyRanks) || !Arrays.equals(x.dims,y.dims) ||
				!x.subsetSha256.equals(y.subsetSha256) || !x.looseNetName.equals(y.looseNetName) ||
				!x.looseSubsetName.equals(y.looseSubsetName) || !Arrays.equals(x.outputNames,y.outputNames) ||
				!Arrays.equals(x.outputUnits,y.outputUnits) || !Arrays.equals(x.netBytes,y.netBytes)){
				throw new IOException("Capped copy changed model payload or observation layout at member "+i);
			}
		}
		assert(size()==capped.size()) : "Every paired member was checked before one inference can feed both policies";
	}

	/** Permits replacing only the size network and its output-activation declaration.
	 * Every ordinary model and frozen observation definition must remain identical,
	 * since an eleven-column supplement leaves all other composite bytes untouched. */
	void requireSizeReplacement(final MagQCNetBundle replacement) throws IOException{
		if(replacement==null || !trackedRatio() || !replacement.trackedRatio() || size()!=132 || replacement.size()!=132 ||
			capProfile(metadata)!=capProfile(replacement.metadata)){
			throw new IOException("Size replacement requires schema5 bundles with the same cap policy");
		}
		final Map<String,String> a=new LinkedHashMap<String,String>(metadata),b=new LinkedHashMap<String,String>(replacement.metadata);
		for(final String key:new String[]{"canonical_payload_sha256","release_manifest_values_b64","release_manifest_sha256",
			"size_output_activation_profile","size_output_activations"}){a.remove(key);b.remove(key);}
		if(!a.equals(b)){throw new IOException("Size replacement changed frozen non-size bundle metadata");}
		for(int i=0;i<131;i++){
			final Subnet x=subnet(i),y=replacement.subnet(i);
			if(!x.id.equals(y.id) || !x.type.equals(y.type) || !x.name.equals(y.name) || x.order!=y.order ||
				x.numObs!=y.numObs || x.expectedInputs!=y.expectedInputs || x.expectedOutputs!=y.expectedOutputs || x.seed!=y.seed ||
				!Arrays.equals(x.familyRanks,y.familyRanks) || !Arrays.equals(x.dims,y.dims) ||
				!x.subsetSha256.equals(y.subsetSha256) || !Arrays.equals(x.outputNames,y.outputNames) ||
				!Arrays.equals(x.outputUnits,y.outputUnits) || !Arrays.equals(x.netBytes,y.netBytes)){
				throw new IOException("Size replacement changed ordinary member "+i);
			}
		}
		assert(subnet(131).expectedInputs==214 && replacement.subnet(131).expectedInputs==214) :
			"loadV17 validates the schema5 size observation width before an eleven-column replacement is admitted";
	}

	/** A six-column RNA update cannot change another model or any observation definition. */
	void requireRnaReplacement(final MagQCNetBundle replacement) throws IOException{
		if(replacement==null || !v193Layout() || !replacement.v193Layout() || size()!=133 || replacement.size()!=133){
			throw new IOException("RNA replacement requires complete V193 bundles");
		}
		final Map<String,String> a=new LinkedHashMap<String,String>(metadata),b=new LinkedHashMap<String,String>(replacement.metadata);
		for(final String key:new String[]{"canonical_payload_sha256","release_manifest_values_b64","release_manifest_sha256"}){a.remove(key);b.remove(key);}
		if(!a.equals(b)){throw new IOException("RNA replacement changed frozen bundle metadata");}
		for(int i=0;i<size();i++){
			final Subnet x=subnet(i),y=replacement.subnet(i);
			if(!x.id.equals(y.id) || !x.type.equals(y.type) || !x.name.equals(y.name) || x.order!=y.order ||
				x.numObs!=y.numObs || x.expectedInputs!=y.expectedInputs || x.expectedOutputs!=y.expectedOutputs || x.seed!=y.seed ||
				!Arrays.equals(x.familyRanks,y.familyRanks) || !Arrays.equals(x.dims,y.dims) ||
				!x.subsetSha256.equals(y.subsetSha256) || !Arrays.equals(x.outputNames,y.outputNames) ||
				!Arrays.equals(x.outputUnits,y.outputUnits) || i!=125 && !Arrays.equals(x.netBytes,y.netBytes)){
				throw new IOException("RNA replacement changed another member or its observation contract: "+i);
			}
		}
		if(!subnet(125).id.equals("rrna") || !subnet(125).type.equals("rna_v193") || subnet(125).expectedInputs!=120){
			throw new IOException("The six RNA columns require the original member125/120-input layout");
		}
	}

	/**
	 * Immutable training input definition. Scale order follows MagQCVectorMaker.computeContext:
	 * log2(bp), log2(1+CDS), mean gene length, and gene-length standard deviation.
	 * Training-label provenance identifies the source of the vocabulary, not deployment labels.
	 */
	public static final class FrozenInputs {
		private FrozenInputs(String vocabulary,String scales) throws IOException {
			final String[] names=vocabulary.split(",",-1);
			final HashSet<String> seen=new HashSet<String>();
			for(String name : names){
				if(name.isEmpty() || !name.equals(name.trim()) || name.indexOf('\n')>=0 ||
						name.indexOf('\r')>=0 || name.indexOf('\t')>=0 || !seen.add(name)){
					throw new IOException("Frozen phylum vocabulary contains an empty, duplicate or malformed name");
				}
			}
			if(!"other".equals(names[names.length-1])){
				throw new IOException("Frozen phylum vocabulary must end with the other column");
			}
			phyla=Collections.unmodifiableList(Arrays.asList(names));
			final String[] values=scales.split(",",-1);
			if(values.length!=4){throw new IOException("Frozen context requires four normalization scales");}
			final double[] parsed=new double[4];
			try{
				for(int i=0; i<parsed.length; i++){
					parsed[i]=Double.parseDouble(values[i]);
					if(!Double.isFinite(parsed[i]) || parsed[i]<=0){
						throw new IOException("Frozen context scale must be finite and positive at index "+i);
					}
				}
			}catch(NumberFormatException e){throw new IOException("Malformed frozen context scale",e);}
			meanLog2Bp=parsed[0]; meanLog2Cds=parsed[1];
			meanGeneLength=parsed[2]; meanGeneLengthStd=parsed[3];
		}

		/** Exact ordered columns, including the final other column; callers cannot mutate them. */
		public List<String> phyla(){return phyla;}

		/** Rejects equal-width but differently ordered vocabularies before they can alter inference. */
		public void requireVocabulary(List<String> actual) throws IOException {
			if(!phyla.equals(actual)){throw new IOException("Phylum vocabulary differs from the frozen training column order");}
		}

		private final List<String> phyla;
		public final double meanLog2Bp,meanLog2Cds,meanGeneLength,meanGeneLengthStd;
	}

	/** Returns validated frozen inputs, rejecting historical bundles that lack training scales. */
	public FrozenInputs requireFrozenInputs() throws IOException {return frozenInputs(metadata);}

	/** Validates the declared input semantics independently of the bundle's internal hash. */
	private static FrozenInputs frozenInputs(Map<String,String> md) throws IOException {
		if(!FROZEN_INPUT_SCHEMA.equals(md.get("input_definition")) ||
				!"raw_count".equals(md.get("subnet_observation_transform")) ||
				!"quickclade_labels".equals(md.get("taxonomy_source")) ||
				!"FROZEN_TRAINING".equals(md.get("context_constants")) ||
				!join(CONTEXT_ORDER,",").equals(md.get("context_order_values")) ||
				!join(DOMAIN_VOCAB,",").equals(md.get("domain_vocab_values"))){
			throw new IOException("Missing or unsupported frozen gene-subnet input definition");
		}
		final String source=req(md,"taxonomy_source_sha80"),vocab=req(md,"phylum_vocabulary_sha80");
		if(!source.matches("[0-9a-f]{20}") || !vocab.matches("[0-9a-f]{20}")){
			throw new IOException("Frozen taxonomy provenance requires sha80 digests");
		}
		final String vocabulary=req(md,"phylum_vocab_values");
		if(!vocab.equals(digest((vocabulary.replace(',','\n')+"\n").getBytes(UTF8),CURRENT_HASH_ALGORITHM))){
			throw new IOException("Frozen phylum vocabulary values disagree with their sha80");
		}
		final byte[] evidence=decode(req(md,"context_scale_source_b64"),"context scale evidence");
		if(!digest(evidence,CURRENT_HASH_ALGORITHM).equals(req(md,"context_scale_source_sha80"))){
			throw new IOException("Frozen context scale evidence sha80 mismatch");
		}
		final String scales=req(md,"context_normalization_values");
		if(!scales.equals(readRecoveredScales(evidence))){throw new IOException("Frozen context scales differ from their evidence");}
		return new FrozenInputs(vocabulary,scales);
	}

	/** Checks every embedded net against the frozen raw-count, phylum and 17-context input layout. */
	private static void requireFrozenWidths(FrozenInputs inputs,List<Subnet> records) throws IOException {
		assert(inputs!=null && records!=null) : "Frozen input widths require a validated input definition and subnet records";
		for(Subnet subnet : records){
			if(subnet.expectedInputs!=subnet.numObs+inputs.phyla().size()+MagQCVectorMaker.SHARED_CONTEXT_WIDTH){
				throw new IOException(subnet.id+": frozen input definition does not match network width");
			}
		}
	}

	/** Reads the single native recovery-table tuple from the same bytes whose digest is checked. */
	private static String readRecoveredScales(byte[] bytes) throws IOException {
		final String header="#count\tmean_log2bp\tmean_log2cds\tmean_glen\tmean_glenStd\tusable_line\tlabels_line";
		final parse.LineParser1 parser=new parse.LineParser1((byte)'\t');
		boolean headerSeen=false;
		String tuple=null;
		for(int start=0; start<bytes.length;){
			int end=start;
			while(end<bytes.length && bytes[end]!='\n'){end++;}
			final byte[] line=Arrays.copyOfRange(bytes,start,end);
			start=end+1;
			if(line.length==0){continue;}
			if(!headerSeen){
				if(!Arrays.equals(line,header.getBytes(UTF8))){throw new IOException("Unexpected context scale evidence header");}
				headerSeen=true;
				continue;
			}
			if(tuple!=null){throw new IOException("Context scale evidence must contain exactly one tuple");}
			parser.set(line);
			if(parser.terms()!=7){throw new IOException("Context scale evidence requires seven fields");}
			try{
				if(parser.parseInt(0)<=0){throw new IOException("Context scale evidence count must be positive");}
				final StringBuilder result=new StringBuilder();
				for(int i=1; i<=4; i++){
					final double value=Double.parseDouble(parser.parseString(i));
					if(!Double.isFinite(value) || value<=0){throw new IOException("Invalid context scale in evidence");}
					if(i>1){result.append(',');}
					result.append(value);
				}
				tuple=result.toString();
			}catch(NumberFormatException e){throw new IOException("Malformed context scale evidence",e);}
		}
		if(tuple==null){throw new IOException("Missing context scale evidence tuple");}
		return tuple;
	}

	/** Reads and authenticates a small metadata input before its contents affect packing. */
	private static byte[] pinnedBytes(Map<String,String> args,String pathKey,String pinKey) throws IOException {
		final byte[] bytes=Files.readAllBytes(Paths.get(req(args,pathKey)));
		final String pin=req(args,pinKey);
		if(!pin.matches("[0-9a-f]{20}") || !pin.equals(digest(bytes,CURRENT_HASH_ALGORITHM))){
			throw new IOException(pathKey+" sha80 mismatch");
		}
		return bytes;
	}

	/** Verifies the stored transport pin, then returns decoded CellNet bytes for embedding. */
	static byte[] pinnedLooseNet(Map<String,String> args,String pathKey,String pinKey) throws IOException{
		final Path path=Paths.get(req(args,pathKey));
		final String pin=req(args,pinKey);
		final byte[] stored=readStoredLooseNet(path);
		if(!pin.matches("[0-9a-f]{20}") || !pin.equals(DigestSuffix.bytes(stored))){
			throw new IOException(pathKey+" stored sha80 mismatch");
		}
		return decodeLooseNet(path,stored);
	}

	/**
	 * Reads a loose network in plain text or gzip/BGZF compressed transport form.
	 *
	 * Recognizes .gz, .gzip, .bgz and .bgzip case-insensitively. The returned bytes
	 * are the decoded CellNet payload.
	 */
	static byte[] readLooseNet(final Path path) throws IOException{
		return decodeLooseNet(path,readStoredLooseNet(path));
	}

	/** Reads the exact stored loose-network transport bytes once before hashing or decoding. */
	private static byte[] readStoredLooseNet(final Path path) throws IOException{
		assert(path!=null) : "Loose/bundle identity verification needs a concrete selected CellNet path";
		return readLooseBytes(Files.newInputStream(path),path.toString());
	}

	/**
	 * Decodes a stored snapshot held read-only for the call, preserving pin-to-payload identity.
	 *
	 * Does not reopen the path. Plain transport returns the supplied array.
	 * Compressed transport returns a new array.
	 */
	private static byte[] decodeLooseNet(final Path path, final byte[] stored) throws IOException{
		assert(path!=null) : "Loose/bundle decompression needs a selected CellNet path for suffix detection";
		assert(stored!=null) : "Loose/bundle decompression reads from one previously-hashed stored snapshot";
		if(!compressedLooseNet(path)){return stored;}
		return readLooseBytes(new BgzfInputStream(new ByteArrayInputStream(stored)),
			path.toString()+" decoded");
	}

	/** Reads one owned stream into a bounded ByteBuilder and owns stream closure. */
	private static byte[] readLooseBytes(final InputStream in, final String label) throws IOException{
		final ByteBuilder out=new ByteBuilder(8192);
		final byte[] buffer=new byte[8192];
		long total=0;
		try(final InputStream owned=in){
			for(int len=owned.read(buffer); len>=0; len=owned.read(buffer)){
				if(len>0){
					total+=len;
					if(total>ByteBuilder.MAXLEN){throw new IOException(label+" exceeds ByteBuilder capacity");}
					out.append(buffer,0,len);
				}
			}
		}
		return out.toBytes();
	}

	/** Mirrors the loose transport suffixes produced by the V19 selected-reference workflow. */
	private static boolean compressedLooseNet(final Path path){
		final String name=path.getFileName().toString().toLowerCase(Locale.ROOT);
		return name.endsWith(".gz") || name.endsWith(".gzip") || name.endsWith(".bgz") || name.endsWith(".bgzip");
	}

    /** Fails closed unless the consumer's family-list bytes are exactly the pinned release bytes. */
    public void requireFamilyList(java.nio.file.Path familyList) throws IOException {
        final byte[] bytes=MagQCTextResource.bytes(familyList.toString());
        if(!digest(bytes,metadata("hash_algorithm")).equals(metadata("family_list_sha256"))) {
            throw new IOException("bundle family_list_sha256 does not match "+familyList);
        }
    }

    /**
     * Binds this bundle to an independently supplied release manifest and its sha80 pin.
     * Matching a self-declared block count is insufficient: a coherently shortened bundle
     * must still fail against the original release bytes. The caller supplies the pin from
     * its release record, never from this bundle's own metadata.
     * @param release independently published ordered manifest
     * @param expectedSha80 canonical sha80 of that manifest
     * @throws IOException if the pin or embedded release differs
     */
    public void requireReleaseManifest(Path release,String expectedSha80) throws IOException {
        final byte[] bytes=MagQCTextResource.bytes(release.toString());
        requireReleasePin(bytes,expectedSha80);
        if(!digest(bytes,metadata("hash_algorithm")).equals(metadata("release_manifest_sha256")) ||
                !Arrays.equals(bytes,decode(metadata("release_manifest_values_b64"),"release manifest"))){
            throw new IOException("external release manifest mismatch");
        }
    }

	/**
	 * Applies the shared consumer release rule. Frozen releases require an external manifest
	 * and pin; only historical unfrozen fixtures retain the original 176-entry count rule.
	 */
	public void requireConsumerRelease(Path release,String expectedSha80) throws IOException {
		if(metadata("input_definition")==null && size()!=176){
			throw new IOException("Historical unfrozen consumers require 176 subnets");
		}
		if(release==null && expectedSha80==null){
			if(metadata("input_definition")!=null){throw new IOException("Frozen bundle requires subnetmanifest and subnetmanifestsha80");}
			return;
		}
		if(release==null || expectedSha80==null){throw new IOException("subnetmanifest and subnetmanifestsha80 must be supplied together");}
		requireReleaseManifest(release,expectedSha80);
	}

    /** Checks the external pin before using a manifest to determine the accepted subnet set. */
    private static void requireReleasePin(byte[] bytes,String expectedSha80) throws IOException {
        if(expectedSha80==null || !expectedSha80.matches("[0-9a-f]{20}")){
            throw new IOException("subnetmanifestsha80 must be 20 lowercase hexadecimal characters");
        }
        if(!digest(bytes,CURRENT_HASH_ALGORITHM).equals(expectedSha80)){
            throw new IOException("independent release manifest sha80 mismatch");
        }
    }

    public static void main(String[] args) throws Exception {
        if(args.length<1) throw new IllegalArgumentException("Usage: pack|packv14|packv16|packv17|packv19|packv193|verify|list key=value ...; selftest. packv17 accepts subnetcaps=none|decoded (default none)");
        final String command=args[0].toLowerCase();
        final Map<String,String> a=parseArgs(args, 1);
        if(a.containsKey("subnetcaps") && !command.equals("packv17")){
            throw new IllegalArgumentException("subnetcaps applies only to packv17");
        }
		if("selftest".equals(command)){
			if(!a.isEmpty()){throw new IllegalArgumentException("Bundle selftest accepts no producer arguments");}
			// Developer fixtures depend on corpus-building tools, which ordinary
			// bundle loading must not require at compile time or startup.
			try{
				Class.forName("test.prot.MagQCNetBundleSpecialTest").getMethod("main", String[].class)
					.invoke(null, (Object)new String[0]);
			}catch(ClassNotFoundException failure){
				throw new IllegalStateException("Bundle selftest requires the developer test classes. "+
					"Compile the complete BBTools source tree, including current/test/, to run it.", failure);
			}catch(java.lang.reflect.InvocationTargetException failure){
				final Throwable cause=failure.getCause();
				if(cause instanceof Error){throw (Error)cause;}
				if(cause instanceof Exception){throw (Exception)cause;}
				throw failure;
			}
		}
        else if("pack".equals(command)) pack(a);
		else if("packv14".equals(command)) packV14(a);
		else if("packv16".equals(command)) packV16(a);
		else if("packv17".equals(command)) packV17(a);
		else if("packv19".equals(command)) packV19(a);
		else if("packv193".equals(command)) packV193(a);
        else if("sanitize".equals(command)) sanitizeRelease(a);
        else if("verify".equals(command)) verify(a);
        else if("list".equals(command)) list(a);
        else throw new IllegalArgumentException("Unknown command: "+args[0]);
    }

    /**
     * Repackages an authenticated bundle after removing machine-specific paths
     * from its recorded roots and command headers. Numeric model bytes are never
     * decoded/re-encoded. The normal writer recomputes and validates every pin.
     */
    public static void sanitizeRelease(Map<String,String> args) throws Exception {
        final Path in=requiredPath(args,"in"), out=requiredPath(args,"out");
        final String pin=req(args,"insha80");
        if(!pin.matches("[0-9a-f]{20}") || !pin.equals(DigestSuffix.file(in.toString()))){
            throw new IOException("Input bundle does not match the independently supplied sha80");
        }
        if(Files.exists(out)){throw new IOException("Refusing to replace existing sanitized bundle: "+out);}
        final MagQCNetBundle original=loadMultiOutput(in);
        final LinkedHashMap<String,String> md=new LinkedHashMap<String,String>(original.metadata);
        md.put("input_root_recorded",".");
        md.put("subset_root_recorded","subsets");
        final ArrayList<Subnet> records=new ArrayList<Subnet>(original.size());
        for(Subnet s:original.subnets){
            final byte[] net=portableCommands(s.netBytes);
            records.add(new Subnet(s.id,s.type,s.name,s.order,s.numObs,s.expectedInputs,s.expectedOutputs,
                    s.seed,s.familyRanks,s.dims,net,digest(net,md.get("hash_algorithm")),s.subsetSha256,
                    s.looseNetName,s.looseSubsetName,s.master,s.outputNames,s.outputUnits,s.dense,
                    s.density,s.density1,s.blockSize,s.caps!=null));
        }
        md.put("canonical_payload_sha256",canonicalHash(md,records));
        writeAtomic(out,md,records);
        final MagQCNetBundle checked=loadMultiOutput(out);
        if(checked.size()!=original.size()){throw new IOException("Sanitization changed the subnet count");}
        for(int i=0;i<checked.size();i++){
            if(!Arrays.equals(portableCommands(original.subnet(i).netBytes),checked.subnet(i).netBytes)){
                throw new IOException("Sanitization changed bytes outside permitted command paths: subnet="+i);
            }
        }
        System.out.println("MAGQC_BUNDLE_SANITIZE_PASS count="+checked.size()+
                " semantic_sha80="+displaySha80(checked.metadata("canonical_payload_sha256")));
    }

    /** Leaves all body bytes and non-command headers intact; only absolute command operands lose directories. */
    public static byte[] portableCommands(byte[] bytes) throws IOException {
        final ByteArrayOutputStream out=new ByteArrayOutputStream(bytes.length);
        int start=0;
        while(start<bytes.length){
            int end=start;
            while(end<bytes.length && bytes[end]!='\n'){end++;}
            if(end>start && bytes[start]!='#' && !(end-start==1 && bytes[start]=='\r')){break;}
            if(end-start>=4 && bytes[start]=='#' && bytes[start+1]=='C' && bytes[start+2]=='L' && bytes[start+3]==' '){
                final String[] fields=new String(bytes,start,end-start,UTF8).split(" ",-1);
                for(int i=1;i<fields.length;i++){
                    final int eq=fields[i].indexOf('=');
                    final String prefix=eq<0 ? "" : fields[i].substring(0,eq+1);
                    final String value=fields[i].substring(eq+1);
                    if(value.startsWith("/") || (value.length()>2 && value.charAt(1)==':' && value.charAt(2)=='\\')){
                        final int slash=Math.max(value.lastIndexOf('/'),value.lastIndexOf('\\'));
                        if(slash==value.length()-1){throw new IOException("Recorded command path has no basename: "+fields[i]);}
                        fields[i]=prefix+value.substring(slash+1);
                    }
                }
                out.write(String.join(" ",fields).getBytes(UTF8));
                if(end<bytes.length){out.write('\n');}
            }else{out.write(bytes,start,end-start+(end<bytes.length ? 1 : 0));}
            start=end+(end<bytes.length ? 1 : 0);
        }
        out.write(bytes,start,bytes.length-start);
        return out.toByteArray();
    }

	/** Packs the selected best net for each release-manifest subnet and atomically publishes it. */
	public static void packV14(Map<String, String> a) throws Exception{
		final Path basePath=requiredPath(a, "base"), out=requiredPath(a, "out");
		if(!DigestSuffix.file(basePath.toString()).equals(DigestSuffix.requireSuffix(req(a, "basesha80"), "base bundle"))){
			throw new IOException("Base bundle pin mismatch");
		}
		if(Files.exists(out)){throw new IOException("Refusing to replace a v1.4 bundle");}
		final MagQCNetBundle base=loadMultiOutput(basePath);
		if(base.size()!=131 || !CURRENT_HASH_ALGORITHM.equals(base.metadata("hash_algorithm"))){
			throw new IOException("V1.4 packing requires the pinned131-member sha80 base");
		}
		base.requireFrozenInputs();
		final Map<String, String> parameters=MagQCV14Contract.parse(pinnedBytes(a, "v14metadata", "v14metadatasha80"));
		final MagQCV14Contract contract=new MagQCV14Contract(parameters);
		final byte[] release=MagQCTextResource.bytes(req(a, "subnetmanifest"));
		requireReleasePin(release, req(a, "subnetmanifestsha80"));
		final Map<String, AggRow> replacements=a.containsKey("aggmanifest") ? readAgg(requiredPath(a, "aggmanifest")) : null;
		if(replacements==null && !contract.fixture){throw new IOException("Production packing requires the selected131-net aggmanifest");}
		if(replacements!=null && replacements.size()!=131){throw new IOException("Expected131 replacement ordinary networks");}
		final List<ReleaseRow> baseRows=parseReleaseBytes(decode(base.metadata("release_manifest_values_b64"), "base release"));
		final ArrayList<Subnet> records=new ArrayList<Subnet>(132);
		for(int i=0; i<131; i++){
			final Subnet old=base.subnet(i);
			if(old.expectedOutputs!=4){throw new IOException("Base ordinary member must have four outputs");}
			byte[] bytes=old.netBytes;String name=old.looseNetName;
			if(replacements!=null){
				final AggRow row=replacements.get(old.id);
				if(row==null || !row.type.equals(old.type) || row.numObs!=old.numObs){throw new IOException("Replacement observation identity differs: "+old.id);}
				requireReplacementSubset(a, old, row, baseRows.get(i).subsetPath);
				final Path path=resolve(requiredPath(a, "netroot"), row.netPath);
				bytes=Files.readAllBytes(path);name=path.getFileName().toString();
				if(row.expectedInputs>=0 && row.expectedInputs!=old.expectedInputs+contract.ordinaryExtra){throw new IOException("Replacement manifest width differs");}
			}
			final CellNet net=parseNet(bytes, old.id); final int[] dims=parseDims(bytes, old.id);
			if(net.numInputs()!=old.expectedInputs+contract.ordinaryExtra || net.numOutputs()!=4){throw new IOException("Replacement network width differs: "+old.id);}
			final float[] density=parseDensities(bytes, old.id);
			records.add(new Subnet(old.id, old.type, old.name, i, old.numObs, net.numInputs(), 4, parseSeed(bytes, old.id),
				old.familyRanks, dims, bytes, digest(bytes, CURRENT_HASH_ALGORITHM), old.subsetSha256, name, old.looseSubsetName,
				net, FOUR_OUTPUT_NAMES, FOUR_OUTPUT_UNITS, parseDenseFlag(bytes, old.id), density[0], density[1], parseBlockSize(bytes, old.id)));
		}
		final Path sizePath=requiredPath(a, "sizenet");
		final byte[] bytes=pinnedBytes(a, "sizenet", "sizenetsha80");
		final CellNet net=parseNet(bytes, "size"); final int[] dims=parseDims(bytes, "size");
		if(net.numInputs()!=213 || net.numOutputs()!=10){throw new IOException("Size network must be213 inputs and ten outputs");}
		contract.requireActivations(bytes, dims);
		final float[] density=parseDensities(bytes, "size");
		records.add(new Subnet("size", "size", "size", 131, 100, 213, 10, parseSeed(bytes, "size"), null, dims, bytes,
			digest(bytes, CURRENT_HASH_ALGORITHM), "-", sizePath.getFileName().toString(), "-", net,
			MagQCV14Contract.NAMES, MagQCV14Contract.UNITS, parseDenseFlag(bytes, "size"), density[0], density[1], parseBlockSize(bytes, "size")));
		final LinkedHashMap<String, String> md=new LinkedHashMap<String, String>(base.metadata);
		md.putAll(parameters);
		md.put("schema_version", "3");md.put("subnet_count", "132");md.put("output_semantics", SCHEMA3_OUTPUT_SEMANTICS);
		md.put("ordinary_release_manifest_values_b64", base.metadata("release_manifest_values_b64"));
		md.put("ordinary_release_manifest_sha80", base.metadata("release_manifest_sha256"));
		md.put("release_manifest_values_b64", b64(release));md.put("release_manifest_sha256", digest(release, CURRENT_HASH_ALGORITHM));
		requireV14Layout(md, records, contract);
		md.put("canonical_payload_sha256", canonicalHash(md, records));
		writeAtomic(out, md, records);
		System.out.println("MAGQC_V14_BUNDLE_PACK_PASS members=132 ordinary=131 size_outputs=10 fixture="+contract.fixture);
	}

	/** Replaces only ordinary models and preserves the authenticated schema3 size member exactly. */
	public static void packV16(Map<String,String> a) throws Exception{
		packVersioned(a, false);
	}

	/** Replaces all ordinary and size networks for the explicit v1.7 input/label contract. */
	public static void packV17(Map<String,String> a) throws Exception{
		packVersioned(a, true);
	}

	/** Shared packing retains every frozen observation rank while requiring the selected version's widths. */
	private static void packVersioned(Map<String,String> a, boolean v17) throws Exception{
		assert(a!=null) : "Versioned packing requires explicit model/resource arguments before activation admission";
		final String capArgument=a.get("subnetcaps");
		if(capArgument!=null && (!v17 || !(capArgument.equals("none") || capArgument.equals("decoded")))){
			throw new IOException("subnetcaps=none|decoded requires schema5 packing");
		}
		final boolean capped="decoded".equals(capArgument);
		final String sizeActivations=a.get("sizeactivations");
		if(sizeActivations!=null && (!v17 || !sizeActivations.equals("rslog"))){
			throw new IOException("sizeactivations=rslog is an explicit schema5 replacement-size profile");
		}
		final Path basePath=requiredPath(a,"base"),out=requiredPath(a,"out");
		final String basePin=DigestSuffix.requireSuffix(req(a,"basesha80"),"base bundle");
		if(!basePin.equals(DigestSuffix.file(basePath.toString())) || Files.exists(out)){
			throw new IOException("Schema4 requires a pinned schema3 base and a fresh output");
		}
		final MagQCNetBundle base=loadV14(basePath);
		if(v17 && base.v14Contract().ordinaryExtra!=10){throw new IOException("Schema5 requires the complete ten-feature schema3 base");}
		final byte[] release=MagQCTextResource.bytes(req(a,"subnetmanifest"));
		requireReleasePin(release,req(a,"subnetmanifestsha80"));
		final Map<String,AggRow> replacements=readAgg(requiredPath(a,"aggmanifest"));
		if(replacements.size()!=131){throw new IOException("Schema4 requires exactly131 replacement ordinary networks");}
		final List<ReleaseRow> oldRows=parseReleaseBytes(decode(base.metadata("release_manifest_values_b64"),"base release"));
		final ArrayList<Subnet> records=new ArrayList<Subnet>(132);
		for(int i=0;i<131;i++){
			final Subnet old=base.subnet(i);
			final AggRow row=replacements.get(old.id);
			if(row==null || !row.type.equals(old.type) || row.numObs!=old.numObs){throw new IOException("Replacement observation identity differs: "+old.id);}
			requireReplacementSubset(a,old,row,oldRows.get(i).subsetPath);
			final Path path=resolve(requiredPath(a,"netroot"),row.netPath);
			final byte[] bytes=Files.readAllBytes(path);
			final CellNet net=parseNet(bytes,old.id);
			final int[] dims=parseDims(bytes,old.id);
			final int inputs=old.expectedInputs+(v17 ? 1 : 0);
			if(net.numInputs()!=inputs || net.numOutputs()!=6 ||
				(row.expectedInputs>=0 && row.expectedInputs!=inputs)){
				throw new IOException("Schema4 replacement input/output width differs: "+old.id);
			}
			final float[] density=parseDensities(bytes,old.id);
			records.add(new Subnet(old.id,old.type,old.name,i,old.numObs,inputs,6,parseSeed(bytes,old.id),
				old.familyRanks,dims,bytes,digest(bytes,CURRENT_HASH_ALGORITHM),old.subsetSha256,path.getFileName().toString(),
				old.looseSubsetName,net,SIX_OUTPUT_NAMES,SIX_OUTPUT_UNITS,parseDenseFlag(bytes,old.id),density[0],density[1],parseBlockSize(bytes,old.id),capped));
		}
		final LinkedHashMap<String,String> md=new LinkedHashMap<String,String>(base.metadata);
		if(capped){md.put("subnet_output_cap_profile",CAP_PROFILE);}
		if(sizeActivations!=null){
			md.put("size_output_activation_profile", "all_rslog_v1");
			md.put("size_output_activations", "RSLOG,RSLOG,RSLOG,RSLOG,RSLOG,RSLOG,RSLOG,RSLOG,RSLOG,RSLOG");
		}
		if(v17){
			final byte[] bytes=pinnedBytes(a,"sizenet","sizenetsha80");
			final CellNet net=parseNet(bytes,"size"); final int[] dims=parseDims(bytes,"size");
			if(net.numInputs()!=214 || net.numOutputs()!=10){throw new IOException("Schema5 size model requires214 inputs and ten outputs");}
			new MagQCV14Contract(md).requireActivations(bytes,dims);
			final float[] density=parseDensities(bytes,"size");
			records.add(new Subnet("size","size","size",131,100,214,10,parseSeed(bytes,"size"),null,dims,bytes,
				digest(bytes,CURRENT_HASH_ALGORITHM),"-",requiredPath(a,"sizenet").getFileName().toString(),"-",net,
				MagQCV14Contract.NAMES,MagQCV14Contract.UNITS,parseDenseFlag(bytes,"size"),density[0],density[1],parseBlockSize(bytes,"size"),capped));
			md.put("schema_version","5"); md.put("output_semantics",capped ? CAPPED_SCHEMA5_OUTPUT_SEMANTICS : SCHEMA5_OUTPUT_SEMANTICS);
			md.put("v17_base_bundle_sha80",basePin);
			md.put("v17_tracked_ratio",MagQCV17Features.DEFINITION);
			md.put("v17_ratio_position","ordinary_suffix,size_suffix,composite_suffix");
			md.put("v17_completeness_labels","cds_rrna_trna");
		}else{
			// Schema4 alone retains the old size payload byte-for-byte.
			records.add(base.subnet(131));
			md.put("schema_version","4"); md.put("output_semantics",SCHEMA4_OUTPUT_SEMANTICS);
			md.put("v16_base_bundle_sha80",basePin); md.put("v16_size_net_sha80",base.subnet(131).netSha256);
		}
		if(parseMultioutputFlag(a.get("fixture"))){md.put("v14_fixture", "true");}
		md.put("release_manifest_values_b64",b64(release)); md.put("release_manifest_sha256",digest(release,CURRENT_HASH_ALGORITHM));
		requireV14Layout(md,records,new MagQCV14Contract(md));
		md.put("canonical_payload_sha256",canonicalHash(md,records));
		writeAtomic(out,md,records);
		System.out.println((v17 ? "MAGQC_V17_BUNDLE_PACK_PASS" : "MAGQC_V16_BUNDLE_PACK_PASS")+
			" ordinary=131 learned_outputs=6 composite_features=8 size_outputs=10");
	}

	/**
	 * Immutable observation contract, usable before any subnet weights exist.
	 *
	 * Applies to schemas 6 and 7. Ordinary order is zero-based and excludes the
	 * terminal size member. Family ranks retain full-reference coordinates. Array
	 * accessors return copies.
	 */
	public static final class V19Inputs {
		private V19Inputs(final LinkedHashMap<String,String> md, final ArrayList<V19Member> members,
				final int[][] ranks, final int[] ids, final boolean[] enabled, final FrozenInputs frozen, final String projectionPin) throws IOException{
			assert(members.size()==133 && ranks.length==132 && ids.length==enabled.length) :
				"openV19Inputs validates the complete roster and full-family mask before publishing the immutable view";
			metadata=new LinkedHashMap<String,String>(md); this.members=new ArrayList<V19Member>(members);
			this.ranks=ranks; familyIds=ids.clone(); this.enabled=enabled.clone(); this.frozen=frozen;
			contract=new MagQCV14Contract(md);
			this.projectionPin=projectionPin;
		}
		public int ordinarySize(){return 132;}
		public int familyCount(){return familyIds.length;}
		public int familyId(final int rank){return familyIds[rank];}
		public String metadata(final String key){return metadata.get(key);}
		public boolean v193Layout(){return "7".equals(metadata.get("schema_version"));}
		public String id(final int order){return ordinary(order).id;}
		public String type(final int order){return ordinary(order).type;}
		public int observations(final int order){return ordinary(order).numObs;}
		public int inputWidth(final int order){return ordinary(order).expectedInputs;}
		public String populationType(final int order){return ordinary(order).populationType;}
		/** The composer's global/all is the typed table's canonical global/- population. */
		public String populationName(final int order){
			final V19Member member=ordinary(order);
			return "global".equals(member.populationType) ? "-" : member.populationName;
		}
		public int[] familyRanks(final int order){ordinary(order); return ranks[order]==null ? null : ranks[order].clone();}
		public boolean[] enabledFamilies(){return enabled.clone();}
		public FrozenInputs frozenInputs(){return frozen;}
		public String projectionPin(){return projectionPin;}
		private V19Member ordinary(final int order){
			if(order<0 || order>=ordinarySize()){throw new IllegalArgumentException("Ordinary subnet order outside training layout: "+order);}
			return members.get(order);
		}
		private final LinkedHashMap<String,String> metadata;
		private final ArrayList<V19Member> members;
		private final int[][] ranks;
		private final int[] familyIds;
		private final boolean[] enabled;
		private final FrozenInputs frozen;
		private final String projectionPin;
		final MagQCV14Contract contract;
	}

	/** Authenticates the composition and every subset once, without constructing or reading a CellNet.
	 * The context must already name the intended requiredness and size resources; this method
	 * never silently replaces their pins with newly supplied resources. */
	public static V19Inputs openV19Inputs(final Map<String,String> a) throws Exception{
		return openV19Inputs(a,false);
	}

	/** Authenticates the V19.3 composition with rrna widened to the thirteen appended generic RNAs. */
	public static V19Inputs openV193Inputs(final Map<String,String> a) throws Exception{
		return openV19Inputs(a,true);
	}

	private static V19Inputs openV19Inputs(final Map<String,String> a, final boolean v193) throws Exception{
		if(a==null){throw new IllegalArgumentException("Schema6 inputs require explicit pinned artifacts");}
		final String schemaName=v193 ? "Schema7" : "Schema6";
		final byte[] release=MagQCTextResource.bytes(req(a,"subnetmanifest"));
		requireSha80(release,req(a,"subnetmanifestsha80"),"schema6 release manifest");
		final byte[] ordinary=MagQCTextResource.bytes(req(a,"ordinarymanifest"));
		requireSha80(ordinary,req(a,"ordinarymanifestsha80"),"schema6 ordinary manifest");
		final byte[] membership=MagQCTextResource.bytes(req(a,"membership"));
		requireSha80(membership,req(a,"membershipsha80"),"schema6 membership layout");
		final byte[] familyLayout=MagQCTextResource.bytes(req(a,"familyinputlayout"));
		requireSha80(familyLayout,req(a,"familyinputlayoutsha80"),"schema6 family-input layout");
		final byte[] context=MagQCTextResource.bytes(req(a,"context"));
		requireSha80(context,req(a,"contextsha80"),"schema6 context contract");
		final Path subsetRoot=requiredPath(a,"subsetroot");
		final LinkedHashMap<String,String> contextValues=parseV19Context(context);
		final MagQCFamilyProjectionTables projection=new MagQCFamilyProjectionTables(requiredPath(a,"projectionreceipt"),
			req(a,"projectionreceiptsha80"));
		requireV19Projection(projection);
		final ArrayList<V19Member> members=parseV19Membership(membership);
		final ArrayList<V19OrdinaryPopulation> ordinaryPopulation=parseV19OrdinaryPopulation(ordinary);
		final byte[] familyBytes=Files.readAllBytes(requiredPath(a,"familylist"));
		if(!Arrays.equals(familyBytes,Files.readAllBytes(projection.familyList()))){
			throw new IOException(schemaName+" family list differs from the authenticated projection");
		}
		final String familyValues=readFamilyRepIds(familyBytes);
		final int[] familyIds=v19FamilyIds(projection);
		final int[] enabledRanks=projection.enabledRanks();
		parseV19FamilyInputLayout(familyLayout,familyValues.split(",",-1),familyIds,enabledRanks);
		final HashSet<Integer> enabledSet=new HashSet<Integer>();
		for(int rank:enabledRanks){enabledSet.add(rank);}
		final List<ReleaseRow> releases=parseReleaseBytes(release), ordinaryRows=v19OrdinaryReleasePrefix(members,ordinaryPopulation);
		if(members.size()!=133 || releases.size()!=133 || ordinaryRows.size()!=132){
			throw new IOException(schemaName+" requires 133 full members and 132 ordinary members");
		}
		final int[][] ranksByMember=new int[132][];
		final int[] rankOwner=new int[familyIds.length];
		final TreeSet<Integer> familyUniverse=new TreeSet<Integer>();
		final HashSet<String> seenIds=new HashSet<String>();
		for(int i=0; i<members.size(); i++){
			final V19Member member=members.get(i); final ReleaseRow rr=releases.get(i);
			if(!seenIds.add(member.id) || member.order!=i || !member.id.equals(rr.id) || !member.type.equals(rr.type) ||
					!member.subset.equals(rr.subsetPath) || member.outputs!=rr.expectedOutputs){
				throw new IOException(schemaName+" release/membership order differs at "+i);
			}
			final boolean size=i==132;
			if(size){
				if(!member.id.equals("size") || !member.type.equals("size") || !member.subset.equals("-") ||
						!member.subsetSha80.equals("-") || !member.populationType.equals("global") || !member.populationName.equals("all") ||
						member.outputs!=10 || member.numObs!=100 || member.expectedInputs!=214){
					throw new IOException(schemaName+" terminal size member differs");
				}
			}else{
				if(member.outputs!=6 || ordinaryRows.get(i).expectedOutputs!=6 || !member.id.equals(ordinaryRows.get(i).id) ||
						!member.type.equals(ordinaryRows.get(i).type) || !member.subset.equals(ordinaryRows.get(i).subsetPath)){
					throw new IOException(schemaName+" ordinary manifest differs at "+i);
				}
				if(member.numObs<1 || member.expectedInputs!=member.numObs+103 ||
						!("global".equals(member.populationType) && "all".equals(member.populationName) ||
						"phylum".equals(member.populationType) && !"-".equals(member.populationName) && !member.populationName.isEmpty())){
					throw new IOException(schemaName+" ordinary input width or population differs: "+member.id);
				}
				final Path subset="-".equals(member.subset) ? null : resolve(subsetRoot,member.subset);
				final byte[] subsetBytes=subset==null ? null : Files.readAllBytes(subset);
				final int[] ranks=subsetBytes==null ? null : readRanks(subsetBytes,member.id);
				final int special=MagQCObservationLayout.specialCount(member.type);
				requireV193Member(member,v193);
				if("famset".equals(member.type) ? ranks==null :
						special<0 || ranks!=null || member.numObs!=special || !"-".equals(member.subsetSha80)){
					throw new IOException(schemaName+" observation type/subset differs: "+member.id);
				}
				if(subset!=null && (!member.subsetSha80.equals(digest(subsetBytes,CURRENT_HASH_ALGORITHM)) ||
						ranks.length!=member.numObs)){
					throw new IOException(schemaName+" subset bytes or width differ: "+member.id);
				}
				if(ranks!=null){for(int rank:ranks){
					if(rank<0 || rank>=familyIds.length || !enabledSet.contains(rank)){
						throw new IOException(schemaName+" subset rank outside enabled full-family projection: "+member.id);
					}
					if(rankOwner[rank]==i+1){throw new IOException(schemaName+" duplicate subset rank: "+member.id+" rank="+rank);}
					rankOwner[rank]=i+1;
					familyUniverse.add(rank);
				}}
				ranksByMember[i]=ranks;
			}
		}
		final LinkedHashMap<String,String> md=new LinkedHashMap<String,String>(contextValues);
		md.put("schema_version",v193 ? "7" : "6");md.put("hash_algorithm",CURRENT_HASH_ALGORITHM);md.put("subnet_count","133");
		md.put("v19_projection_receipt_sha80",req(a,"projectionreceiptsha80"));
		md.put("output_semantics",v193 ? SCHEMA7_OUTPUT_SEMANTICS : SCHEMA6_OUTPUT_SEMANTICS);
		md.put("release_manifest_values_b64",b64(release));md.put("release_manifest_sha256",digest(release,CURRENT_HASH_ALGORITHM));
		md.put("ordinary_population_manifest_values_b64",b64(ordinary));
		md.put("ordinary_population_manifest_sha80",digest(ordinary,CURRENT_HASH_ALGORITHM));
		final byte[] ordinaryRelease=releaseRowsBytes(ordinaryRows);
		md.put("ordinary_release_manifest_values_b64",b64(ordinaryRelease));
		md.put("ordinary_release_manifest_sha80",digest(ordinaryRelease,CURRENT_HASH_ALGORITHM));
		md.put("membership_layout_values_b64",b64(membership));md.put("membership_layout_sha80",digest(membership,CURRENT_HASH_ALGORITHM));
		md.put("family_input_layout_values_b64",b64(familyLayout));md.put("family_input_layout_sha80",digest(familyLayout,CURRENT_HASH_ALGORITHM));
		md.put("context_contract_values_b64",b64(context));md.put("context_contract_sha80",digest(context,CURRENT_HASH_ALGORITHM));
		md.put("family_list_definition","familylist_v4b.tsv ordered rep_id values; rank is the zero-based row index");
		md.put("family_list_values",familyValues);md.put("family_list_sha256",digest(familyBytes,CURRENT_HASH_ALGORITHM));
		md.put("v19_family_ids",join(familyIds,","));
		md.put("v19_family_eligibility",eligibilityString(projection.enabled()));
		md.put("v19_legacy_membership",eligibilityString(v19LegacyMembership(projection.receiptPath,familyIds)));
		projection.verify();
		md.put("family_list_rank_universe",join(familyUniverse.stream().mapToInt(Integer::intValue).toArray(),","));
		md.put("v19_enabled_family_ranks",join(enabledRanks,","));
		md.put("v19_family_input_columns",Integer.toString(Math.multiplyExact(enabledRanks.length,2)));
		md.put("v19_size_input_width","214");
		final byte[] scaleEvidence=pinnedBytes(a,"contextscalesfile","contextscalessha80");
		if(!req(md,"context_scale_source_sha80").equals(req(a,"contextscalessha80"))){
			throw new IOException(schemaName+" context scale evidence differs from the pinned context");
		}
		md.put("context_scale_source_b64",b64(scaleEvidence));
		for(Map.Entry<String,String> entry:contextValues.entrySet()){
			if(!entry.getValue().equals(md.get(entry.getKey()))){throw new IOException(schemaName+" context value differs: "+entry.getKey());}
		}
		final MagQCV14Contract contract=new MagQCV14Contract(md);
		final FrozenInputs frozen=frozenInputs(md);
		if(frozen.phyla().size()!=75 || contract.ordinaryExtra!=10 ||
				!MagQCV17Features.DEFINITION.equals(req(md,"v17_tracked_ratio")) ||
				!"ordinary_suffix,size_suffix,composite_suffix".equals(req(md,"v17_ratio_position")) ||
				!"cds_rrna_trna".equals(req(md,"v17_completeness_labels"))){
			throw new IOException(schemaName+" ratio definition, placement, taxonomy or completeness policy differs");
		}
		parseV19Roles(req(md,"v19_family_eligibility"),req(md,"v19_legacy_membership"),enabledRanks);
		assert(ranksByMember.length==ordinaryRows.size()) : "Training observations and expected-copy mappings share the ordinary release prefix";
		return new V19Inputs(md,members,ranksByMember,familyIds,projection.enabled(),frozen,req(a,"projectionreceiptsha80"));
	}

	private static void requireV193Member(final V19Member member, final boolean v193) throws IOException{
		assert(member!=null) : "V19.3 membership validation requires the parsed member row";
		requireV193Member(member.id,member.type,v193);
	}

	private static void requireV193Member(final String id, final String type, final boolean v193) throws IOException{
		final boolean widened="rna_v193".equals(type);
		if(widened != (v193 && "rrna".equals(id))){
			throw new IOException((v193 ? "Schema7" : "Schema6")+" rrna observation type differs: "+id+" type="+type);
		}
	}

	/** Packs trained models against exactly the input contract used before training. */
	public static void packV19(Map<String,String> a) throws Exception{
		packV19(a,false);
	}

	/** Packs V19.3 trained models against the widened RNA input contract used before training. */
	public static void packV193(Map<String,String> a) throws Exception{
		packV19(a,true);
	}

	private static void packV19(Map<String,String> a, final boolean v193) throws Exception{
		final String schemaName=v193 ? "Schema7" : "Schema6";
		final Path out=requiredPath(a,"out"), netRoot=requiredPath(a,"netroot");
		if(Files.exists(out)){throw new IOException("Refusing to replace existing "+schemaName+" bundle: "+out);}
		final Map<String,String> inputArgs=new LinkedHashMap<String,String>(a);
		if(!inputArgs.containsKey("subsetroot")){inputArgs.put("subsetroot",netRoot.toString());}
		final V19Inputs inputs=v193 ? openV193Inputs(inputArgs) : openV19Inputs(inputArgs);
		final Map<String,AggRow> nets=readAgg(requiredPath(a,"aggmanifest"));
		if(nets.size()!=132){throw new IOException(schemaName+" requires exactly132 trained ordinary networks");}
		final ArrayList<Subnet> records=new ArrayList<Subnet>(133);
		for(int i=0; i<133; i++){
			final V19Member member=inputs.members.get(i);
			final boolean size=i==132;
			final Path path;
			final byte[] bytes;
			if(size){path=requiredPath(a,"sizenet"); bytes=pinnedLooseNet(a,"sizenet","sizenetsha80");}
			else{
				final AggRow row=nets.get(member.id);
				if(row==null || !row.type.equals(member.type) || row.numObs!=member.numObs ||
						row.expectedInputs!=member.expectedInputs || !row.subsetPath.equals(member.subset)){
					throw new IOException(schemaName+" aggregate row differs from membership: "+member.id);
				}
				path=resolve(netRoot,row.netPath); bytes=readLooseNet(path);
			}
			final CellNet net=parseNet(bytes,member.id); final int[] dims=parseDims(bytes,member.id);
			if(net.numInputs()!=member.expectedInputs || net.numOutputs()!=member.outputs){
				throw new IOException(schemaName+" model dimensions differ: "+member.id);
			}
			final float[] density=parseDensities(bytes,member.id);
			records.add(new Subnet(member.id,member.type,member.id,i,member.numObs,member.expectedInputs,member.outputs,
				parseSeed(bytes,member.id),size ? null : inputs.familyRanks(i),dims,bytes,digest(bytes,CURRENT_HASH_ALGORITHM),
				member.subsetSha80,path.getFileName().toString(),member.subset,net,size ? MagQCV14Contract.NAMES : SIX_OUTPUT_NAMES,
				size ? MagQCV14Contract.UNITS : SIX_OUTPUT_UNITS,parseDenseFlag(bytes,member.id),density[0],density[1],parseBlockSize(bytes,member.id)));
		}
		final LinkedHashMap<String,String> md=new LinkedHashMap<String,String>(inputs.metadata);
		requireV19Layout(md,records,new MagQCV14Contract(md));
		md.put("canonical_payload_sha256",canonicalHash(md,records));
		writeAtomic(out,md,records);
		System.out.println((v193 ? "MAGQC_V193_BUNDLE_PACK_PASS" : "MAGQC_V19_BUNDLE_PACK_PASS")+
			" members=133 ordinary=132 enabled_families=8422");
	}

	/** Equal widths do not prove equal observation order; retain the base subset bytes and ranks. */
	private static void requireReplacementSubset(Map<String, String> args, Subnet base, AggRow row, String declared) throws Exception{
		assert(base!=null && row!=null) : "Replacement identity checks require the authenticated base member and its selected manifest row";
		if(base.familyRanks==null){
			if(!"-".equals(row.subsetPath)){throw new IOException("Special replacement must retain '-' subset: "+base.id);}
			return;
		}
		// Self-contained releases need not retain loose subsets. An unchanged
		// authenticated declaration retains the base's embedded observation order.
		if(row.subsetPath.equals(declared)){return;}
		final Path root=pathOr(args, "subsetroot", requiredPath(args, "netroot"));
		final Path subset=resolve(root, row.subsetPath);
		if(!digest(Files.readAllBytes(subset), CURRENT_HASH_ALGORITHM).equals(base.subsetSha256) ||
			!Arrays.equals(readRanks(subset, base.id), base.familyRanks)){
			throw new IOException("Replacement subset bytes/order differ from the pinned base: "+base.id);
		}
	}

	/** The independent132-member roster must retain the original131-member population prefix. */
	private static void requireV14Layout(Map<String, String> md, List<Subnet> records, MagQCV14Contract contract) throws Exception{
		final boolean v17="5".equals(md.get("schema_version")),v16="4".equals(md.get("schema_version")) || v17;
		final boolean capped=capProfile(md);
		if(!(v17 ? capped ? CAPPED_SCHEMA5_OUTPUT_SEMANTICS : SCHEMA5_OUTPUT_SEMANTICS : v16 ? SCHEMA4_OUTPUT_SEMANTICS : SCHEMA3_OUTPUT_SEMANTICS).equals(req(md, "output_semantics")) || records.size()!=132){throw new IOException("Versioned layout differs");}
		for(Subnet member:records){if((member.caps!=null)!=capped){throw new IOException("Member cap policy differs from bundle profile: "+member.id);}}
		if(v17){
			DigestSuffix.requireSuffix(req(md,"v17_base_bundle_sha80"),"schema5 base");
			if(contract.ordinaryExtra!=10 || !MagQCV17Features.DEFINITION.equals(req(md,"v17_tracked_ratio")) ||
				!"ordinary_suffix,size_suffix,composite_suffix".equals(req(md,"v17_ratio_position")) ||
				!"cds_rrna_trna".equals(req(md,"v17_completeness_labels"))){
				throw new IOException("Schema5 ratio definition, placement or completeness policy differs");
			}
		}
		final FrozenInputs inputs=frozenInputs(md);
		if(inputs.phyla().size()!=75){throw new IOException("The9984 layout requires the frozen75-column vocabulary");}
		final byte[] ordinaryBytes=decode(req(md, "ordinary_release_manifest_values_b64"), "ordinary manifest");
		if(!digest(ordinaryBytes, CURRENT_HASH_ALGORITHM).equals(req(md, "ordinary_release_manifest_sha80"))){throw new IOException("Ordinary manifest pin mismatch");}
		final List<ReleaseRow> ordinary=parseReleaseBytes(ordinaryBytes);
		final List<ReleaseRow> all=parseReleaseBytes(decode(req(md, "release_manifest_values_b64"), "release manifest"));
		if(ordinary.size()!=131 || all.size()!=132){throw new IOException("Ordinary/full manifest counts differ");}
		for(int i=0; i<131; i++){
			final ReleaseRow old=ordinary.get(i), current=all.get(i);final Subnet member=records.get(i);
			if(!old.id.equals(current.id) || !old.type.equals(current.type) || !old.subsetPath.equals(current.subsetPath) ||
				old.expectedOutputs!=4 || current.expectedOutputs!=(v16 ? 6 : 4) || !member.id.equals(current.id) ||
				!member.type.equals(current.type) || member.expectedOutputs!=(v16 ? 6 : 4) ||
				member.expectedInputs!=member.numObs+inputs.phyla().size()+MagQCVectorMaker.SHARED_CONTEXT_WIDTH+contract.ordinaryExtra+(v17 ? 1 : 0)){
				throw new IOException("V1.4 ordinary identity or input layout differs at "+i);
			}
		}
		final ReleaseRow last=all.get(131);final Subnet size=records.get(131);
		if(!last.id.equals("size") || !last.type.equals("size") || !last.subsetPath.equals("-") || last.expectedOutputs!=10 ||
			!size.id.equals("size") || size.expectedInputs!=(v17 ? 214 : 213) || size.expectedOutputs!=10 || size.numObs!=100){
			throw new IOException("The final member must be the declared size subnet");
		}
		if(v16 && !v17){
			DigestSuffix.requireSuffix(req(md,"v16_base_bundle_sha80"),"schema4 base");
			if(!size.netSha256.equals(req(md,"v16_size_net_sha80"))){throw new IOException("Schema4 changed the retained size network bytes");}
		}
	}

	/** Schema6/7 binds a changed ordinary roster while leaving schema3/4/5 validation untouched. */
	private static void requireV19Layout(Map<String,String> md,List<Subnet> records,MagQCV14Contract contract) throws Exception{
		assert(md!=null && records!=null && contract!=null) :
			"Schema6 validation joins bundle records to the authenticated V19 metadata artifacts";
		final boolean v193="7".equals(md.get("schema_version"));
		if(!(v193 ? SCHEMA7_OUTPUT_SEMANTICS : SCHEMA6_OUTPUT_SEMANTICS).equals(req(md,"output_semantics")) || records.size()!=133 ||
				contract.ordinaryExtra!=10 || !"214".equals(req(md,"v19_size_input_width"))){
			throw new IOException("Schema6 core layout differs");
		}
		DigestSuffix.requireSuffix(req(md,"v19_projection_receipt_sha80"),"schema6 projection receipt");
		final FrozenInputs inputs=frozenInputs(md);
		if(inputs.phyla().size()!=75){throw new IOException("Schema6 requires the frozen75-column vocabulary");}
		final byte[] ordinaryBytes=decode(req(md,"ordinary_release_manifest_values_b64"),"schema6 ordinary manifest");
		if(!digest(ordinaryBytes,CURRENT_HASH_ALGORITHM).equals(req(md,"ordinary_release_manifest_sha80"))){throw new IOException("Schema6 ordinary manifest pin mismatch");}
		final byte[] populationBytes=decode(req(md,"ordinary_population_manifest_values_b64"),"schema6 ordinary population manifest");
		if(!digest(populationBytes,CURRENT_HASH_ALGORITHM).equals(req(md,"ordinary_population_manifest_sha80"))){throw new IOException("Schema6 ordinary population manifest pin mismatch");}
		final byte[] membershipBytes=decode(req(md,"membership_layout_values_b64"),"schema6 membership layout");
		if(!digest(membershipBytes,CURRENT_HASH_ALGORITHM).equals(req(md,"membership_layout_sha80"))){throw new IOException("Schema6 membership pin mismatch");}
		final byte[] familyLayoutBytes=decode(req(md,"family_input_layout_values_b64"),"schema6 family input layout");
		if(!digest(familyLayoutBytes,CURRENT_HASH_ALGORITHM).equals(req(md,"family_input_layout_sha80"))){throw new IOException("Schema6 family layout pin mismatch");}
		final List<ReleaseRow> ordinary=parseReleaseBytes(ordinaryBytes);
		final List<ReleaseRow> all=parseReleaseBytes(decode(req(md,"release_manifest_values_b64"),"schema6 release manifest"));
		final byte[] contextBytes=decode(req(md,"context_contract_values_b64"),"schema6 context contract");
		if(!digest(contextBytes,CURRENT_HASH_ALGORITHM).equals(req(md,"context_contract_sha80"))){throw new IOException("Schema6 context pin mismatch");}
		final LinkedHashMap<String,String> contextValues=parseV19Context(contextBytes);
		for(Map.Entry<String,String> e:contextValues.entrySet()){
			if(!e.getValue().equals(md.get(e.getKey()))){throw new IOException("Schema6 context value differs: "+e.getKey());}
		}
		final ArrayList<V19Member> members=parseV19Membership(membershipBytes);
		final ArrayList<V19OrdinaryPopulation> populations=parseV19OrdinaryPopulation(populationBytes);
		final int[] recordedEnabled=parseInts(req(md,"v19_enabled_family_ranks"),",","schema6 enabled full-reference ranks");
		final int[] recordedIds=parseInts(req(md,"v19_family_ids"),",","schema6 family ids");
		parseV19Roles(req(md,"v19_family_eligibility"),req(md,"v19_legacy_membership"),recordedEnabled);
		final int[] enabled=parseV19FamilyInputLayout(familyLayoutBytes,req(md,"family_list_values").split(",",-1),recordedIds,recordedEnabled);
		final HashSet<Integer> enabledSet=new HashSet<Integer>();
		for(int rank:enabled){enabledSet.add(rank);}
		if(contract.ordinaryExtra!=10 || !MagQCV17Features.DEFINITION.equals(req(md,"v17_tracked_ratio")) ||
				!"ordinary_suffix,size_suffix,composite_suffix".equals(req(md,"v17_ratio_position")) ||
				!"cds_rrna_trna".equals(req(md,"v17_completeness_labels"))){
			throw new IOException("Schema6 ratio definition, placement or completeness policy differs");
		}
		if(ordinary.size()!=132 || populations.size()!=132 || all.size()!=133 || members.size()!=133 ||
				enabled.length!=8422 || !Arrays.equals(enabled,recordedEnabled) ||
				!"16844".equals(req(md,"v19_family_input_columns"))){
			throw new IOException("Schema6 manifest counts differ");
		}
		final List<ReleaseRow> derived=v19OrdinaryReleasePrefix(members,populations);
		for(int i=0; i<132; i++){
			final ReleaseRow ord=ordinary.get(i), der=derived.get(i), row=all.get(i);
			final V19Member member=members.get(i); final Subnet subnet=records.get(i);
			requireV193Member(member,v193);
			if(!ord.id.equals(row.id) || !ord.id.equals(member.id) || !ord.id.equals(subnet.id) ||
					!ord.type.equals(row.type) || !ord.type.equals(member.type) || !ord.type.equals(subnet.type) ||
					!ord.subsetPath.equals(row.subsetPath) || !ord.subsetPath.equals(member.subset) ||
					!ord.id.equals(der.id) || !ord.type.equals(der.type) || !ord.subsetPath.equals(der.subsetPath) ||
					ord.expectedOutputs!=6 || row.expectedOutputs!=6 || member.outputs!=6 || subnet.expectedOutputs!=6 ||
					member.expectedInputs!=subnet.expectedInputs || member.numObs!=subnet.numObs ||
					subnet.expectedInputs!=subnet.numObs+inputs.phyla().size()+MagQCVectorMaker.SHARED_CONTEXT_WIDTH+contract.ordinaryExtra+1){
				throw new IOException("Schema6 ordinary identity or input layout differs at "+i);
			}
			if(member.subset.equals("-") ? subnet.familyRanks!=null : !member.subsetSha80.equals(subnet.subsetSha256)){
				throw new IOException("Schema6 ordinary subset binding differs at "+i);
			}
			if(subnet.familyRanks!=null){for(int rank:subnet.familyRanks){if(!enabledSet.contains(rank)){
				throw new IOException("Schema6 subnet rank outside the enabled projection at "+i);
			}}}
		}
		final ReleaseRow last=all.get(132); final V19Member member=members.get(132); final Subnet size=records.get(132);
		if(!last.id.equals("size") || !member.id.equals("size") || !size.id.equals("size") ||
				!last.type.equals("size") || !member.type.equals("size") || !member.subset.equals("-") ||
				last.expectedOutputs!=10 || member.outputs!=10 || size.expectedOutputs!=10 ||
				member.numObs!=100 || size.numObs!=100 || member.expectedInputs!=214 || size.expectedInputs!=214){
			throw new IOException("Schema6 final member must be the declared size subnet");
		}
	}

    /** Packs the selected best net for each release-manifest subnet and atomically publishes it. */
    public static void pack(Map<String,String> a) throws Exception {
        final Path agg=requiredPath(a,"aggmanifest"), release=requiredPath(a,"subnetmanifest");
        final Path familyList=requiredPath(a,"familylist");
        final boolean frozen=a.containsKey("phylumvocab");
        final Path taxpgm=frozen ? null : requiredPath(a,"taxpgm");
        if(a.containsKey("contextscales")){throw new IOException("contextscales requires pinned contextscalesfile evidence instead");}
        if(!frozen && (a.containsKey("contextscalesfile") || a.containsKey("contextscalessha80") ||
                a.containsKey("phylumvocabsha80") || a.containsKey("taxonomysource") || a.containsKey("taxonomysourcesha80"))){
            throw new IOException("Frozen input arguments require phylumvocab");
        }
        if(frozen && a.containsKey("taxpgm")){throw new IOException("phylumvocab and taxpgm are mutually exclusive");}
        final Path out=requiredPath(a,"out");
        final Path root=requiredPath(a,"netroot");
        final Path subsetRoot=pathOr(a,"subsetroot",root);
        final byte[] releaseBytes=Files.readAllBytes(release);
        final String releasePin=a.get("subnetmanifestsha80");
        if(frozen && releasePin==null){throw new IOException("Frozen inputs require subnetmanifestsha80");}
        if(releasePin!=null){requireReleasePin(releaseBytes,releasePin);}
        final List<ReleaseRow> rows=parseReleaseBytes(releaseBytes);
        final Map<String,AggRow> aggRows=readAgg(agg);
        if(rows.isEmpty()){throw new IOException("release manifest must not be empty");}
        // Preserve the historical unpinned interface; every different roster requires its
        // independent pin. This does not select or imply a new final production roster.
        if(releasePin==null && rows.size()!=176){
            throw new IOException("nonlegacy release roster requires subnetmanifestsha80; got "+rows.size()+" rows");
        }
        if(aggRows.size()!=rows.size()) throw new IOException("agg/release row count mismatch");
        final ArrayList<Subnet> records=new ArrayList<Subnet>(rows.size());
        final TreeSet<Integer> familyUniverse=new TreeSet<Integer>();
        for(int i=0; i<rows.size(); i++) {
            final ReleaseRow rr=rows.get(i);
            final AggRow ar=aggRows.get(rr.id);
            if(ar==null) throw new IOException("release subnet missing from aggmanifest: "+rr.id);
            if(!rr.type.equals(ar.type)) throw new IOException(rr.id+": type mismatch release="+rr.type+" agg="+ar.type);
            final Path net=resolve(root,ar.netPath);
            final byte[] netBytes=Files.readAllBytes(net);
            final CellNet cell=parseNet(netBytes, rr.id);
            final int[] dims=parseDims(netBytes,rr.id);
            final int expectedInputs=ar.expectedInputs>=0 ? ar.expectedInputs : cell.numInputs();
            if(rr.expectedOutputs!=1 && rr.expectedOutputs!=4) {
                throw new IOException(rr.id+": unsupported declared output count "+rr.expectedOutputs);
            }
            if(cell.numOutputs()!=rr.expectedOutputs) throw new IOException(rr.id+": manifest declares "+
                    rr.expectedOutputs+" output(s), net has "+cell.numOutputs());
            if(dims[dims.length-1]!=rr.expectedOutputs) throw new IOException(rr.id+": dims last entry "+
                    dims[dims.length-1]+" != declared output count "+rr.expectedOutputs);
            if(cell.numInputs()!=expectedInputs) throw new IOException(rr.id+": input width mismatch agg="+
                    expectedInputs+" net="+cell.numInputs());
            final int[] ranks;
            final Path subset;
            final String subsetName;
			final int specialCount=MagQCObservationLayout.specialCount(rr.type);
            if(specialCount>=0) {
                if(!"-".equals(ar.subsetPath) || !"-".equals(rr.subsetPath)){
					throw new IOException(rr.id+": special observation subset must be -");
				}
                ranks=null; subset=null; subsetName="-";
				if(ar.numObs!=specialCount){
					throw new IOException(rr.id+": "+rr.type+" observation count must be "+specialCount);
				}
            } else {
                subset=resolve(subsetRoot,rr.subsetPath);
                ranks=readRanks(subset,rr.id);
                subsetName=subset.getFileName().toString();
                if(ranks.length!=ar.numObs) throw new IOException(rr.id+": subset rank count="+ranks.length+" agg numObs="+ar.numObs);
                for(int r:ranks) { if(r<0) throw new IOException(rr.id+": negative family rank "+r); familyUniverse.add(r); }
            }
            final int seed=parseSeed(netBytes,rr.id);
            final boolean dense=parseDenseFlag(netBytes,rr.id);
            final float[] densities=parseDensities(netBytes,rr.id);
            final int blockSize=parseBlockSize(netBytes,rr.id);
            final String[] outNames=rr.expectedOutputs==4 ? FOUR_OUTPUT_NAMES : null;
            final String[] outUnits=rr.expectedOutputs==4 ? FOUR_OUTPUT_UNITS : null;
            records.add(new Subnet(rr.id,rr.type,rr.id,i,ar.numObs,expectedInputs,rr.expectedOutputs,seed,
                    ranks,dims,netBytes,digest(netBytes,CURRENT_HASH_ALGORITHM),
                    subset==null?"-":digest(Files.readAllBytes(subset),CURRENT_HASH_ALGORITHM),
                    net.getFileName().toString(),subsetName,cell,outNames,outUnits,dense,
                    densities[0],densities[1],blockSize));
        }
        final LinkedHashMap<String,String> md=baseMetadata(a,releaseBytes,rows,familyUniverse,familyList,taxpgm);
        if(frozen){requireFrozenWidths(frozenInputs(md),records);}
        md.put("canonical_payload_sha256",canonicalHash(md,records));
        writeAtomic(out,md,records);
        // Re-open the unpublished temporary-equivalent output. Always via the multi-output-
        // capable loader: pack() must be able to verify its own schema2 output too, and this
        // loader also accepts schema1 (pure legacy), so one call covers both cases.
        final MagQCNetBundle checked=loadMultiOutput(out);
        if(!md.get("canonical_payload_sha256").equals(checked.metadata("canonical_payload_sha256"))) {
            throw new IOException("post-publish canonical hash changed");
        }
        System.out.println("MAGQC_BBNETS_PACK PASS count="+checked.size()+" out="+out+
                " semantic_sha80="+displaySha80(checked.metadata("canonical_payload_sha256")));
    }

    private static LinkedHashMap<String,String> baseMetadata(Map<String,String> a, byte[] releaseBytes,
            List<ReleaseRow> rows, TreeSet<Integer> familyUniverse, Path familyList, Path taxpgm) throws Exception {
        boolean anyFourOutput=false;
        for(ReleaseRow r:rows) { if(r.expectedOutputs==4) { anyFourOutput=true; break; } }
        final LinkedHashMap<String,String> md=new LinkedHashMap<String,String>();
        md.put("schema_version",anyFourOutput?"2":"1");
        // Historical field names ending in _sha256 are retained for compatibility;
        // hash_algorithm determines whether their values are full legacy hashes or sha80.
        md.put("hash_algorithm",CURRENT_HASH_ALGORITHM);
        md.put("subnet_count",Integer.toString(rows.size()));
        md.put("release_manifest_sha256",digest(releaseBytes,CURRENT_HASH_ALGORITHM));
        md.put("release_manifest_values_b64",b64(releaseBytes));
        final byte[] familyBytes=Files.readAllBytes(familyList);
        final String familyValues=readFamilyRepIds(familyBytes);
        md.put("family_list_definition","familylist_v4b.tsv ordered rep_id values; rank is the zero-based row index");
        md.put("family_list_values",familyValues);
        md.put("family_list_sha256",digest(familyBytes,CURRENT_HASH_ALGORITHM));
        md.put("family_list_rank_universe",join(familyUniverse.stream().mapToInt(Integer::intValue).toArray(),","));
        md.put("vector_layout","[ordered subnet observations] + [phylum one-hot] + [9 shared context scalars] + [8 domain one-hot]");
        md.put("taxonomy_layout","phylum one-hot is release-consumer ordered vocabulary; domain one-hot uses frozen source mapping");
        md.put("domain_vocab_values",join(DOMAIN_VOCAB,","));
        md.put("context_order_values",join(CONTEXT_ORDER,","));
        if(taxpgm==null){
            final byte[] vocabulary=pinnedBytes(a,"phylumvocab","phylumvocabsha80");
            final String pin=req(a,"phylumvocabsha80");
            pinnedBytes(a,"taxonomysource","taxonomysourcesha80");
            final byte[] scaleEvidence=pinnedBytes(a,"contextscalesfile","contextscalessha80");
            final String text=new String(vocabulary,UTF8);
            if(text.indexOf(',')>=0){throw new IOException("Frozen phylum names must not contain commas");}
            if(!text.endsWith("\n")){throw new IOException("Frozen phylum vocabulary must end with LF");}
            final String stripped=text.substring(0,text.length()-1);
            md.put("family_list_definition","ordered rep_id values; rank is the zero-based row index");
            md.put("input_definition",FROZEN_INPUT_SCHEMA);
            md.put("subnet_observation_transform","raw_count");
            md.put("taxonomy_source","quickclade_labels");
            md.put("taxonomy_source_sha80",req(a,"taxonomysourcesha80"));
            md.put("phylum_vocabulary_sha80",pin);
            md.put("phylum_vocab_values",stripped.replace('\n',','));
            md.put("context_constants","FROZEN_TRAINING");
            md.put("context_normalization_values",readRecoveredScales(scaleEvidence));
            md.put("context_scale_source_sha80",req(a,"contextscalessha80"));
            md.put("context_scale_source_b64",b64(scaleEvidence));
        }else{
            final byte[] taxBytes=Files.readAllBytes(taxpgm);
            md.put("taxonomy_source_sha256",digest(taxBytes,CURRENT_HASH_ALGORITHM));
            md.put("phylum_vocab_values",readPhylumVocabulary(taxBytes));
            md.put("context_constants","NOT_FROZEN_v4b");
            md.put("context_normalization_values","NOT_FROZEN_v4b; source computes corpus scales live after B2; no values are embedded or recomputed here");
        }
        md.put("presence_copy_transforms","ratio=N/(1+N);raw=min(N,32)/32;log=log2(1+N)/log2(65);two=presence plus min(N-1,16)/16;norm=N/avgCopyWhenPresent");
        md.put("output_semantics",anyFourOutput ? SCHEMA2_OUTPUT_SEMANTICS :
                "one regression output; aggregator observations are [ratio,log_obs,log_pred,zero_flag]; ratio clamp=2.0; ncRNA observations=5");
        md.put("input_root_recorded",pathOr(a,"netroot",Paths.get(".")).toAbsolutePath().normalize().toString());
        md.put("subset_root_recorded",pathOr(a,"subsetroot",pathOr(a,"netroot",Paths.get(".")).toAbsolutePath()).toAbsolutePath().normalize().toString());
        md.put("order_rule","release manifest order; input file order and worker count do not affect bytes");
        return md;
    }

    private static String readFamilyRepIds(byte[] bytes) throws Exception {
        StringBuilder b=new StringBuilder(); String[] lines=new String(bytes,UTF8).split("\\r?\\n",-1); int rank=0;
        for(String line:lines) { if(line.length()==0 || line.startsWith("#")) continue; String[] x=line.split("\\t",-1); if(x.length<2) throw new IOException("bad family list row: "+line);
            if(Integer.parseInt(x[0])!=rank++) throw new IOException("family list rank discontinuity at "+line); if(b.length()>0)b.append(','); b.append(x[1]); }
        if(rank==0) throw new IOException("empty family list"); return b.toString();
    }
    private static String readPhylumVocabulary(byte[] bytes) throws Exception {
        TreeSet<String> x=new TreeSet<String>(); String[] lines=new String(bytes,UTF8).split("\\r?\\n",-1);
        for(String line:lines) { if(line.length()==0 || line.startsWith("#")) continue; String[] f=line.split("\\t",-1); if(f.length<2) throw new IOException("bad taxpgm row: "+line); x.add(f[1]); }
        if(x.isEmpty()) throw new IOException("empty taxonomy vocabulary"); StringBuilder b=new StringBuilder(); for(String s:x){if(b.length()>0)b.append(',');b.append(s);} b.append(",other"); return b.toString();
    }

    private static void writeAtomic(Path out, Map<String,String> md, List<Subnet> records) throws Exception {
        final Path parent=out.toAbsolutePath().normalize().getParent();
        if(parent!=null) Files.createDirectories(parent);
        final Path tmp=Files.createTempFile(parent,".bbnets-", ".tmp");
        boolean published=false;
        try {
            writeBundle(tmp,md,records);
			if("7".equals(md.get("schema_version"))){loadV193(tmp);}
			else if("6".equals(md.get("schema_version"))){loadV19(tmp);}
			else if("5".equals(md.get("schema_version"))){loadV17(tmp);}
			else if("4".equals(md.get("schema_version"))){loadV16(tmp);}
			else if("3".equals(md.get("schema_version"))){loadV14(tmp);}else{loadMultiOutput(tmp);}
            try { Files.move(tmp,out,StandardCopyOption.ATOMIC_MOVE,StandardCopyOption.REPLACE_EXISTING); }
            catch(AtomicMoveNotSupportedException e) { Files.move(tmp,out,StandardCopyOption.REPLACE_EXISTING); }
            published=true;
        } finally { if(!published) Files.deleteIfExists(tmp); }
    }

    private static void writeBundle(Path out, Map<String,String> md, List<Subnet> records) throws Exception {
		writeBundle(new BufferedOutputStream(Files.newOutputStream(out)),md,records);
    }

    /** Owns and closes raw, writing UTF-8 bundle text through BGZF with an explicit EOF block. */
    private static void writeBundle(final OutputStream raw, Map<String,String> md, List<Subnet> records) throws Exception {
		try(final OutputStream owned=raw;
				final BgzfOutputStream bgzf=new BgzfOutputStream(owned)){
			final BufferedWriter w=new BufferedWriter(new OutputStreamWriter(bgzf,UTF8));
			w.write(MAGIC); w.write('\n');
			final boolean schema6="6".equals(md.get("schema_version")) || "7".equals(md.get("schema_version"));
			for(Map.Entry<String,String> e:md.entrySet()) {
				if(wrappedHeaderKey(e.getKey(),schema6)) writeWrapped(w, e.getKey(), e.getValue());
				else { w.write(e.getKey()); w.write('='); w.write(e.getValue()); w.write('\n'); }
			}
			for(Subnet s:records) {
				w.write("##subnet\n");
				field(w,"id",s.id); field(w,"name",s.name); field(w,"type",s.type); field(w,"order",s.order);
				field(w,"num_obs",s.numObs); field(w,"expected_inputs",s.expectedInputs); field(w,"expected_outputs",s.expectedOutputs);
				field(w,"seed",s.seed); field(w,"dims",join(s.dims,","));
				field(w,"family_ranks",ranksToken(s.familyRanks));
				field(w, "ncrna_obs_definition", observationDefinition(s.type,"5".equals(md.get("schema_version")) ||
					"6".equals(md.get("schema_version")) || "7".equals(md.get("schema_version"))));
				if(s.expectedOutputs==4 || s.expectedOutputs==6 || s.expectedOutputs==10) {
					field(w,"output_names",b64Lines(s.outputNames()));
					field(w,"output_units",b64Lines(s.outputUnits()));
					field(w,"output_clamp_ratio",outputInterpretation(s.expectedOutputs,s.caps!=null));
					if(s.expectedOutputs==10){field(w, "output_activations", md.get("size_output_activations"));}
				} else {
					field(w,"output_units","completeness_or_contamination_regression");
					field(w,"output_clamp_ratio","[0,2] ratio clamp; one scalar output");
				}
				field(w,"loose_net_name",s.looseNetName); field(w,"loose_subset_name",s.looseSubsetName);
				field(w,"subset_sha256",s.subsetSha256); field(w,"net_sha256",s.netSha256); field(w,"net_bytes",s.netBytes.length);
				writeWrapped(w,"net_b64",b64(s.netBytes));
				w.write("##endsubnet\n");
			}
			w.flush();
			bgzf.flush();
			bgzf.writeEOF();
		}
    }

    private static void field(BufferedWriter w,String k,Object v) throws IOException { w.write(k); w.write('='); w.write(String.valueOf(v)); w.write('\n'); }
    private static void writeWrapped(BufferedWriter w,String key,String value) throws IOException {
        int p=0; boolean first=true;
        while(p<value.length()) { int e=Math.min(p+WRAP,value.length()); w.write(first?key+"=":"+"); w.write(value.substring(p,e)); w.write('\n'); first=false; p=e; }
        if(first) w.write(key+"=\n");
    }

    /** Loads only fully validated, schema_version=1 (legacy, single-output-only) bundles.
     * Rejects a schema_version=2 bundle outright -- this is the default entry point every
     * current production caller (MVM, MagQCTool, MagQCCompositeBundle) already uses, so none of
     * them can silently load a bundle containing a four-output subnet and mistake output zero
     * for the whole prediction. Use loadMultiOutput() to accept schema_version=2. */
    public static MagQCNetBundle load(Path in) throws Exception { return loadInternal(in,false); }

    /** Loads a fully validated bundle of either schema_version -- the only way to accept a
     * bundle containing a four-output subnet. An explicit opt-in a caller must deliberately
     * call; also accepts pure-legacy (schema_version=1) bundles, so one method covers both. */
    public static MagQCNetBundle loadMultiOutput(Path in) throws Exception { return loadInternal(in,true); }

	/** Explicit opt-in for the132-member schema; legacy consumers continue to reject it. */
	public static MagQCNetBundle loadV14(Path in) throws Exception{
		final MagQCNetBundle bundle=loadInternal(in, true, true);
		if(!"3".equals(bundle.metadata("schema_version"))){throw new IOException("Expected schema3 v1.4 bundle");}
		return bundle;
	}

	/** Schema4 is never silently accepted through a legacy or schema3 entry point. */
	public static MagQCNetBundle loadV16(Path in) throws Exception{
		final MagQCNetBundle bundle=loadInternal(in,true,true);
		if(!"4".equals(bundle.metadata("schema_version"))){throw new IOException("Expected schema4 eight-feature subnet bundle");}
		return bundle;
	}

	/** Only this entry point accepts the appended ratio and RNA-inclusive completeness contract. */
	public static MagQCNetBundle loadV17(Path in) throws Exception{
		final MagQCNetBundle bundle=loadInternal(in,true,true);
		if(!bundle.trackedRatio()){throw new IOException("Expected schema5 tracked-ratio subnet bundle");}
		return bundle;
	}

	/** Schema6 admits the 133-member full-reference roster only through this entry point. */
	public static MagQCNetBundle loadV19(Path in) throws Exception{
		final MagQCNetBundle bundle=loadInternal(in,true,true,true,false);
		if(!bundle.v19Layout()){throw new IOException("Expected schema6 V19 subnet bundle");}
		return bundle;
	}

	/** Schema7 admits the V19.3 full-reference roster only through this entry point. */
	public static MagQCNetBundle loadV193(Path in) throws Exception{
		final MagQCNetBundle bundle=loadInternal(in,true,true,false,true);
		if(!bundle.v193Layout()){throw new IOException("Expected schema7 V19.3 subnet bundle");}
		return bundle;
	}

    private static MagQCNetBundle loadInternal(Path in, boolean allowMultiOutput) throws Exception {
		return loadInternal(in, allowMultiOutput, false);
	}
	private static MagQCNetBundle loadInternal(Path in, boolean allowMultiOutput, boolean allowV14) throws Exception {
		return loadInternal(in, allowMultiOutput, allowV14, false);
	}
	private static MagQCNetBundle loadInternal(Path in, boolean allowMultiOutput, boolean allowV14, boolean allowV19) throws Exception {
		return loadInternal(in, allowMultiOutput, allowV14, allowV19, false);
	}
	private static MagQCNetBundle loadInternal(Path in, boolean allowMultiOutput, boolean allowV14, boolean allowV19, boolean allowV193) throws Exception {
		assert(in!=null) : "Bundle loading needs its resource name before resolving and decoding the complete container";
		final ArrayList<String> lines=new ArrayList<String>();
		final String resource=Resources.findOrThrow(in.toString());
		// Legacy .bbnets files are gzip even without a .gz suffix; retain that format through shared I/O.
		try(final BufferedReader r=new BufferedReader(new InputStreamReader(
				ReadWrite.getGZipInputStream(resource, false, true), UTF8))){
			for(String line=r.readLine(); line!=null; line=r.readLine()){lines.add(line);}
		}catch(RuntimeException failure){
			// ReadWrite wraps acquisition I/O; callers retain the bundle's malformed-container IOException contract.
			if(failure.getCause() instanceof IOException){
				throw new IOException("Could not read gzip subnet bundle: "+resource, failure);
			}
			throw failure;
		}
        int magicLine=0;
        while(magicLine<lines.size() && (lines.get(magicLine).length()==0 || lines.get(magicLine).startsWith("#"))) magicLine++;
        if(magicLine>=lines.size() || !MAGIC.equals(lines.get(magicLine))) throw new IOException("bad bundle magic");
        final LinkedHashMap<String,String> md=new LinkedHashMap<String,String>();
        final ArrayList<SubnetText> blocks=new ArrayList<SubnetText>();
        int p=magicLine+1;
        while(p<lines.size() && !"##subnet".equals(lines.get(p))) {
            final String line=lines.get(p++);
            if(line.length()==0 || line.startsWith("#")) continue;
            final int eq=line.indexOf('=');
            if(eq<=0 || line.startsWith("+")) throw new IOException("malformed header line: "+line);
            final String key=line.substring(0,eq), value=line.substring(eq+1);
            if(md.containsKey(key)) throw new IOException("duplicate header key: "+key);
			if(wrappedHeaderKey(key,true)) {
                StringBuilder b=new StringBuilder(value); while(p<lines.size() && lines.get(p).startsWith("+")) b.append(lines.get(p++).substring(1));
                md.put(key,b.toString());
            } else md.put(key,value);
        }
        while(p<lines.size()) {
            while(p<lines.size() && (lines.get(p).length()==0 ||
                    (lines.get(p).startsWith("#") && !"##subnet".equals(lines.get(p))))) p++;
            if(p>=lines.size()) break;
            if(!"##subnet".equals(lines.get(p++))) throw new IOException("expected ##subnet at line "+p);
            final LinkedHashMap<String,String> f=new LinkedHashMap<String,String>();
            String netB64=null;
            while(p<lines.size() && !"##endsubnet".equals(lines.get(p))) {
                final String line=lines.get(p++);
                if(line.length()==0 || line.startsWith("#")) continue;
                final int eq=line.indexOf('=');
                if(eq<=0) throw new IOException("malformed subnet field: "+line);
                final String key=line.substring(0,eq), value=line.substring(eq+1);
                if("net_b64".equals(key)) {
                    if(netB64!=null) throw new IOException("duplicate subnet field: net_b64");
                    StringBuilder b=new StringBuilder(value); while(p<lines.size() && lines.get(p).startsWith("+")) b.append(lines.get(p++).substring(1));
                    netB64=b.toString();
                } else if(f.put(key,value)!=null) throw new IOException("duplicate subnet field: "+key);
            }
            if(p>=lines.size()) throw new IOException("truncated subnet block");
            p++; // end marker
            if(netB64==null) throw new IOException("empty subnet net payload");
            blocks.add(new SubnetText(f,netB64));
        }
		return validate(md, blocks, allowMultiOutput, allowV14, allowV19, allowV193);
    }

	private static MagQCNetBundle validate(Map<String, String> md, List<SubnetText> blocks, boolean allowMultiOutput,
			boolean allowV14, boolean allowV19, boolean allowV193) throws Exception {
        require(md,"schema_version"); require(md,"hash_algorithm"); require(md,"subnet_count");
        require(md,"release_manifest_sha256"); require(md,"release_manifest_values_b64");
        require(md,"family_list_sha256"); require(md,"family_list_values"); require(md,"canonical_payload_sha256");
        final String schemaVersion=md.get("schema_version");
        final boolean capped=capProfile(md);
        final String algorithm=md.get("hash_algorithm");
		final boolean v193="7".equals(schemaVersion);
		final boolean v19="6".equals(schemaVersion) || v193;
		final boolean v17="5".equals(schemaVersion),v16="4".equals(schemaVersion) || v17,v14="3".equals(schemaVersion) || v16;
		if((!"1".equals(schemaVersion) && !"2".equals(schemaVersion) && !v14 && !v19) ||
                (!HASH_ALGORITHM.equals(algorithm) && !CURRENT_HASH_ALGORITHM.equals(algorithm))) {
            throw new IOException("unsupported schema/hash");
        }
		if(v14 && !allowV14){throw new IOException("schema3 requires the explicit loadV14 entry point");}
		if(v193 && !allowV193){throw new IOException("schema7 requires the explicit loadV193 entry point");}
		if(v19 && !v193 && !allowV19){throw new IOException("schema6 requires the explicit loadV19 entry point");}
		final MagQCV14Contract v14Contract=(v14 || v19) ? new MagQCV14Contract(md) : null;
        if("2".equals(schemaVersion) && !allowMultiOutput) {
            throw new IOException("schema_version=2 bundle requires loadMultiOutput(), not load()");
        }
        // Metadata being hash-bound only proves internal self-consistency (the stored canonical
        // hash matches the stored content) -- it does NOT prove the content is the one true
        // frozen contract, since a forger can change a value AND recompute the hash. Require the
        // exact literal independently (root's review, 2026-09-09).
        if("2".equals(schemaVersion) && !SCHEMA2_OUTPUT_SEMANTICS.equals(md.get("output_semantics"))) {
            throw new IOException("schema_version=2 bundle's output_semantics does not match the frozen contract");
        }
        final int count=parseInt(md,"subnet_count");
        if(count!=blocks.size()) throw new IOException("header count="+count+" block count="+blocks.size());
		if(v14 && (count!=132 || !CURRENT_HASH_ALGORITHM.equals(algorithm))){throw new IOException("Schema3 requires132 members and sha80");}
		if(v19 && (count!=133 || !CURRENT_HASH_ALGORITHM.equals(algorithm))){throw new IOException("Schema6/7 requires133 members and sha80");}
        final byte[] release=decode(md.get("release_manifest_values_b64"),"release manifest");
        if(!digest(release,algorithm).equals(md.get("release_manifest_sha256"))) throw new IOException("release manifest hash mismatch");
        final List<ReleaseRow> expected=parseReleaseBytes(release);
        if(expected.size()!=count) throw new IOException("embedded release manifest count mismatch");
		final ValidatedSubnetText[] validated=new ValidatedSubnetText[count];
        final Set<String> seen=new HashSet<String>();
        for(int i=0;i<blocks.size();i++) {
            final SubnetText st=blocks.get(i); final Map<String,String> f=st.fields;
            final String id=req(f,"id");
            if(!safeKey(id) || !seen.add(id)) throw new IOException("duplicate/unsafe subnet id: "+id);
            final ReleaseRow rr=expected.get(i);
            if(!id.equals(rr.id) || !req(f,"type").equals(rr.type) || parseInt(f,"order")!=i) throw new IOException("release order/id/type mismatch at "+i);
            final int numObs=parseInt(f,"num_obs"), expIn=parseInt(f,"expected_inputs"), expOut=parseInt(f,"expected_outputs");
			final boolean size=(v14 && i==131) || (v19 && i==132);
			if(v19 ? (size ? expOut!=10 || !id.equals("size") || !rr.type.equals("size") : expOut!=6 || rr.type.equals("size")) :
					v14 ? (size ? expOut!=10 || !id.equals("size") || !rr.type.equals("size") : expOut!=(v16 ? 6 : 4) || rr.type.equals("size")) :
					expOut!=1 && expOut!=4 || rr.type.equals("size")){
				throw new IOException(id+": unsupported member position/type/output contract");
			}
            if(rr.expectedOutputs!=expOut) throw new IOException(id+": release manifest declares "+
                    rr.expectedOutputs+" output(s) but subnet block declares "+expOut);
            final String[] outNames, outUnits;
			if(expOut==4 || expOut==6 || size) {
                final String[] names=decodeLines(req(f,"output_names"),id+" output_names");
                final String[] units=decodeLines(req(f,"output_units"),id+" output_units");
				if(!Arrays.equals(names, size ? MagQCV14Contract.NAMES : (v16 || v19) ? SIX_OUTPUT_NAMES : FOUR_OUTPUT_NAMES)) throw new IOException(id+": output_names does not match the frozen contract");
				if(!Arrays.equals(units, size ? MagQCV14Contract.UNITS : (v16 || v19) ? SIX_OUTPUT_UNITS : FOUR_OUTPUT_UNITS)) throw new IOException(id+": output_units does not match the frozen contract");
				if(size && !req(f, "output_activations").equals(req(md, "size_output_activations"))){throw new IOException("Size activation bindings disagree");}
                if(!outputInterpretation(expOut,capped).equals(req(f,"output_clamp_ratio"))) throw new IOException(id+": output interpretation does not match the frozen contract");
                outNames=names; outUnits=units;
            } else {
                if(f.containsKey("output_names")) throw new IOException(id+": legacy (1-output) entry must not declare output_names");
                outNames=null; outUnits=null;
            }
            final int seed=parseInt(f,"seed"); final int[] dims=parseInts(req(f,"dims"),",",id+" dims");
            final String rankToken=req(f,"family_ranks");
            final int[] ranks="-".equals(rankToken)?null:("empty".equals(rankToken)?new int[0]:parseInts(rankToken,",",id+" family ranks"));
			final int specialCount=specialCount(rr.type);
			if((specialCount>=0)!=(ranks==null)){
				throw new IOException(id+": special/famset payload mismatch");
			}
			if(specialCount>=0 && (numObs!=specialCount ||
					!observationDefinition(rr.type,v17 || v19).equals(req(f, "ncrna_obs_definition")))){
				throw new IOException(id+": bad "+rr.type+" observation definition");
			}
            if(ranks==null && (!"-".equals(rr.subsetPath) || !"-".equals(req(f,"subset_sha256")) ||
					!"-".equals(req(f,"loose_subset_name")))){
				throw new IOException(id+": special observations must not carry a family subset");
			}
            if(ranks!=null && ranks.length!=numObs) throw new IOException(id+": rank count mismatch");
			validated[i]=new ValidatedSubnetText(f,st.netB64,id,numObs,expIn,expOut,seed,ranks,dims,outNames,outUnits,size);
        }
        if(seen.size()!=expected.size()) throw new IOException("missing or extra release subnet");
		final DecodedSubnetText[] decoded=new DecodedSubnetText[count];
		final Throwable[] failures=new Throwable[count];
		decodeSubnets(validated,algorithm,decoded,failures);
		throwFirstError(failures);
        final ArrayList<Subnet> result=new ArrayList<Subnet>(count);
        for(int i=0;i<validated.length;i++) {
			final ValidatedSubnetText vst=validated[i];
			final Map<String,String> f=vst.fields;
			final String id=vst.id;
			if(failures[i]!=null){
				throwOriginal(failures[i]);
			}
			final DecodedSubnetText dst=decoded[i];
			if(dst==null){throw new IOException(id+": subnet decoder did not publish a result");}
			final byte[] net=dst.net;
            final String hash=dst.hash;
            if(!hash.equals(req(f,"net_sha256"))) throw new IOException(id+": net hash mismatch");
            if(parseInt(f,"net_bytes")!=net.length) throw new IOException(id+": net byte count mismatch");
            final CellNet cell=dst.cell;
            if(cell.numInputs()!=vst.expIn || cell.numOutputs()!=vst.expOut || !Arrays.equals(vst.dims,dst.dims)) throw new IOException(id+": incompatible CellNet dimensions");
			if(vst.size){v14Contract.requireActivations(net, vst.dims);}
            final int actualSeed=dst.seed; if(actualSeed!=vst.seed) throw new IOException(id+": seed mismatch");
            final boolean dense=dst.dense;
            final float[] densities=dst.densities;
            final int blockSize=dst.blockSize;
            result.add(new Subnet(id,req(f,"type"),req(f,"name"),i,vst.numObs,vst.expIn,vst.expOut,vst.seed,vst.ranks,vst.dims,net,hash,
                    req(f,"subset_sha256"),req(f,"loose_net_name"),req(f,"loose_subset_name"),cell,vst.outNames,vst.outUnits,dense,
                    densities[0],densities[1],blockSize,capped));
        }
        // schema_version must agree with what the entries actually contain, not just be a label.
        boolean anyFourOutput=false;
        for(Subnet s:result) { if(s.expectedOutputs==4) { anyFourOutput=true; break; } }
        if("1".equals(schemaVersion) && anyFourOutput) throw new IOException("schema_version=1 bundle contains a four-output subnet");
        if("2".equals(schemaVersion) && !anyFourOutput) throw new IOException("schema_version=2 bundle contains no four-output subnet");
        final String canonical=canonicalHash(md,result);
        if(!canonical.equals(md.get("canonical_payload_sha256"))) throw new IOException("semantic payload hash mismatch");
		if(v19){requireV19Layout(md, result, v14Contract);}
		else if(v14){requireV14Layout(md, result, v14Contract);}
		else if(md.containsKey("input_definition")){requireFrozenWidths(frozenInputs(md), result);}
        return new MagQCNetBundle(result,md);
    }

	/**
	 * Decodes into manifest-aligned slots before serial validation publishes a bundle.
	 * Every started worker is joined, including after interruption or start failure.
	 * Ordinary exceptions remain in their member slots; Errors stop new work claims.
	 * The caller's interrupt flag is restored before failure propagation.
	 */
	private static void decodeSubnets(final ValidatedSubnetText[] subnets, final String algorithm,
			final DecodedSubnetText[] decoded, final Throwable[] failures) throws Exception{
		assert(subnets!=null && algorithm!=null && decoded!=null && failures!=null) :
			"Bundle validation parses only immutable text blocks and the already-authenticated hash algorithm";
		assert(subnets.length==decoded.length && subnets.length==failures.length) :
			"Parallel subnet decoder result arrays must be slot-aligned";
		final int count=subnets.length;
		if(count<1){return;}
		final AtomicInteger stop=new AtomicInteger(0);
		if(count<2){decodeSubnet(subnets,algorithm,decoded,failures,stop,0); return;}
		final AtomicInteger next=new AtomicInteger(0);
		final int workers=decodeWorkerCount(count);
		final Thread[] threads=new Thread[workers];
		int started=0;
		Throwable startFailure=null;
		boolean interrupted=false;
		try{
			for(int i=0;i<workers && stop.get()==0;i++){
				try{
					final Thread thread=new Thread(new Runnable(){
						@Override
						public void run(){
							while(stop.get()==0){
								final int slot=next.getAndIncrement();
								if(slot>=count || stop.get()!=0){break;}
								if(!decodeSubnet(subnets,algorithm,decoded,failures,stop,slot)){break;}
							}
						}
					},"magqc-bundle-decode-"+i);
					threads[i]=thread;
					thread.start();
					started++;
				}catch(Throwable e){
					stop.set(1);
					startFailure=e;
					break;
				}
			}
		}finally{
			for(int i=0;i<started;i++){
				boolean joined=false;
				while(!joined){
					try{threads[i].join(); joined=true;}
					catch(InterruptedException e){interrupted=true;}
				}
			}
		}
		if(interrupted){Thread.currentThread().interrupt();}
		if(startFailure!=null){throwOriginal(startFailure);}
		throwFirstError(failures);
		if(interrupted){throw new InterruptedException("Interrupted while decoding subnet payloads");}
	}

	/** Bounds parallel decoding by the explicit/auto limit, available processors and
	 * Shared.threads(), with at least one worker. Consulted only for multiple members. */
	private static int decodeWorkerCount(final int count){
		assert(count>=0) : "A validated subnet array has a nonnegative number of decoder slots";
		final String option=System.getProperty("bbtools.magqc.subnetdecodethreads","auto");
		final int limit;
		try{limit=option.equals("auto") ? MAX_DECODE_WORKERS : Integer.parseInt(option);}
		catch(NumberFormatException failure){
			throw new IllegalArgumentException("bbtools.magqc.subnetdecodethreads requires auto or 1 through "+MAX_DECODE_WORKERS,failure);
		}
		if(limit<1 || limit>MAX_DECODE_WORKERS){
			throw new IllegalArgumentException("bbtools.magqc.subnetdecodethreads requires auto or 1 through "+MAX_DECODE_WORKERS);
		}
		return Math.max(1,Math.min(Math.min(Math.min(count,limit),
			Runtime.getRuntime().availableProcessors()),Shared.threads()));
	}

	private static void throwOriginal(final Throwable failure) throws Exception{
		if(failure instanceof Exception){throw (Exception)failure;}
		if(failure instanceof Error){throw (Error)failure;}
		throw new RuntimeException(failure);
	}

	private static void throwFirstError(final Throwable[] failures){
		for(final Throwable failure:failures){
			if(failure instanceof Error){throw (Error)failure;}
		}
	}

	private static boolean decodeSubnet(final ValidatedSubnetText[] subnets, final String algorithm,
			final DecodedSubnetText[] decoded, final Throwable[] failures, final AtomicInteger stop, final int slot){
		try{
			final ValidatedSubnetText st=subnets[slot];
			final String id=st.id;
			final byte[] net=decode(st.netB64,id+" net");
			final String hash=digest(net,algorithm);
			if(!hash.equals(req(st.fields,"net_sha256"))){throw new IOException(id+": net hash mismatch");}
			if(parseInt(st.fields,"net_bytes")!=net.length){throw new IOException(id+": net byte count mismatch");}
			final CellNet cell=parseNet(net,id);
			final int[] dims=parseDims(net,id);
			final int seed=parseSeed(net,id);
			final boolean dense=parseDenseFlag(net,id);
			final float[] densities=parseDensities(net,id);
			final int blockSize=parseBlockSize(net,id);
			decoded[slot]=new DecodedSubnetText(net,hash,cell,dims,seed,dense,densities,blockSize);
			return true;
		}catch(Throwable e){
			failures[slot]=e;
			if(e instanceof Error){stop.set(1);}
			return false;
		}
	}

    public static void verify(Map<String,String> a) throws Exception {
        final Path in=requiredPath(a,"in");
        final boolean multi=parseMultioutputFlag(a.get("multioutput"));
        final boolean v14=parseMultioutputFlag(a.get("v14")),parity=parseMultioutputFlag(a.get("parity"));
        final MagQCNetBundle b=parseMultioutputFlag(a.get("v193")) ? loadV193(in) : parseMultioutputFlag(a.get("v19")) ? loadV19(in) : parseMultioutputFlag(a.get("v17")) ? loadV17(in) : parseMultioutputFlag(a.get("v16")) ? loadV16(in) : v14 ? loadV14(in) : multi ? loadMultiOutput(in) : load(in);
        final String releasePath=a.get("subnetmanifest");
        final String releasePin=a.get("subnetmanifestsha80");
        if(releasePin!=null && releasePath==null){throw new IOException("subnetmanifestsha80 requires subnetmanifest");}
        if(releasePath!=null) {
            if(releasePin!=null){b.requireReleaseManifest(Paths.get(releasePath),releasePin);}
            else{
                final byte[] bytes=MagQCTextResource.bytes(releasePath);
                if(!digest(bytes,b.metadata("hash_algorithm")).equals(b.metadata("release_manifest_sha256")) ||
                        !Arrays.equals(bytes,decode(b.metadata("release_manifest_values_b64"),"manifest"))){
                    throw new IOException("external release manifest mismatch");
                }
            }
        }
        final String root=a.get("netroot");
        if(parity && root==null){throw new IOException("Numerical loose/bundled parity requires netroot");}
        long compared=0;
        if(root!=null) for(Subnet s:b.subnets) {
            final Path loose=resolve(Paths.get(root),s.looseNetName);
            final byte[] bytes=readLooseNet(loose);
            if(!digest(bytes,b.metadata("hash_algorithm")).equals(s.netSha256) || !Arrays.equals(bytes,s.netBytes)) throw new IOException(s.id+": loose net mismatch");
            if(parity){compared+=requireLooseParity(s,bytes);}
        }
        if(parity){System.out.println("MAGQC_BUNDLE_NUMERICAL_PARITY_PASS members="+b.size()+" outputs_compared="+compared);}
        System.out.println("MAGQC_BBNETS_VERIFY PASS count="+b.size()+" semantic_sha80="+displaySha80(b.metadata("canonical_payload_sha256")));
    }

    public static void list(Map<String,String> a) throws Exception {
        final boolean multi=parseMultioutputFlag(a.get("multioutput"));
		final MagQCNetBundle b=parseMultioutputFlag(a.get("v193")) ? loadV193(requiredPath(a,"in")) : parseMultioutputFlag(a.get("v19")) ? loadV19(requiredPath(a,"in")) : parseMultioutputFlag(a.get("v17")) ? loadV17(requiredPath(a,"in")) : parseMultioutputFlag(a.get("v16")) ? loadV16(requiredPath(a,"in")) : parseMultioutputFlag(a.get("v14")) ? loadV14(requiredPath(a,"in")) :
            multi ? loadMultiOutput(requiredPath(a,"in")) : load(requiredPath(a,"in"));
        System.out.println("count="+b.size()+" semantic_sha80="+displaySha80(b.metadata("canonical_payload_sha256")));
        for(Subnet s:b.subnets) System.out.println(s.order+"\t"+s.id+"\t"+s.type+"\t"+s.expectedInputs+"\t"+displaySha80(s.netSha256));
    }

    /** Identical input arrays exercise every output using the same native dense inference convention. */
    private static long requireLooseParity(Subnet member,byte[] loose) throws Exception{
        assert(member!=null && loose!=null) : "Numerical parity follows the independent loose-file and embedded-payload identity checks";
        final CellNet raw=parseNet(loose,member.id).copyDenseForInference();
        final CellNet a=member.prediction==null && member.caps==null ? raw : new InferenceNet(raw,member.executionDims,member.seed,
            member.density,member.density1,member.blockSize,true,member.prediction,member.caps),b=member.newReplayWorker();
        final float[] input=new float[member.expectedInputs];
        final java.util.Random random=new java.util.Random(731L+member.order);
        for(int row=0;row<16;row++){
            for(int i=0;i<input.length;i++){input[i]=row==0 ? 0 : random.nextFloat()*2-1;}
            a.applyInput(input);b.applyInput(input);a.feedForward();b.feedForward();
            for(int out=0;out<member.expectedOutputs;out++){
                final float x=a.getOutput(out),y=b.getOutput(out);
                if(!Float.isFinite(x) || !Float.isFinite(y) || Math.abs((double)x-y)>6.5e-8){
                    throw new IOException("Loose/bundled prediction mismatch for "+member.id+" row="+row+" output="+out+" difference="+Math.abs((double)x-y));
                }
            }
        }
        return 16L*member.expectedOutputs;
    }

    private static String canonicalHash(Map<String,String> md,List<Subnet> records) {
		final boolean v2="2".equals(md.get("schema_version")), v3="3".equals(md.get("schema_version")),
			v4="4".equals(md.get("schema_version")),v5="5".equals(md.get("schema_version")),
			v6="6".equals(md.get("schema_version")),v7="7".equals(md.get("schema_version"));
        final StringBuilder b=new StringBuilder();
        // Pure-legacy bundles (schema_version=1) use the exact V1 domain literal and line
        // format, byte for byte -- this is the whole backward-compatibility guarantee, verified
        // by construction: a bundle with zero four-output entries never enters the v2 branches
        // below, so its canonical hash is computed identically to before this change.
		b.append(v7 ? "MAGQC_BBNETS_CANONICAL_V7\n" : v6 ? "MAGQC_BBNETS_CANONICAL_V6\n" : v5 ? "MAGQC_BBNETS_CANONICAL_V5\n" : v4 ? "MAGQC_BBNETS_CANONICAL_V4\n" : v3 ? "MAGQC_BBNETS_CANONICAL_V3\n" : v2 ? "MAGQC_BBNETS_CANONICAL_V2\n" : "MAGQC_BBNETS_CANONICAL_V1\n");
        for(Map.Entry<String,String> e:md.entrySet()) {
            // These are provenance-only locations, not semantic bundle content.
            // Packing the same bytes from another staging directory must produce
            // the same semantic digest.
            if("canonical_payload_sha256".equals(e.getKey()) || "input_root_recorded".equals(e.getKey()) ||
                    "subset_root_recorded".equals(e.getKey())) continue;
            b.append(e.getKey()).append('=').append(e.getValue()).append('\n');
        }
        for(Subnet s:records) {
            b.append("subnet\t").append(s.order).append('\t').append(s.id).append('\t').append(s.name).append('\t').append(s.type).append('\t')
                .append(s.numObs).append('\t').append(s.expectedInputs).append('\t').append(s.expectedOutputs).append('\t').append(s.seed).append('\t')
                .append(join(s.dims,",")).append('\t').append(ranksToken(s.familyRanks)).append('\t')
                .append(s.looseNetName).append('\t').append(s.looseSubsetName).append('\t').append(s.subsetSha256).append('\t')
                .append(s.netSha256).append('\t').append(s.netBytes.length);
            // Legacy entries' lines are otherwise byte-identical to V1 -- only four-output
            // entries append their names/units/clamp-ratio, and only those entries ever have
            // non-null outputNames/outputUnits (a pure-legacy bundle never reaches this branch
            // at all). output_clamp_ratio is included here (root's review, 2026-09-09): it was
            // previously neither validated nor canonicalized for four-output entries, so a
            // tampered value survived a recomputed-checksum forgery undetected.
			if(s.expectedOutputs==4 || s.expectedOutputs==6 || s.expectedOutputs==10) {
                b.append('\t').append(b64Lines(s.outputNames())).append('\t').append(b64Lines(s.outputUnits()))
                 .append('\t').append(outputInterpretation(s.expectedOutputs,s.caps!=null));
            }
            b.append('\n');
        }
        return digest(b.toString().getBytes(UTF8),md.get("hash_algorithm"));
    }

    private static List<ReleaseRow> readRelease(Path p) throws Exception { return parseReleaseBytes(Files.readAllBytes(p)); }
	/**
	 * Reads id, explicit observation type and subset path, optionally followed by
	 * outputs=4 or outputs=6; size entries may instead declare outputs=10.
	 * Three-column historical rows retain their single-output meaning.
	 * An unknown type or flag is rejected rather than inferred from the subnet ID.
	 */
	private static List<ReleaseRow> parseReleaseBytes(byte[] bytes) throws Exception{
		assert(bytes!=null) : "Release parsing requires the exact bytes bound by the external pin";
		final ArrayList<ReleaseRow> out=new ArrayList<ReleaseRow>();
		final String[] lines=new String(bytes,UTF8).split("\\r?\\n",-1);
		final Set<String> seen=new HashSet<String>();
		for(String line:lines){
			if(line.length()==0 || line.startsWith("#")){continue;}
			final String[] fields=line.split("\\t",-1);
			if(fields.length!=3 && fields.length!=4){throw new IOException("bad release row: "+line);}
			if(!safeKey(fields[0]) || !seen.add(fields[0])){throw new IOException("bad release row: "+line);}
			requireObservationType(fields[1]);
			int expectedOutputs=1;
			if(fields.length==4){
				if("outputs=4".equals(fields[3])){expectedOutputs=4;}
				else if("outputs=6".equals(fields[3])){expectedOutputs=6;}
				else if("size".equals(fields[1]) && "outputs=10".equals(fields[3])){expectedOutputs=10;}
				else{throw new IOException("bad release row flag: "+line);}
			}
			out.add(new ReleaseRow(fields[0],fields[1],fields[2],expectedOutputs));
		}
		return out;
	}
	/** Converts unknown semantic types into the bundle parser's checked failure. */
	private static void requireObservationType(String type) throws IOException{
		if("size".equals(type)){return;}
		try{MagQCObservationLayout.specialCount(type);}
		catch(IllegalArgumentException e){throw new IOException(e.getMessage(),e);}
	}
	private static int specialCount(String type){return "size".equals(type) ? 100 : MagQCObservationLayout.specialCount(type);}
	private static String observationDefinition(String type){return "size".equals(type) ? "v14 size213 observed features; ordered markers bound by size resource pin" : MagQCObservationLayout.definition(type);}
	/** The new size suffix is named on its member as well as in authenticated bundle metadata. */
	private static String observationDefinition(String type,boolean v17){
		return v17 && "size".equals(type) ? "v17 size214 observed features; v14 size213 prefix plus tracked_to_called" : observationDefinition(type);
	}

	/** The roster context is a two-column key/value file whose V14 keys feed MagQCV14Contract directly. */
	private static LinkedHashMap<String,String> parseV19Context(final byte[] bytes) throws IOException{
		assert(bytes!=null) : "Schema6 context must be read from the pinned accepted composition bytes";
		final LinkedHashMap<String,String> out=new LinkedHashMap<String,String>();
		final String[] lines=new String(bytes,UTF8).split("\\r?\\n",-1);
		for(String line:lines){
			if(line.length()==0 || line.startsWith("#") || line.equals("key\tvalue")){continue;}
			final String[] fields=line.split("\t",-1);
			if(fields.length!=2 || fields[0].length()==0 || out.put(fields[0],fields[1])!=null){
				throw new IOException("Bad schema6 context row: "+line);
			}
		}
		new MagQCV14Contract(out);
		return out;
	}

	/** Reads the accepted 133-row membership layout without compacting full-reference ranks. */
	private static ArrayList<V19Member> parseV19Membership(final byte[] bytes) throws IOException{
		assert(bytes!=null) : "Schema6 membership parsing requires the pinned accepted layout bytes";
		final ArrayList<V19Member> out=new ArrayList<V19Member>();
		final String[] lines=new String(bytes,UTF8).split("\\r?\\n",-1);
		for(String line:lines){
			if(line.length()==0 || line.startsWith("#") || line.startsWith("order\t")){continue;}
			final String[] f=line.split("\t",-1);
			if(f.length!=11){throw new IOException("Bad schema6 membership row: "+line);}
			final int order=Integer.parseInt(f[0]), numObs=Integer.parseInt(f[8]);
			final int expectedInputs=Integer.parseInt(f[9]), outputs=Integer.parseInt(f[10]);
			if(order!=out.size() || !safeKey(f[1]) || (!f[6].equals("-") && !safeKey(f[6])) ||
					(outputs!=6 && outputs!=10) || (outputs==10)!=("size".equals(f[2])) ||
					(!f[7].equals("-") && !f[7].matches("[0-9a-f]{20}"))){
				throw new IOException("Invalid schema6 membership row: "+line);
			}
			requireObservationType(f[2]);
			out.add(new V19Member(order,f[1],f[2],f[4],f[5],f[6],f[7],numObs,expectedInputs,outputs));
		}
		return out;
	}

	/** Reads the accepted ordinary population manifest without pretending its columns name observation types. */
	private static ArrayList<V19OrdinaryPopulation> parseV19OrdinaryPopulation(final byte[] bytes) throws IOException{
		assert(bytes!=null) : "Schema6 ordinary population parsing requires the accepted manifest bytes";
		final ArrayList<V19OrdinaryPopulation> out=new ArrayList<V19OrdinaryPopulation>();
		final HashSet<String> seen=new HashSet<String>();
		final String[] lines=new String(bytes,UTF8).split("\\r?\\n",-1);
		for(String line:lines){
			if(line.length()==0 || line.startsWith("#") || line.startsWith("id\t")){continue;}
			final String[] f=line.split("\t",-1);
			if(f.length!=5 || !safeKey(f[0]) || !seen.add(f[0]) || f[1].length()==0 || f[2].length()==0 ||
					(!f[3].equals("-") && !safeKey(f[3])) || f[4].length()==0){
				throw new IOException("Bad schema6 ordinary population row: "+line);
			}
			out.add(new V19OrdinaryPopulation(f[0],f[1],f[2],f[3],f[4]));
		}
		return out;
	}

	/** Derives the old compact ordinary release prefix while binding it to the accepted population manifest. */
	private static List<ReleaseRow> v19OrdinaryReleasePrefix(final ArrayList<V19Member> members,
			final ArrayList<V19OrdinaryPopulation> populations) throws IOException{
		assert(members!=null && populations!=null) :
			"Schema6 old-binding prefix must be derived from membership and the accepted ordinary population manifest";
		if(members.size()<132 || populations.size()!=132){throw new IOException("Schema6 ordinary population count differs");}
		final ArrayList<ReleaseRow> out=new ArrayList<ReleaseRow>(132);
		for(int i=0; i<132; i++){
			final V19Member member=members.get(i);
			final V19OrdinaryPopulation pop=populations.get(i);
			if(!pop.id.equals(member.id) || !pop.populationType.equals(member.populationType) ||
					!pop.populationName.equals(member.populationName) || !pop.subset.equals(member.subset)){
				throw new IOException("Schema6 ordinary population order differs at "+i);
			}
			out.add(new ReleaseRow(member.id,member.type,member.subset,member.outputs));
		}
		return out;
	}

	/** Serializes derived compact release rows for schema6's internal ExpectedCopyBinding prefix. */
	private static byte[] releaseRowsBytes(final List<ReleaseRow> rows){
		assert(rows!=null) : "Derived schema6 release rows must exist before they are pinned";
		final StringBuilder sb=new StringBuilder("#subnet_id\ttype\tsubset\toutputs\n");
		for(ReleaseRow row:rows){
			sb.append(row.id).append('\t').append(row.type).append('\t').append(row.subsetPath)
				.append("\toutputs=").append(row.expectedOutputs).append('\n');
		}
		return sb.toString().getBytes(UTF8);
	}

	/** Validates that the raw-family block is the exact enabled full-reference projection. */
	private static int[] parseV19FamilyInputLayout(final byte[] bytes, final String[] representatives,
			final int[] familyIds, final int[] expectedRanks) throws IOException{
		assert(bytes!=null && representatives!=null && familyIds!=null && expectedRanks!=null) :
			"Schema6 raw-family layout must be checked against the accepted family projection";
		if(representatives.length!=8537 || familyIds.length!=8537 || expectedRanks.length!=8422){
			throw new IOException("Schema6 family projection counts differ");
		}
		final HashSet<Integer> seenIds=new HashSet<Integer>();
		for(int id:familyIds){
			if(id<0 || !seenIds.add(id)){throw new IOException("Schema6 family IDs must be unique and nonnegative");}
		}
		for(int i=0, previous=-1; i<expectedRanks.length; i++){
			final int rank=expectedRanks[i];
			if(rank<=previous || rank<0 || rank>=familyIds.length){
				throw new IOException("Schema6 enabled ranks must be ordered, unique and in range");
			}
			previous=rank;
		}
		final int[] ranks=new int[8422];
		final String[] lines=new String(bytes,UTF8).split("\r?\n",-1);
		int column=0, enabledIndex=0;
		for(String line:lines){
			if(line.length()==0 || line.startsWith("#") || line.startsWith("column	")){continue;}
			final String[] f=line.split("	",-1);
			if(f.length!=6 || enabledIndex>=expectedRanks.length || Integer.parseInt(f[0])!=column){
				throw new IOException("Bad schema6 family-input row: "+line);
			}
			final int rank=expectedRanks[enabledIndex];
			if(Integer.parseInt(f[1])!=rank || Integer.parseInt(f[2])!=familyIds[rank] ||
					!representatives[rank].equals(f[3])){
				throw new IOException("Schema6 family-input identity/order differs: "+line);
			}
			if((column&1)==0){
				if(!"presence".equals(f[4]) || !"N>0 ? 1 : 0".equals(f[5])){
					throw new IOException("Bad schema6 presence channel: "+line);
				}
			}else{
				if(!"excess_copy".equals(f[4]) || !"min(max(N-1,0),16)/16".equals(f[5])){
					throw new IOException("Bad schema6 excess-copy channel: "+line);
				}
				ranks[enabledIndex++]=rank;
			}
			column++;
		}
		if(column!=16844){throw new IOException("Schema6 family-input layout requires 16844 columns");}
		if(enabledIndex!=8422){throw new IOException("Schema6 enabled family count differs");}
		return ranks;
	}

	/** Encodes the authenticated full-reference feature mask compactly for load-time role checks. */
	private static String eligibilityString(final boolean[] enabled){
		assert(enabled!=null) : "Schema6 feature eligibility must come from the authenticated projection";
		final StringBuilder sb=new StringBuilder(enabled.length);
		for(boolean value:enabled){sb.append(value ? '1' : '0');}
		return sb.toString();
	}

	/** Reads the authenticated exact legacy/extra role split for schema6 load-time binding. */
	private static boolean[] v19LegacyMembership(final Path receipt, final int[] familyIds) throws IOException{
		assert(receipt!=null && familyIds!=null) : "Schema6 legacy membership must be bound to the accepted projection receipt";
		final boolean[] legacy=new boolean[familyIds.length];
		final String[] lines=new String(Files.readAllBytes(receipt.getParent().resolve("selected_roles.tsv")),UTF8).split("\r?\n",-1);
		int row=0;
		for(String line:lines){
			if(line.length()==0 || line.startsWith("selected_rank\t")){continue;}
			final String[] f=line.split("\t",-1);
			if(f.length!=8 || row>=familyIds.length || Integer.parseInt(f[0])!=row ||
					Integer.parseInt(f[1])!=familyIds[row] || Integer.parseInt(f[2])!=row){
				throw new IOException("Schema6 projection role row differs: "+line);
			}
			final int old=Integer.parseInt(f[3]);
			if((old>=0)!="legacy_role_manifest".equals(f[7])){throw new IOException("Schema6 role source differs: "+line);}
			legacy[row++]=old>=0;
		}
		if(row!=familyIds.length){throw new IOException("Schema6 legacy role count differs");}
		return legacy;
	}

	/** Validates the embedded schema6 role summary against exact legacy/extra membership. */
	private static boolean[] parseV19Roles(final String enabledText, final String legacyText,
			final int[] expectedRanks) throws IOException{
		if(enabledText.length()!=8537 || legacyText.length()!=8537 || expectedRanks.length!=8422){
			throw new IOException("Schema6 role vector count differs");
		}
		final boolean[] enabled=new boolean[enabledText.length()];
		int legacyCount=0, extraCount=0, maskedLegacy=0, enabledCount=0, rankIndex=0;
		for(int i=0; i<enabledText.length(); i++){
			final char ec=enabledText.charAt(i), lc=legacyText.charAt(i);
			if(lc!='0' && lc!='1'){throw new IOException("Bad schema6 legacy membership mask");}
			final boolean legacy=lc=='1';
			if(legacy){legacyCount++;}else{extraCount++;}
			if(ec=='1'){
				enabled[i]=true; enabledCount++;
				if(rankIndex>=expectedRanks.length || expectedRanks[rankIndex++]!=i){
					throw new IOException("Schema6 enabled ranks differ from eligibility mask");
				}
			}else if(ec=='0'){
				if(legacy){maskedLegacy++;}
				else{throw new IOException("Schema6 extras must all be feature-enabled");}
			}else{throw new IOException("Bad schema6 family eligibility mask");}
		}
		if(rankIndex!=expectedRanks.length || enabledCount!=8422 || legacyCount!=4537 || extraCount!=4000 ||
				maskedLegacy!=115){
			throw new IOException("Schema6 role counts differ");
		}
		return enabled;
	}

	/** Records only the V19 projection shape this bundle layout can authenticate. */
	private static void requireV19Projection(final MagQCFamilyProjectionTables projection) throws IOException{
		if(projection.familyCount!=8537 || projection.enabledCount!=8422 || projection.maskedCount!=115 ||
				projection.newCount!=4000){
			throw new IOException("Schema6 family projection counts differ");
		}
	}

	/** Preserves permanent numeric family identities for raw-pair layout authentication. */
	private static int[] v19FamilyIds(final MagQCFamilyProjectionTables projection){
		final int[] ids=new int[projection.familyCount];
		for(int i=0; i<ids.length; i++){ids[i]=projection.familyId(i);}
		return ids;
	}

	/** Checks sha80 pins for non-release V19 artifacts without exposing long digests. */
	private static void requireSha80(final byte[] bytes, final String expectedSha80, final String label) throws IOException{
		if(expectedSha80==null || !expectedSha80.matches("[0-9a-f]{20}") ||
				!digest(bytes,CURRENT_HASH_ALGORITHM).equals(expectedSha80)){
			throw new IOException(label+" sha80 mismatch");
		}
	}

	/**
	 * Reads six legacy columns, optionally followed by an explicit observation type.
	 * New special rows use that seventh column; only the legacy ncrna ID convention
	 * is retained for old six-column manifests.
	 */
	private static Map<String,AggRow> readAgg(Path p) throws Exception{
		final LinkedHashMap<String,AggRow> out=new LinkedHashMap<String,AggRow>();
		final String[] lines=new String(Files.readAllBytes(p),UTF8).split("\\r?\\n",-1);
		for(String line:lines){
			if(line.length()==0 || line.startsWith("#")){continue;}
			final String[] fields=line.split("\\t",-1);
			if(fields.length!=6 && fields.length!=7){throw new IOException("bad agg row: "+line);}
			final String id=fields[0];
			if(!safeKey(id) || out.containsKey(id)){throw new IOException("bad/duplicate agg id: "+id);}
			final String type=fields.length==7 ? fields[6] : ("ncrna".equals(id) ? "ncrna" : "famset");
			requireObservationType(type);
			out.put(id,new AggRow(id,type,Integer.parseInt(fields[1]),Integer.parseInt(fields[2]),fields[3],fields[5]));
		}
		assert(out.size()<=lines.length) : "Each noncomment aggregate row contributes at most one unique subnet";
		return out;
	}
    private static int[] readRanks(Path p,String id) throws Exception {
        return readRanks(Files.readAllBytes(p),id);
    }
    /** Hash and parse the same subset bytes so a changing input cannot cross the binding. */
    private static int[] readRanks(byte[] bytes,String id) throws IOException {
        final ArrayList<Integer> x=new ArrayList<Integer>(); final String[] ls=new String(bytes,UTF8).split("\\r?\\n",-1);
        for(String line:ls) { String s=line.trim(); if(s.length()==0 || s.startsWith("#")) continue; try{x.add(Integer.valueOf(s));}catch(NumberFormatException e){throw new IOException(id+": malformed rank "+s);}}
        int[] r=new int[x.size()]; for(int i=0;i<r.length;i++) r[i]=x.get(i); return r;
    }
	/**
	 * Inference-only parsing keeps representation local to the loaded model. Before
	 * CellNet acquired instance-owned mode, a parser lock and later restoration could
	 * not protect gene-caller inference that did not take that lock.
	 * Lazy loading of a composite bundle could therefore expose a temporary mode to another caller.
	 */
	private static CellNet parseNet(byte[] bytes, String id) throws Exception{
		final ArrayList<byte[]> lines=new ArrayList<byte[]>();
		for(String line:new String(bytes, UTF8).split("\\n", -1)){
			if(line.endsWith("\r")){line=line.substring(0, line.length()-1);}
			lines.add(line.getBytes(UTF8));
		}
		try{
			final CellNet net=CellNetParser.loadInferenceFromLines(lines);
			if(net==null){throw new IOException(id+": null CellNet");}
			return net;
		}catch(Exception e){throw new IOException(id+": CellNet parse failure", e);}
		catch(AssertionError e){throw new IOException(id+": CellNet parse failure", e);}
	}
    /** The exact header-region boundary CellNetParser.parseHeader() uses (ml/CellNetParser.java:93-163):
     * blank lines are skipped WITHIN the header, and scanning stops at the first line that is both
     * non-empty and does not start with "#" (the first cell/edge/weight data line) -- never
     * scanning past it. Every header helper below reads from this bounded slice, not the whole
     * net-bytes content, so a "#dense"/"#density"/etc.-shaped prefix could never accidentally match
     * text living in the data section. In practice this made no observable difference for any
     * currently well-formed net (data lines start with 'C'/'W'/'I'/'H' or a double-hash "##"
     * comment, never a bare single-hash header prefix) -- but it makes the boundary correct by
     * construction instead of correct by accident. Root's review, 2026-09-09: the prior versions of
     * these helpers scanned the entire file. */
    private static String[] headerLines(byte[] bytes) {
        // Stop before decoding or splitting the weight payload. Header helpers
        // are called repeatedly for each network; only this prefix is relevant.
        int end=0;
        while(end<bytes.length){
            final byte first=bytes[end];
            if(first!='#' && first!='\n' &&
                    !(first=='\r' && end+1<bytes.length && bytes[end+1]=='\n')){break;}
            while(end<bytes.length && bytes[end]!='\n'){end++;}
            if(end<bytes.length){end++;}
        }
        final boolean eof=end==bytes.length;
        final String[] lines=new String(bytes,0,end,UTF8).split("\\r?\\n",eof ? 0 : -1);
        // Before a body, preserve blank header lines but remove the one empty
        // split field representing the boundary. At EOF retain legacy split semantics.
        return eof ? lines : Arrays.copyOf(lines,lines.length-1);
    }
    private static int[] parseDims(byte[] bytes,String id) throws Exception {
        for(String line:headerLines(bytes)) if(line.startsWith("#dims")) {
            String s=line.substring(5).trim(); return parseInts(s,"\\s+",id+" dims");
        }
        throw new IOException(id+": missing #dims");
    }
    private static int parseSeed(byte[] bytes,String id) throws Exception {
        for(String l:headerLines(bytes)) if(l.startsWith("#seed")) return Integer.parseInt(l.substring(5).trim());
        throw new IOException(id+": missing #seed");
    }
    /** Historical rationale (before CellNet acquired instance-owned mode):
     * `ml.CellNet.DENSE` was a single GLOBAL static flag, set by CellNetParser's constructor
     * from whichever file it most recently parsed -- NOT a per-CellNet-instance property.
     * CellNet.feedForward() reads that global flag at CALL time to choose feedForwardDense()
     * vs feedForwardSparse(), so a bundle holding a MIX of dense and sparse subnets (this
     * candidate export is #sparse; every synthetic legacy subnet in this increment's own
     * fixtures is #dense) will silently score a later-scored net under the WRONG algorithm
     * once any other-format net is parsed afterward -- reproduced directly: isolated parse+score
     * of a real #sparse four-output candidate matched Torch to 5.96e-8; the same net scored
     * from inside a 176-subnet mixed bundle (where a #dense subnet is parsed last, during
     * pack()/validate()'s sequential loop) crashed with `AssertionError: 22, 1` inside
     * feedForwardDense() -- a shape mismatch from running dense summation on a sparsely-
     * structured Cell. Root cause confirmed by Yoimiya's source-read hypothesis, 2026-09-09;
     * empirically reproduced and isolated by Ady the same day (see
     * results/subnet_four_output_bundle_candidate_integration_20260909.md). A first fix (reset
     * the global flag immediately before every score()/scoreAll() call) was REJECTED: it raced
     * when different-format subnets were scored concurrently, and did not protect the direct
     * netForCurrentThread().feedForward() call path MagQCVectorMaker already uses. The accepted
     * replacement (see InferenceNet, above) removes the global write entirely -- each Subnet's
     * own dense/sparse-ness, captured here, is instead baked into a per-instance feedForward()
     * override, so there is no shared mutable state left to race or bypass.
     * <p>Defaults to TRUE when neither #dense nor #sparse appears in the header -- matching
     * CellNetParser.parseHeader()'s own field default (`boolean dense=true;`, ml/CellNetParser.java:334)
     * exactly, rather than rejecting a net the real production parser would load fine. The prior
     * version of this method threw on absence, which was STRICTER than the actual
     * producer/consumer contract -- a real, if so-far-latent (every net used this session always
     * carried an explicit marker), correctness gap: root's review, 2026-09-09, verified directly
     * against CellNetParser source, not assumed. */
    private static boolean parseDenseFlag(byte[] bytes,String id) throws Exception {
        boolean dense=true; // CellNetParser's own default when neither marker is present
        for(String l:headerLines(bytes)) {
            // Last matching line wins WITHIN the (now correctly bounded) header region -- matches
            // CellNetParser.parseHeader()'s own loop, which reassigns `dense` on every #dense/
            // #sparse line with no early exit for repeats (it DOES stop at the first non-header
            // line -- see headerLines()).
            if(l.startsWith("#dense")) dense=true;
            else if(l.startsWith("#sparse")) dense=false;
        }
        return dense;
    }
    /** density/density1/blockSize, matching CellNetParser's own defaults (1f/0f/1 when absent)
     * and header precedence exactly: `#density1` is checked BEFORE `#density` because
     * "#density1".startsWith("#density") is true -- checking `#density` first would silently
     * misread a `#density1` line as `#density`, which is exactly the kind of misinterpretation
     * this helper exists to rule out. Last matching line wins, same reasoning as
     * parseDenseFlag(). */
    private static float[] parseDensities(byte[] bytes,String id) throws Exception {
        float density=1f, density1=0f;
        for(String l:headerLines(bytes)) {
            if(l.startsWith("#density1")) density1=Float.parseFloat(l.substring(9).trim());
            else if(l.startsWith("#density")) density=Float.parseFloat(l.substring(8).trim());
        }
        return new float[]{density,density1};
    }
    private static int parseBlockSize(byte[] bytes,String id) throws Exception {
        int blockSize=1;
        for(String l:headerLines(bytes)) {
            if(l.startsWith("#blocksize")) blockSize=Integer.parseInt(l.substring(10).trim());
        }
        return blockSize;
    }

    private static Path resolve(Path root,String supplied) throws IOException {
        if("-".equals(supplied)) throw new IOException("cannot resolve '-'");
        Path p=Paths.get(supplied); if(Files.isRegularFile(p)) return p;
        Path q=root.resolve(p.getFileName().toString()); if(Files.isRegularFile(q)) return q;
        q=root.resolve("nets").resolve(p.getFileName().toString()); if(Files.isRegularFile(q)) return q;
        q=root.resolve("subsets").resolve(p.getFileName().toString()); if(Files.isRegularFile(q)) return q;
        throw new IOException("cannot resolve staged path "+supplied+" below "+root);
    }
    /** Accepts t/true or f/false (case-insensitive); absent means false; any other supplied
     * value is rejected outright rather than silently defaulting to false (a typo like "tru"
     * must not silently select the legacy loader). */
    private static boolean parseMultioutputFlag(String v) {
        if(v==null) return false;
        if("t".equalsIgnoreCase(v) || "true".equalsIgnoreCase(v)) return true;
        if("f".equalsIgnoreCase(v) || "false".equalsIgnoreCase(v)) return false;
        throw new IllegalArgumentException("multioutput="+v+": expected t/true or f/false");
    }
    private static Map<String,String> parseArgs(String[] a,int start) { Map<String,String> m=new LinkedHashMap<String,String>(); for(int i=start;i<a.length;i++){int e=a[i].indexOf('='); if(e<=0) throw new IllegalArgumentException("Expected key=value: "+a[i]); m.put(a[i].substring(0,e).toLowerCase(),a[i].substring(e+1));} return m; }
    private static Path requiredPath(Map<String,String> a,String k) { String v=a.get(k); if(v==null||v.length()==0) throw new IllegalArgumentException("Required: "+k+"="); return Paths.get(v); }
    private static Path pathOr(Map<String,String> a,String k,Path d) { return a.containsKey(k)?Paths.get(a.get(k)):d; }
    private static String req(Map<String,String> m,String k) throws IOException { String v=m.get(k); if(v==null) throw new IOException("missing field "+k); return v; }
    private static void require(Map<String,String> m,String k) throws IOException { req(m,k); }
    private static int parseInt(Map<String,String> m,String k) throws IOException { try{return Integer.parseInt(req(m,k));}catch(NumberFormatException e){throw new IOException("bad integer "+k,e);} }
    private static int[] parseInts(String s,String delim,String what) throws IOException { if(s.length()==0) throw new IOException("empty "+what); String[] x=s.split(delim,-1); int[] r=new int[x.length]; try{for(int i=0;i<r.length;i++)r[i]=Integer.parseInt(x[i].trim());}catch(NumberFormatException e){throw new IOException("bad "+what,e);} return r; }
    private static boolean safeKey(String s) { return s!=null && s.matches("[A-Za-z0-9_.-]+") && s.length()<=200; }
	private static boolean wrappedHeaderKey(String key, boolean schema6){
		return "release_manifest_values_b64".equals(key) || "ordinary_release_manifest_values_b64".equals(key) ||
			(schema6 && ("ordinary_population_manifest_values_b64".equals(key) ||
			"membership_layout_values_b64".equals(key) || "family_input_layout_values_b64".equals(key) ||
			"context_contract_values_b64".equals(key) || "context_scale_source_b64".equals(key)));
	}
    private static byte[] decode(String s,String what) throws IOException { try{return Base64.getDecoder().decode(s);}catch(IllegalArgumentException e){throw new IOException("bad base64 "+what,e);} }
    /** Single-line, unwrapped base64(UTF-8) of the given strings joined by LF with no trailing
     * LF -- the exact encoding root specified for output_names/output_units, deliberately NOT
     * using writeWrapped()'s continuation-line mechanism (avoids extending continuation parsing
     * for a payload this short). */
    private static String b64Lines(String[] parts) {
        final StringBuilder sb=new StringBuilder();
        for(int i=0;i<parts.length;i++) { if(i>0) sb.append('\n'); sb.append(parts[i]); }
        return Base64.getEncoder().encodeToString(sb.toString().getBytes(UTF8));
    }
    private static String[] decodeLines(String b64,String what) throws IOException {
        return new String(decode(b64,what),UTF8).split("\n",-1);
    }
    private static String b64(byte[] x) { return Base64.getEncoder().encodeToString(x); }
    /** Hashes according to the declared wire format; new writers use sha80 exclusively. */
    private static String digest(byte[] bytes,String algorithm){
        if(!HASH_ALGORITHM.equals(algorithm) && !CURRENT_HASH_ALGORITHM.equals(algorithm)){
            throw new IllegalArgumentException("Unsupported bundle hash algorithm: "+algorithm);
        }
        try{
            final String full=hex(MessageDigest.getInstance(HASH_ALGORITHM).digest(bytes));
            return CURRENT_HASH_ALGORITHM.equals(algorithm) ? displaySha80(full) : full;
        }catch(java.security.NoSuchAlgorithmException e){throw new IllegalStateException(e);}
    }

    /** Never exposes a full historical digest in a diagnostic message. */
    private static String displaySha80(String hash){
        if(hash==null || (hash.length()!=20 && hash.length()!=64)){
            throw new IllegalArgumentException("Invalid bundle digest length");
        }
        return hash.substring(hash.length()-20);
    }
    private static String hex(byte[] x){StringBuilder b=new StringBuilder(x.length*2);for(byte v:x)b.append(String.format("%02x",v&255));return b.toString();}
    private static String join(int[] x,String sep){StringBuilder b=new StringBuilder();for(int i=0;i<x.length;i++){if(i>0)b.append(sep);b.append(x[i]);}return b.toString();}
    private static String ranksToken(int[] x){return x==null?"-":(x.length==0?"empty":join(x,","));}
    private static String join(String[] x,String sep){StringBuilder b=new StringBuilder();for(int i=0;i<x.length;i++){if(i>0)b.append(sep);b.append(x[i]);}return b.toString();}

    private static final class ReleaseRow { final String id,type,subsetPath; final int expectedOutputs; ReleaseRow(String i,String t,String s,int o){id=i;type=t;subsetPath=s;expectedOutputs=o;} }
    private static final class AggRow { final String id,type,subsetPath,netPath; final int numObs,expectedInputs; AggRow(String i,String t,int o,int in,String s,String n){id=i;type=t;numObs=o;expectedInputs=in;subsetPath=s;netPath=n;} }
	private static final class V19OrdinaryPopulation {
		final String id,populationType,populationName,subset,status;
		V19OrdinaryPopulation(String id_,String populationType_,String populationName_,String subset_,String status_){
			id=id_;populationType=populationType_;populationName=populationName_;subset=subset_;status=status_;
		}
	}
	private static final class V19Member {
		final int order,numObs,expectedInputs,outputs; final String id,type,populationType,populationName,subset,subsetSha80;
		V19Member(int order_,String id_,String type_,String populationType_,String populationName_,String subset_,String subsetSha80_,
				int numObs_,int expectedInputs_,int outputs_){
			order=order_;id=id_;type=type_;populationType=populationType_;populationName=populationName_;
			subset=subset_;subsetSha80=subsetSha80_;
			numObs=numObs_;expectedInputs=expectedInputs_;outputs=outputs_;
		}
	}
    private static final class SubnetText { final Map<String,String> fields; final String netB64; SubnetText(Map<String,String> f,String n){fields=f;netB64=n;} }

	private static final class ValidatedSubnetText {
		final Map<String,String> fields;
		final String netB64,id;
		final String[] outNames,outUnits;
		final int numObs,expIn,expOut,seed;
		final int[] ranks,dims;
		final boolean size;
		ValidatedSubnetText(Map<String,String> fields_,String netB64_,String id_,int numObs_,int expIn_,
				int expOut_,int seed_,int[] ranks_,int[] dims_,String[] outNames_,String[] outUnits_,
				boolean size_){
			fields=fields_;netB64=netB64_;id=id_;numObs=numObs_;expIn=expIn_;expOut=expOut_;seed=seed_;
			ranks=ranks_;dims=dims_;outNames=outNames_;outUnits=outUnits_;size=size_;
		}
	}
	private static final class DecodedSubnetText {
		final byte[] net;
		final String hash;
		final CellNet cell;
		final int[] dims;
		final int seed,blockSize;
		final boolean dense;
		final float[] densities;
		DecodedSubnetText(byte[] net_,String hash_,CellNet cell_,int[] dims_,int seed_,boolean dense_,
				float[] densities_,int blockSize_){
			net=net_;hash=hash_;cell=cell_;dims=dims_;seed=seed_;dense=dense_;densities=densities_;
			blockSize=blockSize_;
		}
	}
}
