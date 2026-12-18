package prot;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import ml.CellNet;
import parse.LineParser1;
import parse.Parse;
import parse.PreParser;
import structures.ByteBuilder;

/**
 * Streams prepared whole-bin statistics through the frozen subnet ensemble to input-only composite vectors.
 * Optional final-network scoring consumes the exact serialized input values, without a second transform.
 * @author Nilou
 */
public final class MagQCNetworkHarness {

	private MagQCNetworkHarness(){}

	/** Resource pins are SHA80 of file bytes; all outputs must be fresh files. */
	public static void main(String[] args) throws Exception{
		final HashMap<String,String> options=new HashMap<String,String>();
		//TODO: Probable bug - PreParser consumes outstream and can truncate a file
		//before this developer harness validates its output paths. The public client
		//uses side-effect-free Parser.parseConfig; apply the same separation here.
		for(String arg:new PreParser(args, null, false).args){
			final int equals=arg.indexOf('=');
			if(equals<1){throw new IllegalArgumentException("Expected key=value argument");}
			final String key=arg.substring(0, equals).toLowerCase(java.util.Locale.ROOT);
			if(!ALLOWED.containsKey(key) || options.put(key, arg.substring(equals+1))!=null){
				throw new IllegalArgumentException("Unknown or duplicate harness argument: "+key);
			}
		}
		// Match MagQCVectorMaker deterministic=t before subnet or final-network inference.
		if(options.containsKey("netmetadata")!=options.containsKey("netmetadatasha80") ||
			options.containsKey("netmetadata") && !options.containsKey("net")){
			throw new IllegalArgumentException("Model metadata requires its identity pin and the bound network");
		}
		if(options.containsKey("deterministic") && Parse.parseBoolean(required(options, "deterministic"))){
			shared.Shared.SIMD_FMA=false; shared.Shared.SIMD_FEED_FORWARD=false;
		}
		final boolean assembly=options.containsKey("fasta");
		if(assembly==options.containsKey("in")){
			throw new IllegalArgumentException("Specify exactly one of in=prepared.tsv or fasta=assembly.fa");
		}
		if(!assembly){
			for(String key:MagQCAssemblyInput.OPTIONS){
				if(options.containsKey(key)){throw new IllegalArgumentException(key+" requires fasta= assembly input");}
			}
		}
		final String input=assembly ? null : required(options, "in");
		final String output=options.containsKey("out") ? required(options, "out") : null;
		final String scores=options.containsKey("scores") ? required(options, "scores") : null;
		if(output==null && scores==null){throw new IllegalArgumentException("Required: out= vectors or scores= destination");}
		if(output==null && options.containsKey("idsout")){throw new IllegalArgumentException("idsout= requires vector out=");}
		if(scores==null && (options.containsKey("net") || options.containsKey("netsha80") || options.containsKey("dummy"))){
			throw new IllegalArgumentException("Final-network arguments require scores=");
		}
		final String ledger=output==null ? null : options.containsKey("idsout") ? required(options, "idsout") : output+".ids.tsv";
		final String bundle=pinned(options, "bundle", "bundlesha80");
		final String family=pinned(options, "familylist", "familylistsha80");
		final String release=pinned(options, "subnetmanifest", "subnetmanifestsha80");
		final String table=pinned(options, "expectedcopytable", "expectedcopytablesha80");
		final boolean v19=v19Inputs(options);
		final boolean v193=v193Inputs(options);
		if(assembly && v193 && !MagQCCallerProfile.enabled(options)){
			throw new IllegalArgumentException("Expanded RNA assembly input requires the complete two-pass MAG-QC caller profile");
		}
		final String populations=v19 ? null : pinned(options, "subnetpopulations", "subnetpopulationssha80");
		final boolean extended=MagQCAssemblyBatch.v14Configured(options), eight=eightFeatures(options), v17=v17Inputs(options);
		if(v17 && !eight){throw new IllegalArgumentException("v17inputs requires subnetfeatures=eight");}
		if(eight && !extended){throw new IllegalArgumentException("subnetfeatures=eight requires requiredness and size-marker resources");}
		if(extended){
			pinned(options, "requiredness", "requirednesssha80");
			pinned(options, "sizemarkers", "sizemarkerssha80");
		}
		// Classification/calling precedes subnet initialization: no classifier can alter loaded NN state.
		final MagQCPreparedBin prepared=assembly ? MagQCAssemblyInput.build(options) : null;
		final MagQCVectorMaker vm=v193 ? MagQCVectorMaker.initializePreparedV193(bundle, family, release,
			options.get("subnetmanifestsha80"), table, options.get("expectedcopytablesha80"),
			options.get("requiredness"), options.get("requirednesssha80"), options.get("sizemarkers"),
			options.get("sizemarkerssha80"), false) : v19 ? MagQCVectorMaker.initializePreparedV19(bundle, family, release,
			options.get("subnetmanifestsha80"), table, options.get("expectedcopytablesha80"),
			options.get("requiredness"), options.get("requirednesssha80"), options.get("sizemarkers"),
			options.get("sizemarkerssha80"), false) : v17 ? MagQCVectorMaker.initializePreparedV17(bundle, family, release,
			options.get("subnetmanifestsha80"), table, options.get("expectedcopytablesha80"),
			populations, options.get("subnetpopulationssha80"), options.get("requiredness"), options.get("requirednesssha80"),
			options.get("sizemarkers"), options.get("sizemarkerssha80"), false) : extended ? (eight ? MagQCVectorMaker.initializePreparedV16(bundle, family, release,
			options.get("subnetmanifestsha80"), table, options.get("expectedcopytablesha80"),
			populations, options.get("subnetpopulationssha80"), options.get("requiredness"), options.get("requirednesssha80"),
			options.get("sizemarkers"), options.get("sizemarkerssha80"), false) :
			MagQCVectorMaker.initializePreparedV14(bundle, family, release,
			options.get("subnetmanifestsha80"), table, options.get("expectedcopytablesha80"),
			populations, options.get("subnetpopulationssha80"), options.get("requiredness"), options.get("requirednesssha80"),
			options.get("sizemarkers"), options.get("sizemarkerssha80"), false)) : MagQCVectorMaker.initializePrepared(bundle, family, release,
			options.get("subnetmanifestsha80"), table, options.get("expectedcopytablesha80"),
			populations, options.get("subnetpopulationssha80"));
		final Scorer scorer=scores==null ? null : new Scorer(options, vm.preparedInputWidth());
		final long rows=write(input, prepared, output, ledger, scores, vm, scorer, options);
		System.err.println("MagQCNetworkHarness PASS: rows="+rows+" inputs="+vm.preparedInputWidth()+
			" targets=0 scores="+(scorer!=null)+(scorer!=null && scorer.dummy ? " PLUMBING_ONLY" : ""));
	}

	/** Returns a required nonempty value without accepting invisible defaults for resource bindings. */
	static String required(HashMap<String,String> options, String key){
		final String value=options.get(key);
		if(value==null || value.isEmpty()){throw new IllegalArgumentException("Required harness argument: "+key);}
		return value;
	}

	/** Verifies operator-facing hashes before any writer or prepared row is opened. */
	static String pinned(HashMap<String,String> options, String key, String hashKey){
		final String path=required(options, key), pin=required(options, hashKey);
		if(!pin.matches("[0-9a-f]{20}")){throw new IllegalArgumentException(hashKey+" requires 20 lowercase hex characters");}
		if(key.equals("net") && options.containsKey("netmetadata")){
			MagQCVerifiedNetMetadata.verify(required(options,"netmetadata"),required(options,"netmetadatasha80"),path,pin);
			return path;
		}
		final boolean text=key.equals("familylist") || key.equals("subnetmanifest") ||
			key.equals("expectedcopytable") || key.equals("subnetpopulations");
		final String actual=text ? MagQCTextResource.sha80(path) : sha80(path);
		if(!actual.equals(pin)){throw new IllegalArgumentException("Harness resource sha80 mismatch: "+key);}
		return path;
	}

	/** Validates the whole input before publication; owned partials are cleaned even on parse or writer failure. */
	private static long write(String input, MagQCPreparedBin prepared, String output, String ledger, String scores, MagQCVectorMaker vm, Scorer scorer,
			HashMap<String,String> options) throws IOException{
		final boolean stdout="stdout".equals(scores) || "-".equals(scores);
		final Path vectors=path(output), ids=path(ledger), scoreFile=stdout ? null : path(scores);
		final HashSet<Path> destinations=new HashSet<Path>();
		for(Path destination:new Path[]{vectors, ids, scoreFile}){
			if(destination!=null && (!destinations.add(destination) || Files.exists(destination, LinkOption.NOFOLLOW_LINKS))){
				throw new IllegalArgumentException("Vector, identity and score outputs must be distinct fresh paths");
			}
		}
		long rows=0, identities=0;
		try(OwnedPartials owned=new OwnedPartials();
			PreparedReader reader=new PreparedReader(input, prepared, options.get("familylistsha80"), vm.preparedFamilyCount())){
			final Path vectorPart=vectors==null ? null : owned.create(vectors, ".magqc-vectors-");
			final Path idPart=ids==null ? null : owned.create(ids, ".magqc-identities-");
			final Path scorePart=scorer==null ? null : owned.create(scoreFile, ".magqc-scores-");
			try(Output vectorWriter=vectorPart==null ? null : new Output(vectorPart);
				Output idWriter=idPart==null ? null : new Output(idPart);
				Output scoreWriter=scorePart==null ? null : new Output(scorePart)){
				final ByteBuilder header=new ByteBuilder();
				if(vectorWriter!=null){
					header.append("#dims\t").append(vm.preparedInputWidth()).append("\t0\t0\n");
					appendBindings(header, options); vectorWriter.writer.print(header);
					header.clear(); header.append("#schema_version\tmagqc_composite_rows_v1\n");
					header.append("#input_width\t").append(vm.preparedInputWidth()).nl().append("#target_width\t0\n");
					appendBindings(header, options); header.append("#columns\trow_index\tbin_id\n");
					idWriter.writer.print(header);
				}
				if(scoreWriter!=null){header.clear(); scorer.header(header, options); scoreWriter.writer.print(header);}
				final ByteBuilder row=new ByteBuilder(vm.preparedInputWidth()*8+64), identity=new ByteBuilder();
				final ByteBuilder prediction=scorer==null ? null : new ByteBuilder(256);
				for(MagQCPreparedBin bin=reader.next(); bin!=null; bin=reader.next()){
					row.clear(); vm.formatPreparedBin(row, bin);
					if(scorer!=null){
						prediction.clear(); scorer.score(row, rows, bin.id, prediction); scoreWriter.writer.print(prediction);
					}
					if(vectorWriter!=null){
						vectorWriter.writer.print(row);
						identity.clear(); identity.append(identities).tab().append(bin.id).nl();
						idWriter.writer.print(identity); identities++;
					}
					rows++;
				}
				if(idWriter!=null && rows!=identities){throw new IllegalStateException("Composite vector/identity row conservation failed");}
			}
			// Close the input before publication too: a failed input close invalidates the run.
			reader.close();
			if(ids!=null){Files.move(idPart, ids);}
			if(scoreFile!=null){Files.move(scorePart, scoreFile);}
			// The vector file is the final publication point, after its identity ledger exists.
			if(vectors!=null){Files.move(vectorPart, vectors);}
			if(stdout){
				Files.copy(scorePart, System.out); System.out.flush();
				if(System.out.checkError()){throw new IOException("I/O error publishing scores to stdout");}
			}
		}
		return rows;
	}

	/** Null denotes an output that was not requested. */
	private static Path path(String value){return value==null ? null : Paths.get(value).toAbsolutePath().normalize();}

	/** Both paired outputs carry the same frozen resource identities and layout definition. */
	static void appendBindings(ByteBuilder out, HashMap<String,String> options){
		assert(options!=null) : "Output provenance must use the validated inference configuration";
		out.append("#layout\t").append(expectedLayout(options)).nl();
		for(String key:pinKeys(options)){out.append('#').append(key).tab().append(options.get(key)).nl();}
		MagQCAssemblyInput.appendProvenance(out, options);
	}

	/** Requires explicit opt-in; model width alone cannot declare the meaning of its input columns. */
	static boolean eightFeatures(java.util.Map<String,String> options){
		assert(options!=null) : "Layout selection requires the same options used to bind the model and vectorizer";
		final String value=options.get("subnetfeatures");
		if(value==null || "six".equals(value)){return false;}
		if("eight".equals(value)){return true;}
		throw new IllegalArgumentException("subnetfeatures must be six or eight: "+value);
	}

	/** Shared declaration for emitted vectors, model binding and both private and locked serving. */
	static String expectedLayout(java.util.Map<String,String> options){
		if(v193Inputs(options)){return MagQCVectorMaker.JOINT_V193_COMPOSITE_LAYOUT;}
		if(v19Inputs(options)){return MagQCVectorMaker.JOINT_V19_COMPOSITE_LAYOUT;}
		if(v17Inputs(options)){
			if(!eightFeatures(options)){throw new IllegalArgumentException("v17inputs requires subnetfeatures=eight");}
			return MagQCVectorMaker.JOINT_V17_COMPOSITE_LAYOUT;
		}
		return eightFeatures(options) ? MagQCVectorMaker.JOINT_EIGHT_COMPOSITE_LAYOUT : MagQCVectorMaker.JOINT_COMPOSITE_LAYOUT;
	}

	/** A typo must not silently choose a different model input interpretation. */
	static boolean v17Inputs(java.util.Map<String,String> options){
		assert(options!=null) : "Versioned input selection must use the same options as bundle loading";
		final String value=options.get("v17inputs");
		if(value==null || "f".equalsIgnoreCase(value) || "false".equalsIgnoreCase(value)){return false;}
		if("t".equalsIgnoreCase(value) || "true".equalsIgnoreCase(value)){return true;}
		throw new IllegalArgumentException("v17inputs must be t or f: "+value);
	}

	/**
	 * Schema6 embeds its native-v2 population order and cannot accept a legacy declaration.
	 *
	 * The layout has eight family/context subnet features and excludes v17 mode.
	 * V19.3 retains this selection and adds its RNA layout.
	 */
	static boolean v19Inputs(java.util.Map<String,String> options){
		assert(options!=null) : "Versioned input selection must use the same options as bundle loading";
		final String value=options.get("v19inputs");
		if(value==null || "f".equalsIgnoreCase(value) || "false".equalsIgnoreCase(value)){return false;}
		if(!"t".equalsIgnoreCase(value) && !"true".equalsIgnoreCase(value)){
			throw new IllegalArgumentException("v19inputs must be t or f: "+value);
		}
		if(v17Inputs(options)){throw new IllegalArgumentException("v19inputs and v17inputs are mutually exclusive");}
		if(!eightFeatures(options)){throw new IllegalArgumentException("v19inputs requires subnetfeatures=eight");}
		if(options.containsKey("subnetpopulations") || options.containsKey("subnetpopulationssha80")){
			throw new IllegalArgumentException("v19inputs uses the embedded population order; omit subnetpopulations and its pin");
		}
		return true;
	}

	/** The expanded RNA contract is explicit, while retaining the V19 family/context configuration. */
	static boolean v193Inputs(java.util.Map<String,String> options){
		assert(options!=null) : "The RNA layout must use the same configuration as its validated bundle";
		final String value=options.get("v193inputs");
		if(value==null || "f".equalsIgnoreCase(value) || "false".equalsIgnoreCase(value)){return false;}
		if(!"t".equalsIgnoreCase(value) && !"true".equalsIgnoreCase(value)){
			throw new IllegalArgumentException("v193inputs must be t or f: "+value);
		}
		if(!v19Inputs(options)){throw new IllegalArgumentException("v193inputs requires v19inputs=t and its existing family/context contract");}
		return true;
	}

	/** Shared with the final-net binder; schema6 authenticates population order through its bundle. */
	static String[] pinKeys(java.util.Map<String,String> options){return (v19Inputs(options) ? V19_PIN_KEYS : PIN_KEYS).clone();}

	/** Uses the established native digest implementation without exposing the full digest. */
	static String sha80(String path){return ReferenceCdsSurvivalLabelReader.sha256File(path).substring(44);}

	/** Reads model text through native decompression; resource pins still cover file bytes. */
	static byte[] readNetworkBytes(String path) throws IOException{
		final ByteFile input=ByteFile.makeByteFile(path, true);
		final ByteBuilder bytes=new ByteBuilder(65536);
		try{
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				bytes.append(line).nl();
			}
		}finally{
			if(input.close()){throw new IOException("I/O error reading final network: "+path);}
		}
		return bytes.toBytes();
	}

	/**
	 * Authenticates and decodes one stored snapshot for plain or gzip native network transport.
	 *
	 * Other ByteFile transports use a separate stored-byte hash pass and decoded read
	 * and therefore lack the single-snapshot guarantee.
	 */
	static byte[] readPinnedNetworkBytes(final String path, final String pin) throws IOException{
		assert(path!=null && pin!=null) : "Composite loading requires the declared model path and stored-byte identity";
		final HashMap<String,String> binding=new HashMap<String,String>();
		binding.put("net", path); binding.put("netsha80", pin);
		final int compression=fileIO.FileFormat.testInput(path, fileIO.FileFormat.TEXT, null, true, false).compression();
		if(compression==fileIO.FileFormat.RAW || compression==fileIO.FileFormat.GZIP){
			try{return MagQCNetBundle.pinnedLooseNet(binding, "net", "netsha80");}
			catch(IOException e){throw new IllegalArgumentException("Could not read or authenticate final network: "+path, e);}
		}
		// Preserve ByteFile's other supported transports; the native snapshot reader handles gzip/plain.
		pinned(binding, "net", "netsha80");
		return readNetworkBytes(path);
	}

	/** Owns only temporary paths created by this invocation, never final or preexisting outputs. */
	private static final class OwnedPartials implements AutoCloseable {
		/** A null destination stages stdout in the configured temporary directory. */
		Path create(Path destination, String prefix) throws IOException{
			//TODO: Confirmed bug - Output selects compression from this .partial name, so a final .gz
			//destination receives plain text (assignment_swap_chunk00_20261204_v1). Preserve the requested
			//encoding when staging; this does not affect numeric vectors or scoring. Behavior fix is pending.
			final Path temporary;
			if(destination==null){temporary=Files.createTempFile(prefix, ".partial");}
			else{
				Files.createDirectories(destination.getParent());
				temporary=Files.createTempFile(destination.getParent(), prefix, ".partial");
			}
			paths.add(temporary); return temporary;
		}
		/** Try-with-resources suppresses cleanup errors behind an earlier parse/write failure. */
		@Override public void close() throws IOException{
			IOException failure=null;
			for(Path temporary:paths){
				try{Files.deleteIfExists(temporary);}
				catch(IOException e){if(failure==null){failure=e;}else{failure.addSuppressed(e);}}
			}
			if(failure!=null){throw failure;}
		}
		final ArrayList<Path> paths=new ArrayList<Path>(3);
	}

	/** Validated final network, with one private worker and one reusable rounded input array. */
	public static final class Scorer {
		public Scorer(HashMap<String,String> options, int width) throws Exception{
			this(options, width, true);
		}

		/** Shared serving can discard the construction master after validating its one worker. */
		Scorer(HashMap<String,String> options, int width, boolean retainModel) throws Exception{
			this(options, width, retainModel, false);
		}

		/** Loads independently of the subnet bundle; the batch checks their widths after joining. */
		static Scorer loadConfigured(HashMap<String,String> options, boolean retainModel) throws Exception{
			return new Scorer(options, 0, retainModel, true);
		}

		/** Infers width only for parallel resource loading, never for ordinary supplied vectors. */
		private Scorer(HashMap<String,String> options, int width, boolean retainModel, boolean inferWidth) throws Exception{
			final String file=required(options, "net"), pin=required(options, "netsha80");
			final String flag=options.containsKey("dummy") ? required(options, "dummy") : "f";
			if(!Arrays.asList("t", "true", "f", "false").contains(flag)){
				throw new IllegalArgumentException("dummy= must be t or f");
			}
			dummy=flag.equals("t") || flag.equals("true");
			final MagQCGraftModel.Descriptor descriptor=MagQCGraftModel.describe(file);
			if(descriptor!=null){
				if(dummy){throw new IllegalArgumentException("A graft cannot be a dummy network");}
				pinned(options, "net", "netsha80");// The small descriptor has its own independent identity.
			}else if(options.containsKey("netmetadata")){
				pinned(options, "net", "netsha80");// Preserve the optional producer-metadata contract.
			}
			final MagQCNetBundle.InferenceModel parsed=MagQCNetBundle.parseInferenceModel(
				readPinnedNetworkBytes(descriptor==null ? file : descriptor.baseFile,
					descriptor==null ? pin : descriptor.basePin), "harness final net");
			model=retainModel ? parsed : null; sharedBinding=null;
			if(inferWidth){width=parsed.inputs();}
			worker=parsed.newWorker();
			final OutputContract baseContract=outputContract(worker, dummy);
			if(parsed.inputs()!=width || parsed.outputs()!=baseContract.names.length){
				throw new IllegalArgumentException("Final net requires input width "+width+" and "+baseContract.names.length+" outputs");
			}
			final OutputContract contract=descriptor==null ? baseContract : parseOutputContract(descriptor.outputContract);
			if(descriptor!=null){
				MagQCGraftModel.requireNative18(worker);
				if(contract.names.length!=baseContract.names.length+2 ||
					!Arrays.equals(baseContract.names, Arrays.copyOf(contract.names, baseContract.names.length))){
					throw new IllegalArgumentException("Graft must append two heads after the unchanged base contract");
				}
			}
			prediction=predictionContract(descriptor==null ? worker.getTag("magqc_prediction_contract") :
				descriptor.predictionContract, contract.names, dummy);
			validateErrorDecoding(contract, prediction);
			graftModel=descriptor==null ? null : new MagQCGraftModel(descriptor);
			graftWorker=graftModel==null ? null : graftModel.newWorker(worker);
			rawOutputs=contract.names.length;
			input=new float[width];
			requireTag("magqc_harness_contract", "prepared_raw_v1");
			requireTag("magqc_layout", expectedLayout(options));
			requireTag("magqc_encoding", "raw");
			for(String key:pinKeys(options)){requireTag("magqc_"+key, options.get(key));}
			names=prediction==null ? contract.names : prediction.outputNames(); outputMode=contract.mode;
			output=new float[names.length];
			fixtureTag=worker.getTag("magqc_fixture");
			requireTag("magqc_output_mode", baseContract.mode);
			requireTag("magqc_output_names", String.join(",", baseContract.names));
			requireTag("magqc_input_normalization", dummy ? "identity" : "embedded");
			if(dummy){
				if(worker.hasInputNormalization() || worker.getTag("mean_sd_folded")!=null || worker.getTag("normalization")!=null ||
					worker.getTag("affine_prefix_layers")!=null || worker.getTag("output_contract")!=null){
					throw new IllegalArgumentException("Dummy identity net cannot declare trained normalization/output semantics");
				}
			}else{
				final String normalization=worker.getTag("normalization");
				final boolean headers=worker.hasInputNormalization();
				final boolean folded=!headers && "true".equals(worker.getTag("mean_sd_folded")) &&
					(normalization==null || "folded".equals(normalization)) && worker.getTag("affine_prefix_layers")==null;
				final boolean affine=!headers && "explicit-affine".equals(normalization) &&
					"false".equals(worker.getTag("mean_sd_folded")) && "2".equals(worker.getTag("affine_prefix_layers"));
				// CellNet.applyInput applies these validated float32 arrays once, before
				// trained edges. Reject mixed declarations that would normalize twice.
				final boolean explicitInput=headers && "explicit-input".equals(normalization) &&
					"false".equals(worker.getTag("mean_sd_folded")) && worker.getTag("affine_prefix_layers")==null;
				if(!folded && !affine && !explicitInput){
					throw new IllegalArgumentException("Final net must embed one consistent exported normalization representation");
				}
				if(affine){
					final int[] dims=parsed.dimensions();
					if(dims.length<4 || dims[1]!=width || dims[2]!=width){
						throw new IllegalArgumentException("Explicit-affine net lacks two input-width prefix layers");
					}
				}
			}
		}

		/** Copies inference scratch from one validated model without rereading the model or resource files. */
		private Scorer(Scorer source){
			model=source.model; sharedBinding=source.sharedBinding;
			prediction=source.prediction; rawOutputs=source.rawOutputs;
			worker=sharedBinding==null ? model.newWorker() : null;
			graftModel=source.graftModel;
			graftWorker=graftModel==null || worker==null ? null : graftModel.newWorker(worker);
			input=new float[source.input.length]; output=new float[source.output.length];
			names=source.names; outputMode=source.outputMode; fixtureTag=source.fixtureTag; dummy=source.dummy;
			assert((sharedBinding!=null || worker!=source.worker) && input!=source.input && output!=source.output) :
				"Batch final-network inference requires private activations and input scratch";
		}

		/**
		 * Reuses metadata from preloaded composites; lazy callers scan metadata before first load.
		 *
		 * Keeps private score arrays. Disabling metadata reuse, or loading a binding
		 * without its reporting metadata, uses the file reader without creating another net.
		 */
		Scorer(MagQCCompositeInference.Binding binding){
			assert(binding!=null) : "Shared scoring requires the authenticated binding that owns its composite and reporting contract";
			sharedBinding=binding; model=null; worker=null; dummy=false;
			graftModel=null; graftWorker=null; fixtureTag=null;
			final String reuse=System.getProperty("bbtools.magqc.compositemetadatareuse","true");
			if(!reuse.equals("true") && !reuse.equals("false")){
				throw new IllegalArgumentException("bbtools.magqc.compositemetadatareuse requires true or false");
			}
			final OutputMetadata metadata=reuse.equals("true") ? binding.outputMetadata() : null;
			if(metadata==null){
				final String[] raw=readOutputMetadata(binding.options());
				final OutputContract contract=parseOutputContract(raw[0]);
				prediction=predictionContract(raw[1], contract.names, false);
				validateErrorDecoding(contract, prediction);
				rawOutputs=contract.names.length;
				names=prediction==null ? contract.names : prediction.outputNames(); outputMode=contract.mode;
			}else{
				prediction=metadata.prediction; rawOutputs=metadata.rawOutputs;
				names=metadata.outputNames(); outputMode=metadata.outputMode;
			}
			input=new float[binding.inputs()]; output=new float[names.length];
		}

		/** Private result storage keeps report formatting outside the composite lock. */
		float getOutput(int index){return output[index];}

		float getOutput(String name){return getOutput(name, name);}

		float getOutput(String primary, String alternate){return output[indexOf(primary, alternate)];}

		/** Legacy calibration uses original linear values; log-error targets model served values. */
		float errorReference(String quantity){return getOutput(prediction==null ? quantity : prediction.errorReferenceName(quantity));}

		/** Shared report provenance distinguishes blended values from unchanged linear-error heads. */
		void appendPredictionProvenance(ByteBuilder out){
			if(prediction!=null){
				if(prediction.hasBlend()){out.append("#reported_gene_values\tmodel-declared magnified blend\n");}
				out.append(prediction.hasLogErrors() ?
					"#error_reference\tlog errors model served predictions; legacy errors retain their original reference\n" :
					"#error_reference\toriginal linear heads; not recalibrated for blended values\n");
			}
		}

		/** Screen reports must not present the old error estimate as calibrated for the new blend. */
		String predictionNote(){return prediction==null ? "" : prediction.hasLogErrors() ?
			"Log-error estimates refer to the model-declared served predictions.\n" :
			"Error estimates refer to the original linear predictions, not the blended values.\n";}

		int indexOf(String primary, String alternate){
			for(int i=0; i<names.length; i++){
				if(names[i].equals(primary) || names[i].equals(alternate)){return i;}
			}
			throw new IllegalStateException("Final net lacks output "+primary);
		}

		/** One caller retains this private scorer for its entire worker lifetime. */
		public Scorer newWorker(){return new Scorer(this);}

		/** Copies the validated reporting contract without retaining mutable output-name arrays. */
		OutputMetadata outputMetadata(){return new OutputMetadata(prediction, rawOutputs, names, outputMode);}

		/** Resource identity and semantic mismatches fail before any output is opened. */
		private void requireTag(String key, String expected){
			if(!expected.equals(worker.getTag(key))){throw new IllegalArgumentException("Final net contract mismatch: "+key);}
		}

		/** Names, resource pins and dummy status travel with both file and stdout scores. */
		void header(ByteBuilder out, HashMap<String,String> options){
			out.append("#schema_version\tmagqc_prepared_scores_v1\n");
			appendBindings(out, options);
			out.append("#encoding\traw\n#netsha80\t").append(options.get("netsha80")).nl();
			out.append("#input_width\t").append(input.length).nl();
			out.append("#output_mode\t").append(outputMode).nl();
			out.append("#dummy\t").append(dummy ? "PLUMBING_ONLY" : "false").nl();
			if("synthetic_weights".equals(fixtureTag)){out.append("#fixture\tSYNTHETIC_WEIGHTS_NOT_ACCURACY\n");}
			if(!dummy){out.append("#error_estimates\tpredicted absolute fraction-point errors; not confidence intervals\n");}
			appendPredictionProvenance(out);
			out.append("#columns\trow_index\tbin_id");
			for(String name:names){out.tab().append(name);} out.nl();
		}

		/** Parses only used formatter bytes, retaining the exact rounded values seen by training. */
		void score(ByteBuilder row, long ordinal, String id, ByteBuilder out){
			evaluate(row, id);
			out.append(ordinal).tab().append(id);
			for(int i=0; i<names.length; i++){
				out.tab().appendSlow(getOutput(i));
			}
			out.nl();
		}

		/** Shared inference arithmetic for the developer harness and public assembly client. */
		void evaluate(ByteBuilder row, String id){
			assert(row.length()>0 && row.array[row.length()-1]=='\n') : "Prepared formatter must terminate one row";
			int first=0, term=0;
			for(int pos=0; pos<row.length(); pos++){
				final byte value=row.array[pos];
				if(value=='\t' || value=='\n'){
					if(term>=input.length || pos==first || (value=='\n' && pos!=row.length()-1)){
						throw new IllegalStateException("Malformed formatted composite row: "+id);
					}
					// Native decimal parsing accumulates digits in longs; unusually wide fields need its safe slow path.
					final float parsed=pos-first<=18 ? Parse.parseFloat(row.array, first, pos) :
						(float)Parse.parseDoubleSlow(row.array, first, pos);
					if(!Float.isFinite(parsed)){throw new IllegalArgumentException("Nonfinite final-net input: "+id);}
					input[term++]=parsed; first=pos+1;
				}
			}
			if(first!=row.length() || term!=input.length){throw new IllegalStateException("Formatted composite width mismatch: "+id);}
			evaluateInput(id);
		}

		/** Runs validated input scratch and captures outputs before another bin can overwrite them. */
		private void evaluateInput(String id){
			if(sharedBinding!=null){
				output=prok.ProkCC.calcCCSynced(input, sharedBinding);
				if(output.length!=names.length){throw new IllegalStateException("Shared final-net output width changed: "+id);}
				return;
			}
			worker.applyInput(input); worker.feedForward();
			for(int i=0; i<worker.numOutputs(); i++){
				final float value=worker.getOutput(i);
				output[i]=value;
				if(!Float.isFinite(value)){throw new IllegalStateException("Nonfinite final-net output "+i+": "+id);}
			}
			if(graftWorker!=null){graftWorker.appendAfterBase(output, worker.numOutputs());}
			if(TRACE_BIN!=null && (TRACE_BIN.equals(id) || TRACE_BIN.equals("*"))){
				if(graftWorker==null){throw new IllegalArgumentException("Graft tracing requires worker-mode graft inference");}
				// Wildcard mode retains one fresh file per assembly; collisions fail in the writer.
				final String destination=TRACE_BIN.equals("*") ?
					Paths.get(TRACE_PATH, Paths.get(id).getFileName().toString()+".tsv").toString() : TRACE_PATH;
				graftWorker.writeActivationTrace(destination, input);
			}
			if(prediction!=null){prediction.apply(output);}
		}
		/** Copies caller values into owned scratch and returns an independent snapshot. */
		public float[] evaluateCopy(float[] values){
			if(values==null || values.length!=input.length){throw new IllegalArgumentException("Composite input width mismatch");}
			for(int i=0; i<values.length; i++){
				final float value=values[i];
				if(!Float.isFinite(value)){throw new IllegalArgumentException("Nonfinite composite input at "+i);}
				input[i]=value;
			}
			evaluateInput("synchronized API");
			return output.clone();
		}
		private final MagQCCompositeInference.Binding sharedBinding;
		private final MagQCPredictionContract prediction;
		private final MagQCGraftModel graftModel;
		private final ml.CellNetGraft graftWorker;
		private final int rawOutputs;
		private float[] output;

		/** Reporting contract captured after model validation; output names are copied on entry and access. */
		static final class OutputMetadata {
			OutputMetadata(MagQCPredictionContract prediction_, int rawOutputs_, String[] names_, String outputMode_){
				prediction=prediction_; rawOutputs=rawOutputs_; names=names_.clone(); outputMode=outputMode_;
			}
			String[] outputNames(){return names.clone();}
			final MagQCPredictionContract prediction;
			final int rawOutputs;
			private final String[] names;
			final String outputMode;
		}

		final CellNet worker;
		private final MagQCNetBundle.InferenceModel model;
		final float[] input;
		final String[] names;
		final String outputMode;
		final String fixtureTag;
		final boolean dummy;
		/** Opt-in developer diagnostics; ordinary inference performs no trace allocation or I/O. */
		private static final String TRACE_BIN=System.getProperty("magqc.trace.bin");
		private static final String TRACE_PATH=System.getProperty("magqc.trace.path");
	}

	/** ByteFile-backed prepared schema reader; reuses one typed row across the entire stream. */
	private static final class PreparedReader implements AutoCloseable {
		PreparedReader(String path, MagQCPreparedBin prepared, String familyPin, int familyCount){
			if(prepared!=null){
				if(path!=null || prepared.families.length!=familyCount){
					throw new IllegalArgumentException("Assembly family width must match the bound subnet roster");
				}
				prepared.validate(); input=null; bin=prepared; expectedColumns=0; return;
			}
			input=ByteFile.makeByteFile(path, true); bin=new MagQCPreparedBin(familyCount);
			try{
				final byte[] schema=input.nextLine();
				final boolean legacy=Arrays.equals(schema,("#schema_version\t"+MagQCPreparedBin.SCHEMA).getBytes(StandardCharsets.UTF_8));
				final boolean v2=Arrays.equals(schema,("#schema_version\t"+MagQCPreparedBin.SCHEMA_V2).getBytes(StandardCharsets.UTF_8));
				final boolean v3=Arrays.equals(schema,("#schema_version\t"+MagQCPreparedBin.SCHEMA_V3).getBytes(StandardCharsets.UTF_8));
				if(!legacy && !v2 && !v3){throw new IllegalArgumentException("Prepared schema/header binding mismatch");}
				expectedColumns=v3 ? 23 : v2 ? 22 : 20;
				requireLine("#family_list_sha80\t"+familyPin);
				requireLine("#columns\t"+(v3 ? MagQCPreparedBin.COLUMNS_V3 : v2 ? MagQCPreparedBin.COLUMNS_V2 : MagQCPreparedBin.COLUMNS));
			}catch(RuntimeException|Error failure){
				try{close();}catch(RuntimeException cleanup){failure.addSuppressed(cleanup);}
				throw failure;
			}
		}
		/** Header order and exact vocabulary are part of the versioned input contract. */
		private void requireLine(String expected){
			final byte[] actual=input.nextLine();
			if(actual==null || !Arrays.equals(actual, expected.getBytes(java.nio.charset.StandardCharsets.UTF_8))){
				throw new IllegalArgumentException("Prepared schema/header binding mismatch");
			}
		}
		/**
		 * Exposes one checked reusable row. The declared schema fixes the body width
		 * at 20, 22 or 23 fields before the typed row parser runs; it is not inferred
		 * independently from each row. Empty lines and extra headers are invalid data.
		 */
		MagQCPreparedBin next(){
			if(closed){throw new IllegalStateException("Prepared input is closed");}
			if(input==null){if(consumed){return null;} consumed=true; return bin;}
			final byte[] line=input.nextLine();
			if(line==null){return null;}
			rowParser.set(line);
			if(rowParser.terms()!=expectedColumns){
				throw new IllegalArgumentException("Prepared body width differs from declared header: expected "+expectedColumns+" fields, found "+rowParser.terms());
			}
			bin.parse(line); return bin;
		}
		/** Input close errors prevent final publication, including under try-with-resources cleanup. */
		@Override public void close(){
			if(closed){return;} closed=true;
			if(input!=null && input.close()){throw new RuntimeException("I/O error reading prepared bins");}
		}
		final ByteFile input;
		final MagQCPreparedBin bin;
		final int expectedColumns;
		final LineParser1 rowParser=new LineParser1('\t');
		boolean closed;
		boolean consumed;
	}

	/** Makes the native asynchronous writer participate in suppressed-exception-safe cleanup. */
	private static final class Output implements AutoCloseable {
		Output(Path file){writer=new ByteStreamWriter(file.toString(), true, false, true); writer.start();}
		@Override public void close(){
			if(writer.poisonAndWait()){throw new RuntimeException("I/O error writing composite vectors/identities");}
		}
		final ByteStreamWriter writer;
	}

	private static final String[] PIN_KEYS={"bundlesha80", "familylistsha80", "subnetmanifestsha80",
		"expectedcopytablesha80", "subnetpopulationssha80"};
	private static final String[] V19_PIN_KEYS={"bundlesha80", "familylistsha80", "subnetmanifestsha80", "expectedcopytablesha80"};
	private static final String[] DUMMY_NAMES={"dummy_0", "dummy_1", "dummy_2"};
	private static final String[] SIX_NAMES={"gene_completeness", "gene_contamination",
		"abs_residual_gene_completeness", "abs_residual_gene_contamination", "contamination_ge_0.01", "completeness_gt_0.99"};
	private static final String SIX_CONTRACT="{\"error_target_rule\":\"same_forward_absolute_residual_stop_gradient\",\"mode\":\"live_six\",\"outputs\":[\""+
		String.join("\",\"", SIX_NAMES)+"\"],\"selection\":\"value_only\",\"source_labels\":2}";

	private static OutputContract outputContract(CellNet worker, boolean dummy){
		return dummy ? new OutputContract("dummy3", DUMMY_NAMES) : parseOutputContract(worker.getTag("output_contract"));
	}

	/** Loads both declarations for shared serving without loading a second network. */
	private static String[] readOutputMetadata(HashMap<String,String> options){
		try{
			final String file=pinned(options, "net", "netsha80");
			final MagQCGraftModel.Descriptor descriptor=MagQCGraftModel.describe(file);
			if(descriptor!=null){return new String[]{descriptor.outputContract, descriptor.predictionContract};}
			final byte[] bytes=readNetworkBytes(file);
			final String[] metadata=new String[2];
			for(final String line:new String(bytes, StandardCharsets.UTF_8).split("\\r?\\n")){
				final int slot=line.startsWith("##output_contract ") ? 0 :
					line.startsWith("##magqc_prediction_contract ") ? 1 : -1;
				if(slot>=0){
					if(metadata[slot]!=null){throw new IllegalArgumentException("Duplicate final-net output metadata");}
					metadata[slot]=line.substring(line.indexOf(' ')+1);
				}
			}
			if(metadata[0]==null){throw new IllegalArgumentException("Final net is missing output_contract");}
			return metadata;
		}catch(IOException e){throw new IllegalArgumentException("Could not read final-net contract", e);}
	}

	/** Absent interpretation metadata preserves legacy output behavior. */
	private static MagQCPredictionContract predictionContract(String text, String[] names, boolean dummy){
		if(text==null){return null;}
		if(dummy){throw new IllegalArgumentException("Dummy nets cannot declare biological prediction semantics");}
		return MagQCPredictionContract.parse(text, names);
	}

	private static OutputContract parseOutputContract(String contract){
		if(SIX_CONTRACT.equals(contract)){return new OutputContract("live_six", SIX_NAMES);}
		if(contract==null || contract.indexOf("\"mode\":\"explicit\"")<0 ||
				(contract.indexOf("\"schema\":\"explicit_targets_v1\"")<0 && contract.indexOf("\"schema\":\"explicit_targets_v2\"")<0)){
			throw new IllegalArgumentException("Unsupported final-net output contract");
		}
		final ArrayList<String> names=new ArrayList<String>();
		final HashSet<String> seen=new HashSet<String>();
		for(int start=contract.indexOf("\"name\":\""); start>=0; start=contract.indexOf("\"name\":\"", start)){
			start+=8;
			final int end=contract.indexOf('"', start);
			if(end<0){throw new IllegalArgumentException("Malformed explicit final-net output name");}
			final String name=contract.substring(start, end);
			if(name.length()<1 || name.indexOf('\\')>=0 || !seen.add(name)){
				throw new IllegalArgumentException("Malformed or duplicate explicit final-net output name");
			}
			names.add(name);
		}
		if(names.size()<1){throw new IllegalArgumentException("Explicit final-net contract has no outputs");}
		return new OutputContract("explicit", names.toArray(new String[names.size()]), contract);
	}

	/** A log-trained head must never be presented as a fractional error without inverse decoding. */
	private static void validateErrorDecoding(final OutputContract raw, final MagQCPredictionContract prediction){
		if(prediction==null){
			if(MagQCPredictionContract.requiresLogDecoding(raw.text)){
				throw new IllegalArgumentException("Log-error or clipped targets require model-declared reporting metadata");
			}
		}else{prediction.validateRawContract(raw.text);}
	}

	private static final class OutputContract {
		OutputContract(String mode_, String[] names_){this(mode_, names_, null);}
		OutputContract(String mode_, String[] names_, String text_){mode=mode_; names=names_.clone(); text=text_;}
		final String mode;
		final String[] names;
		final String text;
	}

	private static final HashMap<String,Boolean> ALLOWED=new HashMap<String,Boolean>();
	static{
		for(String key:new String[]{"in", "out", "idsout", "bundle", "familylist", "subnetmanifest",
			"expectedcopytable", "subnetpopulations", "net", "netsha80", "netmetadata", "netmetadatasha80", "scores", "dummy", "deterministic"}){ALLOWED.put(key, true);}
		for(String key:PIN_KEYS){ALLOWED.put(key, true);}
		for(String key:new String[]{"subnetfeatures", "v17inputs", "v19inputs", "v193inputs", "requiredness", "requirednesssha80", "sizemarkers", "sizemarkerssha80"}){ALLOWED.put(key, true);}
		for(String key:MagQCAssemblyInput.OPTIONS){ALLOWED.put(key, true);}
	}
}
