package prot;

import java.nio.file.Paths;
import java.util.HashMap;
import java.util.Map;

import shared.Resources;

/**
 * Resource-bound composite inference for the synchronized ProkCC API.
 * A binding contains no loaded networks. Loading validates the same contract as
 * the native harness, and discards the construction master after making one worker.
 *
 * Scoring copies the input and returns a private output array. Observation
 * preparation and subnet scoring belong to callers.
 *
 * @author Nilou
 */
public final class MagQCCompositeInference{

	/** Loads once for an owning monitor; a failed load publishes no cached state. */
	public MagQCCompositeInference(Binding binding){
		scorer=load(binding.options, binding.width);
		this.binding=binding.withOutputMetadata(scorer.outputMetadata());
	}

	/** Loads a known-needed model before its independent subnet resources finish loading. */
	private MagQCCompositeInference(HashMap<String, String> options){
		scorer=load(options, 0);
		binding=new Binding(options, scorer.input.length).withOutputMetadata(scorer.outputMetadata());
	}

	/** Takes an owned option snapshot and validates before publishing an inference instance. */
	public static MagQCCompositeInference loadConfigured(Map<String, String> options){
		if(options==null){throw new IllegalArgumentException("Configured composite requires release options");}
		return new MagQCCompositeInference(new HashMap<String, String>(options));
	}

	/**
	 * Validated identity, including model-declared width, for the synchronized cache.
	 *
	 * Includes validated output reporting metadata.
	 */
	public Binding binding(){return binding;}

	/** Width zero is internal loading without a vector; other callers supply a validated width. */
	private static MagQCNetworkHarness.Scorer load(HashMap<String, String> options, int width){
		try{
			for(String key:resources(options)){
				if(!key.equals("net")){MagQCNetworkHarness.pinned(options, key, key+"sha80");}
			}// Scorer authenticates the final network while reading its one stored snapshot.
			final MagQCNetworkHarness.Scorer loaded=width==0 ?
				MagQCNetworkHarness.Scorer.loadConfigured(options, false) :
				new MagQCNetworkHarness.Scorer(options, width, false);
			if(loaded.dummy || loaded.worker.getTag("magqc_fixture")!=null){
				throw new IllegalArgumentException("The synchronized API requires a real composite");
			}
			return loaded;
		}catch(RuntimeException e){throw e;}
		catch(Exception e){throw new IllegalArgumentException("Could not load the bound composite", e);}
	}

	/**
	 * Copies caller inputs and returns the model's declared private outputs. The instance lock also
	 * protects direct callers; ProkCC additionally serializes binding and first load.
	 * Callers must not modify their input concurrently with this call.
	 */
	public synchronized float[] score(float[] input){return scorer.evaluateCopy(input);}

	/** Resolves the release next to this installation, without loading a network. */
	public static Binding shippedDefault(int width){
		assert(width>0) : "ProkCC.calcCCSynced supplies a nonempty vector before binding its shipped model";
		final String config=Resources.findOrThrow("?prokcc/release.config");
		return new Binding(MagQCAssemblyBatch.parseOptions(new String[]{"config="+config}), width);
	}

	/** Admission and cache identity use the same explicit version and complete resource set. */
	private static String[] resources(final HashMap<String, String> options){
		final boolean v19=MagQCNetworkHarness.v19Inputs(options);
		MagQCNetworkHarness.expectedLayout(options);// Also validates the legacy v17/eight selection.
		final boolean extended=MagQCAssemblyBatch.v14Configured(options);
		if(MagQCNetworkHarness.eightFeatures(options) && !extended){
			throw new IllegalArgumentException("subnetfeatures=eight requires requiredness and size-marker resources");
		}
		return v19 ? V19_RESOURCES : extended ? EXTENDED_RESOURCES : RESOURCES;
	}

	/**
	 * Immutable configured model/resource identity for public callers. No caller-owned map is retained.
	 *
	 * Package helpers borrow the internal map read-only because cache equality
	 * and hashing depend on its contents.
	 */
	public static final class Binding{
		/**
		 * Takes the native release options and the composite input width.
		 *
		 * Validates required option syntax and a positive width. Paths become absolute
		 * and lexically normalized without resolving symlinks. Bytes and model geometry
		 * are checked when the model is loaded.
		 */
		public Binding(Map<String, String> source, int width_){
			if(source==null || width_<1){throw new IllegalArgumentException("Composite binding requires options and positive width");}
			final HashMap<String, String> snapshot=new HashMap<String, String>(source);
			final String[] required=resources(snapshot);
			width=width_; options=new HashMap<String, String>();
			options.put("subnetfeatures", MagQCNetworkHarness.eightFeatures(snapshot) ? "eight" : "six");
			options.put("v17inputs", MagQCNetworkHarness.v17Inputs(snapshot) ? "t" : "f");
			options.put("v19inputs", MagQCNetworkHarness.v19Inputs(snapshot) ? "t" : "f");
			options.put("v193inputs", MagQCNetworkHarness.v193Inputs(snapshot) ? "t" : "f");
			for(String key:required){
				final String path=snapshot.get(key), pin=snapshot.get(key+"sha80");
				if(path==null || path.isEmpty() || pin==null || !pin.matches("[0-9a-f]{20}")){
					throw new IllegalArgumentException("Composite binding requires path and sha80 for "+key);
				}
				options.put(key, Paths.get(path).toAbsolutePath().normalize().toString());
				options.put(key+"sha80", pin);
			}
			outputMetadata=null;
		}

		private Binding(HashMap<String, String> options_, int width_,
				MagQCNetworkHarness.Scorer.OutputMetadata outputMetadata_){
			options=new HashMap<String, String>(options_);
			width=width_;
			outputMetadata=outputMetadata_;
		}

		/** The expected caller vector width, checked again against the parsed model. */
		public int inputs(){return width;}

		/**
		 * Private option snapshot for same-package synchronized scorers.
		 *
		 * Package helpers borrow the owned map by reference and must not change it.
		 */
		HashMap<String, String> options(){return options;}

		/** Adds already-validated output metadata without changing model/resource identity. */
		Binding withOutputMetadata(MagQCNetworkHarness.Scorer.OutputMetadata outputMetadata_){
			return new Binding(options, width, outputMetadata_);
		}

		/** Already-validated reporting metadata, if this binding came from a loaded composite. */
		MagQCNetworkHarness.Scorer.OutputMetadata outputMetadata(){return outputMetadata;}

		/**
		 * Model plus all frozen resource paths/pins must agree before cache reuse.
		 *
		 * Equality compares width and normalized options. Loaded reporting metadata
		 * is outside the cache identity.
		 */
		@Override public boolean equals(Object other){
			if(this==other){return true;}
			if(!(other instanceof Binding)){return false;}
			final Binding binding=(Binding)other;
			return width==binding.width && options.equals(binding.options);
		}
		@Override public int hashCode(){return 31*width+options.hashCode();}

		private final HashMap<String, String> options;
		private final MagQCNetworkHarness.Scorer.OutputMetadata outputMetadata;
		private final int width;
	}

	private final MagQCNetworkHarness.Scorer scorer;
	private final Binding binding;
	private static final String[] RESOURCES={"net", "bundle", "familylist", "subnetmanifest",
		"expectedcopytable", "subnetpopulations"};
	private static final String[] EXTENDED_RESOURCES={"net", "bundle", "familylist", "subnetmanifest",
		"expectedcopytable", "subnetpopulations", "requiredness", "sizemarkers"};
	private static final String[] V19_RESOURCES={"net", "bundle", "familylist", "subnetmanifest",
		"expectedcopytable", "requiredness", "sizemarkers"};
}
