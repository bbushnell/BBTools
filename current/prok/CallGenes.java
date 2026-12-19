package prok;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicReference;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;

import dna.AminoAcid;
import dna.Data;
import dna.GeneticCode;
import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import gff.CompareGff;
import gff.GffLine;
import idaligner.QuantumAligner;
import idaligner.ScrabbleAligner;
import jgi.BBMerge;
import json.JsonObject;
import map.LongHashSet;
import parse.Parse;
import bin.AdjustEntropy;
import clade.Clade;
import clade.CladeBuilder;
import clade.CladeSearcher;
import clade.SendClade;
import parse.Parser;
import parse.PreParser;
import shared.Resources;
import shared.Shared;
import shared.KillSwitch;
import shared.Timer;
import shared.Tools;
import stream.ConcurrentReadInputStream;
import stream.ConcurrentReadOutputStream;
import stream.Read;
import stream.ReadInputStream;
import structures.ByteBuilder;
import structures.ListNum;
import template.ThreadWaiter;
import tracker.ReadStats;

/**
 * This is the executable class for gene-calling.
 * @author Brian
 * @date Sep 24, 2018
 *
 */
public class CallGenes extends ProkObject implements AutoCloseable{
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Code entrance from the command line.
	 * @param args Command line arguments
	 */
	public static void main(String[] args){
		runWithSetup(args, null);
	}

	/** Native main lifecycle with optional pre-worker configuration. Diagnostic
	 * drivers use this entry so file-cost installation, startup spans, failure
	 * propagation and final cleanup remain identical to ordinary main(). */
	public static void runWithSetup(final String[] args, final java.util.function.Consumer<CallGenes> setup){
		claimConfiguration(false);
		final CallGenesFileCost costs=CallGenesFileCost.start();
		fileCost=costs;
		int exitCode=0;
		try{
			final CallGenesTimeline timeline=CallGenesTimeline.start();
			//Start a timer immediately upon code entrance.
			Timer t=new Timer();

			//Create an instance of this class
			CallGenes x=new CallGenes(args);
			if(costs!=null && !COBALAMIN_ENABLED){costs.skippedStartup("B12_RESOURCES");}
			x.timeline=timeline;

			//Run the object
			x.run(t, setup==null ? null : ()->setup.accept(x));
			if(timeline!=null){timeline.event("OUTPUT_FLUSHED");}
		}catch(Resources.MissingResourceException e){
			System.err.print(e.getMessage());
			exitCode=1;
		}finally{fileCost=null;if(costs!=null){costs.close();}}
		if(exitCode!=0){System.exit(exitCode);}
	}
	
	/** Runs this initialized caller once and closes its owned resources on success or failure.
	 * Process-wide policy still requires a fresh JVM for independent configurations. */
	public void run(final Timer timer){
		run(timer, null);
	}

	/** Includes optional pre-worker setup in the owned cleanup scope. Each owner is
	 * closed even if processing, setup or an earlier close fails. */
	public void run(final Timer timer, final Runnable setup){
		try{
			assert(timer!=null) : "Caller timing starts before construction and must include configured processing";
			if(setup!=null){setup.run();}
			verifyTailLengthPolicy();
			process(timer);
			verifyTailLengthPolicy();
		}finally{
			try{if(callerTestingMode.enabled()){outstream.print(callerTestingMode.summary("end"));}}
			finally{close();}
		}
	}

	/** Initialize ordinary models/networks/RNA once without calling a control genome.
	 * The callback selects every model serially before starting workers, joins all
	 * workers before returning or throwing, and owns its readers/writers/classifier.
	 * This caller retains its configured resources until the callback has finished.
	 * One process-wide configuration per JVM; never invoke alongside another caller. */
	public void withReplayResources(final Runnable replay){
		try{
			if(replay==null || selectionDefaultPgm!=null || selectionPhylumCache!=null
				|| mode!=TRANSLATE || passes!=1 || perContig || proteinReference!=null
				|| stopTailReference!=null || tailCascadeReference!=null || !"off".equals(annotationMode)){
				throw new IllegalArgumentException("Replay initialization requires a fresh one-pass caller "
					+"with external benchmark classification and no refinement");
			}
			verifyTailLengthPolicy();
			initializeSharedResources();
			replay.run();
			verifyTailLengthPolicy();
		}finally{close();}
	}

	/** Preserve ordinary cleanup order, including when an earlier owner throws. */
	@Override
	public void close(){
		try{MitoSsuTierLog.closeConfigured();}
		finally{
			try{if(proteinReference!=null){proteinReference.close();}}
			finally{
				try{if(stopTailReference!=null){stopTailReference.close();}}
				finally{
					try{if(tailCascadeReference!=null){tailCascadeReference.close();}}
					finally{Shared.closeStream(outstream);}
				}
			}
		}
	}

	/**
	 * Constructor.
	 * @param args Command line arguments
	 */
	public CallGenes(String[] args){
		this(args, FamilySearchPolicy.STORED);
	}

	/** Embedded/product setup selects an explicit search policy before resource loading.
	 * Ordinary CLI construction retains its stored package policy. Mode/package argument
	 * resolution remains outside this overload; it never infers a policy from a filename. */
	public CallGenes(String[] args, final FamilySearchPolicy searchPolicy){
		this(args, searchPolicy, false);
	}

	private CallGenes(String[] args, final FamilySearchPolicy searchPolicy, final boolean embedded){
		if(searchPolicy==null){throw new IllegalArgumentException("A caller requires an explicit family search policy");}
		claimConfiguration(embedded);
		try{
		if(embedded){outStats=null;}
		NCRNA_BOUNDARY_NN_OVERRIDE=null;
		NCRNA_FAMILY_ROOT=null;
		SAMIV_RESOURCE_ROOT=null;
		MSIK_RESOURCE_ROOT=null;
		ZMPZTP_RESOURCE_ROOT=null;
		RNASEP_ENABLED=true;
		SRP_ENABLED=true;
		NCRNA_OPT_IN.clear();
		NCRNA_CONSENSUS_DDL_FAMILY=null;
		NCRNA_CONSENSUS_DDL_SELECTION=null;
		NCRNA_CONSENSUS_DDL_LEGACY=false;
		NCRNA_NATIVE_DDL=false;
		NCRNA_ORDINARY_DDL_DEFAULTS=false;
		NCRNA_DDL_BINS=0;
		NCRNA_DDL_MIN_HITS=0;
		COBALAMIN_CM_POLICY=CobalaminCmEndpointRefiner.OFF;
		COBALAMIN_CM_GA=false;
		COBALAMIN_CM_MEMBERS=7;
		COBALAMIN_CM_EXPLICIT=false;
		COBALAMIN_CM_GA_EXPLICIT=false;
		COBALAMIN_CM_MEMBERS_EXPLICIT=false;
		ncrnaCallerPolicy=null;
		
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, (embedded || args.length>40 ? null : getClass()), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		familyModeOptions=FamilyModeOptions.prepare(args, true);
		args=familyModeOptions.arguments();
		familySearchPolicy=familyModeOptions.rowScan() ? FamilySearchPolicy.SHORT_CONSENSUS_K4 : searchPolicy;
		
			//Set shared static variables prior to parsing
			ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
			ReadWrite.setZipThreads(Shared.threads());
		
			final Parser parser=parse(args, embedded);
			overwrite=parser.overwrite;
			append=parser.append;
			
			outGff=parser.out1;
			maxReads=parser.maxReads;
			validateFamilyTrainingOptions();
			validateFamilySearchPolicy();
			lengthE1Policy=lengthE1Builder.build();
			if(embedded){
				pgmList=Tools.fixExtension(pgmList);
				validateEmbeddedOptions();
				checkReadableInputs(callerInputFiles());
			}else{
				fixExtensions();
				checkFileExistence();
				validateReferenceInputs();
			}
			configureProteinSupport();
		outstream.println("Candidate starts per stop: "+GeneCaller.breakLimit);
		if(lengthE1Policy.enabled){
			outstream.println("Length e1: short="+lengthE1Policy.shortOffset+" long="+lengthE1Policy.longOffset+
				" L1="+lengthE1Policy.l1+" L2="+lengthE1Policy.l2+" units=full_candidate_amino_acids");
		}
		checkStatics(); //Adjust file-related static fields as needed for this program
		
			ffoutGff=FileFormat.testOutput(outGff, FileFormat.GFF, null, true, overwrite, append, ordered);
			ffoutAmino=FileFormat.testOutput(outAmino, FileFormat.FA, null, true, overwrite, append, ordered);
			ffout16S=FileFormat.testOutput(out16S, FileFormat.FA, null, true, overwrite, append, ordered);
			ffout18S=FileFormat.testOutput(out18S, FileFormat.FA, null, true, overwrite, append, ordered);
			ffoutIts=FileFormat.testOutput(outIts, FileFormat.FA, null, true, overwrite, append, ordered);
		
			if(ffoutGff!=null){
				assert(!ffoutGff.isSequence()) : "\nout is for gff files.  To output sequence, please use outa.";
			}
			if(ffoutAmino!=null){
				assert(!ffoutAmino.gff()) : "\nouta is for sequence data.  To output gff, please use out.";
			}
			if(ffout16S!=null){
				assert(!ffout16S.gff()) : "\nout16S is for sequence data.  To output gff, please use out.";
			}
			if(ffout18S!=null){
				assert(!ffout18S.gff()) : "\nout18S is for sequence data.  To output gff, please use out.";
			}
		
			if(ffoutIts!=null){
				assert(!ffoutIts.gff()) : "\noutits is for sequence data.  To output ITS sequence, please use outits.";
			}

			if(geneHistFile==null){geneHistBins=0;}
			else{
				assert(geneHistBins>1) : "geneHistBins="+geneHistBins+"; should be >1";
				assert(geneHistDiv>=1) : "geneHistDiv="+geneHistDiv+"; should be >=1";
			}
			geneHist=geneHistBins>1 ? new long[geneHistBins] : null;
		}catch(RuntimeException|Error failure){
			try{close();}catch(RuntimeException|Error cleanup){failure.addSuppressed(cleanup);}
			throw failure;
		}
	}

	private void configureProteinSupport(){
		final prot.FamilyEval.TestingMode testing=annotationMode.equals("tailcascade") ?
			prot.FamilyEval.TestingMode.enter(tailCascadeTestMode) : prot.FamilyEval.TestingMode.disabled();
		boolean loaded=false;
		try{
			loadProteinSupport();
			loaded=true;
		}finally{
			try{
				if(testing.enabled()){
					if(loaded){
						recordTailCascadeOverrides(testing);
						testing.markRuntimeChecked();
						outstream.print(testing.summary("startup"));
					}else{outstream.print(testing.summary("end"));}
				}
			}finally{callerTestingMode=testing.snapshot();testing.close();}
		}
	}

	private void closeAfterFailedStartup(final Throwable failure){
		try{close();}
		catch(RuntimeException | Error closeFailure){
			if(closeFailure!=failure){failure.addSuppressed(closeFailure);}
		}
	}

	/** Own the process-wide caller settings for one embedded profile in a fresh JVM.
	 * Closing resources cannot restore the static configuration for a second profile. */
	private static synchronized void claimConfiguration(final boolean embedded){
		if(embeddedCallerClaimed || embedded && ordinaryCallerConstructed){
			throw new IllegalStateException("Embedded CallGenes requires a fresh JVM and one caller profile");
		}
		if(embedded){embeddedCallerClaimed=true;}
		else{ordinaryCallerConstructed=true;}
	}
	private static boolean embeddedCallerClaimed;
	private static boolean ordinaryCallerConstructed;

	/** Starts the ordinary caller resources without CLI input/output streams. Code is supplied per genome. */
	public static EmbeddedProfile openEmbeddedProfile(final String[] args, final FamilySearchPolicy policy){
		return openEmbeddedProfile(args, policy, false);
	}

	/** Only the strictly validated trained-profile entry may use the static external-worker path. */
	private static EmbeddedProfile openEmbeddedProfile(final String[] args, final FamilySearchPolicy policy,
			final boolean externalWorkersAllowed){
		try(FamilyResourceResolver.ResolutionTrace trace=FamilyResourceResolver.traceResolutions()){
			final CallGenes owner=new CallGenes(args.clone(), policy, true);
			try{
				owner.verifyTailLengthPolicy();
				owner.initializeSharedResources(true);
				return new EmbeddedProfile(owner, trace.paths(), externalWorkersAllowed);
			}catch(RuntimeException | Error failure){
				owner.closeAfterFailedStartup(failure);
				throw failure;
			}
		}
	}

	/** One configuration and serial preparation roster. Genome calls are synchronous and may run in parallel. */
	public static final class EmbeddedProfile implements AutoCloseable{
		private EmbeddedProfile(final CallGenes owner_, final String[] paths, final boolean externalWorkersAllowed_){
			owner=owner_;provenance=new EmbeddedProvenance(owner);resourcePaths=paths.clone();
			externalWorkersAllowed=externalWorkersAllowed_;
			final ArrayList<String> names=new ArrayList<String>();
			if(calltRNA){names.add("tRNA");}
			if(call16S){names.add("legacy16S");}
			if(call23S){names.add("legacy23S");}
			if(call5S){names.add("legacy5S");}
			for(final NcrnaFamily family:GeneCaller.ncrnaFamilies){names.add(family.name);}
			Collections.sort(names);rnaFamilies=names.toArray(new String[names.size()]);
		}

		public int passes(){return owner.passes;}
		public String[] rnaFamilies(){return rnaFamilies.clone();}
		public String[] resourcePaths(){return resourcePaths.clone();}
		public String[] fallbackModelPaths(){return owner.configuredModelPaths();}

		/** Reuse ProkCC's deployment classification; never substitute source TID taxonomy.
		 * The external-worker route excludes family evidence and mutable length policies. */
		public synchronized FileModelSelection prepareModel(final String input, final String domain,
				final String phylum, final String source){
			if(!externalWorkersAllowed){
				throw new IllegalStateException("External workers require the strict trained-profile entry; public policies must use callGenome");
			}
			if(closed || preparationStarted || input==null || owner.fileModelSelections.containsKey(input)
				|| !"off".equals(owner.annotationMode) || owner.lengthE1Policy.enabled){
				throw new IllegalStateException("Prepare each unassisted input once before starting external workers: "+input);
			}
			final FileTaxonomy tax=new FileTaxonomy(domain,"unknown".equals(phylum) ? null : phylum,source);
			final FileModelSelection selection=owner.selectPreparedFileModel(input,tax,
				owner.selectionDefaultPgm,true,owner.selectionPhylumCache);
			validateReplayModelGeometry(owner.selectionDefaultPgm,selection.model);
			if(!externalModels.contains(selection.model)){externalModels.add(selection.model);}
			return selection;
		}

		/**
		 * Seal model loading before an external worker session touches caller globals.
		 *
		 * Reserves the profile for one external worker session and returns a new array
		 * of the prepared model references.
		 */
		public synchronized GeneModel[] beginCalling(){
			if(!externalWorkersAllowed || closed || preparationStarted || externalModels.isEmpty()){
				throw new IllegalStateException("External calling requires prepared models and one fresh worker session");
			}
			for(final GeneModel model:externalModels){validateReplayModelGeometry(owner.selectionDefaultPgm,model);}
			preparationStarted=true;externalCalling=true;activeCalls++;
			return externalModels.toArray(new GeneModel[externalModels.size()]);
		}

		/** External callers join their workers before releasing this lifetime reservation. */
		public synchronized void endCalling(){
			if(!externalCalling || activeCalls!=1){throw new IllegalStateException("No external worker session is active");}
			externalCalling=false;activeCalls--;
		}

		/** Resolved profile bindings. Cache clients also bind the tested provider, selected PGM and genome code. */
		public EmbeddedProvenance provenance(){return provenance;}

		/** Bind the complete roster before calling. A null path requires fixed PGM and path-independent priors. */
		public synchronized List<PreparedGenome> prepareInputs(final String[] fastaPaths){
			if(closed || preparationStarted || !externalModels.isEmpty()){
				throw new IllegalStateException("Embedded roster preparation runs once and cannot mix with external workers");
			}
			if(fastaPaths==null || fastaPaths.length==0){throw new IllegalArgumentException("An embedded roster is required");}
			preparationStarted=true;
			final ArrayList<PreparedGenome> inputs=new ArrayList<>(fastaPaths.length);
			for(String path : fastaPaths){
				if(path==null && (owner.useTaxonomy || owner.r4StartPriorLookup!=null)){
					throw new IllegalArgumentException("Taxonomy or R4 priors require an actual FASTA path");
				}
				if(path!=null){
					final File file=new File(path);
					if(!file.isFile() || !file.canRead()){
						throw new IllegalArgumentException("Embedded FASTA path is not a readable file: "+path);
					}
				}
				FileModelSelection selection=owner.fileModelSelections.get(path);
				if(selection==null){
					final FileTaxonomy tax=owner.useTaxonomy ? owner.classifyFile(path, owner.selectionThreads, true) : null;
					selection=owner.selectPreparedFileModel(path, tax, owner.selectionDefaultPgm,
						owner.useTaxonomy, owner.selectionPhylumCache);
				}
				inputs.add(new PreparedGenome(this, path, selection, owner.bindR4StartPriors(path)));
			}
			for(PreparedGenome input : inputs){validateReplayModelGeometry(owner.selectionDefaultPgm, input.selection.model);}
			prepared=true;
			return Collections.unmodifiableList(inputs);
		}

		/** Keep exclusive use of this genome's reads until the call returns. The output follows input contig order. */
		public List<ContigCall> callGenome(final PreparedGenome input, final ArrayList<Read> wholeGenome,
				final GeneticCode code){
			synchronized(this){
				if(closed || !prepared){throw new IllegalStateException("Prepare the embedded roster before calling");}
				if(input==null || input.profile!=this){throw new IllegalArgumentException("Genome requires a selection from this profile");}
				activeCalls++;
			}
			try{return owner.callEmbeddedGenome(input, wholeGenome, code);}
			finally{synchronized(this){activeCalls--;}}
		}

		/** Join all calling threads before closure. Reject early close without releasing their resources. */
		@Override
		public synchronized void close(){
			if(activeCalls!=0){throw new IllegalStateException("Join embedded genome workers before closing the profile");}
			if(closed){return;}
			closed=true;
			try{owner.verifyTailLengthPolicy();}
			finally{owner.close();}
		}

		private final CallGenes owner;
		private final EmbeddedProvenance provenance;
		private final String[] resourcePaths, rnaFamilies;
		private final boolean externalWorkersAllowed;
		private final ArrayList<GeneModel> externalModels=new ArrayList<GeneModel>();
		private boolean externalCalling;
		private boolean preparationStarted, prepared, closed;
		private int activeCalls;
	}

	/** Bounded identity snapshot taken after startup from the loaded caller and its RNA roster. */
	public static final class EmbeddedProvenance{
		private EmbeddedProvenance(final CallGenes owner){
			familyMode=owner.headCascadeReference!=null ? FamilyModeOptions.Mode.HEADS_TAILS :
				owner.tailCascadeReference!=null ? FamilyModeOptions.Mode.TAILS : FamilyModeOptions.Mode.OFF;
			searchPolicy=owner.familySearchPolicy;
			passes=owner.passes;
			rrnaProfile=RRNA17_LOADED_PROFILE;
			its=owner.callIts;
			final LinkedHashSet<String> rnas=new LinkedHashSet<>();
			if(calltRNA){rnas.add("tRNA");}
			if(call16S){rnas.add("16S");}
			if(call23S){rnas.add("23S");}
			if(call5S){rnas.add("5S");}
			if(call18S){rnas.add("18S");}
			for(NcrnaFamily family : GeneCaller.ncrnaFamilies){rnas.add(family.name);}
			rnaFamilies=Collections.unmodifiableList(new ArrayList<>(rnas));
			final LinkedHashMap<String,String> bindings=new LinkedHashMap<>();
			put(bindings, "tails_manifest", owner.tailCascadeManifest);
			put(bindings, "tails_sha80", owner.tailCascadePin);
			put(bindings, "short_manifest", owner.shortObservationManifest);
			put(bindings, "short_sha80", owner.shortObservationSha80);
			put(bindings, "heads_manifest", owner.headCascadeManifest);
			put(bindings, "heads_sha80", owner.headCascadePin);
			if(owner.r4StartMode==R4StartChooser.Mode.CHOOSE_START_ONLY){
				put(bindings, "chooser_model", owner.r4StartModel);
				put(bindings, "chooser_normalizer", owner.r4StartNormalizer);
			}
			if(owner.r4StartPriorLookup!=null){
				put(bindings, "r4_priors", owner.r4BStartResourcesFile);
				put(bindings, "r4_prior_policy", owner.r4StartPriorLookup.policy.name());
			}
			put(bindings, "rna_install_root", Data.RESOURCES());
			put(bindings, "rna_family_override_root", NCRNA_FAMILY_ROOT);
			resourceBindings=Collections.unmodifiableMap(bindings);
		}

		private static void put(final Map<String,String> bindings, final String role, final String value){
			if(value!=null){bindings.put(role, value);}
		}

		public final FamilyModeOptions.Mode familyMode;
		public final FamilySearchPolicy searchPolicy;
		public final int passes;
		public final String rrnaProfile;
		public final boolean its;
		public final List<String> rnaFamilies;
		/** Loader manifest bindings and existing pins. Package receipts identify subordinate files. */
		public final Map<String,String> resourceBindings;
	}

	/** A profile-owned selection with read-only provenance for its consumer. */
	public static final class PreparedGenome{
		private PreparedGenome(final EmbeddedProfile profile_, final String path_, final FileModelSelection selection_,
				final R4BStartResources.InputPriors priors_){
			profile=profile_;path=path_;selection=selection_;priors=priors_;
		}
		public String inputPath(){return path;}
		public String[] modelPaths(){return selection.modelPaths();}
		public String taxonomyHeader(){return selection.gffHeader();}
		public String fallback(){return selection.fallback;}
		public boolean cacheHit(){return selection.cacheHit;}
		private final EmbeddedProfile profile;
		private final String path;
		private final FileModelSelection selection;
		private final R4BStartResources.InputPriors priors;
	}

	/** Final features and sequence products for one input contig, including empty selected paths. */
	public static final class ContigCall{
		private ContigCall(final Read read, final ArrayList<Orf> features_, final GeneticCode code, final boolean callIts){
			contigId=read.id;
			features=readOnly(features_);
			proteins=readOnly(translate(read, features_, code));
			its=callIts ? readOnly(deriveItsCore(read, features_)) : Collections.emptyList();
		}
		private static <T> List<T> readOnly(final ArrayList<T> list){
			return list==null ? Collections.emptyList() : Collections.unmodifiableList(list);
		}
		public final String contigId;
		public final List<Orf> features;
		public final List<Read> proteins;
		public final List<RrnaItsDeriver.Derived> its;
	}

	private List<ContigCall> callEmbeddedGenome(final PreparedGenome input, final ArrayList<Read> reads,
			final GeneticCode code){
		final GeneModel base=input.selection.model;
		if(familyTwoPass()){
			if(reads==null){throw new IllegalArgumentException("A complete embedded genome is required");}
			// The family context releases entries from its roster. The caller retains its input list.
			try(FamilyGenome genome=prepareFamilyGenome(input.path, new ArrayList<>(reads), base, input.priors, code)){
				final ArrayList<ContigCall> results=new ArrayList<>(genome.size());
				for(int i=0; i<genome.size(); i++){
					results.add(new ContigCall(genome.read(i), genome.call(i), code, callIts));
					genome.release(i);
				}
				return Collections.unmodifiableList(results);
			}
		}
		validateWholeGenome(input.path, reads);
		final double gc=r4StartChooser==null ? 0 : measureResidentGenomeGc(input.path, reads);
		final GeneModel refined=makeMultipassModel(base, reads, null, passes, code, lengthE1Policy);
		final GeneCaller caller=configuredCaller(refined, gc, input.priors, true, code);
		final ArrayList<ContigCall> results=new ArrayList<>(reads.size());
		for(Read read : reads){results.add(new ContigCall(read, caller.callGenes(read, refined, true), code, callIts));}
		return Collections.unmodifiableList(results);
	}
	
	/*--------------------------------------------------------------*/
	/*----------------    Initialization Helpers    ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Legacy adapters cannot overwrite an embedded configuration, even after it closes. */
	public static synchronized void requireLegacyResources(){
		claimConfiguration(false);
	}

	/** Loads ordinary unassisted resources without a dummy FASTA, writers or calling pass.
	 * File-run and experimental controls are rejected before parser side effects. */
	public static EmbeddedProfile openEmbeddedProfile(final String[] args){
		validateEmbeddedOptions(args);
		return openEmbeddedProfile(args, FamilySearchPolicy.STORED, true);
	}

	/** No hidden config expansion, file outputs or genetic-code mismatch.
	 * Four explicit CDS settings preserve a trained profile across public default changes. */
	public static void validateEmbeddedOptions(final String[] args){
		if(args==null){throw new IllegalArgumentException("Embedded caller options are required");}
		final java.util.HashSet<String> seen=new java.util.HashSet<String>();
		for(final String arg:args){
			final int eq=arg==null ? -1 : arg.indexOf('=');
			if(eq<1 || eq==arg.length()-1){throw new IllegalArgumentException("Expected a literal caller key=value: "+arg);}
			final String key=arg.substring(0, eq).toLowerCase(java.util.Locale.ROOT), value=arg.substring(eq+1);
			if(!seen.add(key)){throw new IllegalArgumentException("Duplicate embedded caller option: "+key);}
			if(key.equals("e1") || key.equals("f1") || key.equals("minorfscore") || key.equals("minstartscore")){
				parseFiniteFloat(key,value);continue;
			}
			if(!key.equals("pgm") && !key.equals("passes") && !key.equals("annotation")
				&& !value.equalsIgnoreCase("t") && !value.equalsIgnoreCase("true") && !value.equals("1")
				&& !value.equalsIgnoreCase("f") && !value.equalsIgnoreCase("false") && !value.equals("0")){
				throw new IllegalArgumentException("Embedded boolean options require t/f, true/false or1/0: "+arg);
			}
			if(key.equals("pgm")){
				if(value.equalsIgnoreCase("null")){throw new IllegalArgumentException("Embedded calling requires a base PGM");}
			}else if(key.equals("passes")){
				if(!value.equals("1") && !value.equals("2")){throw new IllegalArgumentException("Embedded calling supports one or two passes");}
			}else if(key.equals("annotation")){
				if(!value.equals("off")){throw new IllegalArgumentException("Embedded calling excludes protein-assisted gene calling");}
			}else if(key.equals("taxonomy") || key.equals("cds")){
				if(!Parse.parseBoolean(value)){throw new IllegalArgumentException("Embedded calling requires "+key+"=t");}
			}else if(key.equals("18s") || key.equals("s18") || key.equals("euk") || key.equals("its")){
				if(Parse.parseBoolean(value)){throw new IllegalArgumentException("Embedded prokaryotic calling excludes "+key);}
			}else if(key.equals("trna") || key.equals("16s") || key.equals("23s") || key.equals("5s")
				|| key.equals("ncrna") || key.equals("tmrna") || key.equals("sixs") || key.equals("fmn")
				|| key.equals("sam1") || key.equals("samiv") || key.equals("msik") || key.equals("zmpztp")
				|| key.equals("tpp") || key.equals("glycine") || key.equals("cobalamin")){
				Parse.parseBoolean(value);
			}else{throw new IllegalArgumentException("Unsupported embedded caller option: "+key);}
		}
		if(!seen.contains("passes") || !seen.contains("taxonomy") || !seen.contains("annotation")
			|| !seen.contains("18s") || !seen.contains("euk")){
			throw new IllegalArgumentException("Declare passes, taxonomy=t, annotation=off,18s=f and euk=f explicitly");
		}
	}

	/** Parse arguments from the command line */
	private Parser parse(String[] args, final boolean embedded){
		
		Parser parser=new Parser();
		Integer translationTable=null;
		boolean tmrnaExplicit=false, sixsExplicit=false, eukRequested=false, onlyMode=false, slow=false;
		boolean cobalaminExplicit=false, fmnExplicit=false, sam1Explicit=false, tppExplicit=false, glycineExplicit=false;
		boolean samivExplicit=false, msikExplicit=false, zmpztpExplicit=false;
		boolean rnasepExplicit=false, srpExplicit=false;
		Boolean ncrnaExplicit=null, itsExplicit=null;
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			//[CallGenes/CG03] Split only the flag separator; paths may contain '='. Empty values still mean null.
			String[] split=arg.split("=", 2);
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(b!=null && (b.isEmpty() || b.equalsIgnoreCase("null"))){b=null;}

//			outstream.println(arg+", "+a+", "+b);
			if(PGMTools.parseStatic(arg, a, b)){
				if(isSingleFamilyFlag(a)){onlyMode=Parse.parseBoolean(b);}
			}else if(a.equals("annotation")){
				annotationMode=b==null ? "core" : b.toLowerCase(java.util.Locale.ROOT);
			}else if(a.equals("hbmreference")){
				hbmReference=b;
			}else if(a.equals("hbmdiag")){
				hbmDiagLog=b;
			}else if(a.equals("hbmtailrule")){
				hbmTailRule=b;
			}else if(a.equals("hbmtailcap")){
				hbmTailCap=Parse.parseIntKMG(b);
			}else if(a.equals("hbmsearch")){
				hbmSearch=b;
			}else if(a.equals("hbmminseeds")){
				hbmMinSeeds="auto".equalsIgnoreCase(b) ? -1 : Integer.parseInt(b);
			}else if(a.equals("hbmminseeddensity")){
				hbmMinSeedDensity=Double.parseDouble(b);
			}else if(a.equals("hbmlookahead")){
				hbmLookahead="auto".equalsIgnoreCase(b) ? -1 : Integer.parseInt(b);
			}else if(a.equals("hbmboostmode")){
				hbmBoostMode=b;
			}else if(a.equals("hbmtrainingset")){
				hbmTrainingSet=b==null ? null : b.toLowerCase(java.util.Locale.ROOT);
			}else if(a.equals("hbmprotect")){
				hbmProtection=b;
			}else if(a.equals("hbmboost")){
				hbmBoost=Float.parseFloat(b);
			}else if(a.equals("hbmstopboost")){
				hbmStopBoostSet=!"auto".equalsIgnoreCase(b);
				if(hbmStopBoostSet){hbmStopBoost=Float.parseFloat(b);}
			}else if(a.equals("tailreference")){
				stopTailReferenceFile=b;
			}else if(a.equals("tailfamilycatalog") || a.equals("tailcatalogids")){
				tailFamilyCatalog=Parse.parseBoolean(b);
			}else if(tailCascadeOptions.parse(a, b)){
				// Validate the complete option combination before loading resources.
			}else if(a.equals("testmode") || a.equals("tailtestmode")){
				tailCascadeTestMode=Parse.parseBoolean(b);
			}else if(a.equals("tailmethod")){
				stopTailMethod=b==null ? null : b.toLowerCase(java.util.Locale.ROOT);
			}else if(a.equals("tailcutoff")){
				final double cutoff=Double.parseDouble(b);
				if(!Double.isFinite(cutoff)){throw new IllegalArgumentException("tailcutoff must be finite: "+b);}
				stopTailCutoff=cutoff;
				stopTailCutoffSet=true;
			}else if(a.equals("tailbonus")){
				tailCascadeBonus=Float.parseFloat(b); tailCascadeBonusSet=true;
			}else if(a.equals("headreference")){
				headCascadeReferenceFile=b;
			}else if(a.equals("headfloor")){
				headCascadeFloor=Parse.parseInt(b, 0);
				headCascadeFloorSet=true;
			}else if(a.equals("tailexpectedhead") || a.equals("tailexpectedheads")){
				tailExpectedHeadFile=b;
			}else if(a.equals("headbonus")){
				headCascadeBonus=Float.parseFloat(b);
				headCascadeBonusSet=true;
			}else if(a.equals("headscoremode")){
				headScoreMode=GeneCaller.HeadScoreMode.parse(b);
			}else if(a.equals("headsuppression")){
				headSuppressionMode=GeneCaller.HeadSuppressionMode.parse(b);
			}else if(a.equals("r4startmode")){
				r4StartMode=R4StartChooser.Mode.parse(b);
			}else if(a.equals("r4keepnative")){
				r4KeepNativeStart=Parse.parseBoolean(b);
			}else if(a.equals("r4startarm")){
				r4StartArm=R4StartChooser.Arm.parse(b);
			}else if(a.equals("r4startmodel")){
				r4StartModel=b;
			}else if(a.equals("r4startnormalizer")){
				r4StartNormalizer=b;
			}else if(a.equals("r4bresources")){
				r4BStartResourcesFile=b;
			}else if(a.equals("r4genomegc")){
				r4ActualGenomeGc=Double.parseDouble(b);
				r4ActualGenomeGcSet=true;
			}else if(a.equals("headstartoffset")){
				headStartOffset=Float.parseFloat(b);
				headStartPowerSet=true;
			}else if(a.equals("headstartmarginpower")){
				headStartMarginPower=Double.parseDouble(b);
				headStartPowerSet=true;
			}else if(a.equals("headstartscorepower")){
				headStartScorePower=Double.parseDouble(b);
				headStartPowerSet=true;
			}else if(a.equals("headstartscale")){
				headStartScale=GeneCaller.parseHeadStartScale(b);
				headStartPowerSet=headStartScaleSet=true;
			}else if(a.equals("headcombinedscale")){
				headCascadeCombinedScale=Float.parseFloat(b);
				headCascadeCombinedScaleSet=true;
			}else if(a.equals("tailcascadeoppositepenalty")){
				tailCascadeOppositePenalty=Float.parseFloat(b); tailCascadeOppositePenaltySet=true;
			}else if(a.equals("tailbonusmode")){
				if(!"binary".equalsIgnoreCase(b) && !"margin".equalsIgnoreCase(b) &&
						!"information".equalsIgnoreCase(b) && !"formula".equalsIgnoreCase(b)){
					throw new IllegalArgumentException("tailbonusmode must be binary, margin, information or formula: "+b);
				}
				tailCascadeMarginMode="margin".equalsIgnoreCase(b); tailCascadeBonusModeSet=true;
				tailCascadeInformationMode="information".equalsIgnoreCase(b);
				tailCascadeFormulaMode="formula".equalsIgnoreCase(b);
			}else if(a.equals("tailinformation")){
				tailCascadeInformationFile=b;
			}else if(a.equals("taillengthpolicy")){
				if(b==null || b.isEmpty()){
					throw new IllegalArgumentException("taillengthpolicy requires an explicit policy file");
				}
				tailCascadeLengthPolicyFile=b;
			}else if(a.equals("tailrawscorei0override")){
				tailRawScoreI0Override=Parse.parseBoolean(b);
			}else if(a.startsWith("tail") && tailFormulaBuilder.parse(a,b)){
				// Formula constants are independent of the legacy tailbonus scale.
			}else if(a.equals("tailprotect")){
				tailCascadeProtect=Parse.parseBoolean(b); tailCascadeProtectSet=true;
			}else if(a.equals("tailboost")){
				stopTailBoost=Float.parseFloat(b);
			}else if(a.equals("tailstopboost")){
				stopTailStopBoost=Float.parseFloat(b);
			}else if(a.equals("ncrnaedge")){
				physicalNcrnaEdges=Parse.parseBoolean(b);
			}else if(a.equals("ncrnacdsstarts")){
				rnaAwareCdsStarts=Parse.parseBoolean(b);
			}else if(a.equals("in") || a.equals("infna") || 
					a.equals("fnain") || a.equals("fna") || a.equals("ref")){
				assert(b!=null);
				Tools.addFiles(b, fnaList);
			}else if(b==null && new File(arg).exists() && FileFormat.isFastaFile(arg)){
				fnaList.add(arg);
			}else if(a.equals("pgm") || a.equals("gm") || a.equals("model")){
				assert(b!=null);
				if(b.equalsIgnoreCase("auto") || b.equalsIgnoreCase("default")){
					b=Data.findPath("?model.pgm");
					pgmList.add(b);
				}else{
					Tools.addFiles(b, pgmList);
				}
			}else if(a.equals("transl_table")){
				if(b==null){throw new IllegalArgumentException("transl_table requires a supported NCBI table number");}
				translationTable=Integer.parseInt(b);
			}else if(a.equals("codefile")){
				if(b==null || b.isEmpty()){
					throw new IllegalArgumentException("codefile requires a complete genetic-code TSV path");
				}
				codeFile=b;
			}else if(b==null && new File(arg).exists() && FileFormat.isPgmFile(arg)){
				//[prok/CallGenes#001] FIXED: was pgmList.add(b), but b is null in this branch (guarded by b==null);
				//the fna branch above correctly adds arg. A bare-pgm-filename positional arg was adding null to pgmList.
				pgmList.add(arg);
			}else if(a.equals("outamino") || a.equals("aminoout") || a.equals("outa") ||
					a.equals("outaa") || a.equals("aaout") || a.equals("amino")){
				outAmino=b;
			}else if(a.equalsIgnoreCase("out16s") || a.equalsIgnoreCase("16sout")){
				out16S=b;
			}else if(a.equalsIgnoreCase("out18s") || a.equalsIgnoreCase("18sout")){
				out18S=b;
			}else if(a.equalsIgnoreCase("outits") || a.equalsIgnoreCase("itsout")){
				outIts=b;
			}else if(a.equalsIgnoreCase("its")){
				itsExplicit=Parse.parseBoolean(b);
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
				//ReadWrite.verbose=verbose;
				GeneCaller.verbose=verbose;
				ProkObject.verbose=verbose;
			}else if(a.equalsIgnoreCase("ingff") || a.equalsIgnoreCase("gffin")){
				if(!Tools.addFiles(b, inGffList)){throw new IllegalArgumentException("Cannot find reference GFF input: "+b);}
			}else if(a.equalsIgnoreCase("gffinputordinal")){
				gffInputOrdinal=Parse.parseBoolean(b);
			}
			
			else if(a.equals("json_out") || a.equalsIgnoreCase("json")){
				json_out=Parse.parseBoolean(b);
			}else if(a.equals("stats") || a.equalsIgnoreCase("outstats")){
				outStats=b;
			}else if(a.equals("cm")){
				cmEnabled=Parse.parseBoolean(b);
			}else if(a.equals("cmlocal")){
				cmLocal=Parse.parseBoolean(b);cmLocalSet=true;
			}else if(a.equals("cmlocalwide")){
				cmLocalWide=Parse.parseBoolean(b);cmLocalWideSet=true;
			}else if(a.equals("cmlocalextend")){
				cmLocalExtend=Parse.parseIntKMG(b);cmLocalExtendSet=true;
			}else if(a.equals("cmtrnaextendedgreedy")){
				cmTrnaExtendedGreedy=Parse.parseBoolean(b);cmTrnaExtendedGreedySet=true;
			}else if(a.equals("cmsmallgreedy")){
				cmSmallGreedy=Parse.parseBoolean(b);cmSmallGreedySet=true;
			}else if(a.equals("cmmodeldir")){
				cmModelDir=b;
			}else if(a.equals("cmmaxcells")){
				cmMaxCells=Parse.parseKMG(b);
			}else if(a.equals("cm18sanchors") || a.equals("cmplacementradius") ||
					a.equals("cmplacementadaptive") || a.equals("cmplacementdiag")){
				throw new IllegalArgumentException("18S CM placement is research-only; cm=t verifies "+
					"tRNA/5S while euk18s=t retains fast alignment");
			}else if(a.equals("cmwindowslack")){
				cmWindowSlack=Parse.parseIntKMG(b);
			}else if(a.equals("cmsecfallback")){
				cmSecFallback=Parse.parseBoolean(b);
			}else if(a.equals("cmdiag")){
				if(b==null || b.isEmpty()){throw new IllegalArgumentException("cmdiag requires an output path");}
				cmDiagLog=b;
			}else if(a.equalsIgnoreCase("5sattemptlog")){
				assert(b!=null) : "5sattemptlog requires a path";
				fiveSAttemptLog=b;
			}else if(a.equalsIgnoreCase("headdiag") || a.equalsIgnoreCase("headstartdiag")){
				if(b==null || b.isEmpty()){throw new IllegalArgumentException(a+" requires an output path");}
				headStartDiagLog=b;
			}else if(a.equalsIgnoreCase("r4startchoicediag")){
				if(b==null || b.isEmpty()){throw new IllegalArgumentException(a+" requires an output path");}
				r4StartChoiceDiagLog=b;
			}else if(a.equalsIgnoreCase("headstartfreeenddiag")){
				headStartFreeEndDiag=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("headstartshortdiag")){
				headStartShortDiag=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("ncrnadiag") || a.equalsIgnoreCase("r58diag")){
				if(b==null || b.isEmpty()){throw new IllegalArgumentException(a+" requires an output path");}
				ncrnaDiagLog=b;
			}else if(a.equalsIgnoreCase("ncrnavotediag")){
				if(b==null || b.isEmpty()){throw new IllegalArgumentException(a+" requires an output path");}
				ncrnaVoteDiagLog=b;
			}else if(a.equalsIgnoreCase("ncrnaboundarytrace")){
				if(b==null || b.isEmpty()){throw new IllegalArgumentException(a+" requires an output path");}
				ncrnaBoundaryTraceLog=b;
			}else if(a.equalsIgnoreCase("ncrnaboundarytracefamily")){
				ncrnaBoundaryTraceFamily=parseNcrnaFamily(b);
			}else if(a.equalsIgnoreCase("ncrnaboundaryinvocationsonly")){
				ncrnaBoundaryInvocationsOnly=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("ncrnaselectiontrace")){
				if(b==null || b.isEmpty()){throw new IllegalArgumentException(a+" requires an output path");}
				ncrnaSelectionTraceLog=b;
			}else if(a.equals("hist") || a.equalsIgnoreCase("outhist") || a.equalsIgnoreCase("lengthhist") || a.equalsIgnoreCase("lhist") || a.equalsIgnoreCase("genehist")){
				geneHistFile=b;
			}else if(a.equals("bins")){
				geneHistBins=Integer.parseInt(b);
			}else if(a.equals("binlen") || a.equals("binlength") || a.equals("histdiv")){
				geneHistDiv=Integer.parseInt(b);
			}else if(a.equals("printzero") || a.equals("pz")){
				printZeroCountHist=Parse.parseBoolean(b);
			}
			
			else if(a.equals("merge")){
				merge=Parse.parseBoolean(b);
			}else if(a.equals("ecco")){
				ecco=Parse.parseBoolean(b);
			}else if(a.equals("2pass") || a.equals("twopass")){
				if(Parse.parseBoolean(b)) {passes=2;}
			}else if(a.equals("passes")){
				passes=Integer.parseInt(b);
			}

			else if(a.equals("extended") || a.equals("extendedstats") || a.equals("verbosestats")){
				extendedStats=Parse.parseBoolean(b);
			}
			
			else if(a.equalsIgnoreCase("setbias16s")) {
				GeneCaller.biases[r16S]=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("setbias18s")) {
				GeneCaller.biases[r18S]=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("setbias23s")) {
				GeneCaller.biases[r23S]=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("setbias5s")) {
				GeneCaller.biases[r5S]=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("setbiastRNA")) {
				GeneCaller.biases[tRNA]=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("setbiasCDS")) {
				GeneCaller.biases[CDS]=Float.parseFloat(b);
			}
			
			else if(a.equals("ordered")){
				ordered=Parse.parseBoolean(b);
			}
			
			else if(a.equals("translate")){
				mode=TRANSLATE;
			}else if(a.equals("retranslate") || a.equals("detranslate")){
				mode=RETRANSLATE;
			}else if(a.equals("recode")){
				mode=RECODE;
			}
			
			else if(a.equalsIgnoreCase("minlen") || a.equals("minlength")){
				minLen=Integer.parseInt(b);
			}else if(a.equals("maxoverlapss") || a.equals("overlapss")
				|| a.equals("overlapsamestrand") || a.equals("moss")
				|| a.equalsIgnoreCase("maxOverlapSameStrand")){
				maxOverlapSameStrand=Integer.parseInt(b);
			}else if(a.equals("maxoverlapos") || a.equals("overlapos")
				|| a.equals("overlapoppositestrand") || a.equals("moos")
				|| a.equalsIgnoreCase("maxOverlapOppositeStrand")){
				maxOverlapOppositeStrand=Integer.parseInt(b);
			}else if(a.equals("maxcdscdsoverlapss")){
				Orf.maxCdsCdsOverlapSameStrand=parseNonnegativeInt(a, b);
			}else if(a.equals("maxcdscdsoverlapos")){
				Orf.maxCdsCdsOverlapOppositeStrand=parseNonnegativeInt(a, b);
			}else if(a.equalsIgnoreCase("minStartScore")){
				minStartScore=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("minStopScore")){
				minStopScore=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("minInnerScore") || a.equalsIgnoreCase("minKmerScore")){
				minKmerScore=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("minOrfScore") || a.equalsIgnoreCase("minScore")){
				minOrfScore=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("minAvgScore")){
				minAvgScore=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("dumporfscores")){
				GeneCaller.dumpOrfScores=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("breakLimit")){
				final int limit=Integer.parseInt(b);
				if(limit< -1){throw new IllegalArgumentException("breaklimit must be -1 (unlimited) or nonnegative: "+b);}
				GeneCaller.breakLimit=(limit==-1 ? Integer.MAX_VALUE : limit);
			}else if(a.equals("relorfscorefraction")){
				GeneCaller.relativeOrfScoreFraction=parseFiniteFloat(a, b);
			}else if(a.equals("relorfscoreoffset")){
				GeneCaller.relativeOrfScoreOffset=parseFiniteFloat(a, b);
			}else if(a.equals("relstartscoremargin")){
				GeneCaller.relativeStartScoreMargin=parseFiniteFloat(a, b);
			}else if(a.equals("relstartcodingfactor")){
				GeneCaller.relativeStartCodingFactor=parseNonnegativeFloat(a, b);
			}else if(a.equals("startrankfloor")){
				GeneCaller.startRankFloor=parseNonnegativeInt(a, b);
			}else if(a.equals("startrankdivisor")){
				GeneCaller.startRankDivisor=parseNonnegativeInt(a, b);
			}else if(a.equals("cdscdsoverlaplengthpower")){
				Orf.cdsCdsOverlapLengthPower=parseOverlapPower(a, b);
			}else if(a.equals("cdscdsoverlapoffset")){
				Orf.cdsCdsOverlapOffset=parseNonnegativeInt(a, b);
			}else if(a.equals("cdscdsoverlappenaltypower")){
				Orf.cdsCdsOverlapPenaltyPower=parseOverlapPower(a, b);
			}else if(a.equalsIgnoreCase("clearcutoffs") || a.equalsIgnoreCase("clearfilters")){
				GeneCaller.breakLimit=9999;
				minOrfScore=-9999;
				minAvgScore=-9999;
				minKmerScore=-9999;
				minStopScore=-9999;
				minStartScore=-9999;
			}

			else if(lengthE1Builder.parse(a, b)){}
			else if(a.equalsIgnoreCase("e1")){
				Orf.e1=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("e2")){
				Orf.e2=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("e3")){
				Orf.e3=Float.parseFloat(b);
			}
			else if(a.equalsIgnoreCase("f1")){
				Orf.f1=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("f2")){
				Orf.f2=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("f3")){
				Orf.f3=Float.parseFloat(b);
			}
			else if(a.equalsIgnoreCase("p0")){
				GeneCaller.p0=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("p1")){
				GeneCaller.p1=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("p2")){
				GeneCaller.p2=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("p3")){
				GeneCaller.p3=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("p4")){
				GeneCaller.p4=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("p5")){
				GeneCaller.p5=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("p6")){
				GeneCaller.p6=Float.parseFloat(b);
			}
			else if(a.equalsIgnoreCase("q1")){
				GeneCaller.q1=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("q2")){
				GeneCaller.q2=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("q3")){
				GeneCaller.q3=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("q4")){
				GeneCaller.q4=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("q5")){
				GeneCaller.q5=Float.parseFloat(b);
			}
			else if(a.equalsIgnoreCase("lookback")){
				GeneCaller.lookbackPlus=GeneCaller.lookbackMinus=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("lookbackplus")){
				GeneCaller.lookbackPlus=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("lookbackminus")){
				GeneCaller.lookbackMinus=Integer.parseInt(b);
			}
			
			else if(a.equalsIgnoreCase("compareto")){
				compareToGff=b;
			}

			else if(a.equalsIgnoreCase("orfnet") || a.equalsIgnoreCase("scorenet")){
				orfNetPath=b;
			}else if(a.equalsIgnoreCase("orfnetlow") || a.equalsIgnoreCase("netlow")){
				orfNetLowPath=b;
			}else if(a.equalsIgnoreCase("orfnetmid") || a.equalsIgnoreCase("netmid")){
				orfNetMidPath=b;
			}else if(a.equalsIgnoreCase("orfnethigh") || a.equalsIgnoreCase("nethigh")){
				orfNetHighPath=b;
			}else if(a.equalsIgnoreCase("orfnets") || a.equalsIgnoreCase("nets")){
				orfNetPaths=b.split(",");
			}else if(a.equalsIgnoreCase("gcmeans") || a.equalsIgnoreCase("gct") || a.equalsIgnoreCase("gcthresholds")){
				String[] parts=b.split(",");
				gcMeans=new float[parts.length];
				for(int j=0; j<parts.length; j++){gcMeans[j]=Float.parseFloat(parts[j]);}
			}else if(a.equalsIgnoreCase("stopnets")){
				stopNetPaths=b.split(",");
			}else if(a.equalsIgnoreCase("nnstrength")){
				Orf.NN_STRENGTH=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("nnthreshold")){
				Orf.NN_THRESHOLD=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("nnstopstrength")){
				Orf.NN_STOP_STRENGTH=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("nnstopthreshold")){
				Orf.NN_STOP_THRESHOLD=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("metanet")){
				metaNetPath=b;
			}else if(a.equalsIgnoreCase("metanets")){
				metaNetPaths=b.split(",");
			}else if(a.equalsIgnoreCase("nnmetastrength")){
				Orf.NN_META_STRENGTH=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("nnmetathreshold")){
				Orf.NN_META_THRESHOLD=Float.parseFloat(b);
			}

			else if(a.equalsIgnoreCase("taxonomy") || a.equalsIgnoreCase("tax")){
				useTaxonomy=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("local") || a.equalsIgnoreCase("localclade")){
				useLocalClade=(b==null || Parse.parseBoolean(b));
			}else if(a.equalsIgnoreCase("server") || a.equalsIgnoreCase("serverclade")){
				useLocalClade=!(b==null || Parse.parseBoolean(b));
			}else if(a.equalsIgnoreCase("percontig")){
				perContig=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("taxaddress") || a.equalsIgnoreCase("taxserver")){
				taxAddress=b;
			}else if(a.equalsIgnoreCase("trnaalign") || a.equalsIgnoreCase("aligntrna")){
				trnaAlign=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("trnalib")){
				GeneCaller.trnaLibrary=TrnaConsensusBuilder.loadLibrary(b);
				GeneCaller.trnaModelNames=TrnaConsensusBuilder.lastLoadedNames;
				trnaLibExplicit=true;
			}else if(a.equalsIgnoreCase("trnamodel")){
				GeneCaller.trnaModels=TrnaConsensusBuilder.loadModels(b);
				trnaLibExplicit=true;
			}else if(a.equalsIgnoreCase("idpass")){
				prok.TrnaCaller.ID_PASS=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("idborderline")){
				prok.TrnaCaller.ID_BORDERLINE=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("idborderlinelong")){
				prok.TrnaCaller.ID_BORDERLINE_LONG=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("hbmpass")){
				prok.TrnaCaller.HBM_PASS=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("indextopn")){
				prok.TrnaCaller.INDEX_TOP_N_OVERRIDE=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("indexminhits")){
				prok.TrnaCaller.INDEX_MINHITS_OVERRIDE=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("adaptiveminhits") || a.equalsIgnoreCase("adaptiveshortlist")){
				prok.TrnaCaller.ADAPTIVE_MINHITS=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("adaptfloor")){
				prok.TrnaCaller.ADAPT_FLOOR=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("adapttopfrac")){
				prok.TrnaCaller.ADAPT_TOPFRAC=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("adaptqfrac")){
				prok.TrnaCaller.ADAPT_QFRAC=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("shortliststats") || a.equalsIgnoreCase("slstats")){
				prok.TrnaCaller.SHORTLIST_STATS=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("refhist")){
				prok.TrnaCaller.REFHIST=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("indexk") || a.equalsIgnoreCase("shortlistk")){
				prok.TrnaCaller.INDEX_K=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("earlyexit")){
				prok.TrnaCaller.earlyExit=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("patience")){
				prok.TrnaCaller.earlyExitPatience=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("trnadebug")){
				prok.TrnaCaller.DEBUG=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("trnaintron")){
				prok.TrnaCaller.INTRON_PASS=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("trnaintronac") || a.equalsIgnoreCase("intronanticodon")){
				prok.TrnaCaller.INTRON_ANTICODON_RECOVERY=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("trnascavenge") || a.equalsIgnoreCase("scavenge")){
				prok.TrnaCaller.SCAVENGE=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("trnascavengeonly") || a.equalsIgnoreCase("scavengeonly")){
				prok.TrnaCaller.SCAVENGE_ONLY=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("mintrnakhits") || a.equalsIgnoreCase("mintrnakmerhits")){
				prok.TrnaCaller.MIN_TRNA_KHITS=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("scavpad") || a.equalsIgnoreCase("scavengepad")){
				prok.TrnaCaller.SCAV_PAD=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("scavcollapse") || a.equalsIgnoreCase("collapsefrac")){
				prok.TrnaCaller.SCAV_COLLAPSE_FRAC=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("scavmultilocus") || a.equalsIgnoreCase("trnamultilocus")){
				prok.TrnaCaller.SCAV_MULTILOCUS=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("scavlocusoverlap") || a.equalsIgnoreCase("trnalocusoverlap")){
				prok.TrnaCaller.SCAV_LOCUS_OVERLAP_FRAC=Float.parseFloat(b);
				if(!(prok.TrnaCaller.SCAV_LOCUS_OVERLAP_FRAC>=0 && prok.TrnaCaller.SCAV_LOCUS_OVERLAP_FRAC<=1)){
					throw new IllegalArgumentException("scavlocusoverlap must be in [0,1]: "+b);
				}
			}else if(a.equalsIgnoreCase("acextract") || a.equalsIgnoreCase("anticodonextract")){
				prok.TrnaCaller.extractAnticodons=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("acvalidate") || a.equalsIgnoreCase("acthresh")){
				prok.TrnaCaller.AC_VALIDATE=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("acmargin")){
				prok.TrnaCaller.AC_MARGIN=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("trimtrna") || a.equalsIgnoreCase("trnatrim")){
				prok.TrnaCaller.trimToAlignment=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("maxtrna") || a.equalsIgnoreCase("maxtrnalen")){
				prok.TrnaCaller.MAX_TRNA_OVERRIDE=Integer.parseInt(b);
			}else if(a.equalsIgnoreCase("trnacutoff1") || a.equalsIgnoreCase("trnaregion")){
				GeneCaller.cutoff1[ProkObject.tRNA]=Float.parseFloat(b);//region-open threshold
			}else if(a.equalsIgnoreCase("trnacutoff2") || a.equalsIgnoreCase("trnacand")){
				GeneCaller.cutoff2[ProkObject.tRNA]=Float.parseFloat(b);//composite candidate threshold
			}else if(a.equalsIgnoreCase("trnacutoff3") || a.equalsIgnoreCase("trnastart")){
				GeneCaller.cutoff3[ProkObject.tRNA]=Float.parseFloat(b);//start point-score threshold
			}else if(a.equalsIgnoreCase("trnacutoff4") || a.equalsIgnoreCase("trnastop")){
				GeneCaller.cutoff4[ProkObject.tRNA]=Float.parseFloat(b);//stop point-score threshold
			}else if(a.equalsIgnoreCase("trnacutoff5") || a.equalsIgnoreCase("trnainner")){
				GeneCaller.cutoff5[ProkObject.tRNA]=Float.parseFloat(b);//avg inner-score threshold
			}else if(a.equalsIgnoreCase("trnaboundarynet")){
				//DEFAULT-ON (Brian, Aug 22 2026, via Noire): the boundary refiner ships ACTIVE
				//by default (see the post-parse resolution block below) -- trnaboundarynet=f/
				//false is now the OPT-OUT switch, not "not given." Any other value is a path
				//override (matches the existing pgm=auto/default convention's spirit, inverted).
				if(b!=null && (b.equalsIgnoreCase("f") || b.equalsIgnoreCase("false"))){
					trnaBoundaryDisabled=true;
				}else{
					trnaBoundaryNetPath=b;
				}
			}else if(a.equalsIgnoreCase("trnaboundary5net")){
				trnaBoundary5NetPath=b;
			}else if(a.equalsIgnoreCase("trnaboundary3net")){
				trnaBoundary3NetPath=b;
			}else if(a.equalsIgnoreCase("trnaboundarystarttable")){
				trnaBoundaryStartTablePath=b;
			}else if(a.equalsIgnoreCase("trnaboundarystoptable")){
				trnaBoundaryStopTablePath=b;
			}else if(a.equalsIgnoreCase("trnaboundarymargin")){
				prok.TrnaBoundaryScorer.MARGIN_THRESHOLD_START=Float.parseFloat(b);
				prok.TrnaBoundaryScorer.MARGIN_THRESHOLD_STOP=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("trnaboundarymarginstart")){
				prok.TrnaBoundaryScorer.MARGIN_THRESHOLD_START=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("trnaboundarymarginstop")){
				prok.TrnaBoundaryScorer.MARGIN_THRESHOLD_STOP=Float.parseFloat(b);
			}else if(a.equalsIgnoreCase("trnaboundarycrossenrichment")){
				prok.TrnaBoundaryVectorGen.INCLUDE_CROSS_ENRICHMENT=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("ncrna") || a.equalsIgnoreCase("generalncrna")){
				NCRNA_FAMILIES_ENABLED=Parse.parseBoolean(b);
				ncrnaExplicit=NCRNA_FAMILIES_ENABLED;
			}else if(a.equals("slow")){
				slow=Parse.parseBoolean(b);
			}else if(a.equals("rnasep")){
				RNASEP_ENABLED=Parse.parseBoolean(b);
				rnasepExplicit=true;
			}else if(a.equals("srp")){
				SRP_ENABLED=Parse.parseBoolean(b);
				srpExplicit=true;
			}else if(a.equalsIgnoreCase("euk")){
				eukRequested=Parse.parseBoolean(b);setEukFamilies(eukRequested, euk18sRuntime);
			}else if(a.equalsIgnoreCase("rrna17") || a.equalsIgnoreCase("rrna17mer")){
				setRrna17Profile(b);
			}else if(a.equalsIgnoreCase("rrna16sseedminhits")){
				RRNA16S_SEED_MIN_HITS=parseSweepInt(a, b, 1, Integer.MAX_VALUE);
				RRNA16S_SEED_MIN_HITS_EXPLICIT=true;
			}else if(a.equalsIgnoreCase("rrna23sseedminhits")){
				RRNA23S_SEED_MIN_HITS=parseSweepInt(a, b, 1, Integer.MAX_VALUE);
				RRNA23S_SEED_EXPLICIT=true;
			}else if(a.equalsIgnoreCase("rrna23sseeds")){
				if(b==null || b.isEmpty()){throw new IllegalArgumentException("rrna23sseeds requires an explicit FASTA path");}
				RRNA23S_SEEDS_OVERRIDE=b;RRNA23S_SEED_EXPLICIT=true;
			}else if(a.equalsIgnoreCase("rrna23sidpass")){
				setRrna23sIdentity(b);
			}else if(parseEuk5sFlag(a, b)){
				//Independent of the generic ncRNA and bulk rRNA profile gates.
			}else if(euk5sRuntime.parse(a, b)){
				//Resources are installed after all families have registered, before workers.
			}else if(euk18sRuntime.parse(a, b)){
				//Independent default-off family; resources are validated before workers.
			}else if(prok16sWindows.parse(a, b)){
				//Selected16S window policy and physical-edge rescue overrides.
			}else if(prok23sWindows.parse(a, b)){
				//Explicit23S-only containment experiment; default policy unchanged.
			}else if(prok16sEndpoints.parse(a, b)){
				//Family-scoped endpoint resources load only after registration.
			}else if(prok23sEndpoints.parse(a, b)){
				//Unreleased23S resources remain explicit and separate from legacy modes.
			}else if(prok5sEndpoints.parse(a, b)){
				//Bundled prok5S refinement follows the selected family; explicit opt-out remains available.
			}else if(a.equalsIgnoreCase("euk5sconsensus")){
				if(b==null || b.isEmpty()){throw new IllegalArgumentException("euk5sconsensus requires a resource path");}
				EUK5S_CONSENSUS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("rrna17prok5shbm")){
				setRrna17Prok5sHbm(b);
			}else if(a.equalsIgnoreCase("rrna17prok5sweight")){
				setRrna17Prok5sWeight(b);
			}else if(a.equalsIgnoreCase("euk5sweight")){
				setEuk5sWeight(b);
			}else if(a.equalsIgnoreCase("rrna23sendpoint") || a.equalsIgnoreCase("rrna23sendpointmode")){
				setRrna23SEndpointMode(b);
			}else if(parseNcrnaRefreshFlag(a, b)){
				//parsed by helper
			}else if(a.equalsIgnoreCase("ncrnaboundarynet")){
				NCRNA_BOUNDARY_NN_ENABLED=Parse.parseBoolean(b);
				NCRNA_BOUNDARY_NN_OVERRIDE=NCRNA_BOUNDARY_NN_ENABLED;
			}else if(a.equalsIgnoreCase("rnasepboundarynn")){
				RNASEP_BOUNDARY_NN_OVERRIDE=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("tmrnaboundarynn")){
				TMRNA_BOUNDARY_NN_OVERRIDE=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("srpsmallboundarynn")){
				SRPSMALL_BOUNDARY_NN_OVERRIDE=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("srplargeboundarynn")){
				SRPLARGE_BOUNDARY_NN_OVERRIDE=Parse.parseBoolean(b);
			}else if(SIXS_RF00013_BOUNDARY_CONFIG.parse(a, b) || SIXS_RF01685_BOUNDARY_CONFIG.parse(a, b)){
				// Subtype resources and correction ranges resolve after all parent gates.
			}else if(R58_BOUNDARY_CONFIG.parse(a, b)){
				//Explicit 5.8S correction ranges and retained-anchor refinement.
			}else if(a.equalsIgnoreCase("r58ncrnaboundarynet") || a.equalsIgnoreCase("r58boundarynn")){
				setR58BoundaryEnabled(Parse.parseBoolean(b));
			}else if(a.equalsIgnoreCase("r58ncrnaboundary3primeonly") || a.equalsIgnoreCase("r58boundary3primeonly")){
				R58_BOUNDARY_3PRIME_ONLY=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("r58ncrnaboundarymargin") || a.equalsIgnoreCase("r58boundarymargin")){
				final float margin=parseR58BoundaryMargin(b);
				R58_BOUNDARY_MARGIN_START=margin;
				R58_BOUNDARY_MARGIN_STOP=margin;
			}else if(a.equalsIgnoreCase("r58ncrnaboundarymarginstart") || a.equalsIgnoreCase("r58boundarymarginstart")){
				R58_BOUNDARY_MARGIN_START=parseR58BoundaryMargin(b);
			}else if(a.equalsIgnoreCase("r58ncrnaboundarymarginstop") || a.equalsIgnoreCase("r58boundarymarginstop")){
				R58_BOUNDARY_MARGIN_STOP=parseR58BoundaryMargin(b);
			}else if(a.equalsIgnoreCase("lsuncrnaboundarynet") || a.equalsIgnoreCase("lsuboundarynn")){
				LSU_BOUNDARY_NN_ENABLED=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("lsuncrnaboundary3primeonly") || a.equalsIgnoreCase("lsuboundary3primeonly")){
				LSU_BOUNDARY_3PRIME_ONLY=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("lsuncrnaboundarymargin") || a.equalsIgnoreCase("lsuboundarymargin")){
				final float margin=parseLsuBoundaryMargin(b);
				LSU_BOUNDARY_MARGIN_START=margin;
				LSU_BOUNDARY_MARGIN_STOP=margin;
			}else if(a.equalsIgnoreCase("lsuncrnaboundarymarginstart") || a.equalsIgnoreCase("lsuboundarymarginstart")){
				LSU_BOUNDARY_MARGIN_START=parseLsuBoundaryMargin(b);
			}else if(a.equalsIgnoreCase("lsuncrnaboundarymarginstop") || a.equalsIgnoreCase("lsuboundarymarginstop")){
				LSU_BOUNDARY_MARGIN_STOP=parseLsuBoundaryMargin(b);
			}else if(a.equalsIgnoreCase("tmrna")){
				TMRNA_ENABLED=Parse.parseBoolean(b);tmrnaExplicit=true;
			}else if(a.equalsIgnoreCase("sixs") || a.equalsIgnoreCase("ssrs") || a.equalsIgnoreCase("6s")){
				SIXS_ENABLED=Parse.parseBoolean(b);sixsExplicit=true;
			}else if(parseCobalaminFlag(a, b)){
				if(a.equals("cobalamin")){cobalaminExplicit=true;}
			}else if(parseFmnFlag(a, b)){
				if(a.equals("fmn")){fmnExplicit=true;}
			}else if(parseSam1Flag(a, b)){
				if(a.equals("sam1") || a.equals("sami")){sam1Explicit=true;}
			}else if(parseTppFlag(a, b)){
				if(a.equals("tpp")){tppExplicit=true;}
			}else if(parseGlycineFlag(a, b)){
				if(a.equals("glycine")){glycineExplicit=true;}
			}else if(a.equalsIgnoreCase("r58lsu")){
				setR58LsuEnabled(Parse.parseBoolean(b));
			}else if(a.equalsIgnoreCase("s18")){
				//18S generic-family pilot gate (cont.53; distinct from the legacy "18s" flag,
				//which PGMTools.parseStatic consumes for the PGM-path caller).
				S18_ENABLED=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("ncrnafamily")){
				NCRNA_FAMILY_FILTER=parseNcrnaFamily(b);
			}else if(a.equals("ncrnanativeddl")){
				NCRNA_NATIVE_DDL=Parse.parseBoolean(b);
			}else if(a.equals("ncrnaconsensusddl")){
				if(b!=null && b.indexOf(':')>=0){
					if(NCRNA_CONSENSUS_DDL_SELECTION==null){NCRNA_CONSENSUS_DDL_SELECTION=new NcrnaConsensusDdlSelection();}
					NCRNA_CONSENSUS_DDL_SELECTION.add(b);
				}else{
					NCRNA_CONSENSUS_DDL_LEGACY=true;
					NCRNA_CONSENSUS_DDL_FAMILY=parseNcrnaFamily(b);
				}
			}else if(a.equals("ncrnaddlbins")){
				NCRNA_DDL_BINS=parseSweepInt(a, b, 256, 32768);
				NcrnaDdlSketchBuilder.validateBins(NCRNA_DDL_BINS);
			}else if(a.equals("ncrnaddlminhits")){
				NCRNA_DDL_MIN_HITS=parseSweepInt(a, b, 1, 32768);
			}else if(a.equals("cobalaminddl")){
				if(b==null || b.isEmpty()){
					throw new IllegalArgumentException("cobalaminddl requires the explicit RF00174 profile path");
				}
				cobalaminDdlPath=b;
			}else if(a.equals("cobalaminddlconsensus")){
				cobalaminDdlConsensus=Parse.parseBoolean(b);
			}else if(a.equals("cobalamingc")){
				if(b==null || b.isEmpty()){throw new IllegalArgumentException("cobalamingc requires the complete model-GC table");}
				cobalaminGcPath=b;
			}else if(a.equals("cobalamingcweight")){
				if(b==null){throw new IllegalArgumentException("cobalamingcweight requires a nonnegative number");}
				cobalaminGcWeight=Double.parseDouble(b);
				if(!Double.isFinite(cobalaminGcWeight) || cobalaminGcWeight<0){
					throw new IllegalArgumentException("cobalamingcweight must be finite and nonnegative");
				}
				cobalaminGcWeightSet=true;
			}else if(a.equals("cobalamingccut")){
				if(b==null){throw new IllegalArgumentException("cobalamingccut requires a positive SD distance or range");}
				cobalaminGcRange=b.equalsIgnoreCase("range");
				if(!cobalaminGcRange){
					cobalaminGcCut=Double.parseDouble(b);
					if(!Double.isFinite(cobalaminGcCut) || cobalaminGcCut<=0){
						throw new IllegalArgumentException("cobalamingccut must be positive finite SD units or range");
					}
				}
				cobalaminGcCutSet=true;
			}else if(a.equals("cobalaminddlcap")){
				cobalaminDdlCap="all".equalsIgnoreCase(b) ? Integer.MAX_VALUE : Parse.parseIntKMG(b);
				if(cobalaminDdlCap!=50 && cobalaminDdlCap!=384 && cobalaminDdlCap!=Integer.MAX_VALUE){
					throw new IllegalArgumentException("cobalaminddlcap must be50,384 orall for the RF00174 comparison");
				}
				cobalaminDdlCapSet=true;
			}else if(a.equalsIgnoreCase("ncrnafamilyroot")){
				if(b==null || b.isEmpty()){
					throw new IllegalArgumentException("ncrnafamilyroot requires a directory containing manifest.tsv");
				}
				NCRNA_FAMILY_ROOT=b;
			}else if(a.equals("samivroot")){
				if(b==null){throw new IllegalArgumentException("samivroot requires a family resource directory");}
				SAMIV_RESOURCE_ROOT=b;
			}else if(a.equals("msikroot")){
				if(b==null){throw new IllegalArgumentException("msikroot requires a family resource directory");}
				MSIK_RESOURCE_ROOT=b;
			}else if(a.equals("zmpztproot")){
				if(b==null){throw new IllegalArgumentException("zmpztproot requires a family resource directory");}
				ZMPZTP_RESOURCE_ROOT=b;
			}else if(a.equalsIgnoreCase("ncrnaconsensus")){
				if(b==null){throw new IllegalArgumentException(a+" requires a consensus FASTA path");}
				NCRNA_CONSENSUS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("ncrnamodels")){
				if(b==null){throw new IllegalArgumentException(a+" requires an HBM model path");}
				NCRNA_MODELS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("ncrnakmers")){
				NCRNA_KMERS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("ncrnaseedminhits")){
				NCRNA_SEED_MIN_HITS_OVERRIDE=parseSweepInt(a, b, 1, Integer.MAX_VALUE);
			}else if(a.equalsIgnoreCase("ncrnaindexk") || a.equalsIgnoreCase("ncrnamapk")){
				NCRNA_INDEX_K_OVERRIDE=parseSweepInt(a, b, 1, 15);
			}else if(a.equalsIgnoreCase("ncrnaindextopn")){
				NCRNA_INDEX_TOP_N_OVERRIDE=parseSweepInt(a, b, 1, Integer.MAX_VALUE);
			}else if(a.equalsIgnoreCase("ncrnaindexminhits") || a.equalsIgnoreCase("ncrnafixedminhits")){
				NCRNA_INDEX_MIN_HITS_OVERRIDE=parseSweepInt(a, b, 0, Integer.MAX_VALUE);
			}else if(a.equalsIgnoreCase("ncrnaadaptiveminhits") || a.equalsIgnoreCase("ncrnaadaptiveshortlist")){
				NCRNA_ADAPTIVE_MINHITS_OVERRIDE=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("ncrnaadaptfloor")){
				NCRNA_ADAPT_FLOOR_OVERRIDE=parseNonnegativeFloat(a,b);
			}else if(a.equalsIgnoreCase("ncrnaadapttopfrac")){
				NCRNA_ADAPT_TOPFRAC_OVERRIDE=parseNonnegativeFloat(a,b);
			}else if(a.equalsIgnoreCase("ncrnaadaptqfrac")){
				NCRNA_ADAPT_QFRAC_OVERRIDE=parseNonnegativeFloat(a,b);
			}else if(a.equalsIgnoreCase("r58ncrnaminlen") || a.equalsIgnoreCase("r58minlen")){
				R58_MINLEN_OVERRIDE=parseSweepInt(a,b,1,1000);
			}else if(a.equalsIgnoreCase("ncrnastrictindexcutoff")){
				NCRNA_STRICT_INDEX_OVERRIDE=Parse.parseBoolean(b);
			}else if(a.equalsIgnoreCase("ncrnarankedfallback")){
				NCRNA_RANKED_FALLBACK_OVERRIDE=Parse.parseBoolean(b);
			}else if(a.equals("ncrnapolicy")){
				if(b==null || b.isEmpty()){throw new IllegalArgumentException("ncrnapolicy requires a joint-policy TSV path");}
				ncrnaCallerPolicy=NcrnaCallerPolicy.load(b);
			}else if(a.equalsIgnoreCase("ncrnamaxlen")){
				NCRNA_MAX_LEN_OVERRIDE=parseSweepInt(a, b, 90, Integer.MAX_VALUE);
			}else if(a.equalsIgnoreCase("rnasepkmers")){
				RNASEP_KMERS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("srpsmallkmers")){
				SRPSMALL_KMERS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("srplargekmers")){
				SRPLARGE_KMERS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("tmrnakmers")){
				TMRNA_KMERS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("sixsrf00013kmers")){
				SIXS_RF00013_KMERS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("sixsrf01685kmers")){
				SIXS_RF01685_KMERS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("r58kmers")){
				R58_KMERS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("lsukmers")){
				LSU_KMERS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("r58consensus")){
				R58_CONSENSUS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("r58models")){
				R58_MODELS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("lsuconsensus")){
				LSU_CONSENSUS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("lsumodels")){
				LSU_MODELS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("r58boundarynet")){
				R58_BOUNDARY_NET_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("r58boundarystarttable")){
				R58_BOUNDARY_START_TABLE_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("r58boundarystoptable")){
				R58_BOUNDARY_STOP_TABLE_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("lsuboundarynet")){
				LSU_BOUNDARY_NET_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("lsuboundarystarttable")){
				LSU_BOUNDARY_START_TABLE_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("lsuboundarystoptable")){
				LSU_BOUNDARY_STOP_TABLE_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("s18kmers")){
				S18_KMERS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("s18consensus")){
				S18_CONSENSUS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("s18models")){
				S18_MODELS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("tmrnaconsensus")){
				TMRNA_CONSENSUS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("tmrnamodels")){
				TMRNA_MODELS_OVERRIDE=b;
			}else if(a.equalsIgnoreCase("ncrnaidpass")){
				NCRNA_ID_PASS_OVERRIDE=parseUnitFloat(a, b);
			}else if(a.equalsIgnoreCase("ncrnaidborderline")){
				NCRNA_ID_BORDERLINE_OVERRIDE=parseUnitFloat(a, b);
			}else if(a.equalsIgnoreCase("ncrnahbmpass")){
				NCRNA_HBM_PASS_OVERRIDE=parseHbmThreshold(a, b);
			}else if(a.equalsIgnoreCase("ncrnascorea")){
				NCRNA_SCORE_A_OVERRIDE=parseFiniteFloat(a, b);
				NCRNA_SCORE_A_OVERRIDE_SET=true;
			}else if(a.equalsIgnoreCase("ncrnascoreb")){
				NCRNA_SCORE_B_OVERRIDE=parseFiniteFloat(a, b);
				NCRNA_SCORE_B_OVERRIDE_SET=true;
			}else if(a.equalsIgnoreCase("rnasepscorea")){
				RNASEP_SCORE_A_OVERRIDE=parseFiniteFloat(a, b);
				RNASEP_SCORE_A_OVERRIDE_SET=true;
			}else if(a.equalsIgnoreCase("rnasepscoreb")){
				RNASEP_SCORE_B_OVERRIDE=parseFiniteFloat(a, b);
				RNASEP_SCORE_B_OVERRIDE_SET=true;
			}else if(a.equalsIgnoreCase("srpsmallscorea")){
				SRPSMALL_SCORE_A_OVERRIDE=parseFiniteFloat(a, b);
				SRPSMALL_SCORE_A_OVERRIDE_SET=true;
			}else if(a.equalsIgnoreCase("srpsmallscoreb")){
				SRPSMALL_SCORE_B_OVERRIDE=parseFiniteFloat(a, b);
				SRPSMALL_SCORE_B_OVERRIDE_SET=true;
			}else if(a.equalsIgnoreCase("srplargescorea")){
				SRPLARGE_SCORE_A_OVERRIDE=parseFiniteFloat(a, b);
				SRPLARGE_SCORE_A_OVERRIDE_SET=true;
			}else if(a.equalsIgnoreCase("srplargescoreb")){
				SRPLARGE_SCORE_B_OVERRIDE=parseFiniteFloat(a, b);
				SRPLARGE_SCORE_B_OVERRIDE_SET=true;
			}else if(a.equalsIgnoreCase("tmrnascorea")){
				TMRNA_SCORE_A_OVERRIDE=parseFiniteFloat(a, b);
				TMRNA_SCORE_A_OVERRIDE_SET=true;
			}else if(a.equalsIgnoreCase("tmrnascoreb")){
				TMRNA_SCORE_B_OVERRIDE=parseFiniteFloat(a, b);
				TMRNA_SCORE_B_OVERRIDE_SET=true;
			}else if(a.equalsIgnoreCase("ncrnacollapsefrac")){
				NCRNA_COLLAPSE_FRAC_OVERRIDE=parseUnitFloat(a, b);
			}else if(a.equalsIgnoreCase("ncrnawindowpad") || a.equalsIgnoreCase("ncrnapad")){
				NCRNA_WINDOW_PAD_OVERRIDE=parsePadOverride(a, b);
			}else if(a.equalsIgnoreCase("rnaseppad")){
				RNASEP_PAD_OVERRIDE=parsePadOverride("rnaseppad", b);
			}else if(a.equalsIgnoreCase("srpsmallpad")){
				SRPSMALL_PAD_OVERRIDE=parsePadOverride("srpsmallpad", b);
			}else if(a.equalsIgnoreCase("srpsmallcollapsedpad")){
				SRPSMALL_COLLAPSED_PAD_OVERRIDE=parsePadOverride(a,b);
			}else if(a.equalsIgnoreCase("srplargepad")){
				SRPLARGE_PAD_OVERRIDE=parsePadOverride("srplargepad", b);
			}else if(a.equalsIgnoreCase("tmrnapad")){
				TMRNA_PAD_OVERRIDE=parsePadOverride("tmrnapad", b);
			}else if(a.equalsIgnoreCase("tmrnarescueidmargin")){
				TMRNA_RESCUE_ID_MARGIN=parseUnitFloat(a,b);
				TMRNA_RESCUE_ID_MARGIN_EXPLICIT=true;
			}else if(a.equalsIgnoreCase("tmrnarescuehbmmargin")){
				TMRNA_RESCUE_HBM_MARGIN=parseUnitFloat(a,b);
				TMRNA_RESCUE_HBM_MARGIN_EXPLICIT=true;
			}else if(a.equalsIgnoreCase("sixsrf00013pad")){
				SIXS_RF00013_PAD_OVERRIDE=parsePadOverride("sixsrf00013pad", b);
			}else if(a.equalsIgnoreCase("sixsrf01685pad")){
				SIXS_RF01685_PAD_OVERRIDE=parsePadOverride("sixsrf01685pad", b);
			}

			else if(parseFamilyIndexOverride(a,b)){}
			else if(ProkObject.parse(arg, a, b)){}

			else if(parser.parse(arg, a, b)){
				//do nothing
			}else if(parseNcrnaOptIn(a, b)){
				samivExplicit|=a.equals("samiv");
				msikExplicit|=a.equals("msik");
				zmpztpExplicit|=a.equals("zmpztp");
			}else{
				if(embedded){throw new IllegalArgumentException("Unknown embedded caller parameter "+args[i]);}
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
				//				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}

		GeneCaller.validateLengthE1HeadMode(lengthE1Builder.build(), headScoreMode);
		tailCascadeOptions.validate(annotationMode);
		tailCascadeFormula=tailFormulaBuilder.build();
		if(tailCascadeFormulaMode!=(tailCascadeFormula!=null)){
			throw new IllegalArgumentException("tailbonusmode=formula and tailform must be supplied together");
		}
		if(tailCascadeFormula!=null && tailCascadeBonusSet){
			throw new IllegalArgumentException("Formula constants replace tailbonus; do not supply both");
		}
		validateFormulaBonusPolicy(tailCascadeFormula!=null,tailCascadeOptions.hasOverrides(),tailCascadeOppositePenalty);
		validateInformationBonusPolicy(tailCascadeInformationMode,tailCascadeBonus,
			tailCascadeOptions.hasOverrides(),tailCascadeOppositePenalty);
		// Forced interleaving would otherwise affect the reference FASTA readers below.
		validateProteinTrainingOptions();
		validateFamilyTrainingOptions();
		geneticCode=selectGeneticCode(translationTable, codeFile);
		if(geneticCode!=null && mode!=TRANSLATE){
			throw new IllegalArgumentException("Explicit genetic codes currently require translate mode; "
				+"recode/detranslate use standard canonical codons");
		}
		if(pgmList.isEmpty()){
			String b=Data.findPath("?model.pgm");
			pgmList.add(b);
		}
		for(int i=0; i<pgmList.size(); i++){
			String s=pgmList.get(i);
			if(s.equalsIgnoreCase("auto") || s.equalsIgnoreCase("default")){
				pgmList.set(i, Data.findPath("?model.pgm"));
			}
		}
		
		if(trnaAlign && !trnaLibExplicit){
			loadTrnaResources();
		}else{
			// An explicit library cannot inherit bounds from a different prior loaded seed axis.
			GeneCaller.trnaKeyBounds=null;
			if(!trnaAlign){
				GeneCaller.trnaLibrary=null;
				GeneCaller.trnaModels=null;
				GeneCaller.trnaModelNames=null;
			}
		}
		//Boundary-precision NN -- SHIPPED, DEFAULT ON (Brian, Aug 22 2026, via Noire): a
		//bare callgenes invocation (no tRNA boundary flags at all) now includes the refiner
		//automatically, matching the trna skill's "bare invocation IS the tuned config"
		//convention that already governs every other tRNA default. trnaboundarynet=f (or
		//=false) is the opt-out switch (parsed above). Explicit trnaboundarynet=/5net=/3net=
		//paths still override the shipped default when given, exactly as before.
		//TWO-NET RESOLUTION (Noire's spec, Aug 22 2026): trnaboundary5net=/trnaboundary3net=
		//each fall back to trnaboundarynet= when not individually given -- so trnaboundarynet=
		//alone still fully specifies both, while either 5net=/3net= alone requires
		//trnaboundarynet= as the fallback for the other side (asserted below, not silently
		//left half-specified).
		if(!trnaBoundaryDisabled){
			final FamilyResourceResolver resolver=new FamilyResourceResolver();
			if(trnaBoundaryNetPath==null && trnaBoundary5NetPath==null && trnaBoundary3NetPath==null){
				trnaBoundaryNetPath=resolver.resolve("tRNA", "boundary", null).path;
			}
			if(trnaBoundaryStartTablePath==null){
				trnaBoundaryStartTablePath=resolver.resolve("tRNA", "boundary_start", null).path;
			}
			if(trnaBoundaryStopTablePath==null){trnaBoundaryStopTablePath=resolver.resolve("tRNA", "boundary_stop", null).path;}
		}
		final boolean boundaryNetGiven=(trnaBoundaryNetPath!=null || trnaBoundary5NetPath!=null
			|| trnaBoundary3NetPath!=null);
		final String trnaBoundaryNet5Resolved=(trnaBoundary5NetPath!=null ? trnaBoundary5NetPath : trnaBoundaryNetPath);
		final String trnaBoundaryNet3Resolved=(trnaBoundary3NetPath!=null ? trnaBoundary3NetPath : trnaBoundaryNetPath);
		assert(boundaryNetGiven==(trnaBoundaryStartTablePath!=null) && boundaryNetGiven==(trnaBoundaryStopTablePath!=null))
			: "trnaboundarynet=/trnaboundary5net=/trnaboundary3net= must be given (at least one) together with "
			+"trnaboundarystarttable=/trnaboundarystoptable=, or none of them at all.";
		assert(!boundaryNetGiven || (trnaBoundaryNet5Resolved!=null && trnaBoundaryNet3Resolved!=null))
			: "trnaboundary5net= or trnaboundary3net= was given alone without trnaboundarynet= to supply the "
			+"other side -- give trnaboundarynet= as the shared fallback, or specify both 5net=/3net= explicitly.";
		if(boundaryNetGiven){
			final FamilyResourceResolver.Overrides resources=new FamilyResourceResolver.Overrides();
			resources.boundary=trnaBoundaryNet5Resolved;resources.boundary3=trnaBoundaryNet3Resolved;
			resources.boundaryStart=trnaBoundaryStartTablePath;resources.boundaryStop=trnaBoundaryStopTablePath;
			TrnaCaller.useBoundaryResources(NcrnaFamilyLoader.loadTrnaBoundary(GeneCaller.trnaLibrary,
				GeneCaller.trnaModels, GeneCaller.trnaModelNames, ProkObject.trnaKmers, ProkObject.kLongTRna,
				resources, new FamilyResourceResolver()));
		}
		//Resolve defaults and umbrella dependencies before validating/loading any family.
		final boolean singleFamily=onlyMode && ncrnaExplicit==null;
		final boolean enableOptInFamilies=slow && NCRNA_FAMILIES_ENABLED
			&& !singleFamily && !Boolean.FALSE.equals(ncrnaExplicit);
		if(!cobalaminExplicit){COBALAMIN_ENABLED=enableOptInFamilies;}
		if(!glycineExplicit){GLYCINE_ENABLED=true;}
		resolveNcrnaDefaults(tmrnaExplicit, sixsExplicit, eukRequested, singleFamily,
			cobalaminExplicit, fmnExplicit, sam1Explicit, tppExplicit, glycineExplicit);
		if(NCRNA_FAMILIES_ENABLED && !singleFamily){
			if(!samivExplicit){enableDefaultPairedFamily("samiv", enableOptInFamilies);}
			if(!msikExplicit){enableDefaultPairedFamily("msik", enableOptInFamilies);}
			if(!zmpztpExplicit){enableDefaultPairedFamily("zmpztp", enableOptInFamilies);}
		}
		if(!NCRNA_FAMILIES_ENABLED && (rnasepExplicit && RNASEP_ENABLED || srpExplicit && SRP_ENABLED)){
			throw new IllegalArgumentException("rnasep=t and srp=t require ncrna=t");
		}
		callIts=resolveIts(itsExplicit, outIts!=null, euk18sRuntime.enabled, R58LSU_ENABLED);
		resolveRrnaDefaults();
		validateNcrnaGateCombo();
		validateNcrnaSweepOverrides();
		validateConsensusDdlOptions();
		//TODO: Probable bug - one family policy or index override suppresses ordinary DDL for every family.
		//A family sweep must bind competing families' resolved mapping routes explicitly.
		NCRNA_ORDINARY_DDL_DEFAULTS=!NCRNA_NATIVE_DDL && !NCRNA_CONSENSUS_DDL_LEGACY
			&& NCRNA_CONSENSUS_DDL_SELECTION==null && ncrnaCallerPolicy==null && !hasNcrnaIndexOverride();
		validateRrna17GateCombo();
		if(NCRNA_FAMILIES_ENABLED){loadNcrnaResources();}
		if(RRNA17_ENABLED){loadRrna17Resources(RRNA17_PROFILE);}
		else if(DEFAULT_RRNA17_MASK!=0){loadDefaultRrnaResources();}
		if(EUK5S_ENABLED){loadEuk5sResources();}
		euk5sRuntime.apply(GeneCaller.ncrnaFamilies);
		euk18sRuntime.apply(GeneCaller.ncrnaFamilies);
		prok16sWindows.apply(GeneCaller.ncrnaFamilies);
		prok23sWindows.apply(GeneCaller.ncrnaFamilies);
		prok16sEndpoints.apply(GeneCaller.ncrnaFamilies);
		prok23sEndpoints.apply(GeneCaller.ncrnaFamilies);
		prok5sEndpoints.apply(GeneCaller.ncrnaFamilies);
		if(ncrnaCallerPolicy!=null){
			ncrnaCallerPolicy.validateLoaded(GeneCaller.ncrnaFamilies);
			ncrnaCallerPolicy.report(outstream);
		}
		configureCobalaminDdl();
		NcrnaConsensusDdlSelection.validateInvocation(GeneCaller.ncrnaFamilies, NCRNA_CONSENSUS_DDL_SELECTION,
			NCRNA_CONSENSUS_DDL_FAMILY, NCRNA_DDL_BINS, NCRNA_DDL_MIN_HITS, NCRNA_ORDINARY_DDL_DEFAULTS);
		if(physicalNcrnaEdges){for(NcrnaFamily family:GeneCaller.ncrnaFamilies){NcrnaFamilyRegistry.enablePhysicalEdges(family);}}
		for(NcrnaFamily family:GeneCaller.ncrnaFamilies){if(MitoSsuModelPolicy.coverage(family.name,family.modelNames)){
			MitoSsuTierPolicy.configured();// Reject malformed experiment controls before workers or output streams.
		}}
		// Resolve omitted small-family defaults only after parsing; explicit choices
		// are order-independent. D50 limits production CM verification to tRNA/5S.
		if(!cmLocalSet){cmLocal=cmEnabled;}
		if(!cmLocalWideSet){cmLocalWide=cmEnabled && cmLocal;}
		if(!cmLocalExtendSet){cmLocalExtend=cmEnabled && cmLocal && cmLocalWide ? 64 : 0;}
		if(!cmTrnaExtendedGreedySet){cmTrnaExtendedGreedy=cmEnabled && cmLocal && cmLocalWide && cmLocalExtend>0;}
		if(!cmSmallGreedySet){cmSmallGreedy=cmEnabled && cmLocal;}
		if(cmDiagLog!=null && !cmEnabled){throw new IllegalArgumentException("cmdiag requires cm=t");}
		if(cmLocal && !cmEnabled){throw new IllegalArgumentException("cmlocal requires cm=t");}
		if(cmLocalWide && (!cmEnabled || !cmLocal)){
			throw new IllegalArgumentException("cmlocalwide requires cm=t cmlocal=t");
		}
		if(cmLocalExtend<0 || cmLocalExtend>0 && (!cmEnabled || !cmLocal || !cmLocalWide)){
			throw new IllegalArgumentException("cmlocalextend requires nonnegative padding and cm=t cmlocal=t cmlocalwide=t");
		}
		if(cmTrnaExtendedGreedy && (!cmEnabled || !cmLocal || !cmLocalWide || cmLocalExtend<=0)){
			throw new IllegalArgumentException("cmtrnaextendedgreedy requires cm=t cmlocal=t cmlocalwide=t cmlocalextend>0");
		}
		if(cmSmallGreedy && (!cmEnabled || !cmLocal)){
			throw new IllegalArgumentException("cmsmallgreedy requires cm=t cmlocal=t");
		}
		if(cmEnabled){
			boolean fiveS=call5S;
			for(NcrnaFamily family : GeneCaller.ncrnaFamilies){fiveS|=family.outputType==r5S;}
			cmLibrary=new CmRnaVerifier.Library(cmModelDir, calltRNA, fiveS, false, cmMaxCells,
				cmWindowSlack, cmSecFallback, cmLocal, cmLocalWide, cmLocalExtend, false,
				cmTrnaExtendedGreedy,cmSmallGreedy);
		}

		if(Shared.threads()<2){ordered=false;}
		assert(embedded || !fnaList.isEmpty()) : "At least 1 fasta file is required.";
		assert(!pgmList.isEmpty()) : "At least 1 pgm file is required.";
		return parser;
	}
	
	/** True only after the explicit resource has loaded and bound to the actual family. */
	public boolean hasSelectedCobalaminDdl(){return cobalaminDdlProfiles!=null && cobalaminDdlProfiles.selected();}

	/** Uses the actually parsed baseline resources/controls without calling on
	 * any input. Each returned worker owns its ranking and alignment scratch.
	 * Caller construction and this factory do not run the genome-processing loop.
	 */
	public NcrnaScavenger savedCobalaminWindowWorker(final float identity){
		return NcrnaDdlWindowAnalysis.savedWindowWorker(savedCobalaminFamily(), cobalaminDdlProfiles, identity);
	}

	/** Explicit shuffled verifier control, with discovery seeds bypassed. */
	public NcrnaScavenger shuffledCobalaminWindowWorker(final float identity, final boolean spanGate){
		return NcrnaDdlWindowAnalysis.shuffledWindowWorker(savedCobalaminFamily(), cobalaminDdlProfiles, identity, spanGate);
	}

	private NcrnaFamily savedCobalaminFamily(){
		if(!hasSelectedCobalaminDdl() || cobalaminDdlCap!=Integer.MAX_VALUE
			|| cobalaminGcPath!=null || cmEnabled || passes!=1){
			throw new IllegalStateException("Acceptance replay requires the actual selected unlimited, no-GC/no-CM single-pass baseline configuration");
		}
		NcrnaFamily selected=null;
		for(final NcrnaFamily family:GeneCaller.ncrnaFamilies){
			if(!"cobalamin_rf00174".equals(family.name)){continue;}
			if(selected!=null){throw new IllegalStateException("Replay cannot choose between duplicate configured RF00174 families");}
			selected=family;
		}
		if(selected==null){throw new IllegalStateException("The replay configuration did not load its RF00174 resource");}
		return selected;
	}

	/** Explicit RF00174 profile load; an omitted option opens no file. */
	private void configureCobalaminDdl(){
		if(cobalaminDdlPath!=null && GeneCaller.cobalaminCallerResources!=null){
			throw new IllegalArgumentException("The packaged cobalamin caller owns the merged profiles; use its complete group instead of a separate cobalaminddl override");
		}
		if(cobalaminGcPath==null && (cobalaminGcWeightSet || cobalaminGcCutSet)){
			throw new IllegalArgumentException("GC weight/cut options require cobalamingc=model_gc.tsv");
		}
		if(cobalaminGcPath!=null && (cobalaminDdlPath==null || !cobalaminGcWeightSet || !cobalaminGcCutSet)){
			throw new IllegalArgumentException("cobalamingc requires selected cobalaminddl profiles and explicit cobalamingcweight/cobalamingccut");
		}
		if(cobalaminDdlPath==null){
			if(cobalaminDdlCapSet){throw new IllegalArgumentException("cobalaminddlcap requires cobalaminddl=profile.tsv");}
			if(cobalaminDdlConsensus){throw new IllegalArgumentException("cobalaminddlconsensus requires cobalaminddl=profile.tsv");}
			return;
		}
		if(cobalaminDdlConsensus && cobalaminGcPath!=null){
			throw new IllegalArgumentException("Separate consensus scoring cannot also enable experimental GC scoring");
		}
		if(passes!=1){throw new IllegalArgumentException("cobalaminddl requires the ordinary passes=1 caller experiment");}
		NcrnaFamily selected=null;
		for(final NcrnaFamily family:GeneCaller.ncrnaFamilies){
			if("cobalamin_rf00174".equals(family.name)){
				if(selected!=null){throw new IllegalStateException("RF00174 may load once before binding hybrid profiles");}
				selected=family;
			}
		}
		if(selected==null){
			throw new IllegalArgumentException("cobalaminddl requires a loaded cobalamin RF00174 family");
		}
		final long start=System.nanoTime();
		cobalaminDdlProfiles=NcrnaDdlProfileResource.load(cobalaminDdlPath, selected.modelNames, selected.library, cobalaminDdlConsensus);
		if(cobalaminGcPath!=null){
			final NcrnaWindowGcProfile gc=NcrnaWindowGcProfile.load(cobalaminGcPath, selected.modelNames,
				cobalaminGcWeight, cobalaminGcCut, cobalaminGcRange);
			cobalaminDdlProfiles=cobalaminDdlProfiles.withGc(gc);
			outstream.println("RF00174 window GC: knownModels="+gc.knownModels()+" unknownModels="+(gc.models()-gc.knownModels())
				+" weight="+gc.weight()+" cutoff="+(gc.observedRange() ? "range" : Double.toString(gc.cutoff()))
				+" unknown=unadjusted zeroSD=exact");
		}
		cobalaminDdlCap=resolveCobalaminDdlCap(cobalaminDdlProfiles.orderOnly(), selected.indexTopN,
			cobalaminDdlCap, cobalaminDdlCapSet);
		NcrnaDdlShortlist.validateCap(cobalaminDdlProfiles, cobalaminDdlCap);
		outstream.println("RF00174 "+(cobalaminDdlProfiles.orderOnly() ? "native-eligible ordering-only" : cobalaminDdlProfiles.dual() ? "sketch-only" : "hybrid")+" profiles: models="+cobalaminDdlProfiles.models()
			+" buckets="+cobalaminDdlProfiles.buckets()+" cap="+cobalaminDdlCap
			+(cobalaminDdlConsensus ? " consensus=separate_raw_match_sum" : "")
			+" loadSeconds="+((System.nanoTime()-start)*1e-9));
	}

	/** Ordering-only profiles share the loaded caller policy; legacy modes keep their explicit cap. */
	public static int resolveCobalaminDdlCap(final boolean orderOnly, final int policyCap,
			final int requestedCap, final boolean explicit){
		if(!orderOnly){return requestedCap;}
		if(policyCap<1 || explicit && requestedCap!=policyCap){
			throw new IllegalArgumentException("Ordering-only cobalaminddlcap must agree with the loaded RF00174 shortlist policy: policy="
				+policyCap+", requested="+requestedCap+", explicit="+explicit);
		}
		return policyCap;
	}

	/** Resolves run policy before resource loading; a custom code never inherits missing rows. */
	static GeneticCode selectGeneticCode(Integer table, String file){
		if(table!=null && file!=null){throw new IllegalArgumentException("transl_table and codefile are mutually exclusive");}
		return file!=null ? GeneticCode.load(file) : table!=null ? GeneticCode.forTable(table) : null;
	}

	/** Add or remove .gz or .bz2 as needed */
	private void fixExtensions(){
		fnaList=Tools.fixExtension(fnaList);
		pgmList=Tools.fixExtension(pgmList);
		if(fnaList.isEmpty()){throw new RuntimeException("Error - at least one input file is required.");}
	}
	
	private void validateEmbeddedOptions(){
		if(mode!=TRANSLATE || passes<1 || passes>2 || perContig || maxReads>=0 || merge || ecco
			|| stream.FASTQ.FORCE_INTERLEAVED || !inGffList.isEmpty() || !fnaList.isEmpty() || geneticCode!=null
			|| !("off".equals(annotationMode) || "tailcascade".equals(annotationMode))){
			throw new IllegalArgumentException("Embedded profiles require whole genomes, one or two passes, "
				+"OFF or TAILS/HEADS+TAILS, and code and inputs supplied per genome");
		}
		for(String output : outputFiles()){
			if(output!=null){throw new IllegalArgumentException("Embedded profiles return results without CLI output paths");}
		}
	}

	private ArrayList<String> callerInputFiles(){
		final ArrayList<String> inputs=new ArrayList<String>(fnaList);
		inputs.addAll(pgmList);
		if(usesMatchInformation() && tailCascadeInformationFile!=null){inputs.add(tailCascadeInformationFile);}
		if(cmLibrary!=null){inputs.addAll(cmLibrary.paths);}
		return inputs;
	}

	private static void checkReadableInputs(final ArrayList<String> inputs){
		if(!Tools.testInputFiles(false, true, inputs.toArray(new String[0]))){
			throw new RuntimeException("\nCan't read some input files.\n");
		}
	}

	/** Ensure files can be read and written */
	private void checkFileExistence(){
		if(ncrnaSelectionTraceLog!=null && (!ncrnaBoundaryInvocationsOnly || !Tools.isOutputFileName(ncrnaSelectionTraceLog))){
			throw new IllegalArgumentException("ncrnaselectiontrace requires invocation-only boundary tracing and a named fresh output");
		}
		if(headStartShortDiag && headStartDiagLog==null){
			throw new IllegalArgumentException("headstartshortdiag requires headstartdiag output");
		}
		if(headStartFreeEndDiag && headStartDiagLog==null){
			throw new IllegalArgumentException("headstartfreeenddiag requires headstartdiag output");
		}
		if(headStartDiagLog!=null && (headCascadeReferenceFile==null || !annotationMode.equals("tailcascade"))){
			throw new IllegalArgumentException("headdiag requires annotation=tailcascade and headreference");
		}
		if(tailExpectedHeadFile!=null && headStartDiagLog==null){
			throw new IllegalArgumentException("tailexpectedhead requires the HEADS diagnostic observer");
		}
		if(headStartDiagLog!=null && (append || !Tools.isOutputFileName(headStartDiagLog))){
			throw new IllegalArgumentException("headdiag requires a named non-append output");
		}
		if(headStartDiagLog!=null && iterationFactory!=null){
			throw new IllegalArgumentException("headdiag does not support policy iteration");
		}
		if(headStartDiagLog!=null){protectHeadStartDiagOutput();}
		if(r4StartChoiceDiagLog!=null && r4StartMode==R4StartChooser.Mode.OFF){
			throw new IllegalArgumentException("r4startchoicediag requires r4startmode");
		}
		if(r4StartChoiceDiagLog!=null && !annotationMode.equals("tailcascade")){
			throw new IllegalArgumentException("r4startchoicediag requires annotation=tailcascade");
		}
		if(r4StartChoiceDiagLog!=null && (append || !Tools.isOutputFileName(r4StartChoiceDiagLog))){
			throw new IllegalArgumentException("r4startchoicediag requires a named non-append output");
		}
		if(r4StartChoiceDiagLog!=null && iterationFactory!=null){
			throw new IllegalArgumentException("r4startchoicediag does not support policy iteration");
		}
		if(r4StartChoiceDiagLog!=null){protectR4StartChoiceDiagOutput();}
		final String[] outputs=outputFiles();
		familyModeOptions.protectOutputs(outputs);
		try{
			if(familyModeOptions.deploymentPriors()){
				R4BStartResources.protectDeploymentOutputs(r4BStartResourcesFile, outputs);
			}else{R4BStartResources.protectOutputs(r4BStartResourcesFile, outputs);}
		}catch(IOException e){throw new IllegalArgumentException("Could not protect R4 B start resources", e);}
		if(ncrnaBoundaryInvocationsOnly && ncrnaBoundaryTraceLog==null){
			throw new IllegalArgumentException("ncrnaboundaryinvocationsonly requires a named boundary trace and target family");
		}
		if((ncrnaBoundaryTraceLog==null)!=(ncrnaBoundaryTraceFamily==null)){
			throw new IllegalArgumentException("ncrnaboundarytrace and ncrnaboundarytracefamily must be selected together");
		}
		if(ncrnaBoundaryTraceLog!=null && (append || outGff==null || !gffInputOrdinal || !Tools.isOutputFileName(ncrnaBoundaryTraceLog))){
			throw new IllegalArgumentException("Boundary trace requires a named non-append output and source-qualified GFF (gffinputordinal=t)");
		}
		//Ensure output files can be written
		if(!Tools.testOutputFiles(overwrite, append, false, outputs)){
			outstream.println((outGff==null)+", "+outGff);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output files "
				+outGff+", "+outAmino+", "+out16S+", "+out18S+", "+outIts+", "+outStats+", "
				+geneHistFile+", "+fiveSAttemptLog+", "+headStartDiagLog+", "+r4StartChoiceDiagLog+
				", "+ncrnaDiagLog+", "+ncrnaVoteDiagLog+", "
				+cmDiagLog+", "+cmPlacementLog+", "+hbmDiagLog+"\n");
		}
		
		//Ensure input files can be read
		ArrayList<String> foo=callerInputFiles();
		checkReadableInputs(foo);
		
		//Ensure that no file was specified multiple times
		foo.add(outGff);
		foo.add(outAmino);
		foo.add(out16S);
		foo.add(out18S);
		foo.add(outIts);
		foo.add(outStats);
		foo.add(geneHistFile);
		foo.add(fiveSAttemptLog);
		foo.add(headStartDiagLog);
		foo.add(r4StartChoiceDiagLog);
		foo.add(ncrnaDiagLog);
		foo.add(ncrnaVoteDiagLog);
		foo.add(ncrnaBoundaryTraceLog);
		foo.add(ncrnaSelectionTraceLog);
		foo.add(cmDiagLog);
		foo.add(cmPlacementLog);
		foo.add(hbmDiagLog);
		if(!Tools.testForDuplicateFiles(true, foo.toArray(new String[0]))){
			throw new RuntimeException("\nSome file names were specified multiple times.\n");
		}
		if(cmLibrary!=null){
			for(String model : cmLibrary.paths){
				for(String path : outputs){
					if(!Tools.isOutputFileName(path)){continue;}
					final File output=new File(path);
					try{
						if(output.exists() && Files.isSameFile(new File(model).toPath(), output.toPath())){
							throw new IllegalArgumentException("Output aliases input CM: "+path+" -> "+model);
						}
					}catch(IOException e){throw new IllegalArgumentException("Cannot check CM/output identity", e);}
				}
			}
		}
	}

	private String[] outputFiles(){
		return new String[]{outGff, outAmino, out16S, out18S, outIts, outStats, geneHistFile,
			fiveSAttemptLog, headStartDiagLog, r4StartChoiceDiagLog, ncrnaDiagLog, ncrnaVoteDiagLog,
			ncrnaBoundaryTraceLog, ncrnaSelectionTraceLog, cmDiagLog, cmPlacementLog,
			hbmDiagLog};
	}

	private void protectHeadStartDiagOutput(){
		final File output=new File(headStartDiagLog);
		protectDiagOutput("headdiag", output, r4StartChoiceDiagLog, "R4 start choice diagnostic output", true);
		protectDiagOutput("headdiag", output);
	}

	private void protectR4StartChoiceDiagOutput(){
		final File output=new File(r4StartChoiceDiagLog);
		protectDiagOutput("r4startchoicediag", output, headStartDiagLog, "HEADS diagnostic output", true);
		protectDiagOutput("r4startchoicediag", output);
	}

	private void protectDiagOutput(final String name, final File output){
		protectDiagOutput(name, output, outGff, "output GFF", true);
		protectDiagOutput(name, output, outAmino, "amino output", true);
		protectDiagOutput(name, output, out16S, "16S output", true);
		protectDiagOutput(name, output, out18S, "18S output", true);
		protectDiagOutput(name, output, outIts, "ITS output", true);
		protectDiagOutput(name, output, outStats, "stats output", true);
		protectDiagOutput(name, output, geneHistFile, "gene histogram output", true);
		protectDiagOutput(name, output, fiveSAttemptLog, "5S diagnostic output", true);
		protectDiagOutput(name, output, ncrnaDiagLog, "ncRNA diagnostic output", true);
		protectDiagOutput(name, output, ncrnaVoteDiagLog, "ncRNA vote diagnostic output", true);
		protectDiagOutput(name, output, ncrnaBoundaryTraceLog, "ncRNA boundary trace output", true);
		protectDiagOutput(name, output, ncrnaSelectionTraceLog, "ncRNA selection trace output", true);
		protectDiagOutput(name, output, cmDiagLog, "CM diagnostic output", true);
		protectDiagOutput(name, output, cmPlacementLog, "CM placement output", true);
		protectDiagOutput(name, output, hbmDiagLog, "HBM diagnostic output", true);
		protectDiagOutput(name, output, codeFile, "codefile input", false);
		protectDiagOutput(name, output, fnaList, "input FASTA");
		protectDiagOutput(name, output, pgmList, "input PGM");
		protectDiagOutput(name, output, inGffList, "reference GFF");
	}

	private static void protectDiagOutput(final String name, final File output, final String path,
			final String label, final boolean outputName){
		if(path==null || (outputName && !Tools.isOutputFileName(path))){return;}
		try{
			final File file=new File(path);
			if(outputDestinationMatches(output, file)){
				throw new IllegalArgumentException(name+" aliases "+label+": "
					+output+" -> "+path);
			}
		}catch(IOException e){throw new IllegalArgumentException("Cannot check "+name+" path identity", e);}
	}

	private static void protectDiagOutput(final String name, final File output,
			final ArrayList<String> inputs, final String label){
		if(inputs==null){return;}
		for(String input : inputs){
			protectDiagOutput(name, output, input, label, false);
		}
	}

	public static boolean outputDestinationMatches(final File a, final File b)throws IOException{
		if(a==null || b==null){return false;}
		if(a.getCanonicalFile().equals(b.getCanonicalFile())){return true;}
		return a.exists() && b.exists() && Files.isSameFile(a.toPath(), b.toPath());
	}

	/** Reference GFFs are training inputs only for multipass calls. Preflight before writers
	 * prevents bad pairs from hanging after a main-thread failure or overwriting training truth. */
	private void validateReferenceInputs(){
		if(inGffList.isEmpty()){return;}
		if(inGffList.size()!=fnaList.size()){
			throw new IllegalArgumentException("Number of FASTA and reference GFF files do not match: "
				+fnaList.size()+", "+inGffList.size());
		}
		// process indexes each supplied reference even when a single pass does not train from it.
		if(passes<2){return;}
		if(!Tools.testInputFiles(true, true, inGffList.toArray(new String[0]))){
			throw new IllegalArgumentException("Cannot read reference training GFF files");
		}
		final String[] outputs=outputFiles();
		for(String gff : inGffList){
			final File reference=new File(gff);
			for(String path : outputs){
				if(!Tools.isOutputFileName(path)){continue;}
				final File output=new File(path);
				try{
					if(reference.exists() && output.exists() && Files.isSameFile(reference.toPath(), output.toPath())){
						throw new IllegalArgumentException("Output aliases reference training GFF: "+path+" -> "+gff);
					}
				}catch(IOException e){
					throw new IllegalArgumentException("Cannot check reference/output identity: "
						+gff+", "+path, e);
				}
			}
			if(geneticCode!=null && geneticCode.id()>0){TranslationTableCensus.requireDeclaredCode(gff, geneticCode.id());}
		}
	}

	/** Ordinary and replay front ends share the active comparison boundary; zero is inert. */
	public static void validateInformationBonusPolicy(boolean information,float scale,
			boolean classifierOverrides,float oppositePenalty){
		if(information && scale>0 && (classifierOverrides || oppositePenalty!=0)){
			throw new IllegalArgumentException("Information scoring cannot combine with admission/top/lower "
				+"overrides or opposite-strand penalty");
		}
	}
	/** Formula comparisons change the bonus only, preserving frozen classifier decisions. */
	public static void validateFormulaBonusPolicy(boolean formula,boolean classifierOverrides,float oppositePenalty){
		if(formula && (classifierOverrides || oppositePenalty!=0)){
			throw new IllegalArgumentException("Formula scoring cannot combine with classifier overrides "
				+"or opposite-strand penalty");
		}
	}
	private boolean usesMatchInformation(){
		return tailCascadeInformationMode && tailCascadeBonus>0
			|| tailCascadeFormula!=null && tailCascadeFormula.requiresInformation();
	}

	/** Recheck the observed policy file without claiming a newly measured content identity. */
	private void verifyTailLengthPolicy(){
		if(tailCascadeLengthInputs==null){return;}
		try{tailCascadeLengthInputs.verify();}
		catch(java.io.IOException e){throw new IllegalStateException("Could not verify frozen length-policy input",e);}
	}
	/** Caller-side explicit controls are runtime overrides on top of the bound package policy. */
	private void recordTailCascadeOverrides(final prot.FamilyEval.TestingMode testing){
		if(tailCascadeOptions.top()>0){
			testing.runtimeOverride("tailtop", tailCascadeParentTop, Integer.toString(tailCascadeOptions.top()));
		}
		if(tailCascadeOptions.minHits()>=0){
			testing.runtimeOverride("tailminhits", tailCascadeParentMinHits, Integer.toString(tailCascadeOptions.minHits()));
		}
		if(tailCascadeOptions.identityLowerReduction()!=0){
			testing.runtimeOverride("tailidentitylowerreduction", 0, tailCascadeOptions.identityLowerReduction());
		}
	}
	/** Load before opening any output. A fixed core must not depend on optional installed packs. */
	private void loadProteinSupport(){
		if(r4KeepNativeStart && r4StartMode!=R4StartChooser.Mode.CHOOSE_START_ONLY){
			throw new IllegalArgumentException("r4keepnative requires r4startmode=choose_start_only");
		}
		if(headStartScaleSet && headScoreMode!=GeneCaller.HeadScoreMode.START_POWER){
			throw new IllegalArgumentException("headstartscale requires headscoremode=start_power");
		}
		if((tailCascadeBonusSet || tailCascadeProtectSet || tailCascadeBonusModeSet
				|| tailCascadeOppositePenaltySet || tailCascadeInformationFile!=null
					|| tailCascadeFormula!=null || tailCascadeLengthPolicyFile!=null
					|| headCascadeReferenceFile!=null || headCascadeBonusSet || headCascadeCombinedScaleSet || headStartScaleSet ||
					headScoreMode!=GeneCaller.HeadScoreMode.BINARY ||
					headSuppressionMode!=GeneCaller.HeadSuppressionMode.OFF ||
					r4StartMode!=R4StartChooser.Mode.OFF || r4StartModel!=null ||
					r4StartNormalizer!=null || r4BStartResourcesFile!=null || r4ActualGenomeGcSet)
				&& !annotationMode.equals("tailcascade")){
			throw new IllegalArgumentException("tailbonus, tailbonusmode, tailprotect, taillengthpolicy, "
					+"headreference, headbonus, headcombinedscale, headsuppression, r4startmode, r4bresources "
					+"and tailcascadeoppositepenalty require annotation=tailcascade");
		}
		if(!Float.isFinite(tailCascadeOppositePenalty) || tailCascadeOppositePenalty<0){
			throw new IllegalArgumentException("tailcascadeoppositepenalty must be finite and nonnegative");
		}
		if(r4ActualGenomeGcSet && (!Double.isFinite(r4ActualGenomeGc) ||
				r4ActualGenomeGc<0 || r4ActualGenomeGc>1)){
			throw new IllegalArgumentException("r4genomegc must be a fraction in [0, 1]");
		}
		if(tailCascadeTestMode && !annotationMode.equals("tailcascade")){
			throw new IllegalArgumentException("tailtestmode requires annotation=tailcascade");
		}
		final prot.HbmTailGate.Policy tailPolicy=prot.HbmTailGate.forName(hbmTailRule, hbmTailCap);
		final boolean modelWeighted=ProteinSupport.modelWeighted(hbmBoostMode);
		final ProteinSupport.Protection protection=ProteinSupport.Protection.forName(hbmProtection);
		final prot.ProteinTailAssigner.SearchPolicy search=ProteinSupport.searchPolicy(hbmSearch,
			hbmMinSeeds, hbmMinSeedDensity, hbmLookahead);
		if(!Float.isFinite(hbmBoost) || hbmBoost<0){
			throw new IllegalArgumentException("hbmboost must be finite and nonnegative");
		}
		if(!hbmStopBoostSet){hbmStopBoost=hbmBoost;}
		if(!Float.isFinite(hbmStopBoost) || hbmStopBoost<0 || !Float.isFinite(hbmBoost+hbmStopBoost)){
			throw new IllegalArgumentException("hbmstopboost and the sum of protein bonuses must be finite and nonnegative");
		}
		if(annotationMode.equals("off") || annotationMode.equals("f")){
			if(hbmDiagLog!=null){throw new IllegalArgumentException("hbmdiag requires annotation=core or annotation=full");}
			return;
		}
		if(annotationMode.equals("tailcascade")){
			if((passes!=1 && passes!=2) || mode!=TRANSLATE || hbmDiagLog!=null){
				throw new IllegalArgumentException("annotation=tailcascade requires passes=1 or passes=2, ordinary translation and no hbmdiag");
			}
			if(passes==2){validateProteinTrainingInputs();}
			if(tailCascadeFormula==null && (!tailCascadeBonusSet || !Float.isFinite(tailCascadeBonus) || tailCascadeBonus<0)){
				throw new IllegalArgumentException("annotation=tailcascade requires an explicit finite nonnegative tailbonus");
			}
			if(stopTailMethod!=null || stopTailCutoffSet || stopTailBoost!=0 || stopTailStopBoost!=0){
				throw new IllegalArgumentException("Use tailbonus with the versioned classifier; "
					+"legacy tailmethod/cutoff/boost controls belong to annotation=tail");
			}
			GeneCaller.cascadeCode(geneticCode);// Validate without changing the native start mask.
			final String manifest=stopTailReferenceFile==null ? "?bbgap" : stopTailReferenceFile;
			if(tailCascadeOptions.directPackages() && stopTailReferenceFile==null){
				throw new IllegalArgumentException("Direct package modes require an explicit tailreference component");
			}
			if(headCascadeReferenceFile!=null && (!headCascadeBonusSet || !Float.isFinite(headCascadeBonus) ||
					headCascadeBonus<0 || !Float.isFinite(headCascadeCombinedScale) || headCascadeCombinedScale<0)){
				throw new IllegalArgumentException("headreference requires finite nonnegative headbonus and headcombinedscale");
			}
			if(headCascadeReferenceFile==null && (headCascadeBonusSet || headCascadeCombinedScaleSet ||
					headStartPowerSet || headCascadeFloorSet || headSuppressionMode!=GeneCaller.HeadSuppressionMode.OFF)){
				throw new IllegalArgumentException("headbonus, headcombinedscale, headstart*, headfloor and headsuppression require headreference");
			}
			if(r4StartMode!=R4StartChooser.Mode.OFF && headCascadeReferenceFile==null){
				throw new IllegalArgumentException("r4startmode requires headreference");
			}
			if(r4BStartResourcesFile!=null && r4StartMode==R4StartChooser.Mode.OFF){
				throw new IllegalArgumentException("r4bresources requires r4startmode");
			}
			if(r4StartMode!=R4StartChooser.Mode.OFF && r4StartMode!=R4StartChooser.Mode.RANK_ONLY &&
					r4StartArm.requiresBResources() && r4BStartResourcesFile==null){
				throw new IllegalArgumentException("r4startarm="+r4StartArm.label+" requires r4bresources");
			}
			if(r4StartMode==R4StartChooser.Mode.CHOOSE_START_ONLY &&
					(r4StartModel==null || r4StartArm!=R4StartChooser.Arm.PLAIN_TIERS && r4StartNormalizer==null)){
				throw new IllegalArgumentException("r4startmode=choose_start_only requires r4startmodel "
					+"and r4startnormalizer; r4genomegc is only an explicit override");
			}
			if(r4StartMode!=R4StartChooser.Mode.OFF &&
					r4StartMode!=R4StartChooser.Mode.CHOOSE_START_ONLY &&
					r4StartMode!=R4StartChooser.Mode.RANK_ONLY){
				throw new IllegalArgumentException("Only r4startmode=choose_start_only or rank_only "+
					"is executable until R4 replacement scoring is bound");
			}
			if(headScoreMode!=GeneCaller.HeadScoreMode.BINARY && (headCascadeReferenceFile==null || headCascadeCombinedScale!=1)){
				throw new IllegalArgumentException("HEADS formulas require explicit headreference, headbonus and combined scale one");
			}
			if((headScoreMode==GeneCaller.HeadScoreMode.START_PRODUCT && headCascadeBonus!=0 || headScoreMode==GeneCaller.HeadScoreMode.START_POWER) &&
					(orfNetPath!=null || orfNetLowPath!=null || orfNetMidPath!=null || orfNetHighPath!=null || orfNetPaths!=null || stopNetPaths!=null || metaNetPath!=null || metaNetPaths!=null)){
				throw new IllegalArgumentException("HEADS start formulas require native heuristic scoring without neural networks");
			}
			if(stopTailReferenceFile==null){requireDefaultStopTailPackage();}
			try{
				final StopTailCascadeResources resources=tailCascadeOptions.readResources(manifest);
				tailCascadeManifest=resources.manifest.toString();
				tailCascadePin=resources.sha80;
				final java.nio.file.Path shortManifest=resources.shortObservationManifest();
				shortObservationManifest=shortManifest==null ? null : shortManifest.toString();
				shortObservationSha80=resources.shortObservationSha80();
				tailCascadeStructural=tailCascadeOptions.structural || "unmeasured".equals(resources.sha80);
				tailCascadeParentTop=resources.topSummary();
				tailCascadeParentMinHits=resources.hitFloorSummary();
				final String[] cascadeOutputs=outputFiles();
				resources.protectOutputs(new String[]{outGff,outAmino,out16S,out18S,outIts,outStats,geneHistFile,
					fiveSAttemptLog,headStartDiagLog,r4StartChoiceDiagLog,
					ncrnaDiagLog,ncrnaVoteDiagLog,cmDiagLog,cmPlacementLog});
				if(tailCascadeInformationFile!=null && !tailCascadeInformationMode && !usesMatchInformation()){
					throw new IllegalArgumentException("tailinformation requires tailbonusmode=information "
						+"or an information-using formula");
				}
				// Inert information mode accepts old packages without loading new data or tracing extra alignments.
				if(usesMatchInformation()){
					prot.FamilyMatchInformation.protectOutputs(tailCascadeInformationFile, cascadeOutputs);
				}
				final prot.FamilyMatchInformation information=usesMatchInformation()
					? prot.FamilyMatchInformation.read(tailCascadeInformationFile) : null;
				if(information!=null){
					outstream.println("Stop-tail information resource="+tailCascadeInformationFile
						+"\n"+information.recipe());
				}
				prot.FamilyLengthPolicy lengthPolicy=null;
				if(tailCascadeLengthPolicyFile!=null){
					final java.nio.file.Path file=java.nio.file.Paths.get(tailCascadeLengthPolicyFile);
					tailCascadeLengthInputs=new ddl.DDLFamilySearch.StructuralInputs();
					tailCascadeLengthInputs.track(file);
					prot.FamilyLengthPolicy.protectOutputs(file, cascadeOutputs);
					lengthPolicy=prot.FamilyLengthPolicy.read(file,resources.manifest.toString(),resources.sha80);
					verifyTailLengthPolicy();
					outstream.println("Stop-tail length policy="+file+"\n"+lengthPolicy.encode());
				}
				if(familySearchPolicy==FamilySearchPolicy.SHORT_CONSENSUS_K4){
					final int top=tailCascadeOptions.top>0 ? tailCascadeOptions.top : 50;
					tailCascadeReference=resources.loadShortConsensusRowScanSupport(Shared.threads(), top, top,
						information, tailCascadeOptions.queryCoverage, tailCascadeOptions.queryCoverageRoutes,
						tailCascadeOptions.minHits, 2, 0, 0, 4, "graded",
						ddl.DDLDimerDiagonal.DEFAULT_GRADUATED.toString(), false, 0);
					outstream.println("Family search: SHORT consensus row scan, k=4, diagonal weight=2, "
						+"filter hits/span=0/0, LONG/SHORT top="+top+"/"+top);
				}else{
					tailCascadeReference=resources.loadSupportWithOverrides(Shared.threads(),tailCascadeOptions.top,
						tailCascadeOptions.minHits,tailCascadeOptions.identityLowerReduction,information,lengthPolicy,
						tailCascadeOptions.queryCoverage,tailCascadeOptions.queryCoverageRoutes);
				}
				if(tailCascadeMarginMode){tailCascadeReference.requireAlignmentMargins();}
				if(tailCascadeFormula!=null){
					tailCascadeFormula=tailCascadeReference.bindFormulaEvidence(tailCascadeFormula,tailRawScoreI0Override);
					outstream.println(tailCascadeFormula.recipe());
				}
				outstream.println("Stop-tail classifier: reference="+resources.sha80+" bonus="+tailCascadeBonus
					+" bonus_mode="+(tailCascadeFormula!=null ? "formula" : tailCascadeInformationMode
					? "information" : tailCascadeMarginMode ? "margin" : "binary")
					+" protection="+tailCascadeProtect+" query_lengths="+resources.queryLengths()+" passes="+passes);
				if(tailCascadeOptions.shortOnly){
					outstream.println("Stop-tail direct SHORT package="+resources.manifest+
						" marginscale="+resources.marginScale+" margin_source=explicit_caller_argument long_view=absent");
				}
				if(!resources.identityPolicyRecipe().isEmpty()){outstream.print(resources.identityPolicyRecipe());}
				if(tailCascadeOptions.explicit){
					outstream.println("Stop-tail overrides: verification="+(tailCascadeStructural ? "structural" : "sha80")
						+" minhits="+(tailCascadeOptions.minHits<0 ? "manifest" : Integer.toString(tailCascadeOptions.minHits))
						+" top="+(tailCascadeOptions.top==0 ? "manifest" : Integer.toString(tailCascadeOptions.top))
						+" identity_lower_reduction_pp="+tailCascadeOptions.identityLowerReduction+
						" query_coverage="+tailCascadeOptions.queryCoverage+
						" query_coverage_routes="+tailCascadeOptions.queryCoverageRoutes+
						" scope=all_loaded_sets");
				}
				if(headCascadeReferenceFile!=null){
					final StopTailCascadeResources headResources=StopTailCascadeResources
						.readHeadPackage(headCascadeReferenceFile, tailCascadeOptions.structural, "unmeasured");
					headResources.protectOutputs(new String[]{outGff,outAmino,out16S,out18S,outIts,outStats,geneHistFile,
						fiveSAttemptLog,headStartDiagLog,r4StartChoiceDiagLog,
						ncrnaDiagLog,ncrnaVoteDiagLog,cmDiagLog,cmPlacementLog});
					headCascadeManifest=headResources.manifest.toString();
					headCascadePin=headResources.sha80;
					if(headResources.minQueryAa!=100 && r4StartMode!=R4StartChooser.Mode.OFF){
						throw new IllegalArgumentException("r4startmode requires an exact100 HEADS classifier");
					}
					if(headCascadeFloorSet && headCascadeFloor<headResources.minQueryAa){
						throw new IllegalArgumentException("headfloor must be at least the HEADS package length");
					}
					headCascadeFloor=headCascadeFloorSet ? headCascadeFloor : headResources.minQueryAa;
					headCascadeReference=new HeadStartCascadeSupport(headResources.load(Shared.threads()),
						headResources.minQueryAa);
					if(headStartFreeEndDiag && !headCascadeReference.freeEndDiagnosticsEnabled()){
						throw new IllegalArgumentException("headstartfreeenddiag requires a PODSUM HEADS classifier");
					}
					outstream.println("Head-start classifier: reference="+headCascadePin+
						" bonus="+headCascadeBonus+" combined_scale="+headCascadeCombinedScale+" score_mode="+headScoreMode.label+
							" start_offset="+headStartOffset+" margin_power="+headStartMarginPower+" score_power="+headStartScorePower+
							" start_scale="+headStartScale+
						" query_lengths="+headResources.queryLengths()+" head_floor="+headCascadeFloor+" passes="+passes);
					if(r4StartMode!=R4StartChooser.Mode.OFF){
						if(r4StartMode!=R4StartChooser.Mode.RANK_ONLY){
							R4StartChooser.protectOutputs(r4StartArm, r4StartModel, r4StartNormalizer, outputFiles());
						}
						if(r4BStartResourcesFile!=null){
							r4StartPriorLookup=familyModeOptions.deploymentPriors()
								? R4BStartResources.readDeploymentPackage(r4BStartResourcesFile,
									headCascadeReference.familyIds(), tailCascadeReference.exact100LongFamilyIds())
								: R4BStartResources.readPackage(r4BStartResourcesFile,
									headCascadeReference.familyIds(), tailCascadeReference.exact100LongFamilyIds());
							r4StartResources=r4StartPriorLookup.resources();
							outstream.println("R4 B start resources: source="+r4BStartResourcesFile);
						}
						r4StartChooser=new R4StartChooser(r4StartMode, r4StartArm,
							r4StartModel, r4StartNormalizer, r4StartResources, null);
						outstream.println("R4 start chooser: mode="+r4StartMode.label+
							" arm="+r4StartArm.label+" model="+r4StartModel+" keepnative="+r4KeepNativeStart);
					}
					if(tailExpectedHeadFile!=null){
						TailExpectedHeadMap.protectOutputs(tailExpectedHeadFile, cascadeOutputs);
						tailExpectedHeadMap=TailExpectedHeadMap.read(tailExpectedHeadFile,
							tailCascadeReference, headCascadeReference);
						outstream.println("Tail-expected HEADS map: rows="+tailExpectedHeadMap.rows()+
							" mapped="+tailExpectedHeadMap.mapped()+" source="+tailExpectedHeadFile);
					}
				}
			}catch(Exception e){throw new IllegalArgumentException("Could not load family cascade classifier: "+manifest, e);}
			return;
		}
		if(annotationMode.equals("tail")){
			if(hbmDiagLog!=null){throw new IllegalArgumentException("hbmdiag is not available with annotation=tail");}
			if(passes!=1){throw new IllegalArgumentException("annotation=tail requires passes=1");}
			if(mode!=TRANSLATE){throw new IllegalArgumentException("annotation=tail requires ordinary translation mode");}
			if(stopTailMethod==null || !stopTailCutoffSet || !Double.isFinite(stopTailCutoff)){
				throw new IllegalArgumentException("annotation=tail requires explicit tailmethod and finite tailcutoff");
			}
			if(stopTailReferenceFile==null){throw new IllegalArgumentException("annotation=tail requires tailreference");}
			if(!Float.isFinite(stopTailBoost+stopTailStopBoost) || stopTailBoost<0 || stopTailStopBoost<0){
				throw new IllegalArgumentException("Stop-tail bonuses must be finite and nonnegative");
			}
			try{
				stopTailReference=StopTailSupport.load(stopTailReferenceFile, StopTailSupport.methodForName(stopTailMethod),
					stopTailCutoff, stopTailBoost, stopTailStopBoost,
					new String[]{outGff,outAmino,out16S,out18S,outIts,outStats,geneHistFile,
					fiveSAttemptLog,headStartDiagLog,ncrnaDiagLog,ncrnaVoteDiagLog,cmDiagLog,cmPlacementLog});
			}catch(IOException e){
				throw new IllegalArgumentException("Could not load stop-tail reference: "
					+stopTailReferenceFile, e);
			}
			outstream.println("Protein support: mode=tail method="+stopTailMethod+" cutoff="+stopTailCutoff
				+" reference="+stopTailReferenceFile+" orf_bonus="+stopTailBoost+" stop_bonus="+stopTailStopBoost
				+" tail_cap=200 passes=1 protection=off");
			return;
		}
		if(!annotationMode.equals("core") && !annotationMode.equals("full")){
			throw new IllegalArgumentException("annotation must be off, core, full, tail, or tailcascade");
		}
		validateProteinTrainingOptions();
		if(passes==2){validateProteinTrainingInputs();}
		if(hbmReference==null){throw new IllegalArgumentException("hbmreference requires a BBGAP resource directory");}
		try{
			proteinReference=ProteinSupport.load(annotationMode, hbmReference, hbmBoost, hbmStopBoost,
				new String[]{outGff,outAmino,out16S,out18S,outIts,outStats,geneHistFile,fiveSAttemptLog,headStartDiagLog,ncrnaDiagLog,ncrnaVoteDiagLog,ncrnaBoundaryTraceLog,ncrnaSelectionTraceLog,cmDiagLog,cmPlacementLog,hbmDiagLog}, tailPolicy, modelWeighted, protection, search);
		}catch(IOException e){throw new IllegalArgumentException("Could not load annotation reference: "+hbmReference, e);}
		outstream.println("Protein support: mode="+annotationMode+" families="+proteinReference.familyCount()
			+" reference="+proteinReference.referencePin()+" orf_bonus="+hbmBoost+" stop_bonus="+hbmStopBoost
			+" tail_cap="+tailPolicy.maxLength+" passes="+passes);
		outstream.println("Protein tail search: mode="+search.mode+" min_seeds="+search.minSeeds
			+" min_seed_density="+search.minSeedDensity+" lookahead="+search.lookahead);
		if(modelWeighted){
			outstream.println("Protein bonus: rule=model_length_v1 mean_model_length="+proteinReference.meanModelLength()
			+" mean_scope=loaded_families_unweighted tail_rule="+hbmTailRule);}
		if(protection!=ProteinSupport.Protection.AUTO){
			outstream.println("Protein soft-pruning protection: "+protection.name);
		}
	}

	/** Reject controls the fixed row-scan loader cannot honor rather than silently dropping them. */
	private void validateFamilySearchPolicy(){
		if(familySearchPolicy==FamilySearchPolicy.STORED){return;}
		if(!"tailcascade".equals(annotationMode) || tailCascadeLengthPolicyFile!=null
			|| tailCascadeOptions.identityLowerReduction!=0
			|| tailCascadeOptions.minHits!=-1 && tailCascadeOptions.minHits!=6){
			throw new IllegalArgumentException("SHORT consensus K4 search requires annotation=tailcascade, "
				+"stored/six-hit admission and no separate length or identity-lower override");
		}
	}

	/** Search selection is separate from score formulas, passes and package locations. */
	public enum FamilySearchPolicy{
		/** Preserve the package's configured search and ordinary explicit overrides. */
		STORED,
		/** Accepted SHORT row scan: K4, weight2, no diagonal filtering; LONG keeps stored ranking. */
		SHORT_CONSENSUS_K4
	}

	/** Family refinement trains on a complete unmodified assembly and its own selected calls. */
	private void validateFamilyTrainingOptions(){
		if(!familyTwoPass()){return;}
		if(perContig || maxReads>=0 || merge || ecco || stream.FASTQ.FORCE_INTERLEAVED){
			throw new IllegalArgumentException("Family passes=2 requires complete unpaired FASTA genomes "
				+"without percontig, read limits, merge, ecco or interleaving");
		}
		if(inGffList!=null){for(String gff:inGffList){
			if(gff!=null && !"null".equalsIgnoreCase(gff)){
				throw new IllegalArgumentException("Family passes=2 trains on its own selected calls and does not accept ingff");
			}
		}}
	}

	/** Check parsed options before default reference readers inherit incompatible input flags. */
	private void validateProteinTrainingOptions(){
		prot.HbmTailGate.forName(hbmTailRule, hbmTailCap);// Reject invalid caps before default reference loads.
		if("auto".equals(hbmTrainingSet)){
			hbmTrainingSet=(passes==2 && (annotationMode.equals("core") || annotationMode.equals("full")))
				? "selected" : "supported";
		}
		//TODO: Explicit trnalib/trnamodel branches load inside the argument loop, before
		//this check. Their ordering remains unchanged; this gate protects default loads.
		if(!"supported".equals(hbmTrainingSet) && !"selected".equals(hbmTrainingSet)){
			throw new IllegalArgumentException("hbmtrainingset must be auto, supported or selected: "+hbmTrainingSet);
		}
		if("selected".equals(hbmTrainingSet) && (passes!=2
			|| (!annotationMode.equals("core") && !annotationMode.equals("full")))){
			throw new IllegalArgumentException("Experimental hbmtrainingset=selected requires "
				+"annotation=core or full and passes=2");
		}
		if(!annotationMode.equals("core") && !annotationMode.equals("full")){return;}
		if((passes!=1 && passes!=2) || mode!=TRANSLATE){
			throw new IllegalArgumentException("Experimental annotation-assisted calling requires "
				+"passes=1 or passes=2 and ordinary translation mode");
		}
		if(passes!=2){return;}
		if(inGffList!=null){for(String gff : inGffList){
			if(gff!=null && !"null".equalsIgnoreCase(gff)){
				throw new IllegalArgumentException("Annotated passes=2 trains from its own selected genes "
					+"and does not accept ingff");
			}
		}}
		if(merge || ecco || stream.FASTQ.FORCE_INTERLEAVED){
			throw new IllegalArgumentException("Annotated passes=2 requires unpaired FASTA without merge, ecco or interleaving");
		}
	}

	/** Path checks follow extension resolution, before protein loading or any output writer. */
	private void validateProteinTrainingInputs(){
		for(String fna : fnaList){
			if(!Files.isRegularFile(new File(fna).toPath())){
				throw new IllegalArgumentException("Annotated passes=2 requires a replayable regular FASTA file: "+fna);
			}
			final FileFormat ff=FileFormat.testInput(fna, FileFormat.FA, null, true, true);
			if(ff.stdio() || !ff.fasta()){
				throw new IllegalArgumentException("Annotated passes=2 requires a replayable regular FASTA file: "+fna);
			}
		}
	}

	/** Adjust file-related static fields as needed for this program */
	private static void checkStatics(){
		//Adjust the number of threads for input file reading
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
			ByteFile.FORCE_MODE_BF2=true;
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Shared serial startup used by ordinary calling and saved replay. */
	private GeneModel initializeSharedResources(){
		return initializeSharedResources(false);
	}

	private GeneModel initializeSharedResources(final boolean embedded){
		if(timeline!=null && !useFileWorkers()){timeline.singleInput(fnaList.size());}
		if(!embedded){
			NcrnaCpuProfile.checkOutput();
			ncrnaCpuTotals=NcrnaCpuProfile.create(GeneCaller.ncrnaFamilies.size());
		}

		//Default/fallback model (respects the user pgm=/model= list).  With taxonomy=t, per-phylum PGMs are
		//now selected PER FILE inside the processing loop (classify -> cached per-phylum PGM), so ONE JVM
		//handles a whole multi-genome batch with correct per-genome taxonomy: the tRNA library, nets, and
		//taxonomy client load ONCE, and each phylum's PGM loads once (cached) -- no per-genome JVM restart.
		final GeneModel defaultPgm=PGMTools.loadAndMerge(pgmList);
		final java.util.HashMap<String,GeneModel> phylumCache=new java.util.HashMap<>();
		selectionDefaultPgm=defaultPgm;selectionPhylumCache=phylumCache;selectionThreads=Shared.threads();
		fileModelSelections.clear();selectionPhylumPaths.clear();freshReplayVerification=false;

		if(orfNetPath!=null){GeneCaller.loadOrfNet(orfNetPath);}
		if(orfNetLowPath!=null || orfNetMidPath!=null || orfNetHighPath!=null){
			GeneCaller.loadOrfNetsGC(orfNetLowPath, orfNetMidPath, orfNetHighPath);
		}
		if(gcMeans!=null){GeneCaller.gcMeans=gcMeans;}
		if(orfNetPaths!=null){
			GeneCaller.loadOrfNetsGCN(orfNetPaths, gcMeans);
		}
		if(stopNetPaths!=null){
			GeneCaller.loadStopNetsGCN(stopNetPaths);
		}
		if(metaNetPaths!=null){
			GeneCaller.loadMetaNetsGCN(metaNetPaths);
		}else if(metaNetPath!=null){
			GeneCaller.loadMetaNetSingle(metaNetPath);
		}

		if(call16S || call18S || call23S || calltRNA || call5S){
			//Seeded families own their resources; disabled migrated families must not
			//open their packages through the unrelated legacy tRNA startup path.
			final boolean old5sKmers=load5Skmers, old5sSequence=load5SSequence, old23sSequence=load23SSequence;
			final boolean old16sSequence=load16SSequence;
			try{
				load5Skmers&=call5S;load5SSequence&=call5S;load23SSequence&=call23S;load16SSequence&=call16S;
				loadLongKmers();
				loadConsensusSequenceFromFile(false, false);
			}finally{
				load5Skmers=old5sKmers;load5SSequence=old5sSequence;
				load23SSequence=old23sSequence;load16SSequence=old16sSequence;
			}
		}
		final CallGenesFileCost.Span seedLoad=fileCost==null ? null : fileCost.beginStartup("SHARED_SEED_INDEX");
		boolean seedLoaded=false;
		try{GeneCaller.initializeConservedRnaSeedIndex();seedLoaded=true;}
		finally{if(seedLoad!=null){fileCost.endStartup(seedLoad, seedLoaded);}}
		if(fileCost!=null){fileCost.prepare(fnaList, GeneCaller.ncrnaFamilies);}
		if(timeline!=null){timeline.event("RESOURCES_LOADED");}
		return defaultPgm;
	}

	/** Create read streams and process all data */
	void process(Timer t){
		// Reject an unsupported trace before any output writer starts.
		if(ncrnaBoundaryTraceLog!=null){
			if(iterationFactory!=null && !(ncrnaBoundaryInvocationsOnly && iterationFactory.supportsBoundaryInvocations())){
				throw new IllegalArgumentException("Boundary tracing requires a single native call with invocation-only observation");
			}
			NcrnaBoundaryTrace.validateTarget(ncrnaBoundaryTraceFamily, GeneCaller.ncrnaFamilies, ncrnaBoundaryInvocationsOnly);
		}
		validateTailFamilyCatalogModeAppend(ffoutGff);
		final GeneModel defaultPgm=initializeSharedResources();
		final TailFamilyOutputCatalog familyCatalog=tailFamilyOutputCatalog();
		final boolean emitGffPreamble=emitGffPreamble(ffoutGff);
		validateTailFamilyCatalogAppend(ffoutGff, familyCatalog, emitGffPreamble);
		final boolean perFileTax=(useTaxonomy && !perContig);
		final java.util.HashMap<String,GeneModel> phylumCache=selectionPhylumCache;
		final QuantumAligner quantumCounter=new QuantumAligner();
		final ScrabbleAligner scrabbleCounter=new ScrabbleAligner();
		final long quantumCells0=quantumCounter.loops(), scrabbleCells0=scrabbleCounter.loops();
		final double[] r4GenomeGcByInput=premeasureR4ActualGenomeGc();
		
		//TODO: TOOL_WRITER_CALLGENES - inherited outputs below close only on normal completion;
		//later acquisition/body failure or a throwing close can strand earlier/remaining owners.
		//Annotate/report only in the model-tool pass; no blanket legacy I/O rewrite.
		ByteStreamWriter bsw=makeBSW(ffoutGff);
		if(bsw!=null){
			final String preamble=gffPreamble(ffoutGff, familyCatalog, emitGffPreamble);
			if(preamble!=null){bsw.forcePrint(preamble);}
		}
		ByteStreamWriter attemptBsw=null;
		RefinementAttemptSink attemptSink=null;
		if(fiveSAttemptLog!=null){
			attemptBsw=new ByteStreamWriter(fiveSAttemptLog, overwrite, append, false);
			attemptBsw.start();
			attemptBsw.println(AttemptLogSink.HEADER);
			attemptSink=new AttemptLogSink(attemptBsw);
		}

		ByteStreamWriter ncrnaDiagBsw=null;
		ByteStreamWriter proteinFateBsw=null;
		ByteStreamWriter headStartDiagBsw=null;
		ByteStreamWriter r4StartChoiceDiagBsw=null;
		if(hbmDiagLog!=null){
			proteinFateBsw=new ByteStreamWriter(hbmDiagLog, overwrite, append, false);
			proteinFateBsw.start();
			proteinFateBsw.println(ProteinSupportFate.HEADER);
			proteinFateSink=new ProteinSupportFate(proteinFateBsw);
		}
		if(headStartDiagLog!=null){
			headStartDiagBsw=new ByteStreamWriter(headStartDiagLog, overwrite, append, false);
			headStartDiagBsw.start();
			headStartDiagSink=new HeadStartDiagSink(headStartDiagBsw, headStartFreeEndDiag,
				headStartShortDiag, shortObservationManifest, shortObservationSha80);
			headStartDiagBsw.println(headStartDiagSink.version());
			if(headStartShortDiag){headStartDiagBsw.println(headStartDiagSink.provenance());}
			headStartDiagBsw.println(headStartDiagSink.header());
		}
		if(r4StartChoiceDiagLog!=null){
			r4StartChoiceDiagBsw=new ByteStreamWriter(r4StartChoiceDiagLog, overwrite, append, false);
			r4StartChoiceDiagBsw.start();
			r4StartChoiceDiagSink=new R4StartChoiceDiagSink(r4StartChoiceDiagBsw);
			r4StartChoiceDiagBsw.println(R4StartChoiceDiagSink.VERSION);
			r4StartChoiceDiagBsw.println(R4StartChoiceDiagSink.HEADER);
		}
		NcrnaStageDiagSink ncrnaDiagSink=null;
		if(ncrnaDiagLog!=null){
			ncrnaDiagBsw=new ByteStreamWriter(ncrnaDiagLog,overwrite,append,false);
			ncrnaDiagBsw.start();
			ncrnaDiagBsw.println(NcrnaStageDiagLogSink.HEADER);
			ncrnaDiagSink=new NcrnaStageDiagLogSink(ncrnaDiagBsw);
		}
		ByteStreamWriter ncrnaVoteDiagBsw=null;
		ByteStreamWriter boundaryTraceBsw=null;
		ByteStreamWriter selectionTraceBsw=null;
		if(ncrnaBoundaryTraceLog!=null){
			boundaryTraceBsw=new ByteStreamWriter(ncrnaBoundaryTraceLog, overwrite, false, false);
			boundaryTraceBsw.start();
			boundaryTraceBsw.print(NcrnaBoundaryTrace.header(ncrnaBoundaryTraceFamily, GeneCaller.ncrnaFamilies, ncrnaBoundaryInvocationsOnly));
			boundaryTraceWriter=new NcrnaBoundaryTrace.Writer(boundaryTraceBsw, ncrnaBoundaryTraceFamily, ncrnaBoundaryInvocationsOnly);
			if(ncrnaSelectionTraceLog!=null){
				selectionTraceBsw=new ByteStreamWriter(ncrnaSelectionTraceLog, overwrite, false, false);
				selectionTraceBsw.start();
				final boolean exemptRnas=NcrnaExemptRnaSelection.enabled(GeneCaller.ncrnaFamilies);
				selectionTraceBsw.print(exemptRnas ? NcrnaSelectionTrace.EXEMPT_HEADER : NcrnaSelectionTrace.HEADER);
				boundaryTraceWriter.setSelectionOutput(selectionTraceBsw, exemptRnas);
			}
		}
		NcrnaVoteDiagSink ncrnaVoteDiagSink=null;
		if(ncrnaVoteDiagLog!=null){
			ncrnaVoteDiagBsw=new ByteStreamWriter(ncrnaVoteDiagLog, overwrite, append, false);
			ncrnaVoteDiagBsw.start();
			ncrnaVoteDiagBsw.println(NcrnaVoteDiagLogSink.HEADER);
			ncrnaVoteDiagSink=new NcrnaVoteDiagLogSink(ncrnaVoteDiagBsw);
		}
		if(cmDiagLog!=null){
			cmDiagBsw=new ByteStreamWriter(cmDiagLog, overwrite, append, false);
			cmDiagBsw.start();cmDiagBsw.println(CmRnaVerifier.HEADER);
		}
		if(cmPlacementLog!=null){
			cmPlacementBsw=new ByteStreamWriter(cmPlacementLog, overwrite, append, false);
			cmPlacementBsw.start();cmPlacementBsw.println(CmRnaVerifier.PLACEMENT_HEADER);
		}
		ConcurrentReadOutputStream rosAmino=makeCros(ffoutAmino);
		ConcurrentReadOutputStream ros16S=makeCros(ffout16S);
		ConcurrentReadOutputStream ros18S=makeCros(ffout18S);
		ConcurrentReadOutputStream rosIts=makeCros(ffoutIts);
		
		//Turn off read validation in the input threads to increase speed
		final boolean vic=Read.VALIDATE_IN_CONSTRUCTOR;
		Throwable processFailure=null;
		try{
			Read.VALIDATE_IN_CONSTRUCTOR=Shared.threads()<4;
			
			//Reset counters
			readsIn=genesOut=0;
			basesIn=bytesOut=0;
			
			if(useFileWorkers()){
				processFiles(defaultPgm, perFileTax, phylumCache, bsw, rosAmino, ros16S, ros18S, rosIts,
						attemptSink, ncrnaDiagSink, ncrnaVoteDiagSink, r4GenomeGcByInput);
			}else{
				long outputListOffset=0;
				for(int fnum=0; fnum<fnaList.size(); fnum++){
					final String fna=fnaList.get(fnum);
					String gffIn=(inGffList!=null && !inGffList.isEmpty()) ? inGffList.set(fnum, null) : null;
					//Per-file taxonomy: classify THIS genome, use its cached per-phylum PGM (else the default).
					final FileTaxonomy selectedTax=perFileTax ? classifyFile(fna, Shared.threads(), true) : null;
					final FileModelSelection selection=selectPreparedFileModel(fna,selectedTax,defaultPgm,perFileTax,phylumCache);
					final GeneModel pgm0=selection.model;
					if(perFileTax){
						lastDetectedDomain=selectedTax.domain;lastDetectedPhylum=selectedTax.phylum;
						lastClassificationSource=selectedTax.source;
					}
					if(gffInputOrdinal && bsw!=null){
						final ByteBuilder header=gffInputHeader(fnum);
						if(perFileTax){
							//GFF header provenance: what QuickClade detected for this file and how, so an
							//in-process caller reading the GFF alone (not the Java API) still gets it.
							header.append(selection.gffHeader().getBytes());
						}
						if(familyTwoPass()){
							// All serial output channels share this dense ID space, including header slots.
							for(ConcurrentReadOutputStream output:new ConcurrentReadOutputStream[]{rosAmino, ros16S, ros18S, rosIts}){
								if(output!=null){output.add(new ArrayList<Read>(0), outputListOffset);}
							}
						}
						bsw.add(header, outputListOffset++);
					}else if(perFileTax && bsw!=null){
						//GFF header provenance: what QuickClade detected for this file and how, so an
						//in-process caller reading the GFF alone (not the Java API) still gets it.
						bsw.forcePrint(selection.gffHeader());
					}
					//Create a read input stream
					final GeneModel pgm=(familyTwoPass() ? pgm0 : proteinReference!=null && passes==2 ? makeProteinGuidedModel(pgm0, fna)
						: makeMultipassModel(pgm0, fna, gffIn, passes, geneticCode, lengthE1Policy));
					if(timeline!=null){timeline.event("TAXONOMY_PGM_DONE");}
				
					final double actualGenomeGc=r4GenomeGcByInput[fnum];
					final R4BStartResources.InputPriors r4Priors=bindR4StartPriors(fna);
					final ConcurrentReadInputStream cris=makeCris(fna);
				
					//Process the reads in separate threads
					final long lists=spawnThreads(cris, bsw, rosAmino, ros16S, ros18S, rosIts, pgm,
						attemptSink, ncrnaDiagSink, ncrnaVoteDiagSink, actualGenomeGc, r4Priors,
						outputListOffset, fnum);
					assert(lists>=0 && outputListOffset<=Long.MAX_VALUE-lists)
						:"The shared ordered GFF writer needs unique monotonically increasing batch IDs across input files";
					outputListOffset+=lists;
				
					//Close the input stream
					errorState|=ReadWrite.closeStream(cris);
				}
			}
			
			if(timeline!=null){timeline.finishContigs();}
			if(fileCost!=null){fileCost.finish(ncrnaAlignments);}
			if(verbose){outstream.println("Finished; closing streams.");}
			
			//Write anything that was accumulated by ReadStats
			errorState|=ReadStats.writeAll();
		}catch(Throwable thrown){
			processFailure=thrown;
			throw asRuntimeException(thrown);
		}finally{
			try{
				Throwable cleanupFailure=null;
				try{
					errorState|=ReadWrite.closeStreams(null, rosAmino, ros16S, ros18S, rosIts);
				}catch(Throwable thrown){
					cleanupFailure=addSuppressed(cleanupFailure, thrown);
				}
				cleanupFailure=poisonAndWait(cleanupFailure, bsw, attemptBsw, ncrnaDiagBsw, proteinFateBsw,
					headStartDiagBsw, r4StartChoiceDiagBsw, ncrnaVoteDiagBsw,
					boundaryTraceBsw, selectionTraceBsw, cmDiagBsw, cmPlacementBsw);
				if(cleanupFailure!=null){
					if(processFailure==null){throw asRuntimeException(cleanupFailure);}
					addSuppressed(processFailure, cleanupFailure);
				}
			}finally{Read.VALIDATE_IN_CONSTRUCTOR=vic;}
		}
		ncrnaAlignedCells=(quantumCounter.loops()-quantumCells0)+(scrabbleCounter.loops()-scrabbleCells0);
		
		//Report timing and results
		t.stop();
		outstream.println(Tools.timeReadsBasesProcessed(t, readsIn, basesIn, 8));
		outstream.println(Tools.linesBytesOut(readsIn, basesIn, genesOut, bytesOut, 8, false));
		if(r4StartChooser!=null){
			final R4StartChooser.Profile.Snapshot metrics=r4StartChooser.snapshot();
			outstream.println("R4 chooser metrics: groups="+metrics.groups+" candidates="+metrics.candidates+
				" fallback_groups="+metrics.fallbackGroups+" free_end_alignments="+metrics.freeEndAlignments+
				" feature_worker_seconds="+(metrics.featurePackingNanos*1e-9)+
				" free_end_worker_seconds="+(metrics.freeEndNanos*1e-9)+
				" inference_worker_seconds="+(metrics.nnForwardNanos*1e-9));
		}

		if(tailCascadeReference!=null){
			outstream.println("Stop-tail evidence: searched_stops="+tailCascadeStats.searched
				+" accepted_stops="+tailCascadeStats.accepted
				+" accepted_without_native_parent="+tailCascadeStats.noParent
				+" accepted_without_admitted_start="+tailCascadeStats.noStarts
				+" supported_candidates_native_pruned="+tailCascadeStats.nativePruned
				+" supported_candidates_pruned_after_bonus="+tailCascadeStats.afterBonusPruned
				+" candidates_retained_by_guarantee="+tailCascadeStats.guaranteeRetained
				+" retained_supported_stops="+tailCascadeStats.retainedStops
				+" selected_supported_stops="+tailCascadeStats.selected
				+" supported_stops_lost_in_dp="+(tailCascadeStats.retainedStops-tailCascadeStats.selected-tailCascadeStats.evictedStops)
				+(tailCascadeStats.evictedStops==0 ? "" : " supported_stops_evicted_after_dp="+tailCascadeStats.evictedStops));
			outstream.println("Stop-tail short intervals: under100="+tailCascadeStats.under100
				+" from100to199="+tailCascadeStats.from100To199);
			outstream.println("Head-start suppression: tail_median_under100_stops="+
				tailCascadeStats.headSuppressedTailMedianStops+
				" tail_median_under100_candidates="+tailCascadeStats.headSuppressedTailMedianCandidates+
				" native_best_under100_stops="+tailCascadeStats.headSuppressedNativeBestStops+
				" native_best_under100_candidates="+tailCascadeStats.headSuppressedNativeBestCandidates);
			for(int i=0; i<GeneCaller.TailCascadeStats.stageCount(); i++){
				outstream.println("Stop-tail stage: "+GeneCaller.TailCascadeStats.stageName(i)
					+" accepted_stops="+tailCascadeStats.acceptedStages[i]
					+" selected_stops="+tailCascadeStats.selectedStages[i]);
			}
		}
		if(proteinReference!=null || stopTailReference!=null){
			outstream.println("Protein stop support: searched_stops="+proteinQueries
			+" matched_stops="+proteinMatches
			+" unsupported_stops="+proteinUnsupported
			+" matched_without_native_starts="+proteinWithoutStarts
			+" scored_with_bonus="+proteinBoosted+" rescued_starts="+proteinRescued+" selected_with_bonus="+proteinSelected
			+" selected_rescued_starts="+proteinRescuedSelected);
		}
		if(proteinReference!=null){outstream.println("Protein tail search work: shortlisted="+proteinShortlisted
			+" length_rejected="+proteinLengthRejected+" seed_rejected="+proteinSeedRejected
			+" visited="+proteinVisited+" dp_alignments="+proteinScored+" recorded_paths="+proteinRecorded
			+" accepted_candidates="+proteinAccepted+" unvisited="+proteinUnvisited+" early_stopped_queries="+proteinEarlyStopped
			+" composition_skipped_queries="+proteinCompositionSkipped);}
		if(proteinReference!=null){
			reportProteinDpCounts(proteinMatchedDpCounts, proteinUnmatchedDpCounts,
				proteinQueries, proteinMatches, proteinScored, "final");
		}
		if(stopTailReference!=null){outstream.println("Protein tail detector work: candidates="+proteinShortlisted
			+" no_kmers="+proteinLengthRejected+" no_candidates="+proteinSeedRejected
			+" consensus_scored="+tailConsensusScored+" consensus_traces="+tailConsensusTraces
			+" consensus_geometry_fail="+tailConsensusGeometryFail
			+" consensus_geometry_accepted="+tailConsensusGeometryAccepted
			+" hbm_scored="+tailHbmScored+" hbm_traces="+tailHbmTraces
			+" hbm_geometry_fail="+tailHbmGeometryFail
			+" hbm_geometry_accepted="+tailHbmGeometryAccepted);}
		outstream.println();
		
		if(json_out){
			printStatsJson(outStats);
		}else{
			printStats(outStats);
		}
		
		if(geneHistFile!=null){
			printHist(geneHistFile);
		}
		
		//Throw an exception of there was an error in a thread
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
		if(ncrnaCpuTotals!=null){ncrnaCpuTotals.write(NcrnaCpuProfile.OUTPUT, GeneCaller.ncrnaFamilies);}
		
		if(compareToGff!=null){
			if(compareToGff.equals("auto")){
				compareToGff=fnaList.get(0).replace(".fna", ".gff");
				compareToGff=compareToGff.replace(".fa", ".gff");
				compareToGff=compareToGff.replace(".fasta", ".gff");
			}
			CompareGff.main(new String[] {outGff, compareToGff});
		}
	}

	private static Throwable poisonAndWait(Throwable failure, final ByteStreamWriter... writers){
		boolean error=false;
		for(ByteStreamWriter writer : writers){
			if(writer!=null){
				try{
					error|=writer.poisonAndWait();
				}catch(Throwable t){
					failure=addSuppressed(failure, t);
				}
			}
		}
		if(error){failure=addSuppressed(failure,
			new RuntimeException("CallGenes output stream closed in an error state."));}
		return failure;
	}

	private static Throwable addSuppressed(final Throwable failure, final Throwable t){
		if(failure==null || failure==t){return t;}
		failure.addSuppressed(t);
		return failure;
	}

	private static RuntimeException asRuntimeException(final Throwable t){
		if(t instanceof RuntimeException){return (RuntimeException)t;}
		if(t instanceof Error){throw (Error)t;}
		return new RuntimeException(t);
	}

	/*--------------------------------------------------------------*/
	/*----------------    Taxonomy Classification     ----------------*/
	/*--------------------------------------------------------------*/

	/** Selects (and caches) the per-phylum PGM for one classified genome; falls back to defaultPgm when the
	 * phylum is unknown or has no shipped {@code pgm_<phylum>.pgm}.  Prints only on a cache miss (once per phylum). */
	private GeneModel pgmForPhylumCached(String phylum, GeneModel defaultPgm, java.util.HashMap<String,GeneModel> cache){
		if(phylum==null){return defaultPgm;}
		final GeneModel cached=cache.get(phylum);
		if(cached!=null){return cached;}
		final String path=Data.findPath("?pgm_"+phylum+".pgm", false);
		final GeneModel gm;
		if(path!=null && new File(path).exists()){
			final ArrayList<String> list=new ArrayList<>();
			list.add(path);
			gm=PGMTools.loadAndMerge(list);
			selectionPhylumPaths.put(phylum,path);
			outstream.println("Taxonomy: using "+phylum+" PGM");
		}else{
			gm=defaultPgm;
			outstream.println("Taxonomy: "+phylum+" (no PGM available, using default)");
		}
		cache.put(phylum, gm);
		return gm;
	}

	/** Immutable description of the base model selected by ordinary per-file startup.
	 * The model is shared read-only, just as ordinary callers share the phylum cache.
	 * Multipass/protein-guided refinement remains outside this selection API. */
	public static final class FileModelSelection{
		private FileModelSelection(GeneModel model_,FileTaxonomy tax,boolean taxonomy_,
				boolean cacheHit_,String fallback_,String[] paths_){
			model=model_;taxonomy=taxonomy_;cacheHit=cacheHit_;fallback=fallback_;paths=paths_.clone();
			domain=tax==null ? null : tax.domain;phylum=tax==null ? null : tax.phylum;
			classificationSource=tax==null ? null : tax.source;
		}
		public final GeneModel model;
		public final boolean taxonomy,cacheHit;
		public final String domain,phylum,classificationSource,fallback;
		private final String[] paths;
		public String[] modelPaths(){return paths.clone();}
		/** Same header bytes as ordinary serial and multi-file publication. */
		public String gffHeader(){
			return taxonomy ? "##Domain "+(domain==null ? "unknown" : domain)+"\n##Phylum "+
				(phylum==null ? "unknown" : phylum)+"\n##ClassificationSource "+
				(classificationSource==null ? "none" : classificationSource)+"\n" : "";
		}
	}

	/** Actual configured fallback paths after ordinary argument/default resolution. */
	public String[] configuredModelPaths(){return pgmList.toArray(new String[pgmList.size()]);}

	private FileModelSelection selectPreparedFileModel(String fna,FileTaxonomy tax,GeneModel defaultPgm,
			boolean perFileTax,java.util.HashMap<String,GeneModel> cache){
		if(perFileTax && tax==null){throw new IllegalArgumentException("Per-file taxonomy result is required");}
		final boolean cacheHit=perFileTax && tax.phylum!=null && cache.containsKey(tax.phylum);
		final GeneModel model=perFileTax ? pgmForPhylumCached(tax.phylum,defaultPgm,cache) : defaultPgm;
		final String path=perFileTax && tax.phylum!=null ? selectionPhylumPaths.get(tax.phylum) : null;
		final String fallback=!perFileTax ? "fixed" : tax.phylum==null
			? "classification_unavailable" : path==null ? "phylum_model_missing" : "none";
		final FileModelSelection selection=new FileModelSelection(model,tax,perFileTax,cacheHit,fallback,
			path==null ? configuredModelPaths() : new String[]{path});
		fileModelSelections.put(fna,selection);
		return selection;
	}

	/** Continue a completed ordinary one-pass startup with the same model cache.
	 * Reuses the first control's actual selection; never reclassifies that file.
	 * Call serially between genomes, before creating their GeneCallers. */
	public FileModelSelection selectModelForReplay(String fna){
		requireReplaySelectionReady();
		final FileModelSelection prior=fileModelSelections.get(fna);
		final FileModelSelection selection;
		if(prior!=null){selection=prior;}
		else{
			final FileTaxonomy tax=useTaxonomy ? classifyFile(fna,selectionThreads,true) : null;
			selection=selectPreparedFileModel(fna,tax,selectionDefaultPgm,useTaxonomy,selectionPhylumCache);
		}
		validateReplayModelGeometry(selectionDefaultPgm,selection.model);
		return selection;
	}

	/** Batch fresh replay selection: classify distinct private FASTAs in parallel, then publish PGMs in
	 * original input order so duplicates and prior selections reuse one cached model binding. */
	public FileModelSelection[] selectModelsForReplay(String[] fastas, int preparationThreads){
		requireReplaySelectionReady();
		if(fastas==null || preparationThreads<1){
			throw new IllegalArgumentException("Replay batch selection requires FASTAs and a positive worker count");
		}
		final FileModelSelection[] selections=new FileModelSelection[fastas.length];
		final int[] uniqueIndex=new int[fastas.length];
		Arrays.fill(uniqueIndex, -1);
		final HashMap<String,Integer> freshIndex=new HashMap<String,Integer>();
		final ArrayList<String> freshFastas=new ArrayList<String>();
		for(int i=0; i<fastas.length; i++){
			final String fna=fastas[i];
			if(fna==null){throw new IllegalArgumentException("Replay FASTA path cannot be null");}
			final FileModelSelection prior=fileModelSelections.get(fna);
			if(prior!=null){selections[i]=prior;}
			else{
				Integer index=freshIndex.get(fna);
				if(index==null){
					index=freshFastas.size();
					freshIndex.put(fna, index);
					freshFastas.add(fna);
				}
				uniqueIndex[i]=index;
			}
		}
		final FileTaxonomy[] taxa=(!useTaxonomy || freshFastas.isEmpty()) ? null :
			classifyFiles(freshFastas.toArray(new String[freshFastas.size()]),
				Tools.min(preparationThreads, freshFastas.size()));
		for(int i=0; i<fastas.length; i++){
			FileModelSelection selection=selections[i];
			if(selection==null){
				selection=fileModelSelections.get(fastas[i]);
				if(selection==null){
					selection=selectPreparedFileModel(fastas[i], useTaxonomy ? taxa[uniqueIndex[i]] : null,
						selectionDefaultPgm, useTaxonomy, selectionPhylumCache);
				}
				selections[i]=selection;
			}
			validateReplayModelGeometry(selectionDefaultPgm,selection.model);
		}
		return selections;
	}

	/** Replay batch selection is a post-startup API that reuses the already loaded fallback model,
	 * phylum cache and classifier resources before any per-genome replay worker starts. */
	private void requireReplaySelectionReady(){
		if(selectionDefaultPgm==null || selectionPhylumCache==null || passes!=1 || perContig || proteinReference!=null){
			throw new IllegalStateException("Replay selection requires initialized one-pass per-file "
				+"startup without protein training");
		}
	}

	/** Verification must not silently reuse an entry hydrated by a cached pass. */
	public FileModelSelection selectModelForReplayFresh(String fna){
		if((!freshReplayVerification && !fileModelSelections.isEmpty()) || fileModelSelections.containsKey(fna)){
			throw new IllegalStateException("Fresh replay verification requires an unselected FASTA: "+fna);
		}
		freshReplayVerification=true;
		return selectModelForReplay(fna);
	}

	/** Restore externally bound taxonomy without a server request. The caller of
	 * this API owns roster/model-manifest identity checks before invoking it.
	 * Ordinary model resolution and fallback rules still apply; a newly available
	 * or differently resolved model must fail rather than silently change a cache.
	 * Invoke serially before any caller workers, inside withReplayResources. */
	public FileModelSelection selectModelForReplayCached(String fna,String domain,String phylum,
		String source,String expectedFallback,String expectedModelPath){
		if(selectionDefaultPgm==null || selectionPhylumCache==null || passes!=1 || perContig
			|| proteinReference!=null || !useTaxonomy || freshReplayVerification || fna==null || expectedModelPath==null){
			throw new IllegalStateException("Cached replay requires initialized one-pass per-file taxonomy resources");
		}
		if(fileModelSelections.containsKey(fna)){
			throw new IllegalArgumentException("Cached replay must bind each FASTA exactly once: "+fna);
		}
		// Fresh selection prepares these process-wide sketch/entropy parameters
		// before classifying. Preserve that initialization without reading a genome
		// or requesting taxonomy, so cached mode does not inherit different globals.
		prepareTaxonomy();
		final FileTaxonomy tax=new FileTaxonomy(domain,phylum,source);
		final FileModelSelection selected=selectPreparedFileModel(fna,tax,selectionDefaultPgm,true,selectionPhylumCache);
		final String[] paths=selected.modelPaths();
		if(!selected.fallback.equals(expectedFallback) || paths.length!=1 || !paths[0].equals(expectedModelPath)){
			throw new IllegalArgumentException("Saved model/fallback differs from ordinary resolution for "+fna);
		}
		validateReplayModelGeometry(selectionDefaultPgm,selected.model);
		return selected;
	}

	/** Serial replay may revisit a cached model after another PGM publishes globals.
	 * Reject incompatible indexing before constructing the next genome's caller,
	 * including memoized first-file selections; this method changes no globals. */
	public static void validateReplayModelGeometry(GeneModel fallback,GeneModel selected){
		if(fallback==null || selected==null || !fallback.hasSameGeometry(selected) || !selected.matchesCurrentGeometry()){
			throw new IllegalArgumentException("Replay PGM geometry must match its fallback "
				+"and current caller globals before calling");
		}
	}

	/** Classifies one genome's domain+phylum via QuickClade (local database if local=t and
	 * available, else the network server), storing the full result (domain, phylum, and which
	 * path served it) in lastDetectedDomain/lastDetectedPhylum/lastClassificationSource for an
	 * in-process caller, and returning just the phylum for this method's original callers
	 * (per-phylum PGM selection). Service failures return null for default-model fallback;
	 * malformed machine response schemas fail their assertions rather than guess taxonomy. */
	private String classifyPhylum(String fna){
		final FileTaxonomy tax=classifyFile(fna, Shared.threads(), true);
		lastDetectedDomain=tax.domain;lastDetectedPhylum=tax.phylum;lastClassificationSource=tax.source;
		return tax.phylum;
	}
	/** Set process-wide sketch parameters before any parallel file preparation starts. */
	private static void prepareTaxonomy(){
			Clade.MAKE_DDLS=true;
			Clade.DDL_K=25;
			Clade.DDL_BUCKETS=32768;
			cardinality.DynamicDemiLog.setExponent(5);
			if(AdjustEntropy.kLoaded!=4 || AdjustEntropy.wLoaded!=150){
				AdjustEntropy.load(4, 150);
			}
	}
	/** Per-file result has no shared lastDetected fields; ordinary fallback behavior is retained. */
	private FileTaxonomy classifyFile(String fna, int threads){
		return classifyFile(fna, threads, false);
	}
	private FileTaxonomy classifyFile(String fna, int threads, boolean prepare){
		String domain=null, phylum=null, source=null;
		try{
			if(prepare){prepareTaxonomy();}
			Clade clade=CladeBuilder.fromFile(fna, threads);

			String lineage=null;
			if(useLocalClade){
				lineage=CladeSearcher.classifyLocal(clade);
				if(lineage!=null){source="local";}
				else{outstream.println("Warning: local=t requested but no local QuickClade "
					+"reference is available; falling back to the server.");}
			}
			if(lineage==null){
				//taxAddress's "refseq" default is a sentinel meaning "use SendClade's own default
				//address", not a literal server value -- pass null through in that case, exactly
				//as this call always did before local= existed.
				final String address=(taxAddress==null || taxAddress.equals("refseq")) ? null : taxAddress;
				final ArrayList<Clade> clades=new ArrayList<>();
				clades.add(clade);
				final String response=SendClade.sendClades(clades, address, true, 1, false, false, 1, false, 1);
				source="server"+(address!=null ? ":"+address : "");
				lineage=lineageFromMachineResponse(response);
			}

			if(lineage!=null){
				domain=findDomainInLineage(lineage);
				phylum=findPhylumInLineage(lineage);
			}
		}catch(Exception e){
			outstream.println("Warning: taxonomy classification failed: "+e.getMessage());
		}
		return new FileTaxonomy(domain, phylum, source);
	}
	private static final class FileTaxonomy{
		FileTaxonomy(String domain_, String phylum_, String source_){domain=domain_;phylum=phylum_;source=source_;}
		final String domain, phylum, source;
	}

	/** SendClade machine format requested above: one hit, printQTID=false, 28 columns.
	 * Reference/query names may contain __; only column25 carries lineage.
	 * Contract and captured responses: docs/bbgap/results/callgenes_lineage_field_20261113. */
	private static String lineageFromMachineResponse(String response){
		if(response==null){return null;}
		for(String line : response.split("\n")){
			if(line.startsWith("#")){continue;}
			final String[] fields=line.split("\t", -1);
			if(fields.length==1){continue;} // Unstructured service error, not a hit row.
			assert(fields.length==28) : "QuickClade machine response schema changed: expected 28 fields "
				+"with lineage at column 25; refusing to infer lineage from a reference name";
			final String field=fields[24];
			if(field.isEmpty() || field.equals("none") || field.equals("unknown")){return null;}
			assert(field.matches("(?:d|sk|k|p|c|o|f|g|s|ss|st)__[^;\\t]+(?:;(?:d|sk|k|p|c|o|f|g|s|ss|st)__[^;\\t]+)*"))
				: "Malformed QuickClade lineage column: expected rank-prefixed taxon names, "
				+"not a reference label or confidence values: "+field;
			return field;
		}
		return null;
	}

	private static String findPhylumInLineage(String lineage){
		for(String part : lineage.split(";")){
			String trimmed=part.trim();
			if(trimmed.startsWith("p:")){return trimmed.substring(2);}
			else if(trimmed.startsWith("p__")){return trimmed.substring(3);}
		}
		return null;
	}

	/** Domain (superkingdom) counterpart to findPhylumInLineage -- current NCBI lineages carry
	 * a "d:"/"d__" rank (superkingdom was renamed domain; see clade/CladeIndex.java's own
	 * LCA_PREFIXES table, which documents the same convention for its lineage-LCA matching). */
	private static String findDomainInLineage(String lineage){
		for(String part : lineage.split(";")){
			String trimmed=part.trim();
			if(trimmed.startsWith("d:")){return trimmed.substring(2);}
			else if(trimmed.startsWith("d__")){return trimmed.substring(3);}
		}
		return null;
	}

	/** @return Domain detected by the most recent classifyPhylum() call (in-process caller access) */
	public String lastDetectedDomain(){return lastDetectedDomain;}
	/** @return Phylum detected by the most recent classifyPhylum() call (in-process caller access) */
	public String lastDetectedPhylum(){return lastDetectedPhylum;}
	/** @return "local" or "server[:address]", or null if classification was never attempted */
	public String lastClassificationSource(){return lastClassificationSource;}


	/**
	 * Writes gene calling statistics to specified file in human-readable format.
	 * Includes gene counts by type, coding fraction estimates, and detailed
	 * statistics for each gene category when extended stats are enabled.
	 * @param fname Output filename, or null to skip statistics output
	 */
	private void printStats(String fname){
		if(fname==null){return;}
		//TODO: Inherited output lacks protected cleanup and ignores poisonAndWait's error flag.
		ByteStreamWriter bsw=new ByteStreamWriter(fname, overwrite, append, false);
		bsw.start();
		
		if(callCDS){
			if(extendedStats || verbose) {
				bsw.println("Gene Starts Made:     \t "+Tools.padLeft(geneStartsMade, 12));
				bsw.println("Gene Stops Made:      \t "+Tools.padLeft(geneStopsMade, 12));
				bsw.println("Gene Starts Retained: \t "+Tools.padLeft(geneStartsRetained, 12));
				bsw.println("Gene Stops Retained:  \t "+Tools.padLeft(geneStopsRetained, 12));
			}
			if(basesIn>0){
				bsw.print("Approx Coding Fraction:\t ");
				bsw.print(Tools.padLeft(Tools.format("%.4f", Tools.min(1.0, stCdsPass.lengthSum/(double)basesIn)), 12)).nl();
			}
			bsw.println("CDS Out:              \t "+Tools.padLeft(geneStartsOut, 12));
		}
		if(call16S){bsw.println("16S Out:              \t "+Tools.padLeft(r16SOut, 12));}
		if(call18S){bsw.println("18S Out:              \t "+Tools.padLeft(r18SOut, 12));}
		if(call23S){bsw.println("23S Out:              \t "+Tools.padLeft(r23SOut, 12));}
		if(call5S){bsw.println("5S Out:               \t "+Tools.padLeft(r5SOut, 12));}
		if((extendedStats || verbose) && call16S){
			printRrnaFallbackStats(bsw, "16S", ProkObject.r16S, rrnaCandidatesGenerated,
				rrnaCandidatesEnteringRefinement, rrnaUniversalAttempts, rrnaFallbackAttempts,
				rrnaFallbackOnlyRescues, rrnaRejectedCandidates, rrnaAttemptCountHist);
		}
		if(call18S){
			printRrnaFallbackStats(bsw, "18S", ProkObject.r18S, rrnaCandidatesGenerated,
				rrnaCandidatesEnteringRefinement, rrnaUniversalAttempts, rrnaFallbackAttempts,
				rrnaFallbackOnlyRescues, rrnaRejectedCandidates, rrnaAttemptCountHist);
		}
		if((extendedStats || verbose) && call23S){
			printRrnaFallbackStats(bsw, "23S", ProkObject.r23S, rrnaCandidatesGenerated,
				rrnaCandidatesEnteringRefinement, rrnaUniversalAttempts, rrnaFallbackAttempts,
				rrnaFallbackOnlyRescues, rrnaRejectedCandidates, rrnaAttemptCountHist);
		}
		if((extendedStats || verbose) && call5S){
			printRrnaFallbackStats(bsw, "5S", ProkObject.r5S, rrnaCandidatesGenerated,
				rrnaCandidatesEnteringRefinement, rrnaUniversalAttempts, rrnaFallbackAttempts,
				rrnaFallbackOnlyRescues, rrnaRejectedCandidates, rrnaAttemptCountHist);
		}
		if((extendedStats || verbose) && call5S){
			bsw.println("5S rRNA Gates:       \t alignmentCalls="+rrnaRefineByAlignmentCalls[ProkObject.r5S]
			+" scoreFail="+rrnaGateScoreFail[ProkObject.r5S]+" goodFail="+rrnaGateGoodFail[ProkObject.r5S]
			+" bothFail="+rrnaGateBothFail[ProkObject.r5S]+" admitted="+rrnaGateAdmitted[ProkObject.r5S]
			+" g5Reject="+rrnaG5Reject[ProkObject.r5S]+" g6Reject="+rrnaG6Reject[ProkObject.r5S]);
		}
		if((extendedStats || verbose) && calltRNA){
			bsw.println("tRNA Alignments:  \t "+Tools.padLeft(trnaAlignments, 12));
			bsw.println("tRNA Windows:     \t "+Tools.padLeft(trnaWindows, 12));
			bsw.println("tRNA Window Bases:\t "+Tools.padLeft(trnaWindowBases, 12));
		}
			if(calltRNA){bsw.println("tRNA Out:             \t "+Tools.padLeft(tRNAOut, 12));}
		if(!GeneCaller.ncrnaFamilies.isEmpty()){
			for(int i=0; i<GeneCaller.ncrnaFamilies.size(); i++){
				NcrnaFamily family=GeneCaller.ncrnaFamilies.get(i);
				bsw.println("ncRNA Kmer Hits ("+family.name+"):\t "+Tools.padLeft(ncrnaKmerHits[i], 12));
				bsw.println("ncRNA Windows ("+family.name+"):\t "+Tools.padLeft(ncrnaWindows[i], 12));
				bsw.println("ncRNA Window Bases ("+family.name+"):\t "+Tools.padLeft(ncrnaWindowBases[i], 12));
				if(family.voteWindows){
					bsw.println("ncRNA Generated Voted Windows ("+family.name+"):\t "
						+Tools.padLeft(ncrnaGeneratedVotedWindows[i], 12));
					bsw.println("ncRNA Generated Fallback Windows ("+family.name+"):\t "
						+Tools.padLeft(ncrnaGeneratedFallbackWindows[i], 12));
				}
				bsw.println("ncRNA Alignments ("+family.name+"):\t "+Tools.padLeft(ncrnaAlignments[i], 12));
				bsw.println("ncRNA Out ("+family.name+"):\t "+Tools.padLeft(ncrnaCalls[i], 12));
			}
			bsw.println("ncRNA Shared Sweep Passes:\t "+Tools.padLeft(ncrnaSharedSweepPasses, 12));
			bsw.println("ncRNA Aligned Cells:  \t "+Tools.padLeft(ncrnaAlignedCells, 12));
			bsw.println("RNA Out:              \t "+Tools.padLeft(rnaOut, 12));
		}
		if((extendedStats || verbose) && hasMitoCoverageLibrary()){
			bsw.println("ncRNA Original16S Alignments:\t "+Tools.padLeft(mitoTierCounts[0],12));
			bsw.println("ncRNA Mito Alignments:\t "+Tools.padLeft(mitoTierCounts[1],12));
			bsw.println("ncRNA Mito Prealignment Length Skips:\t "+Tools.padLeft(mitoTierCounts[2],12));
		}
		
		if(extendedStats || verbose) {
			if(callCDS){
				bsw.println();
				bsw.println("All ORF Stats:");
				bsw.print(stCds.toString());

				//			bsw.println();
				//			bsw.println("Retained ORF Stats:");
				//			bsw.print(stCds2.toString());

				bsw.println();
				bsw.println("Called ORF Stats:");
				stCdsPass.genomeSize=basesIn;
				bsw.print(stCdsPass.toString());
			}

			if(call16S && r16SOut>0){
				bsw.println();
				bsw.println("Called 16S Stats:");
				bsw.print(st16s.toString());
			}
			if(call23S && r23SOut>0){
				bsw.println();
				bsw.println("Called 23S Stats:");
				bsw.print(st23s.toString());
			}
			if(call5S && r5SOut>0){
				bsw.println();
				bsw.println("Called 5S Stats:");
				bsw.print(st5s.toString());
			}
			if(call18S && r18SOut>0){
				bsw.println();
				bsw.println("Called 18S Stats:");
				bsw.print(st18s.toString());
			}
			if(calltRNA && tRNAOut>0){
				bsw.println();
				bsw.println("Called tRNA Stats:");
				bsw.print(sttRNA.toString());
			}
		}
		bsw.poisonAndWait();
	}

	/** Prints one rRNA type's merged fallback-attempt counters (Citan-authorized,
	 * 2026-09-02) -- entered/universal/fallback/rescues/rejected, plus the attempt-count
	 * histogram as a deterministic sparse string (Citan's review correction, round 2: the
	 * histogram was previously collected/merged but never emitted, leaving the 203-genome
	 * A/B wrapper unable to compute the contract's required exact mean/median/p95 after
	 * process exit -- it must be emitted, not just held in memory).
	 * <p>STATIC and parameterized (not reading instance fields directly) so it -- and its
	 * JSON counterpart below -- can be tested via reflection without constructing a real
	 * CallGenes instance (CallGenes(String[]) does full argument parsing and file-existence
	 * checks unsuitable for a focused unit test). Call sites pass the merged instance
	 * arrays directly. */
	private static void printRrnaFallbackStats(ByteStreamWriter bsw, String label, int type,
			long[] generated, long[] entered, long[] universal, long[] fallback, long[] rescues, long[] rejected, long[][] hist){
		bsw.println(label+" rRNA Fallback:       \t entered="+entered[type]
			+" generated="+generated[type]
			+" universal="+universal[type]+" fallback="+fallback[type]
			+" rescues="+rescues[type]+" rejected="+rejected[type]
			+" attemptHist="+formatAttemptHist(hist[type]));
	}

	/** JSON counterpart to printRrnaFallbackStats -- same fields, same histogram string. */
	private static void addRrnaFallbackStatsJson(JsonObject jo, String label, int type,
			long[] generated, long[] entered, long[] universal, long[] fallback, long[] rescues, long[] rejected, long[][] hist){
		jo.add(label+" Fallback Generated", generated[type]);
		jo.add(label+" Fallback Entered", entered[type]);
		jo.add(label+" Fallback Universal", universal[type]);
		jo.add(label+" Fallback Attempts", fallback[type]);
		jo.add(label+" Fallback Rescues", rescues[type]);
		jo.add(label+" Fallback Rejected", rejected[type]);
		jo.add(label+" Fallback AttemptHist", formatAttemptHist(hist[type]));
	}

	/** Deterministic sparse "attemptCount:count" comma-joined histogram string, ascending
	 * by attempt count, omitting zero-count buckets -- lets the A/B wrapper reconstruct
	 * exact mean/median/p95 attempts-per-candidate from the printed/JSON stats alone,
	 * without needing the live GeneCaller object. Empty string for a null/all-zero row
	 * (a type that was enabled but saw zero candidates). */
	public static String formatAttemptHist(long[] row){
		if(row==null){return "";}
		final StringBuilder sb=new StringBuilder();
		for(int i=0; i<row.length; i++){
			if(row[i]>0){
				if(sb.length()>0){sb.append(',');}
				sb.append(i).append(':').append(row[i]);
			}
		}
		return sb.toString();
	}

	/**
	 * Writes gene calling statistics to specified file in JSON format.
	 * Provides machine-readable output suitable for downstream analysis pipelines.
	 * @param fname Output filename, or null to skip JSON output
	 */
	private void printStatsJson(String fname){
		if(fname==null){return;}
		//TODO: Inherited output lacks protected cleanup and ignores poisonAndWait's error flag.
		
		JsonObject outer=new JsonObject();
		
		{
			JsonObject jo=new JsonObject();
			if(callCDS){
				jo.add("Gene Starts Made", geneStartsMade);
				jo.add("Gene Stops Made", geneStopsMade);
				jo.add("Gene Starts Retained", geneStartsRetained);
				jo.add("Gene Stops Retained", geneStopsRetained);
				jo.add("CDS Out", geneStartsOut);
			}
			if(call16S){jo.add("16S Out", r16SOut);}
			if(call18S){jo.add("18S Out", r18SOut);}
			if(call23S){jo.add("23S Out", r23SOut);}
			if(call5S){jo.add("5S Out", r5SOut);}
			if(call16S){
				addRrnaFallbackStatsJson(jo, "16S", ProkObject.r16S, rrnaCandidatesGenerated,
					rrnaCandidatesEnteringRefinement, rrnaUniversalAttempts, rrnaFallbackAttempts,
					rrnaFallbackOnlyRescues, rrnaRejectedCandidates, rrnaAttemptCountHist);
			}
			if(call18S){
				addRrnaFallbackStatsJson(jo, "18S", ProkObject.r18S, rrnaCandidatesGenerated,
					rrnaCandidatesEnteringRefinement, rrnaUniversalAttempts, rrnaFallbackAttempts,
					rrnaFallbackOnlyRescues, rrnaRejectedCandidates, rrnaAttemptCountHist);
			}
			if(call23S){
				addRrnaFallbackStatsJson(jo, "23S", ProkObject.r23S, rrnaCandidatesGenerated,
					rrnaCandidatesEnteringRefinement, rrnaUniversalAttempts, rrnaFallbackAttempts,
					rrnaFallbackOnlyRescues, rrnaRejectedCandidates, rrnaAttemptCountHist);
			}
			if(call5S){
				addRrnaFallbackStatsJson(jo, "5S", ProkObject.r5S, rrnaCandidatesGenerated,
					rrnaCandidatesEnteringRefinement, rrnaUniversalAttempts, rrnaFallbackAttempts,
					rrnaFallbackOnlyRescues, rrnaRejectedCandidates, rrnaAttemptCountHist);
			}
			if(call5S){
				jo.add("5S Fallback RefineByAlignmentCalls", rrnaRefineByAlignmentCalls[ProkObject.r5S]);
				jo.add("5S Fallback GateScoreFail", rrnaGateScoreFail[ProkObject.r5S]);
				jo.add("5S Fallback GateGoodFail", rrnaGateGoodFail[ProkObject.r5S]);
				jo.add("5S Fallback GateBothFail", rrnaGateBothFail[ProkObject.r5S]);
				jo.add("5S Fallback GateAdmitted", rrnaGateAdmitted[ProkObject.r5S]);
				jo.add("5S Fallback G5Reject", rrnaG5Reject[ProkObject.r5S]);
				jo.add("5S Fallback G6Reject", rrnaG6Reject[ProkObject.r5S]);
			}
			if(calltRNA){jo.add("tRNA Out", tRNAOut);}
			if(!GeneCaller.ncrnaFamilies.isEmpty()){
				for(int i=0; i<GeneCaller.ncrnaFamilies.size(); i++){
					NcrnaFamily family=GeneCaller.ncrnaFamilies.get(i);
					jo.add("ncRNA Kmer Hits ("+family.name+")", ncrnaKmerHits[i]);
					jo.add("ncRNA Windows ("+family.name+")", ncrnaWindows[i]);
					if(family.voteWindows){
						jo.add("ncRNA Generated Voted Windows ("+family.name+")", ncrnaGeneratedVotedWindows[i]);
						jo.add("ncRNA Generated Fallback Windows ("+family.name+")", ncrnaGeneratedFallbackWindows[i]);
					}
					jo.add("ncRNA Alignments ("+family.name+")", ncrnaAlignments[i]);
					jo.add("ncRNA Out ("+family.name+")", ncrnaCalls[i]);
				}
				jo.add("ncRNA Shared Sweep Passes", ncrnaSharedSweepPasses);
				jo.add("ncRNA Aligned Cells", ncrnaAlignedCells);
				jo.add("RNA Out", rnaOut);
			}
			if((extendedStats || verbose) && hasMitoCoverageLibrary()){
				jo.add("ncRNA Original16S Alignments",mitoTierCounts[0]);
				jo.add("ncRNA Mito Alignments",mitoTierCounts[1]);
				jo.add("ncRNA Mito Prealignment Length Skips",mitoTierCounts[2]);
			}
			outer.add("Overall", jo);
		}
		
		if(callCDS){
			outer.add("All ORF Stats", stCds.toJson());
			outer.add("Retained ORF Stats", stCds2.toJson());
			stCdsPass.genomeSize=basesIn;
			outer.add("Called ORF Stats", stCdsPass.toJson());
		}

		if(call16S){outer.add("Called 16S Stats", st16s.toJson());}
		if(call18S){outer.add("Called 18S Stats", st18s.toJson());}
		if(call23S){outer.add("Called 23S Stats", st23s.toJson());}
		if(call5S){outer.add("Called 5S Stats", st5s.toJson());}
		if(calltRNA){outer.add("Called tRNA Stats", sttRNA.toJson());}
		if(callerTestingMode.enabled()){
			outer.add("BBGAP Testing Mode", callerTestingMode.metadata());
		}
		

		ByteStreamWriter bsw=new ByteStreamWriter(fname, overwrite, append, false);
		bsw.start();
		bsw.println(outer.toText());
		bsw.poisonAndWait();
	}
	
	/** Reporting selection depends on the loaded roster, including zero-work inputs. */
	private static boolean hasMitoCoverageLibrary(){
		for(NcrnaFamily family:GeneCaller.ncrnaFamilies){
			if(MitoSsuModelPolicy.coverage(family.name,family.modelNames)){return true;}
		}
		return false;
	}

	/**
	 * Writes gene length histogram to specified file with summary statistics.
	 * Includes mean, median, and standard deviation of gene lengths.
	 * @param fname Output filename for histogram data
	 */
	private void printHist(String fname){
		if(fname==null || geneHist==null){return;}
		//TODO: Inherited output lacks protected cleanup and ignores poisonAndWait's error flag.
		ByteStreamWriter bsw=new ByteStreamWriter(fname, overwrite, append, false);
		bsw.start();
		long sum=simd.Vector.sum(geneHist);
		bsw.println("#Gene Length Histogram");
		bsw.print("#Genes:\t").println(sum);
		if(sum>0){
			double mean=Tools.averageHistogram(geneHist)*geneHistDiv;
			int median=Tools.medianHistogram(geneHist)*geneHistDiv;
			double std=Tools.standardDeviationHistogram(geneHist)*geneHistDiv;
			bsw.print("#Mean:\t").println(mean, 4);
			bsw.print("#Median:\t").println(median);
			bsw.print("#STDDev:\t").println(std, 4);
		}
		bsw.print("#Length\tCount\n");
		long cum=0;
		for(int i=0; i<geneHist.length && cum<sum; i++){
			int len=i*geneHistDiv;
			long count=geneHist[i];
			cum+=count;
			if(count>0 || printZeroCountHist){
				bsw.print(len).tab().println(count);
			}
		}
		bsw.poisonAndWait();
	}
	
	/**
	 * Creates concurrent read input stream for specified FASTA file.
	 * Optimizes buffering and threading for high-throughput sequence processing.
	 * @param fname Input FASTA filename
	 * @return Configured ConcurrentReadInputStream
	 */
	private ConcurrentReadInputStream makeCris(String fname){
		FileFormat ffin=FileFormat.testInput(fname, FileFormat.FA, null, true, true);
		ConcurrentReadInputStream cris=ConcurrentReadInputStream.getReadInputStream(maxReads, false, ffin, null);
		cris.start(); //Start the stream
		if(verbose){outstream.println("Started cris");}
		return cris;
	}

	private double[] premeasureR4ActualGenomeGc(){
		final double[] array=new double[fnaList.size()];
		// Family refinement measures the resident complete genome once inside its bounded worker.
		if(familyTwoPass()){return array;}
		if(r4StartChooser==null || !r4StartChooser.requiresActualGenomeGc()){return array;}
		if(r4ActualGenomeGcSet){Arrays.fill(array, r4ActualGenomeGc); return array;}
		for(int i=0; i<array.length; i++){array[i]=measureR4ActualGenomeGc(fnaList.get(i));}
		return array;
	}

	private R4BStartResources.InputPriors bindR4StartPriors(final String fna){
		if(r4StartPriorLookup==null){return null;}
		try{
			return r4StartPriorLookup.bind(new File(fna).toPath());
		}catch(IOException e){
			throw new RuntimeException("Failed to bind R4 B start priors to actual input: "+fna, e);
		}
	}

	private double measureR4ActualGenomeGc(final String fname){
		long gc=0, acgt=0;
		final FileFormat ff=FileFormat.testInput(fname, FileFormat.FA, null, true, true);
		if(ff.stdio() || !ff.fasta()){
			throw new IllegalArgumentException("R4 actual-genome GC requires a replayable FASTA file: "+fname);
		}
		final ByteFile bf=ByteFile.makeByteFile(ff);
		try{
			for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
				if(line.length<1 || line[0]=='>'){continue;}
				for(int i=0; i<line.length; i++){
					final int b=line[i]&0xDF;
					if(b=='A' || b=='C' || b=='G' || b=='T'){
						acgt++;
						if(b=='C' || b=='G'){gc++;}
				}
			}
			}
		}finally{
			if(bf.close()){throw new IllegalStateException("Input error measuring R4 GC: "+fname);}
		}
		if(acgt<1){throw new IllegalArgumentException("R4 actual-genome GC needs at least one A/C/G/T base: "+fname);}
		return gc/(double)acgt;
	}

	/** Ordinary refinement retains its existing lifecycle; family genomes train inside bounded file workers. */
	private boolean useFileWorkers(){
		return iterationFactory!=null || fnaList.size()>1 && Shared.threads()>1 && (passes!=2 || familyTwoPass());
	}

	/** Family refinement uses the selected policy on both passes, including SHORT-only resources. */
	private boolean familyTwoPass(){return passes==2 && "tailcascade".equals(annotationMode);}

	/** Installs an explicitly requested batch experiment before run(). Native
	 * initialization, per-input PGMs and file-worker failure handling remain intact.
	 * Input ownership is whole-file even at one thread or with one input. Training
	 * passes and protein diagnostics are excluded because their evolving state is
	 * not a controlled ncRNA shortlist experiment.
	 */
	public void setIteration(final CallGenesIteration factory){
		if(factory==null || iterationFactory!=null || passes!=1 || proteinReference!=null
			|| stopTailReference!=null || tailCascadeReference!=null
			|| cmEnabled || perContig || merge || ecco){
			throw new IllegalArgumentException("Iteration requires one native calling pass, "
				+"whole unmerged inputs, and no protein/CM experiment");
		}
		iterationFactory=factory;
		outstream.println("Policy iteration: native counters describe executed work across policies; "
			+"reused detection does not add work. Ordinary output contains the designated baseline only.");
	}

	/** Exact configured input paths, copied before a batch driver binds references. */
	public String[] inputFiles(){return fnaList.toArray(new String[fnaList.size()]);}
	/** ITS products are derived after the iteration callback, outside its feature list. */
	public boolean derivesIts(){return callIts;}
	/** Diagnostic binding includes the effective generic override as well as typed roots. */
	static String pathFamilyRoot(){return NCRNA_FAMILY_ROOT;}
	/** Scope of the two fixed-model path experiments; never classify or train for replay. */
	public void requireFixedPathMode(){
		if(mode!=TRANSLATE || passes!=1 || maxReads>=0 || useTaxonomy || perContig || merge || ecco || callIts
			|| proteinReference!=null || stopTailReference!=null || tailCascadeReference!=null
			|| lengthE1Policy.enabled
			|| cmEnabled || rnaAwareCdsStarts || NCRNA_REFRESH_CLAIMED_WINDOWS
			|| cobalaminDdlProfiles!=null || !"off".equals(annotationMode)){
			throw new IllegalArgumentException("Bound path replay requires fixed PGM/taxonomy off/one complete pass, "
				+"unmerged assemblies and no training, ITS, protein, length-e1, CM, start-selection, refresh or independent DDL experiment");
		}
	}
	/** Actual native fallback after initialization; no source sequence is opened here. */
	public GeneModel fixedPathModel(){
		requireFixedPathMode();
		if(selectionDefaultPgm==null){throw new IllegalStateException("Initialize native replay resources before binding the fixed PGM");}
		validateReplayModelGeometry(selectionDefaultPgm, selectionDefaultPgm);
		return selectionDefaultPgm;
	}
	public GeneCaller newFixedPathReplayCaller(){return makeGeneCaller(fixedPathModel(), geneticCode);}

	/** Small immutable metadata survives preparation; no complete genome is retained here. */
	private static final class FileJob{
		FileJob(String fna_, GeneModel pgm_, FileTaxonomy tax_, FileModelSelection selection_,
				double actualGenomeGc_, R4BStartResources.InputPriors r4StartPriors_){
			fna=fna_;pgm=pgm_;tax=tax_;selection=selection_;actualGenomeGc=actualGenomeGc_;
			r4StartPriors=r4StartPriors_;
		}
		final String fna;
		final GeneModel pgm;
		final FileTaxonomy tax;
		final FileModelSelection selection;
		final double actualGenomeGc;
		final R4BStartResources.InputPriors r4StartPriors;
	}

	/** ProkCC's preparation barrier: private file classifications, then serial PGM loads. */
	private FileJob[] prepareFiles(GeneModel defaultPgm, boolean perFileTax,
			java.util.HashMap<String,GeneModel> phylumCache, int threads,
			final double[] r4GenomeGcByInput){
		assert(threads>0 && !fnaList.isEmpty()) : "File preparation needs at least one input and one bounded worker";
		final FileTaxonomy[] taxa=perFileTax ?
			classifyFiles(fnaList.toArray(new String[fnaList.size()]), threads) : new FileTaxonomy[fnaList.size()];
		if(timeline!=null){timeline.event("FILE_TAXONOMY_DONE");}
		final FileJob[] jobs=new FileJob[fnaList.size()];
		for(int i=0; i<jobs.length; i++){
			final String fna=fnaList.get(i);
			final FileModelSelection selection=selectPreparedFileModel(fna,taxa[i],defaultPgm,perFileTax,phylumCache);
			final GeneModel base=selection.model;
			final String gff=(inGffList!=null && !inGffList.isEmpty()) ? inGffList.set(i, null) : null;
			final double actualGenomeGc=r4GenomeGcByInput[i];
			final R4BStartResources.InputPriors r4Priors=bindR4StartPriors(fna);
			final GeneModel pgm=familyTwoPass() ? base : makeMultipassModel(base, fna, gff, passes, geneticCode, lengthE1Policy);
			jobs[i]=new FileJob(fna, pgm, taxa[i], selection, actualGenomeGc, r4Priors);
		}
		// Model parsing publishes process-wide geometry; no such load may overlap final calling.
		for(FileJob job:jobs){
			if(!jobs[0].pgm.hasSameGeometry(job.pgm) || !job.pgm.matchesCurrentGeometry()){
				throw new IllegalArgumentException("Concurrent input files require compatible PGM geometry: "+job.fna);
			}
		}
		return jobs;
	}

	/** Classify private FASTAs with bounded outer workers and one inner taxonomy thread per
	 * request. All successfully started workers are joined before success or failure returns. */
	private FileTaxonomy[] classifyFiles(final String[] fastas, final int threads){
		assert(threads>0 && fastas!=null && fastas.length>0) :
			"File taxonomy needs at least one input and one bounded worker";
		final FileTaxonomy[] taxa=new FileTaxonomy[fastas.length];
		prepareTaxonomy();
		final java.util.concurrent.atomic.AtomicInteger next=new java.util.concurrent.atomic.AtomicInteger();
		final CallGenesFileOutput.Failure failure=new CallGenesFileOutput.Failure();
		final ArrayList<Thread> workers=new ArrayList<Thread>(threads);
		for(int i=0; i<threads; i++){
			workers.add(new Thread("callgenes-file-taxonomy-"+i){
				@Override public void run(){
					try{
						for(int index=next.getAndIncrement(); index<taxa.length; index=next.getAndIncrement()){
							failure.check();taxa[index]=classifyFile(fastas[index], 1);
						}
					}catch(Throwable e){failure.fail(e);}
				}
			});
		}
		startAndJoinClassifiers(workers, failure);
		failure.check();
		return taxa;
	}

	/** Start classifier workers and join only the threads that actually started.
	 * A startup failure signals already-running workers, then still waits them out.
	 * Join interruption is preserved for callers after all live workers have ended. */
	private static void startAndJoinClassifiers(final ArrayList<Thread> workers,
			final CallGenesFileOutput.Failure failure){
		if(workers==null || failure==null){
			throw new IllegalArgumentException("Classifier worker startup needs workers and shared failure state");
		}
		final ArrayList<Thread> started=new ArrayList<Thread>(workers.size());
		try{
			for(Thread worker:workers){
				worker.start();
				started.add(worker);
			}
		}catch(Throwable e){failure.fail(e);}
		boolean interrupted=false;
		final Thread self=Thread.currentThread();
		for(Thread worker:started){
			if(worker==self){continue;}
			while(worker.isAlive()){
				try{
					worker.join();
				}catch(InterruptedException e){
					interrupted=true;
					failure.fail(e);
				}
			}
		}
		if(interrupted){Thread.currentThread().interrupt();}
		failure.check();
		if(Thread.currentThread().isInterrupted()){
			throw new IllegalStateException("Interrupted while joining file taxonomy workers");
		}
	}

	/** Bounded input-order window adapts ProkCC's coarse file ownership to streaming output.
	 * A file leaves the window only after publication and join, so neither completed
	 * files nor caller scratch can accumulate behind a slow earlier input. */
	private void processFiles(GeneModel defaultPgm, boolean perFileTax,
			java.util.HashMap<String,GeneModel> phylumCache, ByteStreamWriter bsw,
			ConcurrentReadOutputStream rosAmino, ConcurrentReadOutputStream ros16S,
			ConcurrentReadOutputStream ros18S, ConcurrentReadOutputStream rosIts,
			RefinementAttemptSink attemptSink, NcrnaStageDiagSink diag, NcrnaVoteDiagSink voteDiag,
			final double[] r4GenomeGcByInput){
		final int threads=Math.min(Shared.threads(), fnaList.size());
		final int outputChunks=CallGenesFileOutput.queueCapacity(Runtime.getRuntime().maxMemory(), threads);
		final CallGenesFileOutput.Failure failure=new CallGenesFileOutput.Failure();
		try{
			final FileJob[] jobs=prepareFiles(defaultPgm, perFileTax, phylumCache, threads, r4GenomeGcByInput);
			final ProcessThread[] active=new ProcessThread[threads];
			final ConcurrentReadOutputStream[] sequence={null, rosAmino, ros16S, ros18S, rosIts};
			final long[] outputIDs=new long[5];
			final ArrayList<ProcessThread> completed=new ArrayList<ProcessThread>(1);
			if(timeline!=null){timeline.workers(threads);timeline.event("TAXONOMY_PGM_DONE");}
			outstream.println("File workers: "+threads);
			outstream.println("File output chunks per worker: "+outputChunks);
			for(int i=0; i<threads; i++){
				active[i]=startFile(jobs[i], i, bsw, sequence, attemptSink, diag, voteDiag, failure, outputChunks);
			}
			for(int i=0; i<jobs.length; i++){
				final int slot=i%threads;
				final ProcessThread worker=active[slot];
				final FileTaxonomy tax=jobs[i].tax;
				if(tax!=null){
					lastDetectedDomain=tax.domain;lastDetectedPhylum=tax.phylum;
					lastClassificationSource=tax.source;
				}
				if(bsw!=null && (gffInputOrdinal || tax!=null)){
					final ByteBuilder header=gffInputOrdinal ? gffInputHeader(i) : new ByteBuilder();
					if(tax!=null){
						if(gffInputOrdinal){header.append(jobs[i].selection.gffHeader().getBytes());}
						else{header.append(jobs[i].selection.gffHeader());}
					}
					bsw.add(header, outputIDs[0]++);
				}
				for(CallGenesFileOutput.Chunk chunk=worker.fileOutput.take(); chunk!=null; chunk=worker.fileOutput.take()){
					if(chunk.channel==0){if(bsw!=null){bsw.add(chunk.gff, outputIDs[0]++);}}
					else{sequence[chunk.channel].add(chunk.reads, outputIDs[chunk.channel]++);}
				}
				completed.clear();completed.add(worker);waitForThreads(completed);
				if(!worker.success){throw new IllegalStateException("File worker did not finish: "+jobs[i].fna);}
				active[slot]=null;
				if(i+threads<jobs.length){
					active[slot]=startFile(jobs[i+threads], i+threads, bsw, sequence, attemptSink,
						diag, voteDiag, failure, outputChunks);
				}
			}
		}catch(Throwable e){
			failure.fail(e);
			// Output/reader threads can still be blocked. Never leave a partial caller alive after failure.
			KillSwitch.kill("Multi-file CallGenes failed: "+e);
			throw new IllegalStateException(e);
		}
	}
	private ProcessThread startFile(FileJob job, int ordinal, ByteStreamWriter bsw,
			ConcurrentReadOutputStream[] sequence, RefinementAttemptSink attempt,
			NcrnaStageDiagSink diag, NcrnaVoteDiagSink vote, CallGenesFileOutput.Failure failure, int outputChunks){
		assert(job!=null && ordinal>=0) : "A bounded file slot must refer to one prepared input/model";
		final ProcessThread worker=new ProcessThread(makeCris(job.fna), bsw, sequence[1], sequence[2], sequence[3],
			sequence[4], job.pgm, ordinal, attempt, ordinal, diag, vote,
			job.actualGenomeGc, job.r4StartPriors, 0);
		worker.fileOutput=new CallGenesFileOutput(failure, outputChunks);
		worker.inputName=job.fna;
		if(boundaryTraceWriter!=null){
			boundaryTraceWriter.input(ordinal, job.fna);
			if(worker.caller!=null){worker.caller.setBoundaryTrace(boundaryTraceWriter.worker(ordinal, ordinal));}
		}
		if(fileCost!=null){worker.cost=fileCost.worker(ordinal);}
		worker.setName("callgenes-file-"+ordinal);
		worker.start();
		return worker;
	}
	
	/** Streaming first pass; all diagnostics and final-output counters belong to separate final workers.
	 * The same immutable support owner/pool survives both passes. Only CDS-inner statistics adapt. */
	private GeneModel makeProteinGuidedModel(final GeneModel base, final String fna){
		try{
			final Timer timer=new Timer();
			final QuantumAligner quantum=new QuantumAligner();
			final ScrabbleAligner scrabble=new ScrabbleAligner();
			final long cells0=quantum.loops()+scrabble.loops();
			final ProteinGuidedModel trainer=new ProteinGuidedModel(base);
			final ConcurrentReadInputStream cris=makeCris(fna);
			final ArrayList<ProteinTrainingThread> workers=new ArrayList<ProteinTrainingThread>(Shared.threads());
			for(int i=0; i<Shared.threads(); i++){workers.add(new ProteinTrainingThread(cris, base, fna));}
			ThreadWaiter.startAndWait(workers);
			// Joining publishes worker state but ThreadWaiter does not inspect worker failures.
			for(ProteinTrainingThread worker : workers){
				if(!worker.success){throw new IllegalStateException("Protein-guided worker failed for "+fna);}
			}
			if(ReadWrite.closeStream(cris)){throw new IllegalStateException("Input error during protein-guided training: "+fna);}
			long contigs=0, bases=0, selectedSupported=0, searched=0, matched=0, scored=0;
			final long[] matchedDp=new long[ProteinSupport.DP_HISTOGRAM_BINS];
			final long[] unmatchedDp=new long[ProteinSupport.DP_HISTOGRAM_BINS];
			for(ProteinTrainingThread worker : workers){
				trainer.merge(worker.trainer);
				contigs=Math.addExact(contigs, worker.contigs);
				bases=Math.addExact(bases, worker.bases);
				selectedSupported=Math.addExact(selectedSupported, worker.selectedSupported);
				searched=Math.addExact(searched, worker.caller.proteinSupport.searched);
				matched=Math.addExact(matched, worker.caller.proteinSupport.assigned);
				scored=Math.addExact(scored, worker.caller.proteinSupport.scored);
				ProteinSupport.mergeDpCounts(matchedDp, worker.caller.proteinSupport.matchedDpCounts);
				ProteinSupport.mergeDpCounts(unmatchedDp, worker.caller.proteinSupport.unmatchedDpCounts);
			}
			// One whole-genome weight/rounding step; never finish individual worker models.
			final GeneModel adapted=trainer.finish();
			timer.stop();
			outstream.println("Protein-guided training: input="+fna+" contigs="+contigs+" bases="+bases
				+" searched_stops="+searched+" matched_stops="+matched
				+" selected_supported="+selectedSupported+" dp_fills="+scored
				+" ncrna_cells="+(quantum.loops()+scrabble.loops()-cells0)+" adapted="+(adapted!=base)
				+" seconds="+Tools.format("%.6f", timer.elapsed*1e-9)
				+" counter_scope=precall ncrna_total_scope=both_passes training_set="+hbmTrainingSet);
			reportProteinDpCounts(matchedDp, unmatchedDp, searched, matched, scored, "precall");
			return adapted;
		}catch(RuntimeException | Error failure){
			// Final output writers already exist. An ordinary throw can strand their consumers.
			KillSwitch.kill("Protein-guided training failed for "+fna+": "+failure);
			throw failure;
		}
	}

	/** Check per-query accounting before reporting; zero-fill no-hits remain in the denominator. */
	private void reportProteinDpCounts(final long[] matched, final long[] unmatched,
		final long queries, final long hits, final long fills, final String scope){
		long countedQueries=0, countedHits=0, countedFills=0;
		if(matched.length!=ProteinSupport.DP_HISTOGRAM_BINS || unmatched.length!=matched.length){
			throw new IllegalStateException("Protein DP histogram size violates the fixed shortlist accounting contract");
		}
		for(int i=0; i<matched.length; i++){
			if(matched[i]<0 || unmatched[i]<0){throw new IllegalStateException("Negative protein DP query count at bin "+i);}
			final long count=Math.addExact(matched[i], unmatched[i]);
			countedQueries=Math.addExact(countedQueries, count);
			countedHits=Math.addExact(countedHits, matched[i]);
			countedFills=Math.addExact(countedFills, Math.multiplyExact(count, (long)i));
		}
		if(countedQueries!=queries || countedHits!=hits || countedFills!=fills){
			throw new IllegalStateException("Protein DP histograms must account for every searched query and fill: scope="+scope
				+" queries="+countedQueries+"/"+queries+" hits="+countedHits+"/"+hits+" fills="+countedFills+"/"+fills);
		}
		outstream.println("Protein tail DP matched: counter_scope="+scope+" "+ProteinSupport.dpSummary(matched));
		outstream.println("Protein tail DP unmatched: counter_scope="+scope+" "+ProteinSupport.dpSummary(unmatched));
	}

	/** Isolated first-pass caller and raw counts; no final-output sinks, counters, or GFF ordering state. */
	private final class ProteinTrainingThread extends Thread {
		ProteinTrainingThread(final ConcurrentReadInputStream cris_, final GeneModel base_, final String fna_){
			cris=cris_; base=base_; fna=fna_;
			trainer=new ProteinGuidedModel(base);
			caller=new GeneCaller(minLen, maxOverlapSameStrand, maxOverlapOppositeStrand,
				minStartScore, minStopScore, minKmerScore, minOrfScore, minAvgScore, base, geneticCode, lengthE1Policy);
			caller.setProteinSupport(proteinReference);
			if(cmLibrary!=null){caller.cmVerifier=new CmRnaVerifier(cmLibrary, null, null);}
			trainSelected="selected".equals(hbmTrainingSet);
		}

		@Override
		public void run(){
			try{
				ListNum<Read> ln=cris.nextList();
				while(ln!=null && ln.size()>0){
					for(Read read : ln.list){processContig(read);}
					cris.returnList(ln);
					ln=cris.nextList();
				}
				if(ln!=null){cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());}
				success=true;
			}catch(RuntimeException | Error failure){
				// Early CRIS cleanup can wait on unread queues. Fail before cleanup or parent joins
				// can leave input consumers or already-open final output writers blocked.
				failure.printStackTrace(outstream);
				KillSwitch.kill("Protein-guided input/calling failed for "+fna+": "+failure);
				throw failure;
			}
		}

		private void processContig(final Read read){
			if(read.mate!=null){
				throw new IllegalArgumentException("Guided training requires unpaired assembly contigs");
			}
			if(!read.validated()){read.validate(true);}
			final ArrayList<Orf> selected=caller.callGenes(read, base, true);
			if(selected==null){
				throw new IllegalStateException("GeneCaller must return its final selected path, "
					+"including an empty path");
			}
			final boolean[] positiveLabels=new boolean[selected.size()];
			for(int i=0; i<selected.size(); i++){
				final Orf orf=selected.get(i);
				if(orf.type!=CDS){continue;}
				if(orf.proteinEvidence==null){
					throw new IllegalStateException("Selected CDS lacks evidence from the configured "
						+"protein-support pass");
				}
				final boolean supported=orf.proteinEvidence.stop.supported();
				if(supported){selectedSupported=Math.addExact(selectedSupported, 1);}
				// Training eligibility remains separate from observed supported-stop evidence.
				positiveLabels[i]=supported || trainSelected;
			}
			trainer.addContig(read, selected, positiveLabels);
			contigs=Math.addExact(contigs, 1); bases=Math.addExact(bases, read.length());
		}

		final ConcurrentReadInputStream cris;
		final GeneModel base;
		final String fna;
		final ProteinGuidedModel trainer;
		final GeneCaller caller;
		final boolean trainSelected;
		long contigs, bases, selectedSupported;
		boolean success;
	}

	/** Spawn process threads */
	private long spawnThreads(final ConcurrentReadInputStream cris, final ByteStreamWriter bsw,
			ConcurrentReadOutputStream rosAmino, ConcurrentReadOutputStream ros16S,
			ConcurrentReadOutputStream ros18S, ConcurrentReadOutputStream rosIts, GeneModel pgm,
			RefinementAttemptSink attemptSink, NcrnaStageDiagSink ncrnaDiagSink,
			NcrnaVoteDiagSink ncrnaVoteDiagSink, final double actualGenomeGc,
			final R4BStartResources.InputPriors r4StartPriors, final long outputListOffset,
			final int inputOrdinal){
		
		//Do anything necessary prior to processing
		
		//Determine how many threads may be used
		// One worker owns a complete family genome, as in the bounded file path.
		// Its shared classifier still uses its separately bounded search pool.
		final int threads=familyTwoPass() ? 1 : Shared.threads();
		if(timeline!=null){timeline.workers(threads);}
		if(boundaryTraceWriter!=null){boundaryTraceWriter.input(inputOrdinal, fnaList.get(inputOrdinal));}
		
		//Fill a list with ProcessThreads
		ArrayList<ProcessThread> alpt=new ArrayList<ProcessThread>(threads);
		for(int i=0; i<threads; i++){
			final ProcessThread worker=new ProcessThread(cris, bsw, rosAmino, ros16S, ros18S, rosIts,
				pgm, i, attemptSink, inputOrdinal, ncrnaDiagSink, ncrnaVoteDiagSink,
				actualGenomeGc, r4StartPriors, outputListOffset);
			worker.inputName=fnaList.get(inputOrdinal);
			if(boundaryTraceWriter!=null && worker.caller!=null){
				worker.caller.setBoundaryTrace(boundaryTraceWriter.worker(inputOrdinal, i));
			}
			if(fileCost!=null){worker.cost=fileCost.worker(inputOrdinal);}
			alpt.add(worker);
		}
		
		//Start the threads
		for(ProcessThread pt : alpt){
			pt.start();
		}
		
		//Wait for threads to finish
		waitForThreads(alpt);
		
		long lists=0, last=-1;
		for(ProcessThread pt:alpt){lists+=pt.listsProcessedT;last=Tools.max(last,pt.lastListIdT);}
		assert(errorState || last+1==lists)
			:"CRIS batch IDs must be contiguous from zero before advancing the next file's ordered GFF offset";
		return lists;
	}

	private static ByteBuilder gffInputHeader(final int inputOrdinal){
		return new ByteBuilder("##input_ordinal0\t").append(inputOrdinal).nl();
	}
	
	/**
	 * Waits for all processing threads to complete and aggregates results.
	 * Accumulates per-thread statistics including read counts, gene counts,
	 * and score tracking data across all worker threads.
	 * @param alpt List of ProcessThread instances to await
	 */
	private void waitForThreads(ArrayList<ProcessThread> alpt){
		
		//Wait for completion of all threads
		boolean success=true;
		for(ProcessThread pt : alpt){
			
			//Wait until this thread has terminated
			while(pt.getState()!=Thread.State.TERMINATED){
				try {
					//Attempt a join operation
					pt.join();
				} catch (InterruptedException e) {
					//Potentially handle this, if it is expected to occur
					e.printStackTrace();
				}
			}
			
			//Accumulate per-thread statistics
			readsIn+=pt.readsInT;
			basesIn+=pt.basesInT;
			genesOut+=pt.genesOutT;
			bytesOut+=pt.bytesOutT;
			proteinSelected+=pt.proteinSelectedT;
			proteinRescuedSelected+=pt.proteinRescuedSelectedT;
			if(pt.caller.proteinSupport!=null){
				proteinQueries+=pt.caller.proteinSupport.searched;
				proteinMatches+=pt.caller.proteinSupport.assigned;
				proteinUnsupported+=pt.caller.proteinSupport.unsupported;
				proteinWithoutStarts+=pt.caller.proteinSupport.withoutStarts;
				proteinBoosted+=pt.caller.proteinSupport.boosted;
				proteinRescued+=pt.caller.proteinSupport.rescuedStarts;
				proteinShortlisted+=pt.caller.proteinSupport.shortlisted;
				proteinLengthRejected+=pt.caller.proteinSupport.lengthRejected;
				proteinSeedRejected+=pt.caller.proteinSupport.seedRejected;
				proteinVisited+=pt.caller.proteinSupport.visited;
				proteinScored+=pt.caller.proteinSupport.scored;
				proteinRecorded+=pt.caller.proteinSupport.recorded;
				proteinAccepted+=pt.caller.proteinSupport.accepted;
				proteinUnvisited+=pt.caller.proteinSupport.unvisited;
				proteinEarlyStopped+=pt.caller.proteinSupport.earlyStopped;
				proteinCompositionSkipped+=pt.caller.proteinSupport.compositionSkipped;
				ProteinSupport.mergeDpCounts(proteinMatchedDpCounts, pt.caller.proteinSupport.matchedDpCounts);
				ProteinSupport.mergeDpCounts(proteinUnmatchedDpCounts, pt.caller.proteinSupport.unmatchedDpCounts);
			}
			if(pt.caller.stopTailSupport!=null){
				proteinQueries+=pt.caller.stopTailSupport.searched;
				proteinMatches+=pt.caller.stopTailSupport.assigned;
				proteinUnsupported+=pt.caller.stopTailSupport.unsupported;
				proteinWithoutStarts+=pt.caller.stopTailSupport.withoutStarts;
				proteinBoosted+=pt.caller.stopTailSupport.boosted;
				proteinRescued+=pt.caller.stopTailSupport.rescuedStarts;
				proteinShortlisted+=pt.caller.stopTailSupport.candidates;
				proteinLengthRejected+=pt.caller.stopTailSupport.noKmers;
				proteinSeedRejected+=pt.caller.stopTailSupport.noCandidates;
				tailConsensusScored+=pt.caller.stopTailSupport.consensusScored;
				tailConsensusTraces+=pt.caller.stopTailSupport.consensusTraces;
				tailConsensusGeometryFail+=pt.caller.stopTailSupport.consensusGeometryFail;
				tailConsensusGeometryAccepted+=pt.caller.stopTailSupport.consensusGeometryAccepted;
				tailHbmScored+=pt.caller.stopTailSupport.hbmScored;
				tailHbmTraces+=pt.caller.stopTailSupport.hbmTraces;
				tailHbmGeometryFail+=pt.caller.stopTailSupport.hbmGeometryFail;
				tailHbmGeometryAccepted+=pt.caller.stopTailSupport.hbmGeometryAccepted;
			}
			
			geneStopsMade+=pt.caller.geneStopsMade;
			tailCascadeStats.add(pt.caller.tailCascadeStats);
			geneStartsMade+=pt.caller.geneStartsMade;
			geneStartsRetained+=pt.caller.geneStartsRetained;
			geneStopsRetained+=pt.caller.geneStopsRetained;
			geneStartsOut+=pt.caller.geneStartsOut;

			r16SOut+=pt.caller.r16SOut;
			r18SOut+=pt.caller.r18SOut;
			r23SOut+=pt.caller.r23SOut;
			r5SOut+=pt.caller.r5SOut;
			tRNAOut+=pt.caller.tRNAOut;
			rnaOut+=pt.caller.rnaOut;

			for(int t=0; t<rrnaCandidatesEnteringRefinement.length; t++){
				rrnaCandidatesGenerated[t]+=pt.caller.rrnaCandidatesGenerated[t];
				rrnaRefineByAlignmentCalls[t]+=pt.caller.rrnaRefineByAlignmentCalls[t];
				rrnaGateScoreFail[t]+=pt.caller.rrnaGateScoreFail[t];
				rrnaGateGoodFail[t]+=pt.caller.rrnaGateGoodFail[t];
				rrnaGateBothFail[t]+=pt.caller.rrnaGateBothFail[t];
				rrnaGateAdmitted[t]+=pt.caller.rrnaGateAdmitted[t];
				rrnaG5Reject[t]+=pt.caller.rrnaG5Reject[t];
				rrnaG6Reject[t]+=pt.caller.rrnaG6Reject[t];
				rrnaCandidatesEnteringRefinement[t]+=pt.caller.rrnaCandidatesEnteringRefinement[t];
				rrnaUniversalAttempts[t]+=pt.caller.rrnaUniversalAttempts[t];
				rrnaFallbackAttempts[t]+=pt.caller.rrnaFallbackAttempts[t];
				rrnaFallbackOnlyRescues[t]+=pt.caller.rrnaFallbackOnlyRescues[t];
				rrnaRejectedCandidates[t]+=pt.caller.rrnaRejectedCandidates[t];
				final long[] threadHistRow=pt.caller.rrnaAttemptCountHist[t];
				if(threadHistRow!=null){
					if(rrnaAttemptCountHist[t]==null || rrnaAttemptCountHist[t].length<threadHistRow.length){
						rrnaAttemptCountHist[t]=Arrays.copyOf(
							rrnaAttemptCountHist[t]==null ? new long[0] : rrnaAttemptCountHist[t],
							threadHistRow.length);
					}
					for(int k=0; k<threadHistRow.length; k++){rrnaAttemptCountHist[t][k]+=threadHistRow[k];}
				}
			}

			long[] threadNcrnaAlignments=pt.caller.ncrnaAlignmentCounts();
			if(ncrnaAlignments==null){ncrnaAlignments=new long[threadNcrnaAlignments.length];}
			assert(ncrnaAlignments.length==threadNcrnaAlignments.length);
			for(int i=0; i<threadNcrnaAlignments.length; i++){
				ncrnaAlignments[i]+=threadNcrnaAlignments[i];
			}
			final long[] threadNcrnaKmerHits=pt.caller.ncrnaKmerHitCounts();
			final long[] threadNcrnaWindows=pt.caller.ncrnaWindowCounts();
			final long[] threadNcrnaWindowBases=pt.caller.ncrnaWindowBaseCounts();
			if(ncrnaKmerHits==null){ncrnaKmerHits=new long[threadNcrnaKmerHits.length];}
			if(ncrnaWindows==null){ncrnaWindows=new long[threadNcrnaWindows.length];}
			if(ncrnaWindowBases==null){ncrnaWindowBases=new long[threadNcrnaWindowBases.length];}
			assert(ncrnaKmerHits.length==threadNcrnaKmerHits.length
				&& ncrnaWindows.length==threadNcrnaWindows.length
				&& ncrnaWindows.length==ncrnaKmerHits.length && ncrnaWindowBases.length==threadNcrnaWindowBases.length
				&& ncrnaWindowBases.length==ncrnaWindows.length)
				: "Family count changed between workers; cannot merge ncRNA work statistics by family index";
			for(int i=0; i<threadNcrnaKmerHits.length; i++){
				ncrnaKmerHits[i]+=threadNcrnaKmerHits[i];
				ncrnaWindows[i]+=threadNcrnaWindows[i];
				ncrnaWindowBases[i]+=threadNcrnaWindowBases[i];
			}
			trnaWindows+=pt.caller.trnaWindowCount();
			trnaWindowBases+=pt.caller.trnaWindowBases();
			trnaAlignments+=pt.caller.trnaAlignmentCount();
			accumulateNcrnaVoteStats(pt.caller);
			pt.caller.accumulateMitoTierCounts(mitoTierCounts);
			ncrnaSharedSweepPasses+=pt.caller.sharedSweepPasses();
			final NcrnaCpuProfile workerCpu=ncrnaCpuTotals!=null || pt.cost!=null
				? pt.caller.completedCpuProfile() : null;
			if(pt.cost!=null){
				fileCost.accept(pt.cost, pt.readsInT, pt.basesInT, threadNcrnaAlignments,
					pt.caller.ncrnaAlignedBases(), pt.caller.ncrnaHbmScoreCalls(),
					pt.caller.ncrnaHbmBasesScored(), threadNcrnaKmerHits, threadNcrnaWindows,
					workerCpu);
			}
			if(ncrnaCpuTotals!=null && workerCpu!=null){ncrnaCpuTotals.merge(workerCpu);}
			long[] threadNcrnaCalls=pt.caller.ncrnaOutputCounts();
			if(ncrnaCalls==null){ncrnaCalls=new long[threadNcrnaCalls.length];}
			assert(ncrnaCalls.length==threadNcrnaCalls.length) : "ncRNA output-count family width changed during one run";
			for(int i=0; i<threadNcrnaCalls.length; i++){ncrnaCalls[i]+=threadNcrnaCalls[i];}
			
			stCds.add(pt.caller.stCds);
			stCds2.add(pt.caller.stCds2);
//			stCdsPass.add(pt.caller.stCdsPass);
			
			for(int i=0; i<trackers.length; i++){
				trackers[i].add(pt.caller.trackers[i]);
			}
			
			if(geneHist!=null){Tools.add(geneHist, pt.geneHistT);}
			
			success&=pt.success;
		}

		//Track whether any threads failed. NOTE: this is the CORRECT monotonic pattern (set errorState=true on failure, NEVER clear) -- unlike the template Accumulator tools' "errorState&=!success" (prok/MergeRibo#001 / MergeRibo_Fast#001) which clears prior errors when a later pass succeeds. CallGenes loops spawnThreads per input file (process L403) but stays correct because it never clears.
		if(!success){errorState=true;}
	}

	/** Merges a joined worker's generated windows, which may be removed before scheduling. */
	void accumulateNcrnaVoteStats(GeneCaller caller){
		assert(caller!=null) : "Generated-window aggregation requires the joined worker's caller";
		final long[] voted=caller.ncrnaGeneratedVotedWindowCounts(), fallback=caller.ncrnaGeneratedFallbackWindowCounts();
		if(ncrnaGeneratedVotedWindows==null){ncrnaGeneratedVotedWindows=new long[voted.length];}
		if(ncrnaGeneratedFallbackWindows==null){ncrnaGeneratedFallbackWindows=new long[fallback.length];}
		assert(voted.length==fallback.length && voted.length==GeneCaller.ncrnaFamilies.size()
			&& voted.length==ncrnaGeneratedVotedWindows.length && fallback.length==ncrnaGeneratedFallbackWindows.length)
			: "Family count changed between workers; generated-window counts must retain registry order";
		for(int i=0; i<voted.length; i++){
			ncrnaGeneratedVotedWindows[i]+=voted[i];
			ncrnaGeneratedFallbackWindows[i]+=fallback[i];
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------          Multipass           ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Creates refined gene model using iterative multi-pass approach.
	 * Each pass improves model accuracy by incorporating predictions from previous passes.
	 *
	 * @param pgm0 Initial gene model
	 * @param fna Input FASTA filename
	 * @param gff Optional input GFF file with known annotations
	 * @param passes Number of refinement iterations
	 * @return Refined gene model with improved accuracy
	 */
	public static GeneModel makeMultipassModel(GeneModel pgm0, String fna, String gff, int passes/*, long maxReads*/) {
		return makeMultipassModel(pgm0, fna, gff, passes, null);
	}

	/** Uses the same explicit code for calling and training on every refinement pass. */
	public static GeneModel makeMultipassModel(GeneModel pgm0, String fna, String gff, int passes, GeneticCode code){
		return makeMultipassModel(pgm0, fna, gff, passes, code, LengthE1Policy.OFF);
	}

	/** Forward the run policy through every refinement pass as well as final calling. */
	public static GeneModel makeMultipassModel(GeneModel pgm0, String fna, String gff, int passes,
			GeneticCode code, LengthE1Policy lengthPolicy){
		if(passes<2) {return pgm0;}
		ArrayList<Read> reads=ReadInputStream.toReads(fna, FileFormat.FASTA, -1/*maxReads*/);
		return makeMultipassModel(pgm0, reads, gff, passes, code, lengthPolicy);
	}
	
	/**
	 * Creates refined gene model using iterative multi-pass approach with pre-loaded reads.
	 * Progressively mixes original and derived models with different weights per pass.
	 *
	 * @param pgm0 Initial gene model
	 * @param reads Pre-loaded sequence reads
	 * @param gff Optional input GFF file with known annotations
	 * @param passes Number of refinement iterations
	 * @return Refined gene model with weighted combination of predictions
	 */
	public static GeneModel makeMultipassModel(GeneModel pgm0, ArrayList<Read> reads, String gff, int passes) {
		return makeMultipassModel(pgm0, reads, gff, passes, null);
	}

	/** Model mixing combines statistics only; the explicit run code is carried separately. */
	public static GeneModel makeMultipassModel(GeneModel pgm0, ArrayList<Read> reads,
			String gff, int passes, GeneticCode code){
		return makeMultipassModel(pgm0, reads, gff, passes, code, LengthE1Policy.OFF);
	}

	/** Refinement never changes the immutable length policy when replacing PGM statistics. */
	public static GeneModel makeMultipassModel(GeneModel pgm0, ArrayList<Read> reads,
			String gff, int passes, GeneticCode code, LengthE1Policy lengthPolicy){
		return makeMultipassModel(pgm0,reads,gff,passes,code,lengthPolicy,1);
	}

	/** Existing ProkCC callers keep their thread count and the original length-independent score. */
	public static GeneModel makeMultipassModel(GeneModel pgm0, ArrayList<Read> reads,
			String gff, int passes, GeneticCode code, int contigThreads){
		return makeMultipassModel(pgm0,reads,gff,passes,code,LengthE1Policy.OFF,contigThreads);
	}

	/** Preserve both public scoring policy and ordered model mixing during parallel contig calls. */
	private static GeneModel makeMultipassModel(GeneModel pgm0, ArrayList<Read> reads,
			String gff, int passes, GeneticCode code, LengthE1Policy lengthPolicy, int contigThreads){
		assert(lengthPolicy!=null) : "All self-refinement passes must inherit the run's native scoring policy";
		//Self-refinement: each pass re-calls the caller on the genome's OWN predictions (runOnePass) to derive a genome-specific pgm, then PGMTools.mix blends original+derived with pass-dependent weights (early passes trust the derived model less; the final pass weights CDS 0.50 + rRNA/tRNA ~0.12). Bootstraps a tuned model from an unannotated genome -- the praise-worthy core.
		GeneModel pgm=pgm0;
		for(int i=1; i<passes; i++) {
			pgm=runOnePass(reads,gff,pgm,code,lengthPolicy,contigThreads);
			if(i==1 && passes==2) {//only pass for 2-pass
				pgm=PGMTools.mix(0.50, 0.10, 0.10, true, pgm0, pgm);
			}else if(i==passes-1) {//final pass for 3+ passes
				pgm=PGMTools.mix(0.50, 0.12, 0.12, true, pgm0, pgm);
			}else if(i==1 && passes>2) {//first pass for 3+ passes
				pgm=PGMTools.mix(0.10, 0.01, 0.01, true, pgm0, pgm);
			}else {//middle pass for 4+ passes
				pgm=PGMTools.mix(0.20, 0.02, 0.02, true, pgm0, pgm);
			}
		}
		return pgm;
	}
	
	/** This needs a pgm OR a gff, not both */
	public static GeneModel runOnePass(String fna, String gff, GeneModel pgm0/*, long maxReads*/) {
		//TODO: Make this multithreaded
		ArrayList<Read> reads=ReadInputStream.toReads(fna, FileFormat.FASTA, -1/*maxReads*/);
		return runOnePass(reads, gff, pgm0);
	}
	
	/** This needs a pgm OR a gff, not both */
	public static GeneModel runOnePass(ArrayList<Read> reads, String gff, GeneModel pgm0) {//TODO: Make this multithreaded
		return runOnePass(reads, gff, pgm0, null);
	}

	/** Calls and collects training sites with one code; existing PGMs are not relabeled as calibrated for it. */
	public static GeneModel runOnePass(ArrayList<Read> reads, String gff, GeneModel pgm0, GeneticCode code){
		return runOnePass(reads, gff, pgm0, code, LengthE1Policy.OFF);
	}

	/** Collect training sites with the same full-candidate policy used in final calling. */
	public static GeneModel runOnePass(ArrayList<Read> reads, String gff, GeneModel pgm0,
			GeneticCode code, LengthE1Policy lengthPolicy){
		return runOnePass(reads,gff,pgm0,code,lengthPolicy,1);
	}

	private static GeneModel runOnePass(ArrayList<Read> reads, String gff, GeneModel pgm0,
			GeneticCode code, LengthE1Policy lengthPolicy, int contigThreads){
		if(lengthPolicy==null || contigThreads<1){
			throw new IllegalArgumentException("Refinement requires one scoring policy and a positive contig-worker count");
		}
		final ArrayList<GffLine> cds, rrna, trna;
		if(gff!=null && !"null".equalsIgnoreCase(gff)) {
			// Direct API callers need the same gate even when no CLI preflight constructed this call.
			if(code!=null && code.id()>0){TranslationTableCensus.requireDeclaredCode(gff, code.id());}
			ArrayList<GffLine>[] allGffLines=GffLine.loadGffFileByType(gff, "CDS,rRNA,tRNA", true);
			cds=allGffLines[0];
			rrna=allGffLines[1];
			trna=allGffLines[2];
//			System.err.println("Loaded "+cds.size()+" CDSs");
		}else {
			final ArrayList<Orf> orfs;
			if(contigThreads>1){
				orfs=new ArrayList<Orf>();
				for(ArrayList<Orf> path:callContigPaths(reads,pgm0,code,contigThreads,lengthPolicy)){
					if(path!=null){orfs.addAll(path);}
				}
			}else{orfs=makeGeneCaller(pgm0,code,lengthPolicy).callGenes(reads);}
			ArrayList<GffLine>[] allGffLines=Orf.toGffLinesByType(orfs, "CDS,rRNA,tRNA");
			cds=allGffLines[0];
			rrna=allGffLines[1];
			trna=allGffLines[2];
//			System.err.println("Called "+cds.size()+" CDSs");
		}
		
		GeneModel pgm=new GeneModel(true, code);
		pgm.process(reads, cds, rrna, trna);
		for(StatsContainer sc : pgm.allContainers) {
			sc.calculate();//Not sure if this is needed...
		}
		return pgm;
	}

	/** Caps workers for small assemblies and assemblies with only a few callable contigs. */
	public static int contigWorkers(ArrayList<Read> reads, int maxThreads){
		if(maxThreads<=1 || reads.size()<2){return 1;}
		long bases=0;
		int contigs=0;
		for(Read read:reads){
			if(read!=null && read.bases!=null && read.length()>0){
				bases+=read.length();
				contigs++;
			}
		}
		return (int)Math.max(1, Math.min(Math.min(maxThreads, contigs), bases/65536));
	}

	/**
	 * Calls independently owned contig buffers using private caller state.
	 * Schedules the longest contigs first, then returns paths in their original order.
	 * @throws IllegalArgumentException if the requested worker count is less than one
	 */
	public static ArrayList<Orf>[] callContigPaths(ArrayList<Read> reads, GeneModel model,
			GeneticCode code, int threads){
		return callContigPaths(reads,model,code,threads,LengthE1Policy.OFF);
	}

	/** Every worker inherits the same immutable native scoring policy as the serial path. */
	@SuppressWarnings("unchecked")
	private static ArrayList<Orf>[] callContigPaths(ArrayList<Read> reads, GeneModel model,
			GeneticCode code, int threads, LengthE1Policy lengthPolicy){
		if(threads<1){throw new IllegalArgumentException("Contig gene calling needs at least one worker thread: "+threads);}
		assert(lengthPolicy!=null) : "Parallel refinement must retain the serial caller's scoring policy";
		final int size=reads.size();
		final ArrayList<Orf>[] paths=(ArrayList<Orf>[])new ArrayList<?>[size];
		final long[] order=new long[size];
		for(int i=0; i<size; i++){
			final Read read=reads.get(i);
			final int length=read==null || read.bases==null ? 0 : read.length();
			order[i]=((long)length<<32) | (size-1-i);
		}
		Arrays.sort(order);
		final AtomicInteger next=new AtomicInteger(size-1);
		final AtomicReference<Throwable> failure=new AtomicReference<Throwable>();
		final GeneCaller.PhaseTimingSink timing=GeneCaller.rnaTimingSink.get();
		final Thread[] workers=new Thread[Math.min(threads, size)];
		for(int t=0; t<workers.length; t++){
			workers[t]=new Thread("callgenes-contig-"+t){
				@Override public void run(){
					try{
						if(timing!=null){GeneCaller.rnaTimingSink.set(timing);}
						final GeneCaller caller=makeGeneCaller(model,code,lengthPolicy);
						for(int job=next.getAndDecrement(); job>=0 && failure.get()==null; job=next.getAndDecrement()){
							final int index=size-1-(int)order[job];
							final Read read=reads.get(index);
							if(read!=null && read.bases!=null){paths[index]=caller.callGenes(read);}
						}
					}catch(Throwable t){failure.compareAndSet(null, t);}
				}
			};
		}
		int started=0;
		boolean interrupted=false;
		try{
			for(Thread worker:workers){worker.start();started++;}
		}catch(Throwable t){failure.compareAndSet(null, t);}
		finally{
			for(int i=0; i<started; i++){
				while(workers[i].isAlive()){
					try{workers[i].join();}
					catch(InterruptedException e){
						failure.compareAndSet(null, e);
						interrupted=true;
					}
				}
			}
			if(interrupted){Thread.currentThread().interrupt();}
		}
		if(failure.get()!=null){throw new IllegalStateException("Contig gene calling failed", failure.get());}
		return paths;
	}
	
	/** Prepare one whole genome using this initialized owner's family policy.
	 * The caller transfers exclusive use of the reads until the context closes.
	 * All input PGMs must be loaded serially before concurrent preparation begins.
	 * Join every context user before closing this owner; HEADS may classify new starts
	 * during final calling. This hook does not initialize resources or change globals. */
	public FamilyGenome prepareFamilyGenome(final String input, final ArrayList<Read> reads,
			final GeneModel base){
		if(input==null){throw new IllegalArgumentException("Family preparation requires the actual input name for prior binding");}
		return prepareFamilyGenome(input, reads, base, bindR4StartPriors(input));
	}

	/** Training calls are transient labels; only DNA-derived evidence survives model mixing. */
	private FamilyGenome prepareFamilyGenome(final String input, final ArrayList<Read> reads,
			final GeneModel base, final R4BStartResources.InputPriors priors){
		return prepareFamilyGenome(input, reads, base, priors, geneticCode);
	}

	private FamilyGenome prepareFamilyGenome(final String input, final ArrayList<Read> reads,
			final GeneModel base, final R4BStartResources.InputPriors priors, final GeneticCode code){
		if(!familyTwoPass() || tailCascadeReference==null || selectionDefaultPgm==null){
			throw new IllegalArgumentException("Family preparation requires an initialized two-pass owner");
		}
		validateReplayModelGeometry(selectionDefaultPgm, base);
		validateWholeGenome(input, reads);
		final double actualGc=measureResidentGenomeGc(input, reads);
		final GeneCaller first=configuredCaller(base, actualGc, priors, false, code);
		if(headStartDiagLog!=null){
			// Exhaustive HEADS summaries are fixed at first classification. Collect them
			// into the cache now, without publishing first-pass candidate rows.
			first.setHeadStartCandidateObserver(new GeneCaller.HeadStartCandidateObserver(){
				@Override
				public boolean needsFreeEndDiagnostics(){return headStartFreeEndDiag;}
				@Override
				public boolean needsShortDiagnostics(){return headStartShortDiag;}
			});
		}
		final GeneticCode scannerCode=GeneCaller.cascadeCode(code);
		final StopTailCascadeSupport.Replay[] tails=new StopTailCascadeSupport.Replay[reads.size()];
		final HeadStartCascadeSupport.Replay[] heads=headCascadeReference==null ? null
			: new HeadStartCascadeSupport.Replay[reads.size()];
		final ArrayList<Orf> training=new ArrayList<Orf>();
		for(int i=0; i<reads.size(); i++){
			tails[i]=tailCascadeReference.prepareReplay(reads.get(i), scannerCode);
			if(heads!=null){heads[i]=headCascadeReference.prepareReplay(tails[i]);}
			final ArrayList<Orf> calls=heads==null ? tails[i].call(first, base)
				: heads[i].call(first, base, tails[i]);
			if(calls==null){throw new IllegalStateException("Family training requires a selected path, including an empty path: "+input);}
			training.addAll(calls);
		}
		final ArrayList<GffLine>[] lines=Orf.toGffLinesByType(training, "CDS,rRNA,tRNA");
		training.clear();
		// Preserve null/legacy code rather than substituting explicit table11 training starts.
		final GeneModel trained=new GeneModel(true, code);
		if(trained.process(reads, lines[0], lines[1], lines[2])){
			throw new IllegalStateException("First-pass family model training failed: "+input);
		}
		for(StatsContainer container:trained.allContainers){container.calculate();}
		final GeneModel refined=PGMTools.mix(0.50, 0.10, 0.10, true, base, trained);
		validateReplayModelGeometry(base, refined);
		return new FamilyGenome(reads, tails, heads, refined, configuredCaller(refined, actualGc, priors, true, code));
	}

	private static void validateWholeGenome(final String input, final ArrayList<Read> reads){
		if(reads==null || reads.isEmpty()){throw new IllegalArgumentException("A complete genome is required: "+input);}
		final java.util.HashSet<String> names=new java.util.HashSet<String>();
		for(Read read : reads){
			if(read==null || read.id==null || read.bases==null || read.mate!=null
				|| firstToken(read.id).isEmpty() || !names.add(firstToken(read.id))){
				throw new IllegalArgumentException("Whole-genome calling requires named unpaired contigs with unique GFF keys: "+input);
			}
			if(!read.validated()){read.validate(true);}
		}
	}

	private double measureResidentGenomeGc(final String input, final ArrayList<Read> reads){
		if(r4ActualGenomeGcSet){return r4ActualGenomeGc;}
		long gc=0, acgt=0;
		for(Read read : reads){
			for(byte value : read.bases){
				final int base=value&0xDF;
				if(base=='A' || base=='C' || base=='G' || base=='T'){
					acgt++;
					if(base=='C' || base=='G'){gc++;}
				}
			}
		}
		if(acgt==0 && r4StartChooser!=null && r4StartChooser.requiresActualGenomeGc()){
			throw new IllegalArgumentException("R4 actual-genome GC needs at least one A/C/G/T base: "+input);
		}
		return acgt==0 ? 0 : gc/(double)acgt;
	}

	/** One thread owns a genome, its reusable evidence and a fresh final-pass caller.
	 * Calling recomputes candidate scores, start choice, pruning and DP. No first-pass
	 * path or score is retained. Closing releases contigs without closing shared resources. */
	public static final class FamilyGenome implements AutoCloseable{
		private FamilyGenome(final ArrayList<Read> reads_, final StopTailCascadeSupport.Replay[] tails_,
				final HeadStartCascadeSupport.Replay[] heads_, final GeneModel model_, final GeneCaller caller_){
			reads=reads_;
			tails=tails_;
			heads=heads_;
			model=model_;
			caller=caller_;
			assert(reads.size()==tails.length && (heads==null || heads.length==tails.length))
				: "Final calls must pair each contig with evidence from exactly that contig";
		}
		public int size(){return tails.length;}
		/** Original orientation for translation/output; the context owns this read until release. */
		public Read read(final int index){requireAvailable(index); return reads.get(index);}
		/** The final evaluator is private to this context; its counters exclude training calls. */
		public GeneCaller caller(){return caller;}
		/** Reuse classifier decisions while executing the ordinary full caller under the refined PGM. */
		public ArrayList<Orf> call(final int index){
			requireAvailable(index);
			return heads==null ? tails[index].call(caller, model) : heads[index].call(caller, model, tails[index]);
		}
		/** Release a published contig promptly, including any lazily collected HEADS starts. */
		public void release(final int index){
			requireAvailable(index);
			reads.set(index, null);
			tails[index]=null;
			if(heads!=null){heads[index]=null;}
		}
		private void requireAvailable(final int index){
			if(closed || index<0 || index>=tails.length || tails[index]==null){
				throw new IllegalStateException("Family contig is outside this context or already released: "+index);
			}
		}
		@Override
		public void close(){
			if(closed){return;}
			closed=true;
			Arrays.fill(tails, null);
			if(heads!=null){Arrays.fill(heads, null);}
			reads.clear();
		}
		private final ArrayList<Read> reads;
		private final StopTailCascadeSupport.Replay[] tails;
		private final HeadStartCascadeSupport.Replay[] heads;
		private final GeneModel model;
		private final GeneCaller caller;
		private boolean closed;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Inner Methods         ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Creates ByteStreamWriter for specified file format, or null if no output needed.
	 * @param ff FileFormat specification, or null
	 * @return Configured ByteStreamWriter, or null
	 */
	private static ByteStreamWriter makeBSW(FileFormat ff){
		if(ff==null){return null;}
		//TODO: A failed start loses the constructor-owned writer before the caller receives it.
		ByteStreamWriter bsw=new ByteStreamWriter(ff);
		bsw.start();
		return bsw;
	}

	private TailFamilyOutputCatalog tailFamilyOutputCatalog(){
		if(!tailFamilyCatalog){return null;}
		if(tailCascadeReference==null){
			throw new IllegalArgumentException("tailfamilycatalog requires annotation=tailcascade");
		}
		if(ffoutGff==null){
			throw new IllegalArgumentException("tailfamilycatalog requires gff output");
		}
		return tailCascadeReference.outputCatalog();
	}

	private void validateTailFamilyCatalogModeAppend(final FileFormat ff){
		if(ff==null || !append || tailFamilyCatalog || emitGffPreamble(ff)){return;}
		if(hasTailFamilyCatalogPreamble(ff)){
			throw new IllegalArgumentException("tailfamilycatalog=f cannot append raw IDs to cataloged GFF: "+ff.name());
		}
	}

	private void validateTailFamilyCatalogAppend(final FileFormat ff,final TailFamilyOutputCatalog catalog,
			final boolean emitGffPreamble){
		if(ff==null || catalog==null || !append || emitGffPreamble){return;}
		catalog.requireSame(tailFamilyCatalogPreamble(ff), ff.name());
	}

	private ArrayList<String> tailFamilyCatalogPreamble(final FileFormat ff){
		final ByteFile input=ByteFile.makeByteFile(FileFormat.testInput(ff.name(), FileFormat.GFF, null, true, true));
		final ArrayList<String> observed=new ArrayList<String>();
		boolean version=false, catalogDone=false;
		try{
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				final String text=new String(line, StandardCharsets.US_ASCII);
				if(text.startsWith("##bbgap-family-catalog ") ||
						text.startsWith("##bbgap-family-collection ") ||
						text.startsWith("##bbgap-family-view ")){
					if(!version || catalogDone){
						throw new IllegalArgumentException("Existing GFF has a misplaced family catalog: "+ff.name());
					}
					observed.add(text);
				}else if(!version){
					if(text.equals("##gff-version 3")){version=true;}
					else if(!text.startsWith("##")){catalogDone=true;}
				}else{
					catalogDone=true;
				}
			}
		}finally{
			if(input.close()){
				throw new IllegalStateException("Could not read existing GFF catalog: "+ff.name());
			}
		}
		return observed;
	}

	private boolean hasTailFamilyCatalogPreamble(final FileFormat ff){
		final ByteFile input=ByteFile.makeByteFile(FileFormat.testInput(ff.name(), FileFormat.GFF, null, true, true));
		boolean version=false;
		try{
			for(byte[] line=input.nextLine(); line!=null; line=input.nextLine()){
				final String text=new String(line, StandardCharsets.US_ASCII);
				if(text.startsWith("##bbgap-family-catalog ") ||
						text.startsWith("##bbgap-family-collection ") ||
						text.startsWith("##bbgap-family-view ")){
					if(!version){
						throw new IllegalArgumentException("Existing GFF has a misplaced family catalog: "+ff.name());
					}
					return true;
				}
				if(!version){
					if(text.equals("##gff-version 3")){version=true;}
					else if(!text.startsWith("##")){return false;}
				}else{return false;}
			}
		}finally{
			if(input.close()){
				throw new IllegalStateException("Could not read existing GFF catalog: "+ff.name());
			}
		}
		return false;
	}

	private String gffPreamble(final FileFormat ff,final TailFamilyOutputCatalog familyCatalog,
			final boolean emitGffPreamble){
		if(ff==null){return null;}
		if(familyCatalog!=null && !emitGffPreamble){return null;}
		final ByteBuilder bb=new ByteBuilder("##gff-version 3\n");
		if(familyCatalog!=null){bb.append(familyCatalog.text());}
		if(callerTestingMode.enabled()){bb.append(callerTestingMode.summary("gff"));}
		if(geneticCode!=null){
			bb.append(geneticCode.id()>0 ? "##transl_table "+geneticCode.id()+"\n" : "##genetic-code custom\n");
		}
		return bb.toString();
	}

	private boolean emitGffPreamble(final FileFormat ff){
		return ff!=null && (!append || ff.stdio() || new File(ff.name()).length()<1);
	}
	
	/**
	 * Creates ConcurrentReadOutputStream with optimized buffering.
	 * Buffer size is adjusted based on threading requirements and ordering constraints.
	 * @param ff FileFormat specification, or null
	 * @return Configured output stream, or null
	 */
	private ConcurrentReadOutputStream makeCros(FileFormat ff){
		if(ff==null){return null;}
		//TODO: A failed start loses the constructed stream before the caller receives it.

		//Select output buffer size based on whether it needs to be ordered
		final int buff=(ordered ? Tools.mid(4, 64, (Shared.threads()*2)/3) : 4);

		final ConcurrentReadOutputStream ros=ConcurrentReadOutputStream.getStream(ff, null, buff, null, false);
		ros.start(); //Start the stream
		return ros;
	}
	
	/** Builds ITS anchors from this read's accepted legacy 18S and generic ncRNA Orfs and
	 * resolves them into derived ITS1/ITS2/combined-ITS products, one strand group at a
	 * time. Extracted as a static, instance-free method (test seam) so the exact production
	 * anchor-building + RrnaItsDeriver.resolveGroup() path can be exercised directly with a
	 * fabricated Orf list, without constructing a ProcessThread/CallGenes instance. */
	public static ArrayList<RrnaItsDeriver.Derived> deriveItsCore(final Read r, final ArrayList<Orf> list){
		final ArrayList<RrnaItsDeriver.Derived> out=new ArrayList<RrnaItsDeriver.Derived>();
		final ArrayList<RrnaItsDeriver.Anchor> plus=new ArrayList<RrnaItsDeriver.Anchor>();
		final ArrayList<RrnaItsDeriver.Anchor> minus=new ArrayList<RrnaItsDeriver.Anchor>();
		//Canonicalize to the first whitespace token, matching GFF seqid convention (column 1
		//stops at the first space/tab). Bug found live on a real Dori canary run, 2026-09-17
		//(G11+Ganyu): r.id is the FULL fasta header line (e.g. "NC_026746.1 Cryptococcus
		//neoformans ... chromosome 2, complete sequence"); using it uncanonicalized here made
		//the from:/to: attribute values embed spaces AND commas, corrupting the GFF's own
		//comma-delimited attribute column, and made the outits FASTA header's contig field
		//disagree with the GFF row's seqid column, breaking any GFF<->FASTA join by contig.
		final int sp=r.id==null ? -1 : r.id.indexOf(' ');
		final int tab=r.id==null ? -1 : r.id.indexOf('\t');
		final int cut=(sp<0 ? tab : (tab<0 ? sp : Tools.min(sp, tab)));
		final String seqid=(cut<0 ? r.id : r.id.substring(0, cut));
		if(list!=null){
			int ordinal=0;
			for(Orf orf : list){
				String family=null;
				if(orf.type==r18S){family=RrnaItsDeriver.S18;}
				else if(orf.ncrnaFamily!=null){
					if(orf.ncrnaFamily.equalsIgnoreCase(RrnaItsDeriver.S18)){family=RrnaItsDeriver.S18;}
					else if(orf.ncrnaFamily.equalsIgnoreCase(RrnaItsDeriver.R58)){family=RrnaItsDeriver.R58;}
					else if(orf.ncrnaFamily.equalsIgnoreCase(RrnaItsDeriver.LSU)){family=RrnaItsDeriver.LSU;}
				}
				if(family==null){continue;}
				RrnaItsDeriver.Anchor a=new RrnaItsDeriver.Anchor(seqid, orf.start, orf.stop, (byte)orf.strand,
					family, seqid+"_"+family+"_"+(ordinal++), 0, orf.orfScore);
				if(orf.strand==Shared.PLUS){plus.add(a);}
				else if(orf.strand==Shared.MINUS){minus.add(a);}
			}
		}
		if(!plus.isEmpty()){
			out.addAll(RrnaItsDeriver.resolveGroup(plus, r.bases, true, true,
				RrnaItsDeriver.DEFAULT_MAX_SPAN));
		}
		if(!minus.isEmpty()){
			out.addAll(RrnaItsDeriver.resolveGroup(minus, r.bases, true, true,
				RrnaItsDeriver.DEFAULT_MAX_SPAN));
		}
		return out;
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/

	/** Shared default-off HEADS start-candidate diagnostic writer. */
	private static final class HeadStartDiagSink{
		HeadStartDiagSink(final ByteStreamWriter writer_){
			this(writer_, false);
		}
		/** Select an append-only schema; the original constructor preserves version7 exactly. */
		HeadStartDiagSink(final ByteStreamWriter writer_, final boolean freeEnd_){
			this(writer_, freeEnd_, false, null, null);
		}
		/** SHORT provenance comes from the loaded resource; unknown identity stays explicitly unknown. */
		HeadStartDiagSink(final ByteStreamWriter writer_, final boolean freeEnd_, final boolean shortDiag_,
				final String shortManifest_, final String shortSha80_){
			writer=writer_;
			freeEnd=freeEnd_;
			shortDiag=shortDiag_;
			shortManifest=shortManifest_==null ? "." : shortManifest_;
			shortSha80=shortSha80_==null ? "unmeasured" : shortSha80_;
			if(shortDiag && (shortManifest.indexOf('\t')>=0 || shortManifest.indexOf('\n')>=0 ||
				shortManifest.indexOf('\r')>=0 || (!shortSha80.equals("unmeasured") && !shortSha80.matches("[0-9a-f]{20}")))){
				throw new IllegalArgumentException("SHORT observation needs a literal manifest path and existing sha80 or unmeasured");
			}
		}
		String version(){return shortDiag ? (freeEnd ? SHORT_FREE_END_VERSION : SHORT_VERSION) :
			freeEnd ? FREE_END_VERSION : VERSION;}
		String header(){return HEADER+(freeEnd ? FREE_END_HEADER : "")+(shortDiag ? ShortTailObservation.HEADER : "");}
		/** One header binding namespaces every SHORT family ID; no version is inferred from a filename. */
		String provenance(){return "#short_family_set\tversion=1\tnamespace=SHORT\tmanifest="+shortManifest+
			"\tsha80="+shortSha80+"\tidentity_bound="+(shortSha80.equals("unmeasured") ? 0 : 1);}
		Worker worker(final int inputOrdinal){return new Worker(this, inputOrdinal);}
		synchronized void flush(final ByteBuilder bb){
			writer.print(bb);
			bb.clear();
		}

		private final ByteStreamWriter writer;
		private final boolean freeEnd, shortDiag;
		private final String shortManifest, shortSha80;
		static final int FLUSH_BYTES=32768;
		static final String HEADER="input_ordinal\tcontig\tstrand\tstop_left\tstart_left\tcandidate_ordinal\tgroup_size\t"+
			"start\tstop\tframe\tstart_codon\tstop_codon\tstart_truncated\tstop_truncated\treal_stop\t"+
			"candidate_aa_length\tstart_score\tstop_score\tkmer_score\tavg_kmer_score\t"+
			"native_orf_score\thead_state\thead_available\thead_assigned\thead_family_id\thead_terminal\t"+
			"head_family_ordinal\thead_family_members\thead_identity_measured\thead_blosum_measured\t"+
			"head_margin_measured\thead_identity\thead_blosum\thead_margin\thead_raw_score\t"+
			"head_self_score\thead_query_span\thead_ref_span\thead_left_free_geometry_available\t"+
			"head_left_free_query_skipped\thead_left_free_family_skipped\t"+
			"head_left_free_score_gain_available\thead_left_free_raw_score_gain\t"+
			"best_measured_head_available\tbest_measured_head_family_id\t"+
			"best_measured_head_family_ordinal\tbest_measured_head_identity\t"+
			"best_measured_head_blosum\tbest_measured_head_raw_score\t"+
			"best_measured_head_alignment_calls\t"+
			"runner_up_measured_head_available\trunner_up_measured_head_family_id\t"+
			"runner_up_measured_head_family_ordinal\trunner_up_measured_head_identity\t"+
			"runner_up_measured_head_blosum\trunner_up_measured_head_raw_score\t"+
			"runner_up_measured_head_alignment_calls\tbest_measured_head_margin\t"+
			"best_measured_head_shortfall\trunner_up_measured_head_margin\t"+
			"runner_up_measured_head_shortfall\tbest_to_runner_up_head_blosum_gap\t"+
			"best_to_runner_up_head_identity_gap\tbest_to_runner_up_head_raw_score_gap\t"+
			"best_measured_head_base_margin\tbest_measured_head_base_shortfall\t"+
			"best_measured_head_m90_available\tbest_measured_head_m90_margin\t"+
			"best_measured_head_m90_shortfall\trunner_up_measured_head_base_margin\t"+
			"runner_up_measured_head_base_shortfall\trunner_up_measured_head_m90_available\t"+
			"runner_up_measured_head_m90_margin\trunner_up_measured_head_m90_shortfall\t"+
				"stop_assigned_head_count\tstop_same_head_family_count\t"+
				"stop_margin_measured_count\tstop_margin_rank\tstop_margin_rank_ties\t"+
				"stop_ratio_measured_count\tstop_ratio_rank\tstop_ratio_rank_ties\t"+
				"tail_family_assigned\ttail_family_id\ttail_family_ordinal\t"+
				"tail_expected_head_available\ttail_expected_head_family_id\t"+
				"tail_expected_head_family_ordinal\thead_matches_tail_expected";
			// v7 adds explicit base/M90 measured margins and keeps TAILS-to-HEADS correspondence unavailable.
			static final String VERSION="#head_start_candidates\tversion=7";
		static final String FREE_END_VERSION="#head_start_candidates\tversion=8";
		static final String SHORT_VERSION="#head_start_candidates\tversion=9";
		static final String SHORT_FREE_END_VERSION="#head_start_candidates\tversion=10";
		static final String FREE_END_HEADER="\thead_free_end_measured\thead_free_end_start_offset"+
			"\thead_free_end_query_left\thead_free_end_query_right\thead_free_end_family_left"+
			"\thead_free_end_family_right\thead_free_end_raw_score\thead_free_end_self_score"+
			"\thead_free_end_ratio\thead_free_end_raw_score_gain";
		private static final class Worker implements GeneCaller.HeadStartCandidateObserver{
			Worker(final HeadStartDiagSink owner_, final int inputOrdinal_){
				owner=owner_;
				inputOrdinal=inputOrdinal_;
			}
			@Override
			public boolean needsFreeEndDiagnostics(){return owner.freeEnd;}
			@Override
			public boolean needsShortDiagnostics(){return owner.shortDiag;}
			@Override
			public void candidate(final GeneCaller.HeadStartCandidateEvent event){
				// Offline training capture keeps Float/Double.toString fidelity despite String allocation.
				bb.append(inputOrdinal).tab().append(event.contig).tab().append(event.strand)
					.tab().append(event.stopLeft).tab().append(event.startLeft)
					.tab().append(event.ordinal).tab().append(event.groupSize)
					.tab().append(event.start).tab().append(event.stop).tab().append(event.frame)
					.tab().append(event.startCodon).tab().append(event.stopCodon)
					.tab().append(event.startTruncated ? 1 : 0).tab().append(event.stopTruncated ? 1 : 0)
					.tab().append(event.realStop ? 1 : 0).tab().append(event.candidateAaLength)
					.tab().appendSlow(event.startScore).tab().appendSlow(event.stopScore)
					.tab().appendSlow(event.kmerScore).tab().appendSlow(event.avgKmerScore)
					.tab().appendSlow(event.nativeScore).tab().append((int)event.headState)
					.tab().append(event.headAvailable ? 1 : 0).tab().append(event.headAssigned ? 1 : 0)
					.tab().append(event.headFamilyId==null ? "." : event.headFamilyId)
					.tab().append(event.headTerminal==null ? "." : event.headTerminal)
					.tab().append(event.headLiveFamilyOrdinal).tab().append(event.headFamilyMembers)
					.tab().append(event.headIdentityMeasured ? 1 : 0)
					.tab().append(event.headBlosumMeasured ? 1 : 0)
					.tab().append(event.headAlignmentMarginMeasured ? 1 : 0)
					.tab().appendSlow(event.headIdentity).tab().appendSlow(event.headBlosum)
					.tab().appendSlow(event.headAlignmentMargin)
					.tab().append(event.headRawScore).tab().append(event.headDenominatorSelf)
					.tab().append(event.headQuerySpan).tab().append(event.headReferenceSpan)
					.tab().append(event.headLeftFreeGeometryAvailable ? 1 : 0)
					.tab().append(event.headLeftFreeQuerySkipped)
					.tab().append(event.headLeftFreeFamilySkipped)
					.tab().append(event.headLeftFreeScoreGainAvailable ? 1 : 0)
					.tab().append(event.headLeftFreeRawScoreGain)
					.tab().append(event.bestMeasuredHeadAvailable ? 1 : 0)
					.tab().append(event.bestMeasuredHeadFamilyId==null ? "." : event.bestMeasuredHeadFamilyId)
					.tab().append(event.bestMeasuredHeadLiveFamilyOrdinal)
					.tab().appendSlow(event.bestMeasuredHeadIdentity)
					.tab().appendSlow(event.bestMeasuredHeadBlosum)
					.tab().append(event.bestMeasuredHeadRawScore)
					.tab().append(event.bestMeasuredHeadAlignmentCallsThrough)
					.tab().append(event.runnerUpMeasuredHeadAvailable ? 1 : 0)
					.tab().append(event.runnerUpMeasuredHeadFamilyId==null ? "." : event.runnerUpMeasuredHeadFamilyId)
					.tab().append(event.runnerUpMeasuredHeadLiveFamilyOrdinal)
					.tab().appendSlow(event.runnerUpMeasuredHeadIdentity)
					.tab().appendSlow(event.runnerUpMeasuredHeadBlosum)
					.tab().append(event.runnerUpMeasuredHeadRawScore)
					.tab().append(event.runnerUpMeasuredHeadAlignmentCallsThrough)
					.tab().appendSlow(event.bestMeasuredHeadActiveMargin)
					.tab().appendSlow(event.bestMeasuredHeadActiveShortfall)
					.tab().appendSlow(event.runnerUpMeasuredHeadActiveMargin)
					.tab().appendSlow(event.runnerUpMeasuredHeadActiveShortfall)
					.tab().appendSlow(event.bestToRunnerUpHeadBlosumGap)
					.tab().appendSlow(event.bestToRunnerUpHeadIdentityGap)
					.tab().append(event.bestToRunnerUpHeadRawScoreGap)
					.tab().appendSlow(event.bestMeasuredHeadBaseMargin)
					.tab().appendSlow(event.bestMeasuredHeadBaseShortfall)
					.tab().append(event.bestMeasuredHeadM90GateAvailable ? 1 : 0)
					.tab().appendSlow(event.bestMeasuredHeadM90Margin)
					.tab().appendSlow(event.bestMeasuredHeadM90Shortfall)
					.tab().appendSlow(event.runnerUpMeasuredHeadBaseMargin)
					.tab().appendSlow(event.runnerUpMeasuredHeadBaseShortfall)
					.tab().append(event.runnerUpMeasuredHeadM90GateAvailable ? 1 : 0)
					.tab().appendSlow(event.runnerUpMeasuredHeadM90Margin)
					.tab().appendSlow(event.runnerUpMeasuredHeadM90Shortfall)
					.tab().append(event.stopAssignedHeadCount)
					.tab().append(event.stopSameHeadFamilyCount)
					.tab().append(event.stopMarginMeasuredCount)
					.tab().append(event.stopMarginRank)
					.tab().append(event.stopMarginRankTies)
						.tab().append(event.stopRatioMeasuredCount)
						.tab().append(event.stopRatioRank)
						.tab().append(event.stopRatioRankTies)
						.tab().append(event.tailFamilyAssigned ? 1 : 0)
						.tab().append(event.tailFamilyId==null ? "." : event.tailFamilyId)
						.tab().append(event.tailLiveFamilyOrdinal)
						.tab().append(event.tailExpectedHeadAvailable ? 1 : 0)
						.tab().append(event.tailExpectedHeadFamilyId==null ? "." : event.tailExpectedHeadFamilyId)
						.tab().append(event.tailExpectedHeadLiveFamilyOrdinal)
						.tab().append(event.headMatchesTailExpected);
				if(owner.freeEnd){
					bb.tab().append(event.headFreeEndMeasured ? 1 : 0)
						.tab().append(event.headFreeEndStartOffset)
						.tab().append(event.headFreeEndQueryLeft).tab().append(event.headFreeEndQueryRight)
						.tab().append(event.headFreeEndFamilyLeft).tab().append(event.headFreeEndFamilyRight)
						.tab().append(event.headFreeEndRawScore).tab().append(event.headFreeEndSelfScore)
						.tab().appendSlow(event.headFreeEndRatio).tab().append(event.headFreeEndRawScoreGain);
				}
				if(owner.shortDiag){
					(event.shortTail==null ? ShortTailObservation.UNKNOWN : event.shortTail).append(bb, event.startLeft);
				}
				bb.nl();
				if(bb.length()>=FLUSH_BYTES){flush();}
			}
			@Override
			public void candidate(final String contig, final int start, final int stop, final int strand,
					final int frame, final int startLeft, final int stopLeft, final int ordinal,
					final int groupSize, final int startCodon, final int stopCodon,
					final boolean startTruncated, final boolean stopTruncated, final boolean realStop,
					final int candidateAaLength, final float startScore, final float stopScore,
					final float kmerScore, final float avgKmerScore, final float nativeScore,
					final byte headState, final boolean headAvailable, final boolean headAssigned,
					final String headFamilyId, final String headTerminal, final int headLiveFamilyOrdinal,
					final long headFamilyMembers, final boolean headIdentityMeasured,
					final boolean headBlosumMeasured, final boolean headAlignmentMarginMeasured,
					final float headIdentity, final float headBlosum, final double headAlignmentMargin,
					final int headRawScore, final int headDenominatorSelf, final int headQuerySpan,
					final int headReferenceSpan, final boolean headLeftFreeGeometryAvailable,
					final int headLeftFreeQuerySkipped, final int headLeftFreeFamilySkipped,
					final boolean headLeftFreeScoreGainAvailable, final long headLeftFreeRawScoreGain){
				// Offline training capture keeps Float/Double.toString fidelity despite String allocation.
				bb.append(inputOrdinal).tab().append(contig).tab().append(strand).tab().append(stopLeft)
					.tab().append(startLeft).tab().append(ordinal).tab().append(groupSize)
					.tab().append(start).tab().append(stop).tab().append(frame)
					.tab().append(startCodon).tab().append(stopCodon)
					.tab().append(startTruncated ? 1 : 0).tab().append(stopTruncated ? 1 : 0)
					.tab().append(realStop ? 1 : 0).tab().append(candidateAaLength)
					.tab().appendSlow(startScore).tab().appendSlow(stopScore)
					.tab().appendSlow(kmerScore).tab().appendSlow(avgKmerScore)
					.tab().appendSlow(nativeScore).tab().append((int)headState)
					.tab().append(headAvailable ? 1 : 0).tab().append(headAssigned ? 1 : 0)
					.tab().append(headFamilyId==null ? "." : headFamilyId)
					.tab().append(headTerminal==null ? "." : headTerminal)
					.tab().append(headLiveFamilyOrdinal).tab().append(headFamilyMembers)
					.tab().append(headIdentityMeasured ? 1 : 0)
					.tab().append(headBlosumMeasured ? 1 : 0)
					.tab().append(headAlignmentMarginMeasured ? 1 : 0)
					.tab().appendSlow(headIdentity).tab().appendSlow(headBlosum)
					.tab().appendSlow(headAlignmentMargin)
					.tab().append(headRawScore).tab().append(headDenominatorSelf)
					.tab().append(headQuerySpan).tab().append(headReferenceSpan)
					.tab().append(headLeftFreeGeometryAvailable ? 1 : 0)
					.tab().append(headLeftFreeQuerySkipped)
					.tab().append(headLeftFreeFamilySkipped)
					.tab().append(headLeftFreeScoreGainAvailable ? 1 : 0)
					.tab().append(headLeftFreeRawScoreGain)
					.tab().append(0).tab().append('.').tab().append(-1).tab().append(0).tab().append(0)
					.tab().append(0).tab().append(0)
					.tab().append(0).tab().append('.').tab().append(-1).tab().append(0).tab().append(0)
					.tab().append(0).tab().append(0)
					.tab().append(0).tab().append(0).tab().append(0).tab().append(0)
					.tab().append(0).tab().append(0).tab().append(0)
					.tab().append(0).tab().append(0).tab().append(0).tab().append(0).tab().append(0)
					.tab().append(0).tab().append(0).tab().append(0).tab().append(0).tab().append(0)
					.tab().append(0).tab().append(0).tab().append(0).tab().append(-1).tab().append(0)
					.tab().append(0).tab().append(-1).tab().append(0)
						.tab().append(0).tab().append('.').tab().append(-1).tab().append(0)
						.tab().append('.').tab().append(-1).tab().append(-1);
				if(owner.freeEnd){
					// The legacy callback carries no free-end evidence; never infer it from local fields.
					for(int i=0; i<10; i++){bb.tab().append(0);}
				}
				if(owner.shortDiag){ShortTailObservation.UNKNOWN.append(bb, startLeft);}
				bb.nl();
				if(bb.length()>=FLUSH_BYTES){flush();}
			}
			void flush(){
				if(bb.length()>0){owner.flush(bb);}
			}
			private final HeadStartDiagSink owner;
			private final int inputOrdinal;
			private final ByteBuilder bb=new ByteBuilder(4096);
		}
	}

	/** Shared default-off R4 chooser diagnostic writer; one row per actual score call. */
	private static final class R4StartChoiceDiagSink{
		R4StartChoiceDiagSink(final ByteStreamWriter writer_){writer=writer_;}
		Worker worker(final int inputOrdinal){return new Worker(this, inputOrdinal);}
		synchronized void flush(final ByteBuilder bb){
			writer.print(bb);
			bb.clear();
		}

		private final ByteStreamWriter writer;
		static final int FLUSH_BYTES=32768;
		static final String VERSION="#r4_start_choices\tversion=1";
		static final String HEADER="input_ordinal\tcontig\tstrand\tstop_left\tgroup_size\tmode\tfallback\t"+
			"selected_native_ordinal\tselected_start_left\tselected_start\tselected_stop\tselected_frame\t"+
			"applied\tapplied_native_ordinal\tapplied_start_left\tapplied_start\tapplied_stop\tapplied_frame";
		private static final class Worker implements GeneCaller.HeadStartCandidateObserver{
			Worker(final R4StartChoiceDiagSink owner_, final int inputOrdinal_){
				owner=owner_;
				inputOrdinal=inputOrdinal_;
			}
			@Override
			public boolean needsHeadStartCandidateDiagnostics(){return false;}
			@Override
			public boolean needsR4StartChoiceDiagnostics(){return true;}
			@Override
			public void r4StartChoice(final GeneCaller.R4StartChoiceEvent event){
				bb.append(inputOrdinal).tab().append(event.contig).tab().append(event.strand)
					.tab().append(event.stopLeft).tab().append(event.groupSize).tab().append(event.mode)
					.tab().append(event.fallback ? 1 : 0)
					.tab().append(event.selectedNativeOrdinal).tab().append(event.selectedStartLeft)
					.tab().append(event.selectedStart).tab().append(event.selectedStop)
					.tab().append(event.selectedFrame)
					.tab().append(event.applied ? 1 : 0).tab().append(event.appliedNativeOrdinal)
					.tab().append(event.appliedStartLeft).tab().append(event.appliedStart)
					.tab().append(event.appliedStop).tab().append(event.appliedFrame).nl();
				if(bb.length()>=FLUSH_BYTES){flush();}
			}
			void flush(){
				if(bb.length()>0){owner.flush(bb);}
			}
			private final R4StartChoiceDiagSink owner;
			private final int inputOrdinal;
			private final ByteBuilder bb=new ByteBuilder(4096);
		}
	}

	private static final class HeadStartObserverSet implements GeneCaller.HeadStartCandidateObserver{
		static GeneCaller.HeadStartCandidateObserver make(
				final GeneCaller.HeadStartCandidateObserver headStartObserver,
				final GeneCaller.HeadStartCandidateObserver r4ChoiceObserver){
			if(headStartObserver==null){return r4ChoiceObserver;}
			if(r4ChoiceObserver==null){return headStartObserver;}
			return new HeadStartObserverSet(headStartObserver, r4ChoiceObserver);
		}
		private HeadStartObserverSet(final GeneCaller.HeadStartCandidateObserver headStartObserver_,
				final GeneCaller.HeadStartCandidateObserver r4ChoiceObserver_){
			headStartObserver=headStartObserver_;
			r4ChoiceObserver=r4ChoiceObserver_;
		}
		@Override
		public boolean needsFreeEndDiagnostics(){return headStartObserver.needsFreeEndDiagnostics();}
		@Override
		public boolean needsShortDiagnostics(){return headStartObserver.needsShortDiagnostics();}
		@Override
		public boolean needsHeadStartCandidateDiagnostics(){
			return headStartObserver.needsHeadStartCandidateDiagnostics();
		}
		@Override
		public boolean needsR4StartChoiceDiagnostics(){return true;}
		@Override
		public void candidate(final GeneCaller.HeadStartCandidateEvent event){
			headStartObserver.candidate(event);
		}
		@Override
		public void r4StartChoice(final GeneCaller.R4StartChoiceEvent event){
			r4ChoiceObserver.r4StartChoice(event);
		}
		private final GeneCaller.HeadStartCandidateObserver headStartObserver, r4ChoiceObserver;
	}

	/** Creates private native/RNA/family evaluators with identical policy on either pass.
	 * Only final callers publish CM diagnostics; training never writes selected-call output. */
	private GeneCaller configuredCaller(final GeneModel pgm, final double actualGenomeGc,
			final R4BStartResources.InputPriors r4StartPriors, final boolean finalPass){
		return configuredCaller(pgm, actualGenomeGc, r4StartPriors, finalPass, geneticCode);
	}

	private GeneCaller configuredCaller(final GeneModel pgm, final double actualGenomeGc,
			final R4BStartResources.InputPriors r4StartPriors, final boolean finalPass, final GeneticCode code){
		assert(pgm!=null && lengthE1Policy!=null) : "Both passes require the selected PGM and unchanged length policy";
		final GeneCaller caller=new GeneCaller(minLen, maxOverlapSameStrand, maxOverlapOppositeStrand,
				minStartScore, minStopScore, minKmerScore, minOrfScore, minAvgScore, pgm, code, lengthE1Policy);
		caller.setRnaAwareCdsStarts(rnaAwareCdsStarts);
		if(cobalaminDdlProfiles!=null){caller.setCobalaminDdl(cobalaminDdlProfiles, cobalaminDdlCap);}
		if(proteinReference!=null){caller.setProteinSupport(proteinReference);}
		if(stopTailReference!=null){caller.setStopTailSupport(stopTailReference);}
		if(tailCascadeReference!=null){
			if(tailCascadeFormula!=null){
				caller.setTailCascadeFormulaSupport(tailCascadeReference,tailCascadeFormula,
				tailCascadeProtect,tailCascadePin,tailCascadeStructural,tailRawScoreI0Override);
			}else if(tailCascadeInformationMode){
				caller.setTailCascadeInformationSupport(tailCascadeReference,tailCascadeBonus,
				tailCascadeProtect,tailCascadePin,tailCascadeStructural);
			}else if(tailCascadeStructural){
				caller.setTailCascadeSupportStructural(tailCascadeReference, tailCascadeBonus,
				tailCascadeProtect, tailCascadePin, tailCascadeMarginMode);
			}else{
				caller.setTailCascadeSupport(tailCascadeReference, tailCascadeBonus,
				tailCascadeProtect, tailCascadePin, tailCascadeMarginMode);
			}
			caller.setTailCascadeOppositePenalty(tailCascadeOppositePenalty);
			if(headCascadeReference!=null){
				caller.setHeadCascadeSupport(headCascadeReference, headCascadeBonus,
				headCascadeCombinedScale, headCascadePin, headScoreMode, headCascadeFloor);
				caller.setHeadStartPower(headStartOffset, headStartMarginPower, headStartScorePower, headStartScale);
				caller.setHeadSuppressionMode(headSuppressionMode);
				caller.setTailExpectedHeadMap(tailExpectedHeadMap);
			}
			if(r4StartChooser!=null){
				caller.setR4StartChooser(r4StartChooser, actualGenomeGc);
				caller.setR4KeepNativeStart(r4KeepNativeStart);
				caller.setR4StartPriors(r4StartPriors);
			}
		}
		if(cmLibrary!=null){caller.cmVerifier=new CmRnaVerifier(cmLibrary,
			finalPass ? cmDiagBsw : null, finalPass ? cmPlacementBsw : null);}
		return caller;
	}

	/** Private caller/model state with shared output channels. A family worker owns
	 * one whole genome through refinement; ordinary workers retain shared CRIS input. */
	private class ProcessThread extends Thread {
		
		//Constructor
		/**
		 * Constructs ProcessThread with shared I/O streams and gene model.
		 * Initializes GeneCaller with configured scoring parameters and creates
		 * thread-local gene length histogram if enabled.
		 *
		 * @param cris_ Shared input stream for sequences
		 * @param bsw_ Shared output writer for GFF annotations
		 * @param rosAmino_ Output stream for amino acid sequences
		 * @param ros16S_ Output stream for 16S rRNA sequences
		 * @param ros18S_ Output stream for 18S rRNA sequences
		 * @param pgm_ Gene model for predictions
		 * @param tid_ Thread identifier
		 */
		ProcessThread(final ConcurrentReadInputStream cris_, final ByteStreamWriter bsw_,
				ConcurrentReadOutputStream rosAmino_, ConcurrentReadOutputStream ros16S_,
				ConcurrentReadOutputStream ros18S_, ConcurrentReadOutputStream rosIts_,
				GeneModel pgm_, final int tid_, RefinementAttemptSink attemptSink_,
				final int inputOrdinal_, NcrnaStageDiagSink ncrnaDiagSink_,
				NcrnaVoteDiagSink ncrnaVoteDiagSink_, final double actualGenomeGc_,
				final R4BStartResources.InputPriors r4StartPriors_, final long outputListOffset_){
			cris=cris_;
			bsw=bsw_;
			rosAmino=rosAmino_;
			ros16S=ros16S_;
			ros18S=ros18S_;
			rosIts=rosIts_;
			pgm=pgm_;
			outputListOffset=outputListOffset_;
			tid=tid_;
			geneHistT=(geneHistBins>1 ? new long[geneHistBins] : null);
			headStartDiagWorker=headStartDiagSink==null ? null : headStartDiagSink.worker(inputOrdinal_);
			r4StartChoiceDiagWorker=r4StartChoiceDiagSink==null ? null : r4StartChoiceDiagSink.worker(inputOrdinal_);
			attemptSink=attemptSink_;
			ncrnaDiagSink=ncrnaDiagSink_;
			ncrnaVoteDiagSink=ncrnaVoteDiagSink_;
			inputOrdinal=inputOrdinal_;
			r4Priors=r4StartPriors_;
			if(!familyTwoPass()){
				caller=configuredCaller(pgm, actualGenomeGc_, r4Priors, true);
				attachCallerDiagnostics();
			}
		}

		/** Attach output observers only after the final model and worker evaluator exist. */
		private void attachCallerDiagnostics(){
			assert(caller!=null) : "Final-call observers must never attach to an absent or training evaluator";
			caller.setAttemptSink(attemptSink);
			caller.setHeadStartCandidateObserver(
				HeadStartObserverSet.make(headStartDiagWorker, r4StartChoiceDiagWorker));
			assert(caller.startLimit()==GeneCaller.breakLimit) : "Worker candidate cap must match the run's reported cap";
			caller.proteinFateSink=proteinFateSink;
			caller.setNcrnaDiagSink(ncrnaDiagSink);
			caller.setNcrnaVoteDiagSink(ncrnaVoteDiagSink);
		}

		//Called by start()
		@Override
		public void run(){
			try{
				if(cost==null){try{runInner();}finally{flushHeadStartDiag();} return;}
				cost.start();
				try{runInner();}finally{flushHeadStartDiag(); cost.stop(success);}
			}catch(OutOfMemoryError e){
				// Free emergency memory before formatting the original OOM and heap guidance.
				KillSwitch.memKill(e);
				throw e;
			}catch(Throwable e){
				// A worker failure must not strand a reader or output writer after main exits.
				e.printStackTrace(outstream);
				KillSwitch.kill("CallGenes worker failed: "+e);
				throw new IllegalStateException(e);
			}
		}
		private void flushHeadStartDiag(){
			if(headStartDiagWorker!=null){headStartDiagWorker.flush();}
			if(r4StartChoiceDiagWorker!=null){r4StartChoiceDiagWorker.flush();}
		}
		private void runInner(){
			//Do anything necessary prior to processing
			if(fileOutput!=null){
				try{
					processInner();
					if(ReadWrite.closeStream(cris)){throw new IllegalStateException("Input read failed in "+getName());}
					success=true;fileOutput.finish();
				}catch(Throwable failure){
					// Publish the actual worker cause before the coordinator halts the
					// process; its generic queue-failure message otherwise hides it.
					failure.printStackTrace(outstream);
					fileOutput.fail(failure);
				}
				return;
			}
			
			//Process the reads
			processInner();
			
			//Do anything necessary after processing
			
			//Indicate successful exit status
			success=true;
		}
		
		/** Iterate through the reads */
		void processInner(){
			if(familyTwoPass()){
				processFamilyGenome();
				return;
			}
			// Generic CRIS.fname() combines both producers (including ",null" for
			// an unpaired input). Bind the original native FileJob path instead.
			if(boundaryTraceWriter!=null && cris.paired()){
				throw new IllegalArgumentException("Boundary tracing requires unpaired assembly contigs");
			}
			if(iterationFactory!=null){iteration=iterationFactory.create(inputName, caller, pgm);}
			
			//Grab the first ListNum of reads
			ListNum<Read> ln=cris.nextList();

			//Check to ensure pairing is as expected
			if(ln!=null && !ln.isEmpty()){
				Read r=ln.get(0);
//				assert(ffin1.samOrBam() || (r.mate!=null)==cris.paired()); //Disabled due to non-static access
			}

			//As long as there is a nonempty read list...
			while(ln!=null && ln.size()>0){
//				if(verbose){outstream.println("Fetched "+reads.size()+" reads.");} //Disabled due to non-static access
				
				processList(ln);

				//Fetch a new list
				ln=cris.nextList();
			}

			//Notify the input stream that the final list was used
			if(ln!=null){
				cris.returnList(ln.id, ln.list==null || ln.list.isEmpty());
			}
			if(iteration!=null){iteration.finish();}
		}

		/** Read once and retain one whole genome through own-policy training and final output.
		 * Serial inputs and prepared-file workers use this same path and output machinery. */
		private void processFamilyGenome(){
			assert(iteration==null && iterationFactory==null && inputName!=null)
				: "Family refinement requires exclusive whole-file ownership, not an external iteration policy";
			if(cris.paired()){
				throw new IllegalArgumentException("Family passes=2 requires unpaired assembly contigs: "+inputName);
			}
			final ArrayList<Read> reads=new ArrayList<Read>();
			ListNum<Read> batch=cris.nextList();
			while(batch!=null && !batch.isEmpty()){
				reads.addAll(batch.list);
				cris.returnList(batch);
				batch=cris.nextList();
			}
			if(batch!=null){cris.returnList(batch.id, true);}
			if(cris.errorState()){
				throw new IllegalStateException("Input read failed before family training: "+inputName);
			}
			try(FamilyGenome prepared=prepareFamilyGenome(inputName, reads, pgm, r4Priors)){
				familyGenome=prepared;
				pgm=prepared.model;
				caller=prepared.caller();
				attachCallerDiagnostics();
				if(boundaryTraceWriter!=null){caller.setBoundaryTrace(boundaryTraceWriter.worker(inputOrdinal, tid));}
				for(int i=0; i<prepared.size(); i++){
					familyContigIndex=i;
					final ArrayList<Read> contig=new ArrayList<Read>(1);
					contig.add(prepared.read(i));
					processList(new ListNum<Read>(contig, i));
					prepared.release(i);
				}
			}finally{familyGenome=null;}
		}
		
		/**
		 * Processes single list of reads through gene calling pipeline.
		 * Handles read merging/error correction if enabled, calls genes for each read,
		 * and writes results to appropriate output streams with proper ordering.
		 * @param ln ListNum containing reads to process
		 */
		void processList(ListNum<Read> ln){
			//Grab the actual read list from the ListNum
			final ArrayList<Read> reads=ln.list;

//			System.err.println(reads.size());
			
			ArrayList<Orf> orfList=new ArrayList<Orf>();
			ArrayList<RrnaItsDeriver.Derived> itsListAll=new ArrayList<RrnaItsDeriver.Derived>();
			ArrayList<Read> aminoList=(rosAmino==null ? null : new ArrayList<Read>());
			
			//Loop through each read in the list
			for(int idx=0; idx<reads.size(); idx++){
				Read r1=reads.get(idx);
				Read r2=r1.mate;
				
				//Validate reads in worker threads
				if(!r1.validated()){r1.validate(true);}
				if(r2!=null && !r2.validated()){r2.validate(true);}

				//Track the initial length for statistics
				final int initialLength1=r1.length();
				final int initialLength2=r1.mateLength();

				//Increment counters
				readsInT+=r1.pairCount();
				basesInT+=initialLength1+initialLength2;
				
				if(r2!=null){
					if(merge){
						final int insert=BBMerge.findOverlapStrict(r1, r2, false);
						if(insert>0){
							r2.reverseComplementFast();
							r1=r1.joinRead(insert);
							r2=null;
						}
					}else if(ecco){
						BBMerge.findOverlapStrict(r1, r2, true);
					}
				}
				
				{
					//Reads are processed in this block.
					{
						ArrayList<RrnaItsDeriver.Derived> itsList=new ArrayList<RrnaItsDeriver.Derived>();
						ArrayList<Orf> list=processRead(r1, itsList, aminoList);
						if(list!=null){orfList.addAll(list);}
						itsListAll.addAll(itsList);
					}
					if(r2!=null){
						ArrayList<RrnaItsDeriver.Derived> itsList=new ArrayList<RrnaItsDeriver.Derived>();
						ArrayList<Orf> list=processRead(r2, itsList, aminoList);
						if(list!=null){orfList.addAll(list);}
						itsListAll.addAll(itsList);
					}
				}
			}
			
			genesOutT+=orfList.size();
			ByteBuilder bb=new ByteBuilder();
			
			if(fileOutput!=null){
				if(bsw!=null){
					for(Orf orf:orfList){orf.appendGff(bb);bb.nl();}
					for(RrnaItsDeriver.Derived d:itsListAll){d.appendGff(bb);bb.nl();}
					bytesOutT+=bb.length();fileOutput.gff(bb);
				}
			}else if(bsw!=null){
				if(bsw.ordered){
					for(Orf orf : orfList){
						orf.appendGff(bb);
						bb.nl();
					}
					for(RrnaItsDeriver.Derived d : itsListAll){d.appendGff(bb); bb.nl();}
					assert(ln.id>=0 && ln.id<=Long.MAX_VALUE-outputListOffset)
						:"Local CRIS IDs plus the completed-file offset must fit the shared ordered GFF writer's ID space";
					bsw.add(bb, outputListOffset+ln.id);
					bytesOutT+=bb.length();
				}else{
					for(Orf orf : orfList){
						orf.appendGff(bb);
						bb.nl();
//						if(bb.length()>=32000){
//							bytesOutT+=bb.length();
//							bsw.addJob(bb);
//							bb=new ByteBuilder();
//						}
					}
					for(RrnaItsDeriver.Derived d : itsListAll){d.appendGff(bb); bb.nl();}
					if(bb.length()>0){
						bsw.addJob(bb);
						bytesOutT+=bb.length();
					}
				}
			}

			if(rosAmino!=null){
				if(fileOutput==null){
					assert(ln.id>=0 && ln.id<=Long.MAX_VALUE-outputListOffset)
						:"Local CRIS IDs plus the completed-file offset must fit the shared ordered amino writer's ID space";
					rosAmino.add(aminoList, outputListOffset+ln.id);
				}else{
					fileOutput.reads(1, aminoList);
				}
			}

			//Notify the input stream that the list was used
			listsProcessedT++;
			lastListIdT=Tools.max(lastListIdT,ln.id);
			if(familyGenome==null){cris.returnList(ln);}
//			if(verbose){outstream.println("Returned a list.");} //Disabled due to non-static access
		}
		
		/**
		 * Calls genes for one read and appends side outputs owned by this read.
		 * @param r Read to process
		 * @param itsOut Derived ITS products from this read
		 * @param aminoOut Per-batch amino output accumulator, or null
		 * @return Called genes for this read, or null
		 */
		ArrayList<Orf> processRead(final Read r, ArrayList<RrnaItsDeriver.Derived> itsOut, ArrayList<Read> aminoOut){
			if(timeline==null){return processReadInner(r, itsOut, aminoOut);}
			timeline.enter();
			boolean completed=false;
			try{
				final ArrayList<Orf> result=processReadInner(r, itsOut, aminoOut);
				completed=true;
				return result;
			}finally{timeline.leave(completed);}
		}

		private ArrayList<Orf> processReadInner(final Read r,
				ArrayList<RrnaItsDeriver.Derived> itsOut, ArrayList<Read> aminoOut){
			if(cost==null){return processReadBody(r, itsOut, aminoOut);}
			final long begin=cost.beginCalling();
			try{return processReadBody(r, itsOut, aminoOut);}finally{cost.endCalling(begin);}
		}
		private ArrayList<Orf> processReadBody(final Read r,
				ArrayList<RrnaItsDeriver.Derived> itsOut, ArrayList<Read> aminoOut){
			if(boundaryTraceWriter!=null && iteration!=null
				&& !(ncrnaBoundaryInvocationsOnly && iterationFactory.supportsBoundaryInvocations())){
				throw new IllegalArgumentException("Boundary tracing requires a single native call with invocation-only observation");
			}
			emittedSequences=0;
			ArrayList<Orf> list=familyGenome!=null ? familyGenome.call(familyContigIndex)
				: iteration==null ? caller.callGenes(r, pgm, true) : iteration.call(r);
			if((proteinReference!=null || stopTailReference!=null) && list!=null){for(Orf orf : list){if(orf.proteinBonus>0){
					proteinSelectedT++; if(orf.proteinOnlyCandidate){proteinRescuedSelectedT++;}
				}}}
			if(callIts){deriveIts(r, list, itsOut);}
			
			if(geneHistT!=null && list!=null){
				for(Orf o : list){
					int bin=Tools.min(geneHistT.length-1, o.length()/geneHistDiv);
					geneHistT[bin]++;
				}
			}
			
			//[prok/CallGenes#002] RNA sequence streams still add sparsely by
			//r.numericID and can leave ordered-output gaps; amino output is
			//emitted once per dense CRIS batch in processList.
			if(ros16S!=null){
				if(list!=null && !list.isEmpty()){
//					System.err.println("Looking for 16S.");
					ArrayList<Read> ssu=fetchType(r, list, r16S);
					if(ssu!=null && !ssu.isEmpty()){
//						System.err.println("Found "+ssu.size()+" 16S.");
						emitSequences(2, ros16S, ssu, r.numericID);
					}
				}
			}
			if(ros18S!=null){
				if(list!=null && !list.isEmpty()){
					ArrayList<Read> ssu=fetchType(r, list, r18S);
					if(ssu!=null && !ssu.isEmpty()){emitSequences(3, ros18S, ssu, r.numericID);}
				}
			}
			if(aminoOut!=null){appendAmino(r, list, aminoOut);}
			
			if(fileOutput!=null || familyGenome!=null){
				if(ros16S!=null && (emittedSequences&4)==0){emitSequences(2, ros16S, null, r.numericID);}
				if(ros18S!=null && (emittedSequences&8)==0){emitSequences(3, ros18S, null, r.numericID);}
				if(rosIts!=null && (emittedSequences&16)==0){emitSequences(4, rosIts, null, r.numericID);}
			}
			return list;
		}

		private void emitSequences(int channel, ConcurrentReadOutputStream output, ArrayList<Read> reads, long id){
			assert(output!=null) : "Only selected sequence outputs may enqueue a chunk";
			if(fileOutput==null){
				output.add(reads==null ? new ArrayList<Read>(0) : reads,
					familyGenome==null ? id : outputListOffset+familyContigIndex);
			}else{fileOutput.reads(channel, reads);}
			emittedSequences|=1<<channel;
		}

		/** Appends this read's current amino-output products without changing
		 * translate/retranslate/recode contents or per-read side effects. */
		private void appendAmino(final Read r, final ArrayList<Orf> list, final ArrayList<Read> out){
			assert(out!=null && (mode==TRANSLATE || mode==RETRANSLATE || mode==RECODE))
				: "appendAmino requires a nonnull batch accumulator and amino output mode: out="+out+", mode="+mode;
			if(list==null || list.isEmpty()){return;}
			if(mode==TRANSLATE){
				ArrayList<Read> prots=translate(r, list, geneticCode);
				if(prots!=null){out.addAll(prots);}
			}else if(mode==RETRANSLATE) {
				ArrayList<Read> prots=translate(r, list);
				ArrayList<Read> ret=detranslate(prots);
				if(ret!=null){out.addAll(ret);}
			}else if(mode==RECODE) {
				Read recoded=recode(r, list);
				r.mate=null;
				out.add(recoded);
			}else{
				assert(false) : mode;
			}
		}

		/** Derives ITS products from this read's accepted legacy 18S and generic ncRNA anchors.
		 * The helper receives one strand group at a time; its Derived sequence is already in
		 * transcript orientation and is therefore written directly to rosIts. */
		private void deriveIts(final Read r, final ArrayList<Orf> list, final ArrayList<RrnaItsDeriver.Derived> out){
			out.addAll(deriveItsCore(r, list));
			if(rosIts!=null){
				ArrayList<Read> reads=new ArrayList<Read>(out.size());
				for(RrnaItsDeriver.Derived d : out){reads.add(d.toRead());}
				emitSequences(4, rosIts, reads, r.numericID);
			}
		}
		
		/** Number of reads processed by this thread, counting both mates. */
		protected long readsInT=0;
		private long listsProcessedT=0,lastListIdT=-1;
		private final long outputListOffset;
		/** Number of bases processed by this thread */
		protected long basesInT=0;
		
		/** Number of genes called by this thread */
		protected long genesOutT=0;
		private long proteinSelectedT=0;
		private long proteinRescuedSelectedT=0;
		/** Number of bytes written by this thread */
		protected long bytesOutT=0;
		
		/** Thread-local gene length histogram array */
		final long[] geneHistT;

		/** Output stream for amino acid sequences */
		protected ConcurrentReadOutputStream rosAmino;
		/** Output stream for 16S rRNA sequences */
		protected ConcurrentReadOutputStream ros16S;
		/** Output stream for 18S rRNA sequences */
		protected ConcurrentReadOutputStream ros18S;
		/** Ordered output stream for derived ITS sequences */
		protected ConcurrentReadOutputStream rosIts;
		
		/** True only if this thread has completed successfully */
		boolean success=false;
		
		/** Shared input stream */
		private final ConcurrentReadInputStream cris;
		/** Shared output stream */
		private final ByteStreamWriter bsw;
		/** Gene Model for annotation (not really needed) */
		private GeneModel pgm;
		/** Gene Caller for annotation */
		GeneCaller caller;
		private FamilyGenome familyGenome;
		private int familyContigIndex;
		private final int inputOrdinal;
		private final R4BStartResources.InputPriors r4Priors;
		private final RefinementAttemptSink attemptSink;
		private final NcrnaStageDiagSink ncrnaDiagSink;
		private final NcrnaVoteDiagSink ncrnaVoteDiagSink;
		private final HeadStartDiagSink.Worker headStartDiagWorker;
		private final R4StartChoiceDiagSink.Worker r4StartChoiceDiagWorker;
		private CallGenesIteration.Worker iteration;
		private String inputName;
		/** Thread ID */
		final int tid;
		CallGenesFileOutput fileOutput;
		CallGenesFileCost.Worker cost;
		private int emittedSequences;
	}
	
	/**
	 * Extracts sequences of specified gene type from ORF list.
	 * Processes both strands of the read, reverse complementing as needed.
	 *
	 * @param r Source read containing sequence data
	 * @param list List of ORFs to search
	 * @param type Gene type constant (r16S, r18S, tRNA, etc.)
	 * @return List of Read objects containing extracted sequences of specified type
	 */
	public static ArrayList<Read> fetchType(final Read r, final ArrayList<Orf> list, int type){
		if(list==null || list.isEmpty()){return null;}
		ArrayList<Read> ret=new ArrayList<Read>(list.size());
		for(int strand=0; strand<2; strand++){
			for(Orf orf : list){
				if(orf.strand==strand && orf.type==type){
					Read sequence=fetch(orf, r.bases, r.id);
					ret.add(sequence);
				}
			}
			r.reverseComplement();
		}
		return (ret.size()>0 ? ret : null);
	}
	
	/**
	 * Translates coding sequences (CDS) from ORF list to amino acids.
	 * Processes both strands and creates Read objects with amino acid sequences.
	 *
	 * @param r Source read containing nucleotide sequence
	 * @param list List of ORFs to translate
	 * @return List of Read objects containing amino acid translations
	 */
	public static ArrayList<Read> translate(final Read r, final ArrayList<Orf> list){
		return translate(r, list, null);
	}

	/** Translates CDSs with explicit boundary provenance; null retains historical output bytes. */
	public static ArrayList<Read> translate(final Read r, final ArrayList<Orf> list, final GeneticCode code){
		if(list==null || list.isEmpty()){return null;}
		ArrayList<Read> prots=new ArrayList<Read>(list.size());
		boolean reversed=false;
		try{
			for(int strand=0; strand<2; strand++){
				for(Orf orf : list){
					if(orf.strand==strand && orf.type==CDS){
						Read aa=translate(orf, r.bases, r.id, code);
						prots.add(aa);
					}
				}
				r.reverseComplement();
				reversed=!reversed;
			}
		}finally{if(reversed){r.reverseComplement();}}
		return prots.isEmpty() ? null : prots;
	}
	
	/**
	 * Recodes CDS regions in sequence using canonical codons.
	 * Replaces existing codons with canonical versions while preserving amino acids.
	 *
	 * @param r Read to recode in-place
	 * @param list List of ORFs defining coding regions
	 * @return Original read with recoded CDS regions
	 */
	public static Read recode(final Read r, final ArrayList<Orf> list){
		if(list==null || list.isEmpty()){return r;}
		for(int strand=0; strand<2; strand++){
			for(Orf orf : list){
				if(orf.strand==strand && orf.type==CDS){
					recode(orf, r.bases);
				}
			}
			r.reverseComplement();
		}
		return r;
	}
	
	/**
	 * Converts amino acid sequences back to nucleotide sequences using canonical codons.
	 * Each amino acid is replaced with its corresponding canonical codon triplet.
	 * @param prots List of protein (amino acid) sequences
	 * @return List of nucleotide sequences using canonical codons
	 */
	public static ArrayList<Read> detranslate(final ArrayList<Read> prots){
		if(prots==null || prots.isEmpty()){return null;}
		ArrayList<Read> nucs=new ArrayList<Read>(prots.size());
		//TODO: Probable bug - proteins are already oriented by translate(); this loop
		//does not use strand and detranslates every protein twice. RETRANSLATE in
		//ProcessThread.processRead reaches this path. Kept unchanged in the metrics repair.
		for(int strand=0; strand<2; strand++){
			for(Read prot : prots){
				Read nuc=detranslate(prot);
				nucs.add(nuc);
			}
		}
		return nucs;
	}
	
	/**
	 * Translates single ORF to amino acid sequence.
	 * Handles strand orientation and creates Read with appropriate metadata.
	 *
	 * @param orf ORF defining coding region boundaries
	 * @param bases Source nucleotide sequence
	 * @param id Base identifier for naming translated sequence
	 * @return Read containing amino acid translation with coordinate metadata
	 */
	public static Read translate(Orf orf, byte[] bases, String id){
		return translate(orf, bases, id, null);
	}

	/** Bases must already be in biological orientation, as in translate(Read,list).
	 * Explicit codes omit real stops only and retain complete codons at truncated ends. */
	public static Read translate(Orf orf, byte[] bases, String id, GeneticCode code){
//		assert(orf.length()%3==0) : orf.length(); //Happens sometimes on genes that go off the end, perhaps
		if(orf.strand==1){orf.flip();}
		final byte[] acids;
		try{
			//TODO: Legacy translation drops the terminal codon even for stopTruncated
			//CDSs, where the last complete codon is sense. The caller-end coordinate
			//repair does not change this separate protein-output policy; explicit codes
			//below already retain terminal sense codons using boundary provenance.
			if(code==null){acids=AminoAcid.toAAs(bases, orf.start, orf.stop);}
			else{
				int count=orf.length()/3;
				if(!orf.stopTruncated && count>0){
					final int last=GeneticCode.codon(bases, orf.start+3*(count-1));
					if(!code.isStop(last)){
						throw new IllegalArgumentException("Complete CDS stop is not a stop under code "
							+code.id()+": "+orf);
					}
					count--;
				}
				acids=new byte[count];
				for(int i=0; i<count; i++){
					acids[i]=code.translateCodon(GeneticCode.codon(bases, orf.start+3*i), i==0 && !orf.startTruncated);
				}
			}
		}finally{if(orf.strand==1){orf.flip();}}
		Read r=new Read(acids, null, id+"\t"+(Shared.strandCodes[orf.strand]+"\t"+orf.start+"-"+orf.stop), 0, Read.AAMASK);
//		assert((r.length()+1)*3==orf.length());
		return r;
	}
	
	/**
	 * Extracts nucleotide sequences for all CDS ORFs from both strands.
	 * Creates Read objects containing the raw nucleotide sequences of coding regions.
	 *
	 * @param r Source read containing sequence data
	 * @param list List of ORFs to extract
	 * @return List of Read objects containing CDS nucleotide sequences
	 */
	public static ArrayList<Read> fetch(final Read r, final ArrayList<Orf> list){
		if(list==null || list.isEmpty()){return null;}
		ArrayList<Read> genes=new ArrayList<Read>(list.size());
		for(int strand=0; strand<2; strand++){
			for(Orf orf : list){
				if(orf.strand==strand && orf.type==CDS){
					Read gene=fetch(orf, r.bases, r.id);
					genes.add(gene);
				}
			}
			r.reverseComplement();
		}
		return genes.isEmpty() ? null : genes;
	}
	
	/**
	 * Extracts nucleotide sequence for single ORF from Read.
	 * Handles reverse complement if needed and validates coordinate bounds.
	 *
	 * @param orf ORF defining sequence boundaries
	 * @param source Source Read containing sequence data
	 * @return Read containing extracted sequence with coordinate metadata
	 */
	public static Read fetch(Orf orf, Read source){
		assert(orf.start>=0 && orf.stop<source.length() && orf.length()>0) : 
			source.length()+"\n"+orf.length()+"\n"+orf;
		if(orf.strand==1){source.reverseComplement();}
		Read r=fetch(orf, source.bases, source.id);
		if(orf.strand==1){source.reverseComplement();}
		return r;
	}
	
	/**
	 * Extracts nucleotide sequence for single ORF from byte array.
	 * Creates new Read with subsequence and coordinate annotations.
	 *
	 * @param orf ORF defining sequence boundaries and strand
	 * @param bases Source nucleotide sequence array
	 * @param id Base identifier for naming extracted sequence
	 * @return Read containing extracted sequence with metadata
	 */
	public static Read fetch(Orf orf, byte[] bases, String id){
		assert(orf.start>=0 && orf.stop<bases.length) : bases.length+"\n"+orf;
		if(orf.strand==1){orf.flip();}
		byte[] sub=Arrays.copyOfRange(bases, orf.start, orf.stop+1);
		if(orf.strand==1){orf.flip();}
		Read r=new Read(sub, null, id+"\t"+(Shared.strandCodes[orf.strand]+"\t"+orf.start+"-"+orf.stop), 0, 0);
		assert(r.length()==orf.length()) : r.length()+", "+orf.length();
		return r;
	}
	
	/**
	 * Recodes ORF region in nucleotide array using canonical codons.
	 * Translates to amino acids then back to canonical codon sequences in-place.
	 * @param orf ORF defining coding region to recode
	 * @param bases Nucleotide array to modify in-place
	 */
	public static void recode(Orf orf, byte[] bases){
		if(orf.strand==1){orf.flip();}
		byte[] acids=AminoAcid.toAAs(bases, orf.start, orf.stop);
		for(int apos=0, bpos=orf.start; apos<acids.length; apos++){
			byte aa=acids[apos];
			int number=AminoAcid.acidToNumber[aa];
			String codon=(number>=0 ? AminoAcid.canonicalCodons[number] : "NNN");
			for(int i=0; i<3; i++, bpos++) {
				bases[bpos]=(byte)codon.charAt(i);
			}
		}
		if(orf.strand==1){orf.flip();}
	}
	
	/**
	 * Converts amino acid sequence to nucleotide sequence using canonical codons.
	 * Each amino acid becomes a three-nucleotide canonical codon sequence.
	 * @param prot Read containing amino acid sequence
	 * @return Read containing equivalent nucleotide sequence
	 */
	public static Read detranslate(Read prot){
		ByteBuilder bb=new ByteBuilder(prot.length()*3);
		for(byte aa : prot.bases){
			int number=AminoAcid.acidToNumber[aa];
			String codon=(number>=0 ? AminoAcid.canonicalCodons[number] : "NNN");
			bb.append(codon);
		}
		Read r=new Read(bb.array, null, prot.id, prot.numericID, 0);
		return r;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Factory method for creating GeneCaller with current static parameters.
	 * Uses configured scoring thresholds and overlap limits.
	 * @param pgm Gene model for probability calculations
	 * @return Configured GeneCaller instance
	 */
	public static GeneCaller makeGeneCaller(GeneModel pgm){
		return makeGeneCaller(pgm, null);
	}

	/** Creates an independent caller with explicit codon assignments and unchanged scoring thresholds. */
	public static GeneCaller makeGeneCaller(GeneModel pgm, GeneticCode code){
		return makeGeneCaller(pgm, code, LengthE1Policy.OFF);
	}

	/** Replay and ordinary workers share explicit immutable policy plumbing; no global per-candidate state. */
	public static GeneCaller makeGeneCaller(GeneModel pgm, GeneticCode code, LengthE1Policy lengthPolicy){
		GeneCaller caller=new GeneCaller(minLen, maxOverlapSameStrand, maxOverlapOppositeStrand,
				minStartScore, minStopScore, minKmerScore, minOrfScore, minAvgScore, pgm, code, lengthPolicy);
		return caller;
	}

	/** The parser freezes this policy before any worker or replay callback starts. */
	public LengthE1Policy lengthE1Policy(){return lengthE1Policy;}

	public static GeneCaller makeGeneCallerForPhylum(String phylum){
		GeneModel pgm=getPhylumPGM(phylum);
		return makeGeneCaller(pgm);
	}

	public static synchronized GeneModel getPhylumPGM(String phylum){
		if(defaultPGM==null){
			defaultPGM=GeneModelParser.loadModel(Data.findPath("?model.pgm"));
		}
		if(phylum==null){return defaultPGM;}
		GeneModel cached=pgmCache.get(phylum);
		if(cached!=null){return cached;}
		String path=Data.findPath("?pgm_"+phylum+".pgm", false);
		if(path!=null && new java.io.File(path).exists()){
			GeneModel pgm=GeneModelParser.loadModel(path);
			pgmCache.put(phylum, pgm);
			return pgm;
		}
		pgmCache.put(phylum, defaultPGM);
		return defaultPGM;
	}

	private static final java.util.HashMap<String, GeneModel> pgmCache=new java.util.HashMap<>();
	private static GeneModel defaultPGM;

	public static synchronized void loadTrnaResources(){
		if(GeneCaller.trnaLibrary!=null){return;}
		final NcrnaFamilyLoader.Options options=new NcrnaFamilyLoader.Options();
		options.endpoints=false;options.seedK=ProkObject.kLongTRna;options.seeds=ProkObject.loadtRNAkmers;
		// The independent verifier owns its runtime controls; this factory only supplies data.
		// Generic score validation must not reject existing tRNA settings such as idpass=1.01.
		final NcrnaFamily family=NcrnaFamilyLoader.load("tRNA", options, new FamilyResourceResolver());
		// Publish only after the complete default core validates. Explicit libraries bypass this factory.
		if(family.kmerSet!=null){ProkObject.cacheTrnaKmers(family.kmerSet, family.kLong);}
		GeneCaller.trnaModels=family.models;GeneCaller.trnaModelNames=family.modelNames;
		GeneCaller.trnaKeyBounds=family.keyBounds;
		GeneCaller.trnaLibrary=family.library;
	}

	/**
	 * Loads the generic ncRNA family bundles (RNase P, SRP small/large, and the
	 * separately gated experimental tmRNA family) into
	 * GeneCaller.ncrnaFamilies, one entry per family. Forward-ported from Noire's
	 * ncRNA-family-loading tree (2026-08-28, C3 merge) -- see that tree's original
	 * javadoc for the resource-naming rationale (hardcoded for now; srp_small/srp_large
	 * share one kmer set but have separate consensus libraries). ONE difference from
	 * Noire's original: the call site (in parse(), above) is now gated behind
	 * NCRNA_FAMILIES_ENABLED (Gate A) instead of unconditional -- Brian shipped ncRNAs
	 * OFF by default (Citan's explicit requirement), so this method itself stays
	 * callable directly (e.g. by NcrnaBoundaryVectorGen's training-vector generator, or
	 * eval scripts) but production callgenes invocations only reach it when ncrna=t.
	 * Idempotent via GeneCaller.ncrnaFamilies being non-empty.
	 *
	 * <p>C3 ADDITION (G11, 2026-08-28): each family also attempts to lazy-load its own
	 * boundary-precision-NN resources (net + start/stop tables + a matching HBM model
	 * file) when NCRNA_BOUNDARY_NN_ENABLED (Gate B) is on -- see addNcrnaFamily. Gate B
	 * is independent of and subordinate to Gate A: with Gate A off this method never
	 * runs at all (and Gate B being on without Gate A is rejected loudly at parse time,
	 * see the parse() assert). Accepted RNaseP/tmRNA boundary defaults now apply
	 * independently of Gate B; explicit family flags override their defaults.
	 * Other families inherit Gate B unless explicitly overridden. When selected, Gate B
	 * is STRICT, not tolerant (Citan's correction, 2026-08-28): every loaded family must
	 * have complete, index-aligned boundary resources, or addNcrnaFamily throws --
	 * a silent per-family skip would let a run report "boundary NN enabled" while only
	 * a subset of families actually got refined, an invalid mixed on/off comparison.
	 */
	public static synchronized void loadNcrnaResources(){
		//TODO: Probable bug - this production loader silently reuses an existing family set on
		//a second call, even if the requested ncrna/tmrna/sixs configuration differs. The
		//evaluation harness snapshots and restores this static state, but a persistent caller
		//should fail loud rather than emit calls using a stale resource configuration.
		if(!GeneCaller.ncrnaFamilies.isEmpty()){return;}
		if(RNASEP_ENABLED){
			addSharedBoundaryFamily("rnasep", RNASEP_KMERS_OVERRIDE, null, null,
				RNASEP_PAD_OVERRIDE, RNASEP_SCORE_A_OVERRIDE, RNASEP_SCORE_A_OVERRIDE_SET,
				RNASEP_SCORE_B_OVERRIDE, RNASEP_SCORE_B_OVERRIDE_SET);
		}
		if(SRP_ENABLED){loadSrpResources();}
		if(TMRNA_ENABLED){
			addSharedBoundaryFamily("tmrna", TMRNA_KMERS_OVERRIDE, TMRNA_CONSENSUS_OVERRIDE, TMRNA_MODELS_OVERRIDE,
				TMRNA_PAD_OVERRIDE, TMRNA_SCORE_A_OVERRIDE, TMRNA_SCORE_A_OVERRIDE_SET,
				TMRNA_SCORE_B_OVERRIDE, TMRNA_SCORE_B_OVERRIDE_SET);
		}
		if(SIXS_ENABLED){loadSixsResources();}
		if(COBALAMIN_ENABLED){loadCobalaminResources();}
		if(FMN_ENABLED){loadFmnResources();}
		if(SAM1_ENABLED){loadSam1Resources();}
		if(TPP_ENABLED){loadTppResources();}
		if(GLYCINE_ENABLED){loadGlycineResources();}
		if(R58LSU_ENABLED){loadR58LsuResources();}
		if(S18_ENABLED){loadS18DevelopmentResources();}
		loadNcrnaOptIns();
		NcrnaFamilyLoader.attributeMemberKeys(GeneCaller.ncrnaFamilies);
	}

	private static boolean parseNcrnaOptIn(final String key, final String value){
		final NcrnaFamilyRegistry.OptIn selected=NcrnaFamilyRegistry.optIn(key);
		if(selected==null){return false;}
		if(Parse.parseBoolean(value)){
			if(!NCRNA_OPT_IN.contains(selected)){NCRNA_OPT_IN.add(selected);}
		}else{
			NCRNA_OPT_IN.remove(selected);
		}
		return true;
	}

	/** Apply omitted paired-family switches after resolving the ncRNA umbrella. */
	private static void enableDefaultPairedFamily(final String id, final boolean slow){
		final NcrnaFamilyRegistry.OptIn selected=NcrnaFamilyRegistry.optIn(id);
		assert(selected!=null) : "Default activation requires a paired registry entry for "+id;
		if(selected.defaultEnabled || slow){NCRNA_OPT_IN.add(selected);}
	}

	/** A typed root overrides one paired package independently of the others. */
	private static String pairedResourceRoot(final String family){
		assert(family!=null) : "Paired resource selection looks up a named registry family";
		switch(family){
			case "samiv": return SAMIV_RESOURCE_ROOT;
			case "msik": return MSIK_RESOURCE_ROOT;
			case "zmpztp": return ZMPZTP_RESOURCE_ROOT;
			default: return null;
		}
	}

	/** Resolve every selected package before appending optional containers. */
	private static void loadNcrnaOptIns(){
		if(NCRNA_OPT_IN.isEmpty()){return;}
		final ArrayList<NcrnaFamily> loaded=new ArrayList<NcrnaFamily>(NCRNA_OPT_IN.size());
		for(final NcrnaFamilyRegistry.OptIn selected:NCRNA_OPT_IN){
			final String id=selected.policy.id;
			final NcrnaFamily family=loadSharedBoundaryFamily(id, null, null, null, -1, 0f, false, 0f, false);
			loaded.add(family);
			System.err.println(ncrnaControlsLabel(family, selected.displayName)+family.library.length
				+" seedK="+family.kLong+" seedKeys="+family.kmerSet.size()+" seedMinHits="+family.seedMinHits
				+" seedDistinct="+family.seedDistinct+" topN="+family.indexTopN+" patience="+NcrnaPatience.format(family.modelPatience)
				+" scoreA="+family.scoreA+" scoreB="+family.scoreB);
		}
		GeneCaller.ncrnaFamilies.addAll(loaded);
	}

	private static void validateNcrnaOptInSelection(){
		if(!NCRNA_FAMILIES_ENABLED && !NCRNA_OPT_IN.isEmpty()){
			throw new IllegalArgumentException("Optional paired ncRNA families require ncrna=t");
		}
		final NcrnaFamilyRegistry.OptIn target=NcrnaFamilyRegistry.optIn(NCRNA_FAMILY_FILTER);
		if(target!=null && !NCRNA_OPT_IN.contains(target)){
			throw new IllegalArgumentException("ncrnafamily="+target.policy.id+" requires "+target.policy.gate);
		}
		if(GeneCaller.ncrnaFamilies.isEmpty()){return;}
		int visible=0;
		for(final NcrnaFamily family:GeneCaller.ncrnaFamilies){
			final NcrnaFamilyRegistry.OptIn loaded=NcrnaFamilyRegistry.optIn(family.name);
			if(loaded==null){continue;}
			if(!NCRNA_OPT_IN.contains(loaded)){
				throw new IllegalStateException("Optional ncRNA selection changed after resources loaded: "+family.name);
			}
			visible++;
		}
		if(visible!=NCRNA_OPT_IN.size()){
			throw new IllegalStateException("Optional ncRNA selection changed after resources loaded");
		}
	}

	/** The unified loader retains generic scoring/alignment and the shared-end boundary adapter. */
	private static void addSharedBoundaryFamily(String name, String seeds, String consensus, String models,
			int pad, float scoreA, boolean scoreASet, float scoreB, boolean scoreBSet){
		GeneCaller.ncrnaFamilies.add(loadSharedBoundaryFamily(name, seeds, consensus, models,
			pad, scoreA, scoreASet, scoreB, scoreBSet));
	}

	/** A group may validate every member before publishing any of its containers. */
	private static NcrnaFamily loadSharedBoundaryFamily(String name, String seeds, String consensus, String models,
			int pad, float scoreA, boolean scoreASet, float scoreB, boolean scoreBSet){
		return loadSharedBoundaryFamily(name, seeds, consensus, models, pad, scoreA, scoreASet, scoreB, scoreBSet, null);
	}
	private static NcrnaFamily loadSharedBoundaryFamily(String name, String seeds, String consensus, String models,
			int pad, float scoreA, boolean scoreASet, float scoreB, boolean scoreBSet, CobalaminCallerResources.Policy callerPolicy){
		final NcrnaFamilyRegistry.Entry p=NcrnaFamilyRegistry.get(name);
		assert(p.boundary!=null) : "Generic family loading must not acquire the rRNA endpoint/alignment policy";
		final NcrnaFamilyRegistry.OptIn selected=NcrnaFamilyRegistry.optIn(name);
		final NcrnaFamilyLoader.Options options=unifiedFamilyOptions(name);
		options.cobalaminCallerPolicy=callerPolicy;
		options.resources.seeds=effectiveNcrnaSeedOverride(name, seeds);
		options.resources.consensus=explicitNcrnaResource(name, "consensus", consensus);
		options.resources.models=explicitNcrnaResource(name, "models", models);
		if(name.equals(NCRNA_FAMILY_FILTER)){
			if(NCRNA_CONSENSUS_OVERRIDE!=null){
				options.resources.consensus=explicitNcrnaResource(name,"consensus",NCRNA_CONSENSUS_OVERRIDE);
			}
			if(NCRNA_MODELS_OVERRIDE!=null){
				options.resources.models=explicitNcrnaResource(name,"models",NCRNA_MODELS_OVERRIDE);
			}
		}
		if(NcrnaFamilyRegistry.isCobalamin(name)){
			options.resources.root=COBALAMIN_RESOURCE_ROOT;
			final int bit="RF00174".equals(p.member) ? 1 : "RF01482".equals(p.member) ? 2 : 4;
			options.cobalaminCmPolicy=(COBALAMIN_CM_MEMBERS&bit)==0 ? CobalaminCmEndpointRefiner.OFF : COBALAMIN_CM_POLICY;
			options.cobalaminCmGa=options.cobalaminCmPolicy!=CobalaminCmEndpointRefiner.OFF && COBALAMIN_CM_GA;
			if(callerPolicy!=null){
				// The complete policy resolves omitted flags per member after the
				// group loader has rejected explicit incompatible selections.
				options.cobalaminCmPolicy=CobalaminCmEndpointRefiner.OFF;
				options.cobalaminCmGa=false;
			}
			options.minLen=COBALAMIN_MIN_LEN;
			options.seedMinHits=resolveSweepInt(name, NCRNA_SEED_MIN_HITS_OVERRIDE, p.seedMinHits);
		}
		if("fmn".equals(name)){
			options.resources.root=FMN_RESOURCE_ROOT;
			options.minLen=FMN_MIN_LEN;
			options.seedMinHits=resolveSweepInt(name, NCRNA_SEED_MIN_HITS_OVERRIDE, p.seedMinHits);
		}
		if("sam1".equals(name)){
			validateSam1BoundaryConfig();
			options.resources.root=SAM1_RESOURCE_ROOT;
			options.minLen=SAM1_MIN_LEN;
			options.seedMinHits=resolveSweepInt(name, NCRNA_SEED_MIN_HITS_OVERRIDE, p.seedMinHits);
			options.boundaryStartOffsets=SAM1_BOUNDARY_START_OFFSETS==null ? null : SAM1_BOUNDARY_START_OFFSETS.clone();
			options.boundaryStopOffsets=SAM1_BOUNDARY_STOP_OFFSETS==null ? null : SAM1_BOUNDARY_STOP_OFFSETS.clone();
		}
		if("tpp".equals(name)){
			options.resources.root=TPP_RESOURCE_ROOT;
			options.minLen=TPP_MIN_LEN;
			options.seedMinHits=resolveSweepInt(name, NCRNA_SEED_MIN_HITS_OVERRIDE, p.seedMinHits);
		}
		if("glycine".equals(name)){
			options.resources.root=GLYCINE_RESOURCE_ROOT;
			options.minLen=GLYCINE_MIN_LEN;
			options.seedMinHits=resolveSweepInt(name, NCRNA_SEED_MIN_HITS_OVERRIDE, p.seedMinHits);
		}
		options.boundary=(selected==null || selected.endpointsReady) && ncrnaBoundaryEnabled(name);
		options.boundaryOverride=ncrnaBoundaryOverride(name);
		if(selected!=null){options.seedMinHits=resolveSweepInt(name, NCRNA_SEED_MIN_HITS_OVERRIDE, selected.seedSupport);}
		options.windowPad=resolveSweepPad(name, pad, p.windowPad);
		options.scoreA=resolveFamilyScore(name, scoreA, scoreASet,
			NCRNA_SCORE_A_OVERRIDE, NCRNA_SCORE_A_OVERRIDE_SET, p.scoreA);
		options.scoreASet=true;
		options.scoreB=resolveFamilyScore(name, scoreB, scoreBSet,
			NCRNA_SCORE_B_OVERRIDE, NCRNA_SCORE_B_OVERRIDE_SET, p.weight);
		options.scoreBSet=true;
		// Leave unspecified B12 identities for its optional member resource; explicit
		// CLI overrides still take precedence over packaged cutoffs in the loader.
		options.idPass=resolveSweepFloat(name, NCRNA_ID_PASS_OVERRIDE,
			NcrnaFamilyRegistry.isCobalamin(name) ? -1f : p.idPass);
		options.idBorderline=resolveSweepFloat(name, NCRNA_ID_BORDERLINE_OVERRIDE,
			NcrnaFamilyRegistry.isCobalamin(name) ? -1f : p.idBorderline);
		options.hbmPass=resolveSweepFloat(name, NCRNA_HBM_PASS_OVERRIDE, p.hbmPass);
		options.collapse=resolveSweepFloat(name, NCRNA_COLLAPSE_FRAC_OVERRIDE, p.collapse);
		if("sixs_rf00013".equals(name)){SIXS_RF00013_BOUNDARY_CONFIG.apply(name, options, true);}
		else if("sixs_rf01685".equals(name)){SIXS_RF01685_BOUNDARY_CONFIG.apply(name, options, true);}
		final FamilyResourceResolver resolver=new FamilyResourceResolver();
		final String selectedRoot=name.equals(NCRNA_FAMILY_FILTER) && NCRNA_FAMILY_ROOT!=null ? NCRNA_FAMILY_ROOT
			: pairedResourceRoot(name);
		if(selectedRoot!=null){
			options.resources.root=selectedRoot;
			resolver.bindRoot(name, selectedRoot);
		}
		final NcrnaFamily family=NcrnaFamilyLoader.load(name, options, resolver);
		if(family.ddlPolicy!=null){
			final NcrnaDdlFamilyPolicy policy=family.ddlPolicy;
			System.err.println("ncRNA DDL controls: family="+family.name+" bins="+policy.resource.buckets()
				+" minHits="+policy.minimumHits+" topN="+policy.topN+" patience="+NcrnaPatience.format(policy.patience)
				+" consensusOnly="+policy.resource.consensusOnly()+" nativeModelIndex=false");
			if(policy.resource.consensusOnly()){
				System.err.println("ncRNA consensus DDL construction: family="+family.name
					+" consensusModels="+policy.resource.models()+" cpuNs="+policy.buildCpuNanos
					+" elapsedNs="+policy.buildWallNanos+" primitivePayloadBytes="+policy.resource.primitivePayloadBytes()
					+" newBiologicalResourceBytes=0; payload excludes object headers, references and worker scratch");
			}
		}
		// A stronger B12 seed gate uses independently selected keys, not repeats of
		// one key. A one-hit override keeps the existing allocation-free counter.
		if(NcrnaFamilyRegistry.isCobalamin(name)){family.seedDistinct=family.seedMinHits>1;}
		return family;
	}

	/** Native index fields are defaults when the optional model policy replaces them. */
	private static String ncrnaControlsLabel(final NcrnaFamily family, final String label){
		assert(family!=null && label!=null) : "A loaded family determines whether printed mapper fields are defaults or effective controls";
		return label+(family.ddlPolicy==null ? " controls: models=" : " native mapper defaults: models=");
	}

	/** Selected FMN uses the existing generic caller and shared17mer scan. */
	public static synchronized void loadFmnResources(){
		if(!FMN_ENABLED){return;}
		if(!NCRNA_FAMILIES_ENABLED){throw new IllegalArgumentException("fmn=t requires ncrna=t");}
		for(NcrnaFamily existing:GeneCaller.ncrnaFamilies){
			if("fmn".equals(existing.name)){throw new IllegalStateException("FMN resources are already loaded");}
		}
		final NcrnaFamilyRegistry.Entry policy=NcrnaFamilyRegistry.get("fmn");
		final NcrnaFamily family=loadSharedBoundaryFamily("fmn", null, null, null, -1, 0f, false, 0f, false);
		assert(family.kLong==ConservedRnaSeedIndex.K && family.seedDistinct==(family.seedMinHits>1))
			: "FMN must enter the shared17mer pass and preserve distinct-key support before publication";
		for(String model:family.modelNames){
			if(model==null || !model.startsWith("FMN_")){
				throw new IllegalArgumentException("FMN models require their family-specific prefix: "+model);
			}
		}
		GeneCaller.ncrnaFamilies.add(family);
		System.err.println(ncrnaControlsLabel(family, "FMN")+family.library.length+" seedK="+family.kLong
			+" seedKeys="+family.kmerSet.size()
			+" seedMinHits="+family.seedMinHits+" seedDistinct="+family.seedDistinct+" indexK="+family.indexK
			+" topN="+family.indexTopN+" minHits="+family.fixedMinHits+" minLen="+family.minLen
			+" windowPad="+family.windowPad+" idPass="+family.idPass
			+" idBorderline="+family.idBorderline+" hbmPass="+family.hbmPass
			+" scoreA="+family.scoreA+" scoreB="+family.scoreB);
	}

	/** TPP uses the shared 17-mer scan and packaged boundary refinement. */
	public static synchronized void loadTppResources(){
		if(!TPP_ENABLED){return;}
		if(!NCRNA_FAMILIES_ENABLED){throw new IllegalArgumentException("tpp=t requires ncrna=t");}
		for(NcrnaFamily existing:GeneCaller.ncrnaFamilies){
			if("tpp".equals(existing.name)){throw new IllegalStateException("TPP resources are already loaded");}
		}
		final NcrnaFamily family=loadSharedBoundaryFamily("tpp", null, null, null, -1, 0f, false, 0f, false);
		assert(family.kLong==ConservedRnaSeedIndex.K && family.seedDistinct==(family.seedMinHits>1))
			: "TPP must use the shared 17-mer scan and distinct seed keys before registration";
		for(String model:family.modelNames){
			if(model==null || !model.startsWith("tpp_")){
				throw new IllegalArgumentException("TPP models require their family-specific tpp_ prefix: "+model);
			}
		}
		if(TPP_CDS_STOP){
			if(family.boundaryNetsByModel==null
					&& (family.boundary5NetTemplate==null || family.boundary3NetTemplate==null)){
				throw new IllegalArgumentException("tppcdsstop=t requires loaded TPP endpoint networks");
			}
			family.cdsStopConstraintFactory=new NcrnaCdsStopConstraint.Factory(null);
		}
		GeneCaller.ncrnaFamilies.add(family);
		System.err.println(ncrnaControlsLabel(family, "TPP")+family.library.length
			+" seedK="+family.kLong+" seedKeys="+family.kmerSet.size()+" seedMinHits="+family.seedMinHits
			+" seedDistinct="+family.seedDistinct+" indexK="+family.indexK+" topN="+family.indexTopN
			+" minHits="+family.fixedMinHits+" minLen="+family.minLen+" windowPad="+family.windowPad
			+" idPass="+family.idPass+" idBorderline="+family.idBorderline+" hbmPass="+family.hbmPass);
	}

	/** Loads individual glycine aptamers without introducing a tandem subtype.
	 * This factory adds no CDS-stop constraint or family-specific endpoint rule. */
	public static synchronized void loadGlycineResources(){
		if(!GLYCINE_ENABLED){return;}
		if(!NCRNA_FAMILIES_ENABLED){throw new IllegalArgumentException("glycine=t requires ncrna=t");}
		for(NcrnaFamily existing:GeneCaller.ncrnaFamilies){
			if("glycine".equals(existing.name)){
				throw new IllegalStateException("Glycine resources are already loaded");
			}
		}
		final NcrnaFamily family=loadSharedBoundaryFamily("glycine", null, null, null, -1, 0f, false, 0f, false);
		assert(family.kLong==ConservedRnaSeedIndex.K && family.seedDistinct==(family.seedMinHits>1))
			: "Glycine must enter the shared 17-mer scan with its configured distinct-key gate";
		for(String model:family.modelNames){
			if(model==null || !model.startsWith("glycine_")){
				throw new IllegalArgumentException("Glycine models require their family-specific glycine_ prefix: "+model);
			}
		}
		GeneCaller.ncrnaFamilies.add(family);
		System.err.println(ncrnaControlsLabel(family, "Glycine experimental")+family.library.length
			+" seedK="+family.kLong+" seedKeys="+family.kmerSet.size()+" seedMinHits="+family.seedMinHits
			+" seedDistinct="+family.seedDistinct+" indexK="+family.indexK+" topN="+family.indexTopN
			+" minHits="+family.fixedMinHits+" minLen="+family.minLen+" windowPad="+family.windowPad
			+" idPass="+family.idPass+" idBorderline="+family.idBorderline+" hbmPass="+family.hbmPass);
	}

	/** SAM-I uses the existing generic caller and shared 17-mer scan. */
	public static synchronized void loadSam1Resources(){
		validateSam1BoundaryConfig();
		if(!SAM1_ENABLED){return;}
		if(!NCRNA_FAMILIES_ENABLED){throw new IllegalArgumentException("sam1=t requires ncrna=t");}
		for(NcrnaFamily existing:GeneCaller.ncrnaFamilies){
			if("sam1".equals(existing.name)){throw new IllegalStateException("SAM-I resources are already loaded");}
		}
		final NcrnaFamilyRegistry.Entry policy=NcrnaFamilyRegistry.get("sam1");
		final NcrnaFamily family=loadSharedBoundaryFamily("sam1", null, null, null, -1, 0f, false, 0f, false);
		assert(family.kLong==ConservedRnaSeedIndex.K && family.seedDistinct==(family.seedMinHits>1))
			: "SAM-I must enter the shared 17-mer pass with distinct-key support before publication";
		for(String model:family.modelNames){
			if(model==null || !model.startsWith("SAM1_")){
				throw new IllegalArgumentException("SAM-I models require their family-specific prefix: "+model);
			}
		}
		GeneCaller.ncrnaFamilies.add(family);
		System.err.println(ncrnaControlsLabel(family, "SAM-I")+family.library.length+" seedK="+family.kLong
			+" seedKeys="+family.kmerSet.size()
			+" seedMinHits="+family.seedMinHits+" seedDistinct="+family.seedDistinct+" indexK="+family.indexK
			+" topN="+family.indexTopN+" minHits="+family.fixedMinHits+" minLen="+family.minLen
			+" windowPad="+family.windowPad+" idPass="+family.idPass
			+" idBorderline="+family.idBorderline+" hbmPass="+family.hbmPass);
	}

	/** Publishes the complete B12 group atomically; disabled selection performs no I/O. */
	public static synchronized void loadCobalaminResources(){
		if(!COBALAMIN_ENABLED){return;}
		final CallGenesFileCost.Span span=fileCost==null ? null : fileCost.beginStartup("B12_RESOURCES");
		boolean loaded=false;
		try{loadCobalaminResourcesInner();loaded=true;}
		finally{if(span!=null){fileCost.endStartup(span, loaded);}}
	}
	private static void loadCobalaminResourcesInner(){
		if(!NCRNA_FAMILIES_ENABLED){throw new IllegalArgumentException("cobalamin=t requires ncrna=t");}
		for(NcrnaFamily family:GeneCaller.ncrnaFamilies){
			if(NcrnaFamilyRegistry.isCobalamin(family.name)){
				throw new IllegalStateException("Cobalamin resources are already loaded");
			}
		}
		GeneCaller.cobalaminCallerResources=null;
		final FamilyResourceResolver resolver=new FamilyResourceResolver();
		final FamilyResourceResolver.Overrides resources=new FamilyResourceResolver.Overrides();
		resources.root=COBALAMIN_RESOURCE_ROOT;
		final CobalaminCallerResources.Policy callerPolicy=CobalaminCallerResources.Policy.find(resolver, resources);
		// On the December 5, 2026 selection panel of 10,000 genomes, disabling refinement
		// saved 2.2% of whole-caller CPU. Both ends were exact in 6% of matched calls,
		// down from 73% with refinement.
		// Covariance-based acceptance still performs the same search with refinement off.
		final boolean refineMainEnds=!COBALAMIN_CM_EXPLICIT || COBALAMIN_CM_POLICY==CobalaminCmEndpointRefiner.LEARNED;
		if(callerPolicy!=null && (COBALAMIN_CM_POLICY!=CobalaminCmEndpointRefiner.OFF && !refineMainEnds
			|| COBALAMIN_CM_GA_EXPLICIT && !COBALAMIN_CM_GA || COBALAMIN_CM_MEMBERS_EXPLICIT && COBALAMIN_CM_MEMBERS!=1)){
			throw new IllegalArgumentException("The packaged cobalamin caller supports cobalamincm=off or learned main-member ends with GA hold");
		}
		final String[] names={"cobalamin_rf00174", "cobalamin_rf01482", "cobalamin_rf01689"};
		final NcrnaFamily[] families=new NcrnaFamily[names.length];
		for(int i=0; i<names.length; i++){
			families[i]=loadSharedBoundaryFamily(names[i], null, null, null, -1, 0f, false, 0f, false, callerPolicy);
		}
		final String replacedMember=(NCRNA_KMERS_OVERRIDE!=null || NCRNA_FAMILY_ROOT!=null)
			&& NcrnaFamilyRegistry.isCobalamin(NCRNA_FAMILY_FILTER) && !"cobalamin".equals(NCRNA_FAMILY_FILTER)
			? NCRNA_FAMILY_FILTER : null;
		requireCobalaminGroup(families, replacedMember);
		final CobalaminCallerResources serving=(callerPolicy==null ? null
			: new CobalaminCallerResources(callerPolicy, families, refineMainEnds));
		int modelCount=0;
		for(NcrnaFamily family:families){
			GeneCaller.ncrnaFamilies.add(family);modelCount+=family.library.length;
			System.err.println("Cobalamin controls: family="+family.name+" models="+family.library.length
				+" seedK="+family.kLong+" seedKeys="+family.kmerSet.size()
				+" seedMinHits="+family.seedMinHits+" seedDistinct="+family.seedDistinct
				+" indexK="+family.indexK+" topN="+family.indexTopN+" minHits="+family.fixedMinHits+" minLen="+family.minLen
				+" windowPad="+family.windowPad+" idPass="+family.idPass
				+" idBorderline="+family.idBorderline+" hbmPass="+family.hbmPass);
		}
		System.err.println("Cobalamin clan: families="+families.length+" models="+modelCount
			+" seedKeyCounts="+families[0].kmerSet.size()+","+families[1].kmerSet.size()+","+families[2].kmerSet.size());
		if(serving!=null){
			System.err.println("Cobalamin RF00174 covariance endpoint refinement: "+(refineMainEnds ? "learned" : "off"));
		}
		GeneCaller.cobalaminCallerResources=serving;
	}

	/** Model prefixes preserve emitted subtype; every shared seed must fan out to all members. */
	public static void requireCobalaminGroup(NcrnaFamily[] families){
		requireCobalaminGroup(families, null);
	}

	/** Only an explicit single-member seed/root replacement may differ; untouched
	 * siblings still share their original set. The family-bit index supports both.
	 */
	private static void requireCobalaminGroup(final NcrnaFamily[] families, final String replacedMember){
		if(families==null || families.length!=3){throw new IllegalArgumentException("The B12 clan requires all three subfamilies");}
		final String[] members={"RF00174", "RF01482", "RF01689"};
		int replaced=-1;
		for(int i=0; i<families.length; i++){
			final NcrnaFamily f=families[i];
			if(f==null || !f.name.equals("cobalamin_"+members[i].toLowerCase(java.util.Locale.ROOT))
				|| f.kLong!=17 || f.kmerSet==null || f.kmerSet.size()<1){
				throw new IllegalArgumentException("Incomplete or misattributed B12 caller member: "+members[i]);
			}
			final String prefix="cobalamin_"+members[i]+"_";
			for(String name:f.modelNames){
				if(name==null || !name.startsWith(prefix)){
					throw new IllegalArgumentException("Model prefix must match its B12 resource directory: "
						+members[i]+" / "+name);
				}
			}
			if(f.name.equals(replacedMember)){replaced=i;}
		}
		assert(replacedMember==null || replaced>=0) : "The scoped seed exception must name an actual validated B12 member: "+replacedMember;
		final int shared=replaced==0 ? 1 : 0;
		final long[] sharedKeys=families[shared].kmerSet.toArray();
		for(int i=0; i<families.length; i++){
			if(i==replaced || i==shared){continue;}
			if(families[i].kmerSet.size()!=families[shared].kmerSet.size()){
				throw new IllegalArgumentException("Untouched B12 members require one identical shared seed set");
			}
			for(final long key:sharedKeys){
				if(!families[i].kmerSet.contains(key)){
					throw new IllegalArgumentException("Untouched B12 members require identical forward17-mers; use an explicit member-scoped seed replacement");
				}
			}
		}
	}

	/** sixs=t is one atomic selection; a missing second member must not leave the first registered. */
	private static void loadSixsResources(){
		assert(SIXS_ENABLED) : "Both6S subtypes belong exclusively to the explicit sixs=t gate";
		final NcrnaFamily first=loadSharedBoundaryFamily("sixs_rf00013", SIXS_RF00013_KMERS_OVERRIDE,
			null, null, SIXS_RF00013_PAD_OVERRIDE, 0f, false, 0f, false);
		final NcrnaFamily second=loadSharedBoundaryFamily("sixs_rf01685", SIXS_RF01685_KMERS_OVERRIDE,
			null, null, SIXS_RF01685_PAD_OVERRIDE, 0f, false, 0f, false);
		GeneCaller.ncrnaFamilies.add(first);GeneCaller.ncrnaFamilies.add(second);
	}

	/** Both selected SRP subtypes retain separate caller slots while sharing the default seed binding. */
	private static void loadSrpResources(){
		final NcrnaFamily small=loadSharedBoundaryFamily("srp_small", SRPSMALL_KMERS_OVERRIDE,
			null, null, SRPSMALL_PAD_OVERRIDE, SRPSMALL_SCORE_A_OVERRIDE, SRPSMALL_SCORE_A_OVERRIDE_SET,
			SRPSMALL_SCORE_B_OVERRIDE, SRPSMALL_SCORE_B_OVERRIDE_SET);
		final NcrnaFamily large=loadSharedBoundaryFamily("srp_large", SRPLARGE_KMERS_OVERRIDE,
			null, null, SRPLARGE_PAD_OVERRIDE, SRPLARGE_SCORE_A_OVERRIDE, SRPLARGE_SCORE_A_OVERRIDE_SET,
			SRPLARGE_SCORE_B_OVERRIDE, SRPLARGE_SCORE_B_OVERRIDE_SET);
		assert(!small.name.equals(large.name))
			: "Shared SRP seeds must retain distinct family identities and shared-index slots";
		GeneCaller.ncrnaFamilies.add(small);GeneCaller.ncrnaFamilies.add(large);
	}

	/** Explicit tmRNA library/model names retain the legacy literal-or-resource lookup. */
	public static String explicitNcrnaResource(String family, String role, String path){
		if(path==null){return null;}
		final String resolved=path.startsWith("?") ? Data.findPath(path, false) : findNcrnaResource(path);
		if(resolved==null || !new File(resolved).isFile()){
			throw new IllegalArgumentException("Missing required "+family+" resource "+role+": "+path);
		}return resolved;
	}

	/** Resolve after all CLI flags so call16s/family opt-outs remain order-independent. */
	static void resolveRrnaDefaults(){
		DEFAULT_RRNA17_MASK=RRNA17_EXPLICIT || RRNA17_ENABLED ? 0 : ProkRrnaDefaults.mask(call16S, call23S, call5S);
	}

	/** Register only default-selected families, preserving unrelated callers. */
	static synchronized void loadDefaultRrnaResources(){
		final int mask=DEFAULT_RRNA17_MASK;
		assert(mask>0 && (mask&~7)==0) : "Default registration consumes only the three validated prokaryotic family bits";
		final String profile="defaults:"+mask;
		if(RRNA17_LOADED_PROFILE!=null){
			if(RRNA17_LOADED_PROFILE.equals(profile)){return;}
			throw new IllegalStateException("Cannot replace already loaded rRNA profile "
				+RRNA17_LOADED_PROFILE+" with "+profile);
		}
		final int before=GeneCaller.ncrnaFamilies.size();
		final boolean old16=call16S, old23=call23S, old5=call5S;
		try{
			if((mask&ProkRrnaDefaults.S16)!=0){addRrna16sFamily(GeneCaller.ncrnaFamilies.size());call16S=false;}
			if((mask&ProkRrnaDefaults.S23)!=0){addRrna23sFamily(GeneCaller.ncrnaFamilies.size());call23S=false;}
			if((mask&ProkRrnaDefaults.S5)!=0){addRrna5sFamily(GeneCaller.ncrnaFamilies.size(), "5S_17mers.fa");}
			RRNA17_LOADED_PROFILE=profile;
		}catch(RuntimeException e){
			while(GeneCaller.ncrnaFamilies.size()>before){GeneCaller.ncrnaFamilies.remove(GeneCaller.ncrnaFamilies.size()-1);}
			call16S=old16;call23S=old23;call5S=old5;throw e;
		}
	}

	/** A family-scoped control works for either its default method or explicit profile. */
	static boolean seededRrnaFamily(int type){
		final int bit=ProkRrnaDefaults.bit(type);
		if((DEFAULT_RRNA17_MASK&bit)!=0){return true;}
		final String profile=type==r16S ? "16s" : type==r23S ? "23s" : "5s";
		return RRNA17_ENABLED && ("prok".equals(RRNA17_PROFILE) || profile.equals(RRNA17_PROFILE));
	}

	/** Registers one measured domain profile for the production CallGenes path.
	 * Families within the profile share one ConservedRnaSeedIndex scan; verification remains
	 * family-local. Prokaryotic and eukaryotic 5S must not compete in the same call path. */
	public static synchronized void loadRrna17Resources(String profile){
		if(profile==null){
			throw new IllegalArgumentException("rrna17 requires profile 5s, 16s, 23s, prok, euk, "
				+"euk18s, or euk5s");
		}
		if(RRNA17_LOADED_PROFILE!=null){
			if(RRNA17_LOADED_PROFILE.equals(profile)){return;}
			throw new IllegalStateException("rRNA17 resources already loaded for profile "
				+RRNA17_LOADED_PROFILE+", cannot switch to "+profile);
		}
		final int before=GeneCaller.ncrnaFamilies.size();
		try{
			if(profile.equals("5s")){
				addRrna5sFamily(before, "5S_17mers.fa");
			}else if(profile.equals("16s")){
				addRrna16sFamily(before);
			}else if(profile.equals("23s")){
				addRrna23sFamily(before);
			}else if(profile.equals("prok")){
				addRrna16sFamily(before);
				addRrna23sFamily(before+1);
				addRrna5sFamily(before+2, "5S_17mers.fa");
				if(GeneCaller.ncrnaFamilies.size()!=before+(call5S?2:3)){
					throw new IllegalArgumentException("rrna17=prok must retain16S/23S "
						+"and one seeded or PGM5S caller");
				}
			}else if(profile.equals("euk") || profile.equals("euk18s")){
				//Keep the expanded opt-in library separate from legacy 18S refinement.
				addRrna17Family("18S", "18S_rrna17_consensus_sequence.fa", null,
					loadEffectiveNcrnaKmerSet("18S", "18S_17mers.fa", null, 17), 17, 60, 2400,
					9, 5, false, 0f, 0f, 0f, 384, 0f, 1f, .60f, .60f, 1.01f, .825f,
					NcrnaFamily.LEGACY_START_OFFSETS, NcrnaFamily.LEGACY_STOP_OFFSETS);
				final NcrnaFamily euk18s=familyAt(before, "18S");
				configureRrna17Family(euk18s, ProkObject.r18S, 7, false, false, false, false);
				euk18s.voteTable=SeedOffsetTable.load(findNcrnaResource("18S_seed_offsets.tsv"), 17,
					euk18s.kmerSet, "89a0fac9aa6e1e195ff4");
				euk18s.voteWindows=true;
				euk18s.voteEnds=false;
				euk18s.voteSlack=60;
				if(profile.equals("euk")){
					addEuk5sFamily(before+1);
				}
				final int expected=(profile.equals("euk") ? before+2 : before+1);
				if(GeneCaller.ncrnaFamilies.size()!=expected){
					throw new IllegalArgumentException("rrna17="+profile
						+" has incomplete eukaryotic rRNA resources");
				}
			}else if(profile.equals("euk5s")){
				addEuk5sFamily(before);
				if(GeneCaller.ncrnaFamilies.size()!=before+1){
					throw new IllegalArgumentException("rrna17=euk5s requires complete euk5S resources");
				}
			}else{
				throw new IllegalArgumentException("Unknown rrna17 profile: "+profile);
			}
			RRNA17_LOADED_PROFILE=profile;
		}catch(RuntimeException e){
			while(GeneCaller.ncrnaFamilies.size()>before){GeneCaller.ncrnaFamilies.remove(GeneCaller.ncrnaFamilies.size()-1);}
			throw e;
		}
	}

	/** Loads the selected 5S family atomically; missing resources never select PGM. */
	static void addRrna5sFamily(final int index, final String seedResource){
		assert(index==GeneCaller.ncrnaFamilies.size())
			: "5S must append at the rollback boundary so other registered families survive a loading failure";
		final NcrnaFamilyLoader.Options options=new NcrnaFamilyLoader.Options();
		options.hbm=RRNA17_PROK5S_HBM;options.weight=RRNA17_PROK5S_WEIGHT;
		options.endpoints=false;//The established later configuration phase owns endpoint overrides/off.
		if(!"5S_17mers.fa".equals(seedResource)){
			options.resources.seeds=findNcrnaResource(seedResource);
			if(options.resources.seeds==null){
				throw new IllegalArgumentException("Missing explicit prok5S seed resource: "+seedResource);
			}
		}
		options.indexK=resolveFamilyInt("prok5S", -1, NCRNA_INDEX_K_OVERRIDE, 7);
		options.topN=resolveFamilyInt("prok5S", -1, NCRNA_INDEX_TOP_N_OVERRIDE, 3);
		options.minHits=resolveFamilyInt("prok5S", -1, NCRNA_INDEX_MIN_HITS_OVERRIDE, 2);
		options.adaptive=resolveFamilyBoolean("prok5S", null, NCRNA_ADAPTIVE_MINHITS_OVERRIDE, false);
		options.floor=resolveFamilyFloat("prok5S", -1f, NCRNA_ADAPT_FLOOR_OVERRIDE, 0f);
		options.topFrac=resolveFamilyFloat("prok5S", -1f, NCRNA_ADAPT_TOPFRAC_OVERRIDE, 0f);
		options.qFrac=resolveFamilyFloat("prok5S", -1f, NCRNA_ADAPT_QFRAC_OVERRIDE, 0f);
		final NcrnaFamily family=NcrnaFamilyLoader.load("5S", options, new FamilyResourceResolver());
		GeneCaller.ncrnaFamilies.add(family);
		call5S=false;
		System.err.println("5S baseline: seedK=17 seedKeys="+family.kmerSet.size()
			+" seedMinHits=2 seedDistinct="+family.seedDistinct
			+" indexK=7 indexMinHits=2 indexTopN=3 idPass=0.8 idBorderline=0.6 hbmPass="
			+family.hbmPass+"; endpoint configuration follows registration");
		System.err.println("5S path weight: "+family.scoreB+"; overlap rescoring unchanged");
	}

	/** Selected16S detection policy; endpoint resources are installed after registration. */
	private static void addRrna16sFamily(final int index){
		assert(index==GeneCaller.ncrnaFamilies.size())
			: "16S must append at the rollback boundary; existing families must survive load failure";
		final NcrnaFamilyLoader.Options options=unifiedFamilyOptions("16S");
		options.seedMinHits=RRNA16S_SEED_MIN_HITS;
		options.resources.seeds=effectiveNcrnaSeedOverride("16S", null);
		final NcrnaFamily family=NcrnaFamilyLoader.load("16S", options, new FamilyResourceResolver());
		GeneCaller.ncrnaFamilies.add(family);
		System.err.println("16S controls: seedK="+family.kLong+" seedMinHits="+family.seedMinHits
			+" seedDistinct="+family.seedDistinct+" indexK="+family.indexK+" topN="+family.indexTopN);
	}

	/** Selected23S detection policy; endpoint resources are installed after registration. */
	private static void addRrna23sFamily(final int index){
		assert(index==GeneCaller.ncrnaFamilies.size())
			: "23S must append at the rollback boundary so existing families survive load failure";
		final boolean endpoint23S=(RRNA23S_ENDPOINT_MODE!=RRNA23S_ENDPOINT_OFF);
		if(!endpoint23S){
			final NcrnaFamilyLoader.Options options=unifiedFamilyOptions("23S");
			options.seedMinHits=RRNA23S_SEED_MIN_HITS;
			options.idPass=options.idBorderline=RRNA23S_ID_PASS;
			options.resources.seeds=effectiveNcrnaSeedOverride("23S", RRNA23S_SEEDS_OVERRIDE);
			GeneCaller.ncrnaFamilies.add(NcrnaFamilyLoader.load("23S", options, new FamilyResourceResolver()));
		}else{
			final String endpoint23SNet=(RRNA23S_ENDPOINT_MODE==RRNA23S_ENDPOINT_G28
				? "23S_boundary_g28_universal_net.bbnet" : "23S_boundary_g16c_net.bbnet");
			addNcrnaFamily("23S", new FamilyResourceResolver().resolve("23S", "consensus", null).path,
				defaultNcrnaModel("23S.models.hbm"),
				loadEffectiveNcrnaKmerSet("23S", "23S_17mers.fa", RRNA23S_SEEDS_OVERRIDE, 17), 17, 2600, 3500,
				9, 3, false, 0f, 0f, 0f, 128, 0f, 1f, RRNA23S_ID_PASS, RRNA23S_ID_PASS, 1.01f, .85f,
				centeredOffsets(16), centeredOffsets(16), endpoint23S, endpoint23SNet,
				"23S_boundary_family_start_table.tsv", "23S_boundary_family_stop_table.tsv", 0f, 0f);
			final NcrnaFamily family=familyAt(index, "23S");
			configureRrna17Family(family, ProkObject.r23S, RRNA23S_SEED_MIN_HITS, false, true, true,
				RRNA23S_ENDPOINT_MODE==RRNA23S_ENDPOINT_G16);
			configureRrna23SEndpoints(family);
			family.prok16sPartialMinLen=1800;
			family.quantumCapMultiplier=2;
		}
		final NcrnaFamily family=familyAt(index, "23S");
		System.err.println("23S controls: seedK="+family.kLong+" seedKeys="+family.kmerSet.size()
			+" seedMinHits="+family.seedMinHits+" seedDistinct="+family.seedDistinct+" idPass="+family.idPass);
	}

	/** Preserve scalar sweep precedence while the registered family supplies its defaults. */
	private static NcrnaFamilyLoader.Options unifiedFamilyOptions(String name){
		final NcrnaFamilyRegistry.Entry p=NcrnaFamilyRegistry.get(name);
		final IndexOverrides overrides=familyIndexOverrides(name);
		final NcrnaFamilyLoader.Options options=new NcrnaFamilyLoader.Options();
		options.ordinaryDdl=NCRNA_ORDINARY_DDL_DEFAULTS;
		options.nativeDdl=NCRNA_NATIVE_DDL && p.outputType==ProkObject.RNA && !NcrnaFamilyRegistry.isCobalamin(p.id);
		options.endpoints=false;//Window controls still precede endpoint installation.
		if(name.equals("srp_small")){options.collapsedWindowPad=SRPSMALL_COLLAPSED_PAD_OVERRIDE;}
		options.indexK=resolveFamilyInt(name, overrides.k, NCRNA_INDEX_K_OVERRIDE, p.indexK);
		options.topN=resolveFamilyInt(name, overrides.topN, NCRNA_INDEX_TOP_N_OVERRIDE, p.topN);
		options.minHits=resolveFamilyInt(name, overrides.minHits, NCRNA_INDEX_MIN_HITS_OVERRIDE, p.minHits);
		options.adaptive=resolveFamilyBoolean(name, overrides.adaptive, NCRNA_ADAPTIVE_MINHITS_OVERRIDE,
			p.boundary!=null && p.boundary.adaptive);
		options.floor=resolveFamilyFloat(name, overrides.floor, NCRNA_ADAPT_FLOOR_OVERRIDE,
			p.boundary==null ? 0f : p.boundary.floor);
		options.topFrac=resolveFamilyFloat(name, overrides.topFrac, NCRNA_ADAPT_TOPFRAC_OVERRIDE,
			p.boundary==null ? 0f : p.boundary.topFrac);
		options.qFrac=resolveFamilyFloat(name, overrides.qFrac, NCRNA_ADAPT_QFRAC_OVERRIDE,
			p.boundary==null ? 0f : p.boundary.qFrac);
		if(ncrnaCallerPolicy!=null){ncrnaCallerPolicy.apply(name, options);}
		if(name.equals(NCRNA_CONSENSUS_DDL_FAMILY)){
			options.consensusDdlBins=NCRNA_DDL_BINS;
			options.consensusDdlMinHits=NCRNA_DDL_MIN_HITS;
		}
		if(NCRNA_CONSENSUS_DDL_SELECTION!=null){NCRNA_CONSENSUS_DDL_SELECTION.apply(name, options);}
		return options;
	}

	/** Select the ranking target independently of the existing generic override selector. */
	private static void validateConsensusDdlOptions(){
		if(NCRNA_NATIVE_DDL){
			if(NCRNA_CONSENSUS_DDL_LEGACY || NCRNA_CONSENSUS_DDL_SELECTION!=null ||
					NCRNA_DDL_BINS!=0 || NCRNA_DDL_MIN_HITS!=0){
				throw new IllegalArgumentException("Native and explicit consensus ncRNA model ranking cannot be selected together");
			}
			if(!GeneCaller.ncrnaFamilies.isEmpty()){
				throw new IllegalStateException("ncrnanativeddl requires fresh family resources, not an already loaded caller roster");
			}
		}
		if(NCRNA_CONSENSUS_DDL_SELECTION!=null){
			if(NCRNA_CONSENSUS_DDL_LEGACY || NCRNA_DDL_BINS!=0 || NCRNA_DDL_MIN_HITS!=0){
				throw new IllegalArgumentException("Use structured family:bins:hits consensus selections or the single-family width/admission flags, not both");
			}
			return;
		}
		if(NCRNA_CONSENSUS_DDL_FAMILY==null && NCRNA_DDL_BINS==0 && NCRNA_DDL_MIN_HITS==0){return;}
		if(NCRNA_CONSENSUS_DDL_FAMILY==null || NCRNA_DDL_BINS==0
			|| NCRNA_DDL_MIN_HITS<1 || NCRNA_DDL_MIN_HITS>NCRNA_DDL_BINS){
			throw new IllegalArgumentException("Supply ncrnaconsensusddl=family, ncrnaddlbins and ncrnaddlminhits together");
		}
		NcrnaConsensusDdlSelection.supportedFamily(NCRNA_CONSENSUS_DDL_FAMILY);
	}

	/** Explicit native shortlist tuning keeps its prior mapper in research runs. */
	private static boolean hasNcrnaIndexOverride(){
		return NCRNA_INDEX_K_OVERRIDE>=0 || NCRNA_INDEX_TOP_N_OVERRIDE>=0 || NCRNA_INDEX_MIN_HITS_OVERRIDE>=0
			|| NCRNA_ADAPTIVE_MINHITS_OVERRIDE!=null || NCRNA_ADAPT_FLOOR_OVERRIDE>=0
			|| NCRNA_ADAPT_TOPFRAC_OVERRIDE>=0 || NCRNA_ADAPT_QFRAC_OVERRIDE>=0;
	}

	/** Registers the standalone family without changing any legacy calling flag. */
	public static synchronized void loadEuk5sResources(){
		addEuk5sFamily(GeneCaller.ncrnaFamilies.size());
	}

	/** One factory keeps standalone and profile resource/seed controls identical. */
	private static void addEuk5sFamily(int index){
		final String name="euk5S";
		final String seedResource=(ncrnaSweepTarget(name) && NCRNA_KMERS_OVERRIDE!=null
			? NCRNA_KMERS_OVERRIDE : null);
		addEuk5sFamily(index, EUK5S_CONSENSUS_OVERRIDE, seedResource);
	}

	/** Explicit paths also permit isolated missing/corrupt-resource fixtures. */
	public static void addEuk5sFamily(int index, String consensusResource, String seedResource){
		final String name="euk5S";
		assert(index==GeneCaller.ncrnaFamilies.size())
			: "euk5S must append after existing families so rollback preserves them";
		for(NcrnaFamily existing : GeneCaller.ncrnaFamilies){
			if(name.equals(existing.name)){
				throw new IllegalArgumentException("Duplicate euk5S registration; use euk5s=t or an "+
					"euk5S rrna17 profile, not both");
			}
		}
		final NcrnaFamilyLoader.Options options=unifiedFamilyOptions(name);
		options.cutoffs=false;//Runtime configuration retains scalar/explicit-table precedence.
		options.resources.consensus=euk5sResourceOverride(consensusResource, "consensus");
		options.resources.seeds=euk5sResourceOverride(seedResource, "seeds");
		final String libPath=consensusResource==null ? "registered euk5S consensus" : options.resources.consensus;
		final int seedMinHits=resolveSweepInt(name, NCRNA_SEED_MIN_HITS_OVERRIDE, 2);
		if(EUK5S_ENABLED && seedMinHits<2){throw new IllegalArgumentException("euk5s=t requires ncrnaseedminhits>=2");}
		options.seedMinHits=seedMinHits;
		options.windowPad=resolveSweepPad(name, -1, 150);
		// An explicit custom library retains the historical default of ranking all its models.
		options.topN=resolveFamilyInt(name, familyIndexOverrides(name).topN, NCRNA_INDEX_TOP_N_OVERRIDE, -1);
		options.weight=EUK5S_WEIGHT;
		options.scoreA=EUK5S_WEIGHT*resolveSweepScore(name, NCRNA_SCORE_A_OVERRIDE, NCRNA_SCORE_A_OVERRIDE_SET, 0f);
		options.scoreB=EUK5S_WEIGHT*resolveSweepScore(name, NCRNA_SCORE_B_OVERRIDE, NCRNA_SCORE_B_OVERRIDE_SET, 1f);
		options.scoreASet=options.scoreBSet=true;
		options.idPass=resolveSweepFloat(name, NCRNA_ID_PASS_OVERRIDE, .68f);
		options.idBorderline=resolveSweepFloat(name, NCRNA_ID_BORDERLINE_OVERRIDE, .68f);
		options.collapse=resolveSweepFloat(name, NCRNA_COLLAPSE_FRAC_OVERRIDE, .75f);
		try{
			final NcrnaFamily family=NcrnaFamilyLoader.load(name, options, new FamilyResourceResolver());
			GeneCaller.ncrnaFamilies.add(family);
			if(family.library==null || family.library.length<1 || family.modelNames==null
					|| family.modelNames.length!=family.library.length){
				throw new IllegalArgumentException("Incompatible euk5S consensus resource: empty or missing model names: "+libPath);
			}
			final String nameError=findDuplicateOrEmptyToken("fasta", family.modelNames);
			if(nameError!=null){
				throw new IllegalArgumentException("Incompatible euk5S consensus resource: "+
					nameError+": "+libPath);
			}
			for(int i=0; i<family.library.length; i++){
				if(family.library[i]==null || family.library[i].length<family.kLong){
					throw new IllegalArgumentException("Incompatible euk5S consensus at index "+i+
						": shorter than seed k="+family.kLong+": "+libPath);
				}
			}
			final boolean target=ncrnaSweepTarget(name);
			configureRrna17Family(family, ProkObject.r5S, seedMinHits,
				false, target && Boolean.TRUE.equals(NCRNA_RANKED_FALLBACK_OVERRIDE),
				target && Boolean.TRUE.equals(NCRNA_STRICT_INDEX_OVERRIDE), false);
			family.maxLen=resolveSweepInt(name, NCRNA_MAX_LEN_OVERRIDE, Integer.MAX_VALUE);
			assert(family.kLong==ConservedRnaSeedIndex.K) : "euk5S must remain in the shared 17-mer seed scan";
			System.err.println("euk5S path weight: "+EUK5S_WEIGHT+"; overlap rescoring unchanged");
			if(target){
				System.err.println("euk5S controls: seedK="+family.kLong+" seedMinHits="+family.seedMinHits
					+" indexK="+family.indexK+" topN="+family.indexTopN+" minHits="+family.fixedMinHits
					+" strict="+family.strictIndexCutoff+" rankedFallback="+family.rankedModelFallback
					+" minLen="+family.minLen+" maxLen="+family.maxLen+" windowPad="+family.windowPad
					+" idPass="+family.idPass+" idBorderline="+family.idBorderline+" hbm=off"
					+" scoreA="+family.scoreA+" scoreB="+family.scoreB+" collapseFrac="+family.collapseFrac);
			}
		}catch(RuntimeException e){
			while(GeneCaller.ncrnaFamilies.size()>index){GeneCaller.ncrnaFamilies.remove(GeneCaller.ncrnaFamilies.size()-1);}
			throw e;
		}
	}

	/** Preserve explicit legacy path lookup; defaults belong solely to the family resolver. */
	private static String euk5sResourceOverride(String resource, String role){
		if(resource==null){return null;}
		String path=findNcrnaResource(resource);
		if(path==null){path=findNcrnaResource(resource+".gz");}
		if(path==null || !new File(path).isFile()){
			throw new IllegalArgumentException("Missing euk5S "+role+" resource: "+resource);
		}return path;
	}

	private static NcrnaFamily familyAt(int index, String name){
		if(index<0 || index>=GeneCaller.ncrnaFamilies.size()){
			throw new IllegalArgumentException("Missing rrna17 family "+name);
		}
		final NcrnaFamily family=GeneCaller.ncrnaFamilies.get(index);
		if(!name.equals(family.name)){
			throw new IllegalArgumentException("Expected rrna17 family "+name+" at "+index+
				", found "+family.name);
		}
		return family;
	}

	private static void addRrna17Family(String name, String libResource, String modelResource,
			LongHashSet kmerSet, int kLong, int minLen, int windowPad,
			int indexK, int indexTopN, boolean adaptive,
			float adaptFloor, float adaptTopFrac, float adaptQFrac, int fixedMinHits,
			float scoreA, float scoreB, float idPass, float idBorderline,
			float hbmPass, float collapseFrac, int[] boundaryStartOffsets, int[] boundaryStopOffsets){
		addNcrnaFamily(name, libResource, modelResource, kmerSet, kLong, minLen, windowPad,
			indexK, indexTopN, adaptive, adaptFloor, adaptTopFrac, adaptQFrac, fixedMinHits,
			scoreA, scoreB, idPass, idBorderline, hbmPass, collapseFrac,
			boundaryStartOffsets, boundaryStopOffsets, false, null, null, null, 0f, 0f);
	}

	private static void configureRrna17Family(NcrnaFamily family, int outputType, int seedMinHits,
			boolean pass2, boolean rankedFallback, boolean strictIndexCutoff, boolean trimAlignment){
		family.outputType=outputType;
		family.seedMinHits=seedMinHits;
		family.scavengePass2=pass2;
		family.rankedModelFallback=rankedFallback;
		family.strictIndexCutoff=strictIndexCutoff;
		family.trimAlignmentExtent=trimAlignment;
		// The selected production rRNA paths reuse one trace-enabled Quantum
		// alignment. G16-C is retained only as the explicit legacy alternate whose
		// V1 endpoint features intentionally perform candidate-site alignments.
		family.reuseConsensusAlignment=!trimAlignment;
	}

	/** Applies an explicitly requested historical 23S endpoint policy.
	 * G28/G16-C resources were discarded; requesting either requires its resources
	 * and fails loudly when they are absent. The modern per-end bundle is separate. */
	private static void configureRrna23SEndpoints(NcrnaFamily family){
		if(RRNA23S_ENDPOINT_MODE==RRNA23S_ENDPOINT_OFF){return;}
		final String votePath=findNcrnaResource("23S_seed_offsets.tsv");
		family.voteTable=SeedOffsetTable.load(votePath, 17, family.kmerSet, "4eff129accfdaedfb028");
		family.voteWindows=false;
		family.voteEnds=true;
		family.voteSlack=150;
		family.voteEndsMaxSd=5f;
		if(RRNA23S_ENDPOINT_MODE==RRNA23S_ENDPOINT_G28){
			family.boundaryFeatureVersion=NcrnaBoundaryScorer.FEATURES_V3;
			family.boundaryOnRawEndpoints=true;
			family.nnCentre5Vote=true;
			family.nnCentre3Vote=true;
			family.nnCutoff=0f;family.nnCutoffEnabled=false;
			loadRrna23SG28Dispatch(family);
		}else if(RRNA23S_ENDPOINT_MODE==RRNA23S_ENDPOINT_G16){
			family.boundaryFeatureVersion=NcrnaBoundaryScorer.FEATURES_V1;
			family.boundaryOnRawEndpoints=false;
			family.nnCentre5Vote=false;
			family.nnCentre3Vote=true;
			family.nnCutoff=.46f;family.nnCutoffEnabled=true;
		}else{throw new IllegalStateException("Unknown 23S endpoint mode: "+RRNA23S_ENDPOINT_MODE);}
	}

	private static void loadRrna23SG28Dispatch(NcrnaFamily family){
		final int n=family.library.length;
		if(family.modelNames==null || family.modelNames.length!=n){
			throw new IllegalArgumentException("G28 23S endpoints require one named consensus per library entry");
		}
		family.boundaryNetsByModel=new ml.CellNet[n];
		family.boundaryStartTablesByModel=new TrnaBoundaryFeatures.NinemerTable[n];
		family.boundaryStopTablesByModel=new TrnaBoundaryFeatures.NinemerTable[n];
		final java.util.HashSet<String> seen=new java.util.HashSet<String>();
		for(int i=0; i<n; i++){
			final String model=firstToken(family.modelNames[i]);
			if(!(model.equals("universal") || model.equals("bacteria") || model.equals("archaea") ||
					model.equals("plastid")) || !seen.add(model)){
				throw new IllegalArgumentException("Unknown or duplicate G28 23S consensus model: "+model);
			}
			final String prefix="23S_boundary_g28_"+model;
			family.boundaryNetsByModel[i]=NcrnaBoundaryScorer.load(
				requireRrna23SEndpointResource(prefix+"_net.bbnet"));
			final TrnaNinemerTableBuilder.LoadedTable start=TrnaNinemerTableBuilder.loadTable(
				requireRrna23SEndpointResource(prefix+"_start_table.tsv"));
			final TrnaNinemerTableBuilder.LoadedTable stop=TrnaNinemerTableBuilder.loadTable(
				requireRrna23SEndpointResource(prefix+"_stop_table.tsv"));
			validateRrna23SDispatchedTable(family,start,TrnaBoundaryFeatures.BoundaryType.START,model);
			validateRrna23SDispatchedTable(family,stop,TrnaBoundaryFeatures.BoundaryType.STOP,model);
			family.boundaryStartTablesByModel[i]=start.table;
			family.boundaryStopTablesByModel[i]=stop.table;
		}
		if(seen.size()!=4){
			throw new IllegalArgumentException("G28 23S endpoints require universal/bacteria/archaea/plastid consensuses");
		}
	}

	private static void validateRrna23SDispatchedTable(NcrnaFamily family,
			TrnaNinemerTableBuilder.LoadedTable table, TrnaBoundaryFeatures.BoundaryType type, String model){
		final int inside=(type==TrnaBoundaryFeatures.BoundaryType.START ?
			family.boundaryStartInside : family.boundaryStopInside);
		final int outside=(type==TrnaBoundaryFeatures.BoundaryType.START ?
			family.boundaryStartOutside : family.boundaryStopOutside);
		if(table.k!=9 || table.type!=type || table.insideCount!=inside || table.outsideCount!=outside){
			throw new IllegalArgumentException("G28 23S "+model+" "+type+" table geometry mismatch");
		}
	}

	private static String requireRrna23SEndpointResource(String resource){
		final String path=findNcrnaResource(resource);
		if(path==null || !new java.io.File(path).exists()){
			throw new IllegalArgumentException("Missing required 23S endpoint resource: "+resource);
		}
		return path;
	}

	private static int[] centeredOffsets(int radius){
		final int[] offsets=new int[2*radius+1];
		for(int i=0; i<offsets.length; i++){offsets[i]=i-radius;}
		return offsets;
	}

	/** Loads the paired, default-off 5.8S/LSU bundles. Explicit CLI paths still
	 * override the packaged resources, but plain {@code r58lsu=t} resolves the
	 * release-tier files from BBTools' normal resource namespace, matching the
	 * established RNase P/SRP/tRNA loading convention. */
	private static void loadR58LsuResources(){
		final int before=GeneCaller.ncrnaFamilies.size();
		try{
			addR58LsuFamily("r58", R58_KMERS_OVERRIDE, R58_CONSENSUS_OVERRIDE, R58_MODELS_OVERRIDE,
				R58_BOUNDARY_NN_ENABLED, R58_BOUNDARY_NET_OVERRIDE, R58_BOUNDARY_START_TABLE_OVERRIDE,
				R58_BOUNDARY_STOP_TABLE_OVERRIDE, R58_BOUNDARY_MARGIN_START, R58_BOUNDARY_MARGIN_STOP);
			addR58LsuFamily("lsu", LSU_KMERS_OVERRIDE, LSU_CONSENSUS_OVERRIDE, LSU_MODELS_OVERRIDE,
				LSU_BOUNDARY_NN_ENABLED, LSU_BOUNDARY_NET_OVERRIDE, LSU_BOUNDARY_START_TABLE_OVERRIDE,
				LSU_BOUNDARY_STOP_TABLE_OVERRIDE, LSU_BOUNDARY_MARGIN_START, LSU_BOUNDARY_MARGIN_STOP);
			if(GeneCaller.ncrnaFamilies.size()!=before+2){
				throw new IllegalArgumentException("r58lsu=t requires complete packaged or explicit 5.8S "+
					"and LSU consensus, HBM, and kmer resources");
			}
		}catch(RuntimeException e){
			while(GeneCaller.ncrnaFamilies.size()>before){GeneCaller.ncrnaFamilies.remove(GeneCaller.ncrnaFamilies.size()-1);}
			throw e;
		}
	}

	/** Preserve the paired caller's fixed shortlist, explicit boundary inputs and confidence margins. */
	private static void addR58LsuFamily(String name, String seeds, String consensus, String models,
			boolean boundary, String net, String start, String stop, float marginStart, float marginStop){
		assert(name.equals("r58") || name.equals("lsu")) : "Paired overrides and rollback apply only to 5.8S/eukLSU";
		final NcrnaFamilyRegistry.Entry p=NcrnaFamilyRegistry.get(name);
		final NcrnaFamilyLoader.Options options=unifiedFamilyOptions(name);
		options.resources.seeds=effectiveNcrnaSeedOverride(name, seeds);
		options.resources.consensus=explicitNcrnaResource(name, "consensus", consensus);
		options.resources.models=explicitNcrnaResource(name, "models", models);
		options.windowPad=resolveSweepPad(name, -1, p.windowPad);
		if(name.equals(NCRNA_FAMILY_FILTER)){
			if(NCRNA_CONSENSUS_OVERRIDE!=null){
				options.resources.consensus=explicitNcrnaResource(name,"consensus",NCRNA_CONSENSUS_OVERRIDE);
			}
			if(NCRNA_MODELS_OVERRIDE!=null){
				options.resources.models=explicitNcrnaResource(name,"models",NCRNA_MODELS_OVERRIDE);
			}
		}
		if(name.equals("r58") && R58_MINLEN_OVERRIDE>=0){options.minLen=R58_MINLEN_OVERRIDE;}
		options.idPass=resolveSweepFloat(name, NCRNA_ID_PASS_OVERRIDE, p.idPass);
		options.idBorderline=resolveSweepFloat(name, NCRNA_ID_BORDERLINE_OVERRIDE, p.idBorderline);
		options.hbmPass=resolveSweepFloat(name, NCRNA_HBM_PASS_OVERRIDE, p.hbmPass);
		options.collapse=resolveSweepFloat(name, NCRNA_COLLAPSE_FRAC_OVERRIDE, p.collapse);
		options.boundary=boundary;
		options.boundaryStartOffsets=effectiveBoundaryStartOffsets(name);
		options.boundaryStopOffsets=boundaryStopOffsets(name);
		options.boundaryMarginStart=marginStart;
		options.boundaryMarginStop=marginStop;
		options.boundaryMarginStartSet=options.boundaryMarginStopSet=true;
		if(boundary){
			// 5.8S uses its packaged shared-boundary roles; LSU retains explicit/legacy development resources.
			options.resources.boundary=name.equals("r58") ? explicitNcrnaResource(name, "boundary", net) :
				resolveBoundaryResource(name, "boundary_net.bbnet", net);
			options.resources.boundaryStart=name.equals("r58") ?
				explicitNcrnaResource(name, "boundary_start", start) :
				resolveBoundaryResource(name, "boundary_start_table.tsv", start);
			options.resources.boundaryStop=name.equals("r58") ?
				explicitNcrnaResource(name, "boundary_stop", stop) :
				resolveBoundaryResource(name, "boundary_stop_table.tsv", stop);
		}
		final NcrnaFamily loaded=NcrnaFamilyLoader.load(name, options, new FamilyResourceResolver());
		if(name.equals("r58")){R58_BOUNDARY_CONFIG.apply(loaded, boundary);}
		GeneCaller.ncrnaFamilies.add(loaded);
	}

	/** Loads the default-off 18S generic-family pilot bundle only from explicit paths —
	 * the r58lsu development pattern verbatim, single family. PILOT constants: the lsu row
	 * with pad resized for ~1.8kb 18S (unmeasured for 18S; harness measurements own the
	 * final values). */
	private static void loadS18DevelopmentResources(){
		requireS18Overrides();
		final int before=GeneCaller.ncrnaFamilies.size();
		try{
			final LongHashSet s18Kmers=loadEffectiveNcrnaKmerSet("s18", "s18_dev_17mers.fa", S18_KMERS_OVERRIDE, 17);
			requireNonemptyNcrnaKmerSet("s18", S18_KMERS_OVERRIDE, s18Kmers);
			requireNcrnaResource("s18", "consensus", S18_CONSENSUS_OVERRIDE);
			requireNcrnaResource("s18", "HBM", S18_MODELS_OVERRIDE);
			addNcrnaFamily("s18", S18_CONSENSUS_OVERRIDE, S18_MODELS_OVERRIDE, s18Kmers, 17, 60,
				resolveSweepPad("s18", -1, 1900), 7, 100, false, 0f, 0f, 0f, 1,
				0f, 1f, resolveSweepFloat("s18", NCRNA_ID_PASS_OVERRIDE, 0.60f),
				resolveSweepFloat("s18", NCRNA_ID_BORDERLINE_OVERRIDE, 0.55f),
				resolveSweepFloat("s18", NCRNA_HBM_PASS_OVERRIDE, 0.60f),
				resolveSweepFloat("s18", NCRNA_COLLAPSE_FRAC_OVERRIDE, 0.85f),
				boundaryStartOffsets("s18"), boundaryStopOffsets("s18"));
			if(GeneCaller.ncrnaFamilies.size()!=before+1){
				throw new IllegalArgumentException("s18=t requires complete explicit 18S consensus, HBM, "+
					"and kmer resources");
			}
			final NcrnaFamily f=GeneCaller.ncrnaFamilies.get(before);
			requireNcrnaLibraryModelAlignment(f.name, f.library, f.models, f.modelNames,
				S18_CONSENSUS_OVERRIDE, S18_MODELS_OVERRIDE);
		}catch(RuntimeException e){
			while(GeneCaller.ncrnaFamilies.size()>before){GeneCaller.ncrnaFamilies.remove(GeneCaller.ncrnaFamilies.size()-1);}
			throw e;
		}
	}

	private static void requireS18Overrides(){
		if(S18_KMERS_OVERRIDE==null || S18_CONSENSUS_OVERRIDE==null || S18_MODELS_OVERRIDE==null){
			throw new IllegalArgumentException("s18=t is development-only and requires explicit "+
				"s18kmers/s18consensus/s18models paths");
		}
	}

	private static void requireNcrnaResource(String family, String kind, String resource){
		final String path=findNcrnaResource(resource);
		if(path==null || !new java.io.File(path).isFile()){
			throw new IllegalArgumentException("r58lsu=t missing "+kind+" resource for "+family+": "+
				resource+" (resolved="+path+")");
		}
	}

	private static void requireNonemptyNcrnaKmerSet(String family, String resource, LongHashSet set){
		if(set==null || set.size()<1){
			throw new IllegalArgumentException("r58lsu=t has an empty kmer resource for "+family+": "+resource);
		}
	}

	static void requireNcrnaLibraryModelAlignment(String family, byte[][] library, consensus.BaseGraph[] models,
			String[] modelNames, String libResource, String modelResource){
		if(library==null || library.length<1 || models==null || models.length!=library.length
				|| modelNames==null || modelNames.length!=library.length){
			throw new IllegalArgumentException("r58lsu=t requires nonempty index-aligned consensus/HBM "+
				"resources for "+family);
		}
		String detail=findDuplicateOrEmptyToken("fasta", modelNames);
		if(detail==null){detail=findDuplicateOrEmptyToken("hbm", modelNamesOf(models));}
		if(detail!=null){
			throw new IllegalArgumentException("r58lsu=t requires unique nonempty consensus/HBM names for "+
				family+": "+detail);
		}
		for(int i=0; i<library.length; i++){
			if(!firstToken(modelNames[i]).equals(firstToken(models[i].name))){
				throw new IllegalArgumentException("r58lsu=t requires index-aligned consensus/HBM names for "+family
					+" at index "+i+": consensus="+libResource+", models="+modelResource);
			}
		}
	}

	/** Measured family-specific candidate windows. Kept in one factory used by family loading;
	 * unknown families fail loud so a future pipeline cannot silently inherit tRNA geometry. */
	public static int[] boundaryStartOffsets(String family){
		if(family.equals("r58")){
			return R58_BOUNDARY_CONFIG.offsets(true, R58BoundaryConfig.defaultOffsets(true));
		}
		if(family.equals("rnasep") || family.equals("srp_small") || family.equals("srp_large") || family.equals("tmrna")){
			return new int[]{-3,-2,-1,0,1,2};
		}
		if(family.equals("sixs_rf00013") || family.equals("sixs_rf01685")){
			return NcrnaFamilyRegistry.get(family).boundaryOffsets(true);
		}
		if(family.equals("r58") || family.equals("lsu") || family.equals("s18")){return new int[]{-3,-2,-1,0,1,2};}
		throw new IllegalArgumentException("No boundary-start offsets configured for ncRNA family: "+family);
	}

	/** Holds a family 5' coordinate fixed while testing stop-only refinement. */
	public static int[] effectiveBoundaryStartOffsets(String family){
		return ((family.equals("r58") && R58_BOUNDARY_3PRIME_ONLY)
			|| (family.equals("lsu") && LSU_BOUNDARY_3PRIME_ONLY))
			? new int[]{0} : boundaryStartOffsets(family);
	}

	public static int[] boundaryStopOffsets(String family){
		if(family.equals("r58")){
			return R58_BOUNDARY_CONFIG.offsets(false, R58BoundaryConfig.defaultOffsets(false));
		}
		if(family.equals("rnasep")){return new int[]{-1,0,1,2,3,4};}
		if(family.equals("srp_small") || family.equals("srp_large")){return new int[]{-2,-1,0,1,2,3};}
		if(family.equals("tmrna")){return new int[]{-3,-2,-1,0,1,2};}
		if(family.equals("sixs_rf00013") || family.equals("sixs_rf01685")){
			return NcrnaFamilyRegistry.get(family).boundaryOffsets(false);
		}
		if(family.equals("lsu")){return new int[]{-4,-3,-2,-1,0,1,2,3,4};}
		if(family.equals("r58") || family.equals("s18")){return new int[]{-3,-2,-1,0,1,2};}
		throw new IllegalArgumentException("No boundary-stop offsets configured for ncRNA family: "+family);
	}

	/** Parses and validates one padding-override CLI value (P1, 2026-08-28). Package-visible,
	 * factored out of parse() for direct testability without constructing a full CallGenes
	 * instance -- mirrors the validateNcrnaGateCombo/requireCompleteBoundaryResources pattern
	 * already used for the other C3 gates. */
	public static int parsePadOverride(String flagName, String value){
		final int pad=Integer.parseInt(value);
		if(pad<0){throw new IllegalArgumentException(flagName+" must be >=0: "+value);}
		return pad;
	}

	/** Resolves one family's effective window pad: the override if set (>=0), else the
	 * family's shipped default. -1 is the "unset" sentinel (0 is a legitimate override
	 * value, so it cannot double as "unset"). Package-visible for direct testability. */
	public static int resolvePad(int override, int shippedDefault){
		return override>=0 ? override : shippedDefault;
	}

	public static int resolveSweepPad(String family, int familyOverride, int shippedDefault){
		return ncrnaSweepTarget(family) && NCRNA_WINDOW_PAD_OVERRIDE>=0
			? NCRNA_WINDOW_PAD_OVERRIDE : resolvePad(familyOverride, shippedDefault);
	}

	static float resolveSweepFloat(String family, float override, float shippedDefault){
		return ncrnaSweepTarget(family) && setNonnegative(override, "ncRNA sweep override") ? override : shippedDefault;
	}

	static float resolveSweepScore(String family, float override, boolean overrideSet, float shippedDefault){
		return ncrnaSweepTarget(family) && scoreSet(override, overrideSet) ? override : shippedDefault;
	}

	/** Resolves an explicit per-family score before the legacy generic targeted-sweep
	 * override.  This permits all families' scores to be pinned in one run, avoiding
	 * cross-family arbitration confounding while retaining the old single-family CLI. */
	public static float resolveFamilyScore(String family, float familyOverride,
			boolean familyOverrideSet, float genericOverride, boolean genericOverrideSet, float shippedDefault){
		return scoreSet(familyOverride, familyOverrideSet) ? familyOverride
			: resolveSweepScore(family, genericOverride, genericOverrideSet, shippedDefault);
	}

	static float resolveFamilyFloat(String family, float familyOverride,
			float genericOverride, float shippedDefault){
		return setNonnegative(familyOverride, family+" override") ?
			familyOverride : resolveSweepFloat(family, genericOverride, shippedDefault);
	}

	private static boolean scoreSet(float value, boolean set){
		if(!Float.isFinite(value)){throw new IllegalArgumentException("Signed score override must be finite");}
		return set;
	}
	private static boolean setNonnegative(float value, String name){
		if(!Float.isFinite(value) || (value<0f && value!=-1f)){
			throw new IllegalArgumentException(name+" uses exact -1 for unset and finite nonnegative values when set");
		}
		return value>=0f;
	}

	/** Loads one family bundle from its own kmer-set resource file, with per-family index params. */
	/** Loads one family bundle, given an ALREADY-LOADED kmer set (for families that share one,
	 * e.g. srp_small/srp_large both seeding from srp_17mers.fa). Skips silently (no bundle added)
	 * if the library or kmer set resource can't be found -- see loadNcrnaResources' javadoc.
	 * C3 addition (G11, 2026-08-28): also attempts the family's boundary net/tables/models when
	 * NCRNA_BOUNDARY_NN_ENABLED -- resource names {@code <name>_boundary_net.bbnet},
	 * {@code <name>_boundary_start_table.tsv}, {@code <name>_boundary_stop_table.tsv}, plus the family's
	 * existing HBM model file, mirroring the tRNA boundary resource convention
	 * (?trna_boundary_net.bbnet etc.) one level down per family. STRICT, not tolerant, unlike
	 * the library/kmer-set resources above (Citan's correction, 2026-08-28): once Gate B is on,
	 * EVERY loaded family must have complete, index-aligned boundary resources or this method
	 * throws a RuntimeException naming the family, the missing/misaligned resource, and its
	 * path -- a silent per-family skip would let a benchmark report "boundary NN enabled" while
	 * actually only refining a subset of families, a methodologically invalid mixed on/off
	 * result. The library/kmer-set tolerance above is unrelated and unchanged: a family with no
	 * consensus library at all just doesn't load (visible as a missing family, not a silent
	 * partial-feature state). */
	private static void addNcrnaFamily(String name, String libResource, String modelResource,
			LongHashSet kmerSet, int kLong, int minLen, int windowPad,
			int indexK, int indexTopN, boolean adaptive,
			float adaptFloor, float adaptTopFrac, float adaptQFrac, int fixedMinHits,
			float scoreA, float scoreB, float idPass, float idBorderline,
			float hbmPass, float collapseFrac, int[] boundaryStartOffsets, int[] boundaryStopOffsets){
		addNcrnaFamily(name, libResource, modelResource, kmerSet, kLong, minLen, windowPad,
			indexK, indexTopN, adaptive, adaptFloor, adaptTopFrac, adaptQFrac, fixedMinHits,
			scoreA, scoreB, idPass, idBorderline, hbmPass, collapseFrac,
			boundaryStartOffsets, boundaryStopOffsets, NCRNA_BOUNDARY_NN_ENABLED,
			null, null, null, 0f, 0f);
	}

	/** Adds one family with an explicit family-scoped boundary gate and resources. */
	private static void addNcrnaFamily(String name, String libResource, String modelResource,
			LongHashSet kmerSet, int kLong, int minLen, int windowPad,
			int indexK, int indexTopN, boolean adaptive,
			float adaptFloor, float adaptTopFrac, float adaptQFrac, int fixedMinHits,
			float scoreA, float scoreB, float idPass, float idBorderline,
			float hbmPass, float collapseFrac, int[] boundaryStartOffsets, int[] boundaryStopOffsets,
			boolean boundaryEnabled, String boundaryNetOverride,
			String boundaryStartTableOverride, String boundaryStopTableOverride,
			float boundaryMarginStart, float boundaryMarginStop){
		if(kmerSet==null){return;}
		String libPath=findNcrnaResource(libResource);
		if(libPath==null || !new java.io.File(libPath).exists()){return;}
		byte[][] library=TrnaConsensusBuilder.loadLibrary(libPath);
		String[] modelNames=TrnaConsensusBuilder.lastLoadedNames;
		consensus.BaseGraph[] models=null;
		String modelPath=findNcrnaResource(modelResource);
		if(modelPath!=null && new java.io.File(modelPath).exists()){
			models=TrnaConsensusBuilder.loadModels(modelPath);
		}

		ml.CellNet boundaryNet=null;
		prok.TrnaBoundaryFeatures.NinemerTable boundaryStartTable=null, boundaryStopTable=null;
		int boundaryStartInside=-1, boundaryStartOutside=-1, boundaryStopInside=-1, boundaryStopOutside=-1;
		float boundaryMeanLen=0f;
		//Citan's correction (2026-08-28): Gate B must NEVER silently degrade. The original
		//version of this block tolerantly skipped boundary loading per-family when a resource
		//was missing -- reasonable for the LIBRARY/MODEL resources above (a family with no
		//consensus library genuinely can't be called at all, and that's already visible as a
		//missing family), but WRONG for boundary resources under Gate B specifically: a
		//benchmark run reports "boundary NN enabled" as a single flag, and a silent per-family
		//skip would produce a MIXED on/off result reported as fully enabled -- exactly the kind
		//of methodologically-invalid comparison Citan flagged. So once Gate B is on, EVERY
		//family that loads (via Gate A) MUST get complete boundary resources, or the whole run
		//fails loud identifying which family and which paths are missing -- not a per-family
		//silent fallback.
		if(boundaryEnabled){
			String netPath=resolveBoundaryResource(name, "boundary_net.bbnet", boundaryNetOverride);
			String startTablePath=resolveBoundaryResource(name, "boundary_start_table.tsv", boundaryStartTableOverride);
			String stopTablePath=resolveBoundaryResource(name, "boundary_stop_table.tsv", boundaryStopTableOverride);
			final boolean netOk=(netPath!=null && new java.io.File(netPath).exists());
			final boolean startOk=(startTablePath!=null && new java.io.File(startTablePath).exists());
			final boolean stopOk=(stopTablePath!=null && new java.io.File(stopTablePath).exists());
			requireCompleteBoundaryResources(name, netPath, startTablePath, stopTablePath, netOk, startOk, stopOk,
				models, library, modelNames, libPath, modelPath);
			boundaryNet=NcrnaBoundaryScorer.load(netPath);
			TrnaNinemerTableBuilder.LoadedTable lt1=TrnaNinemerTableBuilder.loadTable(startTablePath);
			TrnaNinemerTableBuilder.LoadedTable lt2=TrnaNinemerTableBuilder.loadTable(stopTablePath);
			if(lt1.type!=prok.TrnaBoundaryFeatures.BoundaryType.START){
				throw new IllegalArgumentException(name+" boundary start table has type "+lt1.type+": "+startTablePath);
			}
			if(lt2.type!=prok.TrnaBoundaryFeatures.BoundaryType.STOP){
				throw new IllegalArgumentException(name+" boundary stop table has type "+lt2.type+": "+stopTablePath);
			}
			boundaryStartTable=lt1.table; boundaryStartInside=lt1.insideCount; boundaryStartOutside=lt1.outsideCount;
			boundaryStopTable=lt2.table; boundaryStopInside=lt2.insideCount; boundaryStopOutside=lt2.outsideCount;
			boundaryMeanLen=medianLength(library);
		}
		final IndexOverrides overrides=familyIndexOverrides(name);
		// euk5S's selected policy ranks the full actual library; explicit sweeps
		// still override below, and other families keep their measured limits.
		if(name.equals("euk5S")){
			if(library.length<1){
				throw new IllegalArgumentException("Incompatible euk5S consensus resource: empty library: "
					+libPath);
			}
			indexTopN=library.length;
		}
		indexK=resolveFamilyInt(name,overrides.k,NCRNA_INDEX_K_OVERRIDE,indexK);
		indexTopN=resolveFamilyInt(name,overrides.topN,NCRNA_INDEX_TOP_N_OVERRIDE,indexTopN);
		fixedMinHits=resolveFamilyInt(name,overrides.minHits,NCRNA_INDEX_MIN_HITS_OVERRIDE,fixedMinHits);
		adaptive=resolveFamilyBoolean(name,overrides.adaptive,NCRNA_ADAPTIVE_MINHITS_OVERRIDE,adaptive);
		adaptFloor=resolveFamilyFloat(name,overrides.floor,NCRNA_ADAPT_FLOOR_OVERRIDE,adaptFloor);
		adaptTopFrac=resolveFamilyFloat(name,overrides.topFrac,NCRNA_ADAPT_TOPFRAC_OVERRIDE,adaptTopFrac);
		adaptQFrac=resolveFamilyFloat(name,overrides.qFrac,NCRNA_ADAPT_QFRAC_OVERRIDE,adaptQFrac);
		TrnaKmerIndex.validateConfiguration(indexK,adaptFloor,adaptTopFrac,adaptQFrac,fixedMinHits);
		TrnaKmerIndex.validateTopN(indexTopN);
		if(name.equals("r58") && R58_MINLEN_OVERRIDE>=0){minLen=R58_MINLEN_OVERRIDE;}
		final NcrnaFamily family=new NcrnaFamily(name, library, models, modelNames, kmerSet, kLong, minLen, windowPad,
			indexK, indexTopN, adaptive, adaptFloor, adaptTopFrac, adaptQFrac, fixedMinHits,
			scoreA, scoreB, idPass, idBorderline, hbmPass, collapseFrac,
			boundaryNet, boundaryNet, boundaryStartTable, boundaryStopTable,
			boundaryStartInside, boundaryStartOutside, boundaryStopInside, boundaryStopOutside,
			boundaryMeanLen, boundaryStartOffsets, boundaryStopOffsets,
			boundaryMarginStart, boundaryMarginStop);
		family.voteSlack=(name.equalsIgnoreCase("lsu") || name.equalsIgnoreCase("23S") ? 150 : 60);
		GeneCaller.ncrnaFamilies.add(family);
	}

	private static String resolveBoundaryResource(String family, String suffix, String override){
		return override==null ? Data.findPath("?"+family+"_"+suffix, false) : findNcrnaResource(override);
	}

	/** Prefers compact packaged models; explicit caller overrides never pass through here. */
	public static String defaultNcrnaModel(String legacy){
		return defaultNcrnaModel(legacy, true);
	}

	/** Generic ncRNA loading historically honors CWD files; tRNA searches only resource roots. */
	public static String defaultNcrnaModel(String legacy, boolean honorWorkingDirectory){
		assert(legacy!=null && legacy.endsWith(".hbm")) : "Compact alternatives require a legacy .hbm resource name";
		if(honorWorkingDirectory && new File(legacy).exists()){return legacy;}
		final String compact=Data.findPath("?"+legacy+"c", false);
		if(compact==null){return legacy;}
		final String prior=Data.findPath("?"+legacy, false);
		// A global compact copy must not displace an explicitly installed local model.
		return prior!=null && modelResourceRank(prior)<modelResourceRank(compact) ? legacy : compact;
	}

	/** Matches Data.findPath's location order across the two model-format names. */
	private static int modelResourceRank(String path){
		assert(path!=null) : "Only resolved model paths have a search-location rank";
		final String normalized=path.replace('\\', '/');
		if(normalized.startsWith("jar:")){return 2;}
		final String parent=normalized.substring(0, normalized.lastIndexOf('/')+1);
		if(parent.equals(Data.RESOURCES().replace('\\', '/'))){return 0;}
		if(parent.equals(Data.ROOT().replace('\\', '/'))){return 1;}
		if(parent.equals(Data.DORI_RESOURCES.replace('\\', '/'))){return 3;}
		if(parent.equals(Data.NERSC_RESOURCES.replace('\\', '/'))){return 4;}
		return 2;//Other classpath resources precede cluster fallbacks.
	}

	/** Resolves a literal development/sweep path when it exists or names a path, otherwise
	 * resolves the normal shipped resource name. This keeps production names unchanged while
	 * making a complete consensus/HBM A/B reproducible without swapping files between runs. */
	private static String findNcrnaResource(String pathOrResource){
		if(pathOrResource==null){return null;}
		final java.io.File f=new java.io.File(pathOrResource);
		if(f.exists() || pathOrResource.indexOf('/')>=0 || pathOrResource.indexOf('\\')>=0){return pathOrResource;}
		return Data.findPath("?"+pathOrResource, false);
	}

	/** Gate B's fail-loud resource-completeness+alignment check (Citan's corrections,
	 * 2026-08-28), factored out of addNcrnaFamily into its own directly
	 * testable method: given the already-resolved net/table existence flags and the loaded
	 * library/models/modelNames, throws a RuntimeException naming the family and every
	 * failing check if boundary resources are incomplete OR the library/model pairing is
	 * uncheckable/misaligned; returns silently (no exception) if everything is complete and
	 * verified aligned. Public to support the relocated CallGenesNcrnaGateTest --
	 * not part of any public API contract.
	 *
	 * <p>Checks, in order: (1) net/start-table/stop-table files exist; (2) models and
	 * modelNames are both non-null and length-matched to library (a malformed resource that
	 * failed to parse any names/models is caught here, before touching index i); (3) neither
	 * side's first-whitespace-token-normalized names contain an empty token or a duplicate
	 * (Citan's uniqueness requirement -- a duplicate could hide a reorder behind a false
	 * per-index "match"); (4) per-index normalized-name equality between the FASTA header
	 * (modelNames[i]) and the HBM model name (models[i].name). First-token normalization
	 * (not raw full-string equality) specifically to stay immune to the global trd=/
	 * trimreaddescription flag, which truncates modelNames[i] (Read.id) but never touches
	 * models[i].name (the HBM parser doesn't go through Read parsing at all) -- see the call
	 * site's original comment history for the full trace, preserved here rather than
	 * duplicated at both the call site and this method. */
	public static void requireCompleteBoundaryResources(String name, String netPath, String startTablePath,
			String stopTablePath, boolean netOk, boolean startOk, boolean stopOk,
			consensus.BaseGraph[] models, byte[][] library, String[] modelNames,
			String libPath, String modelPath){
		final boolean countsOk=(models!=null && models.length==library.length
			&& modelNames!=null && modelNames.length==library.length);
		String duplicateDetail=null;
		if(countsOk){
			duplicateDetail=findDuplicateOrEmptyToken("fasta", modelNames);
			if(duplicateDetail==null){duplicateDetail=findDuplicateOrEmptyToken("hbm", modelNamesOf(models));}
		}
		final int[] mismatchIndex={-1};
		if(countsOk && duplicateDetail==null){
			for(int i=0; i<library.length; i++){
				final String fastaTok=firstToken(modelNames[i]);
				final String hbmTok=firstToken(models[i].name);
				if(!fastaTok.equals(hbmTok)){mismatchIndex[0]=i; break;}
			}
		}
		final boolean modelsOk=(countsOk && duplicateDetail==null && mismatchIndex[0]<0);
		if(!netOk || !startOk || !stopOk || !modelsOk){
			final String indexDetail=(!countsOk ? "count mismatch"
				: duplicateDetail!=null ? "normalized-token uniqueness violated: "+duplicateDetail
				: mismatchIndex[0]>=0 ? "index "+mismatchIndex[0]+" name mismatch: fasta='"
					+modelNames[mismatchIndex[0]]+"' vs hbm='"+models[mismatchIndex[0]].name+"'"
				: "ok");
			throw new RuntimeException("ncrnaboundarynet=t is on but family '"+name+"' is missing required "
				+"boundary resources, or its library/model pairing is invalid -- refusing to run a mixed "
				+"on/off benchmark silently. "
				+"net("+(name+"_boundary_net.bbnet")+")="+netPath+" exists="+netOk+"; "
				+"startTable("+(name+"_boundary_start_table.tsv")+")="+startTablePath+" exists="+startOk+"; "
				+"stopTable("+(name+"_boundary_stop_table.tsv")+")="+stopTablePath+" exists="+stopOk+"; "
				+"models="+(models==null ? "null" : models.length+" entries")+" vs library="+library.length
				+" entries; per-index name alignment ("+libPath+" vs "+modelPath+"): "+indexDetail+". "
				+"Stage all four resources for this family (net, start table, stop table, an HBM model "
				+"file index-aligned with the consensus library), or turn ncrnaboundarynet=f off.");
		}
	}

	/** Resolves+loads one kmer-set resource via ProkObject's shared "?prefix_kmers.fa[.gz]"
	 * logic, or null (with a stderr note, matching loadLongKmersByType's own behavior) if
	 * the resource isn't staged. kmerResource already includes the {@code _<k>mers.fa} suffix, so
	 * this strips it back to the bare prefix ProkObject.loadLongKmersByType expects. */
	private static LongHashSet loadNcrnaKmerSet(String kmerResource, int kLong){
		final String suffix="_"+kLong+"mers.fa";
		if(!kmerResource.endsWith(suffix)){
			throw new RuntimeException("kmerResource '"+kmerResource+"' doesn't match expected suffix '"+suffix+"'");
		}
		final String prefix=kmerResource.substring(0, kmerResource.length()-suffix.length());
		return ProkObject.loadLongKmersByType(kLong, prefix);
	}

	/** Loads a sweep's explicit kmer FASTA, or the normal shipped resource when unset. */
	private static LongHashSet loadEffectiveNcrnaKmerSet(String family, String shippedResource,
			String familyOverride, int kLong){
		final String path=effectiveNcrnaSeedOverride(family, familyOverride);
		if(path==null){return loadNcrnaKmerSet(shippedResource, kLong);}
		java.io.File f=new java.io.File(path);
		if(!f.isFile()){
			throw new IllegalArgumentException("ncRNA kmer file not found for "+family+": "+path);
		}
		LongHashSet set=ProkObject.loadLongKmers(path, kLong);
		if(set==null || set.size()<1){
			throw new IllegalArgumentException("ncRNA kmer file is empty for "+family+": "+path);
		}
		if(ProkObject.verbose){
			System.err.println("Loaded "+set.size()+" "+family+" "+kLong+"-mers from explicit sweep file "+path);
		}
		return set;
	}
	private static String effectiveNcrnaSeedOverride(String family, String familyOverride){
		assert(family!=null) : "Sweep seed overrides are family-scoped; null would change unselected callers";
		return ncrnaSweepTarget(family) && NCRNA_KMERS_OVERRIDE!=null ? NCRNA_KMERS_OVERRIDE : familyOverride;
	}

	public static String parseNcrnaFamily(String value){
		if(value==null){throw new IllegalArgumentException("ncrnafamily requires a value");}
		String s=value.toLowerCase().replace('-', '_');
		if(s.equals("rnase_p")){s="rnasep";}
		else if(s.equals("srpsmall")){s="srp_small";}
		else if(s.equals("srplarge")){s="srp_large";}
		else if(s.equals("tm_rna") || s.equals("ssra")){s="tmrna";}
		if(s.equals("euk5s")){return "euk5S";}
		final NcrnaFamilyRegistry.OptIn selected=NcrnaFamilyRegistry.optIn(s);
		if(selected!=null){return selected.policy.id;}
		if(!s.equals("rnasep") && !s.equals("srp_small") && !s.equals("srp_large") && !s.equals("tmrna")
				&& !s.equals("sixs_rf00013") && !s.equals("sixs_rf01685") && !s.equals("r58") && !s.equals("lsu")
				&& !s.equals("s18") && !s.equals("fmn") && !s.equals("sam1") && !s.equals("tpp")
				&& !s.equals("glycine") && !NcrnaFamilyRegistry.isCobalamin(s)){
			throw new IllegalArgumentException("ncrnafamily must name rnasep, srp_small, srp_large, "+
				"tmrna, sixs_rf00013, sixs_rf01685, r58, lsu, s18, fmn, sam1, tpp, glycine, "+
				"cobalamin or one cobalamin_rf member, or euk5S: "+value);
		}
		return s;
	}

	public static float defaultNcrnaIdPass(String family){
		final NcrnaFamilyRegistry.OptIn selected=NcrnaFamilyRegistry.optIn(family);
		if(selected!=null){return selected.policy.idPass;}
		if("glycine".equals(family)){return NcrnaFamilyRegistry.get(family).idPass;}
		if("fmn".equals(family) || "sam1".equals(family) || "tpp".equals(family)){
			return NcrnaFamilyRegistry.get(family).idPass;
		}
		if(NcrnaFamilyRegistry.isCobalamin(family)){return NcrnaFamilyRegistry.get(family).idPass;}
		if(family.equals("euk5S")){return .68f;}
		if(family.equals("rnasep")){return 0.65f;}
		if(family.equals("srp_small") || family.equals("srp_large")){return 0.70f;}
		if(family.equals("tmrna")){return 0.62f;}
		if(family.equals("sixs_rf00013") || family.equals("sixs_rf01685")){return 0.70f;}
		if(family.equals("r58") || family.equals("lsu") || family.equals("s18")){return 0.60f;}
		throw new IllegalArgumentException("No default idpass for ncRNA family: "+family);
	}

	public static float defaultNcrnaIdBorderline(String family){
		final NcrnaFamilyRegistry.OptIn selected=NcrnaFamilyRegistry.optIn(family);
		if(selected!=null){return selected.policy.idBorderline;}
		if("glycine".equals(family)){return NcrnaFamilyRegistry.get(family).idBorderline;}
		if("fmn".equals(family) || "sam1".equals(family) || "tpp".equals(family)){
			return NcrnaFamilyRegistry.get(family).idBorderline;
		}
		if(NcrnaFamilyRegistry.isCobalamin(family)){return NcrnaFamilyRegistry.get(family).idBorderline;}
		if(family.equals("euk5S")){return .68f;}
		if(family.equals("rnasep")){return 0.58f;}
		if(family.equals("srp_small") || family.equals("srp_large")){return 0.64f;}
		if(family.equals("tmrna")){return 0.60f;}
		if(family.equals("sixs_rf00013")){return 0.60f;}
		if(family.equals("sixs_rf01685")){return 0.70f;}
		if(family.equals("r58")){return 0.60f;}
		if(family.equals("s18")){return 0.55f;}
		if(family.equals("lsu")){return 0.54f;}
		throw new IllegalArgumentException("No default idborderline for ncRNA family: "+family);
	}

	static float parseFiniteFloat(String flagName, String value){
		final float x=Float.parseFloat(value);
		if(!Float.isFinite(x)){throw new IllegalArgumentException(flagName+" must be finite: "+value);}
		return x;
	}

	private static double parseOverlapPower(final String flag, final String value){
		final double power=NcrnaNumbers.doubleValue(flag, value);
		if(!Double.isFinite(power) || power<0){
			throw new IllegalArgumentException(flag+" must be finite and nonnegative: "+value);
		}
		return power;
	}

	private static int parseNonnegativeInt(final String flag, final String value){
		final int count=NcrnaNumbers.intValue(flag, value);
		if(count<0){throw new IllegalArgumentException(flag+" must be nonnegative: "+value);}
		return count;
	}

	static float parseUnitFloat(String flagName, String value){
		final float x=parseFiniteFloat(flagName, value);
		if(x<0 || x>1){throw new IllegalArgumentException(flagName+" must be in [0,1]: "+value);}
		return x;
	}
	/** The generic family registry uses1.01 to disable HBM acceptance without changing identity gates. */
	public static float parseHbmThreshold(String flagName, String value){
		final float x=parseFiniteFloat(flagName, value);
		if(x<0 || x>1 && x!=1.01f){
			throw new IllegalArgumentException(flagName+" must be in [0,1], or1.01 to disable HBM acceptance: "+value);
		}
		return x;
	}

	static boolean ncrnaSweepTarget(String name){
		return NCRNA_FAMILY_FILTER!=null && (NCRNA_FAMILY_FILTER.equals(name)
			|| NCRNA_FAMILY_FILTER.equals("cobalamin") && NcrnaFamilyRegistry.isCobalamin(name));
	}

	public static int parseSweepInt(String flag, String value, int min, int max){
		final long x;
		try{x=Parse.parseKMG(value);}
		catch(RuntimeException e){
			throw new IllegalArgumentException(flag+" requires an integer in ["+min+","+max+"]: "+value,e);
		}
		if(x<min || x>max){throw new IllegalArgumentException(flag+" must be in ["+min+","+max+"]: "+value);}
		return (int)x;
	}

	static int resolveSweepInt(String family, int override, int shippedDefault){
		return ncrnaSweepTarget(family) && override>=0 ? override : shippedDefault;
	}

	static int resolveFamilyInt(String family,int specific,int generic,int shippedDefault){
		return specific>=0 ? specific : resolveSweepInt(family,generic,shippedDefault);
	}
	static boolean resolveFamilyBoolean(String family,Boolean specific,Boolean generic,boolean shippedDefault){
		return specific!=null ? specific : ncrnaSweepTarget(family) && generic!=null ? generic : shippedDefault;
	}
	static float parseNonnegativeFloat(String flag,String value){
		final float x=parseFiniteFloat(flag,value);
		if(x<0){throw new IllegalArgumentException(flag+" must be >=0: "+value);}
		return x;
	}

	/** Only the historical R58/LSU prefixes select a specific family; generic overrides
	 * still require ncrnafamily. Specific overrides take precedence, as for score controls. */
	public static boolean parseFamilyIndexOverride(String flag,String value){
		final String s=flag.toLowerCase(java.util.Locale.ROOT);
		final IndexOverrides o;
		if(s.startsWith("r58ncrna")){o=R58_INDEX_OVERRIDES;}
		else if(s.startsWith("lsuncrna")){o=LSU_INDEX_OVERRIDES;}
		else{return false;}
		final String suffix=s.substring(8);
		if(suffix.equals("indexk") || suffix.equals("mapk")){o.k=parseSweepInt(flag,value,1,15);}
		else if(suffix.equals("indextopn")){o.topN=parseSweepInt(flag,value,1,Integer.MAX_VALUE);}
		else if(suffix.equals("indexminhits") || suffix.equals("fixedminhits")){
			o.minHits=parseSweepInt(flag,value,0,Integer.MAX_VALUE);
		}else if(suffix.equals("adaptiveminhits") || suffix.equals("adaptiveshortlist")){
			o.adaptive=Parse.parseBoolean(value);
		}
		else if(suffix.equals("adaptfloor")){o.floor=parseNonnegativeFloat(flag,value);}
		else if(suffix.equals("adapttopfrac")){o.topFrac=parseNonnegativeFloat(flag,value);}
		else if(suffix.equals("adaptqfrac")){o.qFrac=parseNonnegativeFloat(flag,value);}
		else{return false;}
		return true;
	}
	private static IndexOverrides familyIndexOverrides(String family){
		return family.equals("r58") ? R58_INDEX_OVERRIDES : family.equals("lsu") ? LSU_INDEX_OVERRIDES : NO_INDEX_OVERRIDES;
	}
	static final class IndexOverrides{
		int k=-1,topN=-1,minHits=-1;
		Boolean adaptive=null;
		float floor=-1f,topFrac=-1f,qFrac=-1f;
		boolean isSet(){return k>=0 || topN>=0 || minHits>=0 || adaptive!=null
			|| floor>=0 || topFrac>=0 || qFrac>=0;}
	}

	/** The additive root option is confined to the ordinary shared-boundary builder families.
	 * Typed roots for unrelated families remain independent. Reject reuse of cached families
	 * rather than silently ignoring an explicitly requested resource directory.
	 */
	private static void validateSelectedFamilyRoot(){
		if(!GeneCaller.ncrnaFamilies.isEmpty()){
			for(final NcrnaFamilyRegistry.OptIn selected:NCRNA_OPT_IN){
				final String id=selected.policy.id;
				if(pairedResourceRoot(id)!=null){
					throw new IllegalStateException(id+"root requires loading fresh family resources");
				}
			}
		}
		if(NCRNA_FAMILY_ROOT==null){
			return;
		}
		if(NCRNA_FAMILY_FILTER==null){
			throw new IllegalArgumentException("ncrnafamilyroot requires one shared-boundary ncrnafamily");
		}
		final String name=NcrnaFamilyRegistry.sharedBoundaryMember(NCRNA_FAMILY_FILTER).id;
		final String typed=name.equals("fmn") ? FMN_RESOURCE_ROOT : name.equals("sam1") ? SAM1_RESOURCE_ROOT
			: name.equals("tpp") ? TPP_RESOURCE_ROOT : name.equals("glycine") ? GLYCINE_RESOURCE_ROOT
			: NcrnaFamilyRegistry.isCobalamin(name) ? COBALAMIN_RESOURCE_ROOT : pairedResourceRoot(name);
		if(typed!=null){
			throw new IllegalArgumentException("Do not combine ncrnafamilyroot with the typed resource root for "+name);
		}
		if(!GeneCaller.ncrnaFamilies.isEmpty()){
			throw new IllegalStateException("ncrnafamilyroot requires loading fresh family resources, "+
				"not reusing cached families");
		}
	}

	/** Rejects ambiguous global overrides and logically inverted identity thresholds. */
	public static void validateNcrnaSweepOverrides(){
		validateNcrnaOptInSelection();
		validateSelectedFamilyRoot();
		if(ncrnaCallerPolicy!=null && !GeneCaller.ncrnaFamilies.isEmpty()){
			throw new IllegalStateException("ncrnapolicy requires fresh family resources, not an already loaded caller roster");
		}
		if(NCRNA_CONSENSUS_OVERRIDE!=null || NCRNA_MODELS_OVERRIDE!=null){
			if(NCRNA_CONSENSUS_OVERRIDE==null || NCRNA_MODELS_OVERRIDE==null || NCRNA_FAMILY_FILTER==null){
				throw new IllegalArgumentException("ncrnaconsensus and ncrnamodels require paired files and one ncrnafamily");
			}
			NcrnaFamilyRegistry.modelOverrideMember(NCRNA_FAMILY_FILTER);
		}
		final NcrnaFamilyRegistry.Entry tm=NcrnaFamilyRegistry.get("tmrna");
		NcrnaScavenger.validateTmrnaRescueMargins(resolveSweepFloat("tmrna",NCRNA_ID_PASS_OVERRIDE,tm.idPass),
			resolveSweepFloat("tmrna",NCRNA_HBM_PASS_OVERRIDE,tm.hbmPass),TMRNA_RESCUE_ID_MARGIN,TMRNA_RESCUE_HBM_MARGIN);
		final boolean euk5s=ncrnaSweepTarget("euk5S");
		final boolean cobalamin=NcrnaFamilyRegistry.isCobalamin(NCRNA_FAMILY_FILTER);
		final boolean fmn="fmn".equals(NCRNA_FAMILY_FILTER);
		final boolean sam1="sam1".equals(NCRNA_FAMILY_FILTER);
		final boolean tpp="tpp".equals(NCRNA_FAMILY_FILTER);
		final boolean glycine="glycine".equals(NCRNA_FAMILY_FILTER);
		if(NCRNA_SEED_MIN_HITS_OVERRIDE==0){throw new IllegalArgumentException("ncrnaseedminhits must be >=1");}
		if(NCRNA_SEED_MIN_HITS_OVERRIDE>=0 && !euk5s && !cobalamin && !fmn && !sam1 && !tpp && !glycine
				&& NcrnaFamilyRegistry.optIn(NCRNA_FAMILY_FILTER)==null){
			throw new IllegalArgumentException("ncrnaseedminhits requires ncrnafamily=euk5S, fmn, "+
				"sam1, tpp, glycine, a cobalamin group/member or an optional paired family");
		}
		final boolean eukControls=NCRNA_MAX_LEN_OVERRIDE>=0
			|| NCRNA_STRICT_INDEX_OVERRIDE!=null || NCRNA_RANKED_FALLBACK_OVERRIDE!=null;
		if(eukControls && !euk5s){
			throw new IllegalArgumentException("ncRNA index/length controls currently require ncrnafamily=euk5S");
		}
		if(euk5s && !(EUK5S_ENABLED || (RRNA17_ENABLED && ("euk".equals(RRNA17_PROFILE) || "euk5s".equals(RRNA17_PROFILE))))){
			throw new IllegalArgumentException("ncrnafamily=euk5S requires euk5s=t, rrna17=euk, or rrna17=euk5s");
		}
		if(EUK5S_ENABLED && euk5s && NCRNA_SEED_MIN_HITS_OVERRIDE>=0 && NCRNA_SEED_MIN_HITS_OVERRIDE<2){
			throw new IllegalArgumentException("euk5s=t requires ncrnaseedminhits>=2");
		}
		if(euk5s && NCRNA_HBM_PASS_OVERRIDE>=0){
			throw new IllegalArgumentException("euk5S has no HBM resource; ncrnahbmpass would have no effect");
		}
		final boolean anyGenericOverride=NCRNA_KMERS_OVERRIDE!=null || NCRNA_WINDOW_PAD_OVERRIDE>=0
			|| NCRNA_ID_PASS_OVERRIDE>=0 || NCRNA_ID_BORDERLINE_OVERRIDE>=0
			|| NCRNA_HBM_PASS_OVERRIDE>=0 || scoreSet(NCRNA_SCORE_A_OVERRIDE, NCRNA_SCORE_A_OVERRIDE_SET)
			|| scoreSet(NCRNA_SCORE_B_OVERRIDE, NCRNA_SCORE_B_OVERRIDE_SET) || NCRNA_COLLAPSE_FRAC_OVERRIDE>=0
			|| hasNcrnaIndexOverride();
		final boolean anyFamilyKmers=RNASEP_KMERS_OVERRIDE!=null || SRPSMALL_KMERS_OVERRIDE!=null
			|| SRPLARGE_KMERS_OVERRIDE!=null || TMRNA_KMERS_OVERRIDE!=null
			|| SIXS_RF00013_KMERS_OVERRIDE!=null || SIXS_RF01685_KMERS_OVERRIDE!=null
			|| R58_KMERS_OVERRIDE!=null || LSU_KMERS_OVERRIDE!=null || S18_KMERS_OVERRIDE!=null;
		final boolean anyFamilyPad=RNASEP_PAD_OVERRIDE>=0 || SRPSMALL_PAD_OVERRIDE>=0 || SRPLARGE_PAD_OVERRIDE>=0;
		final boolean anyTmrnaModels=TMRNA_CONSENSUS_OVERRIDE!=null || TMRNA_MODELS_OVERRIDE!=null;
		final boolean anyTmrnaOverride=TMRNA_KMERS_OVERRIDE!=null || anyTmrnaModels || TMRNA_PAD_OVERRIDE>=0
			|| scoreSet(TMRNA_SCORE_A_OVERRIDE, TMRNA_SCORE_A_OVERRIDE_SET)
			|| scoreSet(TMRNA_SCORE_B_OVERRIDE, TMRNA_SCORE_B_OVERRIDE_SET)
			|| (TMRNA_RESCUE_ID_MARGIN_EXPLICIT && TMRNA_RESCUE_ID_MARGIN!=0f)
			|| (TMRNA_RESCUE_HBM_MARGIN_EXPLICIT && TMRNA_RESCUE_HBM_MARGIN!=0f);
		final boolean anySixsOverride=SIXS_RF00013_KMERS_OVERRIDE!=null || SIXS_RF01685_KMERS_OVERRIDE!=null
			|| SIXS_RF00013_PAD_OVERRIDE>=0 || SIXS_RF01685_PAD_OVERRIDE>=0;
		final boolean anyR58LsuOverride=R58_KMERS_OVERRIDE!=null || R58_CONSENSUS_OVERRIDE!=null || R58_MODELS_OVERRIDE!=null
			|| LSU_KMERS_OVERRIDE!=null || LSU_CONSENSUS_OVERRIDE!=null || LSU_MODELS_OVERRIDE!=null
			|| R58_MINLEN_OVERRIDE>=0 || R58_INDEX_OVERRIDES.isSet() || LSU_INDEX_OVERRIDES.isSet();
		final boolean anyFamilyScores=scoreSet(RNASEP_SCORE_A_OVERRIDE, RNASEP_SCORE_A_OVERRIDE_SET)
			|| scoreSet(RNASEP_SCORE_B_OVERRIDE, RNASEP_SCORE_B_OVERRIDE_SET)
			|| scoreSet(SRPSMALL_SCORE_A_OVERRIDE, SRPSMALL_SCORE_A_OVERRIDE_SET)
			|| scoreSet(SRPSMALL_SCORE_B_OVERRIDE, SRPSMALL_SCORE_B_OVERRIDE_SET)
			|| scoreSet(SRPLARGE_SCORE_A_OVERRIDE, SRPLARGE_SCORE_A_OVERRIDE_SET)
			|| scoreSet(SRPLARGE_SCORE_B_OVERRIDE, SRPLARGE_SCORE_B_OVERRIDE_SET)
			|| scoreSet(TMRNA_SCORE_A_OVERRIDE, TMRNA_SCORE_A_OVERRIDE_SET)
			|| scoreSet(TMRNA_SCORE_B_OVERRIDE, TMRNA_SCORE_B_OVERRIDE_SET);
		if(NCRNA_FAMILY_FILTER!=null && !euk5s && !NCRNA_FAMILIES_ENABLED){
			throw new IllegalArgumentException("ncrnafamily requires ncrna=t");
		}
		if("rnasep".equals(NCRNA_FAMILY_FILTER) && !RNASEP_ENABLED){
			throw new IllegalArgumentException("ncrnafamily=rnasep requires rnasep=t");
		}
		if(NCRNA_FAMILY_FILTER!=null && NCRNA_FAMILY_FILTER.startsWith("srp_") && !SRP_ENABLED){
			throw new IllegalArgumentException("An SRP ncrnafamily requires srp=t");
		}
		if(NCRNA_FAMILY_FILTER!=null && NCRNA_FAMILY_FILTER.equals("tmrna") && !TMRNA_ENABLED){
			throw new IllegalArgumentException("ncrnafamily=tmrna requires tmrna=t");
		}
		if(NCRNA_FAMILY_FILTER!=null && NCRNA_FAMILY_FILTER.startsWith("sixs_") && !SIXS_ENABLED){
			throw new IllegalArgumentException("a sixS ncrnafamily requires sixs=t");
		}
		if(NcrnaFamilyRegistry.isCobalamin(NCRNA_FAMILY_FILTER) && !COBALAMIN_ENABLED){
			throw new IllegalArgumentException("A cobalamin group or subfamily sweep requires cobalamin=t");
		}
		if(fmn && !FMN_ENABLED){throw new IllegalArgumentException("An FMN sweep requires fmn=t");}
		if(sam1 && !SAM1_ENABLED){throw new IllegalArgumentException("A SAM-I sweep requires sam1=t");}
		if(tpp && !TPP_ENABLED){throw new IllegalArgumentException("A TPP sweep requires tpp=t");}
		if(glycine && !GLYCINE_ENABLED){throw new IllegalArgumentException("A glycine sweep requires glycine=t");}
		if(NCRNA_FAMILY_FILTER!=null &&
				(NCRNA_FAMILY_FILTER.equals("r58") || NCRNA_FAMILY_FILTER.equals("lsu")) &&
				!R58LSU_ENABLED){
			throw new IllegalArgumentException("an r58/lsu ncrnafamily requires r58lsu=t");
		}
		if(NCRNA_FAMILY_FILTER!=null && NCRNA_FAMILY_FILTER.equals("s18") && !S18_ENABLED){
			throw new IllegalArgumentException("ncrnafamily=s18 requires s18=t");
		}
		if(anyFamilyKmers && !NCRNA_FAMILIES_ENABLED){
			throw new IllegalArgumentException("family ncRNA kmer overrides require ncrna=t");
		}
		if(anyFamilyPad && !NCRNA_FAMILIES_ENABLED){
			throw new IllegalArgumentException("family ncRNA pad overrides require ncrna=t");
		}
		if(SRPSMALL_COLLAPSED_PAD_OVERRIDE>0 && (!NCRNA_FAMILIES_ENABLED
				|| NCRNA_FAMILY_FILTER!=null && !NCRNA_FAMILY_FILTER.equals("srp_small"))){
			throw new IllegalArgumentException("srpsmallcollapsedpad requires the SRP-small caller to be enabled");
		}
		if(anyFamilyScores && !NCRNA_FAMILIES_ENABLED){
			throw new IllegalArgumentException("family ncRNA score overrides require ncrna=t");
		}
		if(anyTmrnaOverride && (!NCRNA_FAMILIES_ENABLED || !TMRNA_ENABLED)){
			throw new IllegalArgumentException("tmRNA-specific overrides require ncrna=t tmrna=t");
		}
		if(anySixsOverride && (!NCRNA_FAMILIES_ENABLED || !SIXS_ENABLED)){
			throw new IllegalArgumentException("sixS-specific overrides require ncrna=t sixs=t");
		}
		if(anyR58LsuOverride && (!NCRNA_FAMILIES_ENABLED || !R58LSU_ENABLED)){
			throw new IllegalArgumentException("R58/LSU-specific overrides require ncrna=t r58lsu=t");
		}
		final boolean anyS18Override=S18_KMERS_OVERRIDE!=null || S18_CONSENSUS_OVERRIDE!=null || S18_MODELS_OVERRIDE!=null;
		if(anyS18Override && (!NCRNA_FAMILIES_ENABLED || !S18_ENABLED)){
			throw new IllegalArgumentException("s18-specific overrides require ncrna=t s18=t");
		}
		if(anyGenericOverride && NCRNA_FAMILY_FILTER==null){
			throw new IllegalArgumentException("ncRNA sweep overrides require one explicit family or group in ncrnafamily=");
		}
		// A missing B12 identity can come from its member resource, not the registry.
		// The loader checks the effective pair after applying those values. An explicit
		// pair, and all other families, can still be rejected here before resource I/O.
		if(NCRNA_FAMILY_FILTER!=null && (!cobalamin
				|| NCRNA_ID_PASS_OVERRIDE>=0 && NCRNA_ID_BORDERLINE_OVERRIDE>=0)){
			final float defaultPass=defaultNcrnaIdPass(NCRNA_FAMILY_FILTER);
			final float defaultBorder=defaultNcrnaIdBorderline(NCRNA_FAMILY_FILTER);
			final float pass=resolveSweepFloat(NCRNA_FAMILY_FILTER, NCRNA_ID_PASS_OVERRIDE, defaultPass);
			final float borderline=resolveSweepFloat(NCRNA_FAMILY_FILTER, NCRNA_ID_BORDERLINE_OVERRIDE, defaultBorder);
			if(borderline>pass){
				throw new IllegalArgumentException("ncrnaidborderline ("+borderline+") must be <= ncrnaidpass ("+pass+")");
			}
		}
	}

	/** C3 addition (G11, 2026-08-28, Citan's per-index name-verification requirement): the
	 * first whitespace-delimited token of a header/name string -- see the caller's comment
	 * for why this (not raw full-string equality) is the robust comparison. Empty string
	 * (not null) for a null input, so callers can uniformly treat "" as the empty-token
	 * case to reject, without a separate null check. */
	private static String firstToken(String s){
		if(s==null){return "";}
		final int i=s.indexOf(' ');
		final int j=s.indexOf('\t');
		final int cut=(i<0 ? j : (j<0 ? i : Math.min(i, j)));
		return cut<0 ? s : s.substring(0, cut);
	}

	/** C3 addition (G11, 2026-08-28, Citan's uniqueness requirement): the model-name array
	 * from a BaseGraph[] (for uniformly reusing findDuplicateOrEmptyToken on either side of
	 * the fasta-vs-hbm comparison). Individual null entries map to null (firstToken treats
	 * null as ""), so a null BaseGraph in the array surfaces as an empty-token rejection
	 * rather than an NPE. */
	private static String[] modelNamesOf(consensus.BaseGraph[] models){
		String[] out=new String[models.length];
		for(int i=0; i<models.length; i++){out[i]=(models[i]==null ? null : models[i].name);}
		return out;
	}

	/** C3 addition (G11, 2026-08-28, Citan's uniqueness requirement): scans `names` (already
	 * length-matched to the library by the caller), normalizing each to firstToken, and
	 * returns a diagnostic string identifying the FIRST empty-token or duplicate-token
	 * violation found, or null if all normalized tokens are non-empty and unique. `side` is
	 * "fasta" or "hbm", folded into the message so a caller doesn't have to. Checked before
	 * any per-index equality comparison -- a duplicate on either side means first-token
	 * matching alone cannot distinguish a correct pairing from a reorder hiding behind it. */
	private static String findDuplicateOrEmptyToken(String side, String[] names){
		java.util.HashMap<String,Integer> seen=new java.util.HashMap<>();
		for(int i=0; i<names.length; i++){
			final String tok=firstToken(names[i]);
			if(tok.isEmpty()){
				return side+" index "+i+" has an empty/null normalized name (raw='"+names[i]+"')";
			}
			final Integer prior=seen.put(tok, i);
			if(prior!=null){
				return side+" indices "+prior+" and "+i+" both normalize to '"+tok
					+"' (raw='"+names[prior]+"' vs '"+names[i]+"') -- normalized names must be unique "
					+"for per-index alignment to be verifiable.";
			}
		}
		return null;
	}

	/** C3 addition (G11, 2026-08-28): family-mean length for the boundary NN's lengthRatio
	 * feature, matching NcrnaBoundaryVectorGen's own medianLength helper exactly (same
	 * formula, duplicated rather than shared since that method is private in a different
	 * class and this is a 4-line accessor, not worth widening NcrnaBoundaryVectorGen for). */
	private static float medianLength(byte[][] library){
		int[] lens=new int[library.length];
		for(int i=0; i<library.length; i++){lens[i]=library[i].length;}
		java.util.Arrays.sort(lens);
		return lens[lens.length/2];
	}

	private static void requireDefaultStopTailPackage(){
		final String root=Data.findPath("?bbgap", false);
		final ArrayList<String> missing=new ArrayList<String>(2);
		if(root==null){
			missing.add("?bbgap/short/families.tsv.gz");
			missing.add("?bbgap/tails/families.tsv.gz");
		}else{
			final java.nio.file.Path rootPath=new File(root).toPath();
			if(!Files.isDirectory(rootPath, java.nio.file.LinkOption.NOFOLLOW_LINKS)){return;}
			for(String view : DEFAULT_TAIL_CASCADE_VIEWS){
				final java.nio.file.Path dir=rootPath.resolve(view);
				if(Files.exists(dir, java.nio.file.LinkOption.NOFOLLOW_LINKS) &&
						!Files.isDirectory(dir, java.nio.file.LinkOption.NOFOLLOW_LINKS)){
					return;
				}
				if(!Files.exists(dir.resolve("families.tsv"), java.nio.file.LinkOption.NOFOLLOW_LINKS) &&
						!Files.exists(dir.resolve("families.tsv.gz"), java.nio.file.LinkOption.NOFOLLOW_LINKS)){
					missing.add(dir.resolve("families.tsv.gz").toString());
				}
			}
		}
		Resources.throwMissing(missing);
	}

	/** Explicit caller research options, parsed without loading protein or nucleotide resources.
	 * Omitted values retain the manifest policy; overrides apply to every loaded set.
	 * @author Fischl
	 */
	public static final class TailCascadeOptions{

		/** Consume cascade resource controls; leave other caller arguments to their parsers. */
		public boolean parse(final String key, final String value){
			assert(key!=null) : "CallGenes supplies a flag name before dispatching its value";
			final String name=key.toLowerCase(java.util.Locale.ROOT);
			if(isIdentityPolicyOption(name)){
				parseIdentityPolicy(name,value);
				explicit=true;return true;
			}
			if(isTailFamilyGcOption(name)){
				parseTailFamilyGc(name,value);
				explicit=true;return true;
			}
			if(!name.equals("tailverification") && !name.equals("tailreferencesha80") &&
				!name.equals("tailminhits") && !name.equals("tailtop") && !name.equals("tailidentitylowerreduction") &&
				!name.equals("tailshortonly") && !name.equals("tailmarginscale") &&
				!isPairedPackageOption(name) &&
				!name.equals("tailquerycoverage") && !name.equals("tailquerycoverageroutes")){
				return false;
			}
			if(value==null || value.isEmpty()){
				throw new IllegalArgumentException(name+" requires an explicit value");
			}
			if(name.equals("tailpaired")){
				if(!value.equalsIgnoreCase("t") && !value.equalsIgnoreCase("true") &&
					!value.equalsIgnoreCase("f") && !value.equalsIgnoreCase("false")){
					throw new IllegalArgumentException("tailpaired requires an explicit boolean");
				}
				paired=value.equalsIgnoreCase("t") || value.equalsIgnoreCase("true");
			}else if(name.equals("tailshortreference")){
				shortReference=value;
			}else if(name.equals("tailshortmarginscale")){
				shortMargin=Double.parseDouble(value);
				if(!Double.isFinite(shortMargin) || shortMargin<=0){
					throw new IllegalArgumentException("tailshortmarginscale must be finite and positive");
				}
				shortMarginSpecified=true;
			}else if(name.equals("tailshortonly")){
				if(!value.equalsIgnoreCase("t") && !value.equalsIgnoreCase("true") &&
					!value.equalsIgnoreCase("f") && !value.equalsIgnoreCase("false")){
					throw new IllegalArgumentException("tailshortonly requires an explicit boolean");
				}
				shortOnly=value.equalsIgnoreCase("t") || value.equalsIgnoreCase("true");
			}else if(name.equals("tailmarginscale")){
				final double parsed=Double.parseDouble(value);
				if(!Double.isFinite(parsed) || parsed<=0){
					throw new IllegalArgumentException("tailmarginscale must be finite and positive");
				}
				packageMargin=parsed;
				packageMarginSpecified=true;
			}else if(name.equals("tailverification")){
				if(!value.equalsIgnoreCase("sha80") && !value.equalsIgnoreCase("structural")){
					throw new IllegalArgumentException("tailverification must be sha80 or structural: "+value);
				}
				structural=value.equalsIgnoreCase("structural");
				verificationSpecified=true;
			}else if(name.equals("tailreferencesha80")){
				if(!value.matches("[0-9a-f]{20}") && !value.equals("unmeasured")){
					throw new IllegalArgumentException("tailreferencesha80 requires 20 lowercase hexadecimal "+
						"characters or structural-only unmeasured");
				}
				referencePin=value;
			}else if(name.equals("tailminhits")){
				final int parsed=Integer.parseInt(value);
				if(parsed<0){throw new IllegalArgumentException("tailminhits must be nonnegative: "+value);}
				minHits=parsed;
			}else if(name.equals("tailtop")){
				final int parsed=Integer.parseInt(value);
				if(parsed<1){throw new IllegalArgumentException("tailtop must be positive: "+value);}
				top=parsed;
			}else if(name.equals("tailquerycoverage")){
				final double parsed=Double.parseDouble(value);
				if(!Double.isFinite(parsed) || parsed<0 || parsed>1){
					throw new IllegalArgumentException("tailquerycoverage must be finite in [0,1]: "+value);
				}
				queryCoverage=parsed;
			}else if(name.equals("tailquerycoverageroutes")){
				queryCoverageRoutes=prot.FamilyAssignmentOptions.QueryCoverageRoutes.parse(value);
			}else{
				final float parsed=Float.parseFloat(value);
				if(!Float.isFinite(parsed) || parsed<0 || parsed>100){
					throw new IllegalArgumentException("tailidentitylowerreduction must be finite in [0,100] "+
						"percentage points: "+value);
				}
				identityLowerReduction=parsed;
			}
			explicit=true;
			return true;
		}

		/** Reject ignored or unbound controls before any model loading or output creation. */
		public void validate(final String annotation){
			if(explicit && !"tailcascade".equalsIgnoreCase(annotation)){
				throw new IllegalArgumentException("Stop-tail verification and search overrides require annotation=tailcascade");
			}
			if(paired && shortOnly){throw new IllegalArgumentException("Choose tailpaired or tailshortonly, never both");}
			if(paired ? shortReference==null || !shortMarginSpecified : shortReference!=null || shortMarginSpecified){
				throw new IllegalArgumentException("tailpaired=t requires both tailshortreference and tailshortmarginscale; these options require paired mode");
			}
			if(directPackages()){
				if(!packageMarginSpecified){
					throw new IllegalArgumentException("Direct package modes require explicit tailmarginscale: "+
						"1 for PREPARED or the selected FINAL fit margin; classifier.config does not store it");
				}
				if(verificationSpecified && !structural || referencePin!=null && !referencePin.equals("unmeasured")){
					throw new IllegalArgumentException("Direct packages require structural verification and unmeasured identity");
				}
				if(top!=0 && top!=50 || minHits!=-1 && minHits!=6 || identityLowerReduction!=0){
					throw new IllegalArgumentException("Direct SHORT calling preserves top50, six hits and the original lower gate");
				}
				if(!paired && !tailFamilyGc.isEmpty()){
					throw new IllegalArgumentException("Derived tail GC is available only for tailpaired exact100 packages");
				}
			}else if(packageMarginSpecified){
				throw new IllegalArgumentException("tailmarginscale requires tailshortonly=t or tailpaired=t");
			}else if(!tailFamilyGc.isEmpty()){
				throw new IllegalArgumentException("Derived tail GC requires tailpaired=t");
			}
			if(!tailFamilyGc.isEmpty()){
				for(String key:TAIL_FAMILY_GC_KEYS){
					if(!tailFamilyGc.containsKey(key)){
						throw new IllegalArgumentException("Incomplete derived tail GC binding: "+key);
					}
				}
			}
			if(structural && referencePin==null && !directPackages()){
				throw new IllegalArgumentException("tailverification=structural requires explicit "+
					"tailreferencesha80 (inherited pin or unmeasured)");
			}
			if(!structural && !directPackages() && "unmeasured".equals(referencePin)){
				throw new IllegalArgumentException("tailreferencesha80=unmeasured requires tailverification=structural");
			}
			if(hasIdentityPolicy()){
				if(!shortOnly || !packageMarginSpecified || !identityFlags.contains("tailidentityglobalminimum")){
					throw new IllegalArgumentException("Caller identity policies require tailshortonly=t, explicit margin and global minimum");
				}
				final boolean evidence=identityMaxima!=null || identityReferences!=null || identityBinding!=null ||
					identityFlags.contains("tailidentitymaxbuffer");
				if(identityGlobalOnly ? evidence : identityMaxima==null || identityReferences==null || identityBinding==null ||
					!identityFlags.contains("tailidentitymaxbuffer")){
					throw new IllegalArgumentException("Choose global-only or complete maxima/references/binding/buffer, never both");
				}
				identityPolicy();// Validate finite units and literal evidence paths before loading or outputs.
			}
		}

		/** Exact shared flag vocabulary for the ordinary caller and lean benchmark. */
		public static boolean isIdentityPolicyOption(final String name){
			return name.equals("tailidentitymaxima") || name.equals("tailidentitymaximareferences") ||
				name.equals("tailidentitymaximabinding") || name.equals("tailidentitymaxbuffer") ||
				name.equals("tailidentityglobalminimum") || name.equals("tailidentityglobalonly");
		}

		/** Exact opt-in paired resource vocabulary shared by ordinary and lean callers. */
		public static boolean isPairedPackageOption(final String name){
			return name.equals("tailpaired") || name.equals("tailshortreference") || name.equals("tailshortmarginscale");
		}
		/** Exact default-off derived GC sidecar vocabulary for direct exact100 packages. */
		public static boolean isTailFamilyGcOption(final String name){
			return name.equals("tailfamilygc") || name.equals("tailfamilygcmap") ||
				name.equals("tailfamilygcfamilies") || name.equals("tailfamilygcmembers") ||
				name.equals("tailfamilygclambda") || name.equals("tailfamilygcfilter") ||
				name.equals("tailfamilygcz") || name.equals("tailfamilygcp");
		}

		/** Route-local identity-acceptance flags that do not bind external evidence. */
		public static boolean isQueryCoverageOption(final String name){
			return name.equals("tailquerycoverage") || name.equals("tailquerycoverageroutes");
		}
		public double queryCoverage(){return queryCoverage;}
		public prot.FamilyAssignmentOptions.QueryCoverageRoutes queryCoverageRoutes(){return queryCoverageRoutes;}

		/** Parse only explicit terminal identity controls; no file reads or mode inference. */
		private void parseIdentityPolicy(final String name,final String value){
			assert(isIdentityPolicyOption(name)) : "Only the shared caller identity vocabulary reaches this parser";
			if(value==null || value.isEmpty() || !identityFlags.add(name)){
				throw new IllegalArgumentException("Caller identity options require one nonempty value: "+name);
			}
			if(name.equals("tailidentitymaxima")){identityMaxima=java.nio.file.Paths.get(value);}
			else if(name.equals("tailidentitymaximareferences")){identityReferences=java.nio.file.Paths.get(value);}
			else if(name.equals("tailidentitymaximabinding")){identityBinding=java.nio.file.Paths.get(value);}
			else if(name.equals("tailidentitymaxbuffer")){identityBuffer=Double.parseDouble(value);}
			else if(name.equals("tailidentityglobalminimum")){identityMinimum=Double.parseDouble(value);}
			else{
				if(!value.equalsIgnoreCase("t") && !value.equalsIgnoreCase("true") &&
					!value.equalsIgnoreCase("f") && !value.equalsIgnoreCase("false")){
					throw new IllegalArgumentException("tailidentityglobalonly requires an explicit boolean");
				}
				identityGlobalOnly=value.equalsIgnoreCase("t") || value.equalsIgnoreCase("true");
			}
		}

		/** An explicit false bypass flag alone leaves the original identity policy intact. */
		private boolean hasIdentityPolicy(){
			return identityGlobalOnly || identityMaxima!=null || identityReferences!=null || identityBinding!=null ||
				identityFlags.contains("tailidentitymaxbuffer") || identityFlags.contains("tailidentityglobalminimum");
		}

		/** Immutable controls are bound to the actual resource by readShortPackage. */
		private StopTailCascadeResources.IdentityPolicy identityPolicy(){
			if(!hasIdentityPolicy()){return null;}
			return identityGlobalOnly ? StopTailCascadeResources.IdentityPolicy.globalOnly(identityMinimum) :
				StopTailCascadeResources.IdentityPolicy.combined(identityMaxima,identityReferences,identityBinding,
					identityBuffer,identityMinimum);
		}
		/** Parse and normalize the caller's default-off exact100 family-GC sidecar. */
		private void parseTailFamilyGc(final String name,final String value){
			if(value==null || value.isEmpty() || !tailFamilyGcFlags.add(name)){
				throw new IllegalArgumentException("Derived tail GC options require one nonempty value: "+name);
			}
			final String key=name.substring("tail".length()).toLowerCase(java.util.Locale.ROOT);
			if(name.equals("tailfamilygcfamilies")){
				if(Integer.parseInt(value)<1){throw new IllegalArgumentException(name+" must be positive");}
			}else if(name.equals("tailfamilygcmembers")){
				if(Long.parseLong(value)<1){throw new IllegalArgumentException(name+" must be positive");}
			}else if(name.equals("tailfamilygcp")){
				prot.FamilyGcPenalty.parseExponent(value);
			}else if(name.equals("tailfamilygclambda") || name.equals("tailfamilygcz")){
				final double parsed=Double.parseDouble(value);
				if(!Double.isFinite(parsed) || parsed<0){
					throw new IllegalArgumentException(name+" must be finite and nonnegative");
				}
			}else if(name.equals("tailfamilygcfilter")){
				if(!value.equalsIgnoreCase("t") && !value.equalsIgnoreCase("true") &&
					!value.equalsIgnoreCase("f") && !value.equalsIgnoreCase("false")){
					throw new IllegalArgumentException("tailfamilygcfilter requires an explicit boolean");
				}
				tailFamilyGc.put("familygcfilter",value.equalsIgnoreCase("t") || value.equalsIgnoreCase("true") ? "t" : "f");
				return;
			}
			tailFamilyGc.put(key,value);
			if(name.equals("tailfamilygc") || name.equals("tailfamilygcmap")){
				tailFamilyGc.put(key+"sha80","unmeasured");
			}
		}
		private double queryCoverage;
		private prot.FamilyAssignmentOptions.QueryCoverageRoutes queryCoverageRoutes=
			prot.FamilyAssignmentOptions.QueryCoverageRoutes.IDENTITY;

		/** Bind a compact package directory or an explicit legacy manifest before outputs open.
		 * Omitted verification selects structural loading only for compact directories.
		 * Explicit SHA80 is never downgraded; legacy files keep their original mode and
		 * optional identity checks. The caller must protect outputs and verify the result.
		 */
		public StopTailCascadeResources readResources(final String name)throws IOException{
			if(name==null || name.isEmpty()){
				throw new IllegalArgumentException("Stop-tail loading requires a resource locator");
			}
			validate("tailcascade");
			if(paired){
				return StopTailCascadeResources.readPairedPackages(name,packageMargin,shortReference,shortMargin,
					tailFamilyGc.isEmpty() ? null : new HashMap<String,String>(tailFamilyGc));
			}
			if(shortOnly){return StopTailCascadeResources.readShortPackage(name,packageMargin,identityPolicy());}
			final String resolved=Data.findPath(name, false);
			final boolean compact=resolved!=null && Files.isDirectory(new File(resolved).toPath());
			final StopTailCascadeResources resources;
			if(compact){
				if(verificationSpecified && !structural){
					throw new IllegalArgumentException("Compact caller packages do not support tailverification=sha80");
				}
				if(referencePin!=null && !"unmeasured".equals(referencePin)){
					throw new IllegalArgumentException("Compact caller packages require the structural identity unmeasured");
				}
				resources=StopTailCascadeResources.readCompact(new File(resolved).toPath());
			}else{
				resources=structural ? StopTailCascadeResources.readStructural(name, referencePin)
					: StopTailCascadeResources.read(name);
			}
			assert(!compact || "unmeasured".equals(resources.sha80))
				: "Compact resources must retain structural identity through caller evidence publication";
			if(referencePin!=null && !referencePin.equals(resources.sha80)){
				throw new IllegalArgumentException("tailreferencesha80 does not match the stop-tail manifest: "+name);
			}
			return resources;
		}

		/** Whether a search setting must replace a manifest value. */
		public boolean hasOverrides(){return top>0 || minHits>=0 || identityLowerReduction!=0;}
		public boolean structural(){return structural;}
		/** Distinguishes an explicit SHA80 request from the legacy omitted-mode default. */
		public boolean verificationSpecified(){return verificationSpecified;}
		public String referencePin(){return referencePin;}
		public int top(){return top;}
		public int minHits(){return minHits;}
		public float identityLowerReduction(){return identityLowerReduction;}
		/** Explicit direct-package mode; omitted and false preserve legacy routing. */
		public boolean shortOnly(){return shortOnly;}
		/** Explicit package routes never infer a resource root or a missing margin. */
		public boolean directPackages(){return shortOnly || paired;}
		/** Empty when disabled, preserving the existing lean recipe bytes. */
		public String pairedRecipe(){
			if(!paired){return "";}
			final String gc=tailFamilyGcRecipe();
			final String base="tailpaired=true\ntailmarginscale="+packageMargin+
				"\ntailshortreference="+shortReference+"\ntailshortmarginscale="+shortMargin+
				"\npaired_query_policy=LONG100_first_then_SHORT_terminal99";
			return gc.isEmpty() ? base : base+'\n'+gc;
		}
		/** Empty when disabled; otherwise records the full derived-GC caller-side sidecar. */
		public String tailFamilyGcRecipe(){
			if(tailFamilyGc.isEmpty()){return "";}
			final StringBuilder bb=new StringBuilder();
			for(String key:TAIL_FAMILY_GC_KEYS){
				if(key.endsWith("sha80")){continue;}
				if(bb.length()>0){bb.append('\n');}
				bb.append("tail").append(key).append('=').append(tailFamilyGc.get(key));
			}
			// Omitted p keeps historical recipe bytes; an explicit power must be recorded.
			if(tailFamilyGc.containsKey("familygcp")){
				bb.append("\ntailfamilygcp=").append(tailFamilyGc.get("familygcp"));
			}
			return bb.toString();
		}

		private boolean explicit, structural, verificationSpecified;
		private boolean shortOnly, packageMarginSpecified, paired, shortMarginSpecified;
		private String shortReference;
		private double shortMargin;
		private double packageMargin;
		private String referencePin;
		private int top=0, minHits=-1;
		private float identityLowerReduction=0;
		private final HashMap<String,String> tailFamilyGc=new HashMap<String,String>();
		private final java.util.HashSet<String> tailFamilyGcFlags=new java.util.HashSet<String>();
		private final java.util.HashSet<String> identityFlags=new java.util.HashSet<String>();
		private java.nio.file.Path identityMaxima,identityReferences,identityBinding;
		private double identityBuffer,identityMinimum;
		private boolean identityGlobalOnly;
		private static final String[] TAIL_FAMILY_GC_KEYS={"familygc","familygcsha80","familygcmap",
			"familygcmapsha80","familygcfamilies","familygcmembers","familygclambda",
			"familygcfilter","familygcz"};
	}

	/** Maximum number of reads to process, or -1 for no limit */
	private long maxReads=-1;
	/** Null for ordinary calling; installed before processing and shared read-only. */
	private CallGenesIteration iterationFactory;
	/** Whether to attempt merging of overlapping paired reads */
	private boolean merge;
	/** Whether to perform error correction on overlapping paired reads */
	private boolean ecco;
	/** Number of iterative passes for model refinement */
	private int passes=1;
	private final FamilySearchPolicy familySearchPolicy;
	private final FamilyModeOptions.Selection familyModeOptions;
	private String annotationMode="off", hbmReference="?bbgap";
	private String hbmTailRule="geometry";
	/** Cap both query and reference tail windows; acceptance thresholds are unchanged. */
	private int hbmTailCap=200;
	private String hbmSearch="fast";
	private int hbmMinSeeds=-1, hbmLookahead=-1;
	private double hbmMinSeedDensity=0;
	private String hbmBoostMode="flat";
	/** Experimental positive-label policy; it never changes observed protein support or bonuses. */
	private String hbmTrainingSet="auto";
	private String hbmProtection="auto";
	private float hbmBoost=25;
	private float hbmStopBoost;
	private boolean hbmStopBoostSet;
	private String stopTailReferenceFile, stopTailMethod;
	private double stopTailCutoff=0;
	private boolean stopTailCutoffSet;
	private float stopTailBoost, stopTailStopBoost;
	private float tailCascadeBonus;
	private float tailCascadeOppositePenalty;
	private boolean tailCascadeOppositePenaltySet;
	private boolean tailCascadeBonusSet, tailCascadeProtectSet, tailCascadeProtect=true;
	private boolean tailCascadeBonusModeSet, tailCascadeMarginMode;
	private boolean tailCascadeInformationMode;
	private boolean tailCascadeFormulaMode;
	private boolean tailRawScoreI0Override;
	private prot.FamilyBonusFormula tailCascadeFormula;
	private final prot.FamilyBonusFormula.Builder tailFormulaBuilder=new prot.FamilyBonusFormula.Builder();
	private String tailCascadeInformationFile;
	private String tailCascadeLengthPolicyFile;
	private ddl.DDLFamilySearch.StructuralInputs tailCascadeLengthInputs;
	private StopTailCascadeSupport tailCascadeReference;
	private HeadStartCascadeSupport headCascadeReference;
	private String headCascadeReferenceFile, headCascadeManifest, headCascadePin, tailExpectedHeadFile;
	private int headCascadeFloor=-1;
	private TailExpectedHeadMap tailExpectedHeadMap;
	private R4StartChooser r4StartChooser;
	private R4StartChooser.Mode r4StartMode=R4StartChooser.Mode.OFF;
	private boolean r4KeepNativeStart;
	private R4StartChooser.Arm r4StartArm=R4StartChooser.Arm.SCALAR66;
	private R4BStartResources.PriorLookup r4StartPriorLookup;
	private R4BStartResources r4StartResources;
	private String r4StartModel, r4StartNormalizer, r4BStartResourcesFile;
	private double r4ActualGenomeGc;
	private boolean r4ActualGenomeGcSet;
	private float headCascadeBonus, headCascadeCombinedScale=1;
	private GeneCaller.HeadScoreMode headScoreMode=GeneCaller.HeadScoreMode.BINARY;
	private GeneCaller.HeadSuppressionMode headSuppressionMode=GeneCaller.HeadSuppressionMode.OFF;
	private final LengthE1Policy.Builder lengthE1Builder=new LengthE1Policy.Builder();
	private final LengthE1Policy lengthE1Policy;
	private float headStartOffset=Orf.e1;
	private double headStartMarginPower=1, headStartScorePower=0.5, headStartScale=1;
	private boolean headCascadeBonusSet, headCascadeCombinedScaleSet, headStartPowerSet, headStartScaleSet,
		headCascadeFloorSet;
	private String tailCascadeParentTop,tailCascadeParentMinHits;
	private String tailCascadeManifest, tailCascadePin;
	/** Effective loaded verification policy; compact directories are structural even when omitted. */
	private boolean tailCascadeStructural;
	private final TailCascadeOptions tailCascadeOptions=new TailCascadeOptions();
	private final GeneCaller.TailCascadeStats tailCascadeStats=new GeneCaller.TailCascadeStats();
	private ProteinSupport proteinReference;
	private StopTailSupport stopTailReference;
	private static final String[] DEFAULT_TAIL_CASCADE_VIEWS=new String[]{"short", "tails"};
	private long tailConsensusScored, tailConsensusTraces, tailConsensusGeometryFail, tailConsensusGeometryAccepted;
	private long tailHbmScored, tailHbmTraces, tailHbmGeometryFail, tailHbmGeometryAccepted;
	/** Optional observational supported-stop fate table; raw scores and calls are unchanged. */
	private String hbmDiagLog;
	private ProteinSupportFate proteinFateSink;
	private long proteinQueries, proteinMatches, proteinUnsupported, proteinWithoutStarts, proteinBoosted,
		proteinSelected, proteinRescued, proteinRescuedSelected;
	private long proteinShortlisted, proteinLengthRejected, proteinSeedRejected, proteinVisited, proteinScored,
		proteinRecorded, proteinAccepted, proteinUnvisited, proteinEarlyStopped, proteinCompositionSkipped;
	private final long[] proteinMatchedDpCounts=new long[ProteinSupport.DP_HISTOGRAM_BINS];
	private final long[] proteinUnmatchedDpCounts=new long[ProteinSupport.DP_HISTOGRAM_BINS];
	/** Selected once during parsing, before workers; null keeps legacy codon and translation behavior. */
	private GeneticCode geneticCode;
	/** Optional custom genetic-code path; retained until input/output alias checks complete. */
	private String codeFile=null;
	
	/** Total number of input reads processed */
	private long readsIn=0;
	/** Total number of input bases processed */
	private long basesIn=0;
	/** Total number of genes called and output */
	private long genesOut=0;
	/** Total number of bytes written to output files */
	private long bytesOut=0;
	
	/** Minimum gene length in bases for calling genes */
	private static int minLen=80;//Actually a much higher value like 200 seems optimal compared to NCBI
	/** Maximum allowed overlap between genes on same strand */
	private static int maxOverlapSameStrand=80;
	/** Maximum allowed overlap between genes on opposite strands */
	private static int maxOverlapOppositeStrand=110;
	
	/* for kinnercds=6 */
//	private static float minStartScore=-0.10f;
//	private static float minStopScore=-0.5f;//Not useful; disabled
//	private static float minKmerScore=0.04f;//Does not seem useful.
//	private static float minOrfScore=40f; //Higher increases SNR dramatically but reduces TP rate
//	private static float minAvgScore=0.08f; //Not very effective

	/* for kinnercds=7 */
	/** Minimum score threshold for gene start sites */
	private static float minStartScore=-0.4f;
	/** Minimum score threshold for gene stop sites */
	private static float minStopScore=-0.5f;//Not useful; disabled
	/** Minimum score threshold for internal kmer content */
	private static float minKmerScore=0.02f;//Does not seem useful.
	/** Minimum total score threshold for complete ORF */
	private static float minOrfScore=48.75f; //Higher increases SNR dramatically but reduces TP rate
	/** Minimum average score per base for ORF retention */
	private static float minAvgScore=0.08f; //Not very effective
	
	/** Count of gene stop sites identified during processing */
	long geneStopsMade=0;
	/** Count of gene start sites identified during processing */
	long geneStartsMade=0;
	/** Count of gene start sites retained after filtering */
	long geneStartsRetained=0;
	/** Count of gene stop sites retained after filtering */
	long geneStopsRetained=0;
	/** Count of final gene start sites output */
	long geneStartsOut=0;

	/** Count of tRNA genes identified and output */
	long tRNAOut=0;
	/** Count of generic ncRNA (RNase P, SRP, ...) genes identified and output. Forward-ported
	 * from Noire's tree (2026-08-28, C3 merge; Citan's correction) -- GeneCaller already
	 * increments its own per-instance rnaOut (GeneCaller.java, orf.type==RNA branch), pre-
	 * dating this merge, but CallGenes never aggregated or reported it -- ncRNA calls were
	 * silently invisible in the summary/JSON output even when Gate A was on. Aggregated below
	 * alongside tRNAOut; reported only when a family actually loaded (gated on
	 * !GeneCaller.ncrnaFamilies.isEmpty(), matching tRNAOut's own calltRNA gate). */
	long rnaOut=0;
	/** Completed generic-ncRNA alignments, in GeneCaller.ncrnaFamilies order. */
	public long[] ncrnaAlignments;
	/** Final-worker original16S/mito alignment calls and prealignment length skips.
	 * Multipass training work is excluded, as in the existing family counters. */
	private final long[] mitoTierCounts=new long[3];
	private NcrnaCpuProfile ncrnaCpuTotals;
	private CallGenesTimeline timeline;
	private static CallGenesFileCost fileCost;
	/** Family-local seed occurrences and scheduled pre-filter windows, merged after join. */
	public long[] ncrnaKmerHits, ncrnaWindows, ncrnaWindowBases;
	private long trnaWindows, trnaWindowBases, trnaAlignments;
	/** Generated voted/fallback windows before claimed subtraction, not scheduled ncRNA Windows. */
	long[] ncrnaGeneratedVotedWindows, ncrnaGeneratedFallbackWindows;
	/** Actual shared 17-mer strand scans, not multiplied by the number of registered families. */
	long ncrnaSharedSweepPasses=0;
	/** Committed output calls in GeneCaller.ncrnaFamilies order. */
	public long[] ncrnaCalls;
	/** Quantum+Scrabble dynamic-programming cells during this CallGenes invocation. */
	long ncrnaAlignedCells=0;
	/** Count of 16S rRNA genes identified and output */
	long r16SOut=0;
	/** Count of 23S rRNA genes identified and output */
	long r23SOut=0;
	/** Count of 5S rRNA genes identified and output */
	long r5SOut=0;
	/** Count of 18S rRNA genes identified and output */
	long r18SOut=0;

	/** rrnafallback attempt counters, merged from every worker thread's GeneCaller
	 * instance (Citan-authorized, 2026-09-02) -- see GeneCaller's own field-group javadoc
	 * for the exact semantics and the entered/universal equal-under-current-control-flow
	 * note. Indexed by ProkObject type constant. */
	long[] rrnaCandidatesGenerated=new long[8];
	long[] rrnaRefineByAlignmentCalls=new long[8];
	long[] rrnaGateScoreFail=new long[8], rrnaGateGoodFail=new long[8],
		rrnaGateBothFail=new long[8], rrnaGateAdmitted=new long[8];
	long[] rrnaG5Reject=new long[8], rrnaG6Reject=new long[8];
	long[] rrnaCandidatesEnteringRefinement=new long[8];
	long[] rrnaUniversalAttempts=new long[8];
	long[] rrnaFallbackAttempts=new long[8];
	long[] rrnaFallbackOnlyRescues=new long[8];
	long[] rrnaRejectedCandidates=new long[8];
	/** Merged per-type attempt-count histogram; each row GROWS (never shrinks) to
	 * accommodate the longest attempt count actually observed across all worker threads --
	 * see GeneCaller.growHistRow's javadoc for why this must not be a fixed bound. */
	long[][] rrnaAttemptCountHist=new long[8][];

	/** Score tracker for all CDS ORFs before filtering */
	ScoreTracker stCds=new ScoreTracker(CDS);
	/** Score tracker for CDS ORFs after initial filtering */
	ScoreTracker stCds2=new ScoreTracker(CDS);
	/** Score tracker for final CDS ORFs that passed all filters */
	ScoreTracker stCdsPass=new ScoreTracker(CDS);
	/** Score tracker for tRNA genes */
	ScoreTracker sttRNA=new ScoreTracker(tRNA);
	/** Score tracker for 16S rRNA genes */
	ScoreTracker st16s=new ScoreTracker(r16S);
	/** Score tracker for 23S rRNA genes */
	ScoreTracker st23s=new ScoreTracker(r23S);
	/** Score tracker for 5S rRNA genes */
	ScoreTracker st5s=new ScoreTracker(r5S);
	/** Score tracker for 18S rRNA genes */
	ScoreTracker st18s=new ScoreTracker(r18S);
	
	/** Array of score trackers for all gene types for easy iteration */
	ScoreTracker[] trackers=new ScoreTracker[] {stCdsPass, sttRNA, st16s, st23s, st5s, st18s};
	
	/** Number of bins for gene length histogram */
	private int geneHistBins=1000;
	/** Divisor for gene length histogram binning (bases per bin) */
	private int geneHistDiv=21;
	/** Histogram array for tracking gene length distribution */
	private final long[] geneHist;
	/** Whether to include zero-count bins in histogram output */
	private boolean printZeroCountHist=false;
	
	/*--------------------------------------------------------------*/

	/** List of input FASTA filenames */
	private ArrayList<String> fnaList=new ArrayList<String>();
	/** List of probabilistic gene model filenames */
	private ArrayList<String> pgmList=new ArrayList<String>();
	/** List of input GFF annotation filenames */
	private ArrayList<String> inGffList=new ArrayList<String>();
	/** Output filename for GFF3 gene annotations */
	private String outGff=null;
	/** Experimental CM verification is run-local and never loaded by cm=f. */
	private boolean cmEnabled=false;
	private boolean cmLocal=false;
	private boolean cmLocalWide=false;
	private int cmLocalExtend=0;
	private boolean cmTrnaExtendedGreedy=false;
	private boolean cmTrnaExtendedGreedySet=false;
	private boolean cmSmallGreedy=false;
	private boolean cmSmallGreedySet=false;
	/** Explicit overrides survive default resolution regardless of argument order. */
	private boolean cmLocalSet=false, cmLocalWideSet=false, cmLocalExtendSet=false;
	private String cmModelDir=null, cmDiagLog=null;
	private String cmPlacementLog=null;// Research diagnostic slot; production D50 never enables18S CM.
	private long cmMaxCells=100000000;
	/** Experimental small-family CM policy: candidate +/-12; -1 restores full padded windows. */
	private int cmWindowSlack=12;
	private boolean cmSecFallback=true;
	private CmRnaVerifier.Library cmLibrary;
	private ByteStreamWriter cmDiagBsw;
	private ByteStreamWriter cmPlacementBsw;
	/** Output filename for amino acid translations */
	private String outAmino=null;
	/** Output filename for 16S rRNA sequences */
	private String out16S=null;
	/** Output filename for 18S rRNA sequences */
	private String out18S=null;
	/** Output filename for derived ITS sequences */
	private String outIts=null;
	/** Derived ITS emission gate; outits= implies true, otherwise default OFF. */
	private boolean callIts=false;
	/** GFF filename for comparison/validation of gene calling results */
	private String compareToGff=null;
	private String orfNetPath=null;
	private String orfNetLowPath=null;
	private String orfNetMidPath=null;
	private String orfNetHighPath=null;
	private String[] orfNetPaths=null;
	private String[] stopNetPaths=null;
	private String metaNetPath=null;
	private String[] metaNetPaths=null;
	private float[] gcMeans=null;
	//Default ON (Brian, 2026-08-16): classify each input via QuickClade and use the matching per-phylum PGM.
	//Intended for ISOLATES (one organism per file) -- a metagenome would be misclassified to a single phylum,
	//so set taxonomy=f for mixed samples.  Falls back to the general PGM (with a warning) if the clade server
	//is unreachable, so it never hard-fails offline.  Flag taxonomy=/tax= overrides.  Provisional pending re-sweep.
	private boolean useTaxonomy=true;
	/** Use the LOCAL QuickClade reference database (large multi-GB files) instead of the network
	 * server. Default false -- the server is the lightweight default, and local=t opts INTO the
	 * multi-GB local files if present (falls back to the server, with a warning, if they're not).
	 * This is the REVERSE of QuickClade's own CLI default (clade.CladeSearcher favors local,
	 * falling back to the server only when local deps are missing) -- CallGenes is meant to stay
	 * lightweight by default; the heavy local path is opt-in. (Brian, 2026-08-29) */
	private boolean useLocalClade=false;
	/** Domain detected by the most recent classifyPhylum() call, or null if none/unclassified */
	private String lastDetectedDomain=null;
	/** Phylum detected by the most recent classifyPhylum() call, or null if none/unclassified */
	private String lastDetectedPhylum=null;
	/** "local" or "server[:address]" -- which QuickClade path served the most recent classification,
	 * or null if classification was never attempted (taxonomy=f or percontig=t) */
	private String lastClassificationSource=null;
	private GeneModel selectionDefaultPgm;
	private java.util.HashMap<String,GeneModel> selectionPhylumCache;
	private int selectionThreads;
	private final java.util.HashMap<String,String> selectionPhylumPaths=new java.util.HashMap<>();
	private final java.util.HashMap<String,FileModelSelection> fileModelSelections=new java.util.HashMap<>();
	private boolean freshReplayVerification;
	private boolean perContig=false;
	/** Default physical-contig-edge rescue; ncrnaedge=f restores the legacy policy. */
	private boolean physicalNcrnaEdges=true;
	/** Private cobalamin-clan start-selection experiment; never an implicit default. */
	private boolean rnaAwareCdsStarts=false;
	private String taxAddress="refseq";
	private boolean trnaAlign=true;
	private boolean trnaLibExplicit=false;
	/** Boundary-precision NN paths (trnaboundarynet=/trnaboundarystarttable=/
	 * trnaboundarystoptable=). SHIPPED, DEFAULT ON (Brian, Aug 22 2026, via Noire): left null
	 * here means "not explicitly overridden," NOT "off" -- the post-parse resolution block in
	 * parse() fills these in from the shipped resources (?trna_boundary_net.bbnet etc.) unless
	 * trnaBoundaryDisabled is set. See prok.TrnaCaller.loadBoundaryNet. */
	private String trnaBoundaryNetPath=null, trnaBoundaryStartTablePath=null, trnaBoundaryStopTablePath=null;
	/** Opt-out switch (Brian, Aug 22 2026, via Noire): trnaboundarynet=f/false sets this,
	 * skipping the shipped-default resolution entirely -- the only way to get the pre-Aug-22
	 * no-refiner behavior back. */
	private boolean trnaBoundaryDisabled=false;
	/** Two-net dispatch (Noire's spec, Aug 22 2026, queued directive #2/#3 infrastructure):
	 * trnaboundary5net=/trnaboundary3net= override trnaBoundaryNetPath for just the 5' or 3'
	 * dispatch; whichever of the two is left null falls back to trnaBoundaryNetPath (backward
	 * compatible with the single-shared-net configuration). See the resolution in parse(). */
	private String trnaBoundary5NetPath=null, trnaBoundary3NetPath=null;

	/** Default-on RNase P/SRP umbrella, also required by selected tmRNA/6S and R58/LSU.
	 * Explicit ncrna=f suppresses omitted child defaults before gate validation. */
	public static boolean NCRNA_FAMILIES_ENABLED=true;
	private static boolean RNASEP_ENABLED=true, SRP_ENABLED=true;
	/** Explicit profile override. Omitted profiles use ProkRrnaDefaults independently. */
	public static boolean RRNA17_ENABLED=false;
	static boolean RRNA17_EXPLICIT=false;
	static int DEFAULT_RRNA17_MASK=0;
	public static String RRNA17_PROFILE=null;
	public static String RRNA17_LOADED_PROFILE=null;
	/** Measured caller occurrence threshold for the packaged285 forward17-mers. */
	public static int RRNA16S_SEED_MIN_HITS=2;
	public static boolean RRNA16S_SEED_MIN_HITS_EXPLICIT=false;
	static int RRNA23S_SEED_MIN_HITS=2;
	static float RRNA23S_ID_PASS=.60f;
	static boolean RRNA23S_ID_EXPLICIT=false;
	static String RRNA23S_SEEDS_OVERRIDE=null;
	static boolean RRNA23S_SEED_EXPLICIT=false;
	/** Independent eukaryotic 5S entry point; default off until release calibration is accepted. */
	public static boolean EUK5S_ENABLED=false;
	public static String EUK5S_CONSENSUS_OVERRIDE=null;
	/** Multiplies only euk5S initial score coefficients; positive-overlap rescoring is unchanged. */
	static float EUK5S_WEIGHT=3f;
	static boolean EUK5S_WEIGHT_EXPLICIT=false;
	private final Euk5sRuntimeConfig euk5sRuntime=new Euk5sRuntimeConfig();
	private final Euk18sRuntimeConfig euk18sRuntime=new Euk18sRuntimeConfig();
	private final Prok16sWindowConfig prok16sWindows=new Prok16sWindowConfig();
	private final Prok23sWindowConfig prok23sWindows=new Prok23sWindowConfig();
	private final Prok16sEndpointConfig prok16sEndpoints=new Prok16sEndpointConfig();
	private final Prok23sEndpointConfig prok23sEndpoints=new Prok23sEndpointConfig();
	private final Prok5sEndpointConfig prok5sEndpoints=new Prok5sEndpointConfig();
	public static boolean parseEuk5sFlag(String key, String value){
		if(!key.equalsIgnoreCase("euk5s")){return false;}
		EUK5S_ENABLED=Parse.parseBoolean(value);
		return true;
	}
	public static final int RRNA23S_ENDPOINT_OFF=0, RRNA23S_ENDPOINT_G28=1, RRNA23S_ENDPOINT_G16=2;
	/** No 23S endpoint network is shipped; the discarded G28/G16-C modes are not defaults. */
	public static int RRNA23S_ENDPOINT_MODE=RRNA23S_ENDPOINT_OFF;
	public static boolean RRNA23S_ENDPOINT_EXPLICIT=false;
	/** Default-on matched ablation gate for prok5S HBM detection rescue. */
	public static boolean RRNA17_PROK5S_HBM=true;
	public static boolean RRNA17_PROK5S_HBM_EXPLICIT=false;
	/** Seeded prok5S initial path-score multiplier; positive-overlap CDS rescoring is unchanged. */
	static float RRNA17_PROK5S_WEIGHT=3f;
	static boolean RRNA17_PROK5S_WEIGHT_EXPLICIT=false;
	/** Re-subtract already claimed loci immediately before each generic-ncRNA window alignment. */
	public static boolean NCRNA_REFRESH_CLAIMED_WINDOWS=false;

	public static boolean parseNcrnaRefreshFlag(String key, String value){
		if(!key.equalsIgnoreCase("v2refresh")){return false;}
		NCRNA_REFRESH_CLAIMED_WINDOWS=Parse.parseBoolean(value);
		return true;
	}
	/** Default-on tmRNA gate, subordinate to ncrna; explicit tmrna=f remains available. */
	public static boolean TMRNA_ENABLED=true;
	/** Default-on paired RF00013/RF01685 gate, subordinate to ncrna. */
	public static boolean SIXS_ENABLED=true;
	/** Cobalamin is opt-in directly or through slow mode. */
	public static boolean COBALAMIN_ENABLED=false;
	public static String COBALAMIN_RESOURCE_ROOT=null;
	/** Cobalamin covariance endpoint method, separate from candidate acceptance. */
	public static int COBALAMIN_CM_POLICY=CobalaminCmEndpointRefiner.OFF;
	/** Default-off endpoint hold; the accepted call's detection score is unchanged. */
	public static boolean COBALAMIN_CM_GA=false;
	/** Unselected members retain their ordinary packaged endpoint route. */
	public static int COBALAMIN_CM_MEMBERS=7;
	private static boolean COBALAMIN_CM_EXPLICIT, COBALAMIN_CM_GA_EXPLICIT, COBALAMIN_CM_MEMBERS_EXPLICIT;
	public static int COBALAMIN_MIN_LEN=-1;
	/** Calibrated FMN calling follows the generic-RNA umbrella; explicit opt-out does no resource I/O. */
	public static boolean FMN_ENABLED=true;
	public static String FMN_RESOURCE_ROOT=null;
	public static int FMN_MIN_LEN=-1;
	public static boolean parseFmnFlag(final String key, final String value){
		assert(key!=null) : "CallGenes option dispatch supplies a parsed nonnull key";
		if(key.equalsIgnoreCase("fmn")){
			FMN_ENABLED=Parse.parseBoolean(value);
		}else if(key.equalsIgnoreCase("fmnroot")){
			if(value==null || value.isEmpty()){
				throw new IllegalArgumentException("fmnroot requires a family resource directory");
			}
			FMN_RESOURCE_ROOT=value;
		}else if(key.equalsIgnoreCase("fmnminlen")){
			FMN_MIN_LEN=parseSweepInt(key, value, 1, Integer.MAX_VALUE);
		}else{return false;}
		return true;
	}

	/** TPP and its packaged endpoints follow the generic-RNA default. */
	public static boolean TPP_ENABLED=true;
	/** Opt-in ceiling prevents additional 3' extension across a downstream same-strand CDS start. */
	public static boolean TPP_CDS_STOP=false;
	public static String TPP_RESOURCE_ROOT=null;
	public static int TPP_MIN_LEN=-1;
	public static boolean parseTppFlag(final String a, final String b){
		assert(a!=null) : "CallGenes option dispatch supplies a parsed nonnull name";
		if(a.equalsIgnoreCase("tpp")){
			TPP_ENABLED=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("tppcdsstop")){
			TPP_CDS_STOP=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("tpproot")){
			if(b==null || b.isEmpty()){throw new IllegalArgumentException("tpproot requires a family resource directory");}
			TPP_RESOURCE_ROOT=b;
		}else if(a.equalsIgnoreCase("tppminlen")){
			TPP_MIN_LEN=parseSweepInt(a, b, 1, Integer.MAX_VALUE);
		}else{return false;}
		return true;
	}

	/** Glycine is enabled explicitly within generic ncRNA calling. */
	public static boolean GLYCINE_ENABLED=false;
	public static String GLYCINE_RESOURCE_ROOT=null;
	public static int GLYCINE_MIN_LEN=-1;
	/** Parses activation and family-local input controls; generic sweep options remain shared. */
	public static boolean parseGlycineFlag(final String a, final String b){
		assert(a!=null) : "CallGenes dispatch supplies the parsed option name before family validation";
		if(a.equalsIgnoreCase("glycine")){
			GLYCINE_ENABLED=Parse.parseBoolean(b);
		}else if(a.equalsIgnoreCase("glycineroot")){
			if(b==null || b.isEmpty()){throw new IllegalArgumentException("glycineroot requires a family resource directory");}
			GLYCINE_RESOURCE_ROOT=b;
		}else if(a.equalsIgnoreCase("glycineminlen")){
			GLYCINE_MIN_LEN=parseSweepInt(a, b, 1, Integer.MAX_VALUE);
		}else{return false;}
		return true;
	}

	/** SAM-I and its packaged endpoints follow the generic-RNA default. */
	public static boolean SAM1_ENABLED=true;
	public static String SAM1_RESOURCE_ROOT=null;
	public static int SAM1_MIN_LEN=-1;
	/** Null selects accepted default-on refinement; explicit false disables it independently. */
	public static Boolean SAM1_BOUNDARY_NN_OVERRIDE=null;
	private static int[] SAM1_BOUNDARY_START_OFFSETS=null, SAM1_BOUNDARY_STOP_OFFSETS=null;
	public static boolean parseSam1Flag(final String key, final String value){
		assert(key!=null) : "CallGenes option dispatch supplies a parsed nonnull key";
		if(key.equalsIgnoreCase("sam1") || key.equalsIgnoreCase("sami")){
			SAM1_ENABLED=Parse.parseBoolean(value);
		}else if(key.equalsIgnoreCase("sam1root")){
			if(value==null || value.isEmpty()){
				throw new IllegalArgumentException("sam1root requires a family resource directory");
			}
			SAM1_RESOURCE_ROOT=value;
		}else if(key.equalsIgnoreCase("sam1minlen")){
			SAM1_MIN_LEN=parseSweepInt(key, value, 1, Integer.MAX_VALUE);
		}else if(key.equalsIgnoreCase("sam1boundarynn")){
			SAM1_BOUNDARY_NN_OVERRIDE=Parse.parseBoolean(value);
		}else if(key.equalsIgnoreCase("sam1boundarystartrange")){
			SAM1_BOUNDARY_START_OFFSETS=R58BoundaryConfig.range(value);
		}else if(key.equalsIgnoreCase("sam1boundarystoprange")){
			SAM1_BOUNDARY_STOP_OFFSETS=R58BoundaryConfig.range(value);
		}else{return false;}
		return true;
	}

	/** Explicit SAM-I controls require the family; omitted ranges use its measured registry defaults. */
	public static void validateSam1BoundaryConfig(){
		final boolean ranges=SAM1_BOUNDARY_START_OFFSETS!=null || SAM1_BOUNDARY_STOP_OFFSETS!=null;
		if((Boolean.TRUE.equals(SAM1_BOUNDARY_NN_OVERRIDE) || ranges) && !(SAM1_ENABLED && NCRNA_FAMILIES_ENABLED)){
			throw new IllegalArgumentException("SAM-I boundary controls require sam1=t and ncrna=t");
		}
		// Explicit ranges may remain in an NN-off comparison; no boundary resources load.
	}

	/** Explicit family root is a directory containing the canonical resource manifest. */
	public static boolean parseCobalaminFlag(final String key, final String value){
		if(key.equalsIgnoreCase("cobalamin")){
			COBALAMIN_ENABLED=Parse.parseBoolean(value);
			if(COBALAMIN_ENABLED){NCRNA_FAMILIES_ENABLED=true;}
		}else if(key.equalsIgnoreCase("cobalaminroot")){
			if(value==null || value.isEmpty()){
				throw new IllegalArgumentException("cobalaminroot requires a family resource directory");
			}
			COBALAMIN_RESOURCE_ROOT=value;
		}else if(key.equalsIgnoreCase("cobalaminminlen")){
			COBALAMIN_MIN_LEN=parseSweepInt(key, value, 1, Integer.MAX_VALUE);
		}else if(key.equalsIgnoreCase("cobalamincm")){
			COBALAMIN_CM_EXPLICIT=true;
			if("off".equals(value)){COBALAMIN_CM_POLICY=CobalaminCmEndpointRefiner.OFF;}
			else if("contact".equals(value)){COBALAMIN_CM_POLICY=CobalaminCmEndpointRefiner.CONTACT;}
			else if("32".equals(value)){COBALAMIN_CM_POLICY=CobalaminCmEndpointRefiner.FIXED_32;}
			else if("32only".equals(value)){COBALAMIN_CM_POLICY=CobalaminCmEndpointRefiner.ONLY_32;}
			else if("32to64".equals(value)){COBALAMIN_CM_POLICY=CobalaminCmEndpointRefiner.RETRY_64;}
			else if("24to64".equals(value)){COBALAMIN_CM_POLICY=CobalaminCmEndpointRefiner.RETRY24_64;}
			else if("24to48".equals(value)){COBALAMIN_CM_POLICY=CobalaminCmEndpointRefiner.RETRY24_48;}
			else if("learned".equals(value)){COBALAMIN_CM_POLICY=CobalaminCmEndpointRefiner.LEARNED;}
			else if("pooled".equals(value)){COBALAMIN_CM_POLICY=CobalaminCmEndpointRefiner.POOLED;}
			else{throw new IllegalArgumentException("cobalamincm requires off, contact, 32, 32only, 32to64, 24to64, 24to48, learned or pooled");}
		}else if(key.equalsIgnoreCase("cobalamincmga")){
			COBALAMIN_CM_GA_EXPLICIT=true;
			COBALAMIN_CM_GA=Parse.parseBoolean(value);
		}else if(key.equalsIgnoreCase("cobalamincmmembers")){
			COBALAMIN_CM_MEMBERS_EXPLICIT=true;
			COBALAMIN_CM_MEMBERS=parseCobalaminCmMembers(value);
		}else{return false;}
		return true;
	}
	private static int parseCobalaminCmMembers(final String value){
		if("all".equalsIgnoreCase(value)){return 7;}
		if(value==null || value.isEmpty()){throw new IllegalArgumentException("cobalamincmmembers requires all or a comma list of RF00174, RF01482, RF01689");}
		int mask=0;
		for(final String member:value.split(",", -1)){
			final int bit="RF00174".equalsIgnoreCase(member) ? 1 : "RF01482".equalsIgnoreCase(member) ? 2 : "RF01689".equalsIgnoreCase(member) ? 4 : 0;
			if(bit==0 || (mask&bit)!=0){throw new IllegalArgumentException("Unknown or repeated cobalamincmmembers entry: "+member);}
			mask|=bit;
		}
		assert(mask>0 && mask<=7) : "Each selected B12 member has one distinct registry bit for endpoint routing";
		return mask;
	}
	/** Calibrated default-on endpoint controls; explicit subtype false retains the opt-out. */
	public static final SixsBoundaryConfig SIXS_RF00013_BOUNDARY_CONFIG=new SixsBoundaryConfig("sixs_rf00013");
	public static final SixsBoundaryConfig SIXS_RF01685_BOUNDARY_CONFIG=new SixsBoundaryConfig("sixs_rf01685");
	/** Packaged eukaryotic pair, selected explicitly by euk=t or r58lsu=t. */
	public static boolean R58LSU_ENABLED=false;
	/** Follows paired-family selection unless explicitly overridden. */
	public static boolean R58_BOUNDARY_NN_ENABLED=false;
	/** Explicit overrides win regardless of their position relative to euk/r58lsu. */
	public static boolean R58_BOUNDARY_NN_EXPLICIT=false;
	public static final R58BoundaryConfig R58_BOUNDARY_CONFIG=new R58BoundaryConfig();
	/** When true, preserve the aligned R58 start and refine only the 3' boundary. */
	public static boolean R58_BOUNDARY_3PRIME_ONLY=false;
	public static float R58_BOUNDARY_MARGIN_START=0f;
	public static float R58_BOUNDARY_MARGIN_STOP=0f;
	/** Family-scoped LSU boundary refinement; default off. */
	public static boolean LSU_BOUNDARY_NN_ENABLED=false;
	/** When true, preserve the aligned LSU start and refine only the 3' boundary. */
	public static boolean LSU_BOUNDARY_3PRIME_ONLY=false;
	public static float LSU_BOUNDARY_MARGIN_START=0f;
	public static float LSU_BOUNDARY_MARGIN_STOP=0f;

	public static float parseR58BoundaryMargin(String value){
		final float margin=Float.parseFloat(value);
		if(!Float.isFinite(margin) || margin<0f){
			throw new IllegalArgumentException("R58 boundary margin must be finite and >=0: "+value);
		}
		return margin;
	}

	public static float parseLsuBoundaryMargin(String value){
		final float margin=Float.parseFloat(value);
		if(!Float.isFinite(margin) || margin<0f){
			throw new IllegalArgumentException("LSU boundary margin must be finite and >=0: "+value);
		}
		return margin;
	}
	/** 18S generic-family pilot gate (default OFF; cont.53). */
	static boolean S18_ENABLED=false;
	/** Gate B (C3, Noire's spec plans/c3_ncrnaboundaryscorer_spec.md; G11, 2026-08-28):
	 * global ncRNA boundary refinement, subordinate to Gate A. RNaseP/tmRNA/SRP have
	 * independently accepted default-on refinement; ncrnaboundarynet=t additionally
	 * attempts to lazy-load each family's boundary net/tables/model (see addNcrnaFamily).
	 * OFF by default. REQUIRES Gate A: ncrnaboundarynet=t with ncrna=f is
	 * REJECTED LOUDLY at parse time (Citan's correction, 2026-08-28), not a silent no-op --
	 * see the assert in parse(). */
	public static boolean NCRNA_BOUNDARY_NN_ENABLED=false;
	/** Only an explicitly parsed global flag overrides a packaged boundary default. */
	public static Boolean NCRNA_BOUNDARY_NN_OVERRIDE=null;
	/** Null selects accepted default-on refinement; explicit opt-outs remain independent of the global switch. */
	public static Boolean RNASEP_BOUNDARY_NN_OVERRIDE=null, TMRNA_BOUNDARY_NN_OVERRIDE=null;
	/** Null selects accepted default-on SRP refinement; explicit opt-outs remain independent of the global switch. */
	public static Boolean SRPSMALL_BOUNDARY_NN_OVERRIDE=null, SRPLARGE_BOUNDARY_NN_OVERRIDE=null;

	public static boolean ncrnaBoundaryEnabled(String family){
		assert(family!=null) : "Shared boundary selection must name the family passed to NcrnaFamilyLoader";
		if("rnasep".equals(family)){return RNASEP_BOUNDARY_NN_OVERRIDE==null || RNASEP_BOUNDARY_NN_OVERRIDE;}
		if("tmrna".equals(family)){return TMRNA_BOUNDARY_NN_OVERRIDE==null || TMRNA_BOUNDARY_NN_OVERRIDE;}
		if("srp_small".equals(family)){return SRPSMALL_BOUNDARY_NN_OVERRIDE==null || SRPSMALL_BOUNDARY_NN_OVERRIDE;}
		if("srp_large".equals(family)){return SRPLARGE_BOUNDARY_NN_OVERRIDE==null || SRPLARGE_BOUNDARY_NN_OVERRIDE;}
		if("sixs_rf00013".equals(family)){return SIXS_RF00013_BOUNDARY_CONFIG.enabled(true);}
		if("sixs_rf01685".equals(family)){return SIXS_RF01685_BOUNDARY_CONFIG.enabled(true);}
		if("sam1".equals(family)){return SAM1_BOUNDARY_NN_OVERRIDE==null || SAM1_BOUNDARY_NN_OVERRIDE;}
		return NCRNA_BOUNDARY_NN_ENABLED;
	}

	/** Packaged defaults lose to per-family flags, then an explicitly supplied global flag.
	 * Existing selection for families without a packaged configuration is unchanged.
	 */
	public static Boolean ncrnaBoundaryOverride(String family){
		assert(family!=null) : "Boundary precedence must resolve the selected family";
		final Boolean value;
		if("rnasep".equals(family)){value=RNASEP_BOUNDARY_NN_OVERRIDE;}
		else if("tmrna".equals(family)){value=TMRNA_BOUNDARY_NN_OVERRIDE;}
		else if("srp_small".equals(family)){value=SRPSMALL_BOUNDARY_NN_OVERRIDE;}
		else if("srp_large".equals(family)){value=SRPLARGE_BOUNDARY_NN_OVERRIDE;}
		else if("sixs_rf00013".equals(family)){value=SIXS_RF00013_BOUNDARY_CONFIG.enabledOverride();}
		else if("sixs_rf01685".equals(family)){value=SIXS_RF01685_BOUNDARY_CONFIG.enabledOverride();}
		else if("sam1".equals(family)){value=SAM1_BOUNDARY_NN_OVERRIDE;}
		else{value=null;}
		return value==null ? NCRNA_BOUNDARY_NN_OVERRIDE : value;
	}

	/** P1 (Brian via Citan, 2026-08-28): per-family scavenger candidate-window padding
	 * overrides. -1 means unset -- loadNcrnaResources() uses each family's shipped default
	 * (rnasep 320 / srp_small 75 / srp_large 250 / tmrna 370) when the corresponding flag is absent.
	 * A non-negative value passed via
	 * rnaseppad=/srpsmallpad=/srplargepad=/tmrnapad= (validated >=0 in parse()) overrides
	 * ONLY that family's windowPad argument to addNcrnaFamily; the other families are untouched.
	 * Deliberately narrow: does not touch NcrnaScavenger's window-construction logic itself,
	 * only the constant CallGenes has always passed into it. */
	public static int RNASEP_PAD_OVERRIDE=-1;
	public static int SRPSMALL_PAD_OVERRIDE=-1;
	/** Padding of otherwise discarded intersections only; unset inherits the selected registry policy. */
	public static int SRPSMALL_COLLAPSED_PAD_OVERRIDE=-1;
	public static int SRPLARGE_PAD_OVERRIDE=-1;
	public static int TMRNA_PAD_OVERRIDE=-1;
	/** Calibrated failed-primary rescue margins; primary identity stays unchanged. */
	public static float TMRNA_RESCUE_ID_MARGIN=.005f,TMRNA_RESCUE_HBM_MARGIN=.005f;
	/** Defaults must not make ncrna=f or a single-family selection an invalid override. */
	public static boolean TMRNA_RESCUE_ID_MARGIN_EXPLICIT=false,TMRNA_RESCUE_HBM_MARGIN_EXPLICIT=false;
	static int SIXS_RF00013_PAD_OVERRIDE=-1;
	public static int SIXS_RF01685_PAD_OVERRIDE=-1;

	/** Root of the selected family only; grouped members use the full group directory. */
	private static String NCRNA_FAMILY_ROOT=null;
	private static String SAMIV_RESOURCE_ROOT=null;
	private static String MSIK_RESOURCE_ROOT=null;
	private static String ZMPZTP_RESOURCE_ROOT=null;
	private static String NCRNA_CONSENSUS_DDL_FAMILY=null;
	private static NcrnaConsensusDdlSelection NCRNA_CONSENSUS_DDL_SELECTION=null;
	private static boolean NCRNA_CONSENSUS_DDL_LEGACY=false;
	private static boolean NCRNA_NATIVE_DDL=false, NCRNA_ORDINARY_DDL_DEFAULTS=false;
	private static int NCRNA_DDL_BINS=0, NCRNA_DDL_MIN_HITS=0;
	/** Explicit one-policy table; null opens no file and preserves scalar defaults. */
	private static NcrnaCallerPolicy ncrnaCallerPolicy;
	/** Omitted path means no profile I/O, worker scratch or experimental ORF fields. */
	private String cobalaminDdlPath;
	/** Default-off separate consensus sketches; member resource contents remain unchanged. */
	private boolean cobalaminDdlConsensus;
	private String cobalaminGcPath;
	private double cobalaminGcWeight, cobalaminGcCut;
	private boolean cobalaminGcWeightSet, cobalaminGcCutSet, cobalaminGcRange;
	private NcrnaDdlProfileResource cobalaminDdlProfiles;
	private int cobalaminDdlCap=384;
	private boolean cobalaminDdlCapSet;

	/** Engineering-sweep controls. The generic overrides deliberately require one explicit
	 * family so a command cannot silently apply one value to biologically different callers. */
	public static String NCRNA_FAMILY_FILTER=null;
	private static final ArrayList<NcrnaFamilyRegistry.OptIn> NCRNA_OPT_IN=new ArrayList<NcrnaFamilyRegistry.OptIn>();
	/** Paired explicit models for a single generic family; other resource roles remain unchanged. */
	public static String NCRNA_CONSENSUS_OVERRIDE=null,NCRNA_MODELS_OVERRIDE=null;
	static String NCRNA_KMERS_OVERRIDE=null;
	/** Targeted index controls and euk5S-only seed/length controls; unset preserves defaults. */
	public static int NCRNA_SEED_MIN_HITS_OVERRIDE=-1, NCRNA_INDEX_K_OVERRIDE=-1;
	public static int NCRNA_INDEX_TOP_N_OVERRIDE=-1, NCRNA_INDEX_MIN_HITS_OVERRIDE=-1,
		NCRNA_MAX_LEN_OVERRIDE=-1;
	static Boolean NCRNA_STRICT_INDEX_OVERRIDE=null, NCRNA_RANKED_FALLBACK_OVERRIDE=null;
	public static Boolean NCRNA_ADAPTIVE_MINHITS_OVERRIDE=null;
	public static float NCRNA_ADAPT_FLOOR_OVERRIDE=-1f, NCRNA_ADAPT_TOPFRAC_OVERRIDE=-1f,
		NCRNA_ADAPT_QFRAC_OVERRIDE=-1f;
	public static int R58_MINLEN_OVERRIDE=-1;
	static final IndexOverrides R58_INDEX_OVERRIDES=new IndexOverrides(), LSU_INDEX_OVERRIDES=new IndexOverrides();
	private static final IndexOverrides NO_INDEX_OVERRIDES=new IndexOverrides();
	static String RNASEP_KMERS_OVERRIDE=null;
	static String SRPSMALL_KMERS_OVERRIDE=null;
	public static String SRPLARGE_KMERS_OVERRIDE=null;
	public static String TMRNA_KMERS_OVERRIDE=null;
	public static String SIXS_RF00013_KMERS_OVERRIDE=null;
	public static String SIXS_RF01685_KMERS_OVERRIDE=null;
	public static String R58_KMERS_OVERRIDE=null, R58_CONSENSUS_OVERRIDE=null, R58_MODELS_OVERRIDE=null;
	public static String LSU_KMERS_OVERRIDE=null, LSU_CONSENSUS_OVERRIDE=null, LSU_MODELS_OVERRIDE=null;
	public static String R58_BOUNDARY_NET_OVERRIDE=null;
	public static String R58_BOUNDARY_START_TABLE_OVERRIDE=null;
	public static String R58_BOUNDARY_STOP_TABLE_OVERRIDE=null;
	public static String LSU_BOUNDARY_NET_OVERRIDE=null;
	public static String LSU_BOUNDARY_START_TABLE_OVERRIDE=null;
	public static String LSU_BOUNDARY_STOP_TABLE_OVERRIDE=null;
	static String S18_KMERS_OVERRIDE=null, S18_CONSENSUS_OVERRIDE=null, S18_MODELS_OVERRIDE=null;
	public static String TMRNA_CONSENSUS_OVERRIDE=null;
	static String TMRNA_MODELS_OVERRIDE=null;
	public static int NCRNA_WINDOW_PAD_OVERRIDE=-1;
	public static float NCRNA_ID_PASS_OVERRIDE=-1f;
	public static float NCRNA_ID_BORDERLINE_OVERRIDE=-1f;
	public static float NCRNA_HBM_PASS_OVERRIDE=-1f;
	static float NCRNA_SCORE_A_OVERRIDE=0f;
	static float NCRNA_SCORE_B_OVERRIDE=0f;
	static float RNASEP_SCORE_A_OVERRIDE=0f;
	static float RNASEP_SCORE_B_OVERRIDE=0f;
	static float SRPSMALL_SCORE_A_OVERRIDE=0f;
	static float SRPSMALL_SCORE_B_OVERRIDE=0f;
	static float SRPLARGE_SCORE_A_OVERRIDE=0f;
	static float SRPLARGE_SCORE_B_OVERRIDE=0f;
	public static float TMRNA_SCORE_A_OVERRIDE=0f;
	static float TMRNA_SCORE_B_OVERRIDE=0f;
	static boolean NCRNA_SCORE_A_OVERRIDE_SET=false, NCRNA_SCORE_B_OVERRIDE_SET=false;
	static boolean RNASEP_SCORE_A_OVERRIDE_SET=false, RNASEP_SCORE_B_OVERRIDE_SET=false;
	static boolean SRPSMALL_SCORE_A_OVERRIDE_SET=false, SRPSMALL_SCORE_B_OVERRIDE_SET=false;
	static boolean SRPLARGE_SCORE_A_OVERRIDE_SET=false, SRPLARGE_SCORE_B_OVERRIDE_SET=false;
	public static boolean TMRNA_SCORE_A_OVERRIDE_SET=false;
	static boolean TMRNA_SCORE_B_OVERRIDE_SET=false;
	static float NCRNA_COLLAPSE_FRAC_OVERRIDE=-1f;

	/** Gate A/B combination validator (Citan's correction, 2026-08-28), factored out of
	 * parse() into its own package-visible, directly testable method: ncrnaboundarynet=t
	 * with ncrna=f is a nonsensical combination (nothing to attach boundary refinement to),
	 * and must fail loud as invalid input rather than silently no-op. Reads the two static
	 * gate fields directly (not parameterized) since parse() has no other state to pass and
	 * a test can simply set the fields before calling. */
	public static void validateNcrnaGateCombo(){
		validateSam1BoundaryConfig();
		R58_BOUNDARY_CONFIG.validate(R58_BOUNDARY_NN_ENABLED);
		SIXS_RF00013_BOUNDARY_CONFIG.validate(NCRNA_FAMILIES_ENABLED, SIXS_ENABLED, true);
		SIXS_RF01685_BOUNDARY_CONFIG.validate(NCRNA_FAMILIES_ENABLED, SIXS_ENABLED, true);
		if(Boolean.TRUE.equals(RNASEP_BOUNDARY_NN_OVERRIDE) && !(NCRNA_FAMILIES_ENABLED && RNASEP_ENABLED)){
			throw new IllegalArgumentException("rnasepboundarynn=t requires ncrna=t and rnasep=t");
		}
		if(Boolean.TRUE.equals(TMRNA_BOUNDARY_NN_OVERRIDE) && !(NCRNA_FAMILIES_ENABLED && TMRNA_ENABLED)){
			throw new IllegalArgumentException("tmrnaboundarynn=t requires ncrna=t and tmrna=t");
		}
		if(Boolean.TRUE.equals(SRPSMALL_BOUNDARY_NN_OVERRIDE) && !(NCRNA_FAMILIES_ENABLED && SRP_ENABLED)){
			throw new IllegalArgumentException("srpsmallboundarynn=t requires ncrna=t and srp=t");
		}
		if(Boolean.TRUE.equals(SRPLARGE_BOUNDARY_NN_OVERRIDE) && !(NCRNA_FAMILIES_ENABLED && SRP_ENABLED)){
			throw new IllegalArgumentException("srplargeboundarynn=t requires ncrna=t and srp=t");
		}
		assert(!NCRNA_BOUNDARY_NN_ENABLED || NCRNA_FAMILIES_ENABLED) : "ncrnaboundarynet=t requires "
			+"ncrna=t (or generalncrna=t) -- boundary refinement has no families to attach to "
			+"when generic ncRNA calling itself is off.";
		assert(!TMRNA_ENABLED || NCRNA_FAMILIES_ENABLED) : "tmrna=t requires ncrna=t (or generalncrna=t)";
		assert(!SIXS_ENABLED || NCRNA_FAMILIES_ENABLED) : "sixs=t requires ncrna=t (or generalncrna=t)";
		if(COBALAMIN_ENABLED && !NCRNA_FAMILIES_ENABLED){throw new IllegalArgumentException("cobalamin=t requires ncrna=t");}
		if(COBALAMIN_CM_POLICY!=CobalaminCmEndpointRefiner.OFF && !COBALAMIN_ENABLED){
			throw new IllegalArgumentException("cobalamincm requires cobalamin=t; it does not enable a family implicitly");
		}
		if(COBALAMIN_CM_GA && COBALAMIN_CM_POLICY==CobalaminCmEndpointRefiner.OFF){
			throw new IllegalArgumentException("cobalamincmga=t requires an enabled cobalamincm policy");
		}
		if(COBALAMIN_CM_MEMBERS!=7 && COBALAMIN_CM_POLICY==CobalaminCmEndpointRefiner.OFF){
			throw new IllegalArgumentException("An explicit cobalamincmmembers subset requires an enabled cobalamincm policy");
		}
		if(FMN_ENABLED && !NCRNA_FAMILIES_ENABLED){throw new IllegalArgumentException("fmn=t requires ncrna=t");}
		if(SAM1_ENABLED && !NCRNA_FAMILIES_ENABLED){throw new IllegalArgumentException("sam1=t requires ncrna=t");}
		if(TPP_ENABLED && !NCRNA_FAMILIES_ENABLED){throw new IllegalArgumentException("tpp=t requires ncrna=t");}
		if(GLYCINE_ENABLED && !NCRNA_FAMILIES_ENABLED){throw new IllegalArgumentException("glycine=t requires ncrna=t");}
		if(TPP_CDS_STOP && !TPP_ENABLED){throw new IllegalArgumentException("tppcdsstop=t requires tpp=t");}
		assert(!R58LSU_ENABLED || NCRNA_FAMILIES_ENABLED) : "r58lsu=t requires ncrna=t (or generalncrna=t)";
		assert(!S18_ENABLED || NCRNA_FAMILIES_ENABLED) : "s18=t requires ncrna=t (or generalncrna=t)";
		assert(!R58LSU_ENABLED || !NCRNA_BOUNDARY_NN_ENABLED) : "r58lsu=t currently requires ncrnaboundarynet=f";
		if(R58_BOUNDARY_NN_ENABLED && !(NCRNA_FAMILIES_ENABLED && R58LSU_ENABLED)){
			throw new IllegalArgumentException("r58ncrnaboundarynet=t requires ncrna=t and r58lsu=t");
		}
		if(R58_BOUNDARY_3PRIME_ONLY && !R58_BOUNDARY_NN_ENABLED){
			throw new IllegalArgumentException("r58ncrnaboundary3primeonly=t requires r58ncrnaboundarynet=t");
		}
		final boolean hasR58BoundaryOverrides=(R58_BOUNDARY_NET_OVERRIDE!=null
			|| R58_BOUNDARY_START_TABLE_OVERRIDE!=null || R58_BOUNDARY_STOP_TABLE_OVERRIDE!=null
			|| R58_BOUNDARY_MARGIN_START!=0f || R58_BOUNDARY_MARGIN_STOP!=0f);
		if(hasR58BoundaryOverrides && !R58_BOUNDARY_NN_ENABLED){
			throw new IllegalArgumentException("R58 boundary resources/margins require r58ncrnaboundarynet=t");
		}
		if(LSU_BOUNDARY_NN_ENABLED && !(NCRNA_FAMILIES_ENABLED && R58LSU_ENABLED)){
			throw new IllegalArgumentException("lsuncrnaboundarynet=t requires ncrna=t and r58lsu=t");
		}
		if(LSU_BOUNDARY_3PRIME_ONLY && !LSU_BOUNDARY_NN_ENABLED){
			throw new IllegalArgumentException("lsuncrnaboundary3primeonly=t requires lsuncrnaboundarynet=t");
		}
		final boolean hasLsuBoundaryOverrides=(LSU_BOUNDARY_NET_OVERRIDE!=null
			|| LSU_BOUNDARY_START_TABLE_OVERRIDE!=null || LSU_BOUNDARY_STOP_TABLE_OVERRIDE!=null
			|| LSU_BOUNDARY_MARGIN_START!=0f || LSU_BOUNDARY_MARGIN_STOP!=0f);
		if(hasLsuBoundaryOverrides && !LSU_BOUNDARY_NN_ENABLED){
			throw new IllegalArgumentException("LSU boundary resources/margins require lsuncrnaboundarynet=t");
		}
	}

	public static void validateRrna17GateCombo(){
		if(EUK5S_WEIGHT_EXPLICIT && !(EUK5S_ENABLED
				|| (RRNA17_ENABLED && ("euk".equals(RRNA17_PROFILE) || "euk5s".equals(RRNA17_PROFILE))))){
			throw new IllegalArgumentException("euk5sweight requires euk5s=t, rrna17=euk, or rrna17=euk5s");
		}
		if(EUK5S_CONSENSUS_OVERRIDE!=null && !(EUK5S_ENABLED
				|| (RRNA17_ENABLED && ("euk".equals(RRNA17_PROFILE) || "euk5s".equals(RRNA17_PROFILE))))){
			throw new IllegalArgumentException("euk5sconsensus requires euk5s=t, rrna17=euk, or rrna17=euk5s");
		}
		if(EUK5S_ENABLED && RRNA17_ENABLED && ("euk".equals(RRNA17_PROFILE) || "euk5s".equals(RRNA17_PROFILE))){
			throw new IllegalArgumentException("Duplicate euk5S registration; use euk5s=t or an euk5S rrna17 profile, not both");
		}
		if(RRNA17_ENABLED &&
				!("5s".equals(RRNA17_PROFILE) || "16s".equals(RRNA17_PROFILE) ||
				"23s".equals(RRNA17_PROFILE) || "prok".equals(RRNA17_PROFILE) ||
				"euk".equals(RRNA17_PROFILE) || "euk18s".equals(RRNA17_PROFILE) ||
				"euk5s".equals(RRNA17_PROFILE))){
			throw new IllegalArgumentException("rrna17 must be 5s, 16s, 23s, prok, euk, euk18s, euk5s, or f");
		}
		if(RRNA17_ENABLED && "5s".equals(RRNA17_PROFILE)){
			if(call5S){throw new IllegalArgumentException("rrna17=5s requires call5s=f to prevent mixed-method5S calls");}
			if(EUK5S_ENABLED){
				throw new IllegalArgumentException("rrna17=5s cannot compete with euk5s=t for the same5S output type");
			}
		}else if(RRNA17_ENABLED && "16s".equals(RRNA17_PROFILE)){
			if(call16S){
				throw new IllegalArgumentException("rrna17=16s requires call16s=f to prevent duplicate mixed-method 16S calls");
			}
		}else if(RRNA17_ENABLED && "23s".equals(RRNA17_PROFILE)){
			if(call23S){
				throw new IllegalArgumentException("rrna17=23s requires call23s=f to prevent duplicate mixed-method 23S calls");
			}
		}else if(RRNA17_ENABLED && "prok".equals(RRNA17_PROFILE)){
			//The combined profile replaces these PGM callers;5S is resolved when its seed resource loads.
			call16S=false;call23S=false;
		}else if(RRNA17_ENABLED && (call16S || call18S || call23S || call5S)){
			throw new IllegalArgumentException("rrna17 requires call16s=f call23s=f call5s=f call18s=f "+
				"to prevent duplicate mixed-method rRNA calls");
		}
		if(RRNA16S_SEED_MIN_HITS_EXPLICIT && !seededRrnaFamily(r16S)){
			throw new IllegalArgumentException("rrna16sseedminhits requires rrna17=16s or rrna17=prok");
		}
		if(RRNA23S_ENDPOINT_EXPLICIT && !seededRrnaFamily(r23S)){
			throw new IllegalArgumentException("rrna23sendpoint requires rrna17=23s or rrna17=prok");
		}
		if(RRNA23S_SEED_EXPLICIT && !seededRrnaFamily(r23S)){
			throw new IllegalArgumentException("23S seed controls require rrna17=23s or rrna17=prok");
		}
		if(RRNA23S_ID_EXPLICIT && !seededRrnaFamily(r23S)){
			throw new IllegalArgumentException("rrna23sidpass requires rrna17=23s or rrna17=prok");
		}
		if(RRNA17_PROK5S_HBM_EXPLICIT && !seededRrnaFamily(r5S)){
			throw new IllegalArgumentException("rrna17prok5shbm requires rrna17=5s or prok");
		}
		if(RRNA17_PROK5S_WEIGHT_EXPLICIT && !seededRrnaFamily(r5S)){
			throw new IllegalArgumentException("rrna17prok5sweight requires rrna17=5s or prok");
		}
	}

	static void setRrna23sIdentity(String value){
		RRNA23S_ID_PASS=parseUnitFloat("rrna23sidpass",value);RRNA23S_ID_EXPLICIT=true;
	}
	public static void setRrna17Prok5sHbm(String value){
		RRNA17_PROK5S_HBM=Parse.parseBoolean(value);
		RRNA17_PROK5S_HBM_EXPLICIT=true;
	}
	static void setRrna17Prok5sWeight(String value){
		if(value==null){throw new IllegalArgumentException("rrna17prok5sweight requires a finite positive number");}
		final float weight=Float.parseFloat(value);
		if(!Float.isFinite(weight) || weight<=0){
			throw new IllegalArgumentException("rrna17prok5sweight must be finite and positive: "+value);
		}
		RRNA17_PROK5S_WEIGHT=weight;RRNA17_PROK5S_WEIGHT_EXPLICIT=true;
	}
	static void setEuk5sWeight(String value){
		if(value==null){throw new IllegalArgumentException("euk5sweight requires a finite positive number");}
		final float weight=Float.parseFloat(value);
		if(!Float.isFinite(weight) || weight<=0){
			throw new IllegalArgumentException("euk5sweight must be finite and positive: "+value);
		}
		EUK5S_WEIGHT=weight;EUK5S_WEIGHT_EXPLICIT=true;
	}

	public static void setRrna23SEndpointMode(String value){
		if(value==null){throw new IllegalArgumentException("rrna23sendpoint requires g28, g16, or off");}
		if(value.equalsIgnoreCase("g28") || value.equalsIgnoreCase("alignmentfree")
				|| value.equalsIgnoreCase("alignment-free")){
			RRNA23S_ENDPOINT_MODE=RRNA23S_ENDPOINT_G28;
		}else if(value.equalsIgnoreCase("g16") || value.equalsIgnoreCase("g16c") || value.equalsIgnoreCase("accuracy")){
			RRNA23S_ENDPOINT_MODE=RRNA23S_ENDPOINT_G16;
		}else if(value.equalsIgnoreCase("off") || value.equalsIgnoreCase("f") || value.equalsIgnoreCase("false")){
			RRNA23S_ENDPOINT_MODE=RRNA23S_ENDPOINT_OFF;
		}else{throw new IllegalArgumentException("rrna23sendpoint must be g28, g16, or off: "+value);}
		RRNA23S_ENDPOINT_EXPLICIT=true;
	}

	public static void setRrna17Profile(String value){
		RRNA17_EXPLICIT=true;
		if(value!=null && (value.equalsIgnoreCase("f") || value.equalsIgnoreCase("false"))){
			RRNA17_ENABLED=false;
			RRNA17_PROFILE=null;
		}else if(value!=null && (value.equalsIgnoreCase("5s") || value.equalsIgnoreCase("16s") ||
				value.equalsIgnoreCase("23s") || value.equalsIgnoreCase("prok") ||
				value.equalsIgnoreCase("euk") || value.equalsIgnoreCase("euk18s") ||
				value.equalsIgnoreCase("euk5s"))){
			RRNA17_ENABLED=true;
			RRNA17_PROFILE=value.toLowerCase();
		}else{
			throw new IllegalArgumentException("rrna17 must be 5s, 16s, 23s, prok, euk, euk18s, euk5s, or f: "+value);
		}
	}

	/** Existing *only selectors suppress newly default-on generic families unless explicitly requested. */
	public static boolean isSingleFamilyFlag(String key){
		assert(key!=null):"PGMTools.parseStatic supplied a parsed option name";
		return key.equals("cdsonly") || key.equals("callcdsonly") || key.equals("trnaonly") ||
			key.equals("calltrnaonly") || key.equals("16sonly") || key.equals("call16sonly") ||
			key.equals("23sonly") || key.equals("call23sonly")
			|| key.equals("5sonly") || key.equals("call5sonly") || key.equals("18sonly") || key.equals("call18sonly");
	}

	/** Group selections follow argument order; later individual family switches still override them. */
	public static void setEukFamilies(boolean enabled, Euk18sRuntimeConfig config){
		assert(config!=null):"The euk convenience flag must configure the same18S runtime that parse applies";
		config.enabled=enabled;EUK5S_ENABLED=enabled;setR58LsuEnabled(enabled);
	}

	/** Preserve explicit contradictions for validateNcrnaGateCombo; only omitted child defaults follow the umbrella. */
	public static void resolveNcrnaDefaults(boolean tmrnaExplicit, boolean sixsExplicit,
			boolean eukRequested, boolean singleFamily){
		resolveNcrnaDefaults(tmrnaExplicit, sixsExplicit, eukRequested, singleFamily, false);
	}
	public static void resolveNcrnaDefaults(boolean tmrnaExplicit, boolean sixsExplicit,
			boolean eukRequested, boolean singleFamily, boolean fmnExplicit){
		resolveNcrnaDefaults(tmrnaExplicit, sixsExplicit, eukRequested, singleFamily,
			false, fmnExplicit, false, false, false);
	}

	/** Suppress omitted riboswitch defaults for the umbrella opt-out or a single-type caller. */
	private static void resolveNcrnaDefaults(boolean tmrnaExplicit, boolean sixsExplicit,
			boolean eukRequested, boolean singleFamily, boolean cobalaminExplicit, boolean fmnExplicit,
			boolean sam1Explicit, boolean tppExplicit, boolean glycineExplicit){
		if(singleFamily || !NCRNA_FAMILIES_ENABLED){
			if(!cobalaminExplicit){COBALAMIN_ENABLED=false;}
			if(!fmnExplicit){FMN_ENABLED=false;}
			if(!sam1Explicit){SAM1_ENABLED=false;}
			if(!tppExplicit){TPP_ENABLED=false;}
			if(!glycineExplicit){GLYCINE_ENABLED=false;}
		}
		//An enabled paired family explicitly implies its infrastructure; a later euk=f does not.
		if(singleFamily && !R58LSU_ENABLED && !COBALAMIN_ENABLED && !FMN_ENABLED
			&& !SAM1_ENABLED && !TPP_ENABLED && !GLYCINE_ENABLED){NCRNA_FAMILIES_ENABLED=false;}
		if(eukRequested && R58LSU_ENABLED){NCRNA_FAMILIES_ENABLED=true;}
		if(!NCRNA_FAMILIES_ENABLED){
			if(!tmrnaExplicit){TMRNA_ENABLED=false;}
			if(!sixsExplicit){SIXS_ENABLED=false;}
		}
	}

	/** ITS follows the final18S+5.8S+LSU selection; explicit its=f wins over automatic triggers and outits. */
	public static boolean resolveIts(Boolean explicit, boolean outputRequested, boolean s18, boolean r58Lsu){
		return explicit!=null ? explicit.booleanValue() : outputRequested || (s18 && r58Lsu);
	}

	/** The family-specific opt-in is sufficient by itself; callers should not need the
	 * redundant {@code ncrna=t} umbrella flag as well. Explicitly disabling the umbrella
	 * after this option is still diagnosed by validateNcrnaGateCombo(). */
	public static void setR58LsuEnabled(boolean enabled){
		R58LSU_ENABLED=enabled;
		if(!R58_BOUNDARY_NN_EXPLICIT){R58_BOUNDARY_NN_ENABLED=enabled;}
		if(enabled){NCRNA_FAMILIES_ENABLED=true;}
	}
	public static void setR58BoundaryEnabled(boolean enabled){
		R58_BOUNDARY_NN_ENABLED=enabled;R58_BOUNDARY_NN_EXPLICIT=true;
	}

	/** Output filename for statistics summary */
	private String outStats="stderr";
	/** Enables explicit experimental warning capture while binding tail-cascade resources. */
	private boolean tailCascadeTestMode=false;
	/** Snapshot from startup resource loading, retained for agreed caller metadata surfaces. */
	private prot.FamilyEval.TestingMode callerTestingMode=prot.FamilyEval.TestingMode.disabled();
	/** Optional, default-off 5S consensus-attempt TSV diagnostic. */
	private String fiveSAttemptLog=null;
	private boolean tailFamilyCatalog=false;
	/** Optional HEADS native-start candidate diagnostic, omitted for ordinary calling. */
	private String headStartDiagLog=null;
	private String r4StartChoiceDiagLog=null;
	private boolean headStartFreeEndDiag=false;
	private boolean headStartShortDiag=false;
	private String shortObservationManifest, shortObservationSha80;
	private HeadStartDiagSink headStartDiagSink;
	private R4StartChoiceDiagSink r4StartChoiceDiagSink;
	/** Optional stage TSV, shared across workers; omitted means no diagnostic output. */
	private String ncrnaDiagLog=null;
	/** Optional generated-vote evidence, independent of the established stage logger. */
	private String ncrnaVoteDiagLog=null;
	/** Optional source-qualified ungated boundary evidence; never enabled by default. */
	private String ncrnaBoundaryTraceLog=null, ncrnaBoundaryTraceFamily=null;
	/** Optional complete selected path/report geometry, separate from candidate events. */
	private String ncrnaSelectionTraceLog=null;
	/** Explicit observation mode; full score tracing keeps its existing resource restrictions. */
	private boolean ncrnaBoundaryInvocationsOnly=false;
	private NcrnaBoundaryTrace.Writer boundaryTraceWriter=null;
	/** Output filename for gene length histogram */
	private String geneHistFile=null;
	/** Whether to output statistics in JSON format */
	private boolean json_out=false;
	
	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	/** FileFormat object for GFF output configuration */
	private final FileFormat ffoutGff;
	/** FileFormat object for amino acid output configuration */
	private final FileFormat ffoutAmino;
	/** FileFormat object for 16S rRNA output configuration */
	private final FileFormat ffout16S;
	/** FileFormat object for 18S rRNA output configuration */
	private final FileFormat ffout18S;
	/** FileFormat object for derived ITS output configuration */
	private final FileFormat ffoutIts;
	
	/** Determines how sequence is processed if it will be output */
	int mode=TRANSLATE;
	
	/** Translate nucleotides to amino acids */
	private static final int TRANSLATE=1;
	/** Translate nucleotides to amino acids,
	 * then translate back to nucleotides */
	private static final int RETRANSLATE=2;
	/** Re-encode coding regions of nucleotide
	 * sequences as a canonical codons */
	private static final int RECODE=3;
	
	/*--------------------------------------------------------------*/
	
	/** Output stream for progress messages and logging */
	private PrintStream outstream=System.err;
	/** Whether to print verbose progress and debugging information */
	public boolean verbose=false;
	/** Whether to include extended statistics in output */
	public boolean extendedStats=false;
	/** Flag indicating whether processing encountered errors */
	public boolean errorState=false;
	/** Whether to overwrite existing output files */
	private boolean overwrite=true;
	/** Whether to append to existing output files instead of overwriting */
	private boolean append=false;
	/** Opt-in zero-based input-boundary comments, emitted only by the GFF publisher. */
	private boolean gffInputOrdinal=false;
	/**
	 * Whether to maintain input order in output (may cause hanging on some sequences)
	 */
	//TODO: Possible bug [prok/CallGenes#002] (MEDIUM; gated on ordered=true) - RNA sequence streams still add(..., r.numericID)
	//only when fetchType/deriveIts emit a nonempty list. A read producing no gene
	//of that RNA type leaves a gap in the per-numericID ordered stream. Amino output
	//is repaired by emitting one possibly-empty list per CRIS batch from processList.
	// OK for GFF and amino output; sparse RNA sequence outputs still need batchwise emission.
	private boolean ordered=false;
	
}
