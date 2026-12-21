package prot;

import java.io.IOException;
import java.io.BufferedWriter;
import java.io.PrintStream;
import java.lang.management.ManagementFactory;
import java.lang.management.ThreadMXBean;
import java.nio.charset.StandardCharsets;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Locale;
import java.util.concurrent.CompletableFuture;
import java.util.concurrent.atomic.AtomicInteger;

import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.Parse;
import parse.Parser;
import prok.CallGenes;
import prok.GeneModel;
import shared.Shared;
import shared.Tools;
import stream.Read;
import structures.ByteBuilder;

/**
 * Public assembly-batch engine. Taxonomy is prepared before PGM selection and gene calling. Eligible
 * single-bin server taxonomy can overlap caller-resource setup. Each gene/inference worker owns its scratch while sharing frozen
 * bindings. A report is published only after every input bin succeeds.
 *
 * Caller resources can be loaded independently.
 *
 * @author Yoimiya
 */
public final class MagQCAssemblyBatch {

	/** Runs the native public client; the prok.ProkCC facade preserves its public name. */
	public static void main(String[] args) throws Exception{
		new MagQCAssemblyBatch(args).process();
	}

	/** Parses one optional relocatable release config and ordinary public flags. */
	public MagQCAssemblyBatch(String[] args) throws IOException{
		this(args, false);
	}

	/** The package fixture may retain raw rows to compare against the independent harness. */
	MagQCAssemblyBatch(String[] args, boolean retainVectors_) throws IOException{
		this(args, retainVectors_, false);
	}

	/** Offline exporters may retain observed v2 rows without changing public inference. */
	MagQCAssemblyBatch(String[] args, boolean retainVectors_, boolean retainPrepared_) throws IOException{
		this(args,retainVectors_,retainPrepared_,false);
	}

	/** Full-reference census reuses calling workers without loading QC subnet/composite prediction networks. */
	MagQCAssemblyBatch(String[] args, boolean retainVectors_, boolean retainPrepared_, boolean countOnly_) throws IOException{
		retainVectors=retainVectors_;
		retainPrepared=retainPrepared_;
		countOnly=countOnly_;
		configInput=configInput(args);
		options=parseOptions(args);
		expandedConfigured=MagQCExpandedAssignment.configured(options);
		final boolean cascade=MagQCWholeGeneAssigner.enabled(options);
		MagQCWholeGeneAssigner.validateForAssignment(options);
		if(cascade && !expandedConfigured){
			throw new IllegalArgumentException("Saved cascade assignment requires the authenticated expanded reference");
		}
		if(countOnly && (retainVectors || retainPrepared || !expandedConfigured || !MagQCCallerProfile.enabled(options)
			|| options.containsKey("netmetadata") || options.containsKey("errorcalibration"))){
			throw new IllegalArgumentException("Census requires the shared caller and full reference, without prediction/capture/calibration modes");
		}
		if(options.containsKey("netmetadata")!=options.containsKey("netmetadatasha80")){
			throw new IllegalArgumentException("netmetadata and netmetadatasha80 must be supplied together");
		}
		sharedComposite=lockedMode(required("compositemode"));
		if(options.containsKey("netmetadata") && sharedComposite){
			throw new IllegalArgumentException("netmetadata currently requires compositemode=worker to retain verification context");
		}
		sharedSubnets=lockedMode(required("subnetmode"));
		final String loadMode=required("loadmode");
		parallelLoad=!countOnly && parallelMode(loadMode);
		swapNL=Parse.parseBoolean(required("swapnl"));
		verbose=Parse.parseBoolean(required("verbose"));
		timings=options.containsKey("timings") && Parse.parseBoolean(required("timings"));
		timingDetail=timings && options.containsKey("timingdetail") && Parse.parseBoolean(required("timingdetail"));
		if(timingDetail && parallelLoad){
			throw new IllegalArgumentException("timingdetail uses process CPU deltas and requires loadmode=serial");
		}
		jobs=inputs(required("in"));
		if(timingDetail && jobs.size()!=1){
			throw new IllegalArgumentException("timingdetail uses process CPU deltas and requires one input");
		}
		detailTimings=timingDetail ? new PhaseTotals() : null;
		if(timingDetail){for(Job job:jobs){job.detailTimings=new PhaseTotals();}}
		summaryOutput=countOnly ? null : prok.ProkCC.summaryDestination(required("summary"), jobs.size());
		final String threadOption=options.get("t");
		final int requestedThreads=threadOption==null ? Shared.threads() : Parse.parseIntKMG(threadOption);
		if(requestedThreads<1){throw new IllegalArgumentException("t must be positive");}
		threads=Math.min(jobs.size(), requestedThreads);
		final int contigWorkers=singleWorkers(options,SINGLE_CONTIG_THREADS,
			DEFAULT_SINGLE_CONTIG_THREADS,MAX_SINGLE_CONTIG_THREADS);
		singleContigThreads=jobs.size()==1 ? Math.min(requestedThreads,contigWorkers) : 1;
		final int assignmentWorkers=singleWorkers(options,SINGLE_ASSIGN_THREADS,
			Math.min(requestedThreads,DEFAULT_SINGLE_ASSIGN_THREADS),MAX_SINGLE_ASSIGN_THREADS);
		singleAssignmentThreads=cascade && jobs.size()==1 ? assignmentWorkers : 1;
		passes=Integer.parseInt(required("passes"));
		if(passes<1){throw new IllegalArgumentException("passes must be positive");}
		if(timingDetail && passes!=2){
			throw new IllegalArgumentException("timingdetail rows require passes=2 for the measured two-pass ProkCC recipe");
		}
		if(!required("policy").equals("BOUNDED_LOOKAHEAD") || !required("lookahead").equals("4")){
			throw new IllegalArgumentException("This release requires policy=BOUNDED_LOOKAHEAD lookahead=4");
		}
		pgmMode=required("pgmmode");
		if(!pgmMode.equals("taxonomy") && !pgmMode.equals("default") && !pgmMode.equals("contigtaxonomy")){
			throw new IllegalArgumentException("pgmmode must be taxonomy, default, or contigtaxonomy");
		}
		taxMode=required("taxmode");
		if(!taxMode.equals("server") && !taxMode.equals("local")){
			throw new IllegalArgumentException("taxmode must be server or local");
		}
		pgmContigMin=Parse.parseIntKMG(required("pgmcontigmin"));
		if(pgmContigMin<1){throw new IllegalArgumentException("pgmcontigmin must be positive");}
		pgmContigBatchBp=Parse.parseIntKMG(required("pgmcontigbatchbp"));
		if(pgmContigBatchBp<1){throw new IllegalArgumentException("pgmcontigbatchbp must be positive");}
		if(pgmMode.equals("contigtaxonomy") && passes!=1){
			throw new IllegalArgumentException("pgmmode=contigtaxonomy requires passes=1");
		}
		override=MagQCAssemblyInput.overrideTaxonomy(options);
		overlapTaxonomyCaller=parallelLoad && loadMode.equals(LOAD_OVERLAP) && jobs.size()==1
			&& taxMode.equals("server") && override==null && MagQCCallerProfile.enabled(options);
		if(pgmMode.equals("contigtaxonomy") && override!=null){
			throw new IllegalArgumentException("pgmmode=contigtaxonomy cannot use a taxonomy override");
		}
		calibration=countOnly ? null : MagQCErrorCalibration.fromOptions(options);
		String output=options.get("out");
		if("null".equalsIgnoreCase(output)){output=null;}
		else if("-".equals(output)){output="stdout";}
		final boolean overwrite=Parse.parseBoolean(required("ow"));
		String assignmentStatsOutput_=options.get("assignmentstats");
		if("null".equalsIgnoreCase(assignmentStatsOutput_)){assignmentStatsOutput_=null;}
		if(assignmentStatsOutput_!=null){
			if(cascade){throw new IllegalArgumentException("assignmentstats reports original top50 evidence; omit it with familyassigner=cascade");}
			if(countOnly){throw new IllegalArgumentException("assignmentstats is an ordinary batch diagnostic, not census output");}
			if(!expandedConfigured){throw new IllegalArgumentException("assignmentstats requires expanded HBM assignment");}
			if("-".equals(assignmentStatsOutput_) || assignmentStatsOutput_.equals("stdout") || assignmentStatsOutput_.equals("stderr") ||
					assignmentStatsOutput_.startsWith("stdout.") || assignmentStatsOutput_.startsWith("stderr.")){
				throw new IllegalArgumentException("assignmentstats must be a file path or null");
			}
		}
		assignmentStatsOutput=assignmentStatsOutput_;
		String rawTranslationOutput_=options.get("rawtranslations");
		if("null".equalsIgnoreCase(rawTranslationOutput_)){rawTranslationOutput_=null;}
		String rawTranslationSummaryOutput_=options.get("rawtranslationsummary");
		if("null".equalsIgnoreCase(rawTranslationSummaryOutput_)){rawTranslationSummaryOutput_=null;}
		if(rawTranslationOutput_!=null){
			if(countOnly){throw new IllegalArgumentException("rawtranslations is an ordinary batch export, not census output");}
			if(!expandedConfigured){throw new IllegalArgumentException("rawtranslations requires expanded HBM baseline assignment");}
			if("-".equals(rawTranslationOutput_) || rawTranslationOutput_.equals("stdout") || rawTranslationOutput_.equals("stderr") ||
					rawTranslationOutput_.startsWith("stdout.") || rawTranslationOutput_.startsWith("stderr.")){
				throw new IllegalArgumentException("rawtranslations must be a file path or null");
			}
			if(rawTranslationSummaryOutput_==null){
				throw new IllegalArgumentException("rawtranslations requires rawtranslationsummary");
			}
		}else if(rawTranslationSummaryOutput_!=null){
			throw new IllegalArgumentException("rawtranslationsummary requires rawtranslations");
		}
		if(rawTranslationSummaryOutput_!=null){
			if("-".equals(rawTranslationSummaryOutput_) || rawTranslationSummaryOutput_.equals("stdout") || rawTranslationSummaryOutput_.equals("stderr") ||
					rawTranslationSummaryOutput_.startsWith("stdout.") || rawTranslationSummaryOutput_.startsWith("stderr.")){
				throw new IllegalArgumentException("rawtranslationsummary must be a file path or null");
			}
		}
		rawTranslationOutput=rawTranslationOutput_;
		rawTranslationSummaryOutput=rawTranslationSummaryOutput_;
		rawTranslationMetrics=options.containsKey("rawtranslationmetrics") && Parse.parseBoolean(options.get("rawtranslationmetrics"));
		if(rawTranslationMetrics && rawTranslationOutput==null){throw new IllegalArgumentException("rawtranslationmetrics requires rawtranslations");}
		if(countOnly && output!=null){throw new IllegalArgumentException("The census exporter owns publication; do not supply a score output");}
		if(assignmentStatsOutput!=null && Files.exists(Paths.get(assignmentStatsOutput).toAbsolutePath().normalize())){
			throw new IllegalArgumentException("assignmentstats must be a fresh output file: "+assignmentStatsOutput);
		}
		assignmentStatsFormat=assignmentStatsOutput==null ? null :
			FileFormat.testOutput(assignmentStatsOutput, FileFormat.TEXT, "txt", true, false, false, false);
		rawTranslationFormat=rawTranslationOutput==null ? null :
			FileFormat.testOutput(rawTranslationOutput, FileFormat.TEXT, "txt", true, false, false, true);
		rawTranslationSummaryFormat=rawTranslationSummaryOutput==null ? null :
			FileFormat.testOutput(rawTranslationSummaryOutput, FileFormat.TEXT, "txt", true, false, false, false);
		if(assignmentStatsFormat!=null && !assignmentStatsFormat.canWrite()){
			throw new IllegalArgumentException("Cannot write assignmentstats: "+assignmentStatsOutput+" (overwrite="+overwrite+")");
		}
		if(rawTranslationFormat!=null && !rawTranslationFormat.canWrite()){
			throw new IllegalArgumentException("Cannot write rawtranslations: "+rawTranslationOutput+" (overwrite="+overwrite+")");
		}
		if(rawTranslationSummaryFormat!=null && !rawTranslationSummaryFormat.canWrite()){
			throw new IllegalArgumentException("Cannot write rawtranslationsummary: "+rawTranslationSummaryOutput+" (overwrite="+overwrite+")");
		}
		// This publisher already visits jobs in order; ByteStreamWriter.print uses its ordinary buffer.
		ffout=FileFormat.testOutput(output, FileFormat.TEXT, "txt", true, overwrite, false, false);
		if(ffout!=null){
			if(!ffout.canWrite()){throw new IllegalArgumentException("Cannot write output: "+output+" (overwrite="+overwrite+")");}
			if(reportStream()==null && !ffout.devnull()){
				final Path target=Paths.get(ffout.name()).toAbsolutePath().normalize();
				validateCascadeDestination(target);
				final String[] names=new String[jobs.size()+1];
				for(int i=0; i<jobs.size(); i++){
					names[i]=jobs.get(i).path;
					if(Files.exists(target) && Files.isSameFile(target, Paths.get(names[i]))){
						throw new IllegalArgumentException("Output must not overwrite an input assembly: "+output);
					}
				}
				names[jobs.size()]=target.toString();
				Tools.testForDuplicateFiles(true, names);
			}
		}
		validateSummaryOutput();
		validateAssignmentStatsOutput();
		validateRawTranslationOutput();
	}

	/*--------------------------------------------------------------*/
	/*----------------           Execution          ----------------*/
	/*--------------------------------------------------------------*/

	/** Reports the optional model/sidecar assets before loading or service access. */
	public static void requireOptionalAssets(HashMap<String,String> options){
		assert(options!=null) : "Resource preflight requires the parsed release configuration";
		boolean missing=false;
		for(String key:OPTIONAL_ASSETS){
			if(MagQCExpandedAssignment.configured(options) && (key.equals("hbmbundle") || key.equals("sidecar"))){continue;}
			final String path=options.get(key);
			if(path==null || !Files.isRegularFile(Paths.get(path))){missing=true;}
		}
		if(!missing){return;}
		final StringBuilder message=new StringBuilder("Missing ProkCC model assets. Install the files named by your release config:\n");
		for(String key:OPTIONAL_ASSETS){
			final String path=options.get(key);
			message.append("  ").append(key).append(": ").append(path==null ? "not configured" : path).append('\n');
			if(path!=null){
				final String url=shared.Resources.downloadURL(path);
				if(url!=null){message.append("    Download: ").append(url).append('\n');}
			}
		}
		message.append(shared.Resources.prokccDownloadInstructions())
			.append("Use the matching release config and metadata; custom configs retain their explicit paths.");
		throw new IllegalArgumentException(message.toString());
	}

	/** Configures each global-dependent phase before starting its private workers. */
	void process() throws Exception{
		process(null);
	}

	/** Selected-call export must use the same authenticated path as the serving vector capture. */
	void requireCallCapture(){
		if(countOnly || !expandedConfigured || !MagQCCallerProfile.enabled(options)){
			throw new IllegalArgumentException("Selected-call export requires the embedded profile and expanded serving assignment");
		}
	}

	/**
	 * The census can bind measured source geometry and capture sinks between the two native phases.
	 *
	 * The synchronous afterTaxonomy callback runs after input hashes and geometry
	 * have been measured. Calling workers start after the census bindings are validated.
	 */
	void process(final Runnable afterTaxonomy) throws Exception{
		final long processStart=timestamp();
		final long processCpuStart=timingDetail ? processCpuNanos() : -1;
		if(afterTaxonomy!=null){
			if(!countOnly){throw new IllegalStateException("Measured input binding requires the count-only engine");}
			for(final Job job:jobs){
				if(job.expectedInputBases!=0 || job.expectedInputContigs!=0 || job.countSink!=null){
					throw new IllegalArgumentException("Measured input must start without geometry or capture state: "+job.path);
				}
				job.measureInput=true;
			}
		}else if(countOnly){validateCensusInputs();}
		prok.ProkObject.verbose=verbose;
		if(!countOnly){requireOptionalAssets(options);}
		if(Parse.parseBoolean(required("deterministic"))){
			Shared.SIMD_FMA=false; Shared.SIMD_FEED_FORWARD=false;
		}
		try(DetailPhase ignored=startDetailTiming(detailTimings, DETAIL_RESOURCE_PIN_VALIDATION)){
			// Bind operator-supplied resources before any service request or output creation.
			if(!countOnly){for(String name:PINNED_RESOURCES){
				if(name.equals("subnetpopulations") && MagQCNetworkHarness.v19Inputs(options)){continue;}
				MagQCNetworkHarness.pinned(options, name, name+"sha80");
			}}
			if(!countOnly && v14Configured(options)){
				MagQCNetworkHarness.pinned(options, "requiredness", "requirednesssha80");
				MagQCNetworkHarness.pinned(options, "sizemarkers", "sizemarkerssha80");
			}
			//TODO: Performance bug - each batch rehashes an already verified read-only taxsketch before loading it.
			// Panel startup on 2026-10-22 traced this I/O here; allow reuse only with matching accepted file metadata.
			if(taxMode.equals("local")){MagQCNetworkHarness.pinned(options, "taxsketch", "taxsketchsha80");}
		}
		long phaseStart=timestamp();
		if(timingDetail){ACTIVE_DETAIL_TIMINGS.set(detailTimings);}
		try(DetailPhase ignored=startDetailTiming(detailTimings, DETAIL_ASSIGNMENT_BINDING_TOTAL)){
			if(parallelLoad){loadInParallel();}
			else{loadAssignments();}
		}finally{if(timingDetail){ACTIVE_DETAIL_TIMINGS.remove();}}
		final long bindingNanos=elapsed(phaseStart);
		final long taxonomyCallerStart=timestamp();
		final CompletableFuture<Void> taxonomy=overlapTaxonomyCaller ? startSingleServerTaxonomy() : null;
		if(taxonomy==null){prepareTaxonomy();}
		// PGM parsing changes caller geometry: finish all distinct loads before callers start.
		phaseStart=timestamp();
		long callerSetupNanos,networkNanos,taxonomyCallerNanos;
		DetailPhase callerSetupDetail=startDetailTiming(detailTimings, DETAIL_CALLER_RESOURCE_SETUP);
		try(CallGenes.EmbeddedProfile profile=MagQCCallerProfile.open(options)){
			if(profile!=null){loadedRnaFamilies=profile.rnaFamilies();callerResources=new MagQCCallerProfile.ResourceIdentity(profile);}
			if(taxonomy!=null){taxonomy.get();}
			if(afterTaxonomy!=null){afterTaxonomy.run();validateCensusInputs();}
			final ArrayList<GeneModel> models=new ArrayList<GeneModel>();
			if(pgmMode.equals("contigtaxonomy")){models.add(GeneCallAdapter.defaultModel());}
			for(Job job:jobs){
				if(profile!=null){
					job.callerSelection=profile.prepareModel(job.path,job.taxonomy.domain,job.taxonomy.phylum,taxMode);
					callerResources.add(job.callerSelection.modelPaths());
					job.model=job.callerSelection.model;
				}else if(pgmMode.equals("default")){
					job.model=GeneCallAdapter.defaultModel();
					if(!models.contains(job.model)){models.add(job.model);}
				}else if(pgmMode.equals("taxonomy")){
					job.model=modelFor(job.taxonomy.phylum);
					if(!models.contains(job.model)){models.add(job.model);}
				}else{
					if(job.routing==null){throw new IllegalStateException("Missing per-contig PGM assignments: "+job.path);}
					for(GeneModel model:job.routing.models){
						if(!models.contains(model)){models.add(model);}
					}
				}
			}
			try(FastaInCacheRowBuilder.CallerSession session=profile==null
				? FastaInCacheRowBuilder.openSession(models.toArray(new GeneModel[models.size()]))
				: FastaInCacheRowBuilder.openSession(profile, singleContigThreads)){
				callers=session;
				callerSetupDetail.close(); callerSetupDetail=DetailPhase.DISABLED;
				callerSetupNanos=elapsed(phaseStart);
				taxonomyCallerNanos=taxonomy==null ? 0 : elapsed(taxonomyCallerStart);
				phaseStart=timestamp();
				if(!parallelLoad && !countOnly){
					if(timingDetail){ACTIVE_DETAIL_TIMINGS.set(detailTimings);}
					try{
						try(DetailPhase ignored=startDetailTiming(detailTimings, DETAIL_SUBNET_TABLE_SETUP_TOTAL)){
							master=loadSubnets();
						}
						try(DetailPhase ignored=startDetailTiming(detailTimings, DETAIL_COMPOSITE_NETWORK_LOAD)){
							scorer=sharedComposite ? new MagQCNetworkHarness.Scorer(
								new MagQCCompositeInference.Binding(options, master.preparedInputWidth())) :
								new MagQCNetworkHarness.Scorer(options, master.preparedInputWidth());
						}
					}finally{if(timingDetail){ACTIVE_DETAIL_TIMINGS.remove();}}
					validateLoadedNetworks();
				}
				networkNanos=parallelLoad || countOnly ? 0 : elapsed(phaseStart);
				try(MagQCRawTranslationExport rawExport=rawTranslationFormat==null ? null :
						new MagQCRawTranslationExport(rawTranslationFormat, rawTranslationSummaryFormat,
							rawTranslationProvenance(), jobs.size(), rawTranslationMetrics)){
					rawTranslations=rawExport;
					runWorkers(false);
				}finally{rawTranslations=null;}
			}finally{callers=null;}
		}finally{
			callerSetupDetail.close();
			if(taxonomy!=null){taxonomy.handle((ignored, failure)->null).join();}
		}
		// Reused verification must still hold after inference, before either report is published.
		if(countOnly){
			for(final Job job:jobs){if(job.counts==null){throw new IllegalStateException("Missing census result: "+job.path);}}
			if(timings){printTimings(bindingNanos,callerSetupNanos,networkNanos,taxonomyCallerNanos,elapsed(processStart),processCpuStart);}
			countsComplete=true;
			return;
		}
		if(options.containsKey("netmetadata")){MagQCNetworkHarness.pinned(options,"net","netsha80");}
		try(DetailPhase ignored=startDetailTiming(detailTimings, DETAIL_PUBLISH_REPORTS)){
			publishAssignmentStats();
			publish();
			publishSummaries();
		}
		if(timings){printTimings(bindingNanos,callerSetupNanos,networkNanos,taxonomyCallerNanos,elapsed(processStart),processCpuStart);}
		if(verbose){
			// The fit set identifies calibration provenance, not the predicted error values.
			System.err.println("ProkCC completed "+jobs.size()+" bins with "+threads+" workers; error calibration fit set: "+required("errorfitset"));
		}
	}

	/** The standard preparation keeps local and batched taxonomy on their existing path. */
	private void prepareTaxonomy(){
		if(override==null){
			try(MagQCAssemblyInput.SketchSession session=MagQCAssemblyInput.openSketchSession(MagQCAssemblyInput.normalSearch(options))){
				sketches=session;
				runWorkers(true);
			}finally{sketches=null;}
		}else{runWorkers(true);}
	}

	private void validateCensusInputs(){
		final java.util.IdentityHashMap<MagQCExpandedAssignment.CensusSink,Boolean> sinks=
			new java.util.IdentityHashMap<MagQCExpandedAssignment.CensusSink,Boolean>();
		for(final Job job:jobs){
			if(job.expectedInputPin==null || job.expectedInputBases<1 || job.expectedInputContigs<1){
				throw new IllegalArgumentException("Bind every census input to its source hash and geometry before counting: "+job.path);
			}
			DigestSuffix.requireSuffix(job.expectedInputPin,"census input");
			if(job.countSink!=null && sinks.put(job.countSink,Boolean.TRUE)!=null){
				throw new IllegalArgumentException("Each genome requires its own capture state; worker callbacks may overlap");
			}
		}
	}

	/**
	 * Finish FASTA reading and sketch-global use before CallGenes changes reader settings.
	 *
	 * Closes the reserved sketch session before asynchronous server I/O and parsing.
	 * The process waits for taxonomy before PGM selection and joins it during cleanup.
	 */
	private CompletableFuture<Void> startSingleServerTaxonomy(){
		final Job job=jobs.get(0);
		final long binStart=System.nanoTime();
		final ArrayList<Read> contigs=readTaxonomyInput(job);
		final long sketchStart=timestamp();
		final MagQCAssemblyInput.SketchSession session=MagQCAssemblyInput.openSketchSession(MagQCAssemblyInput.normalSearch(options));
		final MagQCAssemblyInput.SketchRequest request;
		try(MagQCAssemblyInput.SketchSession owned=session){request=owned.request(contigs);}
		final long sketchNanos=elapsed(sketchStart);
		return CompletableFuture.runAsync(()->{
			final long requestStart=timestamp();
			job.taxonomy=session.classify(request,options.get("taxaddress"));
			job.taxonomyNanos=sketchNanos+elapsed(requestStart);
			job.workerNanos=System.nanoTime()-binStart;
		}, work->new Thread(work,"prokcc-single-taxonomy").start());
	}

	private static ArrayList<Read> readTaxonomyInput(final Job job){
		job.inputPin=MagQCNetworkHarness.sha80(job.path);
		if(job.expectedInputPin!=null && !job.expectedInputPin.equals(job.inputPin)){
			throw new IllegalArgumentException("Assembly differs from the bound genome manifest: "+job.path);
		}
		final ArrayList<Read> contigs=MagQCAssemblyInput.readContigs(job.path);
		if(job.expectedInputPin!=null || job.measureInput){
			long bases=0;
			for(final Read contig:contigs){bases=Math.addExact(bases,contig.length());}
			if(job.measureInput){
				job.expectedInputPin=job.inputPin;
				job.expectedInputContigs=contigs.size();
				job.expectedInputBases=bases;
			}else if(bases!=job.expectedInputBases || contigs.size()!=job.expectedInputContigs){
				throw new IllegalArgumentException("Assembly geometry differs from its bound genome manifest: "+job.path);
			}
		}
		return contigs;
	}

	/** The default binding is unchanged; expanded experiments load only the alignment library they use. */
	private void loadAssignments() throws IOException{
		if(expandedConfigured){
			expanded=countOnly ? MagQCExpandedAssignment.loadFullReference(options) :
				MagQCNetworkHarness.v19Inputs(options) ? MagQCExpandedAssignment.loadV19(options) : MagQCExpandedAssignment.load(options);
		}
		else{binding=MagQCAssemblyInput.loadBinding(options);}
	}

	/** Three independent resource loads join before taxonomy/calling workers use their state. */
	private void loadInParallel(){
		final ArrayList<ResourceThread> loaders=new ArrayList<ResourceThread>(3);
		for(int part=0; part<3; part++){loaders.add(new ResourceThread(this, part));}
		startAndJoin(loaders);
		for(ResourceThread loader:loaders){
			if(loader.failure!=null){throw new RuntimeException("ProkCC resource load failed: "+loader.getName(), loader.failure);}
			assert(loader.success) : "Joined resource loader must finish or retain its exception";
		}
		validateLoadedNetworks();
	}

	/** The subnet loader owns its formatter construction; no global CellNet mode is changed. */
	private MagQCVectorMaker loadSubnets(){
		if(MagQCNetworkHarness.v193Inputs(options)){
			return MagQCVectorMaker.initializePreparedV193(required("bundle"), required("familylist"), required("subnetmanifest"),
				required("subnetmanifestsha80"), required("expectedcopytable"), required("expectedcopytablesha80"),
				required("requiredness"), required("requirednesssha80"), required("sizemarkers"), required("sizemarkerssha80"), false);
		}
		if(MagQCNetworkHarness.v19Inputs(options)){
			return MagQCVectorMaker.initializePreparedV19(required("bundle"), required("familylist"), required("subnetmanifest"),
				required("subnetmanifestsha80"), required("expectedcopytable"), required("expectedcopytablesha80"),
				required("requiredness"), required("requirednesssha80"), required("sizemarkers"), required("sizemarkerssha80"), false);
		}
		if(MagQCNetworkHarness.v17Inputs(options)){
			return MagQCVectorMaker.initializePreparedV17(required("bundle"), required("familylist"), required("subnetmanifest"),
				required("subnetmanifestsha80"), required("expectedcopytable"), required("expectedcopytablesha80"),
				required("subnetpopulations"), required("subnetpopulationssha80"), required("requiredness"),
				required("requirednesssha80"), required("sizemarkers"), required("sizemarkerssha80"), false);
		}
		if(MagQCNetworkHarness.eightFeatures(options)){
			return MagQCVectorMaker.initializePreparedV16(required("bundle"), required("familylist"), required("subnetmanifest"),
				required("subnetmanifestsha80"), required("expectedcopytable"), required("expectedcopytablesha80"),
				required("subnetpopulations"), required("subnetpopulationssha80"), required("requiredness"),
				required("requirednesssha80"), required("sizemarkers"), required("sizemarkerssha80"), false);
		}
		if(v14Configured(options)){
			return MagQCVectorMaker.initializePreparedV14(required("bundle"), required("familylist"), required("subnetmanifest"),
				required("subnetmanifestsha80"), required("expectedcopytable"), required("expectedcopytablesha80"),
				required("subnetpopulations"), required("subnetpopulationssha80"), required("requiredness"),
				required("requirednesssha80"), required("sizemarkers"), required("sizemarkerssha80"), false);
		}
		return MagQCVectorMaker.initializePrepared(required("bundle"), required("familylist"), required("subnetmanifest"),
			required("subnetmanifestsha80"), required("expectedcopytable"), required("expectedcopytablesha80"),
			required("subnetpopulations"), required("subnetpopulationssha80"), verbose);
	}

	/** Returns the bound master only after the captured batch has completed successfully. */
	MagQCVectorMaker capturedFormatter(){
		if(!retainPrepared || failure!=null || master==null){
			throw new IllegalStateException("Evaluation export requires a completed observation-capture batch");
		}
		for(Job job:jobs){
			if(job.prepared==null || job.result==null){throw new IllegalStateException("Incomplete captured bin: "+job.path);}
		}
		return master;
	}

	/**
	 * Joined complete census state, never a partial worker result.
	 *
	 * The engine lends its own job list and count objects.
	 */
	ArrayList<Job> countedJobs(){
		if(!countOnly || !countsComplete || failure!=null){throw new IllegalStateException("Census results require successful joined calling workers");}
		return jobs;
	}
	ProteinFamilyAssigner countReference(){
		countedJobs();return expanded.reference();
	}

	/** Joins establish publication, then independent model and formatter layouts must agree. */
	private void validateLoadedNetworks(){
		if(scorer.input.length!=master.preparedInputWidth()){
			throw new IllegalArgumentException("Composite input width differs from the loaded subnet layout");
		}
		if(!sharedComposite && (scorer.dummy || scorer.worker.getTag("magqc_fixture")!=null)){
			throw new IllegalArgumentException("The public client requires a real composite model, not fixture weights");
		}
	}

	/** One coarse task per resource kind, with failure retained until every started loader joins. */
	private static final class ResourceThread extends Thread{
		ResourceThread(MagQCAssemblyBatch owner_, int part_){
			super("prokcc-load-"+part_); owner=owner_; part=part_;
			assert(part>=0 && part<3) : "Resource loader index selects HBM, subnets or composite";
		}
		@Override public void run(){
			final long start=owner.timestamp();
			if(owner.timingDetail){ACTIVE_DETAIL_TIMINGS.set(owner.detailTimings);}
			try{
				if(part==0){owner.loadAssignments();}
				else if(part==1){owner.master=owner.loadSubnets();}
				else{
					try(DetailPhase ignored=startDetailTiming(DETAIL_COMPOSITE_NETWORK_LOAD)){
						if(owner.sharedComposite){
							owner.scorer=new MagQCNetworkHarness.Scorer(prok.ProkCC.preloadCCSynced(owner.options));
						}else{owner.scorer=MagQCNetworkHarness.Scorer.loadConfigured(owner.options, true);}
					}
				}
				success=true;
			}catch(Throwable t){failure=t;}
			finally{
				if(owner.timingDetail){ACTIVE_DETAIL_TIMINGS.remove();}
				owner.resourceNanos[part]=owner.elapsed(start);
			}
		}
		private final MagQCAssemblyBatch owner;
		private final int part;
		private Throwable failure;
		private boolean success;
	}

	/** Optional monotonic phase clock; disabled runs do not collect timings. */
	private long timestamp(){return timings ? System.nanoTime() : 0;}
	private long elapsed(long start){return timings ? System.nanoTime()-start : 0;}

	/**
	 * Reports wall time at real pipeline boundaries. Worker phases are summed
	 * across bins. Parallel setup phases can overlap even for one bin.
	 * Binding includes HBM/shortlist validation; inference includes feature building
	 * and lazy worker network copies. Unattributed I/O/setup remains explicit.
	 *
	 * The single-bin residual uses the combined wall-time envelope for overlapping setup.
	 */
	private void printTimings(long bindingNanos,long callerSetupNanos,long networkNanos,
			long taxonomyCallerNanos,long totalNanos,long processCpuStart){
		assert(timings && totalNanos>=0) : "Phase timings require one enabled monotonic process interval";
		long taxonomy=0,calling=callerSetupNanos,inference=0;
		for(Job job:jobs){taxonomy+=job.taxonomyNanos; calling+=job.callingNanos; inference+=job.inferenceNanos;}
		final ByteBuilder out=new ByteBuilder(1024);
		out.append("#prokcc_timings\tphase\tseconds\n");
		if(parallelLoad){
			appendTiming(out,"parallel_resource_load_wall",bindingNanos);
			appendTiming(out,"parallel_hbm_binding_task",resourceNanos[0]);
			appendTiming(out,"parallel_subnet_task",resourceNanos[1]);
			appendTiming(out,"parallel_composite_task",resourceNanos[2]);
		}else{
			appendTiming(out,"hbm_and_assignment_binding",bindingNanos);
			appendTiming(out,"subnet_and_composite_load",networkNanos);
		}
		appendTiming(out,"quickclade_call_worker_sum",taxonomy);
		appendTiming(out,"gene_call_and_assignment_worker_sum",calling);
		appendTiming(out,"features_and_inference_worker_sum",inference);
		if(jobs.size()==1){
			long accounted=taxonomy+calling;
			if(overlapTaxonomyCaller){
				appendTiming(out,"overlapped_taxonomy_and_caller_setup_wall",taxonomyCallerNanos);
				accounted=taxonomyCallerNanos+jobs.get(0).callingNanos;
			}
			appendTiming(out,"other_setup_io_and_report",totalNanos-bindingNanos-networkNanos-accounted-inference);
		}
		appendTiming(out,"java_process",totalNanos);
		if(jobs.size()==1){out.append("prokcc_assignment_threads\t").append(singleAssignmentThreads).nl();}
		if(timingDetail){
			final long processCpuEnd=processCpuNanos();
			detailTimings.add(DETAIL_JAVA_PROCESS_ENVELOPE, totalNanos,
				processCpuStart<0 || processCpuEnd<processCpuStart ? -1 : processCpuEnd-processCpuStart);
			printDetailTimings(out);
		}
		System.err.print(out.toString());
	}

	/** One diagnostic row; no timing result is mixed into biological score output. */
	private static void appendTiming(ByteBuilder out,String phase,long nanos){
		assert(nanos>=0) : "Disjoint single-bin timing intervals must not exceed the enclosing process interval: "+phase;
		out.append("prokcc_timing\t").append(phase).tab().appendSlow(nanos/1e9).nl();
	}

	/**
	 * Reports nested, gated timing rows without changing the legacy coarse schema.
	 *
	 * Reports inclusive intervals in seconds. Nested rows should not be summed as
	 * a disjoint process total. Missing CPU samples are printed as NA.
	 */
	private void printDetailTimings(final ByteBuilder out){
		final PhaseTotals totals=new PhaseTotals();
		totals.add(detailTimings);
		for(Job job:jobs){totals.add(job.detailTimings);}
		out.append("#prokcc_timing_detail\tphase\twall_seconds\tcpu_seconds\n");
		for(int phase=0; phase<DETAIL_PHASES.length; phase++){
			final long wall=totals.wall[phase];
			final long cpu=totals.cpu[phase];
			if(wall==0 && cpu==0){continue;}
			out.append("prokcc_timing_detail\t").append(DETAIL_PHASES[phase]).tab().appendSlow(wall/1e9).tab();
			if(cpu<0){out.append("NA");}
			else{out.appendSlow(cpu/1e9);}
			out.nl();
		}
	}

	static DetailPhase startDetailTiming(final int phase){
		return startDetailTiming(ACTIVE_DETAIL_TIMINGS.get(), phase);
	}

	static DetailPhase startDetailTiming(final PhaseTotals totals, final int phase){
		return totals==null ? DetailPhase.DISABLED : new DetailPhase(totals, phase);
	}

	/** Captures the active totals for RNA callbacks. Parallel mode measures the calling
	 * thread's CPU; serial mode measures process CPU. Worker wall intervals may overlap. */
	static prok.GeneCaller.PhaseTimingSink geneCallerTimingSink(final int phase, final boolean parallel){
		final PhaseTotals totals=ACTIVE_DETAIL_TIMINGS.get();
		if(totals==null){return null;}
		// Parallel RNA intervals overlap. Sum private worker time, not repeated process CPU deltas.
		final ThreadMXBean threadClock=parallel ? ManagementFactory.getThreadMXBean() : null;
		return new prok.GeneCaller.PhaseTimingSink(){
			@Override public long wallNanos(){return System.nanoTime();}
			@Override public long cpuNanos(){return threadClock==null ? processCpuNanos() : threadClock.getCurrentThreadCpuTime();}
			@Override public void record(final long wallNanos, final long cpuNanos){
				totals.add(phase, wallNanos, cpuNanos);
			}
		};
	}

	private static long processCpuNanos(){
		final com.sun.management.OperatingSystemMXBean bean=processCpuBean();
		return bean==null ? -1 : bean.getProcessCpuTime();
	}

	private static synchronized com.sun.management.OperatingSystemMXBean processCpuBean(){
		if(processCpuChecked){return processCpuBean;}
		final java.lang.management.OperatingSystemMXBean bean=ManagementFactory.getOperatingSystemMXBean();
		processCpuBean=bean instanceof com.sun.management.OperatingSystemMXBean ?
			(com.sun.management.OperatingSystemMXBean)bean : null;
		processCpuChecked=true;
		return processCpuBean;
	}

	/** One wall/process-CPU interval, accumulated on close. Callers close it once;
	 * the shared DISABLED instance records nothing. */
	static final class DetailPhase implements AutoCloseable{
		DetailPhase(final PhaseTotals totals_, final int phase_){
			totals=totals_; phase=phase_; wallStart=System.nanoTime(); cpuStart=processCpuNanos();
		}
		@Override public void close(){
			if(totals!=null){
				final long cpuEnd=processCpuNanos();
				totals.add(phase, System.nanoTime()-wallStart,
					cpuStart<0 || cpuEnd<cpuStart ? -1 : cpuEnd-cpuStart);
			}
		}
		private final PhaseTotals totals;
		private final int phase;
		private final long wallStart, cpuStart;
		static final DetailPhase DISABLED=new DetailPhase();
		private DetailPhase(){totals=null; phase=-1; wallStart=cpuStart=0;}
	}

	/** Synchronized interval accumulation in nanoseconds, grouped by phase.
	 * An unavailable CPU sample makes that phase's CPU total unavailable; wall time
	 * still accumulates. Report reduction reads the totals after workers have joined. */
	static final class PhaseTotals{
		synchronized void add(final int phase, final long wallNanos, final long cpuNanos){
			wall[phase]+=wallNanos;
			if(cpuNanos<0 || cpu[phase]<0){cpu[phase]=-1;}
			else{cpu[phase]+=cpuNanos;}
		}
		synchronized void add(final PhaseTotals other){
			synchronized(other){
				for(int i=0; i<wall.length; i++){
					wall[i]+=other.wall[i];
					if(other.cpu[i]<0 || cpu[i]<0){cpu[i]=-1;}
					else{cpu[i]+=other.cpu[i];}
				}
			}
		}
		final long[] wall=new long[DETAIL_PHASES.length], cpu=new long[DETAIL_PHASES.length];
	}

	/** Uses coarse workers; all started workers join before any resource session closes. */
	private void runWorkers(boolean prepare){
		final AtomicInteger next=new AtomicInteger();
		final ArrayList<ProcessThread> workers=new ArrayList<ProcessThread>(threads);
		for(int i=0; i<threads; i++){workers.add(new ProcessThread(this, next, prepare));}
		try{startAndJoin(workers);}
		catch(RuntimeException failure){
			abortRawTranslations();
			throw failure;
		}
		for(ProcessThread worker:workers){
			if(worker.failure!=null){throw new RuntimeException("ProkCC bin processing failed", worker.failure);}
			if(!worker.success){throw new IllegalStateException("ProkCC worker ended without success");}
		}
	}

	/** Joins the successfully started prefix even when native thread creation fails. */
	public void startAndJoin(ArrayList<? extends Thread> workers){
		int started=0;
		boolean interrupted=false;
		try{
			for(Thread worker:workers){worker.start(); started++;}
		}catch(Throwable t){
			failure=t;
			abortRawTranslations();
			throw new RuntimeException("Could not start ProkCC workers", t);
		}finally{
			// ThreadWaiter cannot wait on NEW threads: they never reach TERMINATED.
			// The preallocated list retains the started prefix without allocating at OOM.
			for(int i=0; i<started; i++){
				final Thread worker=workers.get(i);
				while(worker.isAlive()){
					try{worker.join();}catch(InterruptedException e){failure=e; interrupted=true;}
				}
			}
			if(interrupted){Thread.currentThread().interrupt();}
		}
		if(failure!=null){throw new RuntimeException("ProkCC workers failed", failure);}
	}

	/** Worker failure can leave ordered raw-output producers waiting behind a missing bin. */
	private void abortRawTranslations(){
		final MagQCRawTranslationExport raw=rawTranslations;
		if(raw!=null){raw.abort();}
	}

	/** One private formatter, scorer, alignment scratch and one assembly at a time per worker. */
	private static final class ProcessThread extends Thread{
		ProcessThread(MagQCAssemblyBatch owner_, AtomicInteger next_, boolean prepare_){
			owner=owner_; next=next_; prepare=prepare_;
		}
		@Override public void run(){
			try{
				final MagQCVectorMaker formatter=prepare || owner.countOnly ? null : owner.master.newPreparedWorker(owner.sharedSubnets);
				final MagQCNetworkHarness.Scorer scoring=prepare || owner.countOnly ? null : owner.scorer.newWorker();
				final ProteinSearcher searcher=prepare || owner.expandedConfigured ? null : new ProteinSearcher();
				if(searcher!=null){searcher.aligner="d55";}
				final MagQCExpandedAssignment.Worker expanded=prepare || !owner.expandedConfigured ? null : owner.expanded.newWorker(owner.singleAssignmentThreads);
				final MagQCExpandedAssignment.AssignmentStats assignmentStats=
					prepare || owner.assignmentStatsOutput==null ? null : new MagQCExpandedAssignment.AssignmentStats();
				final ByteBuilder vector=new ByteBuilder(131072), output=new ByteBuilder(1024);
				for(int index=next.getAndIncrement(); index<owner.jobs.size() && owner.failure==null; index=next.getAndIncrement()){
					final Job job=owner.jobs.get(index);
					final long binStart=System.nanoTime();
					final PhaseTotals previous=ACTIVE_DETAIL_TIMINGS.get();
					if(owner.timingDetail){ACTIVE_DETAIL_TIMINGS.set(job.detailTimings);}
					try{
						if(prepare){
							final ArrayList<Read> contigs=readTaxonomyInput(job);
							final long taxonomyStart=owner.timestamp();
							try(DetailPhase ignored=startDetailTiming(DETAIL_TAXONOMY_CALL_CLIENT)){
								try{job.taxonomy=owner.override==null ? owner.sketches.classify(contigs, owner.options) : owner.override;}
								catch(IllegalArgumentException failure){
									throw new IllegalArgumentException("Taxonomy failed for bin "+job.path+": "+failure.getMessage(), failure);
								}
								if(owner.pgmMode.equals("contigtaxonomy")){
									job.routing=owner.perContigRouting(contigs);
								}
							}
							job.taxonomyNanos=owner.elapsed(taxonomyStart);
							job.workerNanos=System.nanoTime()-binStart;
						}else{
							final ArrayList<Read> contigs=MagQCAssemblyInput.readContigs(job.path);
							if(!job.inputPin.equals(MagQCNetworkHarness.sha80(job.path))){
								throw new IllegalArgumentException("Assembly changed after taxonomy preparation: "+job.path);
							}
							final MagQCAssemblyInput.Taxonomy tax=job.taxonomy;
							final long callingStart=owner.timestamp();
							final MagQCPreparedBin bin;
							final MagQCRawTranslationExport.Sink rawTranslationSink=owner.rawTranslations==null ? null :
								owner.rawTranslations.sink(job.path, job.index);
							if(expanded!=null){
								if(owner.countOnly){expanded.resetCensus(job.countSink);}
								if(assignmentStats!=null){assignmentStats.clearRows();}
								bin=owner.callers.buildExpanded(contigs,job.path,tax.status,tax.domain,tax.phylum,
									job.routing==null ? job.model : null,job.routing==null ? null : job.routing.models,
									owner.passes,expanded,assignmentStats,rawTranslationSink,job.callObserver);
								if(assignmentStats!=null){job.assignmentRows=assignmentStats.drainRows();}
							}else{
								bin=job.routing==null ?
									owner.callers.build(contigs, job.path, tax.status, tax.domain, tax.phylum,
										job.model, owner.passes, owner.binding, searcher, ProteinSearcher.AssignPolicy.BOUNDED_LOOKAHEAD, 4) :
									owner.callers.build(contigs, job.path, tax.status, tax.domain, tax.phylum,
										job.routing.models, owner.passes, owner.binding, searcher, ProteinSearcher.AssignPolicy.BOUNDED_LOOKAHEAD, 4);
							}
							if(rawTranslationSink!=null){rawTranslationSink.finish();}
							job.callingNanos=owner.elapsed(callingStart);
							if(owner.countOnly){
								if(expanded.queries()!=bin.agg.cds || expanded.assigned()!=bin.agg.mapped){
									throw new IllegalStateException("Every called CDS must yield one valid full-reference query: "+job.path);
								}
								long copies=0;for(final int count:bin.families){copies=Math.addExact(copies,count);}
								if(copies!=bin.agg.mapped){throw new IllegalStateException("Full-reference copies do not conserve assigned CDS: "+job.path);}
								job.counts=bin;job.countContigs=contigs.size();
								// ProteinSequence rejects unsupported raw residues; the query/CDS equality above also catches empty skips.
								job.countOutcomes=new long[]{expanded.assigned(),expanded.queries()-expanded.assigned(),0,0,0};
								if(job.countSink!=null){job.countSink.endGenome();}
								job.workerNanos+=System.nanoTime()-binStart;
								continue;
							}
							captureFragmentation(bin, contigs);
							if(owner.retainPrepared){
								output.clear(); bin.appendTo(output, true, owner.loadedRnaFamilies!=null);
								job.prepared=Arrays.copyOf(output.array, output.length()-1);
							}
							final long inferenceStart=owner.timestamp();
							vector.clear();
							try(DetailPhase ignored=startDetailTiming(DETAIL_VECTOR_BUILDING)){
								formatter.formatPreparedBin(vector, bin);
							}
							if(owner.retainVectors){job.vector=vector.toBytes();}
							try(DetailPhase ignored=startDetailTiming(DETAIL_COMPOSITE_INFERENCE)){
								scoring.evaluate(vector, job.path);
							}
							job.inferenceNanos=owner.elapsed(inferenceStart);
							job.report=new MagQCAssemblyReport(contigs, bin, owner.swapNL);
							job.workerNanos+=System.nanoTime()-binStart;
							output.clear(); owner.appendScore(output, scoring, job, index);
							job.result=output.toBytes();
						}
					}finally{
						if(owner.timingDetail){
							if(previous==null){ACTIVE_DETAIL_TIMINGS.remove();}
							else{ACTIVE_DETAIL_TIMINGS.set(previous);}
						}
					}
				}
				if(assignmentStats!=null){
					synchronized(owner.assignmentStats){owner.assignmentStats.add(assignmentStats);}
				}
				success=true;
			}catch(Throwable t){failure=t; owner.failure=t; owner.abortRawTranslations();}
		}
		private final MagQCAssemblyBatch owner;
		private final AtomicInteger next;
		private final boolean prepare;
		private Throwable failure;
		private boolean success;
	}

	/** Attaches observed FASTA lengths omitted by the legacy whole-bin accumulator. */
	private static void captureFragmentation(final MagQCPreparedBin bin, final ArrayList<Read> contigs){
		assert(bin!=null && contigs!=null) : "Capture uses the same loaded FASTA records that produced this bin";
		if(bin.agg.lens.length<contigs.size()){bin.agg.lens=new int[contigs.size()];}
		bin.agg.contigs=0; bin.agg.nlens=0;
		long total=0;
		for(Read contig:contigs){
			if(contig==null || contig.bases==null || contig.length()<=0){
				throw new IllegalArgumentException("Observed fragmentation requires nonempty FASTA records: "+bin.id);
			}
			bin.agg.lens[bin.agg.nlens++]=contig.length();
			bin.agg.contigs++; total=Math.addExact(total, contig.length());
		}
		if(total!=bin.length){throw new IllegalStateException("Captured FASTA lengths differ from called bin length: "+bin.id);}
	}

	/** Reports interpreted values with raw diagnostics and the original error calibration. */
	private void appendScore(ByteBuilder out, MagQCNetworkHarness.Scorer scoring, Job job, int ordinal){
		out.append(ordinal).tab().append(job.path);
		for(int i=0; i<scoring.names.length; i++){out.tab().appendSlow(scoring.getOutput(i));}
		final float compRaw=scoring.getOutput("gene_completeness");
		final float contamRaw=scoring.getOutput("gene_contamination");
		final float compErrRaw=scoring.getOutput("abs_residual_gene_completeness", "gene_completeness_error");
		final float contamErrRaw=scoring.getOutput("abs_residual_gene_contamination", "gene_contamination_error");
		final float compLinear=scoring.errorReference("gene_completeness");
		final float contamLinear=scoring.errorReference("gene_contamination");
		final double comp=calibration.scaleComp(compLinear, contamLinear, compErrRaw);
		final double contam=calibration.scaleContam(compLinear, contamLinear, contamErrRaw);
		out.tab().appendSlow(comp).tab().appendSlow(contam).tab().append(MagQCAssemblyInput.taxonomySource(options));
		out.tab().append(job.taxonomy.status).tab().append(job.taxonomy.domain).tab().append(job.taxonomy.phylum);
		out.tab().append(job.inputPin);
		job.report.append(out, job.taxonomy, compRaw, contamRaw);
		assert(job.workerNanos>=0) : "Bin worker time sums its two completed monotonic processing intervals";
		out.tab().appendSlow(job.workerNanos/1e9);
		if(job.routing!=null){job.routing.append(out);}
		out.nl();
		if(summaryOutput!=null){
			job.humanReport=job.report.human(job.taxonomy, compRaw, contamRaw, comp, contam)+scoring.predictionNote();
		}
	}

	/** Rejects destructive summary destinations before loading models or publishing TSV data. */
	private void validateSummaryOutput() throws IOException{
		if(summaryOutput==null){return;}
		final boolean stdout=summaryOutput.equals("stdout"), stderr=summaryOutput.equals("stderr");
		if(stdout || stderr){
			// ReadWrite.getRawOutputStream routes stderr even though FileFormat labels it FILE.
			if(summaryOutput.equals(reportStream())){
				throw new IllegalArgumentException("summary and out must use different output streams");
			}
			return;
		}
		final Path target=Paths.get(summaryOutput).toAbsolutePath().normalize();
		validateCascadeDestination(target);
		if(Files.exists(target) && (!Files.isRegularFile(target) || !Files.isWritable(target))){
			throw new IllegalArgumentException("Cannot overwrite summary file: "+summaryOutput);
		}
		for(Job job:jobs){
			if(sameDestination(target, Paths.get(job.path))){
				throw new IllegalArgumentException("Summary must not overwrite an input assembly: "+summaryOutput);
			}
		}
		if(ffout!=null && reportStream()==null && !ffout.devnull() && sameDestination(target, Paths.get(ffout.name()))){
			throw new IllegalArgumentException("summary and out must use different files");
		}
	}

	/** Rejects non-fresh diagnostic destinations and paths that alias primary outputs or input assemblies. */
	private void validateAssignmentStatsOutput() throws IOException{
		if(assignmentStatsFormat==null){return;}
		validateFreshDiagnostic(assignmentStatsOutput, "assignmentstats");
	}

	/** Rejects non-fresh raw-translation destinations and paths that alias primary outputs or inputs. */
	private void validateRawTranslationOutput() throws IOException{
		if(rawTranslationFormat==null){return;}
		validateFreshDiagnostic(rawTranslationOutput, "rawtranslations");
		validateFreshDiagnostic(rawTranslationSummaryOutput, "rawtranslationsummary");
	}

	/** Rejects non-fresh diagnostic destinations and paths that alias primary outputs or inputs. */
	private void validateFreshDiagnostic(final String output, final String label) throws IOException{
		final Path target=Paths.get(output).toAbsolutePath().normalize();
		if(Files.exists(target)){throw new IllegalArgumentException(label+" must be a fresh output file: "+output);}
		for(Job job:jobs){
			if(sameDestination(target, Paths.get(job.path))){
				throw new IllegalArgumentException(label+" must not overwrite an input assembly: "+output);
			}
		}
		if(configInput!=null && sameDestination(target, configInput)){
			throw new IllegalArgumentException(label+" must not overwrite the release config");
		}
		for(final String key:RESOURCE_PATHS){rejectOptionAlias(target,key,label);}
		if(ffout!=null && reportStream()==null && !ffout.devnull() && sameDestination(target, Paths.get(ffout.name()))){
			throw new IllegalArgumentException(label+" and out must use different files");
		}
		if(summaryOutput!=null && !summaryOutput.equals("stdout") && !summaryOutput.equals("stderr")
				&& sameDestination(target, Paths.get(summaryOutput))){
			throw new IllegalArgumentException(label+" and summary must use different files");
		}
		if(!label.equals("assignmentstats") && assignmentStatsOutput!=null && sameDestination(target, Paths.get(assignmentStatsOutput))){
			throw new IllegalArgumentException(label+" and assignmentstats must use different files");
		}
		if(!label.equals("rawtranslations") && rawTranslationOutput!=null && sameDestination(target, Paths.get(rawTranslationOutput))){
			throw new IllegalArgumentException(label+" and rawtranslations must use different files");
		}
		if(!label.equals("rawtranslationsummary") && rawTranslationSummaryOutput!=null && sameDestination(target, Paths.get(rawTranslationSummaryOutput))){
			throw new IllegalArgumentException(label+" and rawtranslationsummary must use different files");
		}
	}

	/** Optional resource aliases are validated only when present in the chosen release configuration. */
	private void rejectOptionAlias(final Path target, final String key, final String label) throws IOException{
		if(options.containsKey(key) && sameDestination(target, Paths.get(options.get(key)))){
			throw new IllegalArgumentException(label+" must not overwrite configured input: "+key);
		}
	}

	/** Protect supplied saved inputs even when an explicit exhaustive override leaves them unused. */
	private void validateCascadeDestination(final Path target)throws IOException{
		if(!options.containsKey(MagQCWholeGeneAssigner.RESOURCE_KEY)){return;}
		final Path root=Paths.get(required(MagQCWholeGeneAssigner.RESOURCE_KEY));
		if(sameDestination(target,Paths.get(required(MagQCWholeGeneAssigner.CONFIG_KEY)))){
			throw new IllegalArgumentException("Output must not overwrite saved family input settings");
		}
		for(String name:MagQCWholeGeneAssigner.resourceNames()){
			if(sameDestination(target,root.resolve(name))){
				throw new IllegalArgumentException("Output must not overwrite saved family input: "+name);
			}
		}
		for(Path input:MagQCWholeGeneAssigner.auxiliaryInputs(options)){
			if(sameDestination(target,input)){
				throw new IllegalArgumentException("Output must not overwrite saved family input: "+input);
			}
		}
	}

	/** Matches ReadWrite's actual special output names, rather than FileFormat's basename classification. */
	private String reportStream(){
		if(ffout==null){return null;}
		final String name=ffout.name();
		if(name.equals("stdout") || name.startsWith("stdout.")){return "stdout";}
		if(name.equals("stderr") || name.startsWith("stderr.")){return "stderr";}
		return null;
	}

	/** Canonical paths catch aliases through parent symlinks; isSameFile also catches hard links. */
	private static boolean sameDestination(Path a, Path b) throws IOException{
		assert(a!=null && b!=null) : "Output collision checks require both resolved paths";
		return a.toFile().getCanonicalFile().equals(b.toFile().getCanonicalFile()) ||
			(Files.exists(a) && Files.exists(b) && Files.isSameFile(a, b));
	}

	/** Emits unchanged human text in input order, without closing the caller's standard streams. */
	void publishSummaries() throws IOException{
		if(summaryOutput==null){return;}
		for(Job job:jobs){
			if(job.humanReport==null){throw new IllegalStateException("Missing completed summary: "+job.path);}
		}
		final PrintStream stream=summaryOutput.equals("stderr") ? System.err :
			(summaryOutput.equals("stdout") ? System.out : null);
		if(stream!=null){
			for(int i=0; i<jobs.size(); i++){
				if(i>0){stream.println();}
				stream.print(jobs.get(i).humanReport);
			}
			stream.flush();
			if(stream.checkError()){throw new IOException("ProkCC summary publication failed: "+summaryOutput);}
		}else{
			final Path target=Paths.get(summaryOutput).toAbsolutePath();
			Files.createDirectories(target.getParent());
			// A summary path is literal plain text, overwritten independently of TSV's ow= setting.
			try(BufferedWriter writer=Files.newBufferedWriter(target, StandardCharsets.UTF_8)){
				for(int i=0; i<jobs.size(); i++){
					if(i>0){writer.newLine();}
					writer.write(jobs.get(i).humanReport);
				}
			}
		}
	}

	/** Publishes optional TSV data only after all bins succeed; human summaries are routed separately. */
	private void publish() throws IOException{
		if(ffout==null){return;}// Omitted out or explicit out=null disables data output.
		if(reportStream()==null && !ffout.devnull()){
			Files.createDirectories(Paths.get(ffout.name()).toAbsolutePath().getParent());
		}
		final ByteStreamWriter writer=new ByteStreamWriter(ffout);
		writer.start();
		try{
			final ByteBuilder header=new ByteBuilder(2048);
			header.append("#schema_version\tprokcc_assembly_scores_v5\n");
			MagQCNetworkHarness.appendBindings(header, options);
			header.append("#netsha80\t").append(required("netsha80")).nl();
			appendReportOptions(header);
			calibration.appendProvenance(header);
			scorer.appendPredictionProvenance(header);
			header.append("#error_estimates\tpredicted absolute errors in fraction units; not confidence intervals\n");
			header.append("#assembly_statistics\twhole FASTA records; GC=GC/ACGT; coding density=summed CDS bp/assembly bp; quality=RNA-aware BinStats.type\n");
			header.append("#quickclade_confidence\tclassifier rank:percent fields, preserved without recalibration; report-only, not taxonomy filters or MAG-QC error estimates; NA when unavailable\n");
			header.append("#bin_worker_wall_seconds\tsum of per-bin taxonomy and calling/inference worker intervals, including input I/O; excludes shared setup, dispatch queues, phase barriers and report publication\n");
			header.append("#columns\trow_index\tbin_id");
			for(String name:scorer.names){header.tab().append(name);}
			header.append("\tscaled_error_gene_completeness\tscaled_error_gene_contamination\ttaxonomy_source\tqc_status\tqc_domain\tqc_phylum\tinput_sha80");
			header.append(MagQCAssemblyReport.columns(swapNL)).append("\tbin_worker_wall_seconds");
			if(pgmMode.equals("contigtaxonomy")){PgmRouting.appendColumns(header);}
			header.nl();
			writer.print(header);
			for(Job job:jobs){
				if(job.result==null){throw new IllegalStateException("Missing completed bin: "+job.path);}
				writer.print(job.result);
			}
		}finally{
			if(writer.poisonAndWait()){throw new IOException("ProkCC report writer failed");}
		}
		final String stream=reportStream();
		if(stream!=null && (stream.equals("stdout") ? System.out : System.err).checkError()){
			throw new IOException("ProkCC TSV publication failed: "+stream);
		}
	}

	/** Publishes optional per-gene HBM baseline counters and joined histograms after all bins succeed. */
	private void publishAssignmentStats() throws IOException{
		if(assignmentStatsFormat==null){return;}
		if(!assignmentStatsFormat.devnull()){Files.createDirectories(Paths.get(assignmentStatsFormat.name()).toAbsolutePath().getParent());}
		final ByteBuilder summary=new ByteBuilder(4096);
		final MagQCExpandedAssignment.AssignmentStats merged=new MagQCExpandedAssignment.AssignmentStats();
		synchronized(assignmentStats){
			for(MagQCExpandedAssignment.AssignmentStats stats:assignmentStats){merged.add(stats);}
		}
		merged.appendSummary(summary);
		final ByteStreamWriter writer=new ByteStreamWriter(assignmentStatsFormat);
		writer.start();
		try{
			writer.print(new ByteBuilder().append("#schema_version\tmagqc_assignment_baseline_v1\n")
				.append("#query_columns\trow_type\tbin_id\tquery_id\tscored\tlength_rejected\twinner_f4_position\twinner_rank\twinner_family_id\tprojected_rank\n"));
			for(Job job:jobs){
				if(job.assignmentRows==null){throw new IllegalStateException("Missing assignment audit rows: "+job.path);}
				writer.print(job.assignmentRows);
			}
			writer.print(summary);
		}finally{
			if(writer.poisonAndWait()){throw new IOException("Assignment-stat writer failed");}
		}
	}

	/** Raw translation exports carry the same caller identity as the baseline rows they join. */
	private ByteBuilder rawTranslationProvenance(){
		final ByteBuilder out=new ByteBuilder(4096);
		appendCallerOptions(out);
		out.append("#raw_translation_inputs\tjob_index\tinput_sha80\tbin_id\n");
		for(final Job job:jobs){
			out.append("#raw_translation_input\t").append(job.index).tab()
				.append(DigestSuffix.requireSuffix(job.inputPin, "raw translation input")).tab();
			MagQCReplayText.appendCapture(out, job.path).nl();
		}
		out.append("#raw_translation_export\tdefault_off_shared_translation_seam\n");
		return out;
	}

	/*--------------------------------------------------------------*/
	/*----------------         Input Parsing        ----------------*/
	/*--------------------------------------------------------------*/

	/** Resource paths use the config directory; user paths use the working directory. A bare input file is accepted. */
	public static HashMap<String,String> parseOptions(String[] args){
		Path base=Paths.get("").toAbsolutePath();
		String config=null;
		final ArrayList<String> explicit=new ArrayList<String>();
		for(String arg:args){
			if(arg.toLowerCase(Locale.ROOT).startsWith("config=")){
				final String value=arg.substring(7);
				if(config!=null || value.isEmpty() || value.indexOf(',')>=0){throw new IllegalArgumentException("Use one release config file");}
				if(value.startsWith("jar:")){
					throw new IllegalArgumentException("ProkCC release configs require a filesystem directory for their relative resources.\n"+
						shared.Resources.prokccDownloadInstructions());
				}
				config=arg; base=Paths.get(value).toAbsolutePath().getParent();
			}else{explicit.add(arg);}
		}
		final HashMap<String,String> values=new HashMap<String,String>();
		// Expand config with the native reader, but do not run PreParser's output
		// redirection or global setters before this public allowlist is validated.
		if(config!=null){parseOptions(Parser.parseConfig(new String[]{config}), values);}
		parseOptions(explicit.toArray(new String[explicit.size()]), values);
		for(String key:RESOURCE_PATHS){
			if(values.containsKey(key)){
				final Path path=Paths.get(values.get(key));
				values.put(key, (path.isAbsolute() ? path : base.resolve(path)).normalize().toString());
			}
		}
		defaults(values, "policy", "BOUNDED_LOOKAHEAD", "lookahead", "4", "passes", "1", "pgmmode", "taxonomy",
			MagQCWholeGeneAssigner.MODE_KEY, MagQCWholeGeneAssigner.DEFAULT_MODE,
			"pgmcontigmin", "10000", "pgmcontigbatchbp", "5000000",
			"taxaddress", "refseq", "taxmode", "server", "normalsearch", "t", "deterministic", "t", "comperrormultiplier", "1.0", "contamerrormultiplier", "1.0",
			"errorfitset", "UNCALIBRATED", "errorfitdate", "NA", "errorcoverage", "NA",
			"compositemode", "locked", "subnetmode", "locked", "loadmode", LOAD_OVERLAP, "swapnl", "f", "verbose", "f", "ow", "t", "summary", "auto");
		lockedMode(values.get("compositemode")); lockedMode(values.get("subnetmode"));
		parallelMode(values.get("loadmode"));
		MagQCAssemblyInput.normalSearch(values);
		MagQCExpandedAssignment.configured(values);
		MagQCWholeGeneAssigner.validateOptions(values);
		MagQCCallerProfile.enabled(values);
		final boolean extended=v14Configured(values);
		MagQCNetworkHarness.v19Inputs(values);
		if(MagQCNetworkHarness.v193Inputs(values) && !MagQCCallerProfile.enabled(values)){
			throw new IllegalArgumentException("v193inputs requires the complete two-pass prokaryotic RNA caller profile");
		}
		if(MagQCNetworkHarness.v17Inputs(values) && !MagQCNetworkHarness.eightFeatures(values)){
			throw new IllegalArgumentException("v17inputs requires subnetfeatures=eight");
		}
		if(MagQCNetworkHarness.eightFeatures(values) && !extended){
			throw new IllegalArgumentException("subnetfeatures=eight requires requiredness and size-marker resources");
		}
		return values;
	}

	/** Parses one option source, rejecting duplicates inside that source while allowing explicit options to replace config defaults. */
	private static void parseOptions(String[] args, HashMap<String,String> values){
		final HashSet<String> seen=new HashSet<String>();
		for(String arg:args){
			// The wrapper prepends config=, so recognize the first bare input even
			// after config expansion. Explicit or repeated inputs still fail below.
			if(arg.indexOf('=')<0 && !seen.contains("in") && Files.isRegularFile(Paths.get(arg))){arg="in="+arg;}
			final int equals=arg.indexOf('=');
			if(equals<1){throw new IllegalArgumentException("Expected key=value: "+arg);}
			String key=arg.substring(0, equals).toLowerCase(Locale.ROOT);
			if(key.equals("threads")){key="t";}
			if(key.equals("swapln")){key="swapnl";}
			if(key.equals("overwrite")){key="ow";}
			final String value=arg.substring(equals+1);
			if(!ALLOWED.contains(key) || !seen.add(key) || value.isEmpty()){
				throw new IllegalArgumentException("Unknown, duplicate or empty public option: "+key);
			}
			for(int i=0; i<value.length(); i++){
				if(Character.isISOControl(value.charAt(i))){throw new IllegalArgumentException("Option must fit one report field: "+key);}
			}
			values.put(key, value);
		}
	}


	/** V1.4 releases require both feature resources and their pins, or no schema extension at all. */
	static boolean v14Configured(HashMap<String,String> options){
		int found=0;
		for(String key:V14_KEYS){if(options.containsKey(key)){found++;}}
		if(found!=0 && found!=V14_KEYS.length){
			throw new IllegalArgumentException("V1.4 releases require requiredness, requirednesssha80, sizemarkers, and sizemarkerssha80");
		}
		return found==V14_KEYS.length;
	}

	/** Selects shared locked inference or explicit private workers for comparison. */
	public static boolean lockedMode(String value){
		if("locked".equals(value)){return true;}
		if("worker".equals(value)){return false;}
		throw new IllegalArgumentException("Inference mode must be worker or locked: "+value);
	}

	/** Resource-loading concurrency is independent of the number of bin-processing workers. */
	public static boolean parallelMode(String value){
		if(LOAD_PARALLEL.equals(value) || LOAD_OVERLAP.equals(value)){return true;}
		if(LOAD_SERIAL.equals(value)){return false;}
		throw new IllegalArgumentException("loadmode must be serial, parallel or overlap: "+value);
	}

	/** A single-genome override cannot create an empty worker set or exceed its tested ceiling. */
	private static int singleWorkers(final HashMap<String,String> options,final String key,
			final int automatic,final int maximum){
		assert(options!=null && automatic>=1 && automatic<=maximum) :
			"Assembly worker defaults must remain positive and within the caller's supported ceiling";
		final String value=options.get(key);
		if(value==null || value.equals("auto")){return automatic;}
		final int workers;
		try{workers=Integer.parseInt(value);}
		catch(NumberFormatException failure){throw new IllegalArgumentException("Invalid "+key+": "+value,failure);}
		if(workers<1 || workers>maximum){
			throw new IllegalArgumentException(key+" must be auto or between 1 and "+maximum);
		}
		return workers;
	}

	/** Number of validated inputs; exposes no mutable job state to callers or tests. */
	public int inputCount(){return jobs.size();}

	/** Enumerates a requested directory once, never recursively; an explicit list retains its order. */
	public static ArrayList<Job> inputs(String input) throws IOException{
		final ArrayList<Path> paths=new ArrayList<Path>();
		final Path single=Paths.get(input);
		if(Files.isDirectory(single)){
			try(DirectoryStream<Path> entries=Files.newDirectoryStream(single)){
				for(Path path:entries){if(Files.isRegularFile(path) && fastaName(path)){paths.add(path);}}
			}
			Collections.sort(paths);
		}else{for(String path:input.split(",", -1)){paths.add(Paths.get(path));}}
		if(paths.isEmpty()){throw new IllegalArgumentException("No assembly FASTAs supplied");}
		final HashSet<Path> unique=new HashSet<Path>();
		final ArrayList<Job> jobs=new ArrayList<Job>(paths.size());
		for(Path path:paths){
			if(!Files.isRegularFile(path) || !Files.isReadable(path) || !fastaName(path)){
				throw new IllegalArgumentException("Input must be a readable assembly FASTA file: "+path);
			}
			final Path canonical=path.toRealPath();
			if(!unique.add(canonical)){throw new IllegalArgumentException("Duplicate assembly: "+path);}
			final String name=path.toAbsolutePath().normalize().toString();
			for(int i=0; i<name.length(); i++){
				if(Character.isISOControl(name.charAt(i))){throw new IllegalArgumentException("Assembly path must fit one report field");}
			}
			jobs.add(new Job(name, jobs.size()));
		}
		return jobs;
	}

	/** Preserve assembly extensions while sharing the reader's gzip/BGZF aliases. */
	private static boolean fastaName(Path path){
		String name=path.getFileName().toString().toLowerCase(Locale.ROOT);
		final String compression=ReadWrite.compressionType(name);
		if("gz".equals(compression) || "bz2".equals(compression) || "xz".equals(compression)){
			name=name.substring(0, name.lastIndexOf('.'));
		}
		return name.endsWith(".fa") || name.endsWith(".fna") || name.endsWith(".fasta") || name.endsWith(".fas");
	}

	/** Defaults are explicit reportable release behavior, not hidden data-dependent values. */
	private static void defaults(HashMap<String,String> values, String... pairs){
		assert((pairs.length&1)==0) : "Option defaults are alternating key/value pairs";
		for(int i=0; i<pairs.length; i+=2){if(!values.containsKey(pairs[i])){values.put(pairs[i], pairs[i+1]);}}
	}
	private String required(String key){return MagQCNetworkHarness.required(options, key);}

	/** The optional release config itself is also a protected input artifact. */
	private static Path configInput(final String[] args){
		Path path=null;
		for(final String arg:args){
			if(arg.toLowerCase(Locale.ROOT).startsWith("config=")){
				if(path!=null){throw new IllegalArgumentException("Use one release config file");}
				path=Paths.get(arg.substring(7)).toAbsolutePath().normalize();
			}
		}
		return path;
	}

	/** Emits stable public options, plus experimental routing knobs only when they affect output. */
	public void appendReportOptions(ByteBuilder header){
		appendCallerOptions(header);
		if(options.containsKey("netmetadata")){
			header.append("#net_verification\taccepted_readonly_metadata\n#netmetadata\t").append(required("netmetadata"))
				.nl().append("#netmetadatasha80\t").append(required("netmetadatasha80")).nl();
		}
		for(String key:REPORT_OPTIONS){header.append('#').append(key).tab().append(required(key)).nl();}
		if(expanded!=null){
			expanded.appendBindings(header);
			header.append("#expandedmodels\t").append(required("expandedmodels")).nl();
			header.append("#legacy_assignment_options\tprofile/policy/lookahead describe the retained reference configuration, not the expanded scoring rule\n");
		}
		if(pgmMode.equals("contigtaxonomy")){
			header.append("#pgmcontigmin\t").append(required("pgmcontigmin")).nl();
			header.append("#pgmcontigbatchbp\t").append(required("pgmcontigbatchbp")).nl();
		}
		if(taxMode.equals("local")){
			header.append("#taxmode\tlocal\n#taxsketch\t").append(required("taxsketch"))
				.nl().append("#taxsketchsha80\t").append(required("taxsketchsha80")).nl();
		}
	}

	/** Captured observations/vectors retain the same caller identity as the public report. */
	void appendCallerOptions(final ByteBuilder header){
		MagQCCallerProfile.append(header,options,loadedRnaFamilies,callerResources);
		if(countOnly){countedJobs();expanded.appendBindings(header);}
	}

	/** Prepared observation replay binds the same family roster already pinned in the capture config. */
	String capturedFamilyListSha80(){return required("familylistsha80");}

	/** Resolves a reported QuickClade phylum to a supported PGM or the generic fallback. */
	private static GeneModel modelFor(String phylum){
		return CallGenes.getPhylumPGM("unknown".equals(phylum) ? null : phylum);
	}

	/** Resolves a contig phylum, mapping unsupported calls to the canonical generic model. */
	private static GeneModel modelFor(String phylum, GeneModel generic, GeneModel fallback){
		final GeneModel selected=modelFor(phylum);
		return selected==fallback ? generic : selected;
	}

	/** Classifies only long contigs; short, unknown and unsupported contigs use the generic model intentionally. */
	private PgmRouting perContigRouting(ArrayList<Read> contigs){
		final GeneModel generic=GeneCallAdapter.defaultModel();
		final GeneModel fallback=CallGenes.getPhylumPGM(null);
		final GeneModel[] models=new GeneModel[contigs.size()];
		final MagQCAssemblyInput.Taxonomy[] taxonomy=
			sketches.classifyContigs(contigs, pgmContigMin, pgmContigBatchBp, options);
		final PgmRouting routing=new PgmRouting(models);
		for(int i=0; i<contigs.size(); i++){
			final int bases=contigs.get(i).length();
			final MagQCAssemblyInput.Taxonomy tax=taxonomy[i];
			if(tax==null){
				models[i]=generic; routing.shortContigs++; routing.shortBases+=bases;
			}else{
				models[i]=modelFor(tax.phylum, generic, fallback);
				if(models[i]!=generic){
					routing.ownContigs++; routing.ownBases+=bases;
				}else if(tax.phylum.equals("unknown")){
					routing.unknownContigs++; routing.unknownBases+=bases;
				}else{
					routing.unsupportedContigs++; routing.unsupportedBases+=bases;
				}
			}
		}
		return routing;
	}

	/** D231 requires positive finite constants and no silent clipping. */
	public static double multiplier(String value){
		final double number=Double.parseDouble(value);
		if(!Double.isFinite(number) || number<=0){throw new IllegalArgumentException("Error multipliers must be positive and finite");}
		return number;
	}

	/**
	 * Durable metadata and final report bytes are retained between phases.
	 *
	 * Optional capture and census modes also retain vectors, prepared observations
	 * or full count objects. Later stages read worker-written fields after completion.
	 */
	public static final class Job{
		Job(String path_){this(path_, -1);}
		Job(String path_, int index_){path=path_; index=index_;}
		public final String path;
		final int index;
		String expectedInputPin;
		long expectedInputBases;
		int expectedInputContigs;
		boolean measureInput;
		MagQCPreparedBin counts;
		int countContigs;
		long[] countOutcomes;
		MagQCExpandedAssignment.CensusSink countSink;
		FastaInCacheRowBuilder.CallObserver callObserver;
		CallGenes.FileModelSelection callerSelection;
		String inputPin;
		MagQCAssemblyInput.Taxonomy taxonomy;
		GeneModel model;
		PgmRouting routing;
		byte[] result;
		byte[] vector;
		byte[] prepared;
		MagQCAssemblyReport report;
		String humanReport;
		byte[] assignmentRows;
		long taxonomyNanos,callingNanos,inferenceNanos;
		long workerNanos;
		PhaseTotals detailTimings;
	}

	/** Per-bin accounting for the experimental contig-level taxonomy PGM route. */
	static final class PgmRouting{
		PgmRouting(GeneModel[] models_){models=models_;}
		static void appendColumns(ByteBuilder out){
			out.append("\tpgm_own_contigs\tpgm_own_bases\tpgm_generic_short_contigs\tpgm_generic_short_bases")
				.append("\tpgm_generic_unknown_contigs\tpgm_generic_unknown_bases")
				.append("\tpgm_generic_unsupported_contigs\tpgm_generic_unsupported_bases");
		}
		void append(ByteBuilder out){
			out.tab().append(ownContigs).tab().append(ownBases)
				.tab().append(shortContigs).tab().append(shortBases)
				.tab().append(unknownContigs).tab().append(unknownBases)
				.tab().append(unsupportedContigs).tab().append(unsupportedBases);
		}
		final GeneModel[] models;
		int ownContigs, shortContigs, unknownContigs, unsupportedContigs;
		long ownBases, shortBases, unknownBases, unsupportedBases;
	}

	private final HashMap<String,String> options;
	final ArrayList<Job> jobs;
	private final boolean retainVectors;
	private final boolean retainPrepared;
	private final boolean countOnly;
	private boolean countsComplete;
	private final boolean expandedConfigured;
	private static final String LOAD_PARALLEL="parallel", LOAD_SERIAL="serial", LOAD_OVERLAP="overlap";
	private final boolean timings, timingDetail, sharedComposite, sharedSubnets, parallelLoad, overlapTaxonomyCaller, swapNL, verbose;
	private final long[] resourceNanos=new long[3];
	private static final String SINGLE_ASSIGN_THREADS="singleassignthreads";
	private static final String SINGLE_CONTIG_THREADS="singlecontigthreads";
	private static final int DEFAULT_SINGLE_ASSIGN_THREADS=8, MAX_SINGLE_ASSIGN_THREADS=64;
	private static final int DEFAULT_SINGLE_CONTIG_THREADS=8, MAX_SINGLE_CONTIG_THREADS=32;
	private final int threads, singleAssignmentThreads, singleContigThreads, passes, pgmContigMin, pgmContigBatchBp;
	private final String pgmMode, taxMode, summaryOutput;
	private final String assignmentStatsOutput;
	private final String rawTranslationOutput;
	private final String rawTranslationSummaryOutput;
	private final boolean rawTranslationMetrics;
	private final MagQCErrorCalibration calibration;
	private final FileFormat ffout;
	private final FileFormat assignmentStatsFormat;
	private final FileFormat rawTranslationFormat;
	private final FileFormat rawTranslationSummaryFormat;
	private final Path configInput;
	private final MagQCAssemblyInput.Taxonomy override;
	private volatile Throwable failure;
	private MagQCAssemblyInput.SketchSession sketches;
	private FastaInCacheRowBuilder.CallerSession callers;
	private String[] loadedRnaFamilies;
	private MagQCCallerProfile.ResourceIdentity callerResources;
	private ProteinSearcher.AssignmentBinding binding;
	private MagQCExpandedAssignment expanded;
	private MagQCRawTranslationExport rawTranslations;
	private MagQCVectorMaker master;
	private MagQCNetworkHarness.Scorer scorer;
	private final PhaseTotals detailTimings;
	private final ArrayList<MagQCExpandedAssignment.AssignmentStats> assignmentStats=
		new ArrayList<MagQCExpandedAssignment.AssignmentStats>();
	private static final String[] PINNED_RESOURCES={"bundle", "familylist", "subnetmanifest", "expectedcopytable", "subnetpopulations", "net"};
	private static final String[] OPTIONAL_ASSETS={"net", "bundle", "hbmbundle", "sidecar"};
	private static final String[] RESOURCE_PATHS={"bundle", "familylist", "subnetmanifest", "expectedcopytable", "subnetpopulations", "net",
		"profile", "roster", "ref", "rolemanifest", "core", "coveringsets", "sidecar", "hbmbundle", "hbmprovenance", "errorcalibration", "taxsketch",
		"requiredness", "sizemarkers", "netmetadata", "expandedmodels",
		MagQCWholeGeneAssigner.RESOURCE_KEY,MagQCWholeGeneAssigner.CONFIG_KEY};
	private static final String[] REPORT_OPTIONS={"profilesha80", "policy", "lookahead", "passes", "pgmmode", "normalsearch", "deterministic",
		"comperrormultiplier", "contamerrormultiplier", "errorfitset", "errorfitdate", "errorcoverage", "compositemode", "subnetmode", "loadmode", "swapnl"};
	private static final ThreadLocal<PhaseTotals> ACTIVE_DETAIL_TIMINGS=new ThreadLocal<PhaseTotals>();
	private static com.sun.management.OperatingSystemMXBean processCpuBean;
	private static boolean processCpuChecked;
	static final int DETAIL_RESOURCE_PIN_VALIDATION=0;
	static final int DETAIL_ASSIGNMENT_BINDING_TOTAL=1;
	static final int DETAIL_EXPANDED_PACKAGE_PIN_VALIDATION=2;
	static final int DETAIL_FAMILY_KMER_INDEX_LOAD=3;
	static final int DETAIL_FAMILY_METADATA_TABLES_LOAD=4;
	static final int DETAIL_HBM_MODELS_LOAD=5;
	static final int DETAIL_TAXONOMY_CALL_CLIENT=6;
	static final int DETAIL_CALLER_RESOURCE_SETUP=7;
	static final int DETAIL_SUBNET_TABLE_SETUP_TOTAL=8;
	static final int DETAIL_SUBNET_BUNDLE_LOAD=9;
	static final int DETAIL_EXPECTED_COPY_TABLE_LOAD=10;
	static final int DETAIL_COMPOSITE_NETWORK_LOAD=11;
	static final int DETAIL_GENE_CALL_REFINEMENT=12;
	static final int DETAIL_GENE_CALL_REFINEMENT_RNA=13;
	static final int DETAIL_GENE_CALL_FINAL=14;
	static final int DETAIL_GENE_CALL_FINAL_RNA=15;
	static final int DETAIL_FAMILY_ASSIGNMENT=16;
	static final int DETAIL_VECTOR_BUILDING=17;
	static final int DETAIL_SUBNET_INFERENCE=18;
	static final int DETAIL_COMPOSITE_INFERENCE=19;
	static final int DETAIL_PUBLISH_REPORTS=20;
	static final int DETAIL_JAVA_PROCESS_ENVELOPE=21;
	private static final String[] DETAIL_PHASES={
		"resource_pin_validation",
		"assignment_binding_total",
		"expanded_package_pin_validation",
		"family_kmer_index_load",
		"family_metadata_tables_load",
		"hbm_models_load",
		"quickclade_call_client",
		"caller_pgm_rna_resource_setup",
		"subnet_table_setup_total",
		"subnet_bundle_load",
		"expected_copy_table_load",
		"composite_network_load",
		"gene_refinement_pass1_make_model",
		"gene_refinement_pass1_rna_nested",
		"gene_final_pass2",
		"gene_final_pass2_rna_nested",
		"family_assignment",
		"vector_building_with_nested_subnets",
		"subnet_inference_nested",
		"composite_inference",
		"publish_reports",
		"java_process_envelope"
	};
	private static final HashSet<String> ALLOWED=new HashSet<String>();
	private static final String[] V14_KEYS={"requiredness", "requirednesssha80", "sizemarkers", "sizemarkerssha80"};
	static{
		ALLOWED.addAll(Arrays.asList(RESOURCE_PATHS)); ALLOWED.addAll(Arrays.asList(REPORT_OPTIONS));
		ALLOWED.addAll(Arrays.asList("pgmcontigmin", "pgmcontigbatchbp", "subnetfeatures", "v17inputs", "v19inputs", "v193inputs"));
		ALLOWED.addAll(Arrays.asList("in", "out", "summary", "t", "taxaddress", "taxmode", "taxdomain", "taxphylum", "timings", "timingdetail", "verbose", "ow", "errorcalibrationsha80", "taxsketchsha80"));
		ALLOWED.add("assignmentstats");
		ALLOWED.add(MagQCWholeGeneAssigner.MODE_KEY);ALLOWED.add(MagQCWholeGeneAssigner.RESOURCE_PIN_KEY);
		ALLOWED.addAll(Arrays.asList("hbmband", "hbmdensefamilies"));
		ALLOWED.add("rawtranslations");
		ALLOWED.add("rawtranslationsummary");
		ALLOWED.add(SINGLE_ASSIGN_THREADS);
		ALLOWED.add(SINGLE_CONTIG_THREADS);
		ALLOWED.add("rawtranslationmetrics");
		ALLOWED.addAll(Arrays.asList(V14_KEYS));
		ALLOWED.add("netmetadatasha80");
		ALLOWED.add("callerprofile"); ALLOWED.add("callerrna");
		ALLOWED.add("expandedmodelsha80"); ALLOWED.add("expandedidentitysha80");
		for(String key:PINNED_RESOURCES){ALLOWED.add(key+"sha80");}
	}
}
