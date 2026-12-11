package prok;

import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.concurrent.TimeUnit;
import java.nio.charset.StandardCharsets;

import fileIO.ByteFile;
import parse.LineParser1;
import ml.CellNet;
import ml.CellNetParser;
import ml.Function;
import shared.Tools;

/** Default-off R4 same-stop start chooser bridge for the retained caller networks. */
public final class R4StartChooser {

	public R4StartChooser(final Mode mode_, final Arm arm_, final String modelPath,
			final String normalizerPath) throws IOException{
		this(mode_, arm_, modelPath, normalizerPath, null, null);
	}

	public R4StartChooser(final Mode mode_, final Arm arm_, final String modelPath,
			final String normalizerPath, final Profile profile_) throws IOException{
		this(mode_, arm_, modelPath, normalizerPath, null, profile_);
	}

	public R4StartChooser(final Mode mode_, final Arm arm_, final String modelPath,
			final String normalizerPath, final R4BStartResources bResources_, final Profile profile_) throws IOException{
		mode=mode_==null ? Mode.OFF : mode_;
		arm=arm_==null ? Arm.SCALAR66 : arm_;
		packer=arm.packer();
		bResources=bResources_;
		profile=profile_==null ? new Profile() : profile_;
		if(arm.tiered() && mode!=Mode.OFF && mode!=Mode.CHOOSE_START_ONLY){
			throw new IllegalArgumentException("Tier models require choose_start_only");
		}
		if(mode==Mode.OFF || mode==Mode.RANK_ONLY){
			template=null; normalizer=null; tierTemplates=null; geometry=null;
			return;
		}
		if(arm.requiresBResources() && bResources==null){
			throw new IllegalArgumentException("R4 "+arm.label+" arm requires explicit B start resources");
		}
		if(arm.tiered()){
			if(mode!=Mode.CHOOSE_START_ONLY){throw new IllegalArgumentException("Tier models require choose_start_only");}
			if(arm==Arm.PLAIN_TIERS && normalizerPath!=null){
				throw new IllegalArgumentException("Plain tiers use embedded normalization; no external normalizer");
			}
			tierTemplates=readTierModels(arm, modelPath, null);
			geometry=arm==Arm.LOG_TIERS ? R4LogTierFeatures.readNormalizer(normalizerPath, 100) : null;
			template=null; normalizer=null;
			return;
		}
		tierTemplates=null; geometry=null;
		if(modelPath==null || normalizerPath==null){
			throw new IllegalArgumentException("R4 start chooser requires explicit model and normalizer paths");
		}
		final CellNet loaded=CellNetParser.load(modelPath, false);
		final int inputs=packer.inputs(), outputs=packer.outputs();
		if(loaded.numInputs()!=inputs || loaded.numOutputs()!=outputs){
			throw new IllegalArgumentException("R4 "+arm.label+" network must be "+inputs+"x"+outputs+
					", found "+loaded.numInputs()+"x"+loaded.numOutputs());
		}
		template=loaded.copyDenseForInference();
		normalizer=Normalizer.read(normalizerPath, inputs, arm==Arm.CLEAN2809);
	}
	
	public Worker newWorker(){
		return mode==Mode.OFF ? null : new Worker(this);
	}

	/** Counts remain available on accuracy runs, even when no timing file was requested. */
	public Profile.Snapshot snapshot(){return profile.snapshot();}

	/** Protect the manifest, moments and every referenced model before opening caller outputs. */
	public static void protectOutputs(final Arm arm, final String model, final String normalizer,
			final String[] outputs)throws IOException{
		protectOutputs(model, normalizer, outputs);
		if(arm.tiered()){readTierModels(arm, model, outputs);}
	}

	/** Read the six ordered explicit-input models, checking exact integer file identities.
	 * With outputs supplied, validate/protect paths without loading network payloads.
	 */
	private static CellNet[] readTierModels(final Arm arm, final String path,
			final String[] outputs)throws IOException{
		if(path==null){throw new IllegalArgumentException("Tier chooser requires an explicit MODELS.tsv");}
		final CellNet[] models=new CellNet[TIERS.length];
		final ByteFile reader=ByteFile.makeByteFile1(path, false);
		final LineParser1 parser=new LineParser1('\t');
		final String encoding=arm==Arm.LOG_TIERS ? "log" : "plain";
		try{
			final byte[] header=reader.nextLine();
			if(R4PortableTierManifest.isPortable(header)){
				return R4PortableTierManifest.read(arm, path, header, reader, outputs);
			}
			requireLine(header, "#r4_tier_models\tversion=1\tgeometry="+encoding+
				"\tnormalization=explicit-input");
			requireLine(reader.nextLine(), "slots\tinputs\toutputs\tmodel\tmodel_bytes\tmodel_mtime_ns");
			for(int i=0; i<TIERS.length; i++){
				final byte[] row=reader.nextLine();
				if(row==null){throw new IOException("Missing tier "+TIERS[i]+" in "+path);}
				parser.set(row);
				final int slots=TIERS[i], width=(arm==Arm.LOG_TIERS ? 107 : 78)*slots+1;
				if(parser.terms()!=6 || parser.parseInt(0)!=slots || parser.parseInt(1)!=width ||
						parser.parseInt(2)!=slots){throw new IOException("Wrong tier order/dimensions in "+path);}
				final Path model=Paths.get(parser.parseString(3));
				final long bytes=parser.parseLong(4), modified=parser.parseLong(5);
				if(!model.isAbsolute() || !Files.isRegularFile(model) || bytes<=0 || modified<=0 ||
						Files.size(model)!=bytes || Files.getLastModifiedTime(model).to(TimeUnit.NANOSECONDS)!=modified){
					throw new IOException("Tier model size/mtime differs from manifest: "+model);
				}
				if(outputs!=null){protectOutputs(model.toString(), null, outputs); continue;}
				final CellNet net=CellNetParser.load(model.toString(), false);
				if(arm==Arm.PLAIN_TIERS){validateOriginalTierModel(net, slots, width, model);}
				else{validateTierModel(net, slots, width, model);}
				if(Files.size(model)!=bytes || Files.getLastModifiedTime(model).to(TimeUnit.NANOSECONDS)!=modified){
					throw new IOException("Tier model changed during loading: "+model);
				}
				models[i]=net;
			}
			if(reader.nextLine()!=null){throw new IOException("Extra tier manifest rows: "+path);}
		}finally{if(reader.close()){throw new IOException("Failed tier manifest read: "+path);}}
		return models;
	}

	/** Checks the fixed feature/head contract while using the model's four hidden widths. */
	static void validateTierDimensions(final int[] dims, final int slots, final int width,
			final Path model) throws IOException{
		boolean valid=dims!=null && dims.length==6 && dims[0]==width && dims[5]==slots;
		if(valid){
			for(int layer=1; layer<5; layer++){valid&=dims[layer]>0;}
		}
		if(!valid){
			throw new IOException("Tier model dimensions: expected ["+width+", positive, positive, positive, positive, "+
					slots+"], found "+Arrays.toString(dims)+": "+model);
		}
	}

	/** Retains exact original-parent qualification and the unchanged PLAIN tier contract. */
	static void validateOriginalTierModel(final CellNet net, final int slots, final int width,
			final Path model) throws IOException{
		final int[] expected={width,768,384,192,96,slots};
		if(!Arrays.equals(net.dims, expected)){
			throw new IOException("Original tier dimensions: expected "+Arrays.toString(expected)+
					", found "+Arrays.toString(net.dims)+": "+model);
		}
		validateTierModel(net, slots, width, model);
	}

	/** Checks model-owned hidden widths, explicit input affine and each ordered cell activation. */
	static void validateTierModel(final CellNet net, final int slots, final int width, final Path model) throws IOException{
		validateTierDimensions(net.dims, slots, width, model);
		if(!net.hasInputNormalization() || net.inputClip()!=0 ||
				!"explicit-input".equals(net.getTag("normalization")) ||
				!"false".equals(net.getTag("mean_sd_folded"))){
			throw new IOException("Tier model needs unfolded, unclipped explicit-input affine: "+model);
		}
		for(int layer=1; layer<net.net.length; layer++){
			for(ml.Cell cell:net.net[layer]){
				if(cell.function==null){throw new IOException("Missing tier activation for cell "+cell.id()+": "+model);}
				final int type=cell.function.type();
				if(layer==net.net.length-1 ? type!=Function.RSLOG : type!=Function.SIG && type!=Function.TANH){
					throw new IOException("Tier activation differs from sigmoid/tanh hidden and RSLOG output: "+model);
				}
			}
		}
	}

	static int[] tierSlots(){return TIERS.clone();}

	/** Reject unknown formats rather than inferring a compatible layout from file names. */
	private static void requireLine(final byte[] line, final String expected)throws IOException{
		if(line==null || !Arrays.equals(line, expected.getBytes(StandardCharsets.US_ASCII))){
			throw new IOException("Expected exact tier manifest header: "+expected);
		}
	}

	/** Smallest fitting tier; -1 is the explicit whole-group native fallback. */
	public static int tierIndex(final int size){
		if(size<1){throw new IllegalArgumentException("Tier routing requires a nonempty group");}
		for(int i=0; i<TIERS.length; i++){if(size<=TIERS[i]){return i;}}
		return -1;
	}

	/** Protect explicit retained-network resources before ordinary caller outputs open. */
	public static void protectOutputs(final String model, final String normalizer,
			final String[] outputs) throws IOException{
		final String[] inputs={model, normalizer};
		for(String in : inputs){
			if(in==null){continue;}
			final Path input=Paths.get(in).toRealPath();
			for(String name : outputs){
				if(!Tools.isOutputFileName(name)){continue;}
				final Path out=Paths.get(name).toFile().getCanonicalFile().toPath();
				if(out.equals(input) || Files.exists(out) && Files.isSameFile(input, out)){
					throw new IllegalArgumentException("Output aliases R4 start chooser resource: "+out);
				}
			}
		}
	}
	
	/** Chooser runs require the same left-free HEADS fields as the accepted capture rows. */
	public boolean needsLeftFreeDiagnostics(){
		return mode.needsLeftFreeDiagnostics();
	}
	
	public boolean requiresActualGenomeGc(){
		return mode.requiresActualGenomeGc();
	}
	
	public enum Mode {
		OFF("off"), REPLACE_START_TERM("replace_start_term"),
		CHOOSE_START_ONLY("choose_start_only"), RANK_ONLY("rank_only");
		
		Mode(final String label_){label=label_;}
		
		public static Mode parse(final String value){
			if(value==null || value.equalsIgnoreCase("f") || value.equalsIgnoreCase("false")){
				return OFF;
			}
			for(Mode mode : values()){
				if(mode.label.equalsIgnoreCase(value) || mode.name().equalsIgnoreCase(value)){
					return mode;
				}
			}
			throw new IllegalArgumentException("r4startmode must be off, replace_start_term, "+
					"choose_start_only or rank_only: "+value);
		}
		
		public boolean choosesStart(){return this==CHOOSE_START_ONLY || this==RANK_ONLY;}
		public boolean needsLeftFreeDiagnostics(){return this==REPLACE_START_TERM || this==CHOOSE_START_ONLY;}
		public boolean requiresActualGenomeGc(){return this==REPLACE_START_TERM || this==CHOOSE_START_ONLY;}
		
		public final String label;
	}
	
	public enum Arm {
		SCALAR66("scalar66", 66, 1), ONEHOT1225("onehot1225", 1225, 36),
		CLEAN2809("clean2809", 2809, 36), PLAIN_TIERS("plain_tiers", 2809, 36),
		LOG_TIERS("log_tiers", 3853, 36);
		
		Arm(final String label_, final int inputs_, final int outputs_){
			label=label_; inputs=inputs_; outputs=outputs_;
		}
		
		public static Arm parse(final String value){
			if(value==null){return SCALAR66;}
			for(Arm arm : values()){
				if(arm.label.equalsIgnoreCase(value) || arm.name().equalsIgnoreCase(value)){
					return arm;
				}
			}
			throw new IllegalArgumentException("Unknown r4startarm: "+value);
		}

		private Packer packer(){
			if(tiered()){return TierPacker.INSTANCE;}
			return this==SCALAR66 ? Scalar66Packer.INSTANCE :
				this==ONEHOT1225 ? Onehot1225Packer.INSTANCE : Clean2809Packer.INSTANCE;
		}

		public boolean requiresBResources(){return this==CLEAN2809 || tiered();}
		public boolean tiered(){return this==PLAIN_TIERS || this==LOG_TIERS;}
		
		public final String label;
		public final int inputs, outputs;
	}

	private interface Packer {
		int inputs();
		int outputs();
		boolean overflows(int size);
		Result score(Worker worker, ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				R4BStartResources.StopContext context, double actualGenomeGc);
	}

	private static final class Scalar66Packer implements Packer {
		@Override
		public int inputs(){return Arm.SCALAR66.inputs;}

		@Override
		public int outputs(){return Arm.SCALAR66.outputs;}

		@Override
		public boolean overflows(final int size){return false;}

		@Override
		public Result score(final Worker worker,
				final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final R4BStartResources.StopContext context,
				final double actualGenomeGc){
			return worker.scoreScalar(events, actualGenomeGc);
		}

		private static final Scalar66Packer INSTANCE=new Scalar66Packer();
	}

	private static final class Onehot1225Packer implements Packer {
		@Override
		public int inputs(){return Arm.ONEHOT1225.inputs;}

		@Override
		public int outputs(){return Arm.ONEHOT1225.outputs;}

		@Override
		public boolean overflows(final int size){return size>SLOT_COUNT;}

		@Override
		public Result score(final Worker worker,
				final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final R4BStartResources.StopContext context,
				final double actualGenomeGc){
			return worker.scoreSlots(events, actualGenomeGc);
		}

		private static final Onehot1225Packer INSTANCE=new Onehot1225Packer();
	}

	private static final class Clean2809Packer implements Packer {
		@Override
		public int inputs(){return Arm.CLEAN2809.inputs;}

		@Override
		public int outputs(){return Arm.CLEAN2809.outputs;}

		@Override
		public boolean overflows(final int size){return size>R4BStartFeatures.CLEAN_MAX_SLOTS;}

		@Override
		public Result score(final Worker worker,
				final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final R4BStartResources.StopContext context,
				final double actualGenomeGc){
			return worker.scoreClean(events, context, actualGenomeGc);
		}

		private static final Clean2809Packer INSTANCE=new Clean2809Packer();
	}

	/** Tier routing preserves all candidates and the retained coding-order tie rule. */
	private static final class TierPacker implements Packer {
		@Override
		public int inputs(){return 3853;}
		@Override
		public int outputs(){return 36;}
		@Override
		public boolean overflows(final int size){return size>36;}
		@Override
		public Result score(final Worker worker, final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final R4BStartResources.StopContext context, final double actualGenomeGc){
			return worker.scoreTiers(events, context, actualGenomeGc);
		}
		private static final TierPacker INSTANCE=new TierPacker();
	}
	
	public static final class Worker {
		private Worker(final R4StartChooser owner){
			mode=owner.mode;
			arm=owner.arm;
			packer=owner.packer==null ? arm.packer() : owner.packer;
			normalizer=owner.normalizer;
			net=owner.template==null ? null : owner.template.copyDenseForInference();
			input=owner.template==null ? null : new float[packer.inputs()];
			bFeatures=owner.bResources==null ? null : new R4BStartFeatures(owner.bResources);
			counters=owner.profile.newCounters();
			tierSources=owner.tierTemplates;
			logFeatures=owner.geometry==null ? null : new R4LogTierFeatures(owner.bResources, owner.geometry, 100);
		}
		
		public boolean needsLeftFreeDiagnostics(){return mode.needsLeftFreeDiagnostics();}
		public boolean needsFreeEndDiagnostics(){return arm==Arm.LOG_TIERS && mode==Mode.CHOOSE_START_ONLY;}

		/** Include caller event/context construction in feature cost, excluding observer callbacks. */
		public void recordFeaturePreparation(final long nanos){
			assert(nanos>=0) : "Monotonic feature preparation time must not be negative";
			counters.featurePackingNanos+=nanos;
		}

		/** Record only an actually performed pinned-winner free-end alignment. */
		public void recordFreeEnd(final long nanos){
			assert(nanos>=0) : "Monotonic alignment elapsed time must not be negative";
			counters.freeEndAlignments++;
			counters.freeEndNanos+=nanos;
		}

		/** Diagnostic copy of the actual raw tier input; never enabled as a live file boundary. */
		public float[] stageOneInputCopy(){
			if(!arm.tiered() || input==null){throw new IllegalStateException("No current scored tier input");}
			return input.clone();
		}

		/** Diagnostic copy of actual network inputs after clean2809 or tier preprocessing. */
		public float[] normalizedInputCopy(){
			if((!arm.tiered() && arm!=Arm.CLEAN2809) || net==null){
				throw new IllegalStateException("No current scored clean2809/tier network");
			}
			return net.values[0].clone();
		}

		/** Replay saved raw features through the same routing, affine and masked inference path.
		 * This qualification API does no family-feature construction and leaves input untouched.
		 */
		public Result scorePackedTier(final float[] stageOne, final int candidateCount,
				final int[] codingToNative){
			if(!arm.tiered() || mode!=Mode.CHOOSE_START_ONLY || candidateCount<1){
				throw new IllegalArgumentException("Packed replay requires an active tier chooser and nonempty group");
			}
			counters.groups++; counters.candidates+=candidateCount;
			final int tier=tierIndex(candidateCount);
			if(tier<0){
				input=null; net=null; counters.fallbackGroups++;
				return Result.fallback(candidateCount);
			}
			final int slots=TIERS[tier], width=(arm==Arm.LOG_TIERS ? 107 : 78)*slots+1;
			if(stageOne==null || stageOne.length!=width || codingToNative==null || codingToNative.length<candidateCount){
				throw new IllegalArgumentException("Packed input/map differs from the smallest complete tier");
			}
			long seen=0;
			for(int slot=0; slot<candidateCount; slot++){
				final int ordinal=codingToNative[slot];
				if(ordinal<0 || ordinal>=candidateCount || (seen&(1L<<ordinal))!=0){
					throw new IllegalArgumentException("Packed coding/native map must be a complete permutation");
				}
				seen|=1L<<ordinal;
			}
			for(float value:stageOne){
				if(!Float.isFinite(value)){throw new IllegalArgumentException("Nonfinite raw tier input");}
			}
			for(int slot=0; slot<slots; slot++){
				if(stageOne[slot*78]!=(slot<candidateCount ? 1 : 0)){
					throw new IllegalArgumentException("Raw tier valid bits disagree with the complete group");
				}
			}
			selectTier(tier);
			System.arraycopy(stageOne, 0, input, 0, width);
			Arrays.fill(cleanCodingToNative, -1);
			System.arraycopy(codingToNative, 0, cleanCodingToNative, 0, candidateCount);
			counters.slotGroups++; counters.slotCandidates+=candidateCount;
			return forwardTier(candidateCount);
		}
		
		public Result score(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final double actualGenomeGc){
			return score(events, null, actualGenomeGc);
		}

		public Result score(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final R4BStartResources.StopContext context, final double actualGenomeGc){
			if(events==null || events.isEmpty()){
				throw new IllegalArgumentException("R4 chooser requires a nonempty same-stop group");
			}
			if(counters!=null){counters.groups++; counters.candidates+=events.size();}
			if(mode==Mode.RANK_ONLY){return scoreRankOnly(events);}
			if(!Double.isFinite(actualGenomeGc)){
				throw new IllegalArgumentException("R4 chooser requires a finite whole-input ACGT GC fraction");
			}
			if(packer.overflows(events.size())){
				if(arm.tiered()){input=null; net=null;}
				if(counters!=null){counters.fallbackGroups++;}
				return Result.fallback(events.size());
			}
			return packer.score(this, events, context, actualGenomeGc);
		}

		/** Construct the selected tier in reused scratch, then normalize once inside CellNet. */
		private Result scoreTiers(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final R4BStartResources.StopContext context, final double actualGenomeGc){
			final int tier=tierIndex(events.size());
			assert(tier>=0) : "Overflow must fall back before allocating or packing a tier";
			final int slots=TIERS[tier];
			selectTier(tier);
			counters.slotGroups++; counters.slotCandidates+=events.size();
			final long start=System.nanoTime();
			if(arm==Arm.LOG_TIERS){
				final boolean packed=logFeatures.pack(events, context, actualGenomeGc, slots, input, cleanCodingToNative);
				assert(packed) : "The selected tier must cover the complete group";
			}else{
				bFeatures.begin(events, context, actualGenomeGc);
				final boolean packed=bFeatures.cleanSlots(cleanScratch, cleanCodingToNative);
				assert(packed) : "Plain tier packing never truncates a group above36";
				System.arraycopy(cleanScratch, 0, input, 0, slots*78);
				input[slots*78]=cleanScratch[2808];
			}
			counters.featurePackingNanos+=System.nanoTime()-start;
			return forwardTier(events.size());
		}

		/** Allocate each worker's selected model once, then reuse it across groups. */
		private void selectTier(final int tier){
			assert(tier>=0 && tier<TIERS.length && tierSources!=null) : "Only a complete supported tier reaches inference";
			if(tierNets[tier]==null){
				// CellNet's inference API owns its weights as well as scratch; never share mutable nets.
				tierNets[tier]=tierSources[tier].copyDenseForInference();
				tierInputs[tier]=new float[tierNets[tier].numInputs()];
			}
			net=tierNets[tier]; input=tierInputs[tier];
		}

		/** One shared live/replay affine, forward and valid-slot selection implementation. */
		private Result forwardTier(final int size){
			assert(input!=null && net!=null && size>0 && size<=net.numOutputs()) : "Selected model must cover all candidates";
			final long inference=System.nanoTime();
			net.applyInput(input);
			net.feedForward();
			counters.nnForwardNanos+=System.nanoTime()-inference;
			return readSlotOutputs(size, cleanCodingToNative);
		}

		private Result scoreRankOnly(final ArrayList<GeneCaller.HeadStartCandidateEvent> events){
			final float[] scores=new float[events.size()];
			int best=0;
			for(int i=0; i<events.size(); i++){
				final GeneCaller.HeadStartCandidateEvent event=events.get(i);
				final double margin=event.headAssigned && event.headAlignmentMarginMeasured ?
					Math.max(0, event.headAlignmentMargin) : 0;
				final double score=Math.pow(1+RANK_K*margin, RANK_Y)*
					Math.pow(Math.max(0.08, RANK_B+event.startScore), RANK_Z);
				if(!Double.isFinite(score) || !Float.isFinite((float)score)){
					throw new IllegalStateException("R4 rank-only score is nonfinite");
				}
				scores[i]=(float)score;
				if(scores[i]>scores[best]){best=i;}
			}
			return new Result(best, scores, false);
		}
		
		private Result scoreScalar(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final double actualGenomeGc){
			final float[] scores=new float[events.size()];
			if(counters==null){return scoreScalarUntimed(events, actualGenomeGc, scores);}
			counters.scalarGroups++;
			counters.scalarCandidates+=events.size();
			long start=System.nanoTime();
			final RawGroup group=new RawGroup(events);
			counters.featurePackingNanos+=System.nanoTime()-start;
			int best=0;
			for(int i=0; i<events.size(); i++){
				start=System.nanoTime();
				Arrays.fill(input, 0);
				packScalar66(group, i, actualGenomeGc, input, normalizer, raw76, present76);
				counters.featurePackingNanos+=System.nanoTime()-start;
				start=System.nanoTime();
				net.applyInput(input);
				net.feedForward();
				counters.nnForwardNanos+=System.nanoTime()-start;
				final float score=net.getOutput(0);
				if(!Float.isFinite(score)){throw new IllegalStateException("R4 scalar output is nonfinite");}
				scores[i]=score;
				if(score>scores[best]){best=i;}
			}
			return new Result(best, scores, false);
		}

		private Result scoreScalarUntimed(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final double actualGenomeGc, final float[] scores){
			final RawGroup group=new RawGroup(events);
			int best=0;
			for(int i=0; i<events.size(); i++){
				Arrays.fill(input, 0);
				packScalar66(group, i, actualGenomeGc, input, normalizer, raw76, present76);
				net.applyInput(input);
				net.feedForward();
				final float score=net.getOutput(0);
				if(!Float.isFinite(score)){throw new IllegalStateException("R4 scalar output is nonfinite");}
				scores[i]=score;
				if(score>scores[best]){best=i;}
			}
			return new Result(best, scores, false);
		}
		
		private Result scoreSlots(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final double actualGenomeGc){
			if(counters==null){return scoreSlotsUntimed(events, actualGenomeGc);}
			counters.slotGroups++;
			counters.slotCandidates+=events.size();
			final long packStart=System.nanoTime();
			Arrays.fill(input, 0);
			final int[] codingToNative=packOnehot1225(events, actualGenomeGc, input, normalizer);
			counters.featurePackingNanos+=System.nanoTime()-packStart;
			final long forwardStart=System.nanoTime();
			net.applyInput(input);
			net.feedForward();
			counters.nnForwardNanos+=System.nanoTime()-forwardStart;
			final float[] scores=new float[events.size()];
			int bestNative=0;
			float best=Float.NEGATIVE_INFINITY;
			for(int coding=0; coding<events.size(); coding++){
				final int nativeOrdinal=codingToNative[coding];
				final float score=net.getOutput(coding);
				if(!Float.isFinite(score)){throw new IllegalStateException("R4 slot output is nonfinite");}
				scores[nativeOrdinal]=score;
				if(score>best){
					best=score;
					bestNative=nativeOrdinal;
				}
			}
			return new Result(bestNative, scores, false);
		}

		private Result scoreSlotsUntimed(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final double actualGenomeGc){
			Arrays.fill(input, 0);
			final int[] codingToNative=packOnehot1225(events, actualGenomeGc, input, normalizer);
			net.applyInput(input);
			net.feedForward();
			final float[] scores=new float[events.size()];
			int bestNative=0;
			float best=Float.NEGATIVE_INFINITY;
			for(int coding=0; coding<events.size(); coding++){
				final int nativeOrdinal=codingToNative[coding];
				final float score=net.getOutput(coding);
				if(!Float.isFinite(score)){throw new IllegalStateException("R4 slot output is nonfinite");}
				scores[nativeOrdinal]=score;
				if(score>best){
					best=score;
					bestNative=nativeOrdinal;
				}
			}
			return new Result(bestNative, scores, false);
		}

		private Result scoreClean(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final R4BStartResources.StopContext context, final double actualGenomeGc){
			if(counters==null){return scoreCleanUntimed(events, context, actualGenomeGc);}
			counters.slotGroups++;
			counters.slotCandidates+=events.size();
			final long packStart=System.nanoTime();
			bFeatures.begin(events, context, actualGenomeGc);
			final boolean packed=bFeatures.cleanSlots(input, cleanCodingToNative);
			assert(packed) : "Clean R4 overflow is handled before packer scoring";
			normalizer.normalizeInPlaceFp32Unclipped(input);
			counters.featurePackingNanos+=System.nanoTime()-packStart;
			final long forwardStart=System.nanoTime();
			net.applyInput(input);
			net.feedForward();
			counters.nnForwardNanos+=System.nanoTime()-forwardStart;
			return readSlotOutputs(events.size(), cleanCodingToNative);
		}

		private Result scoreCleanUntimed(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
				final R4BStartResources.StopContext context, final double actualGenomeGc){
			bFeatures.begin(events, context, actualGenomeGc);
			final boolean packed=bFeatures.cleanSlots(input, cleanCodingToNative);
			assert(packed) : "Clean R4 overflow is handled before packer scoring";
			normalizer.normalizeInPlaceFp32Unclipped(input);
			net.applyInput(input);
			net.feedForward();
			return readSlotOutputs(events.size(), cleanCodingToNative);
		}

		private Result readSlotOutputs(final int size, final int[] codingToNative){
			final float[] scores=new float[size];
			int bestNative=0;
			float best=Float.NEGATIVE_INFINITY;
			for(int coding=0; coding<size; coding++){
				final int nativeOrdinal=codingToNative[coding];
				final float score=net.getOutput(coding);
				if(!Float.isFinite(score)){throw new IllegalStateException("R4 slot output is nonfinite");}
				scores[nativeOrdinal]=score;
				if(score>best){
					best=score;
					bestNative=nativeOrdinal;
				}
			}
			return new Result(bestNative, scores, false);
		}
		
		public final Mode mode;
		public final Arm arm;
		private final Packer packer;
		private final Normalizer normalizer;
		private CellNet net;
		private float[] input;
		private final CellNet[] tierSources;
		private final CellNet[] tierNets=new CellNet[6];
		private final float[][] tierInputs=new float[6][];
		private final float[] cleanScratch=new float[2809];
		private final R4LogTierFeatures logFeatures;
		private final R4BStartFeatures bFeatures;
		private final int[] cleanCodingToNative=new int[R4BStartFeatures.CLEAN_MAX_SLOTS];
		private final Profile.Counters counters;
		private final double[] raw76=new double[76];
		private final boolean[] present76=new boolean[76];
	}
	
	public static final class Result {
		private Result(final int nativeOrdinal_, final float[] scores_, final boolean fallback_){
			nativeOrdinal=nativeOrdinal_;
			scores=scores_;
			fallback=fallback_;
		}
		
		private static Result fallback(final int size){
			return new Result(-1, new float[size], true);
		}
		
		public final int nativeOrdinal;
		public final float[] scores;
		public final boolean fallback;
	}
	
	/** Optional R4 worker counters for one after-join timing snapshot. */
	public static final class Profile {
		/** Register one counter set that is mutated only by its owning worker. */
		private Counters newCounters(){
			synchronized(countersList){
				final Counters counters=new Counters();
				countersList.add(counters);
				return counters;
			}
		}

		/** Aggregate all worker counters after every worker has joined. */
		public Snapshot snapshot(){
			long groups=0, candidates=0, fallbackGroups=0, scalarGroups=0, scalarCandidates=0;
			long slotGroups=0, slotCandidates=0, featurePackingNanos=0, nnForwardNanos=0;
			long freeEndAlignments=0, freeEndNanos=0;
			synchronized(countersList){
				for(Counters counters : countersList){
					groups+=counters.groups;
					candidates+=counters.candidates;
					fallbackGroups+=counters.fallbackGroups;
					scalarGroups+=counters.scalarGroups;
					scalarCandidates+=counters.scalarCandidates;
					slotGroups+=counters.slotGroups;
					slotCandidates+=counters.slotCandidates;
					featurePackingNanos+=counters.featurePackingNanos;
					nnForwardNanos+=counters.nnForwardNanos;
					freeEndAlignments+=counters.freeEndAlignments;
					freeEndNanos+=counters.freeEndNanos;
				}
			}
			return new Snapshot(groups, candidates, fallbackGroups, scalarGroups, scalarCandidates,
				slotGroups, slotCandidates, featurePackingNanos, nnForwardNanos, freeEndAlignments, freeEndNanos);
		}

		private final ArrayList<Counters> countersList=new ArrayList<Counters>();

		/** Immutable after-join aggregate of every worker's R4 timing counters. */
		public static final class Snapshot {
			private Snapshot(final long groups_, final long candidates_, final long fallbackGroups_,
					final long scalarGroups_, final long scalarCandidates_, final long slotGroups_,
					final long slotCandidates_, final long featurePackingNanos_, final long nnForwardNanos_,
					final long freeEndAlignments_, final long freeEndNanos_){
				groups=groups_;
				candidates=candidates_;
				fallbackGroups=fallbackGroups_;
				scalarGroups=scalarGroups_;
				scalarCandidates=scalarCandidates_;
				slotGroups=slotGroups_;
				slotCandidates=slotCandidates_;
				featurePackingNanos=featurePackingNanos_;
				nnForwardNanos=nnForwardNanos_;
				freeEndAlignments=freeEndAlignments_;
				freeEndNanos=freeEndNanos_;
			}

			public final long groups, candidates, fallbackGroups;
			public final long scalarGroups, scalarCandidates;
			public final long slotGroups, slotCandidates;
			public final long featurePackingNanos, nnForwardNanos, freeEndAlignments, freeEndNanos;
		}

		private static final class Counters {
			private long groups, candidates, fallbackGroups;
			private long scalarGroups, scalarCandidates;
			private long slotGroups, slotCandidates;
			private long featurePackingNanos, nnForwardNanos, freeEndAlignments, freeEndNanos;
		}
	}

	static void packScalar66(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
			final int ordinal, final double actualGenomeGc, final float[] out,
			final Normalizer normalizer){
		final RawGroup group=new RawGroup(events);
		final double[] raw76=new double[76];
		final boolean[] present76=new boolean[76];
		packScalar66(group, ordinal, actualGenomeGc, out, normalizer, raw76, present76);
	}

	static void packScalar66(final RawGroup group, final int ordinal,
			final double actualGenomeGc, final float[] out, final Normalizer normalizer,
			final double[] raw76, final boolean[] present76){
		if(out.length!=66){throw new IllegalArgumentException("scalar66 vector must have width 66");}
		group.fill(ordinal, actualGenomeGc, raw76, present76);
		int dst=0;
		for(int i=0; i<33; i++){out[dst]=normalizer.normalized(dst, raw76[i], present76[i]); dst++;}
		out[dst]=normalizer.normalized(dst, raw76[41], present76[41]); dst++;
		for(int i=44; i<76; i++){out[dst]=normalizer.normalized(dst, raw76[i], present76[i]); dst++;}
		assert(dst==66);
	}
	
	static int[] packOnehot1225(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
			final double actualGenomeGc, final float[] out, final Normalizer normalizer){
		if(out.length!=1225){throw new IllegalArgumentException("onehot1225 vector must have width 1225");}
		if(events.size()>SLOT_COUNT){throw new IllegalArgumentException("onehot1225 supports at most 36 starts");}
		final RawGroup group=new RawGroup(events);
		final int[] codingToNative=group.codingToNative.clone();
		final double[] raw76=new double[76];
		final boolean[] present76=new boolean[76];
		for(int slot=0; slot<codingToNative.length; slot++){
			final int offset=slot*SLOT_WIDTH;
			out[offset]=1;
			group.fill(codingToNative[slot], actualGenomeGc, raw76, present76);
			for(int i=0; i<33; i++){
				out[offset+1+i]=normalizer.normalized(offset+1+i, raw76[i], present76[i]);
			}
		}
		out[1224]=normalizer.normalized(1224, actualGenomeGc, true);
		return codingToNative;
	}
	
	private static final class RawGroup {
		RawGroup(final ArrayList<GeneCaller.HeadStartCandidateEvent> events_){
			events=events_;
			final int size=events.size();
			nativeRanks=new int[size];
			codingRanks=new int[size];
			codingToNative=new int[size];
			for(int i=0; i<size; i++){codingToNative[i]=i;}
			insertionSortByNative(events, nativeRanks);
			insertionSortByCoding(events, codingToNative, codingRanks);
			float bestStart=Float.NEGATIVE_INFINITY;
			for(int i=0; i<size; i++){
				final GeneCaller.HeadStartCandidateEvent e=events.get(i);
				if(e.nativeScore>bestNative){bestNative=e.nativeScore;}
				if(e.startScore>bestStart){bestStart=e.startScore;}
				if(e.candidateAaLength>longest){longest=e.candidateAaLength;}
				if(e.headAssigned){
					assigned++;
					if(e.headAlignmentMarginMeasured){
						final float margin=(float)e.headAlignmentMargin;
						if(!hasAssignedMargin || margin>bestAssignedMargin){
							bestAssignedMargin=margin;
						}
						hasAssignedMargin=true;
					}
				}
			}
			bestStartScore=bestStart;
		}
		
		void fill(final int ordinal, final double actualGenomeGc, final double[] raw76,
				final boolean[] present76){
			Arrays.fill(raw76, 0);
			Arrays.fill(present76, false);
			final GeneCaller.HeadStartCandidateEvent event=events.get(ordinal);
			fillBase(event, raw76, present76);
			raw76[41]=actualGenomeGc;
			present76[41]=true;
			fillAdjacent(event, neighbor(ordinal, -1), 44, raw76, present76);
			fillAdjacent(event, neighbor(ordinal, 1), 55, raw76, present76);
			raw76[66]=(double)event.nativeScore-bestNative;
			raw76[67]=(double)event.startScore-bestStartScore;
			raw76[68]=nativeRanks[ordinal]/(double)events.size();
			raw76[69]=codingRanks[ordinal]/(double)events.size();
			raw76[70]=event.candidateAaLength/(double)longest;
			raw76[71]=event.nativeScore==bestNative ? 1 : 0;
			raw76[72]=event.candidateAaLength==longest ? 1 : 0;
			final boolean margin=event.headAssigned && event.headAlignmentMarginMeasured && hasAssignedMargin;
			raw76[73]=margin ? 1 : 0;
			raw76[74]=margin ? (double)(float)event.headAlignmentMargin-bestAssignedMargin : 0;
			raw76[75]=Math.log1p(assigned);
			for(int i=66; i<76; i++){present76[i]=i!=74 || margin;}
			logBase(raw76, present76);
		}
		
		private GeneCaller.HeadStartCandidateEvent neighbor(final int ordinal, final int delta){
			final int rank=codingRanks[ordinal]+delta;
			return rank<0 || rank>=codingToNative.length ? null : events.get(codingToNative[rank]);
		}
		
		private void fillAdjacent(final GeneCaller.HeadStartCandidateEvent current,
				final GeneCaller.HeadStartCandidateEvent other, final int at,
				final double[] out, final boolean[] present){
			present[at]=true;
			if(other==null){return;}
			final long distance=(long)(other.startLeft-current.startLeft)*(current.strand==0 ? 1 : -1);
			out[at]=1;
			out[at+1]=distance/3.0;
			out[at+2]=Math.log(other.candidateAaLength/(double)current.candidateAaLength);
			out[at+3]=(double)other.startScore-current.startScore;
			out[at+4]=(double)other.nativeScore-current.nativeScore;
			out[at+5]=other.headAvailable ? 1 : 0;
			out[at+6]=other.headAssigned ? 1 : 0;
			out[at+10]=sameHeadFamily(current, other) ? 1 : 0;
			for(int i : ADJACENT_ALWAYS){present[at+i]=true;}
			if(current.headIdentityMeasured && other.headIdentityMeasured){
				out[at+7]=(double)other.headIdentity-current.headIdentity;
				present[at+7]=true;
			}
			if(current.headAvailable && other.headAvailable){
				out[at+8]=headRatio(other)-headRatio(current);
				present[at+8]=true;
			}
			if(current.headAlignmentMarginMeasured && other.headAlignmentMarginMeasured){
				out[at+9]=(double)(float)other.headAlignmentMargin-(float)current.headAlignmentMargin;
				present[at+9]=true;
			}
		}
		
		private void fillBase(final GeneCaller.HeadStartCandidateEvent event,
				final double[] out, final boolean[] present){
			Arrays.fill(base33, 0);
			Arrays.fill(present, 0, 33, true);
			base33[0]=event.groupSize;
			base33[1]=event.frame;
			base33[2]=event.startCodon;
			base33[3]=event.stopCodon;
			base33[4]=event.startTruncated ? 1 : 0;
			base33[5]=event.stopTruncated ? 1 : 0;
			base33[6]=event.realStop ? 1 : 0;
			base33[7]=event.candidateAaLength;
			base33[8]=event.startScore;
			base33[9]=event.stopScore;
			base33[10]=event.kmerScore;
			base33[11]=event.avgKmerScore;
			base33[12]=event.nativeScore;
			base33[13]=event.headState;
			base33[14]=event.headAvailable ? 1 : 0;
			base33[15]=event.headAssigned ? 1 : 0;
			base33[16]=event.headFamilyMembers;
			base33[17]=event.headIdentityMeasured ? 1 : 0;
			base33[18]=event.headBlosumMeasured ? 1 : 0;
			base33[19]=event.headAlignmentMarginMeasured ? 1 : 0;
			base33[20]=event.headIdentity;
			base33[21]=event.headBlosum;
			base33[22]=(float)event.headAlignmentMargin;
			base33[23]=event.headRawScore;
			base33[24]=event.headDenominatorSelf;
			base33[25]=event.headQuerySpan;
			base33[26]=event.headReferenceSpan;
			base33[27]=event.headLeftFreeGeometryAvailable ? 1 : 0;
			base33[28]=event.headLeftFreeQuerySkipped;
			base33[29]=event.headLeftFreeFamilySkipped;
			base33[30]=event.headLeftFreeScoreGainAvailable ? 1 : 0;
			base33[31]=event.headLeftFreeRawScoreGain;
			base33[32]=(float)headRatio(base33);
			for(int i=0; i<33; i++){out[i]=base33[i];}
			for(int i=0; i<MASKED.length; i+=2){
				if(out[MASKED[i+1]]==0){present[MASKED[i]]=false;}
			}
		}
		
		private static void logBase(final double[] out, final boolean[] present){
			for(int i : LOG_FIELDS){
				if(present[i]){out[i]=Math.log1p(out[i]);}
			}
		}
		
		private static double headRatio(final GeneCaller.HeadStartCandidateEvent event){
			final float raw=(float)event.headRawScore;
			final float self=(float)event.headDenominatorSelf;
			return headRatio(raw, self);
		}

		private static double headRatio(final float[] raw){
			return headRatio(raw[23], raw[24]);
		}

		private static double headRatio(final float raw, final float self){
			if(self==0){
				if(raw!=0){throw new IllegalArgumentException("Nonzero R4 HEADS raw score over zero self score");}
				return 0;
			}
			return (double)raw/self;
		}
		
		private static boolean sameHeadFamily(final GeneCaller.HeadStartCandidateEvent a,
				final GeneCaller.HeadStartCandidateEvent b){
			if(!a.headAssigned || !b.headAssigned){return false;}
			if(a.headLiveFamilyOrdinal>=0 && b.headLiveFamilyOrdinal>=0){
				return a.headLiveFamilyOrdinal==b.headLiveFamilyOrdinal;
			}
			return a.headFamilyId!=null && a.headFamilyId.equals(b.headFamilyId);
		}
		
		private final ArrayList<GeneCaller.HeadStartCandidateEvent> events;
		private final float[] base33=new float[33];
		private final int[] nativeRanks, codingRanks, codingToNative;
		private int assigned, longest;
		private float bestNative=Float.NEGATIVE_INFINITY, bestStartScore;
		private boolean hasAssignedMargin;
		private float bestAssignedMargin;
	}
	
	static final class Normalizer {
		private Normalizer(final double[] means_, final double[] sds_,
				final float[] fp32Means_, final float[] fp32Multipliers_){
			means=means_;
			sds=sds_;
			fp32Means=fp32Means_;
			fp32Multipliers=fp32Multipliers_;
		}
		
		static Normalizer read(final String path, final int width) throws IOException{
			return read(path, width, false);
		}

		static Normalizer read(final String path, final int width,
				final boolean requireFp32Multipliers) throws IOException{
			final ArrayList<Double> meanList=new ArrayList<Double>();
			final ArrayList<Double> sdList=new ArrayList<Double>();
			final ArrayList<Float> fp32MeanList=requireFp32Multipliers ? new ArrayList<Float>() : null;
			final ArrayList<Float> fp32MultiplierList=requireFp32Multipliers ? new ArrayList<Float>() : null;
			int rows=0;
			try(BufferedReader br=new BufferedReader(new FileReader(path))){
				for(String line; (line=br.readLine())!=null; ){
					if(line.isEmpty() || line.charAt(0)=='#' || line.startsWith("feature\t")){continue;}
					final String[] split=line.split("\t");
					if(split.length<4){throw new IOException("Invalid R4 normalizer row: "+line);}
					final double mean=Double.parseDouble(split[2]);
					final double sd=Double.parseDouble(split[3]);
					if(!Double.isFinite(mean) || !Double.isFinite(sd) || sd<=0){
						throw new IOException("Invalid R4 normalizer moments in "+path+" row "+rows);
					}
					meanList.add(mean);
					sdList.add(sd);
					if(requireFp32Multipliers){
						if(split.length<6){throw new IOException("Invalid clean R4 FP32 normalizer row: "+line);}
						final float fp32Mean=Float.parseFloat(split[4]);
						final float fp32Multiplier=Float.parseFloat(split[5]);
						if(!Float.isFinite(fp32Mean) || !Float.isFinite(fp32Multiplier) || fp32Multiplier<=0){
							throw new IOException("Invalid clean R4 FP32 normalizer moments in "+path+" row "+rows);
						}
						fp32MeanList.add(fp32Mean);
						fp32MultiplierList.add(fp32Multiplier);
					}
					rows++;
				}
			}
			if(rows!=width && !(width==1225 && rows==34)){
				throw new IOException("Expected "+width+" R4 normalizer rows, or 34 compact slot rows, in "+
					path+", found "+rows);
			}
			final double[] means=new double[rows], sds=new double[rows];
			for(int i=0; i<rows; i++){means[i]=meanList.get(i); sds[i]=sdList.get(i);}
			if(!requireFp32Multipliers){return new Normalizer(means, sds, null, null);}
			final float[] fp32Means=new float[rows], fp32Multipliers=new float[rows];
			for(int i=0; i<rows; i++){
				fp32Means[i]=fp32MeanList.get(i);
				fp32Multipliers[i]=fp32MultiplierList.get(i);
			}
			return new Normalizer(means, sds, fp32Means, fp32Multipliers);
		}
		
		float normalized(final int index, final double value, final boolean present){
			if(!present){return 0;}
			final int i=normalizerIndex(index);
			return (float)Tools.mid(-10.0, 10.0, (value-means[i])/sds[i]);
		}

		private int normalizerIndex(final int inputIndex){
			if(means.length!=34){return inputIndex;}
			if(inputIndex==1224){return 33;}
			final int slotFeature=inputIndex%SLOT_WIDTH;
			if(slotFeature==0){
				throw new IllegalArgumentException("Literal R4 slot-valid bits are not normalized");
			}
			return slotFeature-1;
		}

		void normalizeInPlace(final float[] values){
			if(values.length!=means.length){
				throw new IllegalArgumentException("Dense R4 vector length differs from normalizer width: "+
					values.length+" vs "+means.length);
			}
			for(int i=0; i<values.length; i++){values[i]=normalized(i, values[i], true);}
		}

		void normalizeInPlaceFp32Unclipped(final float[] values){
			if(values.length!=means.length){
				throw new IllegalArgumentException("Dense R4 vector length differs from normalizer width: "+
					values.length+" vs "+means.length);
			}
			if(fp32Multipliers==null){
				throw new IllegalStateException("Clean R4 checkpoint multipliers are absent");
			}
			for(int i=0; i<values.length; i++){values[i]=(values[i]-fp32Means[i])*fp32Multipliers[i];}
		}
		
		private final double[] means, sds;
		private final float[] fp32Means, fp32Multipliers;
	}
	
	private static void insertionSortByNative(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
			final int[] ranks){
		final int[] order=new int[events.size()];
		for(int i=0; i<order.length; i++){order[i]=i;}
		for(int i=1; i<order.length; i++){
			final int x=order[i];
			int j=i-1;
			while(j>=0 && events.get(order[j]).nativeScore<events.get(x).nativeScore){
				order[j+1]=order[j];
				j--;
			}
			order[j+1]=x;
		}
		for(int i=0; i<order.length; i++){ranks[order[i]]=i;}
	}
	
	private static void insertionSortByCoding(final ArrayList<GeneCaller.HeadStartCandidateEvent> events,
			final int[] order, final int[] ranks){
		for(int i=1; i<order.length; i++){
			final int x=order[i];
			int j=i-1;
			while(j>=0 && events.get(order[j]).candidateAaLength<
					events.get(x).candidateAaLength){
				order[j+1]=order[j];
				j--;
			}
			order[j+1]=x;
		}
		for(int i=0; i<order.length; i++){ranks[order[i]]=i;}
	}
	
	private final Mode mode;
	private final Arm arm;
	private final Packer packer;
	private final R4BStartResources bResources;
	private final CellNet template;
	private final CellNet[] tierTemplates;
	private final R4LogTierFeatures.Normalizer geometry;
	private final Normalizer normalizer;
	private final Profile profile;
	
	private static final int SLOT_COUNT=36, SLOT_WIDTH=34;
	private static final int[] TIERS={4,8,12,16,24,36};
	private static final double RANK_B=1.22, RANK_Y=2.03, RANK_Z=1.37, RANK_K=0.82;
	private static final int[] LOG_FIELDS={0, 7, 16, 25, 26, 28, 29};
	private static final int[] ADJACENT_ALWAYS={1, 2, 3, 4, 5, 6, 10};
	private static final int[] MASKED={16, 15, 20, 17, 21, 18, 22, 19, 23, 14,
		24, 14, 25, 14, 26, 14, 28, 27, 29, 27, 31, 30, 32, 14};
}
