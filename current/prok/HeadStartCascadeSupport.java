package prok;

import java.util.ArrayList;
import java.util.concurrent.atomic.AtomicBoolean;

import dna.GeneticCode;
import map.LongHashMap;
import prot.Blosum62;
import prot.HbmPositionModel;
import prot.FamilyAssignment;
import prot.FamilyAlignmentMetric;
import prot.FamilyAlignmentScoring;
import prot.FamilyTailCascade;
import prot.ProteinSequence;
import prot.cluster.TailAlignmentDecision;
import prot.cluster.TailAlignmentGate;
import stream.Read;

/**
 * Shared classifier and per-contig fixed-length start evidence.
 * The cache keys decisions by genomic start and strand. Optional alignment
 * diagnostics can enrich a cached winner while retaining its assignment.
 * Each ordinary biological start is classified at most once per contig.
 * Classifier workers and diagnostic scorers are local to each thread.
 *
 * @author Yelan
 */
public final class HeadStartCascadeSupport{

	/*--------------------------------------------------------------*/
	/*----------------             Init             ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Binds the classifier and fixed query width for this HEADS package.
	 * @param classifier Loaded left-pinned classifier
	 * @param queryLength_ Query length in amino acids
	 */
	public HeadStartCascadeSupport(final FamilyTailCascade.LoadedClassifier classifier,
			final int queryLength_){
		if(classifier==null){throw new IllegalArgumentException("HEADS requires a loaded classifier");}
		checkQueryLength(queryLength_);
		if(!FamilyAlignmentMetric.Mode.PIN_LEFT_TRIM_RIGHT_ALIGNED_QUERY.label.equals(
				classifier.alignmentModeName())){
			throw new IllegalArgumentException("HEADS requires a left-pinned fixed-length classifier");
		}
		this.classifier=classifier;
		queryLength=queryLength_;
		decider=classifier.sharedAssignment() ? new Decider(){
			@Override
			public Assignment assign(final String contig, final int startLeft, final int strand,
					final byte[] raw, final double gc, final boolean diagnostics){
				final FamilyTailCascade.Worker w=worker.get();
				if(!diagnostics){return new Assignment(w.assign(contig, raw, true, gc));}
				final FamilyAssignment.Result r=result.get();
				return new Assignment(w.assignSharedAssignment(contig, raw, true, gc, r),
					w.summarizeSharedMeasurements(r));
			}
			final ThreadLocal<FamilyTailCascade.Worker> worker=
				ThreadLocal.withInitial(()->classifier.newWorker());
			final ThreadLocal<FamilyAssignment.Result> result=
				ThreadLocal.withInitial(()->new FamilyAssignment.Result(false, true, false, true));
		} : new Decider(){
			@Override
			public Assignment assign(final String contig, final int startLeft, final int strand,
					final byte[] raw, final double gc, final boolean diagnostics){
				return new Assignment(worker.get().assign(contig, raw, true, gc));
			}
			final ThreadLocal<FamilyTailCascade.Worker> worker=
				ThreadLocal.withInitial(()->classifier.newWorker());
		};
		leftFree=classifier.alignmentScoring().kind==FamilyAlignmentScoring.Kind.PODSUM ?
			ThreadLocal.withInitial(()->new LeftFreeAlignment(classifier)) : null;
		freeEnd=leftFree==null ? null : ThreadLocal.withInitial(()->new FreeEndAlignment(classifier));
	}

	HeadStartCascadeSupport(final Decider decider_, final int queryLength_){
		if(decider_==null){throw new IllegalArgumentException("HEADS requires an assignment decider");}
		checkQueryLength(queryLength_);
		classifier=null;
		queryLength=queryLength_;
		decider=decider_;
		leftFree=null;
		freeEnd=null;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Methods           ----------------*/
	/*--------------------------------------------------------------*/

	public int queryLength(){return queryLength;}

	/** Prepare a replayable private contig with no precomputed starts. */
	public Replay prepareReplay(final Read input, final GeneticCode code){
		if(input==null || input.bases==null || input.id==null || code==null){
			throw new IllegalArgumentException("HEADS replay requires a named nucleotide contig and explicit code");
		}
		final Read copy=new Read(input.bases.clone(), null, input.id, input.numericID, false);
		return replay(copy, code, null);
	}

	/** Creates a HEADS replay from the contig and genetic code bound to a TAILS replay. */
	public Replay prepareReplay(final StopTailCascadeSupport.Replay tailReplay){
		if(tailReplay==null){throw new IllegalArgumentException("HEADS replay requires stop-tail replay evidence");}
		return replay(tailReplay.copyInput(), tailReplay.evidence.code, tailReplay);
	}

	private Replay replay(final Read copy, final GeneticCode code,
			final StopTailCascadeSupport.Replay tailSource){
		return new Replay(this, copy, evidence(copy.id, copy.bases.length, code), tailSource);
	}

	ContigEvidence evidence(final String contig, final int length, final GeneticCode code){
		if(contig==null || code==null || length<0){
			throw new IllegalArgumentException("HEADS evidence requires contig, length and code");
		}
		return new ContigEvidence(this, contig, length, code);
	}

	private Assignment assign(final String contig, final int startLeft, final int strand,
			final byte[] query, final double gc, final boolean diagnostics){
		return decider.assign(contig, startLeft, strand, query, gc, diagnostics);
	}

	/** Free-end observation requires the PODSUM token scorer. */
	boolean freeEndDiagnosticsEnabled(){return freeEnd!=null;}

	String[] familyIds(){
		if(classifier==null){throw new IllegalStateException("Synthetic HEADS support has no loaded family roster");}
		return familyIds(classifier);
	}

	static String[] familyIds(final FamilyTailCascade.LoadedClassifier classifier){
		final String[] ids=new String[classifier.familyCount()];
		for(int i=0; i<ids.length; i++){ids[i]=classifier.familyIdAt(i);}
		return ids;
	}

	private static void checkQueryLength(final int queryLength){
		if(queryLength<1 || queryLength>Integer.MAX_VALUE/3){
			throw new IllegalArgumentException("HEADS requires a positive fixed query length");
		}
	}

	/** Start identity in forward-genomic coordinates; packs the leftmost genomic coordinate with its strand. */
	static long startKey(final int startLeft, final int strand){return ((long)startLeft<<1)|strand;}

	private final FamilyTailCascade.LoadedClassifier classifier;

	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/

	/** A single copied contig and its lazily filled start decisions, reused sequentially. */
	public static final class Replay{
		private Replay(final HeadStartCascadeSupport owner_, final Read input_,
				final ContigEvidence evidence_, final StopTailCascadeSupport.Replay tailSource_){
			owner=owner_;
			input=input_;
			evidence=evidence_;
			tailSource=tailSource_;
		}
		public ArrayList<Orf> call(final GeneCaller caller, final GeneModel model,
				final StopTailCascadeSupport.Replay tailReplay){
			if(caller==null || model==null){throw new IllegalArgumentException("HEADS replay requires a caller and PGM");}
			if(tailReplay!=null && tailReplay!=tailSource){
				throw new IllegalArgumentException("HEADS and stop-tail replay evidence must come from the same replay");
			}
			if(!inUse.compareAndSet(false, true)){
				throw new IllegalStateException("A HEADS contig cannot be replayed concurrently");
			}
			try{return caller.callGenesWithPreparedEvidence(input, model, tailReplay, this);}
			finally{inUse.set(false);}
		}
		/** Returns the number of distinct start keys classified in this replay. */
		public int queryCount(){return evidence.size();}

		/** Returns the number of classified starts that received an assignment. */
		public int acceptedCount(){return evidence.accepted();}
		public ContigEvidence evidence(){return evidence;}
		final HeadStartCascadeSupport owner;
		final ContigEvidence evidence;
		private final StopTailCascadeSupport.Replay tailSource;
		private final Read input;
		private final AtomicBoolean inUse=new AtomicBoolean();
	}

	public static final class ContigEvidence{
		private ContigEvidence(final HeadStartCascadeSupport owner_, final String contig_,
				final int length_, final GeneticCode code_){
			owner=owner_;
			contig=contig_;
			length=length_;
			code=code_;
		}
		/** Null means this valid start has not yet been classified on this contig. */
		synchronized Assignment cachedAtStart(final int startLeft, final int strand){
			checkStart(startLeft, strand);
			final int old=index.get(startKey(startLeft, strand));
			return old>=0 ? assignments.get(old) : null;
		}
		/** Null means this candidate cannot emit an ordinary fixed-length HEADS query. */
		synchronized Assignment atStart(final int startLeft, final int strand, final byte[] query,
				final double gc, final boolean measureLeftFree){
			return atStart(startLeft, strand, query, gc, measureLeftFree, false);
		}
		/** Classifies a new start or enriches only its cached pinned winner; observers never reclassify a start. */
		synchronized Assignment atStart(final int startLeft, final int strand, final byte[] query,
				final double gc, final boolean measureLeftFree, final boolean measureFreeEnd){
			return atStart(startLeft, strand, query, gc, measureLeftFree, measureFreeEnd, null);
		}
		/** Count only actual free-end work; cached measurements never inflate alignment cost. */
		synchronized Assignment atStart(final int startLeft, final int strand, final byte[] query,
				final double gc, final boolean measureLeftFree, final boolean measureFreeEnd,
				final R4StartChooser.Worker metrics){
			if(query==null){return null;}
			checkStart(startLeft, strand);
			if(query.length!=owner.queryLength || !Double.isFinite(gc) || gc<0 || gc>1){
				throw new IllegalArgumentException("HEADS evidence requires a strand0/1 fixed-length start on the contig");
			}
			final long key=startKey(startLeft, strand);
			final int old=index.get(key);
			final Assignment assignment=old>=0 ? assignments.get(old) :
				owner.assign(contig, startLeft, strand, query, gc, measureLeftFree);
			// Cached ordinary assignments can be enriched with left-free metrics, but not a later
			// exhaustive shared-assignment summary; summary availability follows the first query.
			if(measureLeftFree && assignment.needsLeftFreeDiagnostics() && owner.leftFree!=null){
				owner.leftFree.get().measure(assignment, contig, query);
			}
			if(measureFreeEnd && assignment.needsFreeEndDiagnostics()){
				if(owner.freeEnd==null){
					throw new IllegalStateException("Free-end HEADS diagnostics require PODSUM scoring");
				}
				final long start=metrics==null ? 0 : System.nanoTime();
				owner.freeEnd.get().measure(assignment, contig, query);
				if(metrics!=null){metrics.recordFreeEnd(System.nanoTime()-start);}
			}
			if(old>=0){return assignment;}
			index.put(key, assignments.size());
			assignments.add(assignment);
			if(assignment.assigned()){accepted++;}
			return assignment;
		}
		private void checkStart(final int startLeft, final int strand){
			if(strand<0 || strand>1 || startLeft<0 || startLeft+3>length){
				throw new IllegalArgumentException("HEADS evidence requires a strand0/1 fixed-length start on the contig");
			}
		}
		public synchronized int size(){return assignments.size();}
		public synchronized int accepted(){return accepted;}
		boolean leftFreeDiagnosticsEnabled(){return owner.leftFree!=null;}
		public final String contig;
		public final int length;
		public final GeneticCode code;
		private int accepted;
		private final HeadStartCascadeSupport owner;
		private final LongHashMap index=new LongHashMap(16);
		private final ArrayList<Assignment> assignments=new ArrayList<Assignment>();
	}

	public static final class Assignment{
		Assignment(final String familyId_, final String terminal_, final float rawBonus_){
			familyId=familyId_;
			terminal=terminal_;
			rawBonus=rawBonus_;
			evidence=null;
			summary=null;
		}
		private Assignment(final FamilyTailCascade.Assignment delegate){
			this(delegate, null);
		}
		private Assignment(final FamilyTailCascade.Assignment delegate,
				final FamilyTailCascade.SharedMeasurementSummary summary_){
			familyId=delegate.assigned() ? delegate.familyId : null;
			terminal=delegate.terminal;
			rawBonus=0;
			evidence=delegate;
			summary=summary_;
		}
		public boolean assigned(){return familyId!=null;}
		public float bonus(final float scale){
			return evidence==null ? rawBonus*scale : evidence.stopBonus(scale, false);
		}
		int liveFamilyOrdinal(){return evidence==null ? -1 : evidence.liveFamilyOrdinal;}
		long familyMembers(){return evidence==null ? -1 : evidence.familyMembers;}
		float identity(){return evidence==null ? 0 : evidence.identity;}
		float blosum(){return evidence==null ? 0 : evidence.blosum;}
		boolean identityMeasured(){return evidence!=null && evidence.identityMeasured;}
		boolean blosumMeasured(){return evidence!=null && evidence.blosumMeasured;}
		boolean alignmentMarginMeasured(){return evidence!=null && evidence.alignmentMarginMeasured;}
		double alignmentMargin(){return evidence==null ? 0 : evidence.alignmentMargin;}
		boolean informationMeasured(){return evidence!=null && evidence.informationMeasured;}
		double informationRatio(){return evidence==null ? 0 : evidence.informationRatio;}
		int rawScore(){return evidence==null ? 0 : evidence.rawScore;}
		int denominatorSelf(){return evidence==null ? 0 : evidence.denominatorSelf;}
		int querySpan(){return evidence==null ? 0 : evidence.querySpan;}
		int referenceSpan(){return evidence==null ? 0 : evidence.referenceSpan;}
		boolean leftFreeGeometryAvailable(){return leftFreeGeometryAvailable;}
		boolean leftFreeScoreGainAvailable(){return leftFreeScoreGainAvailable;}
		int leftFreeQuerySkipped(){return leftFreeQuerySkipped;}
		int leftFreeFamilySkipped(){return leftFreeFamilySkipped;}
		long leftFreeRawScoreGain(){return leftFreeRawScoreGain;}
		boolean needsLeftFreeDiagnostics(){return assigned() && !leftFreeMeasured;}
		void measureLeftFree(final TailAlignmentDecision decision){
			leftFreeMeasurements++;
			leftFreeMeasured=true;
			if(decision==null || decision.queryStart<0 || decision.referenceStart<0 ||
					decision.columns<1){return;}
			leftFreeGeometryAvailable=true;
			leftFreeQuerySkipped=decision.queryStart;
			leftFreeFamilySkipped=decision.referenceStart;
			if(alignmentMarginMeasured()){
				leftFreeScoreGainAvailable=true;
				//TODO: Possible bug - retained R4 nets were trained on this unit mix:
				//decision.score is fixed-point64 while rawScore() is matrix units.
				leftFreeRawScoreGain=decision.score-(long)rawScore();
			}
		}
		/** Only an alignment-measured passing winner has a comparable pinned score. */
		boolean needsFreeEndDiagnostics(){
			return assigned() && alignmentMarginMeasured() && !freeEndAttempted;
		}
		boolean freeEndMeasured(){return freeEndMeasured;}
		int freeEndStartOffset(){return freeEndFamilyLeft-freeEndQueryLeft;}
		int freeEndQueryLeft(){return freeEndQueryLeft;}
		int freeEndQueryRight(){return freeEndQueryRight;}
		int freeEndFamilyLeft(){return freeEndFamilyLeft;}
		int freeEndFamilyRight(){return freeEndFamilyRight;}
		int freeEndRawScore(){return freeEndRawScore;}
		int freeEndSelfScore(){return freeEndSelfScore;}
		double freeEndRatio(){return freeEndRatio;}
		long freeEndRawScoreGain(){return freeEndRawScoreGain;}

		/** Copy residue bounds and convert fixed64 scores; failed gates do not discard a valid trace. */
		void measureFreeEnd(final TailAlignmentDecision decision, final int queryLength,
				final int familyLength){
			assert(needsFreeEndDiagnostics()) :
				"Free-end observation must enrich a measured pinned winner once, without changing assignment";
			freeEndAttempted=true;
			freeEndMeasurements++;
			if(decision==null || decision.queryStart<0 || decision.referenceStart<0 ||
					decision.columns<1 || !decision.scoreRatioAvailable){return;}
			assert(decision.queryEnd>=decision.queryStart && decision.queryEnd<queryLength &&
				decision.referenceEnd>=decision.referenceStart && decision.referenceEnd<familyLength) :
				"TailAlignmentDecision uses inclusive residue bounds; overhangs must stay within both inputs";
			assert(decision.score%HbmPositionModel.SCALE==0 &&
				decision.denominatorSelfScore%HbmPositionModel.SCALE==0) :
				"PODSUM fixed64 scores must convert exactly to pinned matrix units before computing gain";
			assert(Double.isFinite(decision.scoreRatio)) :
				"An available free-end self-score ratio must be finite for numeric observer output";
			freeEndQueryLeft=decision.queryStart;
			freeEndQueryRight=queryLength-1-decision.queryEnd;
			freeEndFamilyLeft=decision.referenceStart;
			freeEndFamilyRight=familyLength-1-decision.referenceEnd;
			freeEndRawScore=decision.score/HbmPositionModel.SCALE;
			freeEndSelfScore=decision.denominatorSelfScore/HbmPositionModel.SCALE;
			freeEndRatio=decision.scoreRatio;
			freeEndRawScoreGain=(long)freeEndRawScore-rawScore();
			freeEndMeasured=true;
		}

		boolean shortcutAccepted(){
			return evidence!=null && evidence.assigned() && !evidence.alignmentMarginMeasured &&
				("ddl_accept".equals(evidence.terminal) || "cosine_accept".equals(evidence.terminal));
		}
		boolean bestMeasuredAvailable(){return summary!=null && summary.bestMeasured!=null;}
		String bestMeasuredFamilyId(){return bestMeasuredAvailable() ? summary.bestMeasured.familyId : null;}
		int bestMeasuredLiveFamilyOrdinal(){
			return bestMeasuredAvailable() ? summary.bestMeasured.liveFamilyOrdinal : -1;
		}
		float bestMeasuredIdentity(){return bestMeasuredAvailable() ? (float)summary.bestMeasured.identity : 0;}
		float bestMeasuredBlosum(){return bestMeasuredAvailable() ? (float)summary.bestMeasured.blosum : 0;}
		int bestMeasuredRawScore(){return bestMeasuredAvailable() ? summary.bestMeasured.rawScore : 0;}
		int bestMeasuredAlignmentCallsThrough(){
			return bestMeasuredAvailable() ? summary.bestMeasured.alignmentCallsThrough : 0;
		}
		double bestMeasuredActiveMargin(){
			return bestMeasuredAvailable() ? summary.bestMeasured.activeMargin : 0;
		}
		double bestMeasuredActiveShortfall(){
			return bestMeasuredAvailable() ? summary.bestMeasured.activeShortfall : 0;
		}
		double bestMeasuredBaseMargin(){return bestMeasuredAvailable() ? summary.bestMeasured.baseMargin : 0;}
		double bestMeasuredBaseShortfall(){return bestMeasuredAvailable() ? summary.bestMeasured.baseShortfall : 0;}
		boolean bestMeasuredM90GateAvailable(){
			return bestMeasuredAvailable() && summary.bestMeasured.m90GateAvailable;
		}
		double bestMeasuredM90Margin(){return bestMeasuredM90GateAvailable() ? summary.bestMeasured.m90Margin : 0;}
		double bestMeasuredM90Shortfall(){return bestMeasuredM90GateAvailable() ? summary.bestMeasured.m90Shortfall : 0;}
		boolean runnerUpMeasuredAvailable(){return summary!=null && summary.runnerUpMeasured!=null;}
		String runnerUpMeasuredFamilyId(){
			return runnerUpMeasuredAvailable() ? summary.runnerUpMeasured.familyId : null;
		}
		int runnerUpMeasuredLiveFamilyOrdinal(){
			return runnerUpMeasuredAvailable() ? summary.runnerUpMeasured.liveFamilyOrdinal : -1;
		}
		float runnerUpMeasuredIdentity(){
			return runnerUpMeasuredAvailable() ? (float)summary.runnerUpMeasured.identity : 0;
		}
		float runnerUpMeasuredBlosum(){
			return runnerUpMeasuredAvailable() ? (float)summary.runnerUpMeasured.blosum : 0;
		}
		int runnerUpMeasuredRawScore(){
			return runnerUpMeasuredAvailable() ? summary.runnerUpMeasured.rawScore : 0;
		}
		int runnerUpMeasuredAlignmentCallsThrough(){
			return runnerUpMeasuredAvailable() ? summary.runnerUpMeasured.alignmentCallsThrough : 0;
		}
		double runnerUpMeasuredActiveMargin(){
			return runnerUpMeasuredAvailable() ? summary.runnerUpMeasured.activeMargin : 0;
		}
		double runnerUpMeasuredActiveShortfall(){
			return runnerUpMeasuredAvailable() ? summary.runnerUpMeasured.activeShortfall : 0;
		}
		double runnerUpMeasuredBaseMargin(){return runnerUpMeasuredAvailable() ? summary.runnerUpMeasured.baseMargin : 0;}
		double runnerUpMeasuredBaseShortfall(){return runnerUpMeasuredAvailable() ? summary.runnerUpMeasured.baseShortfall : 0;}
		boolean runnerUpMeasuredM90GateAvailable(){
			return runnerUpMeasuredAvailable() && summary.runnerUpMeasured.m90GateAvailable;
		}
		double runnerUpMeasuredM90Margin(){return runnerUpMeasuredM90GateAvailable() ? summary.runnerUpMeasured.m90Margin : 0;}
		double runnerUpMeasuredM90Shortfall(){return runnerUpMeasuredM90GateAvailable() ? summary.runnerUpMeasured.m90Shortfall : 0;}
		public final String familyId, terminal;
		private final FamilyTailCascade.Assignment evidence;
		private final FamilyTailCascade.SharedMeasurementSummary summary;
		private final float rawBonus;
		private int leftFreeMeasurements;
		private boolean leftFreeMeasured, leftFreeGeometryAvailable, leftFreeScoreGainAvailable;
		private int leftFreeQuerySkipped, leftFreeFamilySkipped;
		private long leftFreeRawScoreGain;
		private boolean freeEndAttempted, freeEndMeasured;
		private int freeEndMeasurements;
		private int freeEndQueryLeft, freeEndQueryRight, freeEndFamilyLeft, freeEndFamilyRight;
		private int freeEndRawScore, freeEndSelfScore;
		private double freeEndRatio;
		private long freeEndRawScoreGain;
	}

	private static final class LeftFreeAlignment{
		LeftFreeAlignment(final FamilyTailCascade.LoadedClassifier classifier_){classifier=classifier_;}
		void measure(final Assignment assignment, final String contig, final byte[] query){
			final int family=assignment.liveFamilyOrdinal();
			if(family<0){return;}
			final byte[] encodedQuery=new ProteinSequence(contig, query).enc;
			final byte[] reference=classifier.familyConsensusAt(family).enc;
			final int minSpan=classifier.alignmentMinimumSpan();
			final int minPaired=classifier.alignmentMinimumPaired();
			final int needed=Math.max(Math.max(query.length, reference.length), Math.max(minSpan, minPaired+1));
			if(gate==null || gate.maxLength<needed){
				gate=TailAlignmentGate.withScoring(TailAlignmentGate.Mode.PIN_LEFT_TRIM_RIGHT,
					TailAlignmentGate.Denominator.ALIGNED_QUERY, needed, minSpan, 0, 0, null,
					classifier.alignmentScoring(), minPaired);
				worker=gate.newWorker();
			}
			worker.resetConsensus(reference);
			assignment.measureLeftFree(gate.diagnoseLeftFreeTokens(encodedQuery, reference, worker));
		}
		private final FamilyTailCascade.LoadedClassifier classifier;
		private TailAlignmentGate gate;
		private TailAlignmentGate.Worker worker;
	}

	/** Thread-private scorer for one already selected family, with no additional family search. */
	private static final class FreeEndAlignment{
		FreeEndAlignment(final FamilyTailCascade.LoadedClassifier classifier_){
			classifier=classifier_;
		}

		/** Reuse the classifier's scoring and geometry, without applying a new acceptance policy. */
		void measure(final Assignment assignment, final String contig, final byte[] query){
			final int family=assignment.liveFamilyOrdinal();
			assert(family>=0 && family<classifier.familyCount()) :
				"A measured passing HEADS winner must identify its live consensus for diagnostic remeasurement";
			final byte[] encodedQuery=Blosum62.encode(query, contig);
			final byte[] reference=classifier.familyConsensusAt(family).enc;
			final int needed=Math.max(query.length, Math.max(reference.length,
				Math.max(classifier.alignmentMinimumSpan(), classifier.alignmentMinimumPaired()+1)));
			if(gate==null || gate.maxLength<needed){
				gate=TailAlignmentGate.withScoring(TailAlignmentGate.Mode.FREE_END_OVERHANG,
					TailAlignmentGate.Denominator.ALIGNED_QUERY, needed,
					classifier.alignmentMinimumSpan(), 0, 0, null,
					classifier.alignmentScoring(), classifier.alignmentMinimumPaired());
				worker=gate.newWorker();
			}
			worker.resetConsensus(reference);
			assignment.measureFreeEnd(gate.decide(encodedQuery, reference, worker),
				encodedQuery.length, reference.length);
		}

		private final FamilyTailCascade.LoadedClassifier classifier;
		private TailAlignmentGate gate;
		private TailAlignmentGate.Worker worker;
	}

	interface Decider{
		Assignment assign(String contig, int startLeft, int strand, byte[] raw, double gc, boolean diagnostics);
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	private final Decider decider;
	private final ThreadLocal<LeftFreeAlignment> leftFree;
	private final ThreadLocal<FreeEndAlignment> freeEnd;
	private final int queryLength;
}
