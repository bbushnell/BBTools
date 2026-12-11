package prot;

import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicLong;
import java.util.concurrent.atomic.AtomicReference;
import java.util.concurrent.locks.ReadWriteLock;
import java.util.concurrent.locks.ReentrantReadWriteLock;

import fileIO.FileFormat;
import fileIO.ReadWrite;
import fileIO.ByteStreamWriter;
import shared.KillSwitch;
import stream.Read;
import stream.Streamer;
import stream.StreamerFactory;
import structures.ListNum;
import structures.ByteBuilder;
import template.Accumulator;
import template.ThreadWaiter;

/** One bounded worker pool scores complete labeled panels through a loaded classifier.
 * Worker counts and optional calibration maxima are merged only after join.
 * @author Brian, Keqing, Fischl
 */
public final class FamilyPanelRunner implements Accumulator<FamilyPanelRunner.ProcessThread>{

	/** Resident evaluation with optional hit telemetry and frozen classifier gates.
	 * Copies the panel roster; descriptors are immutable. Input pins remain the caller's
	 * responsibility, as does protein-reader configuration (Shared.AMINO_IN=true),
	 * as for existing panel evaluation. No calibration updates occur. */
	public FamilyPanelRunner(FamilyTailCascade.LoadedClassifier classifier_, Panel[] panels_,
			int threads_, int inputThreads_, PrintStream outstream_, String label_, int minQueryAa_,
			int maxQueryAa_, boolean hitTelemetry_){
		this(classifier_,panels_==null ? null : panels_.clone(),threads_,inputThreads_,null,outstream_,label_,null,
			minQueryAa_,maxQueryAa_,false,false,hitTelemetry_);
	}

	/** Resident GC bindings are shared read-only; their roster is copied and verified each round.
	 * Explicit bindings may also accompany an ordinary classifier to measure baseline coverage. */
	public FamilyPanelRunner(FamilyTailCascade.LoadedClassifier classifier_, Panel[] panels_,
			int threads_, int inputThreads_, PrintStream outstream_, String label_, int minQueryAa_,
			int maxQueryAa_, boolean hitTelemetry_, FamilyQueryGc[] queryGc_){
		this(classifier_, panels_, threads_, inputThreads_, null, outstream_, label_, null,
			minQueryAa_, maxQueryAa_, false, false, hitTelemetry_, 1, queryGc_);
	}

	FamilyPanelRunner(FamilyTailCascade.LoadedClassifier classifier_,Panel[] panels_,int threads_,int inputThreads_,
			FamilyCalibrationUpdates updates_,PrintStream outstream_,String label_){
		this(classifier_, panels_, threads_, inputThreads_, updates_, outstream_, label_, null);
	}

	/** Optional length boundaries add compact counters, never additional sequence readers or scorers. */
	FamilyPanelRunner(FamilyTailCascade.LoadedClassifier classifier_, Panel[] panels_, int threads_, int inputThreads_,
			FamilyCalibrationUpdates updates_, PrintStream outstream_, String label_, int[] lengthEdges_){
		this(classifier_,panels_,threads_,inputThreads_,updates_,outstream_,label_,lengthEdges_,0,Integer.MAX_VALUE);
	}
	/** Query bounds validate the classifier's normalized length; they never select or crop input records. */
	FamilyPanelRunner(FamilyTailCascade.LoadedClassifier classifier_, Panel[] panels_,
			int threads_, int inputThreads_, FamilyCalibrationUpdates updates_, PrintStream outstream_,
			String label_, int[] lengthEdges_, int minQueryAa_, int maxQueryAa_){
		this(classifier_, panels_, threads_, inputThreads_, updates_, outstream_, label_, lengthEdges_,
			minQueryAa_, maxQueryAa_, false);
	}
	FamilyPanelRunner(FamilyTailCascade.LoadedClassifier classifier_, Panel[] panels_,
			int threads_, int inputThreads_, FamilyCalibrationUpdates updates_, PrintStream outstream_,
			String label_, int[] lengthEdges_, int minQueryAa_, int maxQueryAa_, boolean admissionReport_){
		this(classifier_, panels_, threads_, inputThreads_, updates_, outstream_, label_, lengthEdges_,
			minQueryAa_, maxQueryAa_, admissionReport_, false);
	}
	FamilyPanelRunner(FamilyTailCascade.LoadedClassifier classifier_, Panel[] panels_,
			int threads_, int inputThreads_, FamilyCalibrationUpdates updates_, PrintStream outstream_,
			String label_, int[] lengthEdges_, int minQueryAa_, int maxQueryAa_, boolean admissionReport_,
			boolean stageCpu_){
		this(classifier_, panels_, threads_, inputThreads_, updates_, outstream_, label_, lengthEdges_,
			minQueryAa_, maxQueryAa_, admissionReport_, stageCpu_, false);
	}
	FamilyPanelRunner(FamilyTailCascade.LoadedClassifier classifier_, Panel[] panels_,
			int threads_, int inputThreads_, FamilyCalibrationUpdates updates_, PrintStream outstream_,
			String label_, int[] lengthEdges_, int minQueryAa_, int maxQueryAa_, boolean admissionReport_,
			boolean stageCpu_, boolean hitTelemetry_){
		this(classifier_, panels_, threads_, inputThreads_, updates_, outstream_, label_, lengthEdges_,
			minQueryAa_, maxQueryAa_, admissionReport_, stageCpu_, hitTelemetry_, 1);
	}
	/** Calibrate against an explicit scaled view while retaining the immutable raw
	 * parent for update publication. Existing evaluation-only views are untouched
	 * by the default constructor path. */
	FamilyPanelRunner(FamilyTailCascade.LoadedClassifier classifier_, Panel[] panels_,
			int threads_, int inputThreads_, FamilyCalibrationUpdates updates_, PrintStream outstream_,
			String label_, int[] lengthEdges_, int minQueryAa_, int maxQueryAa_, boolean admissionReport_,
			boolean stageCpu_, boolean hitTelemetry_, double updateMarginScale_){
		this(classifier_, panels_, threads_, inputThreads_, updates_, outstream_, label_, lengthEdges_,
			minQueryAa_, maxQueryAa_, admissionReport_, stageCpu_, hitTelemetry_, updateMarginScale_, null);
	}
	/** The same immutable query bindings survive calibration rounds and margin views. */
	FamilyPanelRunner(FamilyTailCascade.LoadedClassifier classifier_, Panel[] panels_,
			int threads_, int inputThreads_, FamilyCalibrationUpdates updates_, PrintStream outstream_,
			String label_, int[] lengthEdges_, int minQueryAa_, int maxQueryAa_, boolean admissionReport_,
			boolean stageCpu_, boolean hitTelemetry_, double updateMarginScale_, FamilyQueryGc[] queryGc_){
		require(Double.isFinite(updateMarginScale_) && updateMarginScale_>0 && (updateMarginScale_==1 || updates_!=null),
			"A calibration margin requires a positive finite scale and raw-parent update accumulator");
		updateMarginScale=updateMarginScale_;
		require(minQueryAa_>=0 && maxQueryAa_>=minQueryAa_,"Panel query bounds must be nonnegative and ordered");
		minQueryAa=minQueryAa_;maxQueryAa=maxQueryAa_;
		require(classifier_!=null && classifier_.familyCount()>0 && panels_!=null && panels_.length>0,
			"Panel execution requires a loaded live classifier and nonempty panel roster");
		require(threads_>0 && inputThreads_>0 && outstream_!=null && label_!=null,
			"Panel execution needs positive worker counts and a progress destination");
		classifier=updateMarginScale==1 ? classifier_ : classifier_.withEvaluationMarginScale(updateMarginScale);
		panels=panels_.clone();threads=threads_;inputThreads=inputThreads_;
		updates=updates_;outstream=outstream_;label=label_;
		require(!hitTelemetry_ || updates==null,"Hit telemetry evaluates frozen gates without calibration updates");
		for(Panel panel:panels){require(panel!=null,"Panel descriptors must be nonnull");}
		queryGc=queryGc_==null ? null : queryGc_.clone();
		require(!classifier.usesFamilyGcPenalty() || queryGc!=null,
			"GC ranking requires explicit measured/neutral bindings for every panel");
		if(queryGc!=null){
			require(queryGc.length==panels.length,"Query GC and scoring panel rosters must have equal length");
			for(int p=0; p<panels.length; p++){
				require(queryGc[p]!=null,"Every scoring panel needs its explicit measured/neutral GC binding");
				queryGc[p].requirePanel(panels[p].path, panels[p].expectedQueries);
			}
		}
		require(updates==null || updates.boundTo(classifier_.config()),
			"Calibration maxima must belong to the exact classifier roster and acceptance policy being scored");
		counts=new PanelCounts[panels.length];
		for(int i=0;i<counts.length;i++){counts[i]=new PanelCounts(classifier.familyCount());}
		lengthEdges=lengthEdges_==null ? null : lengthEdges_.clone();
		if(lengthEdges!=null){
			require(lengthEdges.length>0, "Length reporting requires at least one boundary");
			for(int i=0; i<lengthEdges.length; i++){
				require(lengthEdges[i]>0 && (i==0 || lengthEdges[i]>lengthEdges[i-1]),
					"Length boundaries must increase strictly from a positive first boundary");
			}
		}
		lengthCounts=newLengthCounts();
		admissionReport=admissionReport_; stageCpu=stageCpu_;
		admissionCounts=newAdmissionCounts();
		hitTelemetry=hitTelemetry_;
		hitHistograms=newHitHistograms();
	}

	/** Creates one exact margin trial, optionally reusing a certified lower-margin set.
	 * Only frozen shared alignment-only policies are supported. The caller verifies
	 * original input metadata across the complete session; no sequence cache is written.
	 */
	public static FamilyPanelRunner marginTrial(final FamilyTailCascade.LoadedClassifier parent,
			final Panel[] panels,final int threads,final int inputThreads,final PrintStream out,
			final int minimum,final int maximum,final double scale,final MarginCapture lower){
		require(parent!=null && Double.isFinite(scale) && scale>=0,"A margin trial requires a finite absolute scale and frozen parent");
		final FamilyTailCascade.SearchConfig c=parent.config();
		requireCapturePolicy(parent);
		if(lower!=null){
			require(!lower.calibration && lower.parent==parent && lower.scale<=scale && lower.minimum==minimum && lower.maximum==maximum &&
				lower.panels.length==panels.length,"Replay must retain the same parent, query bounds and certified lower margin");
			for(int p=0;p<panels.length;p++){
				require(lower.panels[p]==panels[p],"Replay panel identity and original population cannot change");
			}
		}
		// Construct even for an empty survivor set: native nonfinite-gate guards still run.
		final FamilyTailCascade.LoadedClassifier view=parent.withEvaluationMarginScale(scale);
		if(lower!=null){
			for(int f=0;f<parent.familyCount();f++){
				final FamilyReference family=c.families[f];
				require(view.familyIdentityGateAt(f)>=FamilyTailCascade.evaluationGate(
					family.identityLower,family.identityUpper,c.identityFloor,lower.scale) &&
					view.familyBlosumGateAt(f)>=FamilyTailCascade.evaluationGate(
					family.blosumLower,family.blosumFinal,c.blosumFloor,lower.scale),
					"A certified reject cannot be omitted unless both actual native gates are nondecreasing");
			}
		}
		final FamilyPanelRunner runner=new FamilyPanelRunner(view,panels,
			threads,inputThreads,null,out,"Margin "+scale,null,minimum,maximum,true,false,false);
		runner.initializeCapture(parent,scale,lower);
		return runner;
	}

	/** One fitting round reuses only rejects certified by a joined earlier round.
	 * The first round streams every original record. Updates still observe the complete
	 * accepting set through the ordinary worker and publish only after its join. */
	static FamilyPanelRunner calibrationRound(final FamilyTailCascade.LoadedClassifier parent,
			final Panel[] panels,final int threads,final int inputThreads,final FamilyCalibrationUpdates updates,
			final PrintStream out,final String label,final int minimum,final int maximum,
			final double scale,final MarginCapture lower){
		requireCapturePolicy(parent);
		require(updates!=null && updates.boundTo(parent.config()),
			"Survivor fitting requires updates bound to this exact raw parent");
		for(Panel panel:panels){require(panel!=null && !panel.positive,"Only negative panels may guide calibration");}
		final FamilyPanelRunner runner=new FamilyPanelRunner(parent,panels,threads,inputThreads,updates,out,label,
			null,minimum,maximum,true,false,false,scale,null);
		if(lower!=null){
			require(lower.calibration && lower.scale==scale && lower.minimum==minimum && lower.maximum==maximum &&
				lower.panels.length==panels.length,"Calibration replay must preserve its margin, bounds and panel roster");
			for(int p=0;p<panels.length;p++){
				require(lower.panels[p]==panels[p],"Calibration replay cannot substitute an original panel");
			}
			requireCalibrationTransition(lower.parent,parent,lower.view,runner.classifier);
		}
		runner.initializeCapture(parent,scale,lower);
		return runner;
	}

	/** Both capture users require a fixed exhaustive shortlist and alignment-only acceptance. */
	private static void requireCapturePolicy(final FamilyTailCascade.LoadedClassifier parent){
		require(parent!=null,"A survivor capture requires a loaded classifier");
		final FamilyTailCascade.SearchConfig c=parent.config();
		require(c.sharedAssignment && parent.hasAlignmentOnlyAcceptance() && c.margins==null &&
			c.ddlAccept>c.width*(c.assignmentMemberWeight+c.assignmentConsensusWeight) &&
			!c.union && c.truth==null && !c.candidateOnly && !c.floorAudit &&
			c.familyGcPenalty==null && c.lengthPolicy==null && c.lengthRanking==null &&
			c.hitFloors==null && c.familyAdmission==null && !c.lengthScaledShortAdmission &&
			c.heuristicRanking!=null && c.heuristicRanking.armName().equals("hitfourth_h020_c150") &&
			c.inverseRarityRanking==null && c.scalarBounds!=null && c.combinedSpectra!=null &&
			c.cosineMode==FamilyTailCascade.CosineMode.RANKING && c.features==FamilyTailCascade.RankingFeatures.COMBINED25 &&
			c.identityLowerReduction==0 && c.identityFloor>=0 && c.blosumFloor>=0 &&
			!c.index.usesPruning() && !c.index.usesDirectCompletion(),
			"Survivor replay requires an unscaled exhaustive shared alignment-only parent without GC, learned admission or diagnostic views");
	}

	/** Identity checks retain ranking and availability; numeric monotonicity alone is insufficient.
	 * FamilyAssignment fixes its strict top set before availability filtering, never backfills,
	 * and uses unchanged lower gates plus these two upper gates for acceptance. */
	private static void requireCalibrationTransition(final FamilyTailCascade.LoadedClassifier before,
			final FamilyTailCascade.LoadedClassifier after,final FamilyTailCascade.LoadedClassifier oldView,
			final FamilyTailCascade.LoadedClassifier newView){
		final FamilyTailCascade.SearchConfig a=before.config(),b=after.config();
		require(a.index==b.index && a.consensusIndex==b.consensusIndex && a.overlayIndex==b.overlayIndex && a.geometry==b.geometry &&
			a.sumAdmission==b.sumAdmission &&
			a.blacklist==b.blacklist && a.alignmentMetric==b.alignmentMetric && a.heuristicRanking==b.heuristicRanking &&
			a.scalarBounds==b.scalarBounds && a.combinedSpectra==b.combinedSpectra && a.combinedNorms==b.combinedNorms &&
			a.memberScalarMeans==b.memberScalarMeans && a.top==b.top && a.ddlReject==b.ddlReject && a.ddlAccept==b.ddlAccept &&
			a.assignmentMemberWeight==b.assignmentMemberWeight && a.assignmentConsensusWeight==b.assignmentConsensusWeight &&
			a.assignmentDiagonalWeight==b.assignmentDiagonalWeight && a.consensusDiagonal==b.consensusDiagonal &&
			a.consensusGraded==b.consensusGraded && a.consensusDiagonalTolerance==b.consensusDiagonalTolerance &&
			a.scalarGates==b.scalarGates && a.identityFloor==b.identityFloor && a.blosumFloor==b.blosumFloor &&
			a.positionMode==b.positionMode && a.positional==b.positional && a.partitions==b.partitions &&
			a.overlap==b.overlap && a.k==b.k && a.seed==b.seed && a.width==b.width && a.families.length==b.families.length,
			"Certified calibration rejects require unchanged indexes, ranking, metric, scalars and shortlist policy");
		for(int f=0;f<a.families.length;f++){
			final FamilyReference x=a.families[f],y=b.families[f];
			require(x.id.equals(y.id) && x.rank==y.rank && x.members==y.members && x.residues==y.residues &&
				x.validWords==y.validWords && x.consensus==y.consensus && x.consensusRaw==y.consensusRaw &&
				x.ddl==y.ddl && x.spectrum==y.spectrum && x.scalarMask==y.scalarMask && x.scalarBounds==y.scalarBounds &&
				x.alignmentCalibration==y.alignmentCalibration && x.explicitAlignmentCalibration==y.explicitAlignmentCalibration &&
				x.cosineCalibration==y.cosineCalibration && x.explicitCosineCalibration==y.explicitCosineCalibration &&
				x.cosineLower==y.cosineLower && x.cosineAccept==y.cosineAccept &&
				x.identityLower==y.identityLower && x.blosumLower==y.blosumLower &&
				y.identityUpper>=x.identityUpper && y.blosumFinal>=x.blosumFinal &&
				newView.familyEffectiveIdentityLowerAt(f)==oldView.familyEffectiveIdentityLowerAt(f) &&
				newView.familyIdentityGateAt(f)>=oldView.familyIdentityGateAt(f) &&
				newView.familyBlosumGateAt(f)>=oldView.familyBlosumGateAt(f),
				"Certified calibration rejection lost its immutable model, availability or monotone gates at family "+f);
		}
	}

	/** Shared storage and worker path for frozen-margin trials and monotone fitting rounds. */
	private void initializeCapture(final FamilyTailCascade.LoadedClassifier parent,final double scale,
			final MarginCapture lower){
		assert(!started && captured==null) : "A capture must be initialized once before panel workers start";
		marginParent=parent;marginScale=scale;lowerCapture=lower;
		captured=new ArrayList<ArrayList<MarginQuery>>(panels.length);
		rejectedCounts=new PanelCounts[panels.length];
		rejectedAdmission=new long[panels.length][6];
		residentNext=new AtomicInteger[panels.length];
		for(int p=0;p<panels.length;p++){
			captured.add(new ArrayList<MarginQuery>());
			rejectedCounts[p]=new PanelCounts(parent.familyCount());
			residentNext[p]=new AtomicInteger();
		}
	}

	/** Immutable accepted records and aggregate certified rejects for one absolute scale. */
	public static final class MarginCapture{
		private MarginCapture(final FamilyPanelRunner runner,final MarginQuery[][] accepted_){
			parent=runner.marginParent;scale=runner.marginScale;panels=runner.panels.clone();
			view=runner.classifier;calibration=runner.updates!=null;
			minimum=runner.minQueryAa;maximum=runner.maxQueryAa;accepted=accepted_;
			rejected=runner.rejectedCounts;admission=runner.rejectedAdmission;
		}
		public int size(final int panel){return accepted[panel].length;}
		public MarginQuery query(final int panel,final int index){return accepted[panel][index];}
		public final double scale;
		private final FamilyTailCascade.LoadedClassifier parent;
		private final FamilyTailCascade.LoadedClassifier view;
		private final boolean calibration;
		private final Panel[] panels;
		private final int minimum,maximum;
		private final MarginQuery[][] accepted;
		private final PanelCounts[] rejected;
		private final long[][] admission;
	}

	/** One original record, identified by panel and input ordinal, plus its measured winner.
	 * Sequence storage is owned by the first capture and thereafter shared read-only.
	 */
	public static final class MarginQuery{
		private MarginQuery(final String id_,final byte[] raw_,final long ordinal_,final FamilyAssignment.Result result){
			id=id_;raw=raw_;ordinal=ordinal_;family=result.familyId;rank=result.winnerRank;
			identity=result.identity;ratio=result.ratio;rawScore=result.rawScore;selfScore=result.denominatorSelf;
			queryStart=result.queryStart;queryEnd=result.queryEnd;
			referenceStart=result.referenceStart;referenceEnd=result.referenceEnd;
		}
		public final String id;
		public final long ordinal;
		public final int family,rank,rawScore,selfScore;
		public final int queryStart,queryEnd,referenceStart,referenceEnd;
		public final double identity,ratio;
		private final byte[] raw;
	}

	/** Only completed native scoring can certify a reusable accepted set. */
	public MarginCapture marginCapture(){
		require(complete && completedCapture!=null && !completedCapture.calibration,"Accepted capture requires a completed margin trial");
		return completedCapture;
	}
	/** Only a joined calibration round can certify rejects for its next round. */
	MarginCapture calibrationCapture(){
		require(complete && completedCapture!=null && completedCapture.calibration,
			"Calibration capture requires a completed fitting round");
		return completedCapture;
	}
	/** Reporting needs the actual executed mode, not merely a requested option. */
	boolean usesCalibrationReplay(){return updates!=null && marginParent!=null;}
	/** Executed queries are distinct from original population and equivalent replay work. */
	public long actuallyScored(final int panel){completedPanel(panel);return actualCounts==null ? counts[panel].queries : actualCounts[panel].queries;}
	public long actuallyAligned(final int panel){completedPanel(panel);return actualCounts==null ? sharedAlignmentCalls(panel) : actualCounts[panel].sharedAlignmentCalls;}
	/** Terminal observations include explicitly certified omitted rejects in margin mode. */
	public long terminalQueries(final int panel,final String terminal){return completedPanel(panel).stages[stage(terminal)];}
	public long familyAccepts(final int panel,final int family){return completedPanel(panel).winners[family];}

	/** Distinguishes executed work from cached full-replay equivalents on every panel. */
	void appendMarginWork(final ByteBuilder out,final int trial,final double scale){
		require(complete && actualCounts!=null,"Margin work requires a completed captured trial");
		for(int p=0;p<panels.length;p++){
			final PanelCounts actual=actualCounts[p],equivalent=counts[p];
			actual.validateSharedWork(panels[p].name);
			out.append(trial).tab().appendSlow(scale).tab().append(panels[p].name).tab()
				.append(equivalent.queries).tab().append(equivalent.accepted).tab()
				.append(actual.queries).tab().append(equivalent.queries-actual.queries).tab()
				.append(actual.alignmentAttempts).tab().append(actual.alignmentUnavailable).tab()
				.append(actual.sharedAlignmentInputSkips).tab().append(actual.sharedAlignmentCalls).tab()
				.append(actual.alignmentFailures-actual.sharedAlignmentInputSkips).tab()
				.append(equivalent.sharedAlignmentCalls).nl();
		}
	}

	/** Fitting work separates executed scoring from the complete scientific population. */
	static ByteBuilder calibrationWorkHeader(){
		return new ByteBuilder("#bbgap_shared_alignment_work\tversion=2\n"+
			"evaluation\tpanel\tclass\toriginal_queries\tactual_scored_queries\tcertified_rejected_queries"+
			"\tactual_alignment_attempts\tactual_alignment_unavailable\tactual_alignment_input_skips"+
			"\tactual_alignment_calls\tactual_alignment_failed\tactual_alignment_measured"+
			"\tequivalent_full_replay_alignment_calls\n");
	}

	/** Never charges certified rejected-query work to the current round's actual counters. */
	void appendCalibrationWork(final ByteBuilder out,final int evaluation){
		require(complete && completedCapture!=null && completedCapture.calibration && actualCounts!=null &&
			out!=null && evaluation>0,"Survivor work requires a joined calibration capture");
		for(int p=0;p<panels.length;p++){
			final PanelCounts actual=actualCounts[p],equivalent=counts[p];
			actual.validateSharedWork(panels[p].name);
			final long failed=actual.alignmentFailures-actual.sharedAlignmentInputSkips;
			out.append(evaluation).tab().append(panels[p].name).append("\tnegative\t")
				.append(equivalent.queries).tab().append(actual.queries).tab()
				.append(equivalent.queries-actual.queries).tab().append(actual.alignmentAttempts).tab()
				.append(actual.alignmentUnavailable).tab().append(actual.sharedAlignmentInputSkips).tab()
				.append(actual.sharedAlignmentCalls).tab().append(failed).tab()
				.append(actual.sharedAlignmentCalls-failed).tab().append(equivalent.sharedAlignmentCalls).nl();
		}
	}

	/** Sorts retained records only; duplicate text IDs stay separate original records. */
	private void finishCapture(){
		final MarginQuery[][] accepted=new MarginQuery[panels.length][];
		for(int p=0;p<panels.length;p++){
			final ArrayList<MarginQuery> list=captured.get(p);
			Collections.sort(list,Comparator.comparingLong(q->q.ordinal));
			long previous=-1;
			for(MarginQuery q:list){
				require(q.ordinal>previous && q.ordinal<counts[p].queries,
					"Accepted records must retain unique original ordinals within the complete panel");
				previous=q.ordinal;
			}
			require(list.size()==counts[p].accepted && rejectedCounts[p].accepted==0 &&
				Math.addExact(rejectedCounts[p].queries,list.size())==counts[p].queries,
				"Accepted records and certified rejects must partition the original population");
			accepted[p]=list.toArray(new MarginQuery[0]);
		}
		completedCapture=new MarginCapture(this,accepted);
		captured=null;
	}

	/** The caller pins inputs and publishes output; this method only scores and reduces. */
	public void process(){
		require(!started,"A panel runner represents one evaluation; use a fresh runner for each round");started=true;
		verifyQueryGc();
		final Streamer[] inputs=new Streamer[panels.length];
		for(int i=0;i<inputs.length;i++){
			if(lowerCapture!=null){continue;}
			final FileFormat format=FileFormat.testInput(panels[i].path.toString(),FileFormat.FASTA,null,true,true);
			require(format.fasta() || format.fastq(),"Protein panels must be FASTA or FASTQ: "+panels[i].path);
			inputs[i]=StreamerFactory.makeStreamer(format,null,true,-1,false,true,inputThreads);
		}
		final ArrayList<ProcessThread> workers=new ArrayList<ProcessThread>(threads);
		for(int i=0;i<threads;i++){workers.add(new ProcessThread(i,inputs));}
		try{
			for(Streamer input:inputs){if(input!=null){input.start();}}
			if(!ThreadWaiter.startAndWait(workers,this)){errorState=true;}
		}catch(Throwable problem){
			problem.printStackTrace(outstream);
			KillSwitch.kill("Family panel execution could not start or join its scoring workers");
		}
		for(Streamer input:inputs){if(input!=null){errorState|=ReadWrite.closeStream(input);}}
		if(failure.get()!=null){
			throw new IllegalStateException("Family panel execution failed; no completed report is available",
				failure.get());
		}
		require(!errorState,"Family panel input or worker failed");
		long omitted=0;
		if(marginParent!=null){
			actualCounts=new PanelCounts[panels.length];
			for(int p=0;p<panels.length;p++){
				actualCounts[p]=new PanelCounts(classifier.familyCount());
				actualCounts[p].add(counts[p]);
				if(lowerCapture!=null){
					final PanelCounts certified=lowerCapture.rejected[p];
					omitted=Math.addExact(omitted,certified.queries);
					counts[p].add(certified);rejectedCounts[p].add(certified);
					mergeAdmission(admissionCounts[p][0],lowerCapture.admission[p]);
					mergeAdmission(rejectedAdmission[p],lowerCapture.admission[p]);
				}
			}
		}
		long total=0;
		for(int i=0;i<counts.length;i++){
			counts[i].validate(panels[i].name);total=Math.addExact(total,counts[i].queries);
			if(classifier.config().sharedAssignment){counts[i].validateSharedWork(panels[i].name);}
			if(queryGc!=null){
				final PanelCounts c=counts[i];
				require(Math.addExact(c.measuredGcQueries, c.neutralGcQueries)==c.queries &&
					Math.addExact(c.measuredGcAccepts, c.neutralGcAccepts)==c.accepted &&
					c.measuredGcAccepts<=c.measuredGcQueries && c.neutralGcAccepts<=c.neutralGcQueries,
					"GC coverage must partition every scored query and accepted winner");
			}
			require(panels[i].expectedQueries<0 || counts[i].queries==panels[i].expectedQueries,
				"Panel "+panels[i].name+" count differs from its declared population: "+
				counts[i].queries+" != "+panels[i].expectedQueries);
		}
		require(total==Math.addExact(progress.get(),omitted),
			"Panel totals must equal actual scored queries plus certified lower-margin rejections");
		validateLengths();
		validateHitHistograms();
		if(acceptingRanks!=null){
			for(int p=0;p<panels.length;p++){acceptingRanks[p].validate(counts[p].accepted);}
		}
		if(admissionCounts!=null){
			for(int p=0;p<panels.length;p++){
				require(admissionCounts[p][0][0]==counts[p].queries,
					"Admission callbacks must cover every panel query exactly once");
				require(admissionCounts[p][0][5]==counts[p].alignmentAttempts,"Admission and worker alignment attempts must agree");
				if(lengthEdges!=null){
					long queries=0,pool=0,dp=0;
					for(int b=1;b<admissionCounts[p].length;b++){
						queries=Math.addExact(queries,admissionCounts[p][b][0]);pool=Math.addExact(pool,admissionCounts[p][b][1]);
						dp=Math.addExact(dp,admissionCounts[p][b][5]);
					}
					require(queries==counts[p].queries && pool==admissionCounts[p][0][1] && dp==admissionCounts[p][0][5],
						"Admission length bins must partition all queries, candidate visits and DP attempts");
				}
			}
		}
		if(stageCpu){
			stageCpuCounts=new FamilyTailCascade.StageCpuCounts();
			for(ProcessThread worker:workers){stageCpuCounts.add(worker.stageCpuCountsT);}
		}
		verifyQueryGc();complete=true;
		if(marginParent!=null){finishCapture();}
		if(acceptedNegatives!=null){finishAcceptedNegatives();}
	}
	/** Metadata verification is outside workers; a changed input invalidates the entire round. */
	private void verifyQueryGc(){
		if(queryGc==null){return;}
		try{FamilyQueryGc.verifyAll(queryGc);}
		catch(java.io.IOException problem){
			throw new IllegalStateException("Could not verify retained query GC inputs", problem);
		}
	}
	/** Coverage requires explicit GC bindings, including for a coefficient-zero baseline. */
	public long gcQueries(int panel, boolean measured){
		final PanelCounts c=completedPanel(panel);require(queryGc!=null,"GC coverage was not requested for this evaluation");
		return measured ? c.measuredGcQueries : c.neutralGcQueries;
	}
	public long gcAccepts(int panel, boolean measured){
		final PanelCounts c=completedPanel(panel);require(queryGc!=null,"GC coverage was not requested for this evaluation");
		return measured ? c.measuredGcAccepts : c.neutralGcAccepts;
	}
	/** Small final coverage report; no per-query intermediate is emitted. */
	public void writeGcCoverage(Path path){
		require(complete && queryGc!=null,"GC coverage requires a completed explicitly bound evaluation");
		final ByteBuilder out=new ByteBuilder("panel\tclass\tgc_coverage\tqueries\taccepted\n");
		for(int p=0; p<panels.length; p++){
			for(int measured=1; measured>=0; measured--){
				out.append(panels[p].name).tab().append(panels[p].positive ? "positive" : "negative").tab()
					.append(measured==1 ? "measured" : "neutral").tab().append(gcQueries(p, measured==1))
					.tab().append(gcAccepts(p, measured==1)).nl();
			}
		}
		write(path, out);
	}

	/** Detached seven-bin winner rows, indexed by live family ordinal; bin6 means6+. */
	public long[] copyWinnerBins(final int panel){return completedHistogram(panel).copyWinnerBins();}
	/** Detached uncensored raw-hit rows for a negative panel, including derived zero bins. */
	public long[] copyRawBins(final int panel){return completedHistogram(panel).copyRawBins();}
	/** Complete original panel denominator, including certified rejects in margin mode.
	 * actuallyScored reports executed classifications when capture/replay is enabled. */
	public long completedQueries(final int panel){return completedPanel(panel).queries;}
	public long acceptedQueries(final int panel){return completedPanel(panel).accepted;}
	/** Candidate visits including unavailable calibration; equivalent full replay in margin mode. */
	public long dpAttempts(final int panel){return completedAdmission(panel)[5];}
	/** Historical attempts-minus-unavailable total, retained for existing report compatibility.
	 * Includes short-input visits; sharedAlignmentCalls supplies the exact shared-path DP count. */
	public long alignmentCalls(final int panel){
		final PanelCounts c=completedPanel(panel);
		return c.alignmentAttempts-c.alignmentUnavailable;
	}
	/** Exact shared-path DP count, or the equivalent full replay count in margin mode.
	 * actuallyAligned reports executed calls, excluding cached work. */
	public long sharedAlignmentCalls(final int panel){
		require(classifier.config().sharedAssignment,"Shared alignment work requires sharedassignment=t");
		return completedPanel(panel).sharedAlignmentCalls;
	}
	/** Exact shared-path candidate skips, not terminal-query counts. */
	public long sharedAlignmentInputSkips(final int panel){
		require(classifier.config().sharedAssignment,"Shared alignment work requires sharedassignment=t");
		return completedPanel(panel).sharedAlignmentInputSkips;
	}
	public long alignmentUnavailable(final int panel){return completedPanel(panel).alignmentUnavailable;}
	public long alignmentFailures(final int panel){return completedPanel(panel).alignmentFailures;}
	/** Sum of uncapped admitted family candidates across queries, not accepted-query count. */
	public long admittedCandidates(final int panel){return completedAdmission(panel)[1];}
	private long[] completedAdmission(final int panel){
		completedPanel(panel);
		require(admissionCounts!=null,"Candidate and DP work require admission capture enabled during this evaluation");
		return admissionCounts[panel][0];
	}

	/** Primitive payload of ALL retained histogram arrays during worker reduction.
	 * Each positive panel needs64F bytes (7F longs +2F ints); each negative needs120F
	 * (14F longs +2F ints). Multiply by workers+one aggregate, not by one active panel.
	 * Excludes preexisting counters/index/scratch, object/array headers and reference
	 * arrays. There are (workers+1)*panels collector objects and roster reference slots,
	 * with three primitive arrays per positive collector and four per negative one.
	 * Completion validation temporarily copies one7F-long row table at a time;
	 * each caller-held detached export adds another56F bytes plus its array header. */
	public long histogramPrimitiveBytes(){
		if(!hitTelemetry){return 0;}
		long perWorker=0;
		for(Panel panel:panels){
			perWorker=Math.addExact(perWorker,Math.multiplyExact((long)classifier.familyCount(),panel.positive ? 64L : 120L));
		}
		return Math.multiplyExact(perWorker,(long)threads+1);
	}
	private FamilyHitHistogram completedHistogram(final int panel){
		completedPanel(panel);
		require(hitHistograms!=null,"Hit telemetry requires capture enabled");
		return hitHistograms[panel];
	}
	private PanelCounts completedPanel(final int panel){
		require(complete,"Panel counts require a completed evaluation");
		require(panel>=0 && panel<panels.length,"Panel index is outside the evaluated roster");
		return counts[panel];
	}
	private FamilyHitHistogram[] newHitHistograms(){
		if(!hitTelemetry){return null;}
		final FamilyHitHistogram[] histograms=new FamilyHitHistogram[panels.length];
		for(int p=0;p<panels.length;p++){histograms[p]=new FamilyHitHistogram(classifier.familyCount(),!panels[p].positive);}
		return histograms;
	}
	private void validateHitHistograms(){
		if(hitHistograms==null){return;}
		for(int p=0;p<panels.length;p++){
			final FamilyHitHistogram histogram=hitHistograms[p];
			require(histogram.completedQueries()==counts[p].queries && histogram.acceptedQueries()==counts[p].accepted,
				"Hit telemetry denominators disagree with terminal observations");
			validateHitRows(histogram.copyWinnerBins(),p,false);
			if(!panels[p].positive){validateHitRows(histogram.copyRawBins(),p,true);}
		}
	}
	private void validateHitRows(final long[] bins,final int panel,final boolean raw){
		long winners=0;
		for(int f=0;f<classifier.familyCount();f++){
			long total=0;final int offset=f*FamilyHitHistogram.BINS;
			for(int b=0;b<FamilyHitHistogram.BINS;b++){
				require(bins[offset+b]>=0,"Hit telemetry cannot contain negative counts");
				total=Math.addExact(total,bins[offset+b]);
			}
			require(total==(raw ? counts[panel].queries : counts[panel].winners[f]),
				"Hit row does not conserve its raw-query or terminal-winner denominator");
			if(!raw){
				require(bins[offset]==0,"A terminal winner must have a positive raw hit count");
				winners=Math.addExact(winners,total);
			}
		}
		if(!raw){require(winners==counts[panel].accepted,"Winner bins do not conserve accepted queries");}
	}

	/** Untrimmed admitted-pool counts share the existing scoring pass and optional length bins. */
	void writeAdmission(Path path){
		require(complete && admissionCounts!=null,
			"Admission reporting requires a completed evaluation with telemetry enabled");
		final ByteBuilder out=new ByteBuilder(
			"panel\tclass\tscope\tlength_min_inclusive\tlength_max_exclusive\tqueries"+
			"\tadmitted_sum\tadmitted_per_query\tadmitted_max\tfloor_min\tfloor_max"+
			"\tdp_attempts_sum\tdp_attempts_per_query\n");
		for(int p=0;p<panels.length;p++){
			for(int b=0;b<admissionCounts[p].length;b++){
				final long[] row=admissionCounts[p][b];
				out.append(panels[p].name).tab().append(panels[p].positive ? "positive" : "negative")
					.tab().append(b==0 ? "all" : "length_bin").tab().append(b<=1 ? 0 : lengthEdges[b-2]).tab();
				if(b==0 || b==lengthEdges.length+1){out.append("NA");}else{out.append(lengthEdges[b-1]);}
				out.tab().append(row[0]).tab().append(row[1]).tab();
				if(row[0]==0){out.append("NA\tNA\tNA\tNA\t0\tNA\n");}
				else{out.appendSlow(row[1]/(double)row[0]).tab().append(row[2]).tab()
					.append(FamilyTailCascade.formatDdlFloor(row[3]*0.5)).tab()
					.append(FamilyTailCascade.formatDdlFloor(row[4]*0.5)).tab()
					.append(row[5]).tab().appendSlow(row[5]/(double)row[0]).nl();}
			}
		}
		write(path,out);
	}
	/** Optional terminal-rank telemetry reuses ordinary scoring, never full candidate tracing. */
	public void enableAcceptingRankStats(){
		require(!started && updates==null && acceptingRanks==null,
			"Accepting ranks require one fresh frozen evaluation, never calibration updates or repeated enablement");
		acceptingRanks=newAcceptingRankHistograms();
	}

	/** Capture the ordinary shared result, with no repeat search and no retained query rows. */
	public void enableDiagonalStats(){
		require(!started && updates==null && marginParent==null && diagonalStats==null &&
			classifier.config().sharedAssignment && (classifier.config().consensusRows!=null ||
			classifier.config().directConsensusRows!=null ||
			classifier.config().directConsensusLongRows!=null),
			"Diagonal statistics require a fresh ordinary shared row-scan evaluation without fitting or replay");
		diagonalStats=new FamilyDiagonalRankStats[panels.length];
		for(int p=0; p<panels.length; p++){diagonalStats[p]=new FamilyDiagonalRankStats();}
	}

	/** Final per-panel summaries preserve the existing count and distribution schemas as columns. */
	public void writeDiagonalStats(final Path summary, final Path distributions){
		require(complete && diagonalStats!=null,"Diagonal reports require a completed opt-in evaluation");
		final ByteBuilder sums=new ByteBuilder("#family_diagonal_summary\t1\npanel\tclass\tmetric\tvalue\n");
		final ByteBuilder dists=new ByteBuilder("#family_diagonal_distributions\t1\npanel\tclass\tmetric\tcount\tmin\tp1\tp5\tp10\tp25\tp50\tp90\tp95\tp99\tmax\tmean\n");
		final ByteBuilder rows=new ByteBuilder();
		for(int p=0; p<panels.length; p++){
			require(diagonalStats[p].queries()==counts[p].queries && diagonalStats[p].accepted()==counts[p].accepted,
				"Diagonal evidence must cover every ordinary panel query and final acceptance exactly once");
			rows.clear();diagonalStats[p].appendSummary(rows,false);
			appendPanelRows(sums,rows,panels[p],false);
			rows.clear();diagonalStats[p].appendDistributions(rows);
			appendPanelRows(dists,rows,panels[p],true);
		}
		write(summary,sums);write(distributions,dists);
	}

	/** Prefix completed aggregate rows only; no per-query string allocation enters the scoring path. */
	private static void appendPanelRows(final ByteBuilder out, final ByteBuilder rows, final Panel panel,
			final boolean skipHeader){
		assert(out!=null && rows!=null && panel!=null) : "Panel report rows require one validated panel label";
		boolean skip=skipHeader,first=true;
		for(byte value:rows.toBytes()){
			if(skip){if(value=='\n'){skip=false;}continue;}
			if(first){out.append(panel.name).tab().append(panel.positive ? "positive" : "negative").tab();first=false;}
			out.append((char)value);
			if(value=='\n'){first=true;}
		}
	}
	private AcceptingRankHistogram[] newAcceptingRankHistograms(){
		final int cap=Math.min(classifier.config().top,classifier.familyCount());
		final AcceptingRankHistogram[] result=new AcceptingRankHistogram[panels.length];
		for(int p=0;p<result.length;p++){result[p]=new AcceptingRankHistogram(cap);}
		return result;
	}
	/** Counts and quantiles cover ranked accepts only; shortcut accepts retain explicit NA. */
	public void writeAcceptingRanks(Path path){
		require(complete && acceptingRanks!=null,"Accepting ranks require a completed telemetry evaluation");
		final ByteBuilder out=new ByteBuilder("#family_accepting_rank_summary\t1\n"+
			"panel\tclass\tqueries\taccepted\tranked_accepts\tunranked_accepts\tmean\tmedian\trank1_fraction\tp90\n");
		for(int p=0;p<panels.length;p++){
			final AcceptingRankHistogram h=acceptingRanks[p];h.validate(counts[p].accepted);
			out.append(panels[p].name).tab().append(panels[p].positive ? "positive" : "negative")
				.tab().append(counts[p].queries).tab().append(counts[p].accepted)
				.tab().append(h.ranked()).tab().append(h.unavailable()).tab();
			if(h.ranked()==0){out.append("NA\tNA\tNA\tNA");}
			else{
				out.appendSlow(h.mean()).tab().appendSlow(h.median()).tab()
					.appendSlow(h.rank1Fraction()).tab().append(h.p90());
			}
			out.nl();
		}
		write(path,out);
	}

	/** Bounded primitive histogram: bins[i] represents rank i+1, never rank zero.
	 * Median averages the middle pair; p90 is nearest-rank ceil(0.9*N).
	 * Unavailable shortcut ranks are counted separately and excluded from all four statistics. */
	public static final class AcceptingRankHistogram{
		public AcceptingRankHistogram(int maximumRank){
			require(maximumRank>0,"A rank histogram must have a positive strict-shortlist cap");
			bins=new long[maximumRank];
		}
		public void observe(int rank){
			require(rank==-1 || rank>=1 && rank<=bins.length,
				"An accepting rank must be within the strict shortlist, or -1 for an unranked shortcut");
			if(rank==-1){unavailable=Math.addExact(unavailable,1);}
			else{bins[rank-1]=Math.addExact(bins[rank-1],1);ranked=Math.addExact(ranked,1);}
		}
		public void mergeFrom(AcceptingRankHistogram other){
			require(other!=null && other!=this && other.bins.length==bins.length,
				"Rank reduction requires a distinct worker histogram with the same strict-shortlist cap");
			for(int i=0;i<bins.length;i++){bins[i]=Math.addExact(bins[i],other.bins[i]);}
			ranked=Math.addExact(ranked,other.ranked);unavailable=Math.addExact(unavailable,other.unavailable);
		}
		public void validate(long accepted){
			long total=0;
			for(long n:bins){require(n>=0,"Rank bins must be nonnegative counts");total=Math.addExact(total,n);}
			require(total==ranked && unavailable>=0 && Math.addExact(ranked,unavailable)==accepted,
				"Ranked and unavailable accepts must partition the independently counted terminal accepts");
		}
		public long ranked(){return ranked;}
		public long unavailable(){return unavailable;}
		public long countAt(int rank){
			require(rank>=1 && rank<=bins.length,"Histogram rank lookup is one-based within the strict shortlist");
			return bins[rank-1];
		}
		public double mean(){
			require(ranked>0,"No ranked accepts: report NA instead of a numeric mean");
			double sum=0;for(int i=0;i<bins.length;i++){sum+=(i+1.0)*bins[i];}
			return sum/ranked;
		}
		public double median(){
			require(ranked>0,"No ranked accepts: report NA instead of a numeric median");
			return (orderStatistic((ranked-1)/2+1)+(double)orderStatistic(ranked/2+1))/2;
		}
		public double rank1Fraction(){
			require(ranked>0,"No ranked accepts: report NA instead of a numeric fraction");
			return bins[0]/(double)ranked;
		}
		public int p90(){
			require(ranked>0,"No ranked accepts: report NA instead of a numeric percentile");
			return orderStatistic(ranked-ranked/10);
		}
		private int orderStatistic(long ordinal){
			require(ordinal>0 && ordinal<=ranked,"A rank order statistic must index a measured accepted query");
			long count=0;
			for(int i=0;i<bins.length;i++){count=Math.addExact(count,bins[i]);if(count>=ordinal){return i+1;}}
			throw new IllegalStateException("Accepting-rank histogram lost its recorded observations");
		}
		private final long[] bins;
		private long ranked,unavailable;
	}

	/** Final evaluation only: each compared pair is an actual candidate DP, not a unique query.
	 * Input-too-short and unavailable candidates are excluded; failed-span DPs are included. */
	public void enableOverhangDiagnostics(){
		require(!started && updates==null && marginParent==null && classifier.config().alignmentMetric.mode==
			FamilyAlignmentMetric.Mode.PIN_RIGHT_OVERHANG_ONLY_ALIGNED_QUERY,
			"Overhang diagnostics require a fresh frozen overhang evaluation, never calibration updates");
		overhangDiagnostics=true;
	}
	void writeOverhangDiagnostics(Path path){
		require(complete && overhangDiagnostics,"Overhang reporting requires a completed diagnostic evaluation");
		final ByteBuilder out=new ByteBuilder(
			"panel\tclass\tqueries\tcandidate_attempts\tcompared_dp_pairs\tmaximal_trim_positive"+
			"\ttrim_positive_overhang_nonpositive\tspan_qualified_pairs\tspan_failed_pairs"+
			"\tidentity_path_eligible\tidentity_path_removed\n");
		for(int p=0;p<panels.length;p++){
			final PanelCounts c=counts[p];
			out.append(panels[p].name).tab().append(panels[p].positive ? "positive" : "negative").tab().append(c.queries)
				.tab().append(c.alignmentAttempts).tab().append(c.overhangCompared).tab().append(c.overhangTrimPositive)
				.tab().append(c.overhangTrimPositiveNonpositive).tab().append(c.overhangMeasured)
				.tab().append(c.overhangSpanFailed).tab().append(c.overhangIdentityEligible)
				.tab().append(c.overhangIdentityRemoved).nl();
		}
		write(path,out);
	}
	/** Preserves the historical schema and arithmetic; clean shared work is a separate opt-in report. */
	void writeAlignments(Path path){
		require(complete,"Alignment reporting requires a completed evaluation");
		final ByteBuilder out=new ByteBuilder(
			"panel\tclass\tqueries\talignment_attempts\talignment_unavailable"+
			"\talignment_calls\talignment_failed\talignment_measured\talignment_calls_per_query\n");
		for(int p=0;p<panels.length;p++){
			final PanelCounts c=counts[p];final long calls=alignmentCalls(p);
			out.append(panels[p].name).tab().append(panels[p].positive ? "positive" : "negative").tab().append(c.queries)
				.tab().append(c.alignmentAttempts).tab().append(c.alignmentUnavailable).tab().append(calls)
				.tab().append(c.alignmentFailures).tab().append(calls-c.alignmentFailures)
				.tab().appendSlow(calls/(double)c.queries).nl();
		}
		write(path,out);
	}
	/** Writes actual work from this completed scientific pass without rescoring any query. */
	public void writeSharedAlignmentWork(final Path path){
		final ByteBuilder out=sharedAlignmentWorkHeader();
		appendSharedAlignmentWork(out,1);
		write(path,out);
	}
	/** A small final report can hold every calibration round without intermediate files. */
	static ByteBuilder sharedAlignmentWorkHeader(){
		return new ByteBuilder("#bbgap_shared_alignment_work\tversion=1\n"+
			"evaluation\tpanel\tclass\tqueries\talignment_attempts\talignment_unavailable"+
			"\talignment_input_skips\talignment_calls\talignment_failed\talignment_measured\n");
	}
	/** Appends one row per complete panel; failed calls exclude pre-DP short-input skips. */
	void appendSharedAlignmentWork(final ByteBuilder out,final int evaluation){
		require(complete && marginParent==null && classifier.config().sharedAssignment && out!=null && evaluation>0,
			"Ordinary executed-work reporting requires a complete non-replay evaluation; margin trials use explicitly separated actual/equivalent work");
		for(int p=0;p<panels.length;p++){
			final PanelCounts c=counts[p];
			c.validateSharedWork(panels[p].name);
			final long failed=c.alignmentFailures-c.sharedAlignmentInputSkips;
			out.append(evaluation).tab().append(panels[p].name).tab()
				.append(panels[p].positive ? "positive" : "negative").tab().append(c.queries)
				.tab().append(c.alignmentAttempts).tab().append(c.alignmentUnavailable)
				.tab().append(c.sharedAlignmentInputSkips).tab().append(c.sharedAlignmentCalls)
				.tab().append(failed).tab().append(c.sharedAlignmentCalls-failed).nl();
		}
	}
	void writeStageCpu(Path path){
		require(complete && stageCpu && stageCpuCounts!=null,"Stage CPU reporting requires a completed timed evaluation");
		final long search=stageCpuCounts.indexNanos+stageCpuCounts.shortlistNanos+stageCpuCounts.alignmentNanos;
		final long other=stageCpuCounts.workerNanos-search;
		final String[] stages={"index","shortlist","alignment","other_worker"};
		final long[] nanos={stageCpuCounts.indexNanos,stageCpuCounts.shortlistNanos,stageCpuCounts.alignmentNanos,other};
		final ByteBuilder out=new ByteBuilder("stage\tnanos\tseconds\tpercent_worker_cpu\tpercent_search_cpu\n");
		for(int i=0;i<stages.length;i++){
			out.append(stages[i]).tab().append(nanos[i]).tab().appendSlow(nanos[i]*1e-9).tab()
				.appendSlow(stageCpuCounts.workerNanos==0 ? 0 : 100.0*nanos[i]/stageCpuCounts.workerNanos).tab()
				.appendSlow(i==3 || search==0 ? 0 : 100.0*nanos[i]/search).nl();
		}
		out.append("total\t").append(stageCpuCounts.workerNanos).tab().appendSlow(stageCpuCounts.workerNanos*1e-9)
			.append("\t100\t100\n");
		write(path,out);
	}
	/** Row0 is the whole panel; remaining rows mirror length bins when requested. */
	private long[][][] newAdmissionCounts(){
		return admissionReport ? new long[panels.length]
			[lengthEdges==null ? 1 : lengthEdges.length+2][6] : null;
	}
	private static void observeAdmission(long[] row,double floor,double maximum,int pool,int dp){
		assert(row!=null && row.length==6 && Double.isFinite(floor) && Double.isFinite(maximum) &&
			floor>=0 && maximum>=floor && pool>=0 && dp>=0 && dp<=pool) :
			"Admission telemetry must describe the raw pool and its actual downstream DP attempts";
		final long floor2=scaledFloor(floor), maximum2=scaledFloor(maximum);
		row[3]=row[0]==0 ? floor2 : Math.min(row[3],floor2);row[4]=Math.max(row[4],maximum2);
		row[0]++;row[1]+=pool;row[2]=Math.max(row[2],pool);
		row[5]+=dp;
	}
	/** Combines equivalent-replay admission counts without adding extrema as counts. */
	private static void mergeAdmission(final long[] target,final long[] source){
		assert(target.length==6 && source.length==6) : "Admission aggregation uses query, sum, maximum, floor bounds and attempts";
		if(source[0]==0){return;}
		target[3]=target[0]==0 ? source[3] : Math.min(target[3],source[3]);
		target[0]=Math.addExact(target[0],source[0]);target[1]=Math.addExact(target[1],source[1]);
		target[2]=Math.max(target[2],source[2]);target[4]=Math.max(target[4],source[4]);
		target[5]=Math.addExact(target[5],source[5]);
	}
	private static long scaledFloor(double floor){
		final double scaled=floor*2;
		final long rounded=(long)scaled;
		require(rounded==scaled,"Admission telemetry supports integer and half-integer floors");
		return rounded;
	}

	/** Bins are [lower,upper); underflow and overflow retain every input query, including empty bins. */
	void writeLengths(Path path){
		require(complete && lengthCounts!=null, "Length summaries require a completed evaluation with explicit boundaries");
		final ByteBuilder out=new ByteBuilder(
			"panel\tclass\tlength_min_inclusive\tlength_max_exclusive\tqueries\taccepted"+
			"\trejected\tresidues\tTPR\tFNR\tFPR\tfalse_accepts_per_million");
		final String[] stages=stages();
		for(String stage:stages){out.tab().append(stage);}out.nl();
		for(int p=0; p<panels.length; p++){
			for(int b=0; b<lengthCounts[p].length; b++){
				final long[] row=lengthCounts[p][b];
				final long queries=row[0], accepted=row[3]+row[4]+row[5];
				out.append(panels[p].name).tab().append(panels[p].positive ? "positive" : "negative")
					.tab().append(b==0 ? 0 : lengthEdges[b-1]).tab();
				if(b==lengthEdges.length){out.append("NA");}else{out.append(lengthEdges[b]);}
				out.tab().append(queries).tab().append(accepted).tab().append(queries-accepted).tab().append(row[1]);
				if(queries==0){out.append("\tNA\tNA\tNA\tNA");}
				else{
					final double rate=accepted/(double)queries;
					if(panels[p].positive){out.tab().appendSlow(rate).tab().appendSlow(1-rate).append("\tNA\tNA");}
					else{out.append("\tNA\tNA\t").appendSlow(rate).tab().appendSlow(rate*1000000);}
				}
				for(int s=0; s<stages.length; s++){out.tab().append(row[s+2]);}out.nl();
			}
		}
		write(path, out);
	}

	/** Per-panel/bin query, residue and terminal counts; no per-family array is multiplied by bin count. */
	private long[][][] newLengthCounts(){
		assert(panels!=null) : "Length counters must share the runner's already validated panel roster";
		return lengthEdges==null ? null : new long[panels.length][lengthEdges.length+1][METRIC_STAGES.length+2];
	}

	/** Every length bin must partition the ordinary panel counts exactly, with no query dropping. */
	private void validateLengths(){
		if(lengthCounts==null){return;}
		for(int p=0; p<panels.length; p++){
			final long[] totals=new long[METRIC_STAGES.length+2];
			for(long[] row:lengthCounts[p]){
				long queries=0;
				for(int s=0; s<METRIC_STAGES.length; s++){queries=Math.addExact(queries, row[s+2]);}
				require(queries==row[0], "Length-bin terminal counts disagree with its query count");
				for(int i=0; i<row.length; i++){totals[i]=Math.addExact(totals[i], row[i]);}
			}
			require(totals[0]==counts[p].queries && totals[1]==counts[p].residues,
				"Length reporting lost or duplicated panel queries or residues: "+panels[p].name);
			for(int s=0; s<METRIC_STAGES.length; s++){
				require(totals[s+2]==counts[p].stages[s], "Length reporting changed a panel terminal stage: "+METRIC_STAGES[s]);
			}
		}
	}

	/** Uses observed denominators; only positive panels have TPR/FNR fields. */
	public void writeSummary(Path path){
		require(complete,"Panel results may only be published after every worker has finished");
		final ByteBuilder out=new ByteBuilder(
			"panel\tclass\tqueries\taccepted\trejected\tTPR\tFNR\tFPR\tfalse_accepts_per_million");
		final String[] stages=stages();
		for(String stage:stages){out.tab().append(stage);}out.nl();
		for(int i=0;i<panels.length;i++){
			final Panel p=panels[i];final PanelCounts c=counts[i];final double rate=c.accepted/(double)c.queries;
			out.append(p.name).tab().append(p.positive ? "positive" : "negative").tab().append(c.queries)
				.tab().append(c.accepted).tab().append(c.queries-c.accepted).tab();
			if(p.positive){out.appendSlow(rate).tab().appendSlow(1-rate).append("\tNA\tNA");}
			else{out.append("NA\tNA\t").appendSlow(rate).tab().appendSlow(rate*1000000);}
			for(int s=0; s<stages.length; s++){out.tab().append(c.stages[s]);}out.nl();
		}
		write(path,out);
	}

	/** Final grading keeps accepted identities only, never peptide payloads or rejected IDs.
	 * Fitting and margin trials retain their existing count/capture contracts. */
	void enableAcceptedNegativeReport(){
		enableAcceptedNegativeReport(false);
	}
	/** Optional scores belong to the same ordinary pass and immutable effective gates.
	 * Shortcut and length-penalty policies cannot use these unadjusted family gates. */
	void enableAcceptedNegativeReport(final boolean scores){
		enableAcceptedNegativeReport(scores,false);
	}
	/** Positive capture is separately requested; panel labels and scoring are unchanged. */
	void enableAcceptedNegativeReport(final boolean scores,final boolean positiveScores){
		require(!started && updates==null && marginParent==null && acceptedNegatives==null,
			"Accepted-negative reporting must be enabled once before ordinary final grading");
		require(!(scores || positiveScores) || classifier.hasAlignmentOnlyAcceptance() && !classifier.usesLengthPolicy(),
			"Accepted score reports require alignment-only acceptance without a length-penalty policy");
		acceptedNegativeScores=scores;acceptedPositiveScores=positiveScores;
		acceptedNegatives=newAcceptedNegativeLists();
	}
	private ArrayList<ArrayList<AcceptedQuery>> newAcceptedNegativeLists(){
		final ArrayList<ArrayList<AcceptedQuery>> lists=new ArrayList<ArrayList<AcceptedQuery>>(panels.length);
		for(Panel panel:panels){lists.add(panel.positive && !acceptedPositiveScores ? null : new ArrayList<AcceptedQuery>());}
		return lists;
	}
	/** Sort once after worker reduction; repeated textual IDs remain distinct by input ordinal. */
	private void finishAcceptedNegatives(){
		for(int p=0;p<panels.length;p++){
			final ArrayList<AcceptedQuery> rows=acceptedNegatives.get(p);
			if(rows==null){continue;}
			require(rows.size()==counts[p].accepted,"Accepted query rows must conserve the labeled panel acceptance count");
			Collections.sort(rows,Comparator.comparingLong(q->q.ordinal));
			long previous=-1;
			for(AcceptedQuery row:rows){
				require(row.ordinal>previous && row.ordinal<counts[p].queries,
					"Accepted query rows must retain unique original zero-based input ordinals");
				previous=row.ordinal;
			}
		}
	}
	/** One row per accepted negative, in panel/input order. Empty results still emit the header. */
	void writeAcceptedNegatives(Path path){
		require(complete && acceptedNegatives!=null,"Accepted-negative reports require completed final grading");
		final ByteStreamWriter writer=new ByteStreamWriter(path.toString(),false,false,false);writer.start();
		try{
			FamilyEval.writeTestModeHeader(writer);
			writer.println("panel\tinput_ordinal\tquery_id\tfamily_id\troster_rank\tstage");
			final ByteBuilder line=new ByteBuilder();
			for(int p=0;p<panels.length;p++){
				if(panels[p].positive){continue;}
				for(AcceptedQuery row:acceptedNegatives.get(p)){
					line.clear().append(panels[p].name).tab().append(row.ordinal).tab().append(row.id).tab()
						.append(classifier.familyIdAt(row.family)).tab().append(classifier.familyRankAt(row.family)).tab()
						.append(METRIC_STAGES[row.stage]).nl();
					writer.print(line);
				}
			}
		}finally{require(!writer.poisonAndWait(),"Accepted-negative query writer failed");}
	}
	/** Emits actual comparison floats promoted exactly to double, not rounded display values.
	 * Both excesses are signed: only the terminal channel must exceed its upper gate.
	 * Version2 appends existing winning residue spans and the loaded metric's minima;
	 * PODSUM endpoints already bound residues, while its paired minimum counts tokens. */
	void writeAcceptedNegativeScores(final Path path){
		writeAcceptedScores(path,false);
	}
	/** Positive winners use the same21 measured fields without changing their panel role. */
	void writeAcceptedPositiveScores(final Path path){
		writeAcceptedScores(path,true);
	}
	/** One writer preserves identical measurement and gate semantics for both labeled roles. */
	private void writeAcceptedScores(final Path path,final boolean positive){
		require(complete && acceptedNegatives!=null && (positive ? acceptedPositiveScores : acceptedNegativeScores),
			"Accepted scores require a completed evaluation with explicit capture for this panel role");
		final ByteStreamWriter writer=new ByteStreamWriter(path.toString(),false,false,false);writer.start();
		try{
			FamilyEval.writeTestModeHeader(writer);
			writer.println(positive ? "#family_accepted_positive_scores\t1" : "#family_accepted_negative_scores\t2");
			writer.println("panel\tinput_ordinal\tquery_id\tfamily_id\troster_rank\tstage\tidentity_unit"+
				"\tidentity_pct\tidentity_upper_gate_pct\tidentity_excess_pp\tidentity_lower_gate_pct"+
				"\tscore_ratio\tscore_gate\tscore_excess\talignment_state"+
				"\tquery_length_aa\tquery_span_aa\treference_span_aa\tminimum_span_aa"+
				"\tminimum_paired_columns\tpaired_column_unit");
			final String identityUnit=classifier.alignmentScoring().identityUnit.label;
			final String pairedUnit=classifier.alignmentScoring().kind==FamilyAlignmentScoring.Kind.PODSUM ?
				"dimer_token" : "residue";
			final int minimumSpan=classifier.alignmentMinimumSpan();
			final int minimumPaired=classifier.alignmentMinimumPaired();
			final ByteBuilder line=new ByteBuilder();
			for(int p=0;p<panels.length;p++){
				if(panels[p].positive!=positive){continue;}
				for(AcceptedQuery row:acceptedNegatives.get(p)){
					require(row instanceof ScoredAcceptedQuery,"Every requested score row must retain its original observation");
					final ScoredAcceptedQuery measured=(ScoredAcceptedQuery)row;
					final double identity=measured.identity,ratio=measured.ratio;
					final double identityGate=classifier.familyIdentityGateAt(row.family);
					final double scoreGate=classifier.familyBlosumGateAt(row.family);
					final double lower=classifier.familyEffectiveIdentityLowerAt(row.family);
					final double identityExcess=identity-identityGate,scoreExcess=ratio-scoreGate;
					require(Double.isFinite(identityGate) && Double.isFinite(scoreGate) && Double.isFinite(lower) &&
						Double.isFinite(identityExcess) && Double.isFinite(scoreExcess) &&
						(row.stage==2 ? identityExcess>0 : identityExcess<=0 && identity>=lower && scoreExcess>0),
						"Accepted score row must reproduce its terminal route against the same effective gates");
					line.clear().append(panels[p].name).tab().append(row.ordinal).tab().append(row.id).tab()
						.append(classifier.familyIdAt(row.family)).tab().append(classifier.familyRankAt(row.family)).tab()
						.append(METRIC_STAGES[row.stage]).tab().append(identityUnit).tab()
						.appendSlow(identity).tab().appendSlow(identityGate).tab().appendSlow(identityExcess).tab()
						.appendSlow(lower).tab().appendSlow(ratio).tab().appendSlow(scoreGate).tab()
						.appendSlow(scoreExcess).append("\tMEASURED\t").append(measured.queryLength).tab()
						.append(measured.querySpan).tab().append(measured.referenceSpan).tab()
						.append(minimumSpan).tab().append(minimumPaired).tab().append(pairedUnit).nl();
					writer.print(line);
				}
			}
		}finally{require(!writer.poisonAndWait(),"Accepted score writer failed");}
	}

	/** Original identity-only row; default grading retains no score payload. */
	private static class AcceptedQuery{
		AcceptedQuery(String id_,long ordinal_,int family_,int stage_){
			assert(id_!=null && ordinal_>=0 && family_>=0 && stage_>=1 && stage_<=3) :
				"Final-grade rows require a real input identity and terminal accepting family/stage";
			id=id_;ordinal=ordinal_;family=family_;stage=stage_;
		}
		final String id;
		final long ordinal;
		final int family,stage;
	}

	/** Optional primitive measurements; no peptide or borrowed worker state is retained. */
	private static final class ScoredAcceptedQuery extends AcceptedQuery{
		ScoredAcceptedQuery(final String id,final long ordinal,final int family,final int stage,
				final float identity_,final float ratio_,final FamilyAlignmentMetric.State state,
				final int queryLength_,final int querySpan_,final int referenceSpan_){
			super(id,ordinal,family,stage);
			require((stage==2 || stage==3) && state==FamilyAlignmentMetric.State.MEASURED &&
				Float.isFinite(identity_) && identity_>=0 && identity_<=100 && Float.isFinite(ratio_),
				"Score reporting requires the actual finite measured identity/ratio of an alignment winner");
			require(queryLength_>0 && querySpan_>0 && querySpan_<=queryLength_ && referenceSpan_>0,
				"Winning spans from AssignmentObserver must bound residues within the normalized query; reference span may exceed query length");
			identity=identity_;ratio=ratio_;
			queryLength=queryLength_;querySpan=querySpan_;referenceSpan=referenceSpan_;
		}
		final float identity,ratio;
		final int queryLength,querySpan,referenceSpan;
	}

	/** Emits terminal winners for all callable families, including zero-count rows. */
	void writeFamilies(Path path){
		require(complete,"Per-family results require a completed evaluation");
		final ByteStreamWriter writer=new ByteStreamWriter(path.toString(),false,false,false);writer.start();
		try{
			FamilyEval.writeTestModeHeader(writer);
			writer.println("panel\troster_rank\tfamily_id\tnegative_queries\tfalse_accepts\tfalse_accepts_per_million");
			final ByteBuilder line=new ByteBuilder();
			for(int p=0;p<panels.length;p++){
				if(panels[p].positive){continue;}
				for(int f=0;f<classifier.familyCount();f++){
					final long n=counts[p].winners[f];
					line.clear().append(panels[p].name).tab().append(classifier.familyRankAt(f)).tab().append(classifier.familyIdAt(f))
						.tab().append(counts[p].queries).tab().append(n).tab().appendSlow(n*1000000.0/counts[p].queries).nl();
					writer.print(line);
				}
			}
		}finally{require(!writer.poisonAndWait(),"Per-family false-accept writer failed");}
	}

	@Override public void accumulate(ProcessThread worker){
		assert(worker.countsT.length==counts.length) : "Each worker must use the same ordered panel roster";
		if(hitHistograms!=null && worker.success){
			for(int p=0;p<panels.length;p++){
				final FamilyHitHistogram source=worker.hitHistogramsT[p];
				require(source.completedQueries()==worker.countsT[p].queries &&
					source.acceptedQueries()==worker.countsT[p].accepted,
					"Completed worker histogram must cover every terminal observation exactly once");
				hitHistograms[p].mergeFrom(source);
			}
		}
		for(int i=0;i<counts.length;i++){counts[i].add(worker.countsT[i]);}
		if(acceptedNegatives!=null && worker.success){
			for(int p=0;p<panels.length;p++){
				if(acceptedNegatives.get(p)!=null){acceptedNegatives.get(p).addAll(worker.acceptedNegativesT.get(p));}
			}
		}
		if(marginParent!=null && worker.success){
			for(int p=0;p<panels.length;p++){
				captured.get(p).addAll(worker.capturedT.get(p));
				rejectedCounts[p].add(worker.rejectedT[p]);
				mergeAdmission(rejectedAdmission[p],worker.rejectedAdmissionT[p]);
			}
		}
		if(acceptingRanks!=null && worker.success){
			for(int p=0;p<panels.length;p++){
				worker.acceptingRanksT[p].validate(worker.countsT[p].accepted);
				acceptingRanks[p].mergeFrom(worker.acceptingRanksT[p]);
			}
		}
		if(lengthCounts!=null){
			for(int p=0; p<panels.length; p++){
				for(int b=0; b<lengthCounts[p].length; b++){
					for(int c=0; c<lengthCounts[p][b].length; c++){
						lengthCounts[p][b][c]=Math.addExact(lengthCounts[p][b][c], worker.lengthCountsT[p][b][c]);
					}
				}
			}
		}
		if(updates!=null){updates.add(worker.updatesT);}
		if(admissionCounts!=null){
			for(int p=0;p<panels.length;p++){
				for(int b=0;b<admissionCounts[p].length;b++){
					final long[] target=admissionCounts[p][b],source=worker.admissionCountsT[p][b];
					if(source[0]==0){continue;}
					target[3]=target[0]==0 ? source[3] : Math.min(target[3],source[3]);
					target[0]=Math.addExact(target[0],source[0]);target[1]=Math.addExact(target[1],source[1]);
					target[2]=Math.max(target[2],source[2]);target[4]=Math.max(target[4],source[4]);
					target[5]=Math.addExact(target[5],source[5]);
				}
			}
		}
		errorState|=!worker.success;
	}
	@Override public boolean success(){return !errorState && failure.get()==null;}
	@Override public ReadWriteLock rwlock(){return lock;}

	/** Streamers distribute batches; scratch and observations never cross worker threads. */
	final class ProcessThread extends Thread implements FamilyTailCascade.AssignmentObserver,
			FamilyTailCascade.RawHitObserver{
		ProcessThread(int id,Streamer[] inputs_){
			super("FamilyPanel-"+id);inputs=inputs_;
			countsT=new PanelCounts[panels.length];
			for(int i=0;i<countsT.length;i++){countsT[i]=new PanelCounts(classifier.familyCount());}
			updatesT=updates==null ? null : updates.newAccumulator();
			lengthCountsT=newLengthCounts();
			admissionCountsT=newAdmissionCounts();
			hitHistogramsT=newHitHistograms();
			acceptingRanksT=acceptingRanks==null ? null : newAcceptingRankHistograms();
			acceptedNegativesT=acceptedNegatives==null ? null : newAcceptedNegativeLists();
			capturedT=marginParent==null ? null : new ArrayList<ArrayList<MarginQuery>>(panels.length);
			rejectedT=marginParent==null ? null : new PanelCounts[panels.length];
			rejectedAdmissionT=marginParent==null ? null : new long[panels.length][6];
			if(marginParent!=null){
				for(int p=0;p<panels.length;p++){
					capturedT.add(new ArrayList<MarginQuery>());
					rejectedT[p]=new PanelCounts(classifier.familyCount());
				}
			}
		}
		@Override public void run(){
			try{
				final FamilyTailCascade.Worker scorer=classifier.newWorker(stageCpu,diagonalStats!=null);
				if(overhangDiagnostics){scorer.enableOverhangDiagnostics();}
				for(int panel=0;panel<inputs.length;panel++){
					diagonalStatsT=diagonalStats==null ? null : new FamilyDiagonalRankStats();
					final long attempts=scorer.alignmentAttempts(), unavailable=scorer.alignmentUnavailable(),
						failed=scorer.alignmentFailures();
					final boolean shared=classifier.config().sharedAssignment;
					final long calls=shared ? scorer.sharedAlignmentCalls() : 0;
					final long inputSkips=shared ? scorer.sharedAlignmentInputSkips() : 0;
					final long compared=scorer.overhangCompared(),trimPositive=scorer.overhangTrimPositive(),
						crossed=scorer.overhangTrimPositiveNonpositive(),measured=scorer.overhangMeasured(),
						spanFailed=scorer.overhangSpanFailed(),
						identityEligible=scorer.overhangIdentityEligible(),identityRemoved=scorer.overhangIdentityRemoved();
					if(lowerCapture!=null){
						currentCounts=countsT[panel];currentPanel=panel;negative=!panels[panel].positive;
						processResident(scorer);
					}else{
						for(ListNum<Read> batch=inputs[panel].nextList();batch!=null;batch=inputs[panel].nextList()){
							try{
								if(failure.get()==null){
									currentCounts=countsT[panel];currentPanel=panel;negative=!panels[panel].positive;process(batch,scorer);
								}
							}catch(Throwable problem){failure.compareAndSet(null,problem);}
						}
					}
					countsT[panel].alignmentAttempts=scorer.alignmentAttempts()-attempts;
					countsT[panel].alignmentUnavailable=scorer.alignmentUnavailable()-unavailable;
					countsT[panel].alignmentFailures=scorer.alignmentFailures()-failed;
					if(shared){
						countsT[panel].sharedAlignmentCalls=scorer.sharedAlignmentCalls()-calls;
						countsT[panel].sharedAlignmentInputSkips=scorer.sharedAlignmentInputSkips()-inputSkips;
					}
					countsT[panel].overhangCompared=scorer.overhangCompared()-compared;
					countsT[panel].overhangTrimPositive=scorer.overhangTrimPositive()-trimPositive;
					countsT[panel].overhangTrimPositiveNonpositive=scorer.overhangTrimPositiveNonpositive()-crossed;
					countsT[panel].overhangMeasured=scorer.overhangMeasured()-measured;
					countsT[panel].overhangSpanFailed=scorer.overhangSpanFailed()-spanFailed;
					countsT[panel].overhangIdentityEligible=scorer.overhangIdentityEligible()-identityEligible;
					countsT[panel].overhangIdentityRemoved=scorer.overhangIdentityRemoved()-identityRemoved;
					if(diagonalStatsT!=null){
						require(diagonalStatsT.queries()==countsT[panel].queries &&
							diagonalStatsT.accepted()==countsT[panel].accepted,
							"Worker diagonal and ordinary counts must cover the same completed panel records");
						synchronized(diagonalStats[panel]){diagonalStats[panel].add(diagonalStatsT);}
						diagonalStatsT=null;
					}
				}
				stageCpuCountsT=scorer.stageCpuCounts();
				success=failure.get()==null;
			}catch(Throwable problem){
				problem.printStackTrace(outstream);
				KillSwitch.kill("Family panel execution encountered an unrecoverable input/worker failure");
			}
		}
		private void process(ListNum<Read> batch,FamilyTailCascade.Worker scorer){
			assert(batch!=null) : "A null batch is EOF and cannot contribute panel records";
			for(Read read:batch.list){
				require(read!=null && read.bases!=null && read.mate==null,"Family panels require unpaired protein sequences");
				if(panels[currentPanel].verificationMode==FamilyCalibration.VerificationMode.STRUCTURAL){
					require(read.id!=null && !FamilyTailCascade.firstToken(read.id).isEmpty(),
						"Structural panels require nonempty query identities");
				}
				final String id=FamilyTailCascade.firstToken(read.id);
				if(acceptedNegativesT!=null){currentId=id;currentOrdinal=read.numericID;}
				if(marginParent!=null){
					processMarginQuery(id,read.bases,read.numericID,scorer,true);
					continue;
				}
				if(queryGc==null){
					if(hitHistogramsT==null){scorer.assignObserve(id, read.bases, this);}
					else{scorer.assignObserve(id, read.bases, this, this);}
				}else{
					final FamilyQueryGc gc=queryGc[currentPanel];gc.checkQuery(read.numericID, id);
					currentGcMeasured=gc.available(read.numericID);
					scorer.assignObserve(id, read.bases, currentGcMeasured, gc.fraction(read.numericID), this,
						hitHistogramsT==null ? null : this);
				}
				if(diagonalStatsT!=null){diagonalStatsT.addQuery(scorer.lastSharedAssignment());}
			}
			final long total=progress.addAndGet(batch.size()),next=nextProgress.get();
			if(total>=next && nextProgress.compareAndSet(next,total+1000000)){
				outstream.println(label+" progress: "+total+" queries scored.");
			}
		}
		/** Resident records use the same observer and scorer as the original stream. */
		private void processResident(final FamilyTailCascade.Worker scorer){
			final MarginQuery[] records=lowerCapture.accepted[currentPanel];
			for(int first=residentNext[currentPanel].getAndAdd(200);first<records.length;
					first=residentNext[currentPanel].getAndAdd(200)){
				if(failure.get()!=null){return;}
				final int end=Math.min(first+200,records.length);
				try{
					for(int i=first;i<end;i++){
						final MarginQuery q=records[i];
						processMarginQuery(q.id,q.raw,q.ordinal,scorer,false);
					}
					progress.addAndGet(end-first);
				}catch(Throwable problem){failure.compareAndSet(null,problem);return;}
			}
		}

		/** Captures winners only; failed-query work is certified for later tighter gates. */
		private void processMarginQuery(final String id,final byte[] raw,final long ordinal,
				final FamilyTailCascade.Worker scorer,final boolean copy){
			require(ordinal>=0,"Resident capture requires the original nonnegative panel ordinal");
			scorer.assignObserve(id,raw,this);
			final FamilyAssignment.Result result=scorer.lastSharedAssignment();
			if(result.familyId>=0){
				capturedT.get(currentPanel).add(new MarginQuery(id,copy ? raw.clone() : raw,ordinal,result));
			}else{
				final PanelCounts rejected=rejectedT[currentPanel];
				rejected.alignmentAttempts+=result.attempted;
				rejected.alignmentUnavailable+=result.alignmentUnavailable;
				rejected.alignmentFailures+=result.alignmentFailed;
				rejected.sharedAlignmentCalls+=result.alignmentCalls;
				rejected.sharedAlignmentInputSkips+=result.inputSkips;
				observeAdmission(rejectedAdmissionT[currentPanel],marginFloor,marginMaximum,result.admitted,result.attempted);
			}
		}
		@Override public void accept(final int[] touched,final int[] scores,final int size){
			require(hitHistogramsT!=null && currentCounts!=null,"Raw observation needs an active telemetry panel");
			hitHistogramsT[currentPanel].beginQuery(touched,scores,size);
		}
		@Override public void admission(int length,double floor,double maximum,int pool,int dp){
			if(marginParent!=null){marginFloor=floor;marginMaximum=maximum;}
			if(admissionCountsT==null){return;}
			require(currentCounts!=null && length>=0 && Double.isFinite(floor) &&
					Double.isFinite(maximum) && floor>=0 && maximum>=floor &&
					pool>=0 && pool<=classifier.familyCount() && dp>=0 && dp<=pool,
				"Admission callback must describe one query in the currently claimed panel and the loaded roster");
			observeAdmission(admissionCountsT[currentPanel][0],floor,maximum,pool,dp);
			if(lengthEdges!=null){
				int bin=0;while(bin<lengthEdges.length && length>=lengthEdges[bin]){bin++;}
				observeAdmission(admissionCountsT[currentPanel][bin+1],floor,maximum,pool,dp);
			}
		}
		@Override public void acceptingRank(int family,int rank){
			if(acceptingRanksT==null){return;}
			require(currentCounts!=null && family>=0 && family<classifier.familyCount() && acceptingFamily==-1,
				"Each terminal winner must have exactly one rank callback in the currently claimed panel");
			acceptingFamily=family;
			acceptingRanksT[currentPanel].observe(rank);
		}
		@Override public void accept(int length,String terminal,int family,int ddl,float identity,float blosum){
			accept(length,terminal,family,ddl,identity,blosum,FamilyAlignmentMetric.State.MEASURED);
		}
		@Override public void accept(int length,String terminal,int family,int ddl,float identity,float blosum,
				FamilyAlignmentMetric.State alignmentState){
			accept(length,terminal,family,ddl,ddl,identity,blosum,alignmentState,0,0);
		}
		@Override public void accept(int length,String terminal,int family,int ddl,double ddlScore,
				float identity,float blosum,FamilyAlignmentMetric.State alignmentState,int querySpan,int referenceSpan){
			assert(currentCounts!=null) : "The synchronous observer counts against the currently claimed panel batch";
			if(length<minQueryAa || length>maxQueryAa){
				throw new IllegalArgumentException("Panel "+panels[currentPanel].name+": normalized query length "+length+
					" is outside "+minQueryAa+".."+maxQueryAa+"; evaluation refuses to filter or truncate records");
			}
			final PanelCounts count=currentCounts;final int stage=stage(terminal);
			if(acceptingRanksT!=null){
				require(acceptingFamily==family,
					"The rank callback must identify this query's terminal winning family, or be absent for rejection");
				acceptingFamily=-1;
			}
			count.queries++;count.residues+=length;count.stages[stage]++;
			if(queryGc!=null){
				if(currentGcMeasured){count.measuredGcQueries++;if(family>=0){count.measuredGcAccepts++;}}
				else{count.neutralGcQueries++;if(family>=0){count.neutralGcAccepts++;}}
			}
			if(lengthCountsT!=null){
				require(length>=0, "The synchronous assignment observer must report a normalized nonnegative query length");
				int bin=0;
				while(bin<lengthEdges.length && length>=lengthEdges[bin]){bin++;}
				final long[] row=lengthCountsT[currentPanel][bin];
				row[0]++;row[1]+=length;row[stage+2]++;
			}
			if(family>=0){
				require(stage>=1 && stage<=3 && family<count.winners.length,
					"Accepted query has inconsistent terminal family/stage");
				count.accepted++;count.winners[family]++;
				if(acceptedNegativesT!=null && (negative || acceptedPositiveScores)){
					acceptedNegativesT.get(currentPanel).add((negative ? acceptedNegativeScores : acceptedPositiveScores) ?
						new ScoredAcceptedQuery(currentId,currentOrdinal,family,stage,identity,blosum,alignmentState,
							length,querySpan,referenceSpan) :
						new AcceptedQuery(currentId,currentOrdinal,family,stage));
				}
				if(negative && updatesT!=null){
					if(stage==1 || alignmentState==FamilyAlignmentMetric.State.MEASURED){
					updatesT.observeAtMargin(family,stage,ddlScore,identity,blosum,alignmentState,updateMarginScale);
					}else{
						throw new IllegalArgumentException("Accepted family lacks a measured alignment: "+terminal);
					}
				}
			}else{
				require(stage!=1 && stage!=2 && stage!=3,"Accepting stage has no winner");
				if(marginParent!=null){
					final PanelCounts rejected=rejectedT[currentPanel];
					rejected.queries++;rejected.residues+=length;rejected.stages[stage]++;
				}
			}
			if(hitHistogramsT!=null){hitHistogramsT[currentPanel].finishQuery(family,ddl);}
		}
		final Streamer[] inputs;
		final PanelCounts[] countsT;
		final FamilyCalibrationUpdates updatesT;
		final long[][][] lengthCountsT;
		final long[][][] admissionCountsT;
		final FamilyHitHistogram[] hitHistogramsT;
		final AcceptingRankHistogram[] acceptingRanksT;
		final ArrayList<ArrayList<MarginQuery>> capturedT;
		final ArrayList<ArrayList<AcceptedQuery>> acceptedNegativesT;
		String currentId;
		long currentOrdinal;
		final PanelCounts[] rejectedT;
		final long[][] rejectedAdmissionT;
		double marginFloor,marginMaximum;
		int acceptingFamily=-1;
		FamilyTailCascade.StageCpuCounts stageCpuCountsT;
		/** Only the active panel's histograms are retained per worker; merge and release at its boundary. */
		FamilyDiagonalRankStats diagonalStatsT;
		int currentPanel;
		PanelCounts currentCounts;
		boolean negative,success,currentGcMeasured;
	}

	public static final class Panel{
		public Panel(String name_,String path_,String pin_,boolean positive_){
			this(name_,path_,pin_,positive_,FamilyCalibration.VerificationMode.SHA80,-1);
		}
		/** Explicit expected population is checked after workers join; the inherited pin is not recomputed. */
		public Panel(String name_,String path_,String pin_,boolean positive_,
				FamilyCalibration.VerificationMode mode,long expectedQueries_){
			require(mode!=null && expectedQueries_!=0 && expectedQueries_>=-1,
				"Panel populations must be absent or positive");
			verificationMode=mode;expectedQueries=expectedQueries_;
			require(name_!=null && name_.matches("[A-Za-z0-9_.-]+"),"Panel labels must be nonempty tokens");
			name=name_;path=Paths.get(path_).toAbsolutePath().normalize();pin=pin_;positive=positive_;
			require(Files.isRegularFile(path),"Missing sequence panel: "+path);
			require(pin==null || pin.matches("[0-9a-f]{20}") ||
					mode==FamilyCalibration.VerificationMode.STRUCTURAL && pin.equals("unmeasured"),
				"Panel fingerprint requires20hex, or unmeasured with explicit structural verification");
		}
		void verify(){
			if(verificationMode==FamilyCalibration.VerificationMode.STRUCTURAL){
				require(Files.isRegularFile(path) && !Files.isSymbolicLink(path),"Missing/nonregular structural panel: "+name);
			}else if(pin!=null){require(pin.equals(DigestSuffix.file(path.toString())),"Panel fingerprint differs: "+name);}
		}
		final FamilyCalibration.VerificationMode verificationMode;
		final long expectedQueries;
		public final String name,pin;
		public final Path path;
		public final boolean positive;
	}

	static final class PanelCounts{
		PanelCounts(int families){require(families>0,"Panel counters require a live roster");winners=new long[families];}
		void add(PanelCounts other){
			assert(winners.length==other.winners.length) : "Worker reduction must retain the classifier roster";
			queries=Math.addExact(queries,other.queries);
			accepted=Math.addExact(accepted,other.accepted);
			residues=Math.addExact(residues,other.residues);
			alignmentAttempts=Math.addExact(alignmentAttempts,other.alignmentAttempts);
			alignmentUnavailable=Math.addExact(alignmentUnavailable,other.alignmentUnavailable);
			alignmentFailures=Math.addExact(alignmentFailures,other.alignmentFailures);
			sharedAlignmentCalls=Math.addExact(sharedAlignmentCalls,other.sharedAlignmentCalls);
			sharedAlignmentInputSkips=Math.addExact(sharedAlignmentInputSkips,other.sharedAlignmentInputSkips);
			overhangCompared=Math.addExact(overhangCompared,other.overhangCompared);
			overhangTrimPositive=Math.addExact(overhangTrimPositive,other.overhangTrimPositive);
			overhangTrimPositiveNonpositive=Math.addExact(overhangTrimPositiveNonpositive,other.overhangTrimPositiveNonpositive);
			overhangMeasured=Math.addExact(overhangMeasured,other.overhangMeasured);
			overhangSpanFailed=Math.addExact(overhangSpanFailed,other.overhangSpanFailed);
			overhangIdentityEligible=Math.addExact(overhangIdentityEligible,other.overhangIdentityEligible);
			overhangIdentityRemoved=Math.addExact(overhangIdentityRemoved,other.overhangIdentityRemoved);
			measuredGcQueries=Math.addExact(measuredGcQueries, other.measuredGcQueries);
			neutralGcQueries=Math.addExact(neutralGcQueries, other.neutralGcQueries);
			measuredGcAccepts=Math.addExact(measuredGcAccepts, other.measuredGcAccepts);
			neutralGcAccepts=Math.addExact(neutralGcAccepts, other.neutralGcAccepts);
			for(int i=0;i<winners.length;i++){winners[i]=Math.addExact(winners[i],other.winners[i]);}
			for(int i=0;i<stages.length;i++){stages[i]=Math.addExact(stages[i],other.stages[i]);}
		}
		void validate(String name){
			require(queries>0 && accepted>=0 && accepted<=queries,"Empty or inconsistent panel: "+name);
			require(alignmentUnavailable>=0 && alignmentFailures>=0 && alignmentAttempts>=alignmentUnavailable &&
				alignmentFailures<=alignmentAttempts-alignmentUnavailable,"Inconsistent alignment work counts: "+name);
			long hits=0,total=0;
			require(overhangCompared>=overhangTrimPositive && overhangTrimPositive>=overhangTrimPositiveNonpositive &&
				overhangTrimPositiveNonpositive>=0 && overhangCompared<=alignmentAttempts-alignmentUnavailable &&
				overhangCompared==overhangMeasured+overhangSpanFailed && overhangSpanFailed>=0 &&
				overhangMeasured>=overhangIdentityEligible &&
				overhangIdentityEligible>=overhangIdentityRemoved && overhangIdentityRemoved>=0,
				"Inconsistent overhang candidate-pair diagnostic denominators: "+name);
			for(long n:winners){require(n>=0,"Negative family accept count");hits=Math.addExact(hits,n);}
			for(long n:stages){require(n>=0,"Negative terminal count");total=Math.addExact(total,n);}
			require(hits==accepted && total==queries && stages[1]+stages[2]+stages[3]==accepted,
				"Per-family, terminal and panel counts disagree: "+name);
		}
		/** Core attempts partition into disabled, short-input and actual-DP visits.
		 * FamilyAssignment counts short-input visits among alignmentFailed, so remove them only here. */
		void validateSharedWork(final String name){
			require(sharedAlignmentCalls>=0 && sharedAlignmentInputSkips>=0 && alignmentUnavailable>=0 &&
				alignmentAttempts==Math.addExact(alignmentUnavailable,
					Math.addExact(sharedAlignmentInputSkips,sharedAlignmentCalls)) &&
				alignmentFailures>=sharedAlignmentInputSkips &&
				alignmentFailures-sharedAlignmentInputSkips<=sharedAlignmentCalls,
				"Shared attempts must partition into unavailable, input skips and actual calls; failed calls exclude skips: "+name);
		}
		long queries,accepted,residues;
		long measuredGcQueries,neutralGcQueries,measuredGcAccepts,neutralGcAccepts;
		long alignmentAttempts,alignmentUnavailable,alignmentFailures;
		long sharedAlignmentCalls,sharedAlignmentInputSkips;
		long overhangCompared,overhangTrimPositive,overhangTrimPositiveNonpositive;
		long overhangMeasured,overhangSpanFailed,overhangIdentityEligible,overhangIdentityRemoved;
		final long[] winners,stages=new long[METRIC_STAGES.length];
	}

	static int stage(String terminal){
		for(int i=0;i<METRIC_STAGES.length;i++){if(METRIC_STAGES[i].equals(terminal)){return i;}}
		throw new IllegalStateException("Unknown classifier terminal stage: "+terminal);
	}
	private String[] stages(){
		final FamilyTailCascade.SearchConfig config=classifier.config();
		return config.queryCoverage>0 ? METRIC_STAGES :
			config.alignmentMetric.same(FamilyAlignmentMetric.LEGACY) ? STAGES : METRIC_STAGES_NO_COVERAGE;
	}
	private static void require(boolean valid,String why){if(!valid){throw new IllegalArgumentException(why);}}
	private static void write(Path path,ByteBuilder text){
		final ByteStreamWriter writer=new ByteStreamWriter(path.toString(),false,false,false);writer.start();
		FamilyEval.writeTestModeHeader(writer);
		writer.print(text);require(!writer.poisonAndWait(),"Panel summary writer failed");
	}
	private final FamilyTailCascade.LoadedClassifier classifier;
	private final Panel[] panels;
	private final FamilyQueryGc[] queryGc;
	private final int threads,inputThreads;
	private final double updateMarginScale;
	private final int minQueryAa,maxQueryAa;
	private final PrintStream outstream;
	private final String label;
	final PanelCounts[] counts;
	private final int[] lengthEdges;
	private final long[][][] lengthCounts;
	private final boolean admissionReport;
	private final boolean stageCpu;
	private final boolean hitTelemetry;
	private final FamilyHitHistogram[] hitHistograms;
	private AcceptingRankHistogram[] acceptingRanks;
	private FamilyDiagonalRankStats[] diagonalStats;
	private final long[][][] admissionCounts;
	private FamilyTailCascade.StageCpuCounts stageCpuCounts;
	final FamilyCalibrationUpdates updates;
	private boolean errorState,started,complete;
	private boolean overhangDiagnostics;
	private FamilyTailCascade.LoadedClassifier marginParent;
	private double marginScale;
	private MarginCapture lowerCapture,completedCapture;
	private ArrayList<ArrayList<MarginQuery>> captured;
	private ArrayList<ArrayList<AcceptedQuery>> acceptedNegatives;
	private boolean acceptedNegativeScores,acceptedPositiveScores;
	private PanelCounts[] rejectedCounts,actualCounts;
	private long[][] rejectedAdmission;
	private AtomicInteger[] residentNext;
	private final AtomicReference<Throwable> failure=new AtomicReference<Throwable>();
	private final AtomicLong progress=new AtomicLong(),nextProgress=new AtomicLong(1000000);
	private final ReadWriteLock lock=new ReentrantReadWriteLock();
	static final String[] STAGES={"ddl_reject","ddl_accept","identity_accept","blosum_accept",
		"identity_reject","blosum_reject",
		"no_hit","scalar_reject"};
	static final String[] METRIC_STAGES={"ddl_reject","ddl_accept","identity_accept","blosum_accept",
			"identity_reject","blosum_reject","no_hit","scalar_reject","alignment_unavailable",
			"input_too_short","no_alignment","span_too_short","query_coverage_reject"};
	static final String[] METRIC_STAGES_NO_COVERAGE={"ddl_reject","ddl_accept","identity_accept","blosum_accept",
		"identity_reject","blosum_reject","no_hit","scalar_reject","alignment_unavailable",
		"input_too_short","no_alignment","span_too_short"};
}
