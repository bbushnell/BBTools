package prot;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;

import ddl.DDLFamilySearch.StructuralInputs;
import fileIO.ByteStreamWriter;
import prot.FamilyPanelRunner.MarginCapture;
import prot.FamilyPanelRunner.Panel;
import structures.ByteBuilder;
import structures.DoubleList;
import structures.LongList;

/** Searches frozen negative-panel margins while retaining certified lower-bound survivors.
 * Every retained query is reclassified against the entire unchanged family roster.
 * Original denominators and the existing native margin-selection arithmetic are preserved.
 * @author Brian Bushnell, Fischl, Yoimiya
 */
public final class FamilyMarginSearch{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** The parent must remain unscaled; each trial constructs an absolute native view. */
	public FamilyMarginSearch(final FamilyTailCascade.LoadedClassifier parent_,final Panel[] panels_,
			final int threads_,final int inputThreads_,final int minimum_,final int maximum_,
			final PrintStream out_,final boolean ranks_) throws IOException{
		this(parent_,panels_,threads_,inputThreads_,minimum_,maximum_,out_,ranks_,new StructuralInputs());
	}

	/** Borrows the original run tracker; resource provenance remains the caller's responsibility. */
	public FamilyMarginSearch(final FamilyTailCascade.LoadedClassifier parent_,final Panel[] panels_,
			final int threads_,final int inputThreads_,final int minimum_,final int maximum_,
			final PrintStream out_,final boolean ranks_,final StructuralInputs inputs_) throws IOException{
		require(parent_!=null && panels_!=null && panels_.length>0 && out_!=null,
			"Margin search requires a loaded parent, negative panels and progress output");
		require(inputs_!=null && threads_>0 && inputThreads_>0 && minimum_>=0 && maximum_>=minimum_,
			"Resident search needs its original tracker, positive workers and ordered query bounds");
		inputs=inputs_;inputs.verify();
		parent=parent_;panels=panels_.clone();threads=threads_;inputThreads=inputThreads_;
		minimum=minimum_;maximum=maximum_;out=out_;ranks=ranks_;
		long total=0;
		final java.util.HashSet<String> names=new java.util.HashSet<String>();
		final java.util.HashSet<Path> paths=new java.util.HashSet<Path>();
		for(Panel panel:panels){
			require(panel!=null && !panel.positive && panel.expectedQueries>0 &&
				panel.verificationMode==FamilyCalibration.VerificationMode.STRUCTURAL,
				"Resident search requires structural negative panels with explicit original populations");
			require(!panel.name.equals("positive") && names.add(panel.name) && paths.add(panel.path),
				"Search negative panels must have distinct names and paths");
			inputs.track(panel.path);total=Math.addExact(total,panel.expectedQueries);
		}
		population=total;
	}

	/** Complete replay retains no accepted query bytes; certified replay preserves its existing proof. */
	public enum ReplayMode{FULL_REPLAY, CERTIFIED}

	/** Immutable search policy; an absent cap deliberately retains the existing unlimited ladder. */
	public static final class SearchOptions{
		public SearchOptions(final double minimumPpm_,final double maximumPpm_,
				final Integer maximumTrials_,final ReplayMode replay_){
			require(replay_!=null && (maximumTrials_==null || maximumTrials_>0),
				"Search policy requires a replay mode and an optional positive trial cap");
			selectStartingMarginIndex(new double[]{1},new long[]{0},1,minimumPpm_,maximumPpm_);
			minimumPpm=minimumPpm_;maximumPpm=maximumPpm_;maximumTrials=maximumTrials_;replay=replay_;
		}
		public final double minimumPpm,maximumPpm;
		public final Integer maximumTrials;
		public final ReplayMode replay;
	}

	/** Optional real evidence destination; it is never read back as phase state. */
	public static final class Reports{
		public Reports(final Path directory_){
			require(directory_!=null && directory_.isAbsolute(),"Margin reports need an absolute destination");
			directory=directory_.normalize();
		}
		public final Path directory;
	}

	/*--------------------------------------------------------------*/
	/*----------------           Search             ----------------*/
	/*--------------------------------------------------------------*/

	/** Returns only an actually measured in-band point; exhaustion never invents a fit.
	 * The caller verifies parent bindings before publishing its final completion marker.
	 */
	public Selection search(final Path directory,final double minimumPpm,final double maximumPpm,
			final Integer maximumTrials) throws Exception{
		require(directory!=null,"Search output must be fresh and a session runs once");
		return search(new SearchOptions(minimumPpm,maximumPpm,maximumTrials,ReplayMode.CERTIFIED),
			new Reports(directory.toAbsolutePath()));
	}

	/** Runs the same native ladder with optional reports and no required intermediate destination. */
	public Selection search(final SearchOptions options,final Reports reports) throws Exception{
		require(options!=null && !started,"A search needs policy and its session may run only once");
		final Path directory=reports==null ? null : reports.directory;
		require(directory==null || !Files.exists(directory),"Search output must be fresh");
		final double minimumPpm=options.minimumPpm,maximumPpm=options.maximumPpm;
		final Integer maximumTrials=options.maximumTrials;
		final boolean certified=options.replay==ReplayMode.CERTIFIED;
		if(!certified){
			FamilyEval.requireResidentParent(parent);
			require(parent.config().sharedAssignment && parent.hasAlignmentOnlyAcceptance(),
				"Complete margin search requires shared alignment-only scoring and its actual-work counters");
		}
		require(maximumTrials==null || maximumTrials>0,"An explicit trial limit must be positive");
		// Validate the band with the production selector before scoring anything.
		selectStartingMarginIndex(new double[]{1},new long[]{0},population,minimumPpm,maximumPpm);
		started=true;
		MarginCapture lower=null;
		double scale=1;
		final DoubleList scales=new DoubleList();
		final LongList accepts=new LongList();
		inputs.verify();
		if(directory!=null){Files.createDirectory(directory);}
		ByteStreamWriter trials=null,work=null;
		long scoredQueries=0,alignmentCalls=0;
		try{
			if(directory!=null){
				trials=writer(directory.resolve("trials.tsv"));work=writer(directory.resolve("work.tsv"));
				trials.println("#family_margin_search_trials\t1\n#timing=one_native_trial_including_setup;not_per_panel;not_a_throughput_benchmark\n"+
					"trial\tmargin\toriginal_queries\taccepted\tlower_capture_used\twall_seconds\tprocess_cpu_seconds");
				work.println("#family_margin_search_work\t1\n"+
					"trial\tmargin\tpanel\toriginal_queries\taccepted\tactual_queries\tcertified_omitted_queries"+
					"\tactual_attempts\tactual_unavailable\tactual_input_skips\tactual_alignment_calls\tactual_failed_calls\tequivalent_full_replay_alignment_calls");
			}
			final ByteBuilder row=new ByteBuilder();
			for(int trial=1;maximumTrials==null || trial<=maximumTrials;trial++){
				inputs.verify();parent.verifyHeuristicRanking();
				final MarginCapture retained=lower!=null && lower.scale<=scale ? lower : null;
				final long start=System.nanoTime(),cpuStart=cpuNanos();
				final FamilyPanelRunner runner=certified ? FamilyPanelRunner.marginTrial(parent,panels,threads,inputThreads,
					out,minimum,maximum,scale,retained) :
					new FamilyPanelRunner(parent.withEvaluationMarginScale(scale),panels,threads,inputThreads,
						null,out,"Complete margin replay",null,minimum,maximum,true);
				if(ranks){runner.enableAcceptingRankStats();}
				runner.process();
				inputs.verify();parent.verifyHeuristicRanking();
				final double wall=(System.nanoTime()-start)*1e-9,cpu=(cpuNanos()-cpuStart)*1e-9;
				long accepted=0;
				for(int p=0;p<panels.length;p++){
					require(runner.completedQueries(p)==panels[p].expectedQueries,"A trial must retain every original panel denominator");
					accepted=Math.addExact(accepted,runner.acceptedQueries(p));
					scoredQueries=Math.addExact(scoredQueries,certified ? runner.actuallyScored(p) : runner.completedQueries(p));
					alignmentCalls=Math.addExact(alignmentCalls,certified ? runner.actuallyAligned(p) : runner.sharedAlignmentCalls(p));
				}
				scales.add(scale);accepts.add(accepted);
				if(trials!=null){
					row.clear().append(trial).tab().appendSlow(scale).tab().append(population).tab().append(accepted).tab();
					if(retained==null){row.append("none");}else{row.appendSlow(retained.scale);}
					trials.print(row.tab().appendSlow(wall).tab().appendSlow(cpu).nl());
					row.clear();
					if(certified){runner.appendMarginWork(row,trial,scale);}
					else{appendCompleteWork(row,runner,trial,scale);}
					work.print(row);
				}
				final double[] observedScales=scales.toArray();
				final long[] observedAccepts=accepts.toArray();
				for(int earlier=0;earlier<trial-1;earlier++){
					require(scale!=observedScales[earlier] && (scale<observedScales[earlier] ?
						accepted>=observedAccepts[earlier] : accepted<=observedAccepts[earlier]),
						"Repeated or nonmonotone margin observations cannot select a fitted starting point");
				}
				final int selected=selectStartingMarginIndex(observedScales,observedAccepts,population,minimumPpm,maximumPpm);
				if(selected>=0){
					require(selected==trial-1,"Search stops at its first eligible measured point; no stale runner may supply selected counts");
					inputs.verify();parent.verifyHeuristicRanking();
					if(directory!=null){writeSelected(directory,runner,scale,minimumPpm,maximumPpm,certified);}
					final long[] vector=new long[panels.length];
					for(int p=0;p<vector.length;p++){vector[p]=runner.acceptedQueries(p);}
					return new Selection(scale,vector,trial,scoredQueries,alignmentCalls,options.replay);
				}
				// The upper trial's survivors cannot replace S(lower): a later midpoint
				// can recover queries rejected at that upper trial.
				final double midpoint=minimumPpm+(maximumPpm-minimumPpm)/2;
				if(certified && accepted*1000000.0>midpoint*population && (lower==null || scale>lower.scale)){
					lower=runner.marginCapture();
				}
				scale=nextStartingMargin(observedScales,observedAccepts,population,minimumPpm,maximumPpm);
				require(trial<Integer.MAX_VALUE,"Margin trial ordinal exhausted without selecting a scale");
			}
		}finally{
			final boolean a=trials!=null && trials.poisonAndWait(),b=work!=null && work.poisonAndWait();
			require(!a && !b,"Margin evidence writer failed; the search is incomplete");
		}
		throw new IllegalArgumentException("No measured margin in the requested band before the explicit trial limit; fitting was not started");
	}

	/** Exact count comparisons avoid rounding a boundary rate into or out of the band. */
	public static int selectStartingMarginIndex(final double[] margins, final long[] accepts, final long queries,
			final double minimumPpm, final double maximumPpm){
		require(margins!=null && accepts!=null && margins.length==accepts.length && margins.length>0 && queries>0,
			"Margin selection requires measured candidates with one positive common population");
		require(Double.isFinite(minimumPpm) && Double.isFinite(maximumPpm) && minimumPpm>=0 &&
			minimumPpm<maximumPpm && maximumPpm<=1000000, "Invalid starting-rate band");
		final BigDecimal population=BigDecimal.valueOf(queries), million=BigDecimal.valueOf(1000000);
		final BigDecimal low=population.multiply(BigDecimal.valueOf(minimumPpm));
		final BigDecimal high=population.multiply(BigDecimal.valueOf(maximumPpm));
		final BigDecimal target=low.add(high).divide(BigDecimal.valueOf(2));
		int selected=-1;BigDecimal best=null;
		for(int i=0; i<margins.length; i++){
			require(Double.isFinite(margins[i]) && margins[i]>0 && accepts[i]>=0 && accepts[i]<=queries,
				"Every candidate needs a positive finite margin and valid observed acceptance count");
			final BigDecimal scaled=BigDecimal.valueOf(accepts[i]).multiply(million);
			if(scaled.compareTo(low)<0 || scaled.compareTo(high)>0){continue;}
			final BigDecimal distance=scaled.subtract(target).abs();
			if(selected<0 || distance.compareTo(best)<0 || distance.compareTo(best)==0 && margins[i]>margins[selected]){
				selected=i;best=distance;
			}
		}
		return selected;
	}

	/** Bracket the target with actual observations, then bisect; never repeat a represented scale. */
	public static double nextStartingMargin(final double[] margins, final long[] accepts, final long queries,
			final double minimumPpm, final double maximumPpm){
		require(selectStartingMarginIndex(margins, accepts, queries, minimumPpm, maximumPpm)<0,
			"An in-band candidate should be selected rather than needlessly replayed");
		validateMarginOrder(margins, accepts);
		double lower=0, upper=0;boolean hasLower=false, hasUpper=false;
		final double midpoint=minimumPpm+(maximumPpm-minimumPpm)/2;
		for(int i=0; i<margins.length; i++){
			if(accepts[i]*1000000.0>midpoint*queries){
				if(!hasLower || margins[i]>lower){lower=margins[i];hasLower=true;}
			}else if(!hasUpper || margins[i]<upper){upper=margins[i];hasUpper=true;}
		}
		require(!hasLower || !hasUpper || lower<upper,
			"Observed margin counts do not bracket monotonically; retain trials and review before fitting");
		final double next=hasLower && hasUpper ? lower+(upper-lower)/2 :
			hasUpper ? upper*0.9 : lower/0.9;
		require(Double.isFinite(next) && next>0, "No finite positive next margin; no in-band fit is possible through this search");
		for(double previous:margins){require(next!=previous, "Margin precision exhausted without reaching the starting band");}
		return next;
	}

	/** A stricter original margin must not increase the accepted set during a bracket search.
	 * Call after selectStartingMarginIndex has validated candidate shapes and values. */
	public static void validateMarginOrder(final double[] margins, final long[] accepts){
		for(int i=0; i<margins.length; i++){
			for(int j=0; j<i; j++){
				require(margins[i]!=margins[j] && (margins[i]<margins[j] ? accepts[i]>=accepts[j] : accepts[i]<=accepts[j]),
					"Repeated or nonmonotone measured margin: "+margins[j]+"/"+accepts[j]+" versus "+margins[i]+"/"+accepts[i]+
					"; retain trials and review before fitting");
			}
		}
	}

	/** Final scientific counts are full-replay equivalents, never mislabeled executed work. */
	private void writeSelected(final Path directory,final FamilyPanelRunner runner,final double scale,
			final double low,final double high,final boolean certified){
		assert(runner!=null && scale>0 && low<high) : "Only the completed in-band runner may supply final search outputs";
		runner.writeSummary(directory.resolve(certified ? "equivalent_summary.tsv" : "summary.tsv"));
		runner.writeFamilies(directory.resolve("family_false_accepts.tsv.gz"));
		runner.writeAdmission(directory.resolve(certified ? "equivalent_admission.tsv" : "admission_summary.tsv"));
		runner.writeAlignments(directory.resolve(certified ? "equivalent_alignment_counts.tsv" : "alignment_counts.tsv"));
		if(ranks){runner.writeAcceptingRanks(directory.resolve("accepting_rank_summary.tsv"));}
		final ByteStreamWriter selection=writer(directory.resolve("selection.tsv"));
		try{
			selection.println("#family_margin_selection\t1\nsetting\tvalue");
			selection.println("marginscale\t"+Double.toString(scale));
			selection.println("band_min_ppm\t"+low+"\nband_max_ppm\t"+high);
			selection.println("rule\tinclusive_band_closest_midpoint_higher_margin_tie");
			final ByteBuilder vector=new ByteBuilder("expectedinitialaccepts\t");
			for(int p=0;p<panels.length;p++){if(p>0){vector.append(',');}vector.append(runner.acceptedQueries(p));}
			selection.print(vector.nl());
			selection.println(certified ? "accounting\tequivalent_tables_include_cached_certified_rejects;work.tsv_alone_reports_actual_executed_work" :
				"accounting\tcomplete_replay;actual_equals_equivalent;no_query_capture");
		}finally{require(!selection.poisonAndWait(),"Margin selection writer failed");}
	}

	/** The complete path reports actual counters directly and never instantiates a capture. */
	private void appendCompleteWork(final ByteBuilder row,final FamilyPanelRunner runner,final int trial,final double scale){
		assert(runner!=null && trial>0) : "Work belongs to a joined complete scoring pass";
		for(int p=0;p<panels.length;p++){
			row.append(trial).tab().appendSlow(scale).tab().append(panels[p].name).tab()
				.append(runner.completedQueries(p)).tab().append(runner.acceptedQueries(p)).tab()
				.append(runner.completedQueries(p)).tab().append(0).tab().append(runner.dpAttempts(p)).tab()
				.append(runner.alignmentUnavailable(p)).tab().append(runner.sharedAlignmentInputSkips(p)).tab()
				.append(runner.sharedAlignmentCalls(p)).tab().append(runner.alignmentFailures(p)).tab()
				.append(runner.sharedAlignmentCalls(p)).nl();
		}
	}

	/** Detached small handoff to the unchanged fitting stage. */
	public static final class Selection{
		private Selection(final double scale_,final long[] vector_,final int trials_,final long queries_,
				final long calls_,final ReplayMode replay_){
			scale=scale_;vector=vector_;trials=trials_;scoredQueries=queries_;alignmentCalls=calls_;replay=replay_;
		}
		public long[] accepted(){return vector.clone();}
		public final double scale;
		public final int trials;
		public final long scoredQueries,alignmentCalls;
		public final ReplayMode replay;
		private final long[] vector;
	}

	private static ByteStreamWriter writer(final Path path){
		final ByteStreamWriter writer=new ByteStreamWriter(path.toString(),false,false,false);writer.start();return writer;
	}
	/** Whole-process CPU covers scoring workers, input threads and collection over the same interval. */
	private static long cpuNanos(){
		final java.lang.management.OperatingSystemMXBean bean=java.lang.management.ManagementFactory.getOperatingSystemMXBean();
		require(bean instanceof com.sun.management.OperatingSystemMXBean,"A native process CPU clock is required");
		final long value=((com.sun.management.OperatingSystemMXBean)bean).getProcessCpuTime();
		require(value>=0,"Process CPU clock unavailable");return value;
	}
	private static void require(final boolean condition,final String message){if(!condition){throw new IllegalArgumentException(message);}}

	/*--------------------------------------------------------------*/
	/*----------------             Fields           ----------------*/
	/*--------------------------------------------------------------*/

	private final FamilyTailCascade.LoadedClassifier parent;
	private final Panel[] panels;
	private final int threads,inputThreads,minimum,maximum;
	private final PrintStream out;
	private final boolean ranks;
	private final long population;
	private final StructuralInputs inputs;
	private boolean started;
}
