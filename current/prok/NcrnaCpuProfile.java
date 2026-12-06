package prok;

import java.lang.management.ManagementFactory;
import java.lang.management.ThreadMXBean;
import java.util.ArrayList;
import fileIO.ByteStreamWriter;
import structures.ByteBuilder;

/** Optional worker CPU counters. Stores no callers, models or scavengers.
 * Enabled only by -Dbbtools.diagnostic.ncrnaCpuOut=FILE.
 * @author Ganyu, Raiden */
public final class NcrnaCpuProfile {
	static final String PROPERTY="bbtools.diagnostic.ncrnaCpuOut";
	static final String OUTPUT=System.getProperty(PROPERTY);
	public static final int INIT=0, SCAVENGE=1, SHARED_SCAN=2, SSU_APPLY=3, SSU_FINISH=4, PATH=5, TRNA=6,
		ORF_GENERATION=7, CDS_SCORING=8, STAGE_COUNT=9;
	private static final Clock CLOCK=OUTPUT==null ? null : systemClock();
	public static boolean enabled(){return OUTPUT!=null;}
	/** Shared current-thread clock for disjoint kernel measurements inside a
	 * scavenger span. These details are subdivisions, never added to SCAVENGE. */
	public static long cpuNow(){return CLOCK==null ? -1 : CLOCK.cpu();}
	public static NcrnaCpuProfile create(int families){return enabled() ? new NcrnaCpuProfile(families, CLOCK) : null;}
	static void checkOutput(){if(enabled()){require(!OUTPUT.isEmpty(), "CPU profile output path must not be empty"); RrnaResourceIO.fresh(OUTPUT, SUFFIXES);}}
	private static Clock systemClock(){
		final ThreadMXBean bean=ManagementFactory.getThreadMXBean();
		require(bean.isCurrentThreadCpuTimeSupported(), "Requested ncRNA CPU profiling is unsupported by this JVM");
		if(!bean.isThreadCpuTimeEnabled()){bean.setThreadCpuTimeEnabled(true);}
		require(bean.getCurrentThreadCpuTime()>=0, "CPU clock must be available before workers start");
		return new Clock(){public long cpu(){return bean.getCurrentThreadCpuTime();}};
	}
	public interface Clock {long cpu();}
	public NcrnaCpuProfile(int families_, Clock clock_){
		require(families_>=0 && clock_!=null, "CPU profile requires a family count and supported clock");
		families=families_; clock=clock_; times=new long[(families+1)*STAGE_COUNT*2]; counts=new long[families*6]; details=new long[families*6];
		work=new NcrnaAlignmentWork[families+2];
		executionNames=new String[families];
		for(int i=0; i<work.length; i++){work[i]=new NcrnaAlignmentWork();}
	}
	public void begin(int family, int stage){
		assert(!active && !merged && family>=0 && family<=families && stage>=0 && stage<STAGE_COUNT
			&& (family==families ? stage>=SHARED_SCAN : stage<SHARED_SCAN))
			: shared.KillSwitch.assertDie("CPU spans must be disjoint family INIT/SCAVENGE or GLOBAL scan/SSU/path/CDS stages");
		final long thread=Thread.currentThread().getId();
		assert(owner==0 || owner==thread) : shared.KillSwitch.assertDie("One CPU profile belongs to one worker thread");
		owner=thread; slot=(family*STAGE_COUNT+stage)*2; active=true;
		cpuStart=clock.cpu();
		if(enabled()){
			final int target=stage==SCAVENGE ? family : stage==TRNA ? families : stage==SSU_APPLY ? families+1 : -1;
			kernelScope=target>=0;
			if(kernelScope){NcrnaAlignmentWork.enter(work[target]);}
		}
	}
	public void end(){
		final long cpu=clock.cpu();
		assert(active && owner==Thread.currentThread().getId() && cpuStart>=0 && cpu>=cpuStart)
			: shared.KillSwitch.assertDie("Current-thread CPU clocks must remain available and monotonic within a span");
		times[slot]+=cpu-cpuStart; times[slot+1]++; active=false;
		if(kernelScope){
			NcrnaAlignmentWork.leave();
			kernelScope=false;
		}
	}
	public void activity(int family, long alignments, long bases, long hbmCalls, long hbmBases, long hits, long windows){
		require(!active && !merged && family>=0 && family<families, "Read family activity only after worker termination");
		require(alignments>=0 && bases>=0 && hbmCalls>=0 && hbmBases>=0 && hits>=0 && windows>=0, "Family workload counters must be nonnegative");
		final int i=family*6;
		counts[i]=alignments; counts[i+1]=bases; counts[i+2]=hbmCalls; counts[i+3]=hbmBases; counts[i+4]=hits; counts[i+5]=windows;
	}
	public void merge(NcrnaCpuProfile other){
		require(other!=null && other!=this && !active && !other.active && !other.merged && families==other.families,
			"Merge each completed worker exactly once, preserving the family registry order");
		for(int i=0; i<times.length; i++){times[i]=Math.addExact(times[i], other.times[i]);}
		for(int i=0; i<counts.length; i++){counts[i]=Math.addExact(counts[i], other.counts[i]);}
		for(int i=0; i<details.length; i++){details[i]=Math.addExact(details[i], other.details[i]);}
		for(int i=0; i<work.length; i++){work[i].add(other.work[i]);}
		if(other.cmWork!=null){
			if(cmWork==null){cmWork=new long[other.cmWork.length];}
			for(int i=0; i<cmWork.length; i++){cmWork[i]=Math.addExact(cmWork[i], other.cmWork[i]);}
		}
		for(int i=0; i<families; i++){
			if(other.executionNames[i]==null){continue;}
			require(executionNames[i]==null || executionNames[i].equals(other.executionNames[i]),
				"Joined workers must agree on the actual execution scope name");
			executionNames[i]=other.executionNames[i];
		}
		if(other.clanWork!=null){
			if(clanWork==null){clanWork=new NcrnaAlignmentWork[]{new NcrnaAlignmentWork(), new NcrnaAlignmentWork(), new NcrnaAlignmentWork()};}
			for(int member=0; member<3; member++){clanWork[member].add(other.clanWork[member]);}
		}
		other.merged=true;
	}

	/** Resource identities and execution scopes differ only in explicit joint mode. */
	public void executionName(final int family, final String name){
		require(!active && !merged && family>=0 && family<families && "cobalamin_clan".equals(name),
			"Only an inactive combined clan scope may replace its main-slot execution label");
		executionNames[family]=name;
	}

	/** Read only after join. Repeated reads replace the same component references;
	 * merging copies counters, never retains a worker or its refinement contexts. */
	public void clanComponents(final NcrnaClanScavenger clan){
		require(!active && !merged && clan!=null, "Read combined kernel subdivisions only after the caller joins");
		clanWork=new NcrnaAlignmentWork[]{clan.memberWork(0), clan.memberWork(1), clan.memberWork(2)};
	}
	public void verification(int family, long alignmentCpu, long shortlistCpu, long hbmCpu, long lengthChecks, long lengthSkips, long spanRejects){
		require(!active && !merged && family>=0 && family<families, "Read verifier subdivisions only after worker termination");
		require(alignmentCpu>=0 && shortlistCpu>=0 && hbmCpu>=0 && lengthChecks>=lengthSkips && lengthSkips>=0 && spanRejects>=0,
			"Measured kernel time and model-length counts must be nonnegative and conserve considered models");
		final int i=family*6;details[i]=alignmentCpu;details[i+1]=shortlistCpu;details[i+2]=hbmCpu;
		details[i+3]=lengthChecks;details[i+4]=lengthSkips;details[i+5]=spanRejects;
	}
	/** Copy scalar endpoint subdivisions after join; never retain the caller or its resources. */
	public void cmEndpoints(final int family, final long[] values){
		if(values==null){return;}
		require(!active && !merged && family>=0 && family<families && values.length==CobalaminCmEndpointRefiner.COUNTER_COUNT,
			"Completed CM counters must bind one registered family and the declared scalar schema");
		for(final long value:values){require(value>=0, "CM stage counts and profiled CPU must be nonnegative");}
		if(cmWork==null){cmWork=new long[families*CobalaminCmEndpointRefiner.COUNTER_COUNT];}
		System.arraycopy(values, 0, cmWork, family*CobalaminCmEndpointRefiner.COUNTER_COUNT, CobalaminCmEndpointRefiner.COUNTER_COUNT);
	}
	/** Joined-worker INIT is index construction, not shared resource loading. */
	public long initializationCpu(int family){
		require(!active && !merged && family>=0 && family<families, "Read lazy INIT after join and before aggregate merge");
		return times[(family*STAGE_COUNT+INIT)*2];
	}
	void write(String path, ArrayList<NcrnaFamily> registry){
		require(registry.size()==families, "Family registry must not change before CPU report emission");
		final String[] names=new String[families];for(int i=0; i<families; i++){names[i]=registry.get(i).name;}
		write(path, names);
	}
	public void write(String path, String[] names){
		require(!active && !merged && names.length==families, "Only completed aggregate counters may be written");
		final String[] memberNames=names;
		names=names.clone();
		for(int i=0; i<families; i++){if(executionNames[i]!=null){names[i]=executionNames[i];}}
		RrnaResourceIO.fresh(path, SUFFIXES);
		final ByteStreamWriter out=RrnaResourceIO.writer(path); final ByteBuilder b=new ByteBuilder();
		try{
			out.println("# Diagnostic current-thread total CPU nanoseconds, not process user time; excludes other threads (GC/JIT/I/O). Clock overhead remains included.");
			out.println("# Stages are disjoint. GLOBAL scan/SSU/path are not allocated to families. SSU_APPLY includes eligibility checks; SSU_FINISH is final-path checking.");
			out.println("# ORF_GENERATION enumerates stop-delimited frames; CDS_SCORING includes start enumeration, scoring and frame-list sorting. Neither includes RNA or path selection.");
			out.println("# Family activity covers scavengers, excluding external SSU competition. Invocations count measured spans, including early returns.");
			out.println("family\tstage\tinvocations\tcpu_ns\talignments\taligned_bases\thbm_calls\thbm_bases\tseed_hits\twindows");
			for(int f=0; f<=families; f++){
				final String name=f==families ? "GLOBAL" : names[f];
				require(name!=null && name.indexOf('\t')<0 && name.indexOf('\n')<0, "Family name must fit one TSV cell");
				for(int stage=0; stage<STAGE_COUNT; stage++){
					if(f==families ? stage<SHARED_SCAN : stage>=SHARED_SCAN){continue;}
					final int i=(f*STAGE_COUNT+stage)*2;
					b.clear().append(name).tab().append(STAGES[stage]).tab().append(times[i+1]).tab().append(times[i]);
					for(int metric=0; metric<6; metric++){b.tab();if(stage==SCAVENGE){b.append(counts[f*6+metric]);}else{b.append("NA");}}
					out.print(b.nl());
				}
			}
		}finally{RrnaResourceIO.finish(out);}
		final ByteStreamWriter detail=RrnaResourceIO.writer(path+".verification.tsv");
		try{
			detail.println("# Legacy verifier subdivisions; HBM helper time includes its traceback and boundary kernels are incomplete here. Use .kernels.tsv for actual alignment CPU; never add either table to outer spans.");
			detail.println("family\talignment_cpu_ns\tshortlist_cpu_ns\thbm_cpu_ns\tlength_checked_models\tprealignment_length_skips\tpostalignment_span_rejects");
			for(int f=0; f<families; f++){b.clear().append(names[f]);for(int j=0; j<6; j++){b.tab().append(details[f*6+j]);}detail.print(b.nl());}
		}finally{RrnaResourceIO.finish(detail);}
		writeKernels(path+".kernels.tsv", names);
		writeWindows(path, names);
		writeProposals(path+".proposals.tsv", names);
		if(clanWork!=null){writeClanComponents(path+".clan_members.tsv", names);}
		if(cmWork!=null){writeCmEndpoints(path+".cm_endpoints.tsv", memberNames);}
	}
	private void writeCmEndpoints(final String path, final String[] names){
		require(cmWork!=null && cmWork.length==families*CobalaminCmEndpointRefiner.COUNTER_COUNT && names.length==families,
			"Endpoint subdivisions must retain the original family axis when shared-walk stage names change");
		final ByteStreamWriter out=RrnaResourceIO.writer(path);
		final ByteBuilder row=new ByteBuilder();
		try{
			out.println("# CM endpoint subdivisions of caller SCAVENGE CPU; do not add them to outer spans.");
			out.println("member\t"+CobalaminCmEndpointRefiner.COUNTER_HEADER);
			for(int family=0; family<families; family++){
				final int offset=family*CobalaminCmEndpointRefiner.COUNTER_COUNT;
				if(cmWork[offset]==0){continue;}
				row.clear().append(names[family]);
				for(int field=0; field<CobalaminCmEndpointRefiner.COUNTER_COUNT; field++){row.tab().append(cmWork[offset+field]);}
				out.print(row.nl());
			}
		}finally{RrnaResourceIO.finish(out);}
	}

	/** Member kernel rows subdivide one clan total; never add them to that total. */
	private void writeClanComponents(final String path, final String[] names){
		int slot=-1;
		for(int i=0; i<names.length; i++){if("cobalamin_clan".equals(names[i])){slot=i;}}
		require(slot>=0, "Member kernel subdivisions require the actual combined execution scope");
		final NcrnaAlignmentWork total=work[slot], sum=new NcrnaAlignmentWork();
		for(final NcrnaAlignmentWork component:clanWork){sum.add(component);}
		require(sum.logical==total.logical && sum.physical==total.physical && sum.hits==total.hits
			&& sum.modelBases==total.modelBases && sum.queryBases==total.queryBases
			&& sum.physicalModelBases==total.physicalModelBases && sum.cpuNanos==total.cpuNanos
			&& sum.hbmCalls==total.hbmCalls && sum.hbmCpuNanos==total.hbmCpuNanos,
			"Three member kernel subdivisions must conserve the single clan scope exactly, including winner refinement");
		final ByteStreamWriter out=RrnaResourceIO.writer(path);
		final ByteBuilder row=new ByteBuilder();
		final String[] members={"cobalamin_rf00174", "cobalamin_rf01482", "cobalamin_rf01689"};
		try{
			out.println("# Subdivisions of cobalamin_clan kernels, not additional work or outer CPU spans.");
			out.println("member\tlogical_alignments\tphysical_alignments\tcache_hits\tmodel_bases\tcandidate_bases\tphysical_model_bases\talignment_cpu_ns\thbm_calls\thbm_cpu_ns");
			for(int member=0; member<3; member++){
				final NcrnaAlignmentWork w=clanWork[member];
				out.print(row.clear().append(members[member]).tab().append(w.logical).tab().append(w.physical)
					.tab().append(w.hits).tab().append(w.modelBases).tab().append(w.queryBases)
					.tab().append(w.physicalModelBases).tab().append(w.cpuNanos)
					.tab().append(w.hbmCalls).tab().append(w.hbmCpuNanos).nl());
			}
		}finally{RrnaResourceIO.finish(out);}
	}

	/** Only the existing experimental acceptance handoff supplies these events.
	 * Ordinary accepts are unclassified; an empty table does not mean no accepts.
	 * These counters precede deduplication/path selection and are not final calls. */
	private void writeProposals(final String path, final String[] names){
		final ByteStreamWriter out=RrnaResourceIO.writer(path);
		final ByteBuilder b=new ByteBuilder();
		try{
			out.println("# Experimental verifier acceptance events before candidate resolution and final path selection; repeated windows/retries are separate events, not unique loci.");
			out.println("# Ordinary/public accepts have no proposal classification. Missing rows mean no classified experimental events, not absence of ordinary accepts.");
			out.println("family\tfirst_proposal_stream\tnative_support\texperimental_verifier_accept_events");
			for(int family=0; family<families; family++){
				for(int stream=0; stream<3; stream++){
					for(int support=0; support<3; support++){
						final long count=work[family].proposalCount(stream, support);
						require(count>=0, "Merged experimental acceptance counts cannot become negative");
						if(count==0){continue;}
						require((stream==2)==(support==2), "Only sketch-only ordering has unmeasured native support");
						b.clear().append(names[family]).tab().append(PROPOSAL_STREAMS[stream])
							.tab().append(PROPOSAL_SUPPORT[support]).tab().append(count).nl();
						out.print(b);
					}
				}
			}
		}finally{RrnaResourceIO.finish(out);}
	}

	/** Generic scheduled-window work includes all nested primary/rescue/refinement
	 * kernels. Other routes remain explicit outside-window totals, not lost counts. */
	private void writeWindows(final String path, final String[] names){
		final ByteStreamWriter summary=RrnaResourceIO.writer(path+".windows.tsv");
		final ByteStreamWriter histogram=RrnaResourceIO.writer(path+".window_hist.tsv");
		final ByteBuilder b=new ByteBuilder();
		try{
			summary.println("family\twindows\twindow_logical\twindow_physical\toutside_window_logical\toutside_window_physical\tlogical_mean\tlogical_p50\tlogical_p95\tlogical_max\tphysical_mean\tphysical_p50\tphysical_p95\tphysical_max\tgeneric_ranking_queries\tqueries_with_undefined_non_N");
			histogram.println("family\tkind\talignments_per_window\twindows");
			for(int family=0; family<work.length; family++){
				final NcrnaAlignmentWork w=work[family];
				final String name=family<families ? names[family] : family==families ? "tRNA" : "SSU_competition";
				long logicalWindows=0, physicalWindows=0, requests=0, executions=0;
				for(int bin=0; bin<w.windowBins(); bin++){
					final long logicalCount=w.windowCount(true, bin), physicalCount=w.windowCount(false, bin);
					require(logicalCount>=0 && physicalCount>=0, "Joined window histogram counts cannot overflow or become negative");
					logicalWindows=Math.addExact(logicalWindows, logicalCount);
					physicalWindows=Math.addExact(physicalWindows, physicalCount);
					requests=Math.addExact(requests, Math.multiplyExact((long)bin, logicalCount));
					executions=Math.addExact(executions, Math.multiplyExact((long)bin, physicalCount));
					for(int kind=0; kind<2; kind++){
						final long count=kind==0 ? logicalCount : physicalCount;
						if(count>0){histogram.print(b.clear().append(name).tab().append(kind==0 ? "LOGICAL" : "PHYSICAL").tab().append(bin).tab().append(count).nl());}
					}
				}
				require(logicalWindows==w.windows && physicalWindows==w.windows && requests==w.windowLogical
					&& executions==w.windowPhysical && requests<=w.logical && executions<=w.physical,
					"Window histograms must conserve all observed windows and their exact logical/physical work");
				if("cobalamin_rf00174".equals(name) || "cobalamin_clan".equals(name)){
					require(w.windows==counts[family*6+5],
						"RF00174 histogram units must match every scheduled window; direct oracle work remains outside-window work");
				}
				b.clear().append(name).tab().append(w.windows).tab().append(requests).tab().append(executions)
					.tab().append(w.logical-requests).tab().append(w.physical-executions);
				for(int kind=0; kind<2; kind++){
					if(w.windows==0){b.append("\tNA\tNA\tNA\tNA");}
					else{
						b.tab().appendSci((double)(kind==0 ? requests : executions)/w.windows, 16);
						b.tab().append(w.windowPercentile(kind==0, 50)).tab().append(w.windowPercentile(kind==0, 95))
							.tab().append(w.windowPercentile(kind==0, 100));
					}
				}
				require(w.rankingQueries>=w.undefinedRankingQueries && w.undefinedRankingQueries>=0,
					"Alphabet attribution counts generic query invocations, never more undefined queries than total queries");
				summary.print(b.tab().append(w.rankingQueries).tab().append(w.undefinedRankingQueries).nl());
			}
		}finally{
			RrnaResourceIO.finish(summary);
			RrnaResourceIO.finish(histogram);
		}
	}
	/** Borrowed counters are read on their worker between calls, or after join. */
	public NcrnaAlignmentWork alignmentWork(final int family){
		require(!merged && family>=0 && family<families, "Select one current generic family for policy deltas");
		return work[family];
	}

	/** Kernel requests are a separate census, never added to outer stage spans or
	 * legacy verifier counters. Unknown legacy PGM RNA coverage stays explicit.
	 */
	private void writeKernels(final String path, final String[] names){
		final ByteStreamWriter out=RrnaResourceIO.writer(path);
		final ByteBuilder b=new ByteBuilder();
		try{
			out.println("# Logical requests include exact cache hits; physical requests and CPU exclude them. CPU clock overhead remains included.");
			out.println("# Model bases count the actual model operand; candidate bases are separate. Child 16S requests are already in their parent's row.");
			out.println("# Legacy PGM RNA kernels are not instrumented: 16S="+ProkObject.call16S+" 23S="+ProkObject.call23S+" 5S="+ProkObject.call5S+" 18S="+ProkObject.call18S
				+" tRNA_without_library="+(ProkObject.calltRNA && GeneCaller.trnaLibrary==null));
			out.println("# Optional CM and protein-support alignment engines are outside this consensus-kernel report.");
			out.println("family\tlogical_alignments\tphysical_alignments\tcache_hits\tmodel_bases\tcandidate_bases\tphysical_model_bases\talignment_cpu_ns\thbm_calls\thbm_cpu_ns");
			for(int i=0; i<work.length; i++){
				final NcrnaAlignmentWork w=work[i];
				require(w.logical==w.physical+w.hits && w.cpuNanos>=0 && w.modelBases>=w.physicalModelBases,
					"Actual kernel execution and cache reuse must conserve logical requests and model bases");
				b.clear();
				BuildNcrnaReference.field(b, i<families ? names[i] : i==families ? "tRNA" : "SSU_competition");
				b.tab().append(w.logical).tab().append(w.physical).tab().append(w.hits)
					.tab().append(w.modelBases).tab().append(w.queryBases).tab().append(w.physicalModelBases)
					.tab().append(w.cpuNanos).tab().append(w.hbmCalls).tab().append(w.hbmCpuNanos).nl();
				out.print(b);
			}
		}finally{RrnaResourceIO.finish(out);}
	}

	static void require(boolean ok, String message){if(!ok){throw new IllegalArgumentException(message);}}
	private static final String[] STAGES={"INIT", "SCAVENGE", "SHARED_SEED_SCAN", "SSU_APPLY", "SSU_FINISH", "FIND_PATH", "TRNA", "ORF_GENERATION", "CDS_SCORING"};
	private static final String[] SUFFIXES={"", ".verification.tsv", ".kernels.tsv", ".windows.tsv", ".window_hist.tsv", ".proposals.tsv", ".clan_members.tsv", ".cm_endpoints.tsv"};
	private static final String[] PROPOSAL_STREAMS={"native", "sketch", "sketch_only"};
	private static final String[] PROPOSAL_SUPPORT={"BELOW_SHIPPED_FLOOR_2", "AT_LEAST_SHIPPED_FLOOR_2", "NA"};
	final int families;
	final long[] times, counts, details;
	private final Clock clock;
	private long owner, cpuStart;
	private int slot;
	private boolean active, merged, kernelScope;
	private final NcrnaAlignmentWork[] work;
	private final String[] executionNames;
	private NcrnaAlignmentWork[] clanWork;
	private long[] cmWork;
}
