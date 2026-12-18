package prot;

import java.io.IOException;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.concurrent.CompletableFuture;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.HashSet;

import map.IntHashMap;
import structures.ByteBuilder;
import shared.Shared;

/** Full-reference competition, with legacy projection or the full V19 family order.
 * Legacy new-only and masked winners contribute no tracked copy; there is no second-choice fallback.
 * @author Brian Bushnell, Yoimiya */
public final class MagQCExpandedAssignment{

	/** All three explicit options are required together; absence preserves the legacy path. */
	public static boolean configured(HashMap<String,String> options){
		if(options==null){throw new IllegalArgumentException("Assignment options are required");}
		int found=0;for(String key:KEYS){if(options.containsKey(key)){found++;}}
		if(found!=0 && found!=KEYS.length){throw new IllegalArgumentException("Expanded assignment requires expandedmodels, expandedmodelsha80 and expandedidentitysha80 together");}
		if(found>0){
			DigestSuffix.requireSuffix(options.get(KEYS[1]),KEYS[1]);
			DigestSuffix.requireSuffix(options.get(KEYS[2]),KEYS[2]);
		}
		return found>0;
	}

	static MagQCExpandedAssignment load(HashMap<String,String> options) throws IOException{
		if(!configured(options)){throw new IllegalArgumentException("Expanded assignment was not explicitly configured");}
		final Schema7FamilyAcceptanceLoader.FeatureLayout layout=Schema7FamilyAcceptanceLoader.loadFeatureLayout(
			need(options,"profile"),need(options,"profilesha80"),need(options,"roster"),need(options,"rolemanifest"),
			need(options,"familylist"),need(options,"familylistsha80"));
		if(layout.ids.length!=4537){throw new IllegalArgumentException("This experiment preserves exactly4537 old feature ranks");}
		final ProteinFamilyAssigner library=loadLibrary(options);
		final int[] ids=new int[library.familyCount()];final String[] reps=new String[ids.length];
		for(int i=0;i<ids.length;i++){ids[i]=library.familyId(i);reps[i]=library.representative(i);}
		return new MagQCExpandedAssignment(library,new Projection(layout.ids,layout.reps,layout.enabled,ids,reps),layout,loadCascade(options,library));
	}
	/**
	 * Census mode retains the full reference winner and never loads a historical feature layout.
	 *
	 * Authenticates the loaded full reference.
	 */
	static MagQCExpandedAssignment loadFullReference(HashMap<String,String> options) throws IOException{
		if(!configured(options)){throw new IllegalArgumentException("Full census requires the authenticated expanded reference");}
		final ProteinFamilyAssigner library=loadLibrary(options);
		return new MagQCExpandedAssignment(library,null,null,loadCascade(options,library));
	}

	/**
	 * V19's encoder selects its enabled ranks; assignment retains every competing family.
	 *
	 * Checks that the encoder identifies the same representative at every physical rank.
	 */
	static MagQCExpandedAssignment loadV19(HashMap<String,String> options) throws IOException{
		if(!MagQCNetworkHarness.v19Inputs(options)){
			throw new IllegalArgumentException("Full-family serving requires the explicit V19 input layout");
		}
		final MagQCExpandedAssignment assignment=loadFullReference(options);
		final HbmRosterLoader families=HbmRosterLoader.load(need(options,"familylist"));
		families.requireMatchesTrustedSha80(need(options,"familylistsha80"),"V19 serving family order");
		final String[] reference=new String[assignment.library.familyCount()];
		for(int i=0; i<reference.length; i++){reference[i]=assignment.library.representative(i);}
		requireFullReferenceOrder(families.repIdByRank,reference);
		return assignment;
	}

	/**
	 * Public for the rank-permutation fixture: raw assignment ranks index encoder counts.
	 *
	 * Requires the same representative identifier at every assignment and encoder rank.
	 */
	public static void requireFullReferenceOrder(final String[] families,final String[] reference){
		if(families==null || reference==null || families.length==0 || families.length!=reference.length){
			throw new IllegalArgumentException("V19 family list must cover every assignment rank");
		}
		for(int rank=0; rank<families.length; rank++){
			if(families[rank]==null || !families[rank].equals(reference[rank])){
				throw new IllegalArgumentException("V19 assignment/encoder family identity differs at rank "+rank);
			}
		}
	}
	private static ProteinFamilyAssigner loadLibrary(HashMap<String,String> options) throws IOException{
		final java.nio.file.Path directory=Paths.get(need(options,"expandedmodels"));
		final ProteinFamilyAssigner library=MagQCWholeGeneAssigner.enabled(options) ?
			ProteinFamilyAssigner.loadCascadeReference(directory) : ProteinFamilyAssigner.load(directory);
		if(library.familyCount()<1 || !library.modelPin().equals(need(options,"expandedmodelsha80")) ||
				!library.identityPin().equals(need(options,"expandedidentitysha80"))){
			throw new IllegalArgumentException("Expanded reference differs from the declared model or family identity");
		}
		return library;
	}
	private static MagQCWholeGeneAssigner loadCascade(final HashMap<String,String> options,final ProteinFamilyAssigner library)throws IOException{
		return MagQCWholeGeneAssigner.enabled(options) ? MagQCWholeGeneAssigner.load(library,options,Math.min(Shared.threads(),CASCADE_LOAD_THREADS)) : null;
	}
	private MagQCExpandedAssignment(ProteinFamilyAssigner library_,Projection projection_,Schema7FamilyAcceptanceLoader.FeatureLayout layout_,
			MagQCWholeGeneAssigner cascade_){
		assert(library_!=null && (projection_==null)==(layout_==null)) : "Projected inference needs its old layout; full census has neither projection nor old layout";
		library=library_;projection=projection_;layout=layout_;cascade=cascade_;
	}
	Worker newWorker(){return newWorker(1);}
	Worker newWorker(int queryThreads){return new Worker(queryThreads);}
	int familyCount(){return projection==null ? library.familyCount() : projection.familyCount();}
	ProteinFamilyAssigner reference(){return library;}
	void appendBindings(ByteBuilder out){
		assert(out!=null) : "Expanded assignment provenance belongs in the same completed panel report";
		if(cascade!=null){
			cascade.verify();
			out.append("#assignment_backend\tsaved_whole_gene_cascade\n#assignment_rule\t")
				.append(cascade.hbmOnly() ? "shared_direct_hbm" : "shared_ordinary_then_hbm").append("\n#expandedmodelsha80\t")
				.append(library.modelPin()).append("\n#expandedidentitysha80\t").append(library.identityPin())
				.append("\n#assignment_projection\t").append(projection==null ? "none" : "permanent_family_id_and_representative;new_or_masked_winner_has_no_feature;no_fallback").nl();
			cascade.appendBindings(out);
			return;
		}
		if(projection==null){
			out.append("#assignment_backend\tfull_reference\n#assignment_rule\t").append(ProteinFamilyAssigner.RULE)
				.append("\n#expandedmodelsha80\t").append(library.modelPin()).append("\n#expandedidentitysha80\t").append(library.identityPin())
				.append("\n#assignment_projection\tnone\n");
			return;
		}
		out.append("#assignment_backend\texpanded_reference_projected\n#assignment_rule\t").append(ProteinFamilyAssigner.RULE)
			.append("\n#expandedmodelsha80\t").append(library.modelPin()).append("\n#expandedidentitysha80\t").append(library.identityPin())
			.append("\n#feature_roster_sha80\t").append(layout.rosterPin).append("\n#feature_roles_sha80\t").append(layout.rolesPin)
			.append("\n#assignment_projection\tpermanent_family_id_and_representative;new_or_masked_winner_has_no_feature;no_fallback\n");
	}
	final class Worker{
		private Worker(int queryThreads_){
			assert(queryThreads_>=1) : "MagQCAssemblyBatch validates a positive single-genome worker count before construction: "+queryThreads_;
			queryThreads=queryThreads_;
			aligner=cascade==null ? library.newWorker() : null;
			cascadeWorker=cascade==null ? null : cascade.newWorker();
		}
		boolean usesCascade(){return cascadeWorker!=null;}
		boolean needsQueryMetrics(){return cascade!=null && cascade.needsQueryMetrics();}
		int familyCount(){return MagQCExpandedAssignment.this.familyCount();}
		void resetCensus(){
			resetCensus(null);
		}
		void resetCensus(final CensusSink sink_){
			if(projection!=null){throw new IllegalStateException("Census counters require unprojected full-reference assignment");}
			queries=assigned=0; sink=sink_;
			if(sink!=null){
				sink.reference(library,cascadeWorker!=null);
				if(cascadeWorker==null && candidates==null){candidates=new HbmCompetitiveGate.Candidates(50);}
			}
		}
		CensusSink censusSink(){return sink;}
		long queries(){return queries;}
		long assigned(){return assigned;}
		int assign(ProteinSequence protein){
			return assign(protein,null,null);
		}
		int assign(ProteinSequence protein, final AssignmentStats stats, final String binId){
			assert(protein!=null) : "Projection scores the exact caller translation, never a replacement query";
			if(cascadeWorker!=null){throw new IllegalStateException("Cascade assignment requires the retained raw caller translation");}
			final ProteinFamilyAssigner.Hit hit=aligner.assign(protein,sink==null ? null : candidates);
			if(sink!=null){
				sink.assignment(protein.id,hit.rank);
				sink.protein(protein,hit,candidates);
			}
			final int projected=projection==null ? hit.rank : projection.project(hit.rank);
			if(stats!=null){
				stats.record(binId,protein.id,hit.scored,hit.lengthRejected,hit.rank,hit.familyId,
					aligner.lastShortlistPosition(hit.rank),projected);
			}
			if(projection==null){queries++;if(hit.rank>=0){assigned++;}return hit.rank;}
			return projected;
		}
		/** The caller retains these exact bytes before its mutable translation buffer is reused. */
		int assignRaw(final ProteinSequence protein,final byte[] raw,final MagQCWholeGeneAssigner.QueryMetrics metrics){
			if(cascadeWorker==null || protein==null || raw==null){throw new IllegalStateException("Raw cascade assignment needs its configured worker and caller translation");}
			final int rank=cascadeWorker.assign(protein.id,raw,metrics);
			captureCascade(protein,rank);
			if(projection==null){queries++;if(rank>=0){assigned++;}return rank;}
			return projection.project(rank);
		}
		/** Publishes only the actual cascade winner, never fabricated F4 alignment evidence. */
		private void captureCascade(final ProteinSequence protein,final int rank){
			assert(cascadeWorker!=null && rank>=-1 && rank<library.familyCount()) :
				"The saved cascade returns a physical family rank or the explicit unassigned value";
			if(sink!=null){
				sink.assignment(protein.id,rank);
				sink.cascadeProtein(protein,rank,rank<0 ? -1 : library.familyId(rank));
			}
		}
		/**
		 * Computes into ordinal slots. The caller applies winning ranks in original order.
		 *
		 * Uses the bound projection when present. The query, raw-translation and optional
		 * metrics lists and their elements are borrowed until return. A null result
		 * directs the caller to the serial path.
		 */
		int[] assignRawParallel(ArrayList<ProteinSequence> proteins, ArrayList<byte[]> raw,
				ArrayList<MagQCWholeGeneAssigner.QueryMetrics> metrics){
			final int count=proteins.size(), threads=Math.min(queryThreads,count);
			if(threads<2){return null;}
			assert(cascadeWorker!=null && raw!=null && raw.size()==count && (metrics==null || metrics.size()==count)) :
				"Parallel assignment requires FastaInCacheRowBuilder's paired, ordered query arrays";
			final int batch=Math.min(MAX_ASSIGNMENT_BATCH,count/threads);
			final int[] ranks=new int[count];
			final AtomicInteger next=new AtomicInteger();
			final CompletableFuture<?>[] jobs=new CompletableFuture<?>[threads];
			int started=0;
			try{
				final boolean workerLocalScratch=Boolean.getBoolean("bbgap.assignment.workerLocalScratch");
				for(int worker=0; worker<threads; worker++){
					final MagQCWholeGeneAssigner.Worker prepared=workerLocalScratch ? null :
						worker==0 ? cascadeWorker : cascade.newWorker();
					jobs[worker]=CompletableFuture.runAsync(()->{
						// Keep the caller-allocated control and worker-local experiment in one build.
						final MagQCWholeGeneAssigner.Worker local=prepared==null ? cascade.newWorker() : prepared;
						for(int first=next.getAndAdd(batch); first<count; first=next.getAndAdd(batch)){
							final int end=Math.min(first+batch,count);
							for(int i=first; i<end; i++){
								final int rank=local.assign(proteins.get(i).id,raw.get(i),metrics==null ? null : metrics.get(i));
								ranks[i]=projection==null ? rank : projection.project(rank);
							}
						}
					}, task->new Thread(task,"prokcc-single-assignment").start());
					started++;
				}
			}catch(RuntimeException|Error failure){
				for(int i=0; i<started; i++){jobs[i].handle((ignored, problem)->null).join();}
				throw failure;
			}
			CompletableFuture.allOf(jobs).join();
			if(sink!=null){
				for(int i=0;i<count;i++){captureCascade(proteins.get(i),ranks[i]);}
			}
			if(projection==null){
				queries+=count;
				for(int rank:ranks){if(rank>=0){assigned++;}}
			}
			return ranks;
		}

		private static final int MAX_ASSIGNMENT_BATCH=16;
		private final int queryThreads;
		private final ProteinFamilyAssigner.Worker aligner;
		private final MagQCWholeGeneAssigner.Worker cascadeWorker;
		private long queries,assigned;
		private CensusSink sink;
		private HbmCompetitiveGate.Candidates candidates;
	}

	/** Worker-local accounting for optional baseline diagnostics on the ordinary batch path. */
	public static final class AssignmentStats{
		public AssignmentStats(){}
		void clearRows(){
			rows.clear();
		}
		public byte[] drainRows(){
			final byte[] out=rows.toBytes();
			rows.clear();
			return out;
		}
		public void record(final String binId, final String queryId, final int scored_, final int lengthRejected_,
				final int rank, final int familyId, final int shortlistPosition, final int projectedRank){
			if(binId==null || queryId==null){throw new IllegalArgumentException("Assignment audit rows require a bin and query");}
			if(scored_<0 || scored_>50 || lengthRejected_<0 || lengthRejected_>50 || scored_+lengthRejected_!=50){
				throw new IllegalStateException("The HBM competitive gate must account for exactly 50 shortlisted candidates");
			}
			if(shortlistPosition<0 || shortlistPosition>50 || ((rank>=0)!=(shortlistPosition>0))){
				throw new IllegalStateException("Winner position must be 1-50, or 0 only for a no-winner query");
			}
			queries++;
			totalScored+=scored_;
			totalLengthRejected+=lengthRejected_;
			scored[scored_]++;
			lengthRejected[lengthRejected_]++;
			winnerPosition[shortlistPosition]++;
			if(shortlistPosition>0){winners++;}else{noWinner++;}
			rows.append("query");
			appendField(rows,binId);
			appendField(rows,queryId);
			rows.tab().append(scored_).tab().append(lengthRejected_).tab().append(shortlistPosition);
			rows.tab().append(rank).tab().append(familyId).tab().append(projectedRank).nl();
		}
		void add(final AssignmentStats other){
			if(other==null){return;}
			queries+=other.queries; winners+=other.winners; noWinner+=other.noWinner;
			totalScored+=other.totalScored; totalLengthRejected+=other.totalLengthRejected;
			for(int i=0; i<scored.length; i++){
				scored[i]+=other.scored[i];
				lengthRejected[i]+=other.lengthRejected[i];
				winnerPosition[i]+=other.winnerPosition[i];
			}
		}
		void verify(){
			if(Math.multiplyExact(queries,50)!=totalScored+totalLengthRejected){
				throw new IllegalStateException("HBM gate totals do not conserve top50 accounting");
			}
			if(queries!=winners+noWinner){
				throw new IllegalStateException("Winner and no-winner totals do not conserve query count");
			}
		}
		public void appendSummary(final ByteBuilder out){
			verify();
			out.append("#summary_columns\trow_type\tmetric\tbucket\tcount\n");
			appendHistogram(out,"scored",scored);
			appendHistogram(out,"length_rejected",lengthRejected);
			appendHistogram(out,"winner_f4_position",winnerPosition);
			appendTotal(out,"queries",queries);
			appendTotal(out,"winners",winners);
			appendTotal(out,"no_winner",noWinner);
			appendTotal(out,"scored_total",totalScored);
			appendTotal(out,"length_rejected_total",totalLengthRejected);
			appendMean(out,"scored_mean",totalScored,queries);
			appendMean(out,"length_rejected_mean",totalLengthRejected,queries);
		}
		private static void appendHistogram(final ByteBuilder out, final String metric, final long[] counts){
			for(int i=0; i<counts.length; i++){
				if(counts[i]>0){out.append("histogram\t").append(metric).tab().append(i).tab().append(counts[i]).nl();}
			}
		}
		private static void appendTotal(final ByteBuilder out, final String metric, final long value){
			out.append("total\t").append(metric).append("\tNA\t").append(value).nl();
		}
		private static void appendMean(final ByteBuilder out, final String metric, final long total, final long count){
			out.append("mean\t").append(metric).append("\tNA\t");
			if(count<1){out.append("NA");}
			else{out.append(Double.toString(total/(double)count));}
			out.nl();
		}
		private static void appendField(final ByteBuilder out, final String value){
			out.tab();
			for(int i=0; i<value.length(); i++){
				final char c=value.charAt(i);
				// ByteBuilder.append(char) stores one byte; reject non-ASCII rather than truncate an identity.
				if(c<32 || c>=127){
					throw new IllegalArgumentException("Assignment audit identifiers must be line-safe ASCII");
				}
				out.append(c);
			}
		}
		private final ByteBuilder rows=new ByteBuilder(65536);
		private final long[] scored=new long[51];
		private final long[] lengthRejected=new long[51];
		private final long[] winnerPosition=new long[51];
		private long queries,winners,noWinner,totalScored,totalLengthRejected;
	}

	/** One per genome, owned by its calling worker. Feature callbacks occur before
	 * assignment callbacks. Copy original ORFs immediately and consume candidate
	 * scratch during protein(); neither mutable object may be retained by the sink.
	 * The exporter owns output closure after all batch workers have joined. */
	interface CensusSink extends FastaInCacheRowBuilder.GeneMapSink,FastaInCacheRowBuilder.RawTranslationSink{
		/** Called before source annotations; one shared reference supplies the physical vocabulary. */
		default void reference(ProteinFamilyAssigner library,boolean cascade){}
		/** Metrics are optional; sinks requesting them consume the span-bearing overload. */
		@Override default void protein(String contig,ProteinSequence query,byte[] raw){}
		void protein(ProteinSequence query,ProteinFamilyAssigner.Hit winner,HbmCompetitiveGate.Candidates candidates);
		default void cascadeProtein(ProteinSequence query,int rank,int familyId){
			throw new IllegalStateException("This census sink does not support winner-only cascade evidence");
		}
		/** Runs on the same worker after successful count checks, including zero-CDS genomes. */
		void endGenome();
	}

	/** Immutable mapping. Public for independent fixture oracles, not a synthetic assignment backend. */
	public static final class Projection{
		public Projection(int[] oldIds,String[] oldReps,boolean[] enabled,int[] newIds,String[] newReps){
			if(oldIds==null || oldReps==null || enabled==null || newIds==null || newReps==null || oldIds.length==0 ||
					oldIds.length!=oldReps.length || oldIds.length!=enabled.length || newIds.length!=newReps.length || newIds.length<oldIds.length){
				throw new IllegalArgumentException("Projection requires complete old/new identity arrays and old feature masks");
			}
			families=oldIds.length;ranks=new int[newIds.length];Arrays.fill(ranks,-1);
			final IntHashMap old=new IntHashMap(),seen=new IntHashMap();
			final HashSet<String> oldNames=new HashSet<String>(),newNames=new HashSet<String>();
			for(int i=0;i<oldIds.length;i++){
				if(oldIds[i]<0 || old.containsKey(oldIds[i]) || oldReps[i]==null || oldReps[i].isEmpty() || !oldNames.add(oldReps[i])){
					throw new IllegalArgumentException("Duplicate or invalid old family identity at rank "+i);
				}
				old.put(oldIds[i],i);
			}
			int covered=0;
			for(int i=0;i<newIds.length;i++){
				if(newIds[i]<0 || seen.containsKey(newIds[i]) || newReps[i]==null || newReps[i].isEmpty() || !newNames.add(newReps[i])){
					throw new IllegalArgumentException("Duplicate or invalid expanded family identity at rank "+i);
				}
				seen.put(newIds[i],i);final int rank=old.get(newIds[i]);
				if(rank>=0){
					if(!oldReps[rank].equals(newReps[i])){throw new IllegalArgumentException("Representative changed for permanent family "+newIds[i]);}
					covered++;if(enabled[rank]){ranks[i]=rank;}
				}else if(oldNames.contains(newReps[i])){throw new IllegalArgumentException("Old representative was rebound to a new permanent family ID");}
			}
			if(covered!=families){throw new IllegalArgumentException("Expanded reference is missing old family identities: "+covered+"/"+families);}
		}
		public int familyCount(){return families;}
		public int project(int winner){
			if(winner< -1 || winner>=ranks.length){throw new IllegalArgumentException("Expanded winner rank out of range: "+winner);}
			return winner<0 ? -1 : ranks[winner];
		}
		private final int families;private final int[] ranks;
	}
	private static String need(HashMap<String,String> options,String key){
		final String value=options.get(key);if(value==null || value.isEmpty()){throw new IllegalArgumentException("Missing "+key); }return value;
	}
	private static final String[] KEYS={"expandedmodels","expandedmodelsha80","expandedidentitysha80"};
	private static final int CASCADE_LOAD_THREADS=8;
	private final ProteinFamilyAssigner library;
	private final MagQCWholeGeneAssigner cascade;
	private final Projection projection;
	private final Schema7FamilyAcceptanceLoader.FeatureLayout layout;
}
