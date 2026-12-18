package prot;

import java.util.ArrayList;
import java.util.HashMap;

import cardinality.DynamicDemiLog;
import clade.Clade;
import clade.CladeSearcher;
import clade.SendClade;
import fileIO.FileFormat;
import fileIO.ByteFile1;
import parse.Parse;
import prok.CallGenes;
import prok.GeneModel;
import stream.Read;
import stream.StreamerFactory;
import structures.ByteBuilder;
import structures.IntList;
import structures.LongList;
import bin.AdjustEntropy;
import tracker.EntropyTracker;

/**
 * Converts one assembly into the same sufficient statistics used by prepared-input inference.
 * Taxonomy comes from one QuickClade request, never from contig identifiers.
 * @author Yoimiya
 */
public final class MagQCAssemblyInput {

	private MagQCAssemblyInput(){}

	/** Loads the bound assignment resources, classifies once, and calls the predicted-phylum model. */
	static MagQCPreparedBin build(HashMap<String,String> options){
		final Taxonomy supplied=overrideTaxonomy(options);
		final String id=required(options, "binid");
		if(id.indexOf('\t')>=0 || id.indexOf('\n')>=0 || id.indexOf('\r')>=0){
			throw new IllegalArgumentException("binid must fit one TSV field");
		}
		final String mode=options.containsKey("pgmmode") ? required(options, "pgmmode") : "taxonomy";
		if(!mode.equals("taxonomy") && !mode.equals("default")){
			throw new IllegalArgumentException("pgmmode must be taxonomy or default");
		}
		final int passes=options.containsKey("passes") ? Integer.parseInt(required(options, "passes")) : 1;
		if(passes<1){throw new IllegalArgumentException("passes must be positive");}
		final ProteinSearcher.AssignPolicy policy=ProteinSearcher.AssignPolicy.valueOf(required(options, "policy"));
		final int lookahead=Integer.parseInt(required(options, "lookahead"));
		ProteinSearcher.validateLookahead(policy, lookahead);
		final ProteinSearcher.AssignmentBinding binding=loadBinding(options);
		final ArrayList<Read> contigs=readContigs(required(options, "fasta"));
		if(supplied==null && localTaxonomy(options)){MagQCNetworkHarness.pinned(options, "taxsketch", "taxsketchsha80");}
		final Taxonomy taxonomy=supplied==null ? classify(contigs, options) : supplied;
		final GeneModel pgm=mode.equals("default") ? GeneCallAdapter.defaultModel() :
			CallGenes.getPhylumPGM(taxonomy.phylum.equals("unknown") ? null : taxonomy.phylum);
		final ProteinSearcher searcher=new ProteinSearcher();
		searcher.aligner="d55";
		final MagQCPreparedBin result=FastaInCacheRowBuilder.buildPreparedBin(contigs, id,
			taxonomy.status, taxonomy.domain, taxonomy.phylum, pgm, passes, binding, searcher, policy, lookahead);
		options.put("pgmmode", mode); options.put("passes", Integer.toString(passes));
		options.put("qc_status", taxonomy.status); options.put("qc_domain", taxonomy.domain);
		options.put("qc_phylum", taxonomy.phylum);
		return result;
	}

	/** Loads one immutable assignment binding shared by all bins in a dedicated batch. */
	static ProteinSearcher.AssignmentBinding loadBinding(HashMap<String,String> options){
		final String profile=required(options, "profile");
		final String profilePin=required(options, "profilesha80");
		if(!profilePin.matches("[0-9a-f]{20}") || !profilePin.equals(MagQCTextResource.sha80(profile))){
			throw new IllegalArgumentException("Assignment profile sha80 mismatch");
		}
		final ProteinSearcher.AssignmentBinding binding=ProteinSearcher.AssignmentBinding.loadSchema7(
			profile, profilePin, required(options, "roster"), required(options, "ref"),
			required(options, "rolemanifest"), required(options, "core"),
			required(options, "coveringsets"), required(options, "sidecar"),
			required(options, "hbmbundle"), required(options, "hbmprovenance"));
		final HbmRosterLoader features=HbmRosterLoader.load(required(options, "familylist"));
		if(features.size()!=binding.familyCount()){
			throw new IllegalArgumentException("Assignment and subnet family counts differ");
		}
		for(int rank=0; rank<features.size(); rank++){
			if(!features.repIdByRank[rank].equals(binding.repId(rank))){
				throw new IllegalArgumentException("Assignment/subnet representative mismatch at rank "+rank);
			}
		}
		return binding;
	}

	/** Reads a complete assembly through the native single-reader FASTA path. */
	static ArrayList<Read> readContigs(String path){
		return readContigs(path,false);
	}

	/**
	 * Parallel source loaders explicitly own synchronous readers; legacy callers keep factory selection.
	 *
	 * The synchronous parser closes its dedicated byte reader.
	 */
	static ArrayList<Read> readContigs(final String path,final boolean synchronous){
		final FileFormat input=FileFormat.testInput(path, FileFormat.FASTA, null, !synchronous, true);
		if(!input.fasta()){throw new IllegalArgumentException("fasta= requires an assembly FASTA");}
		final ArrayList<Read> contigs=synchronous ? MagQCCoordinateTable.readFasta(input,new ByteFile1(input))
			: StreamerFactory.getReads(-1, false, input, null, null, null);
		if(contigs.isEmpty()){throw new IllegalArgumentException("Assembly FASTA contains no contigs");}
		return contigs;
	}

	/**
	 * Resolves an explicit offline override without a server call or header-derived TID.
	 * A phylum requires its domain; domain-only overrides retain unknown phylum.
	 */
	public static Taxonomy overrideTaxonomy(HashMap<String,String> options){
		assert(options!=null) : "Taxonomy selection requires the parsed assembly configuration";
		if(!options.containsKey("taxdomain") && !options.containsKey("taxphylum")){return null;}
		final String value=required(options, "taxdomain");
		final String domain=value.equalsIgnoreCase("Bacteria") ? "Bacteria" :
			value.equalsIgnoreCase("Archaea") ? "Archaea" : null;
		if(domain==null){throw new IllegalArgumentException("taxdomain requires Bacteria or Archaea");}
		final String phylum=options.containsKey("taxphylum") ? required(options, "taxphylum") : "unknown";
		for(int i=0; i<phylum.length(); i++){
			if(Character.isISOControl(phylum.charAt(i))){throw new IllegalArgumentException("taxphylum must fit one TSV field");}
		}
		if(!phylum.equals(phylum.trim())){throw new IllegalArgumentException("taxphylum has leading or trailing whitespace");}
		return new Taxonomy(domain, phylum);
	}

	/** Uses the C1 CallGenes request recipe; all classification precedes MAG-QC network loading. */
	public static Taxonomy classify(ArrayList<Read> contigs, String address){
		synchronized(Clade.class){
			try(SketchSession session=openSketchSession()){return session.classify(contigs, address);}
		}
	}

	/** Uses the configured whole-bin QuickClade transport and immutable search policy. */
	static Taxonomy classify(ArrayList<Read> contigs, HashMap<String,String> options){
		synchronized(Clade.class){
			try(SketchSession session=openSketchSession(normalSearch(options))){return session.classify(contigs, options);}
		}
	}

	/**
	 * Fixes the C1 sketch recipe once, before batch taxonomy workers start. The
	 * dedicated client JVM must not run unrelated Clade configuration concurrently.
	 * Classification finishes before subnet initialization and gene-model loading.
	 */
	public static SketchSession openSketchSession(){
		return openSketchSession(false);
	}

	/** Fixes one immutable search policy for every worker in this C1 sketch session. */
	public static SketchSession openSketchSession(boolean normalSearch){
		synchronized(Clade.class){
			if(activeSketchSession!=null){throw new IllegalStateException("A taxonomy sketch session is already active");}
			final SketchSettings previous=new SketchSettings();
			try{
				Clade.MAKE_DDLS=true; Clade.DDL_K=25; Clade.DDL_BUCKETS=32768; Clade.DDL_SEED=12345L;
				DynamicDemiLog.setExponent(5);
				if(AdjustEntropy.kLoaded!=4 || AdjustEntropy.wLoaded!=150){AdjustEntropy.load(4, 150);}
				activeSketchSession=new SketchSession(previous, normalSearch);
				return activeSketchSession;
			}catch(RuntimeException e){previous.close(); throw e;}
			catch(Error e){previous.close(); throw e;}
		}
	}

	/** Owns setup/restoration; per-bin sketch arrays and entropy counters are private. */
	public static final class SketchSession implements AutoCloseable{
		private SketchSession(SketchSettings previous_, boolean normalSearch_){
			previous=previous_; normalSearch=normalSearch_;
		}

		/** Sends the same one-query C1 wire request as the legacy single-bin path. */
		Taxonomy classify(ArrayList<Read> contigs, String address){
			return classify(request(contigs), address);
		}

		/**
		 * A completed request needs only the immutable search policy and can outlive the sketch session.
		 *
		 * The completed request carries its serialized payload and expected counts.
		 */
		Taxonomy classify(SketchRequest request, String address){
			final String endpoint=address==null || address.equals("refseq") ? null : address;
			if(endpoint!=null && endpoint.isEmpty()){throw new IllegalArgumentException("Empty taxaddress");}
			final String response=SendClade.sendMessage(request.bytes, endpoint, false);
			return parseResponse(machineBody(response), request.bases, request.contigs);
		}

		/** Classifies a whole bin through HTTP or a pinned local QuickClade index. */
		Taxonomy classify(ArrayList<Read> contigs, HashMap<String,String> options){
			if(!localTaxonomy(options)){return classify(contigs, options==null ? null : options.get("taxaddress"));}
			final Clade query=query(contigs);
			final ArrayList<Clade> queries=new ArrayList<Clade>(1);
			queries.add(query);
			persistentLocalDDL=true;
			final String response=CladeSearcher.classifyLocalMachine(queries, required(options, "taxsketch"), LOCAL_DDL_BUCKETS, normalSearch);
			return parseResponse(machineBody(response), query.monomerSum(), contigs.size(), true);
		}

		/** Classifies qualifying contigs in base-bounded network batches; short contigs stay null. */
		Taxonomy[] classifyContigs(ArrayList<Read> contigs, int minLength, long batchBases, String address){
			final String endpoint=address==null || address.equals("refseq") ? null : address;
			if(endpoint!=null && endpoint.isEmpty()){throw new IllegalArgumentException("Empty taxaddress");}
			if(minLength<1 || batchBases<1){throw new IllegalArgumentException("Invalid per-contig QuickClade thresholds");}
			if(contigs==null || contigs.isEmpty()){throw new IllegalArgumentException("QuickClade requires contigs");}
			final Taxonomy[] result=new Taxonomy[contigs.size()];
			final ArrayList<Clade> queries=new ArrayList<Clade>();
			final LongList queryBases=new LongList();
			final IntList indexes=new IntList();
			long pendingBases=0;
			for(int i=0; i<contigs.size(); i++){
				final Read contig=contigs.get(i);
				if(contig==null || contig.bases==null || contig.bases.length==0){
					throw new IllegalArgumentException("Empty/null assembly contig");
				}
				if(contig.length()<minLength){continue;}
				final Clade query=oneContigQuery(contig);
				queries.add(query);
				queryBases.add(query.monomerSum());
				indexes.add(i);
				pendingBases+=contig.length();
				if(pendingBases>=batchBases){
					classifyContigBatch(queries, queryBases, indexes, result, endpoint);
					pendingBases=0;
				}
			}
			if(!queries.isEmpty()){classifyContigBatch(queries, queryBases, indexes, result, endpoint);}
			return result;
		}

		/** Classifies qualifying contigs through either HTTP or pinned local QuickClade. */
		Taxonomy[] classifyContigs(ArrayList<Read> contigs, int minLength, long batchBases, HashMap<String,String> options){
			if(!localTaxonomy(options)){
				return classifyContigs(contigs, minLength, batchBases, options==null ? null : options.get("taxaddress"));
			}
			if(minLength<1 || batchBases<1){throw new IllegalArgumentException("Invalid per-contig QuickClade thresholds");}
			if(contigs==null || contigs.isEmpty()){throw new IllegalArgumentException("QuickClade requires contigs");}
			final Taxonomy[] result=new Taxonomy[contigs.size()];
			final ArrayList<Clade> queries=new ArrayList<Clade>();
			final LongList queryBases=new LongList();
			final IntList indexes=new IntList();
			long pendingBases=0;
			for(int i=0; i<contigs.size(); i++){
				final Read contig=contigs.get(i);
				if(contig==null || contig.bases==null || contig.bases.length==0){
					throw new IllegalArgumentException("Empty/null assembly contig");
				}
				if(contig.length()<minLength){continue;}
				final Clade query=oneContigQuery(contig);
				queries.add(query);
				queryBases.add(query.monomerSum());
				indexes.add(i);
				pendingBases+=contig.length();
				if(pendingBases>=batchBases){
					classifyLocalContigBatch(queries, queryBases, indexes, result, options);
					pendingBases=0;
				}
			}
			if(!queries.isEmpty()){classifyLocalContigBatch(queries, queryBases, indexes, result, options);}
			return result;
		}

		/** Flushes the queued one-contig queries as a single QuickClade request. */
		private void classifyContigBatch(ArrayList<Clade> queries, LongList queryBases,
				IntList indexes, Taxonomy[] result, String endpoint){
			final BatchSketchRequest request=batchRequest(queries, queryBases);
			final String response=SendClade.sendMessage(request.bytes, endpoint, false);
			final Taxonomy[] called=parseResponses(machineBody(response), request.bases, request.contigs, true);
			for(int i=0; i<called.length; i++){result[indexes.get(i)]=called[i];}
			queries.clear(); queryBases.clear(); indexes.clear();
		}

		/** Flushes one-contig queries through a pinned local QuickClade index. */
		private void classifyLocalContigBatch(ArrayList<Clade> queries, LongList queryBases,
				IntList indexes, Taxonomy[] result, HashMap<String,String> options){
			final long[] bases=new long[queries.size()], counts=new long[queries.size()];
			for(int i=0; i<queries.size(); i++){
				bases[i]=queryBases.get(i);
				counts[i]=1;
			}
			persistentLocalDDL=true;
			final String response=CladeSearcher.classifyLocalMachine(queries, required(options, "taxsketch"), LOCAL_DDL_BUCKETS, normalSearch);
			final Taxonomy[] called=parseResponses(machineBody(response), bases, counts, true);
			for(int i=0; i<called.length; i++){result[indexes.get(i)]=called[i];}
			queries.clear(); queryBases.clear(); indexes.clear();
		}

		/** Builds one machine query whose taxonomy will drive only this contig's PGM. */
		private Clade oneContigQuery(Read contig){
			synchronized(Clade.class){
				if(activeSketchSession!=this){throw new IllegalStateException("Taxonomy sketch session is closed");}
				active++; peak=Math.max(peak, active);
			}
			try{
				final Clade query=new Clade(0, 0, QUERY_NAME);
				query.add(contig.bases, new EntropyTracker(4, 150, false));
				query.finish();
				return query;
			}finally{
				synchronized(Clade.class){active--;}
			}
		}

		/** Serializes an ordered batch of already-finished one-contig queries. */
		private BatchSketchRequest batchRequest(ArrayList<Clade> queries, LongList queryBases){
			synchronized(Clade.class){
				if(activeSketchSession!=this){throw new IllegalStateException("Taxonomy sketch session is closed");}
				active++; peak=Math.max(peak, active);
			}
			try{
				if(queries.isEmpty()){throw new IllegalArgumentException("QuickClade requires queries");}
				final long[] bases=new long[queries.size()], counts=new long[queries.size()];
				for(int i=0; i<queries.size(); i++){
					bases[i]=queryBases.get(i);
					counts[i]=1;
				}
				return new BatchSketchRequest(SendClade.toMessage(queries, true, 1, false, false, 1, 1, normalSearch),
					bases, counts);
			}finally{
				synchronized(Clade.class){active--;}
			}
		}

		/**
		 * Serializes while the recipe is fixed. Network I/O and response parsing no
		 * longer depend on sketch globals and need not hold their configuration lock.
		 */
		public SketchRequest request(ArrayList<Read> contigs){
			final Clade query=query(contigs);
			return request(query, contigs.size());
		}

		/** Builds and finishes one whole-assembly query under the fixed C1 recipe. */
		private Clade query(ArrayList<Read> contigs){
			synchronized(Clade.class){
				if(activeSketchSession!=this){throw new IllegalStateException("Taxonomy sketch session is closed");}
				active++; peak=Math.max(peak, active);
			}
			try{
				if(contigs==null || contigs.isEmpty()){throw new IllegalArgumentException("QuickClade requires contigs");}
				final Clade query=new Clade(0, 0, QUERY_NAME);
				final EntropyTracker entropy=new EntropyTracker(4, 150, false);
				for(Read r:contigs){
					if(r==null || r.bases==null || r.bases.length==0){
						throw new IllegalArgumentException("Empty/null assembly contig");
					}
					query.add(r.bases, entropy);
				}
				query.finish();
				return query;
			}finally{
				synchronized(Clade.class){active--;}
			}
		}

		/** Serializes one already-finished query with the session's search policy. */
		private SketchRequest request(Clade query, long contigs){
			synchronized(Clade.class){
				if(activeSketchSession!=this){throw new IllegalStateException("Taxonomy sketch session is closed");}
				active++; peak=Math.max(peak, active);
			}
			try{
				final ArrayList<Clade> queries=new ArrayList<Clade>(1); queries.add(query);
				final byte[] bytes=SendClade.toMessage(queries, true, 1, false, false, 1, 1, normalSearch);
				// Native transport includes undefined monomers in the echoed Q_Bases.
				return new SketchRequest(bytes, query.monomerSum(), contigs);
			}finally{
				synchronized(Clade.class){active--;}
			}
		}

		/** Rejects an unacknowledged normal request instead of silently accepting legacy search. */
		private String machineBody(String response){
			return normalSearch ? SendClade.requireNormalAck(response) : response;
		}

		/** Diagnostic overlap count; it is not a throughput measurement. */
		public int peakWorkers(){synchronized(Clade.class){return peak;}}

		/** Restores prior settings only after the caller has joined sketch workers. */
		@Override public void close(){
			synchronized(Clade.class){
				if(activeSketchSession!=this){return;}
				if(active!=0){throw new IllegalStateException("Cannot close taxonomy session with active sketch workers");}
				try{previous.close(persistentLocalDDL);}finally{activeSketchSession=null;}
			}
		}

		private final SketchSettings previous;
		private final boolean normalSearch;
		private boolean persistentLocalDDL;
		private int active, peak;
	}

	/** Fully serialized request: no mutable Clade instance escapes to a later phase. */
	public static final class SketchRequest{
		SketchRequest(byte[] bytes_, long bases_, long contigs_){
			assert(bytes_!=null && bytes_.length>0 && bases_>0 && contigs_>0) :
				"A serialized nonempty assembly must carry bytes and echoed query counts";
			bytes=bytes_; bases=bases_; contigs=contigs_;
		}
		public final byte[] bytes;
		public final long bases, contigs;
	}

	/** Fully serialized multi-query request plus the expected echo counts per query. */
	static final class BatchSketchRequest{
		BatchSketchRequest(byte[] bytes_, long[] bases_, long[] contigs_){
			assert(bytes_!=null && bytes_.length>0 && bases_!=null && contigs_!=null &&
				bases_.length==contigs_.length && bases_.length>0) :
				"A serialized nonempty batch must carry bytes and echoed query counts";
			bytes=bytes_; bases=bases_; contigs=contigs_;
		}
		final byte[] bytes;
		final long[] bases, contigs;
	}

	/** The same five restored globals as the original single-bin classifier. */
	private static final class SketchSettings implements AutoCloseable{
		@Override public void close(){close(false);}
		/** A loaded local index must retain the exponent used to interpret its sketches. */
		void close(boolean keepDemiLogExponent){
			Clade.MAKE_DDLS=ddl; Clade.DDL_K=k; Clade.DDL_BUCKETS=buckets; Clade.DDL_SEED=seed;
			if(!keepDemiLogExponent){DynamicDemiLog.setExponent(exponent);}
		}
		private final boolean ddl=Clade.MAKE_DDLS;
		private final int k=Clade.DDL_K, buckets=Clade.DDL_BUCKETS, exponent=DynamicDemiLog.exponentBits();
		private final long seed=Clade.DDL_SEED;
	}

	private static SketchSession activeSketchSession;

	/**
	 * Accepts exactly one machine query and at most one result. A bare #Query1 is a genuine no-hit;
	 * null, error text, extra results and malformed rows are failures, never missing taxonomy.
	 * The lineage field is found independently of optional SSU/sketch columns. Confidence is not
	 * a taxonomy filter: C1 used the returned reference lineage, not ConfLevel/Confidence.
	 */
	public static Taxonomy parseResponse(String response, long bases, long contigs){
		return parseResponses(response, new long[]{bases}, new long[]{contigs})[0];
	}

	/** The legacy local-mode flag is retained; all transports project domain-absent lineages to unknown. */
	public static Taxonomy parseResponse(String response, long bases, long contigs, boolean isolatedPhylumUnknown){
		return parseResponses(response, new long[]{bases}, new long[]{contigs}, isolatedPhylumUnknown)[0];
	}

	/** Accepts ordered machine queries and at most one result per query. */
	static Taxonomy[] parseResponses(String response, long[] bases, long[] contigs){
		return parseResponses(response, bases, contigs, false);
	}

	/** Legacy local-mode flag retained for callers; taxonomy projection is transport-independent. */
	public static Taxonomy[] parseResponses(String response, long[] bases, long[] contigs, boolean isolatedPhylumUnknown){
		if(bases==null || contigs==null || bases.length!=contigs.length || bases.length<1){
			throw malformed("invalid expected counts");
		}
		if(response==null || response.isEmpty()){throw malformed("empty server response");}
		final String[] lines=response.split("\n", -1);
		final Taxonomy[] taxonomies=new Taxonomy[bases.length];
		int query=-1;
		boolean result=false;
		for(String raw:lines){
			final String line=raw.endsWith("\r") ? raw.substring(0, raw.length()-1) : raw;
			if(line.isEmpty()){continue;}
			if(line.startsWith("#")){
				if(query+1>=taxonomies.length || !line.equals("#Query"+(query+2))){
					throw malformed("unexpected query envelope");
				}
				query++;
				taxonomies[query]=new Taxonomy("unknown", "unknown");
				result=false;
				continue;
			}
			if(query<0 || result){throw malformed("extra query or result");}
			result=true;
			final String[] fields=line.split("\t", -1);
			if(fields.length<20 || !fields[0].equals(QUERY_NAME)){throw malformed("mismatched query or short row");}
			if(Long.parseLong(fields[2])!=bases[query] || Long.parseLong(fields[3])!=contigs[query]){
				throw malformed("query base/contig counts differ from submitted input");
			}
			Long.parseLong(fields[5]); Long.parseLong(fields[7]); Long.parseLong(fields[8]);
			finite(fields[1]); finite(fields[6]);
			for(int i=10; i<17; i++){finite(fields[i]);}
			int lineage=-1;
			for(int i=17; i<fields.length-2; i++){
				if(fields[i].contains("__") || fields[i].equals("NA") ||
					fields[i].startsWith("d:") || fields[i].startsWith("p:")){
					lineage=i; break;
				}
			}
			if(lineage<0){throw malformed("missing lineage field");}
			for(int i=17; i<lineage; i++){finite(fields[i]);}
			final Taxonomy ranks;
			try{ranks=parseLineage(fields[lineage], isolatedPhylumUnknown);}
			catch(IllegalArgumentException failure){
				throw new IllegalArgumentException(failure.getMessage()+"; reference="+fields[4]+
					"; reference_taxid="+fields[5]+"; lineage="+fields[lineage], failure);
			}
			// Comparison.appendResultMachine writes six DDL fields immediately before
			// lineage, optionally preceded by one SSU field. ANI is a fraction.
			final int optional=lineage-17;
			if(optional!=0 && optional!=1 && optional!=6 && optional!=7){
				throw malformed("unsupported optional metric layout");
			}
			final double ani=optional>=6 ? Double.parseDouble(fields[lineage-6]) : -1;
			if(ani < -1 || ani>1){throw malformed("ANI outside its fraction range");}
			// Confidence follows lineage even when optional sketch/composite fields follow it.
			// Retain it for reports only: feature taxonomy still comes solely from lineage.
			taxonomies[query]=new Taxonomy(ranks.domain, ranks.phylum, fields[4], Long.parseLong(fields[5]), ani,
				fields[lineage+1], fields[lineage+2]);
		}
		if(query!=taxonomies.length-1){throw malformed("missing query envelope");}
		return taxonomies;
	}

	/** Parses named taxonomy ranks only; duplicate or malformed ranks cannot invent a label. */
	private static Taxonomy parseLineage(String lineage){
		return parseLineage(lineage, false);
	}

	/** Parses named taxonomy ranks only; duplicate or malformed ranks cannot invent a label. */
	private static Taxonomy parseLineage(String lineage, boolean isolatedPhylumUnknown){
		if(lineage.equals("NA")){return new Taxonomy("unknown", "unknown");}
		String domain="unknown", phylum="unknown";
		boolean domainSeen=false, phylumSeen=false;
		for(String raw:lineage.split(";", -1)){
			final String rank=raw.trim();
			if(rank.isEmpty()){continue;}
			final int doubleUnderscore=rank.indexOf("__");
			final int separator=doubleUnderscore<0 ? rank.indexOf(':') : doubleUnderscore;
			if(separator<1 || separator>2){throw malformed("malformed lineage rank");}
			final int prefixLength=doubleUnderscore<0 ? 1 : 2;
			final String prefix=rank.substring(0, separator), name=rank.substring(separator+prefixLength).trim();
			// Clade.lineage can emit sk__, st__, and repeated ss__ ancestors. Preserve C1's
			// domain/phylum projection without rejecting those valid finer ranks.
			if(prefix.equals("d")){
				if(domainSeen){throw malformed("repeated domain");} domainSeen=true;
				if(!name.isEmpty()){domain=name;}
			}else if(prefix.equals("p")){
				if(phylumSeen){throw malformed("repeated phylum");} phylumSeen=true;
				if(!name.isEmpty()){phylum=name;}
			}
		}
		// Viral lineages can have a phylum without a domain. Match the local
		// projection for every transport, without changing explicit Eukaryota or
		// other-domain behavior that the model was trained with (2026-12-11).
		if(domain.equals("unknown") && !phylum.equals("unknown")){phylum="unknown";}
		return new Taxonomy(domain, phylum);
	}

	/** Rejects error text or nonfinite metrics in the numeric portion of a machine row. */
	private static void finite(String text){
		if(!Double.isFinite(Double.parseDouble(text))){throw malformed("nonfinite comparison metric");}
	}

	/** Adds assembly-only provenance without changing existing prepared-input output bytes. */
	public static void appendProvenance(ByteBuilder out, HashMap<String,String> options){
		if(!options.containsKey("fasta")){return;}
		out.append("#input_mode\tassembly_fasta\n#taxonomy_source\t")
			.append(taxonomySource(options)).nl();
		for(String key:new String[]{"profilesha80", "policy", "lookahead", "pgmmode", "passes", "qc_status", "qc_domain", "qc_phylum"}){
			out.append('#').append(key).tab().append(options.get(key)).nl();
		}
		out.append("#caller_asymmetry\ttraining true-phylum PGM; deployment ")
			.append(options.containsKey("taxdomain") ? "user-supplied-phylum" : "predicted-phylum")
			.append(" PGM unless pgmmode=default\n");
	}

	/** Requires explicit assignment inputs; the binding validates all coupled resource identities. */
	private static String required(HashMap<String,String> options, String key){
		final String value=options.get(key);
		if(value==null || value.isEmpty()){throw new IllegalArgumentException("Required assembly argument: "+key);}
		return value;
	}

	/** True when an explicit pinned local QuickClade database supplies taxonomy. */
	static boolean localTaxonomy(HashMap<String,String> options){
		return options!=null && "local".equals(options.get("taxmode"));
	}

	/** Defaults product callers to normal search; explicit false preserves legacy requests. */
	public static boolean normalSearch(HashMap<String,String> options){
		final String value=options==null ? null : options.get("normalsearch");
		if(value==null){return true;}
		if(!value.equalsIgnoreCase("t") && !value.equalsIgnoreCase("true") && !value.equals("1") &&
			!value.equalsIgnoreCase("f") && !value.equalsIgnoreCase("false") && !value.equals("0")){
			throw new IllegalArgumentException("normalsearch must be t or f: "+value);
		}
		return Parse.parseBoolean(value);
	}

	/** Distinguishes explicit overrides from local or server whole-bin classification. */
	static String taxonomySource(HashMap<String,String> options){
		return options.containsKey("taxdomain") ? "user-supplied" :
			localTaxonomy(options) ? "QuickClade-local" : "QuickClade";
	}

	/** Keeps a classifier failure distinguishable from an ordinary unknown classification. */
	private static IllegalArgumentException malformed(String reason){
		return new IllegalArgumentException("Invalid QuickClade response: "+reason);
	}

	/** Immutable deployment taxonomy; reference identity is retained only for reporting. */
	public static final class Taxonomy{
		public Taxonomy(String domain_, String phylum_){
			this(domain_, phylum_, "NA", -1, -1);
		}
		Taxonomy(String domain_, String phylum_, String name_, long taxId_, double ani_){
			this(domain_, phylum_, name_, taxId_, ani_, "NA", "NA");
		}
		Taxonomy(String domain_, String phylum_, String name_, long taxId_, double ani_,
				String confidentLevel_, String confidenceProfile_){
			domain=domain_; phylum=phylum_;
			if(domain.equals("unknown") && !phylum.equals("unknown")){throw malformed("phylum without domain");}
			status=domain.equals("unknown") ? "unknown" : phylum.equals("unknown") ? "partial" : "classified";
			name=name_; taxId=taxId_; ani=ani_;
			confidentLevel=reportConfidence(confidentLevel_);
			confidenceProfile=reportConfidence(confidenceProfile_);
		}
		/** Disabled or missing profiles are unavailable; the classifier's explicit None is retained. */
		private static String reportConfidence(String value){
			return value==null || value.isEmpty() || value.equals(".") ? "NA" : value;
		}
		public final String status, domain, phylum;
		public final String name;
		public final String confidentLevel, confidenceProfile;
		public final long taxId;
		public final double ani;
	}

	public static final String QUERY_NAME="magqc_bin";
	static final String[] OPTIONS={"fasta", "binid", "pgmmode", "passes", "taxaddress", "taxmode", "normalsearch", "taxsketch", "taxsketchsha80", "taxdomain", "taxphylum", "profile", "profilesha80",
		"roster", "ref", "rolemanifest", "core", "coveringsets", "sidecar",
		"hbmbundle", "hbmprovenance", "policy", "lookahead"};
	static final int LOCAL_DDL_BUCKETS=32768;
}
