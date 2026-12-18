package prot;

import java.lang.reflect.Field;
import java.lang.reflect.Method;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;

import dna.Data;
import prok.CallGenes;
import prok.GeneCaller;
import prok.GeneModel;
import prok.GeneSequenceMetrics;
import prok.Orf;
import prok.ProkObject;
import stream.Read;
import structures.ByteBuilder;
import structures.IntHashMap;
import structures.IntList;
import tax.TaxTree;
import tracker.KmerTracker;

/**
 * Builds CacheBuilder's 19-field rows directly from in-memory nucleotide contigs.
 *
 * <p>This is the F2 production seam: the same CallGenes path is used with all
 * RNA callers enabled, feature statistics are accumulated through
 * {@link CacheBuilder.Acc#addOrf(Orf)}, and the final row is formatted by
 * {@link CacheBuilder#appendRow}.  The optional family-assignment overload
 * translates those same CDS ORFs and calls {@link ProteinSearcher} directly;
 * no GFF, protein FASTA, or hits file is created.</p>
 *
 * @author Sayu
 */
public final class FastaInCacheRowBuilder {

	/** Utility class; use {@link #buildRows}. */
	private FastaInCacheRowBuilder(){}

	/**
	 * Builds one row per contig using the shipped default gene model.
	 *
	 * @param contigs Nucleotide contigs belonging to one domain.
	 * @param domain Either {@code Bacteria} or {@code Archaea}.
	 * @return CacheBuilder-formatted data rows, without the header or newline.
	 */
	public static synchronized ArrayList<String> buildRows(final ArrayList<Read> contigs,
			final String domain){
		requireLegacyCaller();
		return buildRows(contigs, domain, GeneCallAdapter.defaultModel(), 1);
	}

	/**
	 * Builds rows with the caller-supplied per-phylum gene model.  The model is
	 * required by the real training path; the no-model overload is only a
	 * convenience for callers using the shipped default model.
	 *
	 * @param contigs Nucleotide contigs belonging to one domain.
	 * @param domain Either {@code Bacteria} or {@code Archaea}.
	 * @param pgm Per-phylum (or explicitly chosen) gene model.
	 * @return CacheBuilder-formatted data rows, without the header or newline.
	 */
	public static synchronized ArrayList<String> buildRows(final ArrayList<Read> contigs,
			final String domain, final GeneModel pgm){
		return buildRows(contigs, domain, pgm, 1);
	}

	/** Builds rows with an explicit CallGenes self-refinement pass count. */
	public static synchronized ArrayList<String> buildRows(final ArrayList<Read> contigs,
			final String domain, final GeneModel pgm, final int passes){
		return buildRows(contigs, domain, pgm, passes, true);
	}

	/**
	 * Builds rows and assigns each translated CDS to ZERO-OR-ONE family via the canonical
	 * {@link ProteinSearcher#assignFamily} (Patch 2). No search()/considerHit reduction and NO
	 * fallback: a rejected CDS records no family copy. One family copy per ASSIGNED CDS is recorded
	 * at its roster rank ({@link ProteinSearcher.FamilyAssignment#familyIdx}) -- the same rank space
	 * the removed legacy path recorded via {@code state.rank}, so cache roster indexing is preserved.
	 * The binding, searcher (its {@code aligner} must be {@code "d55"}, assignFamily's own guard), and
	 * policy are all required. THE ONLY family-assignment entrypoint.
	 */
	public static synchronized ArrayList<String> buildRowsWithAssignments(final ArrayList<Read> contigs,
			final String domain, final GeneModel pgm, final int passes,
			final ProteinSearcher.AssignmentBinding binding, final ProteinSearcher searcher,
			final ProteinSearcher.AssignPolicy policy){
		return buildRowsWithAssignments(contigs,domain,pgm,passes,binding,searcher,policy,0);
	}

	/**
	 * Builds rows using an explicit bounded-lookahead distance. Other assignment
	 * policies require {@code lookahead==0}; invalid combinations fail before
	 * gene calling begins.
	 */
	public static synchronized ArrayList<String> buildRowsWithAssignments(final ArrayList<Read> contigs,
			final String domain, final GeneModel pgm, final int passes,
			final ProteinSearcher.AssignmentBinding binding, final ProteinSearcher searcher,
			final ProteinSearcher.AssignPolicy policy, final int lookahead){
		if(binding==null || searcher==null || policy==null){
			throw new RuntimeException("AssignmentBinding, searcher, and policy are all required.");
		}
		ProteinSearcher.validateLookahead(policy,lookahead);
		return buildRows(contigs,domain,pgm,passes,true,searcher,binding,policy,lookahead);
	}

	/**
	 * Builds one typed whole-bin observation without crossing the historical cache-row boundary.
	 * The caller supplies the already-resolved QuickClade fields and the exact gene model; this
	 * method never parses a TID, serializes a cache row, or derives taxonomy.  Family width is
	 * taken from the same immutable binding used by the canonical assignment API.
	 */
	static synchronized MagQCPreparedBin buildPreparedBin(final ArrayList<Read> contigs,
			final String binId, final String qcStatus, final String qcDomain, final String qcPhylum,
			final GeneModel pgm, final int passes, final ProteinSearcher.AssignmentBinding binding,
			final ProteinSearcher searcher, final ProteinSearcher.AssignPolicy policy, final int lookahead){
		return buildPreparedBin(contigs, binId, qcStatus, qcDomain, qcPhylum, pgm, passes,
			binding, searcher, policy, lookahead, false);
	}

	/** Shared arithmetic; only the caller lifecycle differs between legacy and batch operation. */
	private static MagQCPreparedBin buildPreparedBin(final ArrayList<Read> contigs,
			final String binId, final String qcStatus, final String qcDomain, final String qcPhylum,
			final GeneModel pgm, final int passes, final ProteinSearcher.AssignmentBinding binding,
			final ProteinSearcher searcher, final ProteinSearcher.AssignPolicy policy, final int lookahead,
			final boolean configured){
		return buildPreparedBin(contigs, binId, qcStatus, qcDomain, qcPhylum, pgm, null, passes,
			binding, searcher, policy, lookahead, configured);
	}

	/** Shared arithmetic; only the caller lifecycle differs between legacy and batch operation. */
	private static MagQCPreparedBin buildPreparedBin(final ArrayList<Read> contigs,
			final String binId, final String qcStatus, final String qcDomain, final String qcPhylum,
			final GeneModel pgm, final GeneModel[] pgms, final int passes,
			final ProteinSearcher.AssignmentBinding binding, final ProteinSearcher searcher,
			final ProteinSearcher.AssignPolicy policy, final int lookahead, final boolean configured){
		return buildPreparedBin(contigs,binId,qcStatus,qcDomain,qcPhylum,pgm,pgms,passes,
			binding,searcher,policy,lookahead,configured,null,null,null,1);
	}

	/** The experimental backend changes only assignment of the same final caller translations. */
	private static MagQCPreparedBin buildPreparedBin(final ArrayList<Read> contigs,
			final String binId, final String qcStatus, final String qcDomain, final String qcPhylum,
			final GeneModel pgm, final GeneModel[] pgms, final int passes,
			final ProteinSearcher.AssignmentBinding binding, final ProteinSearcher searcher,
			final ProteinSearcher.AssignPolicy policy, final int lookahead, final boolean configured,
			final MagQCExpandedAssignment.Worker expanded, final MagQCExpandedAssignment.AssignmentStats assignmentStats,
			final RawTranslationSink rawTranslations, final int maxContigThreads){
		return buildPreparedBin(contigs,binId,qcStatus,qcDomain,qcPhylum,pgm,pgms,passes,
			binding,searcher,policy,lookahead,configured,expanded,assignmentStats,rawTranslations,maxContigThreads,null);
	}

	/** Optional observation copies final calls without changing assignment or feature accounting. */
	private static MagQCPreparedBin buildPreparedBin(final ArrayList<Read> contigs,
			final String binId, final String qcStatus, final String qcDomain, final String qcPhylum,
			final GeneModel pgm, final GeneModel[] pgms, final int passes,
			final ProteinSearcher.AssignmentBinding binding, final ProteinSearcher searcher,
			final ProteinSearcher.AssignPolicy policy, final int lookahead, final boolean configured,
			final MagQCExpandedAssignment.Worker expanded, final MagQCExpandedAssignment.AssignmentStats assignmentStats,
			final RawTranslationSink rawTranslations, final int maxContigThreads, final CallObserver observer){
		if(expanded==null && (binding==null || searcher==null || policy==null)){
			throw new RuntimeException("Prepared assignment requires binding, searcher, and policy.");
		}
		if(expanded!=null && (binding!=null || searcher!=null || policy!=null || lookahead!=0 || !configured)){
			throw new IllegalArgumentException("Expanded assignment requires its own worker and the unchanged configured caller session");
		}
		if(expanded==null){ProteinSearcher.validateLookahead(policy, lookahead);}
		if(contigs==null || contigs.isEmpty()){throw new RuntimeException("No contigs supplied.");}
		if((pgm==null)==(pgms==null)){throw new RuntimeException("Supply exactly one gene-model mode.");}
		if(pgms!=null){
			if(pgms.length!=contigs.size()){throw new RuntimeException("Per-contig gene models must match contig count.");}
			for(final GeneModel model : pgms){if(model==null){throw new RuntimeException("No gene model supplied.");}}
			if(passes!=1){throw new RuntimeException("Per-contig gene models require passes=1.");}
		}
		if(passes<1){throw new RuntimeException("CallGenes passes must be >=1: "+passes);}
		final ArrayList<byte[]> cascadeRaw=expanded!=null && expanded.usesCascade() ? new ArrayList<byte[]>() : null;
		final ArrayList<MagQCWholeGeneAssigner.QueryMetrics> cascadeMetrics=
			cascadeRaw!=null && expanded.needsQueryMetrics() ? new ArrayList<MagQCWholeGeneAssigner.QueryMetrics>() : null;
		final GeneSequenceMetrics geneMetricsScratch=cascadeMetrics==null ? null : new GeneSequenceMetrics();
		final MagQCExpandedAssignment.CensusSink census=expanded==null ? null : expanded.censusSink();
		if(observer!=null && (!configured || census!=null)){
			throw new IllegalArgumentException("Selected-call observation requires the configured serving path, without a census sink");
		}
		final RawTranslationSink translationSink=cascadeRaw==null && census==null ? rawTranslations : new RawTranslationSink(){
			@Override public boolean needsGeneMetrics(){return cascadeMetrics!=null ||
				rawTranslations!=null && rawTranslations.needsGeneMetrics() || census!=null && census.needsGeneMetrics();}
			@Override public void protein(String contig,ProteinSequence query,byte[] raw){
				if(cascadeRaw!=null){cascadeRaw.add(raw.clone());}
				if(rawTranslations!=null){rawTranslations.protein(contig,query,raw);}
				if(census!=null){census.protein(contig,query,raw);}
			}
			@Override public void protein(String contig,ProteinSequence query,byte[] raw,byte[] bases,int start,int stop){
				if(cascadeRaw!=null){cascadeRaw.add(raw.clone());}
				if(cascadeMetrics!=null){
					geneMetricsScratch.measure(bases,start,stop,query.length());
					cascadeMetrics.add(new MagQCWholeGeneAssigner.QueryMetrics(geneMetricsScratch.hasGc(),
						geneMetricsScratch.gc,geneMetricsScratch.hh,geneMetricsScratch.caga));
				}
				if(rawTranslations!=null){rawTranslations.protein(contig,query,raw,bases,start,stop);}
				if(census!=null){census.protein(contig,query,raw,bases,start,stop);}
			}
		};
		final CallerData data=configured ? callConfiguredContigs(contigs, pgm, pgms, passes, true,
			expanded==null ? null : expanded.censusSink(), translationSink, maxContigThreads, observer) :
			callContigs(contigs, pgm, passes, true, true);
		try(MagQCAssemblyBatch.DetailPhase ignored=
				MagQCAssemblyBatch.startDetailTiming(MagQCAssemblyBatch.DETAIL_FAMILY_ASSIGNMENT)){
			if(expanded==null){
				assignFamiliesViaBinding(data.accs, data.proteins, data.proteinToContig,
					binding, searcher, policy, lookahead);
			}else{
				if(cascadeRaw!=null && (cascadeRaw.size()!=data.proteins.size() ||
						(cascadeMetrics!=null && cascadeMetrics.size()!=data.proteins.size()) || assignmentStats!=null)){
					throw new IllegalStateException("Cascade raw translations must match every validated protein; top50 diagnostics use the original backend");
				}
				final int[] parallelRanks=cascadeRaw==null ? null : expanded.assignRawParallel(data.proteins,cascadeRaw,cascadeMetrics);
				for(int i=0;i<data.proteins.size();i++){
					final ProteinSequence protein=data.proteins.get(i);
					final int rank=parallelRanks!=null ? parallelRanks[i] : (cascadeRaw==null ?
						expanded.assign(protein,assignmentStats,binId) :
						expanded.assignRaw(protein,cascadeRaw.get(i),cascadeMetrics==null ? null : cascadeMetrics.get(i)));
					if(rank>=0){recordFamily(data.accs,data.proteinToContig,protein.id,rank);}
				}
			}
		}
		final MagQCPreparedBin bin=new MagQCPreparedBin(expanded==null ? binding.familyCount() : expanded.familyCount());
		bin.id=binId; bin.status=qcStatus; bin.domain=qcDomain; bin.phylum=qcPhylum;
		for(final Read r : contigs){
			if(r==null || r.bases==null){continue;}
			for(final byte ch : r.bases){
				bin.length=addPositive(bin.length, 1L, "length_bp", binId);
				switch(ch){
					case 'G': case 'g': case 'C': case 'c':
						bin.agg.gc=addPositive(bin.agg.gc, 1L, "gc_bases", binId);
						bin.agg.acgt=addPositive(bin.agg.acgt, 1L, "acgt_bases", binId); break;
					case 'A': case 'a': case 'T': case 't':
						bin.agg.acgt=addPositive(bin.agg.acgt, 1L, "acgt_bases", binId); break;
					default: break;
				}
			}
		}
		final KmerTracker binDimers=new KmerTracker(2);
		for(final Read r : contigs){
			if(r==null || r.bases==null){continue;}
			binDimers.add(r.bases);
		}
		for(int i=0; i<bin.agg.dimer.length; i++){
			final long total=binDimers.counts[i];
			if(total>Integer.MAX_VALUE){throw overflow("dimer["+i+"]", binId);}
			bin.agg.dimer[i]=(int)total;
		}
		for(final CacheBuilder.Acc acc : data.accs.values()){
			bin.agg.cds=addInt(bin.agg.cds, acc.cds, "cds", binId);
			bin.agg.mapped=addInt(bin.agg.mapped, acc.mapped, "mapped_cds", binId);
			bin.agg.coding=addPositive(bin.agg.coding, acc.coding, "coding_bp", binId);
			bin.agg.glenSum=addPositive(bin.agg.glenSum, acc.glenSum, "gene_length_sum", binId);
			bin.agg.glenSq=addPositive(bin.agg.glenSq, acc.glenSq, "gene_length_sq_sum", binId);
			bin.agg.r16=addInt(bin.agg.r16, acc.r16, "r16", binId);
			bin.agg.r23=addInt(bin.agg.r23, acc.r23, "r23", binId);
			bin.agg.r5=addInt(bin.agg.r5, acc.r5, "r5", binId);
			bin.agg.rother=addInt(bin.agg.rother, acc.rother, "rother", binId);
			bin.agg.trna=addInt(bin.agg.trna, acc.trna, "trna_total", binId);
			if(acc.genericRna!=null){
				for(int i=0; i<acc.genericRna.length; i++){
					bin.agg.genericRna[i]=addInt(bin.agg.genericRna[i],acc.genericRna[i],"generic_rna_counts",binId);
				}
			}
			if(configured && activeSession!=null && activeSession.genericRnaAvailable){bin.agg.genericRnaContigs++;}
			for(final int rank : acc.fam.keys()){
				if(rank==acc.fam.invalid()){continue;}
				final int count=acc.fam.get(rank);
				if(rank<0 || rank>=bin.families.length){throw new RuntimeException("Family rank out of prepared range: "+rank);}
				bin.families[rank]=addInt(bin.families[rank], count, "family_counts", binId);
			}
			final int invalid=acc.anticodon.invalid();
			for(final int code : acc.anticodon.keys()){
				if(code==invalid){continue;}
				final int count=acc.anticodon.get(code), old=bin.agg.anti[code];
				bin.agg.anti[code]=addInt(old, count, "anticodon_counts", binId);
			}
		}
		bin.validate();
		return bin;
	}

	/**
	 * Builds rows with an explicit boundary-refinement setting.  The
	 * package-visible switch exists for the focused contig-71 regression; normal
	 * production callers use the default-on four-argument overload.
	 */
	static synchronized ArrayList<String> buildRows(final ArrayList<Read> contigs,
			final String domain, final GeneModel pgm, final int passes, final boolean boundaryNet){
		return buildRows(contigs,domain,pgm,passes,boundaryNet,null,null,null,0);
	}

	private static ArrayList<String> buildRows(final ArrayList<Read> contigs,
			final String domain, final GeneModel pgm, final int passes, final boolean boundaryNet,
			final ProteinSearcher searcher, final ProteinSearcher.AssignmentBinding binding,
			final ProteinSearcher.AssignPolicy policy, final int lookahead){
		return buildRows(contigs,domain,pgm,passes,boundaryNet,searcher,binding,policy,lookahead,null);
	}

	/** Captures the same called annotations and assignments while emitting ordinary whole-genome cache rows. */
	static synchronized ArrayList<String> buildMapRows(final ArrayList<Read> contigs,
			final String domain, final GeneModel pgm, final int passes,
			final ProteinSearcher.AssignmentBinding binding, final ProteinSearcher searcher,
			final ProteinSearcher.AssignPolicy policy, final int lookahead, final GeneMapSink sink){
		if(binding==null || searcher==null || policy==null || sink==null){throw new IllegalArgumentException("Gene maps require the canonical assignment binding and an explicit sink");}
		if(sink.requiresGenericRna()){throw new IllegalArgumentException("Expanded RNA maps require the authenticated embedded caller profile");}
		ProteinSearcher.validateLookahead(policy,lookahead);
		return buildRows(contigs,domain,pgm,passes,true,searcher,binding,policy,lookahead,sink);
	}

	/** Optional capture never changes ordinary cache accumulation, assignment or serialization. */
	private static ArrayList<String> buildRows(final ArrayList<Read> contigs,
			final String domain, final GeneModel pgm, final int passes, final boolean boundaryNet,
			final ProteinSearcher searcher, final ProteinSearcher.AssignmentBinding binding,
			final ProteinSearcher.AssignPolicy policy, final int lookahead, final GeneMapSink sink){
		return buildRows(contigs,domain,pgm,passes,boundaryNet,searcher,binding,policy,lookahead,sink,false);
	}

	/** The profile session shares row arithmetic without resetting its loaded caller resources. */
	private static ArrayList<String> buildRows(final ArrayList<Read> contigs,
			final String domain, final GeneModel pgm, final int passes, final boolean boundaryNet,
			final ProteinSearcher searcher, final ProteinSearcher.AssignmentBinding binding,
			final ProteinSearcher.AssignPolicy policy, final int lookahead, final GeneMapSink sink, final boolean configured){
		if(contigs==null || contigs.isEmpty()){throw new RuntimeException("No contigs supplied.");}
		if(!"Bacteria".equals(domain) && !"Archaea".equals(domain)){
			throw new RuntimeException("Unsupported cache domain: "+domain);
		}
		if(pgm==null){throw new RuntimeException("No gene model supplied.");}
		if(passes<1){throw new RuntimeException("CallGenes passes must be >=1: "+passes);}
		final CallerData data=configured ? callConfiguredContigs(contigs,pgm,passes,binding!=null,sink)
			: callContigs(contigs, pgm, passes, boundaryNet, binding!=null, sink);
		final HashMap<String, CacheBuilder.Acc> accs=data.accs;
		if(binding!=null){assignFamiliesViaBinding(accs,data.proteins,data.proteinToContig,
				binding,searcher,policy,lookahead,sink);}

		final IntHashMap archaeaSet=new IntHashMap(Math.max(4, contigs.size()));
		final IntHashMap bacteriaSet=new IntHashMap(Math.max(4, contigs.size()));
		for(final String name : accs.keySet()){
			final int tid=TaxTree.parseTaxID(name);
			if(tid<=0){throw new RuntimeException("Could not parse positive tid from contig: "+name);}
			if("Archaea".equals(domain)){archaeaSet.put(tid, 1);}
			else{bacteriaSet.put(tid, 1);}
		}

		final ArrayList<String> rows=new ArrayList<String>(accs.size());
		final IntList rankBuf=new IntList(64), countBuf=new IntList(64);
		final KmerTracker dimerTracker=new KmerTracker(2);
		for(final Read r : contigs){
			if(r==null || r.bases==null){continue;}
			final String name=canonicalName(r.id);
			int length=0, gc=0, acgt=0;
			dimerTracker.clearAll();
			for(final byte ch : r.bases){
				length++;
				switch(ch){
					case 'G': case 'g': case 'C': case 'c': gc++; acgt++; break;
					case 'A': case 'a': case 'T': case 't': acgt++; break;
					default: break;
				}
				dimerTracker.add(ch);
			}
			final ByteBuilder bb=new ByteBuilder(256);
			CacheBuilder.appendRow(bb, accs, archaeaSet, bacteriaSet, name, length, gc, acgt,
				dimerTracker.counts, rankBuf, countBuf);
			final String row=bb.toString();
			rows.add(row.substring(0, row.length()-1));
		}
		return rows;
	}

	/** Shared CallGenes preparation and ORF extraction for cache rows and prepared bins. */
	private static CallerData callContigs(final ArrayList<Read> contigs, final GeneModel pgm,
			final int passes, final boolean boundaryNet, final boolean collectProteins){
		return callContigs(contigs,pgm,passes,boundaryNet,collectProteins,null);
	}

	/** Uses the ordinary caller lifetime for optional coordinate capture. */
	private static CallerData callContigs(final ArrayList<Read> contigs, final GeneModel pgm,
			final int passes, final boolean boundaryNet, final boolean collectProteins, final GeneMapSink sink){
		requireLegacyCaller();
		try(CallerSettings previous=new CallerSettings()){
			configureCaller(boundaryNet);
			return callConfiguredContigs(contigs, pgm, passes, collectProteins, sink);
		}
	}

	/** Reject before even a default-model cold load can publish new process-wide geometry. */
	private static void requireLegacyCaller(){
		CallGenes.requireLegacyResources();
		if(activeSession!=null){throw new IllegalStateException("Legacy caller cannot change settings during a batch session");}
	}

	/** Initializes resources before any worker starts; preserves the historical enabled callers. */
	private static void configureCaller(boolean boundaryNet){
		ProkObject.callCDS=ProkObject.calltRNA=ProkObject.call16S=true;
		ProkObject.call23S=ProkObject.call5S=true; ProkObject.call18S=false;
		ProkObject.loadSSUkmers=ProkObject.loadLSUkmers=ProkObject.load5Skmers=true;
		ProkObject.loadtRNAkmers=true;
		ProkObject.load16SSequence=ProkObject.load23SSequence=ProkObject.load5SSequence=true;
		CallGenes.loadTrnaResources(); ProkObject.loadLongKmers();
		ProkObject.loadConsensusSequenceFromFile(false, false);
		if(boundaryNet){loadDefaultTrnaBoundaryNet();}else{setBoundaryRefinement(false);}
	}

	/** Restores the same flags as the legacy single-bin adapter, including failed initialization. */
	private static final class CallerSettings implements AutoCloseable {
		final boolean oldCDS=ProkObject.callCDS, oldTRNA=ProkObject.calltRNA;
		final boolean old16S=ProkObject.call16S, old23S=ProkObject.call23S;
		final boolean old5S=ProkObject.call5S, old18S=ProkObject.call18S;
		final boolean oldLoadSSU=ProkObject.loadSSUkmers, oldLoadLSU=ProkObject.loadLSUkmers;
		final boolean oldLoad5S=ProkObject.load5Skmers, oldLoadTRNA=ProkObject.loadtRNAkmers;
		final boolean oldLoad16S=ProkObject.load16SSequence, oldLoad23S=ProkObject.load23SSequence;
		final boolean oldLoad5SSeq=ProkObject.load5SSequence, oldLoad18SSeq=ProkObject.load18SSequence;
		final boolean oldBoundary=boundaryRefinement();
		@Override public void close(){
			ProkObject.callCDS=oldCDS; ProkObject.calltRNA=oldTRNA;
			ProkObject.call16S=old16S; ProkObject.call23S=old23S;
			ProkObject.call5S=old5S; ProkObject.call18S=old18S;
			ProkObject.loadSSUkmers=oldLoadSSU; ProkObject.loadLSUkmers=oldLoadLSU;
			ProkObject.load5Skmers=oldLoad5S; ProkObject.loadtRNAkmers=oldLoadTRNA;
			ProkObject.load16SSequence=oldLoad16S; ProkObject.load23SSequence=oldLoad23S;
			ProkObject.load5SSequence=oldLoad5SSeq; ProkObject.load18SSequence=oldLoad18SSeq;
			setBoundaryRefinement(oldBoundary);
		}
	}

	/** Calls one bin using fixed session settings and a new bin-local caller/refinement model. */
	private static CallerData callConfiguredContigs(final ArrayList<Read> contigs, final GeneModel pgm,
			final int passes, final boolean collectProteins){
		return callConfiguredContigs(contigs,pgm,passes,collectProteins,null);
	}

	/** Publishes source annotations before translation temporarily flips minus-strand coordinates. */
	private static CallerData callConfiguredContigs(final ArrayList<Read> contigs, final GeneModel pgm,
			final int passes, final boolean collectProteins, final GeneMapSink sink){
		return callConfiguredContigs(contigs, pgm, null, passes, collectProteins, sink);
	}

	/** Publishes source annotations before translation temporarily flips minus-strand coordinates. */
	private static CallerData callConfiguredContigs(final ArrayList<Read> contigs, final GeneModel pgm,
			final GeneModel[] pgms, final int passes, final boolean collectProteins, final GeneMapSink sink){
		return callConfiguredContigs(contigs,pgm,pgms,passes,collectProteins,sink,null,1);
	}

	/** Publishes source annotations and accepted raw translations at the same final caller seam. */
	private static CallerData callConfiguredContigs(final ArrayList<Read> contigs, final GeneModel pgm,
			final GeneModel[] pgms, final int passes, final boolean collectProteins, final GeneMapSink sink,
			final RawTranslationSink rawTranslations, final int maxContigThreads){
		return callConfiguredContigs(contigs,pgm,pgms,passes,collectProteins,sink,rawTranslations,maxContigThreads,null);
	}

	/** The observer sees final selected ORFs before translation mutates strand coordinates. */
	private static CallerData callConfiguredContigs(final ArrayList<Read> contigs, final GeneModel pgm,
			final GeneModel[] pgms, final int passes, final boolean collectProteins, final GeneMapSink sink,
			final RawTranslationSink rawTranslations, final int maxContigThreads, final CallObserver observer){
		assert((pgm!=null || pgms!=null) && passes>0) : "Caller geometry and refinement count must be validated before bin work";
		assert(pgm==null || pgms==null) : "Single-PGM and per-contig modes are mutually exclusive";
		final int contigThreads=pgms==null ? CallGenes.contigWorkers(contigs, maxContigThreads) : 1;
		final GeneModel activePgm=(pgms==null ? makeMultipassModelTimed(pgm, contigs, passes, contigThreads) : null);
		final ArrayList<Orf>[] paths=contigThreads>1 ? callContigPathsTimed(contigs, activePgm, contigThreads) : null;
		final GeneCaller caller=(pgms==null && paths==null ? CallGenes.makeGeneCaller(activePgm) : null);
		final ArrayList<GeneModel> seenModels=(pgms==null ? null : new ArrayList<GeneModel>());
		final ArrayList<GeneCaller> seenCallers=(pgms==null ? null : new ArrayList<GeneCaller>());
		final HashMap<String, CacheBuilder.Acc> accs=new HashMap<String, CacheBuilder.Acc>(contigs.size()*2);
		final ArrayList<ProteinSequence> proteins=(collectProteins ? new ArrayList<ProteinSequence>() : null);
		final HashMap<String, String> proteinToContig=(collectProteins ? new HashMap<String, String>() : null);
		final boolean geneMetrics=rawTranslations!=null && rawTranslations.needsGeneMetrics();
		for(int i=0; i<contigs.size(); i++){
			final Read r=contigs.get(i);
			if(r==null || r.bases==null){continue;}
			GeneModel contigPgm=activePgm;
			GeneCaller contigCaller=caller;
			if(pgms!=null){
				contigPgm=pgms[i];
				int modelIndex=seenModels.indexOf(contigPgm);
				if(modelIndex<0){
					modelIndex=seenModels.size();
					seenModels.add(contigPgm);
					seenCallers.add(CallGenes.makeGeneCaller(contigPgm));
				}
				contigCaller=seenCallers.get(modelIndex);
			}
			final String name=canonicalName(r.id);
			if(accs.put(name, new CacheBuilder.Acc())!=null){
				throw new RuntimeException("Duplicate contig id: "+name);
			}
			if(sink!=null){sink.contig(r,name);}
			final ArrayList<Orf> path=paths==null ? callContigTimed(r, contigPgm, contigCaller) : paths[i];
			if(paths!=null){paths[i]=null;}
			final CacheBuilder.Acc acc=accs.get(name);
			if(path!=null){
				for(final Orf orf : path){
					addOrfChecked(acc,orf);
					if(sink!=null){sink.feature(r,name,orf);}
					if(observer!=null){observer.feature(r,name,orf);}
				}
				if(collectProteins){
					final ArrayList<Orf> cds=new ArrayList<Orf>();
					// CallGenes.translate emits strand 0 then strand 1, preserving path order within each.
					// Use that same order so a metric row never borrows another gene's bases.
					for(int strand=0;strand<2;strand++){
						for(final Orf orf : path){if(orf.type==ProkObject.CDS && orf.strand==strand){cds.add(orf);}}
					}
					final ArrayList<Read> translated=CallGenes.translate(r, cds);
					if(translated!=null){
						if(translated.size()!=cds.size()){throw new IllegalStateException("CallGenes translations must retain one entry per ordered CDS");}
						for(int j=0;j<translated.size();j++){
						final Read protein=translated.get(j);
						if(protein==null || protein.bases==null || protein.bases.length==0){continue;}
						final String proteinId=protein.id.replace('\t', '_');
						if(proteinToContig.put(proteinId, name)!=null){
							throw new RuntimeException("Duplicate translated protein id: "+proteinId);
						}
						final ProteinSequence query=new ProteinSequence(proteinId, protein.bases);
						proteins.add(query);
						if(rawTranslations!=null){
							if(geneMetrics){
								final Orf orf=cds.get(j);
								rawTranslations.protein(name,query,protein.bases,r.bases,orf.start,orf.stop);
							}else{rawTranslations.protein(name,query,protein.bases);}
						}
					}}
				}
			}
		}
		if(observer!=null){observer.finish();}
		return new CallerData(accs, proteins, proteinToContig);
	}

	private static ArrayList<Orf> callContigTimed(final Read read, final GeneModel model, final GeneCaller caller){
		try(MagQCAssemblyBatch.DetailPhase ignored=
				MagQCAssemblyBatch.startDetailTiming(MagQCAssemblyBatch.DETAIL_GENE_CALL_FINAL)){
			final GeneCaller.PhaseTimingSink previous=GeneCaller.rnaTimingSink.get();
			final GeneCaller.PhaseTimingSink timing=MagQCAssemblyBatch.geneCallerTimingSink(
				MagQCAssemblyBatch.DETAIL_GENE_CALL_FINAL_RNA, false);
			if(timing!=null){GeneCaller.rnaTimingSink.set(timing);}
			try{return caller.callGenes(read, model, true);}
			finally{if(timing!=null){restoreRnaTiming(previous);}}
		}
	}

	private static ArrayList<Orf>[] callContigPathsTimed(final ArrayList<Read> contigs, final GeneModel model,
			final int contigThreads){
		try(MagQCAssemblyBatch.DetailPhase ignored=
				MagQCAssemblyBatch.startDetailTiming(MagQCAssemblyBatch.DETAIL_GENE_CALL_FINAL)){
			final GeneCaller.PhaseTimingSink previous=GeneCaller.rnaTimingSink.get();
			final GeneCaller.PhaseTimingSink timing=MagQCAssemblyBatch.geneCallerTimingSink(
				MagQCAssemblyBatch.DETAIL_GENE_CALL_FINAL_RNA, true);
			if(timing!=null){GeneCaller.rnaTimingSink.set(timing);}
			try{return CallGenes.callContigPaths(contigs, model, null, contigThreads);}
			finally{if(timing!=null){restoreRnaTiming(previous);}}
		}
	}

	private static GeneModel makeMultipassModelTimed(final GeneModel pgm, final ArrayList<Read> contigs,
			final int passes, final int contigThreads){
		try(MagQCAssemblyBatch.DetailPhase ignored=
				MagQCAssemblyBatch.startDetailTiming(MagQCAssemblyBatch.DETAIL_GENE_CALL_REFINEMENT)){
			final GeneCaller.PhaseTimingSink previous=GeneCaller.rnaTimingSink.get();
			final GeneCaller.PhaseTimingSink timing=MagQCAssemblyBatch.geneCallerTimingSink(
				MagQCAssemblyBatch.DETAIL_GENE_CALL_REFINEMENT_RNA, contigThreads>1);
			if(timing!=null){GeneCaller.rnaTimingSink.set(timing);}
			try{return CallGenes.makeMultipassModel(pgm, contigs, null, passes, null, contigThreads);}
			finally{if(timing!=null){restoreRnaTiming(previous);}}
		}
	}

	private static void restoreRnaTiming(final GeneCaller.PhaseTimingSink previous){
		if(previous==null){GeneCaller.rnaTimingSink.remove();}
		else{GeneCaller.rnaTimingSink.set(previous);}
	}

	/**
	 * Opens one dedicated-JVM batch after taxonomy and all required PGMs have been loaded.
	 * Unrelated GeneCallAdapter/CallGenes invocations must not share this configured JVM.
	 */
	static synchronized CallerSession openSession(GeneModel[] models){
		CallGenes.requireLegacyResources();
		if(activeSession!=null){throw new IllegalStateException("A caller batch session is already active");}
		if(models==null || models.length==0 || models[0]==null){throw new IllegalArgumentException("Preload the batch gene models first");}
		for(GeneModel model:models){
			if(!models[0].hasSameGeometry(model)){throw new IllegalArgumentException("Batch gene models have incompatible geometry");}
		}
		if(!models[0].matchesCurrentGeometry()){
			throw new IllegalStateException("Finish loading compatible gene models before opening the caller session");
		}
		final CallerSettings previous=new CallerSettings();
		try{
			configureCaller(true);
			activeSession=new CallerSession(models.clone(), previous, null, 1);
			return activeSession;
		}catch(RuntimeException|Error failure){
			try{previous.close();}catch(RuntimeException|Error cleanup){failure.addSuppressed(cleanup);}
			throw failure;
		}
	}

	/**
	 * Uses already-loaded ordinary resources; never invokes legacy configureCaller.
	 *
	 * The exclusive worker session holds the profile's calling reservation until close.
	 */
	public static synchronized CallerSession openSession(final CallGenes.EmbeddedProfile profile){
		return openSession(profile, 1);
	}

	static synchronized CallerSession openSession(final CallGenes.EmbeddedProfile profile, final int maxContigThreads){
		if(activeSession!=null || profile==null){throw new IllegalStateException("One nonnull caller profile may own the batch");}
		final GeneModel[] models=profile.beginCalling();
		try{
			activeSession=new CallerSession(models, null, profile, maxContigThreads);
			return activeSession;
		}catch(RuntimeException|Error failure){
			try{profile.endCalling();}catch(RuntimeException|Error cleanup){failure.addSuppressed(cleanup);}
			throw failure;
		}
	}

	/** Owns setup lifetime; only entry/exit bookkeeping is serialized, never the per-bin work. */
	public static final class CallerSession implements AutoCloseable {
		private CallerSession(GeneModel[] models_, CallerSettings previous_, CallGenes.EmbeddedProfile profile_,
				int maxContigThreads_){
			models=models_; previous=previous_; profile=profile_;
			publicRnaDefaults=profile!=null && Arrays.equals(profile.rnaFamilies(),MagQCCallerProfile.expectedRnaFamilies(true));
			genericRnaAvailable=publicRnaDefaults || profile!=null &&
				Arrays.equals(profile.rnaFamilies(),MagQCCallerProfile.expectedRnaFamilies());
			maxContigThreads=maxContigThreads_;
			assert((previous==null)!=(profile==null)) : "A caller session must own exactly one legacy snapshot or embedded profile";
		}
		/** Keeps PGM selection and caller lifecycle identical while projecting expanded-reference winners. */
		MagQCPreparedBin buildExpanded(ArrayList<Read> contigs,String id,String status,String domain,String phylum,
				GeneModel model,GeneModel[] modelsByContig,int passes,MagQCExpandedAssignment.Worker expanded,
				MagQCExpandedAssignment.AssignmentStats assignmentStats){
			return buildExpanded(contigs,id,status,domain,phylum,model,modelsByContig,passes,expanded,assignmentStats,null);
		}
		/** Keeps PGM selection and caller lifecycle identical while optionally exporting accepted raw translations. */
		MagQCPreparedBin buildExpanded(ArrayList<Read> contigs,String id,String status,String domain,String phylum,
				GeneModel model,GeneModel[] modelsByContig,int passes,MagQCExpandedAssignment.Worker expanded,
				MagQCExpandedAssignment.AssignmentStats assignmentStats,RawTranslationSink rawTranslations){
			return buildExpanded(contigs,id,status,domain,phylum,model,modelsByContig,passes,expanded,
				assignmentStats,rawTranslations,null);
		}

		/** A private observer records calls from this exact serving invocation. */
		MagQCPreparedBin buildExpanded(ArrayList<Read> contigs,String id,String status,String domain,String phylum,
				GeneModel model,GeneModel[] modelsByContig,int passes,MagQCExpandedAssignment.Worker expanded,
				MagQCExpandedAssignment.AssignmentStats assignmentStats,RawTranslationSink rawTranslations,
				CallObserver observer){
			if(expanded==null || (model==null)==(modelsByContig==null)){
				throw new IllegalArgumentException("Expanded caller requires one model mode and a private assignment worker");
			}
			checkProfile(passes,modelsByContig!=null);
			enter(modelsByContig==null ? new GeneModel[]{model} : modelsByContig);
			try{return buildPreparedBin(contigs,id,status,domain,phylum,model,modelsByContig,passes,
				null,null,null,0,true,expanded,assignmentStats,rawTranslations,maxContigThreads,observer);}
			finally{leave();}
		}
		/** A worker uses only a preloaded parent and private searcher; refinement models stay local. */
		MagQCPreparedBin build(ArrayList<Read> contigs, String id, String status, String domain, String phylum,
				GeneModel model, int passes, ProteinSearcher.AssignmentBinding binding,
				ProteinSearcher searcher, ProteinSearcher.AssignPolicy policy, int lookahead){
			checkProfile(passes,false);
			enter(model);
			try{return buildPreparedBin(contigs, id, status, domain, phylum, model, null, passes,
				binding, searcher, policy, lookahead, true, null, null, null, maxContigThreads);}
			finally{leave();}
		}
		/** Selects a preloaded parent model independently for each input contig. */
		MagQCPreparedBin build(ArrayList<Read> contigs, String id, String status, String domain, String phylum,
				GeneModel[] modelsByContig, int passes, ProteinSearcher.AssignmentBinding binding,
				ProteinSearcher searcher, ProteinSearcher.AssignPolicy policy, int lookahead){
			checkProfile(passes,true);
			enter(modelsByContig);
			try{return buildPreparedBin(contigs, id, status, domain, phylum, null, modelsByContig, passes,
				binding, searcher, policy, lookahead, true);}
			finally{leave();}
		}
		/** Original-source feature maps use the same loaded profile as grading input capture. */
		ArrayList<String> buildMapRows(final ArrayList<Read> contigs, final String domain, final GeneModel model,
				final ProteinSearcher.AssignmentBinding binding, final ProteinSearcher searcher,
				final ProteinSearcher.AssignPolicy policy, final int lookahead, final GeneMapSink sink){
			if(profile==null || binding==null || searcher==null || policy==null || sink==null){
				throw new IllegalArgumentException("Profile map capture requires an assignment binding, private searcher and sink");
			}
			ProteinSearcher.validateLookahead(policy,lookahead);
			if(sink.requiresGenericRna() && !genericRnaAvailable){
				throw new IllegalArgumentException("Expanded map capture requires the complete authenticated prokaryotic RNA roster");
			}
			enter(model);
			try{return buildRows(contigs,domain,model,profile.passes(),true,searcher,binding,policy,lookahead,
				cacheFeatures(sink,sink.requiresGenericRna()),true);}
			finally{leave();}
		}
		private void checkProfile(final int passes, final boolean perContig){
			if(profile!=null && (passes!=profile.passes() || perContig)){
				throw new IllegalArgumentException("Embedded profile owns the whole-genome pass count and forbids per-contig models");
			}
		}
		/** Streams complete selected annotations for qualification and source-capture consumers.
		 * Unlike cache projection this preserves generic RNA; each invocation owns its sink. */
		public void callFeatures(final ArrayList<Read> contigs, final GeneModel model,
				final int passes, final GeneMapSink sink){
			if(profile==null || sink==null || contigs==null || contigs.isEmpty()){
				throw new IllegalArgumentException("Complete feature capture requires a profile session, input contigs and private sink");
			}
			checkProfile(passes,false);
			if(sink.requiresGenericRna() && !genericRnaAvailable){
				throw new IllegalArgumentException("Expanded feature capture requires the complete authenticated prokaryotic RNA roster");
			}
			enter(model);
			try{callConfiguredContigs(contigs,model,passes,false,sink);}
			finally{leave();}
		}
		/** Registers live work after checking every selected PGM was preloaded. */
		private void enter(GeneModel model){enter(new GeneModel[]{model});}
		/** Registers live work after checking every selected PGM was preloaded. */
		private void enter(GeneModel[] selected){
			synchronized(FastaInCacheRowBuilder.class){
				if(activeSession!=this){throw new IllegalStateException("Caller session is closed");}
				if(selected==null || selected.length<1){throw new IllegalArgumentException("No caller models selected");}
				for(GeneModel model:selected){
					boolean known=false;
					for(GeneModel candidate:models){if(candidate==model){known=true; break;}}
					if(!known){throw new IllegalArgumentException("Caller model was not preloaded for this batch");}
				}
				active++; peakActive=Math.max(peakActive, active);
			}
		}
		/** Records the end of one private caller. */
		private void leave(){
			synchronized(FastaInCacheRowBuilder.class){active--;}
		}
		/** Maximum overlapping bin calls, useful for checking that a batch did not serialize its work. */
		public int peakWorkers(){synchronized(FastaInCacheRowBuilder.class){return peakActive;}}
		/** True only when the resolved profile has the exact complete MAG-QC prokaryotic RNA roster. */
		public boolean hasCompleteRnaRoster(){return genericRnaAvailable;}
		/** Caller must join all workers before restoring the process-wide calling configuration. */
		@Override public void close(){
			synchronized(FastaInCacheRowBuilder.class){
				if(activeSession!=this){return;}
				if(active!=0){throw new IllegalStateException("Join caller workers before closing the batch session");}
				try{if(profile==null){previous.close();}else{profile.endCalling();}}
				finally{activeSession=null;}
			}
		}
		private final GeneModel[] models;
		private final CallerSettings previous;
		private final CallGenes.EmbeddedProfile profile;
		private final boolean genericRnaAvailable, publicRnaDefaults;
		private final int maxContigThreads;
		private int active;
		private int peakActive;
	}

	/** Project complete calls to the same six types represented by CacheBuilder.Acc and gene maps. */
	public static GeneMapSink cacheFeatures(final GeneMapSink sink){
		return cacheFeatures(sink,false);
	}

	/** An expanded sink declares its need before the caller authenticates the selected family roster. */
	public static GeneMapSink cacheFeatures(final GeneMapSink sink, final boolean genericRna){
		if(sink==null){throw new IllegalArgumentException("A cache projection requires a target sink");}
		if(sink.requiresGenericRna() && !genericRna){throw new IllegalArgumentException("The legacy projection cannot feed an expanded RNA sink");}
		return new CacheFeatureSink(sink,genericRna);
	}

	/** Generic RNA competes during calling but is outside the frozen six-type cache/map schema. */
	private static final class CacheFeatureSink implements GeneMapSink{
		CacheFeatureSink(final GeneMapSink target_, final boolean genericRna_){target=target_;genericRna=genericRna_;}
		@Override public boolean requiresGenericRna(){return genericRna;}
		@Override public void contig(Read read,String name){target.contig(read,name);}
		@Override public void assignment(String id,int rank){target.assignment(id,rank);}
		@Override public void feature(Read read,String name,Orf orf){
			assert(orf!=null) : "The calling loop publishes only selected nonnull features";
			if(orf.type==ProkObject.CDS || orf.type==ProkObject.tRNA || orf.type==ProkObject.r16S
				|| orf.type==ProkObject.r23S || orf.type==ProkObject.r5S || orf.type==ProkObject.r18S){target.feature(read,name,orf);}
			else if(genericRna && orf.type==ProkObject.RNA){
				MagQCObservationLayout.requireGenericIndex(orf.ncrnaFamily); target.feature(read,name,orf);
			}
		}
		private final GeneMapSink target;
		private final boolean genericRna;
	}

	/** Accessed only under the builder class monitor; legacy adapters cannot reconfigure an active batch. */
	private static CallerSession activeSession;

	/** Shared caller outputs; cache formatting and prepared aggregation consume the same accounting. */
	private static final class CallerData{
		CallerData(final HashMap<String,CacheBuilder.Acc> accs_,
				final ArrayList<ProteinSequence> proteins_,
				final HashMap<String,String> proteinToContig_){
			accs=accs_; proteins=proteins_; proteinToContig=proteinToContig_;
		}
		final HashMap<String,CacheBuilder.Acc> accs;
		final ArrayList<ProteinSequence> proteins;
		final HashMap<String,String> proteinToContig;
	}

	/** Checks the integer CDS coding accumulator before invoking the canonical Acc accounting. */
	private static void addOrfChecked(final CacheBuilder.Acc acc, final Orf orf){
		if(orf==null){return;}
		if(orf.type==ProkObject.CDS){
			long len=(long)orf.stop-(long)orf.start+1L;
			if(len<0){len=-len;}
			if(len<0 || len>Integer.MAX_VALUE || acc.cds==Integer.MAX_VALUE ||
				acc.coding>Integer.MAX_VALUE-len || acc.glenSum>Long.MAX_VALUE-len ||
				(len>0 && (len>Long.MAX_VALUE/len || acc.glenSq>Long.MAX_VALUE-len*len))){
				throw overflow("CDS accounting", "contig="+orf.scafName);
			}
		}else if(orf.type==ProkObject.tRNA && acc.trna==Integer.MAX_VALUE){
			throw overflow("trna_total", "contig="+orf.scafName);
		}else if(orf.type==ProkObject.r16S && acc.r16==Integer.MAX_VALUE){
			throw overflow("r16", "contig="+orf.scafName);
		}else if(orf.type==ProkObject.r23S && acc.r23==Integer.MAX_VALUE){
			throw overflow("r23", "contig="+orf.scafName);
		}else if(orf.type==ProkObject.r5S && acc.r5==Integer.MAX_VALUE){
			throw overflow("r5", "contig="+orf.scafName);
		}else if(orf.type==ProkObject.r18S && acc.rother==Integer.MAX_VALUE){
			throw overflow("rother", "contig="+orf.scafName);
		}
		if(orf.type==ProkObject.RNA && activeSession!=null && activeSession.genericRnaAvailable){
			if(!(activeSession.publicRnaDefaults && MagQCCallerProfile.additionalPublicRna(orf.ncrnaFamily))){
				MagQCObservationLayout.requireGenericIndex(orf.ncrnaFamily);
			}
		}
		acc.addOrf(orf);
	}

	/** Adds a nonnegative long with an explicit overflow guard. */
	private static long addPositive(final long old, final long add, final String field, final String id){
		if(add<0 || old<0 || old>Long.MAX_VALUE-add){throw overflow(field,id);} return old+add;
	}
	/** Adds a nonnegative int with an explicit overflow guard. */
	private static int addInt(final int old, final int add, final String field, final String id){
		if(add<0 || old<0 || old>Integer.MAX_VALUE-add){throw overflow(field,id);} return old+add;
	}
	/** Creates the uniform prepared-aggregation overflow exception. */
	private static RuntimeException overflow(final String field, final String id){return new ArithmeticException("Prepared "+field+" overflow for "+id);}

	/**
	 * Assigns each translated CDS to zero-or-one family via the canonical {@link
	 * ProteinSearcher#assignFamily} and records one family copy per ASSIGNED CDS at its roster rank
	 * ({@link ProteinSearcher.FamilyAssignment#familyIdx}). No fallback: a rejection records nothing.
	 * One {@link ProteinSearcher.ShortlistScratch} is allocated via {@link
	 * ProteinSearcher.AssignmentBinding#newScratch()} and reused across every CDS (this runs inside the
	 * {@code synchronized}, single-threaded {@link #buildRows}, matching assignFamily's own reuse
	 * contract). assignFamily's empty-Q guard returns {@code NO_VALID_KMER}; the generic rejection path
	 * below records nothing. This implements the accepted discard policy for CDSs with no valid 5-mer.
	 */
	private static void assignFamiliesViaBinding(final HashMap<String, CacheBuilder.Acc> accs,
			final ArrayList<ProteinSequence> proteins, final HashMap<String, String> proteinToContig,
			final ProteinSearcher.AssignmentBinding binding, final ProteinSearcher searcher,
			final ProteinSearcher.AssignPolicy policy, final int lookahead){
		assignFamiliesViaBinding(accs,proteins,proteinToContig,binding,searcher,policy,lookahead,null);
	}

	/** Shares the canonical assignment result with a coordinate sink without scoring a protein twice. */
	private static void assignFamiliesViaBinding(final HashMap<String, CacheBuilder.Acc> accs,
			final ArrayList<ProteinSequence> proteins, final HashMap<String, String> proteinToContig,
			final ProteinSearcher.AssignmentBinding binding, final ProteinSearcher searcher,
			final ProteinSearcher.AssignPolicy policy, final int lookahead, final GeneMapSink sink){
		assert(proteins!=null && proteinToContig!=null && searcher!=null)
			: "assignFamiliesViaBinding requires the binding path's non-null protein/contig maps + searcher "
			+"(buildRowsWithAssignments guarantees a non-null searcher, so buildRows builds both maps at 148-149).";
		final ProteinSearcher.ShortlistScratch scratch=binding.newScratch();
		for(final ProteinSequence protein : proteins){
			final ProteinSearcher.FamilyAssignment result=
				searcher.assignFamily(binding,protein,scratch,policy,lookahead);
			if(sink!=null){sink.assignment(protein.id,result.isAssigned() ? result.familyIdx : -1);}
			if(!result.isAssigned()){continue;}//rejection -> no family copy, NO fallback
			recordFamily(accs,proteinToContig,protein.id,result.familyIdx);
		}
	}

	/** One tracked winning CDS contributes one dense-rank copy and one mapped CDS in either backend. */
	private static void recordFamily(final HashMap<String,CacheBuilder.Acc> accs,
			final HashMap<String,String> proteinToContig,final String proteinId,final int rank){
		assert(rank>=0) : "Only an accepted tracked winner may increment the shared cache counters";
		final String contig=proteinToContig.get(proteinId);
		if(contig==null){throw new RuntimeException("Missing contig owner for translated protein "+proteinId);}
		final CacheBuilder.Acc acc=accs.get(contig);
		if(acc==null){throw new RuntimeException("Missing accumulator for translated protein contig "+contig);}
		final int old=acc.fam.get(rank);
		if(old==Integer.MAX_VALUE || acc.mapped==Integer.MAX_VALUE){throw overflow("family assignment",contig);}
		acc.fam.put(rank,old<0 ? 1 : old+1);acc.mapped++;
	}

	/**
	 * One bin owns each observer; the observer copies any retained data before native ORFs can be mutated.
	 *
	 * Callbacks receive borrowed objects before translation. {@code finish} runs
	 * after calling and translation complete.
	 */
	interface CallObserver{
		void feature(Read read, String contig, Orf orf);
		void finish();
	}

	/** Optional whole-genome capture; implementations copy mutable caller data before returning. */
	public interface GeneMapSink {
		/** Expanded sinks require an authenticated complete RNA profile and cannot use the legacy projection. */
		default boolean requiresGenericRna(){return false;}
		/** Registers an original contig, including contigs without annotations. */
		void contig(Read read, String name);
		/** Copies one original ORF before translation can temporarily mutate it. */
		void feature(Read read, String name, Orf orf);
		/** Associates the exact translated protein ID with its accepted rank or -1. */
		void assignment(String proteinId, int familyRank);
	}

	/** Optional exact-query export; implementations must copy mutable CallGenes bytes before returning. */
	interface RawTranslationSink{
		/** Records the final raw CallGenes bytes that successfully entered ProteinSequence validation. */
		void protein(String contig, ProteinSequence query, byte[] rawAminoAcids);
		default boolean needsGeneMetrics(){return false;}
		default void protein(String contig, ProteinSequence query, byte[] rawAminoAcids,byte[] bases,int start,int stop){
			protein(contig,query,rawAminoAcids);
		}
	}

	/**
	 * Mirrors CallGenes.parse()'s bare-invocation boundary-net default.  The
	 * BBTools method is package-private in {@code prok.TrnaCaller}; reflection is
	 * confined to this compatibility bridge so the public BBTools tree remains
	 * untouched.  An already configured boundary state is preserved.
	 */
	private static void loadDefaultTrnaBoundaryNet(){
		try{
			final Class<?> clazz=Class.forName("prok.TrnaCaller");
			final Field refine=boundaryField(clazz);
			if(refine.getBoolean(null)){return;}
			final prok.FamilyResourceResolver resolver=new prok.FamilyResourceResolver();
			final String net=resolver.resolve("tRNA", "boundary", null).path;
			final String start=resolver.resolve("tRNA", "boundary_start", null).path;
			final String stop=resolver.resolve("tRNA", "boundary_stop", null).path;
			if(net==null || start==null || stop==null){
				throw new RuntimeException("CallGenes boundary resources unresolved: net="+net+
					" start="+start+" stop="+stop);
			}
			final Method load=clazz.getDeclaredMethod("loadBoundaryNet", String.class, String.class,
				String.class, String.class);
			load.setAccessible(true);
			load.invoke(null, net, net, start, stop);
		}catch(final RuntimeException e){throw e;
		}catch(final Exception e){throw new RuntimeException("Could not mirror CallGenes boundary-net default", e);}
	}

	/** Reads the package-private BBTools boundary state through the same bridge. */
	private static boolean boundaryRefinement(){
		try{return boundaryField(Class.forName("prok.TrnaCaller")).getBoolean(null);}
		catch(final Exception e){throw new RuntimeException("Could not inspect CallGenes boundary state", e);}
	}

	/** Sets the package-private BBTools boundary state for the focused regression. */
	private static void setBoundaryRefinement(final boolean value){
		try{boundaryField(Class.forName("prok.TrnaCaller")).setBoolean(null, value);}
		catch(final Exception e){throw new RuntimeException("Could not restore CallGenes boundary state", e);}
	}

	/** Resolves the package-private state field without changing the BBTools source tree. */
	private static Field boundaryField(final Class<?> clazz) throws Exception{
		final Field refine=clazz.getDeclaredField("REFINE_BOUNDARIES");
		refine.setAccessible(true);
		return refine;
	}

	/** Shared capture/replay lookup key; the raw Read.id remains the full source identity. */
	static String canonicalName(final String id){
		if(id==null || id.length()==0){throw new RuntimeException("Empty contig id.");}
		int end=id.length();
		for(int i=0; i<end; i++){
			if(Character.isWhitespace(id.charAt(i))){end=i; break;}
		}
		final StringBuilder sb=new StringBuilder(end);
		for(int i=0; i<end; i++){sb.append(id.charAt(i)==' ' ? '_' : id.charAt(i));}
		return sb.toString();
	}
}
