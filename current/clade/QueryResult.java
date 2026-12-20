package clade;

import java.util.ArrayList;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import idaligner.IDAligner;
import tax.TaxTree;

/**
 * Centralizes the per-query search pipeline: clade search, sketch lookup,
 * SSU alignment, composite scoring, and display list assembly.
 *
 * The display list is the union of:
 *   - Top X records by kmer distance (k5dif or 2*k4dif)
 *   - Top X records by DDL sketch similarity (matches * wkid)
 *   - References nominated by the 16S/18S index, plus the best exact SSU alignment
 * Deduplicated by TID, sorted by composite score.
 *
 * @author Chloe, Zhongli
 */
public class QueryResult {

	ArrayList<Comparison> displayList;
	int topCladeTID=-1;
	int topSketchTID=-1;
	int topSSUTID=-1;

	/**
	 * @param recordsToGenerate How many candidates to keep per ranking when assembling the
	 *   display list. This is a GENERATION depth, not a display count -- confidence reads the
	 *   top CladeConfidence.TOP_EXAMINE of the sorted union, so the pool must be at least that
	 *   deep regardless of how many rows the user asked to print.
	 */
	static QueryResult build(Clade query, CladeIndex index, int maxHits,
			int recordsToGenerate, int recordsToDisplay, boolean showRecords, IDAligner ssa){
		return build(query, index, maxHits, recordsToGenerate, recordsToDisplay,
			showRecords, ssa, CladeIndex.maxSketchHits);
	}

	static QueryResult build(Clade query, CladeIndex index, int maxHits,
			int recordsToGenerate, int recordsToDisplay, boolean showRecords,
			IDAligner ssa, int maxSketchHits){
		return build(query, index, maxHits, recordsToGenerate, recordsToDisplay,
			showRecords, ssa, maxSketchHits, true);
	}

	/** False uses cached-lineage sketch LCA, independent of unrelated loaded taxonomy. */
	static QueryResult build(Clade query, CladeIndex index, int maxHits,
			int recordsToGenerate, int recordsToDisplay, boolean showRecords,
			IDAligner ssa, int maxSketchHits, boolean useSharedTree){

		ArrayList<Comparison> all=useSharedTree ? index.findBest(query, maxHits, maxSketchHits) :
			index.findBest(query, maxHits, maxSketchHits, false);
		return rank(all, recordsToGenerate, recordsToDisplay, showRecords, ssa, maxSketchHits);
	}

	/** Normal server search with the options of this request. */
	static QueryResult build(Clade query, CladeIndex index, CladeContext context, IDAligner ssa){
		final int sketchHits=context.sketchHits();
		ArrayList<Comparison> all=index.findBest(query, context.searchDepth(), sketchHits, false,
			context.useSsuIndex, context.banSelf || CladeIndex.banSelf);
		return rank(all, context.recordsToGenerate(), context.hits, false, ssa, sketchHits);
	}

	private static QueryResult rank(ArrayList<Comparison> all, int recordsToGenerate,
			int recordsToDisplay, boolean showRecords, IDAligner ssa, int maxSketchHits){
		return rank(all, recordsToGenerate, recordsToDisplay, showRecords, ssa, maxSketchHits,
				false, Clade.DDL_BUCKETS, CladeConfidence.defaultBuckets());
	}

	private static QueryResult rank(ArrayList<Comparison> all, int recordsToGenerate,
			int recordsToDisplay, boolean showRecords, IDAligner ssa, int maxSketchHits,
			boolean structured, int rankingBuckets, int confidenceBuckets){
		QueryResult qr=new QueryResult();

		if(all==null || all.isEmpty()){
			qr.displayList=all;
			return qr;
		}

		// Every source nominates resident Clades. Rank each using its own sketch and spectra.
		if(structured || Clade.MAKE_DDLS){
			for(Comparison c : all){
				if(c.ref!=null){c.requireSketchComparison();}
			}
		}

		// SSU align all entries
		if(Clade.callSSU && ssa!=null){
			for(Comparison comp : all){comp.align(ssa);}
		}

		// Separate clade hits from sketch-only hits; skip null refs
		ArrayList<Comparison> cladeHits=new ArrayList<Comparison>();
		ArrayList<Comparison> sketchHits=new ArrayList<Comparison>();
		for(Comparison c : all){
			if(c.ref==null) continue;
			if(c.isSketchHit) sketchHits.add(c);
			else if(!c.isSsuIndexOnly) cladeHits.add(c);
		}

		// Sort clade hits by effective k5dif (lower = better match)
		cladeHits.sort((a, b) -> Float.compare(effectiveKdif(a), effectiveKdif(b)));

		// Sort sketch hits by matches*wkid (higher = better match)
		sketchHits.sort((a, b) -> Float.compare(sketchScore(b), sketchScore(a)));

		// Collect the per-source nominees and the best aligned SSU.
		LinkedHashMap<Object, Comparison> kept=new LinkedHashMap<>();

		// Top clade hits by kmer
		int cladeCount=0;
		for(Comparison c : cladeHits){
			if(cladeCount>=recordsToGenerate) break;
			kept.putIfAbsent(resultKey(c.ref, structured), c);
			cladeCount++;
		}
		Clade topCladeRef=cladeHits.isEmpty() ? null : cladeHits.get(0).ref;
		qr.topCladeTID=(topCladeRef!=null ? topCladeRef.taxID : -1);

		// Top sketch hits by matches*wkid
		int sketchCount=0;
		for(Comparison c : sketchHits){
			if(sketchCount>=maxSketchHits) break;
			kept.putIfAbsent(resultKey(c.ref, structured), c);
			sketchCount++;
		}
		Clade topSketchRef=null;
		if(!sketchHits.isEmpty()){
			topSketchRef=sketchHits.get(0).ref;
			qr.topSketchTID=topSketchRef.taxID;
		}else if(topCladeRef!=null && cladeHits.get(0).sketchTaxID>0){
			qr.topSketchTID=cladeHits.get(0).sketchTaxID;
		}

		// A reference can be nominated by multiple sources. Keep the original comparison and its metrics.
		for(Comparison c : all){
			if(c.ssuIndexMatches>0){kept.putIfAbsent(resultKey(c.ref, structured), c);}
		}

		// Top 1 SSU hit
		Comparison bestSSU=null;
		for(Comparison c : all){
			if(c.ref!=null && c.ssudif<1f){
				if(bestSSU==null || c.ssudif<bestSSU.ssudif) bestSSU=c;
			}
		}
		if(bestSSU!=null){
			qr.topSSUTID=bestSSU.ref.taxID;
			kept.putIfAbsent(resultKey(bestSSU.ref, structured), bestSSU);
		}

		// Build display list sorted by composite score (higher = better)
		ArrayList<Comparison> display=new ArrayList<Comparison>(kept.values());
		final Clade fTopClade=topCladeRef;
		final Clade fTopSketch=topSketchRef;
		//CLEVER [verified in-file]: display list is a union of spectra, genome sketch and SSU index nominees plus the best exact SSU alignment, deduped by taxID via LinkedHashMap, then sorted by compositeScore. ALL sorts here use Float.compare (NaN-safe -- NaN sorts as max, consistently) unlike Comparison.compareTo's raw `<`, so a NaN dif won't break the sort contract.
		//Computed ONCE per hit rather than inside the comparator, which previously re-derived
		//it O(n log n) times (each call does several sqrt/log); also makes it available to print
		//and to feed a ranking model.
		for(Comparison c : display){c.composite=c.compositeScore(lcaFor(c, fTopClade, fTopSketch));}
		display.sort((a, b) -> Float.compare(b.composite, a.composite));

		// Ranking: re-sort by neural net score if available (not fast mode, not absent).
		// MUST run BEFORE confidence is cached. The confidence net's alt-hit dimensions read the
		// NEIGHBOR ORDER (strongest competitor, most remote among the top ten), and its slow
		// (49-dim) variant reads each hit's rankingScore as an input -- both are only correct once
		// ranking has scored and re-sorted the list. The training vectors were built from this
		// post-ranking order, so caching earlier scored against a different neighbor set and never
		// saw the ranking dim; it also cached the pre-ranking top-N while write() prints the
		// post-ranking top-N, leaving promoted hits uncached (they fell to the legacy path).
		if(CladeRanking.ready() && Clade.MAKE_DDLS){
			CladeRanking.scoreAndResort(display, rankingBuckets);
		}

		// Cache confidence over the FINAL (ranking-sorted) list, so the cached hits are EXACTLY the
		// ones write() prints (it caps at maxHitsToPrint == recordsToDisplay in this same order).
		// The V2 model reads two of its input dimensions from OTHER hits of this query (the
		// strongest competitor, and the most taxonomically remote hit among the top ten), so each
		// hit is scored against the whole display list -- the per-query group the training vectors
		// were built from. Only the displayable rows are scored (the pool is generated to
		// TOP_EXAMINE depth regardless of records=, so scoring all of it would be wasted work).
		final int nConf=Math.min(showRecords ? Math.max(recordsToDisplay, 1) : 1, display.size());
		for(int i=0; i<nConf; i++){
			if(structured){display.get(i).cacheConfidence(display, i, confidenceBuckets);}
			else{display.get(i).cacheConfidence(display, i);}
		}

		qr.displayList=display;
		return qr;
	}

	private static Object resultKey(Clade ref, boolean structured){
		return structured && ref.taxID<=0 ? ref : Integer.valueOf(ref.taxID);
	}

	static QuickCladeResult.Query structured(Clade query, int ordinal, CladeIndex index, CladeContext options,
			TaxTree tree, IDAligner aligner, QuickCladeAlt.Workspace workspace){
		if(query==null || !query.finished()){throw new IllegalArgumentException("Structured QuickClade requires finished queries");}
		final int refBuckets=index.refDDLBuckets();
		// Use a query value for both direct and wire callers. Resident Java identity is never a filter.
		final Clade search=query.copyForSearch();
		final int records=Math.max(CladeConfidence.TOP_EXAMINE, options.hits);
		final int sketchHits=Math.min(records, Math.max(index.size(), index.sketchRecordCount()));
		final int displayLimit=Math.min(options.hits, options.caprecords);
		final int depth=Math.min(Math.max(50, options.hits), Math.max(1, index.size()));
		final boolean banSelf=options.banSelf || CladeIndex.banSelf;
		final boolean enableSsu=options.useSsuIndex && CladeIndex.USE_SSU_INDEX && Clade.callSSU;
		final ArrayList<SsuCandidateIndex.CopyHits> copies=new ArrayList<>();
		final ArrayList<Comparison> pool=index.findBest(search, depth, sketchHits, false, enableSsu, banSelf, copies);
		final int effectiveBuckets=refBuckets>0 ? refBuckets : search.ddl==null ? 0 : search.ddl.buckets;
		final QueryResult ranked=rank(pool, records, displayLimit, true, aligner, sketchHits,
				true, effectiveBuckets, CladeIndex.USE_SKETCH_INDEX ? Math.max(refBuckets, 0) : 0);
		final ArrayList<Comparison> display=ranked.displayList;
		final Comparison top=display.isEmpty() ? null : display.get(0);
		final IdentityHashMap<Clade, QuickCladeTaxonomy> taxonomies=new IdentityHashMap<>();
		final QuickCladeAlt.Evidence evidence=QuickCladeAlt.select(index, top, pool, taxonomies, tree, workspace);

		final int count=Math.min(displayLimit, display.size());
		final ArrayList<QuickCladeResult.Hit> hits=new ArrayList<>(count);
		for(int i=0; i<count; i++){
			final Comparison c=display.get(i);
			final QuickCladeTaxonomy tax=QuickCladeAlt.taxonomy(taxonomies, c.ref, tree);
			final Map<String, Float> confidence=new LinkedHashMap<>();
			for(int level=TaxTree.SUBSPECIES; level<=TaxTree.DOMAIN; level++){
				confidence.put(TaxTree.levelToString(level), numeric(c.confidence(level)));
			}
			hits.add(new QuickCladeResult.Hit(i+1, c.ref.taxID>0 ? c.ref.taxID : -1, c.ref.name, tax.lineage,
					tax.ranks, numeric(c.ani), numeric(c.wkid), numeric(c.kid),
					c.k5Measured ? numeric(c.k5dif) : -1, c.kmerMatches, numeric(c.composite),
					confidence, numeric(c.exactSsuIdentity), numeric(c.gcdif), numeric(c.cagadif), numeric(c.hhdif),
					numeric(c.completeness)));
		}
		final ArrayList<QuickCladeResult.SsuCopy> ssu=new ArrayList<>();
		projectCopies(ssu, search, true, index.ssuIndex(), enableSsu, copies, 0);
		projectCopies(ssu, search, false, index.ssuIndex(), enableSsu, copies, search.ssuCopyCount(true));
		return new QuickCladeResult.Query(ordinal, query.name, query.hasSsuSequence(), boxed(evidence.total),
				boxed(evidence.exclusive), hits, evidence.alternatives, ssu);
	}

	private static List<Integer> boxed(int[] counts){
		final ArrayList<Integer> values=new ArrayList<>(counts.length);
		for(int count : counts){values.add(count);}
		return values;
	}

	private static void projectCopies(List<QuickCladeResult.SsuCopy> out, Clade query, boolean is16S,
			SsuCandidateIndex index, boolean enabled, List<SsuCandidateIndex.CopyHits> copies, int offset){
		final boolean available=enabled && index!=null && index.hasMarker(is16S);
		final String status=!enabled ? "disabled" : available ? "evaluated" : "unavailable";
		for(int copy=0; copy<query.ssuCopyCount(is16S); copy++){
			List<QuickCladeResult.Nomination> nominations=null;
			if(available){
				final SsuCandidateIndex.CopyHits evidence=copies.get(offset+copy);
				nominations=new ArrayList<>(evidence.hits.size());
				for(SsuCandidateIndex.Hit hit : evidence.hits){
					nominations.add(new QuickCladeResult.Nomination(hit.ref.taxID>0 ? hit.ref.taxID : -1, hit.matches));
				}
			}
			out.add(new QuickCladeResult.SsuCopy(QuickCladeAlt.marker(is16S), copy+1, status, nominations));
		}
	}

	private static float numeric(float value){
		return Float.isFinite(value) && value>=0 ? value : -1;
	}

	private static float effectiveKdif(Comparison c){
		return (c.k5dif<1f) ? c.k5dif : 2f*c.k4dif;
	}

	private static float sketchScore(Comparison c){
		return Math.max(c.wkid, 0f)*Math.max(c.kmerMatches, 0);
	}

	/** Compute LCA level using cached/resolvable lineage strings. Always returns canonical levels. */
	static int lcaFor(Comparison c, Clade topCladeRef, Clade topSketchRef){
		if(c.sketchLCA>0) return c.sketchLCA;

		Clade other=(c.isSketchHit ? topCladeRef : topSketchRef);
		if(c.ref!=null && other!=null){
			CharSequence refLin=c.ref.safeLineage();
			CharSequence otherLin=other.safeLineage();
			if(refLin!=null && otherLin!=null){
				int level=CladeIndex.lineageLCA(refLin, otherLin);
				if(level>0) return level;
			}
		}
		return TaxTree.LIFE;
	}
}
