package clade;

import java.util.ArrayList;
import java.util.LinkedHashMap;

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
		QueryResult qr=new QueryResult();

		if(all==null || all.isEmpty()){
			qr.displayList=all;
			return qr;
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
		LinkedHashMap<Integer, Comparison> kept=new LinkedHashMap<Integer, Comparison>();

		// Top clade hits by kmer
		int cladeCount=0;
		for(Comparison c : cladeHits){
			if(cladeCount>=recordsToGenerate) break;
			if(!kept.containsKey(c.ref.taxID)){
				kept.put(c.ref.taxID, c);
			}
			cladeCount++;
		}
		Clade topCladeRef=cladeHits.isEmpty() ? null : cladeHits.get(0).ref;
		qr.topCladeTID=(topCladeRef!=null ? topCladeRef.taxID : -1);

		// Top sketch hits by matches*wkid
		int sketchCount=0;
		for(Comparison c : sketchHits){
			if(sketchCount>=maxSketchHits) break;
			if(!kept.containsKey(c.ref.taxID)){
				kept.put(c.ref.taxID, c);
			}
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
			if(c.ssuIndexMatches>0){kept.putIfAbsent(c.ref.taxID, c);}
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
			if(!kept.containsKey(bestSSU.ref.taxID)){
				kept.put(bestSSU.ref.taxID, bestSSU);
			}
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
			CladeRanking.scoreAndResort(display, Clade.DDL_BUCKETS);
		}

		// Cache confidence over the FINAL (ranking-sorted) list, so the cached hits are EXACTLY the
		// ones write() prints (it caps at maxHitsToPrint == recordsToDisplay in this same order).
		// The V2 model reads two of its input dimensions from OTHER hits of this query (the
		// strongest competitor, and the most taxonomically remote hit among the top ten), so each
		// hit is scored against the whole display list -- the per-query group the training vectors
		// were built from. Only the displayable rows are scored (the pool is generated to
		// TOP_EXAMINE depth regardless of records=, so scoring all of it would be wasted work).
		final int nConf=Math.min(showRecords ? Math.max(recordsToDisplay, 1) : 1, display.size());
		for(int i=0; i<nConf; i++){display.get(i).cacheConfidence(display, i);}

		qr.displayList=display;
		return qr;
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
