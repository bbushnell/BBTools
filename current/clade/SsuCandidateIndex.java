package clade;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.PriorityQueue;
import java.util.Set;

import cardinality.DynamicDemiLog;
import ddl.DDLIndexBase;
import ddl.DDLRecord;
import structures.IntList;

/** Two marker-specific tables sharing a single set of QuickClade reference identities. */
final class SsuCandidateIndex {

	SsuCandidateIndex(ArrayList<Clade> residents, int threads) {
		residents.sort(Comparator.comparingInt(clade -> clade.taxID));
		ArrayList<Clade> references=new ArrayList<>();
		ArrayList<DDLRecord> records16=new ArrayList<>(), records18=new ArrayList<>();
		IntList ordinals16=new IntList(), ordinals18=new IntList();
		Set<Clade> seen=Collections.newSetFromMap(new IdentityHashMap<>());
		for(Clade ref : residents){
			if(!seen.add(ref)){continue;}
			DynamicDemiLog ddl16=sketch(ref.r16S), ddl18=sketch(ref.r18S);
			if(ddl16==null && ddl18==null){continue;}

			final int ordinal=references.size();
			references.add(ref);
			if(ddl16!=null){
				ordinals16.add(ordinal);
				records16.add(new DDLRecord(ddl16));
			}
			if(ddl18!=null){
				ordinals18.add(ordinal);
				records18.add(new DDLRecord(ddl18));
			}
		}
		refs=references.toArray(new Clade[0]);
		marker16=records16.isEmpty() ? null : new MarkerIndex(records16, ordinals16, threads);
		marker18=records18.isEmpty() ? null : new MarkerIndex(records18, ordinals18, threads);
	}

	int size(){return refs.length;}
	int size16(){return marker16==null ? 0 : marker16.ordinals.length;}
	int size18(){return marker18==null ? 0 : marker18.ordinals.length;}

	List<Hit> topHits(Clade query, int limit, boolean banSelf){
		if(limit<1){return Collections.emptyList();}
		final int[] votes16=marker16==null ? null : marker16.votes(query.r16S);
		final int[] votes18=marker18==null ? null : marker18.votes(query.r18S);
		if(votes16==null && votes18==null){return Collections.emptyList();}

		// Each posting list is in resident ordinal order. Walk them together to give
		// a dual-marker reference its strongest vote and only one place in the quota.
		PriorityQueue<Hit> best=new PriorityQueue<>(BEST_FIRST.reversed());
		int pos16=0, pos18=0;
		int groupOrdinal=-1, groupMatches=0;
		for(int ordinal=0; ordinal<refs.length; ordinal++){
			final int matches16=votes16!=null && pos16<votes16.length &&
				marker16.ordinals[pos16]==ordinal ? votes16[pos16++] : 0;
			final int matches18=votes18!=null && pos18<votes18.length &&
				marker18.ordinals[pos18]==ordinal ? votes18[pos18++] : 0;
			final int matches=Math.max(matches16, matches18);
			if(matches==0){continue;}
			final Clade ref=refs[ordinal];
			if(ref==query || (banSelf && ref.taxID==query.taxID)){continue;}
			// Positive taxIDs are contiguous, even if taxonomy remapping left
			// multiple original objects. Unknown IDs do not identify a taxon.
			if(groupOrdinal>=0 && ref.taxID>0 && ref.taxID==refs[groupOrdinal].taxID){
				if(matches>groupMatches){
					groupOrdinal=ordinal;
					groupMatches=matches;
				}
			}else{
				keep(best, limit, groupOrdinal, groupMatches);
				groupOrdinal=ordinal;
				groupMatches=matches;
			}
		}
		keep(best, limit, groupOrdinal, groupMatches);

		ArrayList<Hit> hits=new ArrayList<>(best);
		hits.sort(BEST_FIRST);
		return hits;
	}

	private void keep(PriorityQueue<Hit> best, int limit, int ordinal, int matches){
		if(ordinal<0){return;}
		if(best.size()==limit){
			// A later ordinal loses a tie to every hit already in the heap.
			if(matches<=best.peek().matches){return;}
			best.remove();
		}
		best.add(new Hit(refs[ordinal], ordinal, matches));
	}

	private static DynamicDemiLog sketch(byte[] bases){
		if(bases==null || bases.length<K){return null;}
		// The genome DDL loader sets the process-wide exponent before this runs.
		DynamicDemiLog ddl=DynamicDemiLog.create(BUCKETS, K, SEED, 0f, true);
		ddl.hash(bases, null);
		return ddl.filledBuckets()==0 ? null : ddl;
	}

	static final class Hit {
		Hit(Clade ref, int ordinal, int matches){
			this.ref=ref;
			this.ordinal=ordinal;
			this.matches=matches;
		}

		final Clade ref;
		final int ordinal;
		final int matches;
	}

	private static final class MarkerIndex {
		MarkerIndex(ArrayList<DDLRecord> records, IntList ordinals, int threads){
			this.ordinals=ordinals.toArray();
			index=DDLIndexBase.create(BUCKETS);
			index.addAll(records, threads);
		}

		int[] votes(byte[] bases){
			DynamicDemiLog query=sketch(bases);
			return query==null ? null : index.query(query);
		}

		final int[] ordinals;
		final DDLIndexBase index;
	}

	private static final Comparator<Hit> BEST_FIRST=Comparator.comparingInt((Hit hit) -> hit.matches)
		.reversed().thenComparingInt(hit -> hit.ordinal);
	private static final int K=19;
	private static final int BUCKETS=128;
	private static final long SEED=12345L;

	private final Clade[] refs;
	private final MarkerIndex marker16;
	private final MarkerIndex marker18;
}
