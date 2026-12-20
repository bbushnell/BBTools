package clade;

import java.nio.ByteBuffer;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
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
	boolean hasMarker(boolean is16S){return is16S ? marker16!=null : marker18!=null;}

	List<Hit> topHits(Clade query, int limit, boolean banSelf){
		if(limit<1 || !query.hasSSU()){return Collections.emptyList();}
		return mergeCopyHits(nominateCopies(query, limit, banSelf));
	}

	static List<Hit> mergeCopyHits(List<CopyHits> copies){
		if(copies.isEmpty()){return Collections.emptyList();}
		if(copies.size()==1){return copies.get(0).hits;}

		// Each copy has already used its own quota. Keep the strongest vote for
		// each positive taxID and use resident identity for unassigned references.
		Map<Integer, Hit> known=new HashMap<>();
		Map<Clade, Hit> unknown=new IdentityHashMap<>();
		for(CopyHits copy : copies){
			for(Hit hit : copy.hits){
				final int tid=hit.ref.taxID;
				if(tid>0){known.merge(tid, hit, SsuCandidateIndex::strongerHit);}
				else{unknown.merge(hit.ref, hit, SsuCandidateIndex::strongerHit);}
			}
		}
		ArrayList<Hit> merged=new ArrayList<>(known.values());
		merged.addAll(unknown.values());
		merged.sort(BEST_FIRST);
		return merged;
	}

	/** One result per physical copy, including copies with no matches or no reference table. */
	List<CopyHits> nominateCopies(Clade query, int limit, boolean banSelf){
		ArrayList<CopyHits> copies=new ArrayList<>();
		nominateMarkerCopies(copies, query, true, marker16, limit, banSelf);
		nominateMarkerCopies(copies, query, false, marker18, limit, banSelf);
		return copies;
	}

	private void nominateMarkerCopies(ArrayList<CopyHits> copies, Clade query, boolean is16S,
			MarkerIndex marker, int limit, boolean banSelf){
		final int count=query.ssuCopyCount(is16S);
		// Retain only top hits, so repeated sequences share bounded work and
		// every physical copy still carries an independent marker-local ordinal.
		Map<ByteBuffer, List<Hit>> cached=(count>1 && marker!=null && limit>0 ? new HashMap<>() : null);
		for(int i=0; i<count; i++){
			final byte[] bases=query.ssuCopy(is16S, i);
			final List<Hit> hits=cached==null ? markerHits(query, marker, bases, limit, banSelf) :
					cached.computeIfAbsent(ByteBuffer.wrap(bases),
							key -> markerHits(query, marker, bases, limit, banSelf));
			copies.add(new CopyHits(is16S, i, hits));
		}
	}

	private List<Hit> markerHits(Clade query, MarkerIndex marker, byte[] bases, int limit, boolean banSelf){
		if(marker==null || limit<1){return Collections.emptyList();}
		final int[] votes=marker.votes(bases);
		if(votes==null){return Collections.emptyList();}

		PriorityQueue<Hit> best=new PriorityQueue<>(BEST_FIRST.reversed());
		int groupOrdinal=-1, groupMatches=0;
		for(int pos=0; pos<votes.length; pos++){
			final int matches=votes[pos];
			if(matches==0){continue;}
			final int ordinal=marker.ordinals[pos];
			final Clade ref=refs[ordinal];
			if(ref==query || (banSelf && ref.taxID==query.taxID)){continue;}
			// References are in taxID order. Duplicate positive taxIDs share one
			// place in this copy's quota and unknown IDs keep their own places.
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
		return Collections.unmodifiableList(hits);
	}

	private static Hit strongerHit(Hit a, Hit b){
		return BEST_FIRST.compare(a, b)<=0 ? a : b;
	}

	static final class CopyHits {
		CopyHits(boolean is16S_, int ordinal_, List<Hit> hits_){
			is16S=is16S_;
			ordinal=ordinal_;
			hits=hits_;
		}

		final boolean is16S;
		final int ordinal;
		final List<Hit> hits;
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
