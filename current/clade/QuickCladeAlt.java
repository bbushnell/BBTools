package clade;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.List;

import cardinality.DynamicDemiLog;
import tax.TaxTree;

/** Selects alternative evidence over the generated search pool. */
final class QuickCladeAlt {

	static Evidence select(CladeIndex index, Comparison top, List<Comparison> pool,
			IdentityHashMap<Clade, QuickCladeTaxonomy> taxonomy, TaxTree tree, Workspace scratch){
		final Evidence evidence=new Evidence();
		final Comparison[] genome=new Comparison[RANKS], ssu=new Comparison[RANKS];
		final int[] exclusive=new int[RANKS];
		final QuickCladeTaxonomy topTax=top==null ? null : taxonomy(taxonomy, top.ref, tree);
		final boolean genomeAvailable=top!=null && comparable(top);
		final int floor=Math.max(0, CladeIndex.minSketchMatches);

		int divergent=0, unresolved=0, withSketch=0, aboveFloor=0, broadestOutside=-1;
		if(topTax!=null){
			final ArrayList<Contender> contenders=new ArrayList<>();
			final IdentityHashMap<Clade, Boolean> visited=new IdentityHashMap<>();
			for(Comparison pair : pool){
				final Clade ref=pair.ref;
				if(ref==null || ref==top.ref || (ref.taxID>0 && ref.taxID==top.ref.taxID)){continue;}
				final QuickCladeTaxonomy candidateTax=taxonomy(taxonomy, ref, tree);
				final int relation=visited.put(ref, Boolean.TRUE)==null ? topTax.relation(candidateTax) : 0;
				final int mask=relation&((1<<RANKS)-1);
				unresolved|=relation>>>RANKS;
				divergent|=mask;
				if(mask!=0 && pair.exactSsuCopy>0){chooseSsu(index, pair, mask, ssu);}
				if(!comparable(pair)){continue;}

				final int outside=outsideSlot(top.ref, ref, topTax.broadestDifference(candidateTax));
				maximizePrefix(evidence.total, outside, pair.kmerMatches);
				broadestOutside=Math.max(broadestOutside, outside);
				if(genomeAvailable){
					withSketch|=mask;
					final int altMask=pair.kmerMatches>=floor ? mask : 0;
					aboveFloor|=altMask;
					if(altMask!=0 || outside>=0){contenders.add(new Contender(pair, altMask, outside));}
				}
			}
			if(!contenders.isEmpty()){
				chooseGenome(index, top, contenders, aboveFloor, genome, exclusive, evidence.exclusive, broadestOutside, scratch);
			}
		}

		for(int slot=0; slot<RANKS; slot++){
			final int bit=1<<slot, rank=TaxTree.SPECIES+slot;
			final boolean topAssigned=topTax!=null && topTax.assigned(rank);
			final Comparison g=genome[slot], s=ssu[slot];
			final String absent=(unresolved&bit)!=0 ? "unresolved" : "no_eligible";
			final String genomeStatus=g!=null ? "found" : !topAssigned || !genomeAvailable ? "unavailable" :
					(divergent&bit)==0 ? absent : (withSketch&bit)==0 ? "unavailable" : "below_floor";
			final String ssuStatus=s!=null ? "found" : !topAssigned ? "unavailable" :
					(divergent&bit)==0 ? absent : "unavailable";
			evidence.alternatives.add(new QuickCladeResult.Alt(TaxTree.levelToString(rank), genomeStatus, taxId(g),
					g==null ? null : g.ref.name, g==null ? -1 : exclusive[slot], g==null ? -1 : g.kmerMatches,
					ssuStatus, taxId(s), s==null ? null : s.ref.name, s==null ? -1 : s.exactSsuIdentity,
					s==null ? null : marker(s.exactSsuIs16), s==null ? -1 : s.exactSsuCopy));
		}
		return evidence;
	}

	private static int outsideSlot(Clade top, Clade other, int rank){
		if(rank==TaxTree.DOMAIN){return QuickCladeResult.GENOME_MATCH_RANKS.size()-1;}
		if(rank>=TaxTree.SUBSPECIES){return Math.min(rank, TaxTree.PHYLUM)-TaxTree.SUBSPECIES;}
		return top.taxID>0 && other.taxID>0 ? 0 : -1;
	}

	private static void maximizePrefix(int[] counts, int last, int value){
		// Broader differences also qualify at every narrower slot. The prefix is nonincreasing.
		for(int slot=last; slot>=0 && counts[slot]<value; slot--){counts[slot]=value;}
	}

	private static void chooseSsu(CladeIndex index, Comparison pair, int mask, Comparison[] best){
		for(int left=mask; left!=0; left&=left-1){
			final int slot=Integer.numberOfTrailingZeros(left);
			final Comparison old=best[slot];
			if(old==null || pair.exactSsuIdentity>old.exactSsuIdentity ||
					(pair.exactSsuIdentity==old.exactSsuIdentity && index.compareReferenceOrder(pair.ref, old.ref)<0)){
				best[slot]=pair;
			}
		}
	}

	private static void chooseGenome(CladeIndex index, Comparison top, List<Contender> contenders, int eligible,
			Comparison[] best, int[] exclusive, int[] outsideExclusive, int broadestOutside, Workspace scratch){
		final DynamicDemiLog q=top.query.ddl;
		final char[] query=q.maxArray(), leader=top.ref.ddl.maxArray();
		final int unexplained=q.filledBuckets()-top.kmerMatches;
		final boolean subtract=top.kmerMatches<unexplained;
		final int count=Math.min(top.kmerMatches, unexplained);
		if(scratch.positions.length<count){scratch.positions=new int[count];}
		int next=0;
		for(int b=0; b<query.length && next<count; b++){
			if(query[b]!=0 && (query[b]==leader[b])==subtract){scratch.positions[next++]=b;}
		}
		if(next!=count){throw new IllegalStateException("QuickClade ALT counts differ from the top sketch");}

		contenders.sort(Comparator.comparingInt((Contender a) -> a.pair.kmerMatches).reversed());
		for(Contender candidate : contenders){
			final Comparison pair=candidate.pair;
			final int bound=Math.min(pair.kmerMatches, unexplained);
			if((broadestOutside<0 || bound<=outsideExclusive[broadestOutside]) &&
					strictlyBelowAll(bound, eligible, best, exclusive)){break;}
			if((candidate.outside<0 || bound<=outsideExclusive[candidate.outside]) &&
					improvable(index, pair, bound, candidate.mask, best, exclusive)==0){continue;}
			final char[] reference=pair.ref.ddl.maxArray();
			int matches=0;
			for(int i=0; i<count; i++){
				final int b=scratch.positions[i];
				if(query[b]==reference[b]){matches++;}
			}
			final int score=subtract ? pair.kmerMatches-matches : matches;
			maximizePrefix(outsideExclusive, candidate.outside, score);
			int winners=improvable(index, pair, score, candidate.mask, best, exclusive);
			for(; winners!=0; winners&=winners-1){
				final int slot=Integer.numberOfTrailingZeros(winners);
				best[slot]=pair;
				exclusive[slot]=score;
			}
		}
	}

	private static boolean strictlyBelowAll(int bound, int mask, Comparison[] best, int[] exclusive){
		for(int left=mask; left!=0; left&=left-1){
			final int slot=Integer.numberOfTrailingZeros(left);
			if(best[slot]==null || bound>=exclusive[slot]){return false;}
		}
		return true;
	}

	private static int improvable(CladeIndex index, Comparison pair, int score, int mask, Comparison[] best,
			int[] exclusive){
		int wins=0;
		for(int left=mask; left!=0; left&=left-1){
			final int slot=Integer.numberOfTrailingZeros(left);
			final Comparison old=best[slot];
			if(old==null || score>exclusive[slot] || (score==exclusive[slot] &&
					(pair.kmerMatches>old.kmerMatches || (pair.kmerMatches==old.kmerMatches &&
					index.compareReferenceOrder(pair.ref, old.ref)<0)))){
				wins|=1<<slot;
			}
		}
		return wins;
	}

	private static boolean comparable(Comparison pair){
		if(pair.kmerMatches<0 || pair.query==null || pair.ref==null){return false;}
		final DynamicDemiLog query=pair.query.ddl, ref=pair.ref.ddl;
		return query!=null && ref!=null && query.buckets==ref.buckets && query.k==ref.k;
	}

	static QuickCladeTaxonomy taxonomy(IdentityHashMap<Clade, QuickCladeTaxonomy> cache, Clade ref, TaxTree tree){
		return cache.computeIfAbsent(ref, r -> new QuickCladeTaxonomy(r, tree));
	}

	static String marker(boolean is16S){return is16S ? "16S" : "18S";}

	private static int taxId(Comparison c){return c==null || c.ref.taxID<=0 ? -1 : c.ref.taxID;}

	static final class Workspace {
		private int[] positions=new int[0];
	}

	static final class Evidence {
		final List<QuickCladeResult.Alt> alternatives=new ArrayList<>(RANKS);
		final int[] total=new int[QuickCladeResult.GENOME_MATCH_RANKS.size()];
		final int[] exclusive=new int[total.length];

		Evidence(){
			Arrays.fill(total, -1);
			Arrays.fill(exclusive, -1);
		}
	}

	private static final class Contender {
		Contender(Comparison pair_, int mask_, int outside_){
			pair=pair_;
			mask=mask_;
			outside=outside_;
		}
		final Comparison pair;
		final int mask, outside;
	}

	private static final int RANKS=TaxTree.PHYLUM-TaxTree.SPECIES+1;
	private QuickCladeAlt(){}
}

