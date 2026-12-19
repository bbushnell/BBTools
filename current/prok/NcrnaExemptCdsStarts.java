package prok;

import java.util.List;

import map.LongIntMap;
import structures.IntList;

/** Contig-local observation of admitted CDS starts, enabled only for the exemption trace.
 * Groups exact genomic stops by strand, frame and stop truncation. Equal biological
 * starts share one entry while preserving both observed start truncation states.
 * @author Brian, Raiden
 */
final class NcrnaExemptCdsStarts {

	void admitted(final Orf cds){
		final long group=group(cds);
		final int start=biologicalStart(cds);
		final int state=cds.startTruncated ? START_TRUNCATED : START_COMPLETE;
		final int index=find(group, start);
		if(index>=0){flags.set(index, flags.get(index)|state);}
		else{
			final int nextIndex=starts.size;
			links.add(heads.get(group));
			starts.add(start);
			flags.add(state);
			heads.put(group, nextIndex);
		}
	}

	void retainedAfterPruning(final Orf cds){retain(cds, PRUNED_SURVIVOR);}
	void retainedForDp(final Orf cds){retain(cds, DP_INPUT);}

	private void retain(final Orf cds, final int stage){
		final int index=find(group(cds), biologicalStart(cds));
		if(index<0){throw new IllegalStateException("Unobserved retained CDS start on "+cds.scafName+":"+biologicalStart(cds));}
		final int state=flags.get(index);
		assert(stage!=DP_INPUT || (state&PRUNED_SURVIVOR)!=0)
			: "Every DP input survived ordinary per-stop pruning before RNA-aware start selection";
		flags.set(index, state|stage);
	}

	Counts alternatives(final NcrnaExemptRnaSelection.Eviction eviction, final List<Orf> finalRnas){
		final Orf cds=eviction.cds;
		final int start=biologicalStart(cds), stop=biologicalStop(cds);
		final int first=heads.get(group(cds));
		if(first<0){return null;}
		assert(find(group(cds), start)>=0) : "A selected CDS must have an admitted start in the observed group";
		final Counts counts=new Counts();
		for(int i=first; i>=0; i=links.get(i)){
			final int alternative=starts.get(i);
			if(alternative==start){continue;}
			counts.admitted++;
			final int low=Math.min(alternative, stop), high=Math.max(alternative, stop);
			if(!compatible(eviction.rna, low, high, cds.strand)){continue;}
			counts.triggerCompatible++;
			final boolean inDp=(flags.get(i)&DP_INPUT)!=0;
			if(inDp){counts.triggerCompatibleInDp++;}
			if(compatibleWithAll(finalRnas, low, high, cds.strand)){
				counts.allCompatible++;
				if(inDp){counts.allCompatibleInDp++;}
			}
		}
		return counts;
	}

	private static boolean compatibleWithAll(final List<Orf> rnas, final int low, final int high, final int strand){
		assert(!rnas.isEmpty()) : "An eviction always contributes an accepted triggering RNA to the final exemption set";
		for(Orf rna : rnas){if(!compatible(rna, low, high, strand)){return false;}}
		return true;
	}

	private static boolean compatible(final Orf rna, final int low, final int high, final int strand){
		return rna.cdsOverlapGrant.policy.decide(NcrnaExemptRnaSelection.reportStart(rna),
			NcrnaExemptRnaSelection.reportStop(rna), rna.strand, low, high, strand).compatible();
	}

	private int find(final long group, final int start){
		for(int i=heads.get(group); i>=0; i=links.get(i)){
			if(starts.get(i)==start){return i;}
		}
		return -1;
	}

	private static int biologicalStart(final Orf cds){return cds.strand==0 ? cds.start : cds.stop;}
	private static int biologicalStop(final Orf cds){return cds.strand==0 ? cds.stop : cds.start;}

	private static long group(final Orf cds){
		assert(cds.type==ProkObject.CDS && cds.flipped()==cds.strand && cds.frame>=0 && cds.frame<3)
			: "Same-stop groups require the genomic coordinates and frame of an admitted CDS start";
		return ((long)biologicalStop(cds)<<4)|(cds.strand<<3)|(cds.frame<<1)|(cds.stopTruncated ? 1 : 0);
	}

	static final class Counts {
		int admitted, triggerCompatible, triggerCompatibleInDp, allCompatible, allCompatibleInDp;
	}

	private static final int START_TRUNCATED=1, START_COMPLETE=2, PRUNED_SURVIVOR=4, DP_INPUT=8;
	private final LongIntMap heads=new LongIntMap();
	private final IntList starts=new IntList(), links=new IntList(), flags=new IntList();
}
