package prok;

import java.util.ArrayList;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.List;

/** Insert explicitly exempt RNAs into the completed ordinary path.
 * Retains the original ORFs and their historical path links.
 * @author Brian, Raiden
 */
final class NcrnaExemptRnaSelection {

	static boolean enabled(final Iterable<NcrnaFamily> families){
		assert(families!=null) : "Post-path RNA policy comes from the loaded caller families";
		for(NcrnaFamily family : families){if(family.cdsOverlapPolicy.enabled()){return true;}}
		return false;
	}

	static final class Grant {
		Grant(final NcrnaCdsOverlapPolicy policy_, final String model_){
			assert(policy_.enabled() && model_!=null)
				: "The winning accepted model and enabled family policy identify an exempt candidate";
			policy=policy_;
			model=model_;
		}

		final NcrnaCdsOverlapPolicy policy;
		final String model;
	}

	/** Remove opted-in candidates before normal RNA competition and path generation.
	 * Preserve discovery order for the stable sort's final tie-breaker.
	 */
	static ArrayList<Orf> withhold(final ArrayList<Orf>[] rnas){
		assert(rnas.length==2) : "GeneCaller.makeRnas returns one list per restored genomic strand";
		ArrayList<Orf> withheld=null;
		for(ArrayList<Orf> strand : rnas){
			int kept=0;
			for(int i=0; i<strand.size(); i++){
				final Orf orf=strand.get(i);
				if(orf.cdsOverlapGrant!=null){
					if(withheld==null){withheld=new ArrayList<>();}
					withheld.add(orf);
				}else{
					if(kept!=i){strand.set(kept, orf);}
					kept++;
				}
			}
			if(kept<strand.size()){strand.subList(kept, strand.size()).clear();}
		}
		return withheld;
	}

	/** Mutate the selected list only after checking all conflicts for each candidate. */
	static Result insert(final ArrayList<Orf> path, final ArrayList<Orf> withheld){
		assert(!withheld.isEmpty()) : "GeneCaller invokes the postprocessor only for a contig with exempt candidates";
		for(Orf rna : withheld){
			if(!Float.isFinite(rna.orfScore)){
				throw new IllegalStateException("Nonfinite score on accepted RNA "+rna.ncrnaFamily+" at "+rna.scafName+":"+rna.start);
			}
			assert(rna.type!=ProkObject.CDS && rna.ncrnaFamily!=null && rna.cdsOverlapGrant!=null && rna.flipped()==rna.strand)
				: "Only annotated exempt RNAs with restored genomic coordinates enter post-path insertion";
		}
		withheld.sort(NcrnaExemptRnaSelection::compareCandidates);
		final Result result=new Result();
		final IdentityHashMap<Orf, Boolean> attempted=new IdentityHashMap<>();
		final ArrayList<Eviction> conflicts=new ArrayList<>();
		for(Orf rna : withheld){
			if(attempted.put(rna, Boolean.TRUE)!=null){continue;}
			final int start=reportStart(rna), stop=reportStop(rna);
			conflicts.clear();
			Orf blockingRna=null;
			for(Orf feature : path){
				assert(feature.flipped()==feature.strand && rna.scafName.equals(feature.scafName) && rna.scaflen==feature.scaflen)
					: "RNA insertion checks only the current contig after the caller restores genomic coordinates";
				final int featureStart=reportStart(feature), featureStop=reportStop(feature);
				if(stop<featureStart || featureStop<start){continue;}
				if(feature.type!=ProkObject.CDS){
					blockingRna=feature;
					break;
				}
				final NcrnaCdsOverlapPolicy.Decision decision=rna.cdsOverlapGrant.policy.decide(
					start, stop, rna.strand, featureStart, featureStop, feature.strand);
				if(!decision.compatible()){conflicts.add(new Eviction(feature, rna, decision));}
			}
			if(blockingRna!=null){
				result.rejections.add(new Rejection(rna, blockingRna));
				continue;
			}
			if(!conflicts.isEmpty()){
				for(Eviction eviction : conflicts){result.evictions.put(eviction.cds, eviction);}
				path.removeIf(result.evictions::containsKey);
			}
			path.add(rna);
			result.additions.add(rna);
		}
		if(!result.additions.isEmpty()){Collections.sort(path);}
		return result;
	}

	private static int compareCandidates(final Orf a, final Orf b){
		assert(a.cdsOverlapGrant!=null && b.cdsOverlapGrant!=null)
			: "Only candidates carrying an explicit exemption have a post-path rank";
		if(a.orfScore>b.orfScore){return -1;}
		if(a.orfScore<b.orfScore){return 1;}
		int comparison=Integer.compare(reportStart(a), reportStart(b));
		if(comparison==0){comparison=Integer.compare(reportStop(a), reportStop(b));}
		if(comparison==0){comparison=Integer.compare(a.strand, b.strand);}
		if(comparison==0){comparison=a.ncrnaFamily.compareTo(b.ncrnaFamily);}
		if(comparison==0){comparison=a.cdsOverlapGrant.model.compareTo(b.cdsOverlapGrant.model);}
		return comparison;
	}

	static int reportStart(final Orf orf){
		return orf instanceof NcrnaReportedOrf ? ((NcrnaReportedOrf)orf).reportStart() : orf.start;
	}

	static int reportStop(final Orf orf){
		return orf instanceof NcrnaReportedOrf ? ((NcrnaReportedOrf)orf).reportStop() : orf.stop;
	}

	static final class Eviction {
		Eviction(final Orf cds_, final Orf rna_, final NcrnaCdsOverlapPolicy.Decision reason_){
			assert(cds_.type==ProkObject.CDS && rna_.type!=ProkObject.CDS && !reason_.compatible())
				: "Only an accepted RNA's incompatible CDS intersection can be attributed as an eviction";
			cds=cds_;
			rna=rna_;
			reason=reason_;
		}

		final Orf cds, rna;
		final NcrnaCdsOverlapPolicy.Decision reason;
	}

	static final class Rejection {
		Rejection(final Orf rna_, final Orf blocker_){
			assert(rna_.cdsOverlapGrant!=null && blocker_.type!=ProkObject.CDS)
				: "A competing RNA can veto an exempt insertion without evicting any CDS";
			rna=rna_;
			blocker=blocker_;
		}
		final Orf rna, blocker;
	}

	static final class Result {
		final List<Orf> additions=new ArrayList<>();
		final List<Rejection> rejections=new ArrayList<>();
		final IdentityHashMap<Orf, Eviction> evictions=new IdentityHashMap<>();
	}
}
