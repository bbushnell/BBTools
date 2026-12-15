package prot;

import structures.ByteBuilder;

/** Bounded moments over every admitted TAILS candidate, including zero scores.
 * Worker-local observations borrow a completed assignment before its next query.
 * No acceptance labels, cached replays, or selected-only samples enter this table.
 * The distributions cover original pivot and trimmed pseudo-alignment scores in each first TAILS search.
 * Each worker merges its observations after processing.
 * @author Keqing
 */
public final class FamilyPseudoRankStats{

	/** Consume the pre-shortlist values retained for the full admitted order.
	 * @param result Completed assignment containing the full admitted candidate order
	 */
	public void addQuery(final FamilyAssignment.Result result){
		if(result==null || result.admitted<0){throw new IllegalArgumentException("Spread needs a completed assignment");}
		queries++;
		if(result.admitted==0){emptyQueries++;}
		for(int rank=0;rank<result.admitted;rank++){
			final int raw=result.rankedPseudoRawAt(rank);
			if(raw<0){throw new IllegalStateException("Trimmed pseudo RAW must include empty=0, never a negative score");}
			pivot.add(result.rankedPivotScoreAt(rank));pseudo.add(raw);
		}
	}

	/** Merge once per completed worker batch/genome, never once per candidate.
	 * Merge a distinct, completed accumulator. Repeated merges count the same observations again. */
	public void add(final FamilyPseudoRankStats other){
		if(other==null || other==this){throw new IllegalArgumentException("Spread merge needs a distinct completed accumulator");}
		queries=Math.addExact(queries,other.queries);emptyQueries=Math.addExact(emptyQueries,other.emptyQueries);
		pivot.add(other.pivot);pseudo.add(other.pseudo);
	}

	/** Empty populations have unavailable moments, not fabricated zero measurements.
	 * Writes both ranked-score summaries, using {@code NA} for moments without observations.
	 */
	public void append(final ByteBuilder out){
		if(out==null || pivot.count!=pseudo.count || emptyQueries>queries){
			throw new IllegalStateException("Pivot and pseudo observations must cover the same admitted candidates");
		}
		out.append("#tails_rank_spread\tversion=1\tscope=all_hit_admitted_TAILS_first_physical_search;zeros_included;no_cache_or_policy_reuse\n");
		out.append("term\tqueries\tqueries_without_admitted_candidates\tcandidates\tzero\tnegative\tminimum\tmaximum\tmean\tpopulation_sd\trms\n");
		pivot.append(out,"original_pivot",queries,emptyQueries);
		pseudo.append(out,"trimmed_pseudo_raw",queries,emptyQueries);
	}

	/** Welford/Chan moments avoid retaining any candidate rows or subtracting large near-equal sums. */
	private static final class Moments{
		void add(final double value){
			if(!Double.isFinite(value)){throw new IllegalArgumentException("Ranking spread cannot contain nonfinite values");}
			count=Math.addExact(count,1);
			if(value==0){zero++;}else if(value<0){negative++;}
			min=Math.min(min,value);max=Math.max(max,value);
			final double delta=value-mean;
			mean+=delta/count;m2+=delta*(value-mean);
		}
		void add(final Moments other){
			if(other==null){throw new IllegalArgumentException("Moment merge needs retained observations");}
			if(other.count==0){return;}
			final long combined=Math.addExact(count,other.count);
			final double delta=other.mean-mean;
			m2+=other.m2+delta*delta*((double)count/combined)*other.count;
			mean+=delta*((double)other.count/combined);count=combined;
			zero=Math.addExact(zero,other.zero);negative=Math.addExact(negative,other.negative);
			min=Math.min(min,other.min);max=Math.max(max,other.max);
		}
		void append(final ByteBuilder out,final String name,final long queries,final long empty){
			if(zero+negative>count || !Double.isFinite(mean) || !Double.isFinite(m2) || m2<0){
				throw new IllegalStateException("Invalid ranking moments for "+name);
			}
			out.append(name).tab().append(queries).tab().append(empty).tab().append(count)
				.tab().append(zero).tab().append(negative);
			if(count==0){out.append("\tNA\tNA\tNA\tNA\tNA\n");return;}
			final double variance=m2/count;
			out.tab().appendSlow(min).tab().appendSlow(max).tab().appendSlow(mean)
				.tab().appendSlow(Math.sqrt(variance)).tab().appendSlow(Math.hypot(mean,Math.sqrt(variance))).nl();
		}
		long count,zero,negative;
		double min=Double.POSITIVE_INFINITY,max=Double.NEGATIVE_INFINITY,mean,m2;
	}
	private final Moments pivot=new Moments(),pseudo=new Moments();
	private long queries,emptyQueries;
}
