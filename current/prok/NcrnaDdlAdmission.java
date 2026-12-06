package prok;

import java.util.Arrays;

import shared.KillSwitch;

/** Worker-owned native eligibility OR a minimum raw maximum-DDL hit count.
 * Only membership changes: ranking, caps and stopping remain the caller's job.
 * Copies membership into reused primitive scratch before overwriting the borrowed
 * model-ID buffer, so admitting an earlier ID cannot clobber a later native ID.
 * @author Brian Bushnell, Raiden
 */
public final class NcrnaDdlAdmission{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	public NcrnaDdlAdmission(final int models, final int minimumHits_, final int maximumHits_){
		if(models<1 || minimumHits_<1 || maximumHits_<minimumHits_){
			throw new IllegalArgumentException("Admission needs a positive model axis and raw-hit cutoff within its profile bins: models="
				+models+", minimum="+minimumHits_+", maximum="+maximumHits_);
		}
		nativeModels=new boolean[models];
		minimumHits=minimumHits_;
		maximumHits=maximumHits_;
	}

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/** Calibration changes only the inclusive count threshold, retaining worker scratch. */
	public void setMinimumHits(final int hits){
		if(hits<1 || hits>maximumHits){
			throw new IllegalArgumentException("DDL admission must fit the loaded sketch width: hits="+hits+", bins="+maximumHits);
		}
		minimumHits=hits;
	}

	/** Zero retains absolute-only admission; the fraction uses this window's best raw score. */
	public void setTopFraction(final float fraction){
		validateTopFraction(fraction);
		topFraction=fraction;
	}
	public static void validateTopFraction(final float fraction){
		if(!Float.isFinite(fraction) || fraction<0 || fraction>1){
			throw new IllegalArgumentException("DDL relative admission requires a finite fraction from0through1: "+fraction);
		}
	}

	/** Inclusive admission from one consensus score, without a native eligibility union. */
	public int select(final float[] scores, final int[] eligible){
		assert(scores!=null && scores.length==nativeModels.length
			&& eligible!=null && eligible.length>=scores.length)
			: KillSwitch.assertDie("Consensus admission needs the complete model axis before the caller applies its cap");
		float cutoff=minimumHits;
		if(topFraction>0){
			float best=0;
			for(final float score:scores){best=Math.max(best, score);}
			cutoff=Math.max(cutoff, topFraction*best);
		}
		int written=0;
		for(int model=0; model<scores.length; model++){
			final float score=scores[model];
			assert(Float.isFinite(score) && score>=0 && score<=maximumHits && score==(int)score)
				: KillSwitch.assertDie("Consensus admission uses raw equal nonempty-bin counts: model="+model+", score="+score);
			if(score>=cutoff){eligible[written++]=model;}
		}
		return written;
	}

	/** Forms the caller's existing maximum and ascending-ID union in one pass.
	 * Both complete score vectors already exist; no query is scored again.
	 * memberScores becomes the same maximum-score vector used by final ordering.
	 * Zero-hit native members, including an existing fallback, remain members.
	 */
	public int select(final float[] memberScores, final float[] consensusScores, final int[] eligible, final int count){
		if(topFraction!=0){throw new IllegalArgumentException("Relative admission is a consensus-only control, not a native OR-gate change");}
		assert(memberScores!=null && memberScores.length==nativeModels.length
			&& consensusScores!=null && consensusScores.length==nativeModels.length
			&& eligible!=null && eligible.length>=nativeModels.length && count>=0 && count<=nativeModels.length)
			: KillSwitch.assertDie("OR admission requires complete current score/model scratch; a capped buffer would silently lose candidates");
		Arrays.fill(nativeModels, false);
		for(int position=0; position<count; position++){
			final int model=eligible[position];
			assert(model>=0 && model<nativeModels.length && !nativeModels[model])
				: KillSwitch.assertDie("The native member gate must supply unique original model IDs before OR admission: model="+model);
			nativeModels[model]=true;
		}
		int written=0;
		for(int model=0; model<nativeModels.length; model++){
			final float a=memberScores[model], b=consensusScores[model];
			assert(Float.isFinite(a) && Float.isFinite(b) && a>=0 && b>=0
				&& a<=maximumHits && b<=maximumHits && a==(int)a && b==(int)b)
				: KillSwitch.assertDie("OR admission uses both complete raw integer hit vectors, never normalized or imputed scores: model="+model+", member="+a+", consensus="+b);
			final float score=memberScores[model]=Math.max(a, b);
			if(nativeModels[model] || score>=minimumHits){eligible[written++]=model;}
		}
		assert(written>=count && written<=nativeModels.length)
			: KillSwitch.assertDie("An eligibility union must retain every native member and fit the original model axis");
		return written;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	private final boolean[] nativeModels;
	private int minimumHits;
	private float topFraction;
	private final int maximumHits;
}
