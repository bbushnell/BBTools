package prot;

/**
 * Observation-only additions for the v1.7 training and serving layouts.
 *
 * Computes the observed tracked-to-called ratio shared by the v1.7 and later
 * training and serving layouts.
 *
 * @author Brian Bushnell, Yoimiya
 */
public final class MagQCV17Features{

	/**
	 * Counts tracked protein copies over the six legacy call counts, including existing ROTHER calls.
	 * Unknown anticodons are already included in total tRNA. This is the reverse of
	 * the v1.4 called-to-tracked operands, not the composite's older mapped/CDS input.
	 * No truth labels, taxonomy reassignment, clipping or inferred missing genes enter it.
	 * The legacy prepared contract does not imply sum(families)==mapped or mapped&lt;=CDS;
	 * therefore this method does not invent either invariant or clamp the result.
	 *
	 * Generic RNA is stored separately from this denominator. Zero recorded calls yields a zero ratio.
	 */
	public static double trackedToCalled(final MagQCPreparedBin bin){
		return trackedToCalled(bin, null);
	}

	/**
	 * Uses only enabled full-reference ranks in the numerator, retaining all six legacy call counts.
	 * This method does not mutate observations or retain the caller's mask.
	 *
	 * Restricts the numerator to enabled full-reference family ranks while
	 * retaining all six legacy counts in the denominator. A null mask includes every
	 * family rank. The calculation reads the prepared counts and the caller's
	 * mask for the duration of the call.
	 */
	public static double trackedToCalled(final MagQCPreparedBin bin, final boolean[] enabled){
		if(bin==null){
			throw new IllegalArgumentException("Tracked-call input requires observed bin counts");
		}
		if(enabled!=null && enabled.length!=bin.families.length){
			throw new IllegalArgumentException("Tracked-call eligibility must use the observed full family ordering");
		}
		final MagQCVectorMaker.Agg a=bin.agg;
		if(a.cds<0 || a.r16<0 || a.r23<0 || a.r5<0 || a.rother<0 || a.trna<0){
			throw new IllegalArgumentException("Negative called-gene count for "+bin.id);
		}
		final long calls=(long)a.cds+a.r16+a.r23+a.r5+a.rother+a.trna;
		long tracked=0;
		for(int rank=0; rank<bin.families.length; rank++){
			final int count=bin.families[rank];
			if(count<0){
				throw new IllegalArgumentException("Negative tracked-family count for "+bin.id);
			}
			if(enabled==null || enabled[rank]){tracked+=count;}
		}
		final double value=calls==0 ? 0 : tracked/(double)calls;
		assert(Double.isFinite(value) && value>=0) : "Nonnegative integer observations and the explicit zero fallback must produce a finite ratio";
		return value;
	}

	static final String COLUMN="tracked_to_called";
	static final String DEFINITION="sum_family_copies/(cds+r16+r23+r5+rother+trna);zero_denominator=0;unclipped";
}
