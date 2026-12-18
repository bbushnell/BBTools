package prot;

import java.util.Arrays;

/**
 * Pre-alignment features shared by the candidate model comparison and live scoring.
 *
 * The caller selects a layout and supplies a stable profile and output array.
 * This encoding precedes scaler and network inference. Concurrent calls
 * require separate output arrays and unchanged profile arrays.
 */
public final class MagQCRejectVariantFeatures{
	/*--------------------------------------------------------------*/
	/*----------------        Inner Classes         ----------------*/
	/*--------------------------------------------------------------*/

	/** Feature order and width. A/B begin with mean, SD and query-difference triplets
	 * for length, GC, CAGA and HH, in that order. A13/B18 append family size; B adds
	 * five ranking features after any size field. SIGNED changes only the triplet
	 * difference transform; the B pivot feature always uses the signed transform.
	 * C17 uses the existing reject schema; C24 expands that schema as described by
	 * {@link MagQCRejectVariantFeatures#fill}. The three flags apply only to A/B.
	 */
	public enum Layout{
		A12_ABS(false, false, false, 12), A12_SIGNED(false, true, false, 12),
		A13_ABS(true, false, false, 13), A13_SIGNED(true, true, false, 13),
		B17_ABS(false, false, true, 17), B17_SIGNED(false, true, true, 17),
		B18_ABS(true, false, true, 18), B18_SIGNED(true, true, true, 18),
		C24(false, false, false, 24), C17(false, false, false, 17);

		/** Stores the A/B switches and the exact number of output features. */
		Layout(boolean size_, boolean signed_, boolean shortlist_, int width_){
			size=size_; signed=signed_; shortlist=shortlist_; width=width_;
		}
		/** Number of values written; the destination must have at least this capacity. */
		public final int width;
		/** A/B switches for the size field, signed metric differences and ranking tail. */
		final boolean size, signed, shortlist;
	}

	/** Owned measured statistics and cached A/B features for one family.
	 * Arrays use length, GC, CAGA, HH order. They are package-visible and must remain
	 * unchanged while the profile is used; fill only reads them. Each mean/SD pair
	 * is either both NaN (missing) or both finite and nonnegative. Composition means
	 * are fractions in [0,1]; length is measured in amino-acid residues.
	 */
	public static final class Family{
		/**
		 * Means and SDs in length, GC, CAGA, HH order. NaN denotes missing statistics.
		 *
		 * Validates and retains statistics in newly allocated arrays, then caches
		 * feature transforms. Missing mean/SD features use -1. The length mean uses
		 * x/(x+256); composition means remain unchanged. SDs use x/(x+32) for length
		 * and x/(x+0.05) for composition. Size is log1p(members)/log1p(1000000), capped
		 * at 1. Mean/SD validation is independent of the later selected layout.
		 *
		 * @param lm Mean length in amino-acid residues, or NaN if missing
		 * @param ls Length standard deviation, or NaN with a missing length mean
		 * @param gm Mean GC fraction, or NaN if missing
		 * @param gs GC standard deviation, or NaN with a missing GC mean
		 * @param cm Mean CAGA value, or NaN if missing
		 * @param cs CAGA standard deviation, or NaN with a missing CAGA mean
		 * @param hm Mean HH value, or NaN if missing
		 * @param hs HH standard deviation, or NaN with a missing HH mean
		 * @param members Nonnegative recorded family member count
		 * @throws IllegalArgumentException If a statistic pair or member count is invalid
		 */
		public Family(double lm, double ls, double gm, double gs, double cm, double cs, double hm, double hs, long members){
			mean=new double[]{lm, gm, cm, hm}; sd=new double[]{ls, gs, cs, hs};
			for(int i=0; i<mean.length; i++){
				require(Double.isNaN(mean[i]) && Double.isNaN(sd[i]) ||
					Double.isFinite(mean[i]) && Double.isFinite(sd[i]) && sd[i]>=0 && mean[i]>=0 &&
					(i==0 || mean[i]<=1), "Invalid measured candidate family statistics");
				meanFeature[i]=Double.isNaN(mean[i]) ? -1 : i==0 ? scaled(lm, 256) : (float)mean[i];
				sdFeature[i]=Double.isNaN(sd[i]) ? -1 : scaled(sd[i], i==0 ? 32 : 0.05);
			}
			require(members>=0, "Family size must be nonnegative");
			sizeFeature=(float)Math.min(1, Math.log1p(members)/Math.log1p(1_000_000));
		}
		/** Raw mean/SD pairs in length, GC, CAGA, HH order; paired NaNs denote missingness. */
		final double[] mean, sd;
		/** Cached A/B mean and SD transforms; missing entries are -1. */
		final float[] meanFeature=new float[4], sdFeature=new float[4];
		/** Log-scaled member count, capped at 1; used by A13 and B18. */
		final float sizeFeature;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Writes exactly the selected prefix of out, leaving any trailing elements alone.
	 * Layout, out and family must be nonnull; capacity must be at least layout.width.
	 * The caller supplies a positive normalized protein length, composition fractions
	 * or NaN for missing measurements, and finite ranking values when the layout uses
	 * them. This method does not comprehensively validate those caller obligations.
	 *
	 * A/B write four mean/SD/difference triplets. Differences are query minus family
	 * mean, with scale 64 for length and 0.05 for composition; ABS scales the absolute
	 * difference and SIGNED centers it at 0.5. A missing query or mean gives a -1
	 * difference while retaining any available mean/SD features. After optional size,
	 * B appends scaled(hits,32), hits/max(1e-12,hits+top), clipped cosine shifted to
	 * [0,1], scaled(rank,8), and signed(pivot,1), in that order. A ignores rank through pivot.
	 *
	 * C17 delegates to {@link MagQCCandidateRejector#features}, supplying standardized
	 * length, GC, HH and CAGA differences. Its assertions also require finite length
	 * difference and valid ranking inputs; composition NaNs use that schema's missing
	 * flags. C24 first builds C17, copies original slots 5..16 to 12..23 and slot 4 into 5,
	 * and zeros 6..11, preserving the historical score/pivot and disabled-diagonal fields.
	 * @param layout Exact feature schema to encode
	 * @param out Caller-owned destination; consume only after successful completion
	 * @param family Stable measured family profile
	 * @param length Query length in amino-acid residues after terminal-stop removal
	 * @param gc Query GC fraction, or NaN when unavailable
	 * @param caga Query CAGA value in [0,1], or NaN when unavailable
	 * @param hh Query HH value in [0,1], or NaN when unavailable
	 * @param rank Zero-based admitted-order position, before this reject filter and shortlist cap
	 * @param hits Nonnegative weighted hit count for this candidate, for B/C layouts
	 * @param top Nonnegative reference hit count; the live caller uses rank 0's weighted hits
	 * @param cosine Finite cosine score; B clips it to [-1,1] before shifting
	 * @param pivot Finite signed pivot score, for B/C layouts
	 */
	public static void fill(Layout layout, float[] out, Family family, int length, double gc, double caga, double hh,
			int rank, double hits, double top, double cosine, double pivot){
		if(layout==Layout.C17 || layout==Layout.C24){
			MagQCCandidateRejector.features(out, hits, top, cosine, rank, pivot, length,
				z(family, 0, length), z(family, 1, gc), z(family, 3, hh), z(family, 2, caga));
			if(layout==Layout.C24){
				// C020 has equal score/pivot fields and six disabled diagonal features.
				System.arraycopy(out, 5, out, 12, 12);
				out[5]=out[4];
				Arrays.fill(out, 6, 12, 0);
			}
			return;
		}
		metric(out, 0, family, length, layout.signed, 64);
		metric(out, 1, family, gc, layout.signed, 0.05);
		metric(out, 2, family, caga, layout.signed, 0.05);
		metric(out, 3, family, hh, layout.signed, 0.05);
		int tail=12;
		if(layout.size){out[tail++]=family.sizeFeature;}
		if(layout.shortlist){
			out[tail++]=scaled(hits, 32);
			out[tail++]=(float)(hits/Math.max(1e-12, hits+top));
			out[tail++]=(float)(0.5+0.5*Math.max(-1, Math.min(1, cosine)));
			out[tail++]=scaled(rank, 8);
			out[tail]=signed(pivot, 1);
		}
	}

	/** Writes one A/B triplet. A NaN query-minus-mean difference is encoded as -1;
	 * otherwise the raw difference uses the requested signed or absolute transform.
	 */
	private static void metric(float[] out, int metric, Family family, double query, boolean signed, double scale){
		final int start=metric*3;
		out[start]=family.meanFeature[metric];
		out[start+1]=family.sdFeature[metric];
		final double delta=query-family.mean[metric];
		out[start+2]=Double.isNaN(delta) ? -1 : signed ? signed(delta, scale) : scaled(Math.abs(delta), scale);
	}

	/** Maps a nonnegative finite value to x/(x+scale), using a positive scale. */
	private static float scaled(double x, double scale){return (float)(x/(x+scale));}
	/** Maps a finite signed value to 0.5+0.5*x/(abs(x)+scale), with a positive scale. */
	private static float signed(double x, double scale){return (float)(0.5+0.5*x/(Math.abs(x)+scale));}
	/** C-layout standardization: (query-mean)/max(SD,1e-12); NaNs propagate. */
	private static double z(Family family, int index, double query){
		return MagQCCandidateRejector.standardized(query, family.mean[index], family.sd[index]);
	}
	/** Rejects invalid measured family inputs even when JVM assertions are disabled. */
	private static void require(boolean ok, String message){if(!ok){throw new IllegalArgumentException(message);}}
}
