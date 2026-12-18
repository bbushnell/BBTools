package prot;

import java.util.Map;

import structures.ByteBuilder;

/**
 * Optional pivot-component ablations matching the retained GC replay arithmetic.
 * The all-default setting is represented by null and leaves the original score untouched.
 *
 * Enabled instances keep scalar weights and, when needed, owned GC snapshots.
 * Callers own the options map and summary buffer. Physical ranks refer to the
 * roster captured at construction.
 *
 * @author Brian Bushnell, Yoimiya
 */
public final class MagQCPivotWeights{

	/*--------------------------------------------------------------*/
	/*----------------        Configuration         ----------------*/
	/*--------------------------------------------------------------*/

	/** Option for the raw weighted-hit coefficient; default 1. */
	public static final String HITS_KEY="pivothitsweight";
	/** Option for the fourth-root length correction coefficient; default 1. */
	public static final String LENGTH_KEY="pivotlengthweight";
	/** Option for the subtracted GC mismatch coefficient; default 0. */
	public static final String GC_KEY="pivotgcrawweight";

	/** Immutable finite, nonnegative weights produced by take(). The default tuple
	 * is represented by null instead of constructing an enabled settings object.
	 */
	public static final class Settings{
		/** Captures validated hit, length-correction and GC coefficients in that order. */
		private Settings(final double hits_, final double length_, final double gc_){hits=hits_; length=length_; gc=gc_;}
		/** Raw-hit, length-correction and GC-mismatch coefficients. */
		private final double hits, length, gc;
	}

	/** Removes and parses the three named options, in hit/length/GC order.
	 * Missing entries or null values use defaults 1, 1 and 0. Other keys remain.
	 * Removal occurs before each parse; a failure can leave the map partly consumed.
	 * The exact default tuple returns null for the caller's direct original-score
	 * bypass, avoiding recomputation of that score.
	 * @param options Nonnull caller-owned map supporting removal
	 * @return Nondefault weights, or null for the default tuple
	 * @throws IllegalArgumentException If the map is null or a weight is malformed,
	 * nonfinite or negative
	 */
	public static Settings take(final Map<String, String> options){
		require(options!=null, "Pivot weights require the parsed caller options");
		final double hits=take(options, HITS_KEY, 1), length=take(options, LENGTH_KEY, 1), gc=take(options, GC_KEY, 0);
		return hits==1 && length==1 && gc==0 ? null : new Settings(hits, length, gc);
	}
	/** Consumes one entry, uses fallback for absent/null text, and validates the result. */
	private static double take(final Map<String, String> options, final String key, final double fallback){
		final String text=options.remove(key);
		final double value=text==null ? fallback : Double.parseDouble(text);
		require(Double.isFinite(value) && value>=0, "Pivot component weights must be finite and nonnegative: "+key);
		return value;
	}
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Constructs enabled weights from already loaded metadata, without file I/O.
	 * Null settings return null without inspecting metadata. Otherwise metadata must
	 * be nonnull and stable during construction; required GC arrays are copied.
	 * @param settings Nondefault settings, or null for the original-score bypass
	 * @param metadata Saved physical-roster statistics; required only for nonnull settings
	 * @return Owned weight/statistics snapshot, or null when disabled
	 * @throws IllegalArgumentException If required metadata or captured statistics fail validation
	 */
	public static MagQCPivotWeights load(final Settings settings, final FamilyReferenceLoader.StructuralMetadata metadata){
		if(settings==null){return null;}
		require(metadata!=null, "Pivot ablations require the saved family statistics used by the replay");
		return new MagQCPivotWeights(settings, metadata);
	}
	/** Captures the physical roster count and clones GC arrays only for a positive
	 * GC weight. Validates finite fraction means and nonnegative sample SDs only
	 * where the captured presence bit is true; unavailable entries remain inactive.
	 */
	private MagQCPivotWeights(final Settings settings, final FamilyReferenceLoader.StructuralMetadata metadata){
		hitsWeight=settings.hits; lengthWeight=settings.length; gcRawWeight=settings.gc;
		families=metadata.lengthMeans.length;
		means=needsQueryMetrics() ? metadata.gcMeans.clone() : null;
		sds=needsQueryMetrics() ? metadata.gcSampleSds.clone() : null;
		hasGc=needsQueryMetrics() ? metadata.hasGc.clone() : null;
		require(families>0 && (hasGc==null || means.length==families && sds.length==families && hasGc.length==families),
			"Pivot statistics must cover the complete physical-family roster");
		if(hasGc!=null){
			for(int i=0; i<families; i++){
				if(hasGc[i]){
					require(Double.isFinite(means[i]) && means[i]>=0 && means[i]<=1 && Double.isFinite(sds[i]) && sds[i]>=0,
						"Available family GC statistics must retain finite fraction means and sample SDs; rank="+i);
				}
			}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/** Number of captured physical-family slots, including those without GC statistics. */
	public int familyCount(){return families;}
	/** Whether a positive GC weight requires explicit query metrics, even when GC is missing. */
	public boolean needsQueryMetrics(){return gcRawWeight>0;}

	/**
	 * Preserve the producer's sqrt/sqrt and subtraction/addition order, including its SD floor.
	 * NA query/family GC and zero SD contribute zero, exactly as in the saved trace replay.
	 * With ratio=min(queryLength,median)/max(queryLength,median), the length term is
	 * hits*sqrt(sqrt(ratio)); the length weight multiplies lengthTerm-hits. The cosine
	 * term is 1.5*cosine, and remainder=pivot-lengthTerm-cosineTerm retains the other
	 * supplied score components. The result adds weighted hits, weighted length
	 * correction, cosine and remainder, then subtracts the weighted GC mismatch.
	 * The GC mismatch is abs((queryGC-mean)/max(SD,1e-12))*SD; it must not be simplified
	 * to absolute GC difference because zero/tiny SDs and operation order matter.
	 *
	 * Ranking preconditions are asserted. A positive GC weight additionally requires
	 * nonnull query metrics, with an explicit hasGc=false for missing measurements.
	 * Required query presence and final score finiteness are checked regardless of -ea.
	 *
	 * @param rank Zero-based physical family rank in the captured metadata roster
	 * @param queryLength Positive normalized protein length in amino-acid residues
	 * @param hits Finite nonnegative weighted-hit count for the candidate
	 * @param median Finite positive family median length in amino-acid residues
	 * @param cosine Finite candidate/query cosine score
	 * @param pivot Finite original pivot score before this component adjustment
	 * @param query Immutable query metrics; may be null only when GC weight is zero
	 * @return Finite adjusted score; captured weights/statistics are not modified
	 * @throws IllegalArgumentException If required query metrics are missing or the result is nonfinite
	 */
	public double score(final int rank, final int queryLength, final double hits, final double median,
			final double cosine, final double pivot, final MagQCWholeGeneAssigner.QueryMetrics query){
		assert(rank>=0 && rank<families && queryLength>0 && Double.isFinite(hits) && hits>=0 &&
			Double.isFinite(median) && median>0 && Double.isFinite(cosine) && Double.isFinite(pivot)) :
			"The fixed-family join and shared ranking validation supply one finite captured candidate";
		require(!needsQueryMetrics() || query!=null,
			"An enabled GC pivot term needs explicit query metrics, including an explicit missing-GC flag");
		final double ratio=Math.min(queryLength, median)/Math.max(queryLength, median);
		final double lengthTerm=hits*Math.sqrt(Math.sqrt(ratio));
		final double lengthCorrection=lengthTerm-hits, cosineTerm=1.5*cosine;
		final double remainder=pivot-lengthTerm-cosineTerm;
		double gcRaw=0;
		if(needsQueryMetrics() && query.hasGc && hasGc[rank]){
			gcRaw=Math.abs((query.gc-means[rank])/Math.max(sds[rank], 1e-12))*sds[rank];
		}
		final double result=hitsWeight*hits+lengthWeight*lengthCorrection+cosineTerm+remainder-gcRawWeight*gcRaw;
		require(Double.isFinite(result), "Pivot component weights must not produce a nonfinite ranking score");
		return result;
	}
	/** Appends hit, length and GC settings as three key/tab/value/newline records.
	 * Existing buffer content is retained; values use Double.toString.
	 * @param out Nonnull caller-owned buffer; this method neither clears nor publishes it
	 * @param comments Prefix each line with '#' when true
	 * @throws IllegalArgumentException If the output buffer is null
	 */
	public void appendSummary(final ByteBuilder out, final boolean comments){
		require(out!=null, "The caller report must identify enabled pivot component weights");
		final String prefix=comments ? "#" : "";
		out.append(prefix).append(HITS_KEY).tab().append(Double.toString(hitsWeight)).nl();
		out.append(prefix).append(LENGTH_KEY).tab().append(Double.toString(lengthWeight)).nl();
		out.append(prefix).append(GC_KEY).tab().append(Double.toString(gcRawWeight)).nl();
	}
	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Rejects invalid external settings or computed state independently of JVM assertions. */
	private static void require(final boolean condition, final String reason){
		if(!condition){throw new IllegalArgumentException(reason);}
	}
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Complete physical-roster size, captured from metadata.lengthMeans.length. */
	private final int families;
	/** Coefficients for raw hits, the length correction and the subtracted GC mismatch. */
	private final double hitsWeight, lengthWeight, gcRawWeight;
	/** Owned GC fraction means/sample SDs by physical rank; null when GC weight is zero. */
	private final double[] means, sds;
	/** Owned GC presence mask; null when GC weight is zero. */
	private final boolean[] hasGc;
}
