package prot;

import structures.ByteBuilder;

/**
 * Default-off, family-normalized composition coordinates appended to combined25.
 * The original vectors remain unchanged; each worker owns reusable scalar scratch for its current query.
 *
 * The four coordinates are virtual: natural-log protein length, GC, HH and CAGA.
 * Each live family has one vote, with GC using only measured families. Coordinates
 * are centered and scaled by weight times the global combined25 RMS divided by
 * sample SD with an EPSILON floor. Negative coordinates are retained. The assigner
 * bypasses construction at default zero weight. Direct zero-weight construction
 * still validates statistics, and scoring requires prepared scratch.
 *
 * @author Brian Bushnell, Yoimiya
 */
public final class MagQCCompositionCosine{

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Builds immutable normalization state from one physical family roster.
	 * All outer arrays must have the same positive size and remain stable for this
	 * call. Inactive rows are ignored; at least one family must be live. The original
	 * vectors determine a global RMS over all 25 coordinates of all live families.
	 * Log length/GC/HH/CAGA moments are across eligible families, not pooled members
	 * or within-family SDs. Sample SD uses count-1, or zero when count is at most one.
	 * @param vectors Original combined25 vectors; live rows need 25 finite nonnegative values
	 * @param live_ Presence mask indexed by physical family rank; cloned
	 * @param lengths Positive mean AA lengths for live families, transformed with natural log
	 * @param gc Mean GC fractions in [0,1] where a live family has measured GC
	 * @param hh Mean HH fractions in [0,1] for every live family
	 * @param caga Mean CAGA fractions in [0,1] for every live family
	 * @param hasGc_ GC presence mask on the same physical roster; cloned
	 * @param weight_ Finite nonnegative multiplier of the derived coordinate scales
	 * @throws IllegalArgumentException If roster, statistics or derived moments are invalid
	 */
	public MagQCCompositionCosine(final double[][] vectors, final boolean[] live_,
			final double[] lengths, final double[] gc, final double[] hh, final double[] caga,
			final boolean[] hasGc_, final double weight_){
		require(vectors!=null && live_!=null && hasGc_!=null && lengths!=null && gc!=null &&
			hh!=null && caga!=null && Double.isFinite(weight_) && weight_>=0,
			"Composition cosine needs finite weight and aligned family statistics");
		final int n=vectors.length;
		require(n>0 && live_.length==n && hasGc_.length==n && lengths.length==n &&
			gc.length==n && hh.length==n && caga.length==n,
			"Composition normalization must use one physical family roster");
		weight=weight_; live=live_.clone(); hasGc=hasGc_.clone();
		familyCoordinates=new double[Math.multiplyExact(n, 4)];
		final double[][] values={lengths, gc, hh, caga};
		double squares=0; int count=0;
		for(int f=0; f<n; f++){
			if(!live[f]){continue;}
			require(vectors[f]!=null && vectors[f].length==25 && Double.isFinite(lengths[f]) && lengths[f]>0,
				"Every live family needs its unchanged combined25 vector and positive mean AA length");
			count++;
			for(double value:vectors[f]){
				require(Double.isFinite(value) && value>=0, "Original combined25 coordinates must remain finite and nonnegative");
				squares+=value*value;
			}
			for(int d=0; d<4; d++){
				if(d==1 && !hasGc[f]){continue;}
				final double value=d==0 ? Math.log(lengths[f]) : values[d][f];
				require(Double.isFinite(value) && (d==0 || value>=0 && value<=1),
					"Live family composition fractions must be finite and in [0,1]");
				means[d]+=value; counts[d]++;
			}
		}
		require(count>0 && Double.isFinite(squares), "Global RMS requires at least one live family and finite squared coordinates");
		liveFamilies=count; rms25=Math.sqrt(squares/(count*25.0));
		for(int d=0; d<4; d++){if(counts[d]>0){means[d]/=counts[d];}}
		for(int f=0; f<n; f++){
			if(!live[f]){continue;}
			for(int d=0; d<4; d++){
				if(d==1 && !hasGc[f]){continue;}
				final double value=d==0 ? Math.log(lengths[f]) : values[d][f];
				final double delta=value-means[d];
				sds[d]+=delta*delta;
			}
		}
		for(int d=0; d<4; d++){
			sds[d]=counts[d]>1 ? Math.sqrt(sds[d]/(counts[d]-1)) : 0;
			scales[d]=weight*rms25/Math.max(sds[d], EPSILON);
			require(Double.isFinite(means[d]) && Double.isFinite(sds[d]) && Double.isFinite(scales[d]),
				"Family-derived composition moments and scales must be finite");
		}
		for(int f=0; f<n; f++){
			if(!live[f]){continue;}
			for(int d=0; d<4; d++){
				if(d==1 && !hasGc[f]){continue;}
				final double value=d==0 ? Math.log(lengths[f]) : values[d][f];
				familyCoordinates[4*f+d]=(value-means[d])*scales[d];
				require(Double.isFinite(familyCoordinates[4*f+d]),
					"Normalized family coordinates must be finite before assignment workers are created");
			}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Transform once per query, never once per candidate.
	 *
	 * Checks entry arguments before clearing the prior owner. After transformation
	 * starts, a failed finite-value check leaves scratch unbound. Missing GC is
	 * stored as zero and omitted when either side lacks a measurement.
	 *
	 * @param length Positive normalized AA length, after terminal-stop removal by the caller
	 * @param metrics Nonnull immutable measurements belonging to that exact query
	 * @param out Nonnull caller-owned scratch, exclusive during preparation and scoring
	 * @throws IllegalArgumentException If entry arguments or transformed values are invalid
	 */
	public void prepare(final int length, final MagQCWholeGeneAssigner.QueryMetrics metrics, final Query out){
		require(length>0 && metrics!=null && out!=null,
			"Enabled composition cosine needs the exact query length and GC/HH/CAGA measurements");
		out.owner=null;
		out.hasGc=metrics.hasGc;
		out.values[0]=(Math.log(length)-means[0])*scales[0];
		out.values[1]=metrics.hasGc ? (metrics.gc-means[1])*scales[1] : 0;
		out.values[2]=(metrics.hh-means[2])*scales[2];
		out.values[3]=(metrics.caga-means[3])*scales[3];
		for(double value:out.values){require(Double.isFinite(value), "Query composition transform must remain finite");}
		out.owner=this;
	}

	/**
	 * Omit GC from both sides when either is unavailable; retain the existing [0,1] similarity contract.
	 *
	 * A zero extended norm returns zero. Weight zero delegates to combinedCosine
	 * after checking the live family and scratch owner.
	 *
	 * @param family Live physical family rank from the construction roster
	 * @param query25 Unchanged 25-element vector for the prepared query
	 * @param reference25 Unchanged 25-element vector for this physical family
	 * @param queryNorm Actual finite nonnegative norm of query25, without the extension
	 * @param referenceNorm Actual finite nonnegative norm of reference25, without the extension
	 * @param query Scratch successfully prepared by this same normalizer for query25
	 * @return Similarity clamped to [0,1]
	 * @throws IllegalArgumentException If family/scratch binding or computed arithmetic is invalid
	 */
	public double cosine(final int family, final double[] query25, final double[] reference25,
			final double queryNorm, final double referenceNorm, final Query query){
		require(family>=0 && family<live.length && live[family] && query!=null && query.owner==this,
			"Composition cosine needs a live family and query scratch prepared by this same normalizer");
		if(weight==0){return FamilyTailCascade.combinedCosine(query25, reference25, queryNorm, referenceNorm);}
		assert(query25!=null && reference25!=null && query25.length==25 && reference25.length==25 &&
			Double.isFinite(queryNorm) && queryNorm>=0 && Double.isFinite(referenceNorm) && referenceNorm>=0) :
			"FamilyAssignment.rankCandidate passes the unchanged combined25 vectors and their actual norms";
		double dot=0, q2=queryNorm*queryNorm, r2=referenceNorm*referenceNorm;
		for(int j=0; j<25; j++){dot+=query25[j]*reference25[j];}
		for(int d=0; d<4; d++){
			if(d==1 && (!query.hasGc || !hasGc[family])){continue;}
			final double q=query.values[d], r=familyCoordinates[4*family+d];
			dot+=q*r; q2+=q*q; r2+=r*r;
		}
		require(Double.isFinite(dot) && Double.isFinite(q2) && Double.isFinite(r2),
			"The extended vector dot product and squared norms must be finite");
		if(q2==0 || r2==0){return 0;}
		final double value=dot/(Math.sqrt(q2)*Math.sqrt(r2));
		require(Double.isFinite(value), "The extended cosine must be finite before applying the existing range clamp");
		return Math.max(0, Math.min(1, value));
	}

	/**
	 * Actual family-derived normalization values make each experimental arm reproducible.
	 *
	 * Appends those values as tab-separated rows.
	 */
	public void appendSummary(final ByteBuilder out){
		appendSummary(out, false);
	}
	/**
	 * Product reports require commented metadata; comparison summaries use ordinary key/value rows.
	 *
	 * Appends seven newline-terminated rows to the supplied builder without clearing it.
	 * Reports weight, global 25D RMS, live-family count and four count/mean/sample-SD
	 * rows. Counts refer to families and log_length moments use natural logs of AA lengths.
	 *
	 * @param out Nonnull caller-owned destination
	 * @param comment Whether every row receives a leading '#'
	 */
	public void appendSummary(final ByteBuilder out, final boolean comment){
		require(out!=null, "Composition normalization is written to the existing comparison summary");
		final String prefix=comment ? "#" : "";
		out.append(prefix).append("metriccosineweight").tab().appendSlow(weight).nl();
		out.append(prefix).append("metriccosine_rms25").tab().appendSlow(rms25).nl();
		out.append(prefix).append("metriccosine_live_families").tab().append(liveFamilies).nl();
		for(int d=0; d<4; d++){
			out.append(prefix).append("metriccosine_moment").tab().append(NAMES[d]).tab().append(counts[d]).tab()
				.appendSlow(means[d]).tab().appendSlow(sds[d]).nl();
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------        Query Scratch         ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * One instance per assignment worker; allocation is outside the query loop.
	 *
	 * A new instance is unprepared. Preparing replaces its coordinates and owner.
	 * Do not share it between overlapping queries.
	 */
	public static final class Query{
		/** Four scaled, centered coordinates in log-length/GC/HH/CAGA order. */
		private final double[] values=new double[4];
		/** Whether the current query supplies GC, independently of family GC presence. */
		private boolean hasGc;
		/** Null until a transformation succeeds; identifies the matching normalization. */
		private MagQCCompositionCosine owner;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Rejects invalid input or arithmetic regardless of the JVM assertion setting. */
	private static void require(final boolean pass, final String why){
		if(!pass){throw new IllegalArgumentException(why);}
	}
	/*--------------------------------------------------------------*/
	/*----------------      Constants/Fields        ----------------*/
	/*--------------------------------------------------------------*/

	/** Minimum across-family SD used only in the coordinate scale denominator. */
	private static final double EPSILON=1e-12;
	/** Stable report labels, in the same order as every four-coordinate array. */
	private static final String[] NAMES={"log_length", "gc", "hh", "caga"};
	/** Private snapshots on the physical family roster. */
	private final boolean[] live, hasGc;
	/** Flat derived coordinates at 4*family+dimension; inactive/missing slots stay zero. */
	private final double[] familyCoordinates;
	/** Across-family moments and weight*RMS/max(SD,EPSILON) scale, in coordinate order. */
	private final double[] means=new double[4], sds=new double[4], scales=new double[4];
	/** Eligible-family count per coordinate; GC may use fewer families. */
	private final int[] counts=new int[4];
	/** Configured multiplier and RMS over 25 coordinates per live family. */
	private final double weight, rms25;
	/** Number of live rows used for the global 25D RMS and non-GC moments. */
	private final int liveFamilies;
}

