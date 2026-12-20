package clade;

import java.nio.ByteBuffer;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;

import bin.SimilarityMeasures;
import cardinality.DynamicDemiLog;
import idaligner.IDAligner;
import parse.LineParserS1;
import shared.Tools;
import simd.Vector;
import structures.ByteBuilder;
import tax.TaxTree;

/**
 * Compares two Clade objects to determine their genomic similarity.
 * Implements multiple comparison methods including absolute difference, 
 * cosine similarity, Hellinger distance, Euclidean distance, and 
 * GC-compensated absolute difference.
 * 
 * @author Brian Bushnell
 * @date April 19, 2024
 */
public class Comparison extends CladeObject implements Comparable<Comparison> {
	
	/**
	 * Creates an empty Comparison object.
	 */
	public Comparison() {}
	
	/**
	 * Creates a Comparison between query and reference Clades using default parameters.
	 * 
	 * @param query_ The query Clade
	 * @param ref_ The reference Clade
	 */
	public Comparison(Clade query_, Clade ref_) {
		compare(query_, ref_, 1, 1, 1, 1);
	}
	
	public Comparison(String s, LineParserS1 lp) {
		if(lp==null) {lp=new LineParserS1('\t');}
		lp.set(s);
		//TODO: Possible bug [clade/Comparison#001] (QUESTION; MEDIUM if reachable) - this parser hardcodes the DEFAULT column layout (no printQTID Q_TaxID col, no ENTdif col): gc=col1, R_TaxID=col5, R_Level=col9, gcdif=col10, k3=col14, k4=15, k5=16. It is the inverse of appendResultMachine (L500)/machineHeader (L463), but those SHIFT columns when printQTID or calcCladeEntropy is on. Sole real caller SendClade:514 parses CladeServer RESPONSES -- if a server runs printQTID=t or calcCladeEntropy=t, every column shifts and this silently misparses (wrong taxID/scores). SendClade itself uses printQTID=false (L106), but the response format is the SERVER's. Verify client/server format negotiation in SendClade + CladeServer; if they can diverge -> silent-wrong MEDIUM.
		query=new Clade(-1, 0, lp.parseString(0));
		String levelStr=lp.parseString(9);
		int level=Tools.isNumeric(levelStr) ? Integer.parseInt(levelStr) : TaxTree.stringToLevel(levelStr.toLowerCase());
		ref=new Clade(lp.parseInt(5), level, lp.parseString(4));
		query.gc=lp.parseFloat(1);
		query.setBases(lp.parseLong(2));
		query.contigs=lp.parseLong(3);
		ref.gc=lp.parseFloat(6);
		ref.setBases(lp.parseLong(7));
		ref.contigs=lp.parseLong(8);
		ref.level=level;

		gcdif=lp.parseFloat(10);
		strdif=lp.parseFloat(11);
		hhdif=lp.parseFloat(12);
		cagadif=lp.parseFloat(13);
		k3dif=lp.parseFloat(14);
		k4dif=lp.parseFloat(15);
		k5dif=lp.parseFloat(16);
		int col=17;
		if(Clade.callSSU && lp.terms()>col+1){ssudif=1-lp.parseFloat(col); col++;}
		if(Clade.MAKE_DDLS && lp.terms()>col+4){
			ani=lp.parseFloat(col); col++;
			wkid=lp.parseFloat(col); col++;
			kid=lp.parseFloat(col); col++;
			completeness=lp.parseFloat(col); col++;
			kmerMatches=lp.parseInt(col); col++;
			//TODO: Probable bug - appendResultMachine emits reference DDL cardinality next,
			//but this parser consumes only five sketch fields; ref.lineage below then reads
			//cardinality rather than taxonomy. SendClade.responseToComparisons calls this path.
		}
		ref.lineage=lp.parseString(col);
	}
	
	/**
	 * Compares two Clades using a two-stage process.
	 * First performs a quick filtering based on GC content and strandedness,
	 * then performs a more detailed k-mer based comparison if the quick filter passes.
	 * 
	 * @param q The query Clade
	 * @param r The reference Clade
	 * @param gcLimit Maximum allowed GC content difference
	 * @param strLimit Maximum allowed strandedness difference
	 * @param k5Limit Maximum allowed 5-mer profile difference
	 * @return The calculated similarity measure (lower is more similar)
	 */
	//CLEVER [verified in-file]: two-stage compare for scanning millions of refs. quickCompare (L102) is a cheap scalar GC/strandedness/caga filter that rejects most refs before any k-mer math; only survivors reach slowCompare. Inside ABS/ABSCOMP/COS/HEL/EUC an early-exit cascade computes k3 -> (bail) -> k4 -> (bail) -> k5, returning a scaled coarse distance (k3*k3Mult, k4*k4Mult) the moment it provably exceeds k5Limit, so the expensive high-k SIMD diff is skipped for non-matches. The scaling keeps coarse and fine distances comparable for ranking.
	float compare(Clade q, Clade r, float gcLimit, float strLimit, float cagaLimit, float k5Limit) {
		boolean pass=quickCompare(q, r, gcLimit, strLimit, cagaLimit);
		if(!pass) {return 4+gcdif;}
		return slowCompare(q, r, k5Limit);
	}
	
	/**
	 * Performs a rapid preliminary comparison based on GC content and strandedness.
	 * Sets the query and ref fields and calculates basic difference metrics.
	 * 
	 * @param q The query Clade
	 * @param r The reference Clade
	 * @param gcLimit Maximum allowed GC content difference
	 * @param strLimit Maximum allowed strandedness difference
	 * @return true if the Clades pass the quick comparison filter
	 */
	boolean quickCompare(Clade q, Clade r, float gcLimit, float strLimit, float cagaLimit) {
		query=q;
		ref=r;
		assert(query.finished());
		assert(ref.finished());
		clearDif();

		gcdif=Math.abs(query.gc-ref.gc);
		strdif=Math.abs(query.strandedness-ref.strandedness);
		hhdif=Math.abs(query.hh-ref.hh);
		cagadif=Math.abs(query.caga-ref.caga);
		entdif=Math.abs(query.gcCompEntropy-ref.gcCompEntropy);
		return gcdif<=gcLimit && strdif<=strLimit && cagadif<cagaLimit;
	}
	
	/**
	 * Performs a detailed comparison using k-mer frequency profiles.
	 * The specific comparison method is determined by the static method field.
	 * 
	 * @param q The query Clade
	 * @param r The reference Clade
	 * @param k5Limit Maximum allowed 5-mer profile difference
	 * @return The calculated similarity measure (lower is more similar)
	 */
	float slowCompare(Clade q, Clade r, float k5Limit) {
		assert(query==q && ref==r);
		if(method==ABSCOMP) {return compareABSCOMP(k5Limit);}
		if(method==ABS) {return compareABS(k5Limit);}
		if(method==COS) {return compareCOS(k5Limit);}
		if(method==HEL) {return compareHEL(k5Limit);}
		if(method==EUC) {return compareEUC(k5Limit);}
		assert(false) : "Bad method: "+method;
		return 1;
	}
	
	/**
	 * Compares Clades using absolute difference between k-mer frequencies.
	 * Uses early exit optimizations to avoid unnecessary calculations when possible.
	 * 
	 * @param k5Limit Maximum allowed 5-mer profile difference
	 * @return The calculated absolute difference (lower is more similar)
	 */
	private float compareABS(float k5Limit) {
//		k3dif=SimilarityMeasures.absDif(query.counts[3], ref.counts[3]);
		k3dif=difABS(3);
		if(earlyExit && k3dif*comparisonCutoffMult2>k5Limit) {return k3dif*4;}
		k4dif=maxK<4 ? k3dif : difABS(4);
		if(earlyExit && k4dif*comparisonCutoffMult>k5Limit) {return k4dif*2;}
		k5dif=maxK<5 ? k4dif : difABS(5);
		k5Measured=maxK>=5 && comparableAt(5);
		return k5dif;
	}
	
	/**
	 * Compares Clades using GC-compensated absolute difference between k-mer frequencies.
	 * K-mers are grouped by GC content before comparison to reduce GC bias.
	 * Uses early exit optimizations to avoid unnecessary calculations when possible.
	 * 
	 * @param k5Limit Maximum allowed 5-mer profile difference
	 * @return The calculated GC-compensated absolute difference (lower is more similar)
	 */
	private float compareABSCOMP(float k5Limit) {
//		k3dif=SimilarityMeasures.absDifComp(query.counts[3], ref.counts[3], 3);
		k3dif=difABSCOMP(3);//Already compensated
		if(earlyExit && k3dif*comparisonCutoffMult2>k5Limit) {return k3dif*k3Mult;}
		if(query.bases<minK4Bases || ref.bases<minK4Bases || maxK<4 || !comparableAt(4)) {return k3dif*k3Mult;}
		k4dif=maxK<4 ? k3dif : difABSCOMP(4);
//		k4dif=maxK<4 ? k3dif : Vector.absDifComp(query.counts[4], ref.counts[4], 4, BinObject.gcmapMatrix[4]);
//		k4dif=Vector.absDifFloat(query.tetramers, ref.tetramers);//Already compensated.  This makes it 12% slower for some reason.
		if(earlyExit && k4dif*comparisonCutoffMult>k5Limit) {return k4dif*k4Mult;}
		if(query.bases<minK5Bases || ref.bases<minK5Bases || maxK<5 || !comparableAt(5)) {return k4dif*k4Mult;}
//		final boolean skipK5=(query.bases<minK5Bases || ref.bases<minK5Bases || maxK<5);
//		k5dif=skipK5 ? k4dif*1f : SimilarityMeasures.absDifComp(query.counts[5], ref.counts[5], 5);
		
		//TODO: Compensating every time is very slow.  Precompensated vectors are needed.
		k5dif=maxK<5 ? k4dif : difABSCOMP(5);
		k5Measured=maxK>=5 && true;
//		k5dif=maxK<5 ? k4dif : Vector.absDifComp(query.counts[5], ref.counts[5], 5, BinObject.gcmapMatrix[5]);
		return k5dif;
	}
	
	/** Do BOTH sides actually carry k-mer data at this k?
	 *  The bases thresholds alone are not a sufficient guard. Clade.toBytes derives its CONCISE maxK
	 *  from bases, so a record written while its bases was corrupt carries no k4/k5 arrays at all
	 *  despite reporting a huge bases -- all 92 records damaged by the pre-53259e69 parseInt overflow
	 *  are exactly that shape. While bases stayed corrupt the bases gate happened to reject them, so
	 *  difABSCOMP's stated invariant ("whenever difABSCOMP(k>3) is called, both freq[k] are non-null")
	 *  held by luck. Repairing bases at load removes that luck, so the gate must test the data itself.
	 *  Costs two reference-null checks, and only after the k3 early-exit has already rejected most refs. */
	private boolean comparableAt(int k) {
		return (query.frequencies[k]!=null || query.counts[k]!=null)
				&& (ref.frequencies[k]!=null || ref.counts[k]!=null);
	}

	private float difABSCOMP(int k) {
		//DELETE_COUNTS-safe: prefers precompensated frequencies; the counts fallback is only hit when freq[k]==null. compareABSCOMP's symmetric base-guards (L166/171 check BOTH query+ref bases vs minK4/5Bases, same thresholds Clade.finish uses) ensure that whenever difABSCOMP(k>3) is called, both freq[k] are non-null -> Vector path, never the (possibly-deleted) counts. freq[3] is always computed by finish(), so difABSCOMP(3) is always Vector too.
		final float[] qfreq=query.frequencies[k];
		if(qfreq!=null) {return Vector.absDifFloat(qfreq, ref.frequencies[k]);}
		return SimilarityMeasures.absDifComp(query.counts[k], ref.counts[k], k);
	}
	
	private float difABS(int k) {
		final float[] qfreq=query.frequencies[k];
		if(qfreq!=null) {return Vector.absDifFloat(qfreq, ref.frequencies[k]);}
		return SimilarityMeasures.absDif(query.counts[k], ref.counts[k]);
	}
	
	/**
	 * Compares Clades using cosine distance between k-mer frequency vectors.
	 * Uses early exit optimizations to avoid unnecessary calculations when possible.
	 * 
	 * @param k5Limit Maximum allowed 5-mer profile difference
	 * @return The calculated cosine distance (lower is more similar)
	 */
	//NOTE [latent]: compareCOS/HEL/EUC read query.counts[k]/ref.counts[k] DIRECTLY (no frequency fallback, unlike difABS/difABSCOMP). They are DELETE_COUNTS-UNSAFE: if Clade.DELETE_COUNTS were true (server/local-index nulls counts after finish, per Clade:406 comment) these would NPE. Currently safe -- DELETE_COUNTS is never set true anywhere (only declared=false at Clade:406, used at Clade:257); no flag enables it. //TODO if DELETE_COUNTS is ever wired on, gate it to method ABS/ABSCOMP or give these a frequency path.
	private float compareCOS(float k5Limit) {
		k3dif=SimilarityMeasures.cosineDifference(query.counts[3], ref.counts[3]);
		if(earlyExit && k3dif*comparisonCutoffMult2>k5Limit) {return k3dif*4;}
		k4dif=maxK<4 ? k3dif : SimilarityMeasures.cosineDifference(query.counts[4], ref.counts[4]);
		if(earlyExit && k4dif*comparisonCutoffMult>k5Limit) {return k4dif*2;}
		k5dif=maxK<5 ? k4dif : SimilarityMeasures.cosineDifference(query.counts[5], ref.counts[5]);
		k5Measured=maxK>=5 && query.counts[5]!=null && ref.counts[5]!=null;
		return k5dif;
	}
	
	/**
	 * Compares Clades using Hellinger distance between k-mer frequency distributions.
	 * Uses early exit optimizations to avoid unnecessary calculations when possible.
	 * 
	 * @param k5Limit Maximum allowed 5-mer profile difference
	 * @return The calculated Hellinger distance (lower is more similar)
	 */
	private float compareHEL(float k5Limit) {
		k3dif=SimilarityMeasures.hellingerDistance(query.counts[3], ref.counts[3]);
		if(earlyExit && k3dif*comparisonCutoffMult2>k5Limit) {return k3dif*4;}
		k4dif=maxK<4 ? k3dif : SimilarityMeasures.hellingerDistance(query.counts[4], ref.counts[4]);
		if(earlyExit && k4dif*comparisonCutoffMult>k5Limit) {return k4dif*2;}
		k5dif=maxK<5 ? k4dif : SimilarityMeasures.hellingerDistance(query.counts[5], ref.counts[5]);
		k5Measured=maxK>=5 && query.counts[5]!=null && ref.counts[5]!=null;
		return k5dif;
	}
	
	/**
	 * Compares Clades using Euclidean distance between k-mer frequency vectors.
	 * Uses early exit optimizations to avoid unnecessary calculations when possible.
	 * 
	 * @param k5Limit Maximum allowed 5-mer profile difference
	 * @return The calculated Euclidean distance (lower is more similar)
	 */
	private float compareEUC(float k5Limit) {
		k3dif=SimilarityMeasures.euclideanDistance(query.counts[3], ref.counts[3]);
		if(earlyExit && k3dif*comparisonCutoffMult2>k5Limit) {return k3dif*4;}
		k4dif=maxK<4 ? k3dif : SimilarityMeasures.euclideanDistance(query.counts[4], ref.counts[4]);
		if(earlyExit && k4dif*comparisonCutoffMult>k5Limit) {return k4dif*2;}
		k5dif=maxK<5 ? k4dif : SimilarityMeasures.euclideanDistance(query.counts[5], ref.counts[5]);
		k5Measured=maxK>=5 && query.counts[5]!=null && ref.counts[5]!=null;
		return k5dif;
	}
	
	/**
	 * Resets all difference measures to their default values.
	 */
	void clearDif() {
		gcdif=entdif=strdif=hhdif=cagadif=k3dif=k4dif=k5dif=ssudif=1;
		ani=wkid=kid=completeness=-1;
		kmerMatches=-1;
		k5Measured=false;
		clearExactSsu();
	}
	
	/**
	 * Copies all values from another Comparison object to this one.
	 * 
	 * @param b The source Comparison to copy from
	 */
	public synchronized void setFrom(Comparison b) {
		query=b.query;
		ref=b.ref;
		gcdif=b.gcdif;
		strdif=b.strdif;
		hhdif=b.hhdif;
		cagadif=b.cagadif;
		entdif=b.entdif;
		k3dif=b.k3dif;
		k4dif=b.k4dif;
		k5dif=b.k5dif;
		k5Measured=b.k5Measured;
		ssudif=b.ssudif;
		exactSsuIdentity=b.exactSsuIdentity;
		exactSsuCopy=b.exactSsuCopy;
		exactSsuIs16=b.exactSsuIs16;
		ani=b.ani;
		wkid=b.wkid;
		kid=b.kid;
		completeness=b.completeness;
		kmerMatches=b.kmerMatches;
		//[clade/Comparison#002] FIXED - setFrom previously stopped at kmerMatches, omitting the sketch fields + cachedConfidence (added later). LATENT: ComparisonHeap copies via setFrom only DURING search, before addSketchInfo sets these (so they're defaults at copy time) -> nothing lost today. But an incomplete setFrom is a landmine if a sketch-populated Comparison is ever copied. Completed for robustness (same later-added-field family as CladeIndex#001, CladeContext#001).
		sketchTaxID=b.sketchTaxID;
		sketchName=b.sketchName;
		sketchMatches=b.sketchMatches;
		sketchLCA=b.sketchLCA;
		isSketchHit=b.isSketchHit;
		ssuIndexMatches=b.ssuIndexMatches;
		isSsuIndexOnly=b.isSsuIndexOnly;
		cachedConfidence=b.cachedConfidence;
	}
	
	/**
	 * Aligns 16S or 18S rRNA sequences between query and reference Clades.
	 * Uses the provided aligner to calculate sequence identity and updates ssudif.
	 * @param ssa The ID aligner for sequence comparison
	 * @return true if alignment was performed (both Clades have rRNA sequences), false otherwise
	 */
	public final boolean align(IDAligner ssa){
		ssudif=1;
		clearExactSsu();
		if(query==null || ref==null) {return false;}
		final boolean is16S=(query.r16S!=null && ref.r16S!=null);
		final byte[] r=is16S ? ref.r16S : ref.r18S;
		if(r==null || (!is16S && query.r18S==null)) {return false;}

		// Preserve the 16S-first marker choice. Within that marker, each distinct
		// query sequence can improve the exact identity against the reference primary.
		final byte[] primary=query.ssuCopy(is16S, 0);
		float id=ssa.align(primary, r);
		recordExactSsu(is16S, 1, id);
		final int copies=query.ssuCopyCount(is16S);
		if(copies>1 && id!=1f) {
			HashSet<ByteBuffer> seen=new HashSet<>();
			seen.add(ByteBuffer.wrap(primary));
			for(int i=1; i<copies && id!=1f; i++) {
				final byte[] bases=query.ssuCopy(is16S, i);
				if(seen.add(ByteBuffer.wrap(bases))) {
					final float identity=ssa.align(bases, r);
					recordExactSsu(is16S, i+1, identity);
					if(Float.isNaN(id) || identity>id) {id=identity;}
				}
			}
		}
		ssudif=1-id;
		return id>0;
	}

	private void clearExactSsu(){
		exactSsuIdentity=-1;
		exactSsuCopy=-1;
		exactSsuIs16=false;
	}

	private void recordExactSsu(boolean is16S, int copy, float identity){
		if(identity>=0 && identity<=1 && identity>exactSsuIdentity){
			exactSsuIdentity=identity;
			exactSsuCopy=copy;
			exactSsuIs16=is16S;
		}
	}

	/** Computes ANI, wkid, kid, and completeness from DDL bucket comparison.
	 *  Only runs when both query and ref have DDL sketches. */
	public final void compareDDL(){
		if(query==null || ref==null || query.ddl==null || ref.ddl==null){return;}
		//Bucket-size guard: mismatched sketch resolutions (an undersized query, or a ref clade whose DDL
		//was never replaced by an attached sketch) would trip the length assertion in
		//SIMDLogLog.compareDetailed. Skip the DDL metrics for this pair rather than crash; oversized query
		//sketches are pre-folded to the DB resolution in CladeIndex.findBest.
		if(query.ddl.buckets!=ref.ddl.buckets || query.ddl.k!=ref.ddl.k){return;}
		int[] cmp=Vector.compareDDL(query.ddl.maxArray(), ref.ddl.maxArray());
		int lower=cmp[0], equal=cmp[1], higher=cmp[2];
		kmerMatches=equal;
		wkid=DynamicDemiLog.wkid(lower, equal, higher);
		int maxDiv=Math.max(equal+lower, equal+higher);
		kid=(maxDiv>0 && equal>0) ? Math.min(1f, (float)equal/maxDiv) : 0;
		ani=DynamicDemiLog.ani(lower, equal, higher, query.ddl.k);
		completeness=DynamicDemiLog.completeness(lower, equal, higher);
	}

	/** Require this resident's pair metrics before ranking, including a measured zero. */
	void requireSketchComparison(){
		assert(query!=null && ref!=null) : "A ranked candidate requires a query and a resident reference";
		if(kmerMatches>=0){return;}
		compareDDL();
		if(kmerMatches>=0){return;}

		if(query.ddl==null){throw new IllegalArgumentException("Missing genome sketch for query "+query.name);}
		final String pair="query "+query.name+" and reference "+ref.name+" (taxID "+ref.taxID+")";
		if(ref.ddl==null){throw new ReferenceSketchException("Missing reference genome sketch for "+pair);}
		throw new ReferenceSketchException("Incompatible genome sketches for "+pair+
				": query buckets="+query.ddl.buckets+", k="+query.ddl.k+
				", reference buckets="+ref.ddl.buckets+", k="+ref.ddl.k);
	}

	/** A reference-data error whose diagnostic can be returned by the structured HTTP API. */
	static final class ReferenceSketchException extends IllegalStateException {
		private static final long serialVersionUID=1L;
		ReferenceSketchException(String message){super(message);}
	}

	public float confidence(int taxLevel){
		if(query==null || !CladeConfidence.enabled){return -1;}
		if(cachedConfidence!=null){
			final int[] lv=cachedLevels;
			for(int i=0; i<lv.length; i++){
				if(lv[i]==taxLevel){return cachedConfidence[i];}
			}
			return -1;
		}
		return CladeConfidence.probCorrect(confidenceLength(), gcdif, strdif, hhdif, cagadif, k3dif, k4dif, k5dif, taxLevel);
	}

	/** Query length for the confidence model, saturated to int range.
	 *  probCorrect takes an int, but a query clade can exceed 2^31 bases whenever a whole large
	 *  genome is classified as a single query (percontig=f) -- 2.1Gbp is an ordinary plant or
	 *  amphibian. The bare (int) cast wrapped such a query NEGATIVE, and predictNN's
	 *  Math.max(length,1) then turned that into a length of ONE, describing a multi-gigabase query
	 *  to the network as the shortest possible one: maximally wrong, and silent. Saturating is exact
	 *  for every query below 2Gbp and merely pins the feature above it; binIndex already clamps to
	 *  its top bin well before this point, so the bin choice is unaffected either way. */
	private int confidenceLength(){
		return (int)Math.min(query.bases, Integer.MAX_VALUE);
	}

	/**
	 * Computes and caches the confidence profile for this hit.
	 *
	 * The V2 model needs the query's whole hit group, because two of its input
	 * dimensions describe OTHER hits (the strongest competitor and the most
	 * taxonomically remote hit among the top ten). Callers must therefore pass
	 * the group this Comparison belongs to and its index within it; V1 and the
	 * sigmoid fallback ignore both. Falls back to the legacy per-hit profile when
	 * no V2 model is loaded, so behavior is unchanged without the new bundle.
	 */
	public void cacheConfidence(ArrayList<Comparison> group, int index){
		cacheConfidence(group, index, CladeConfidence.defaultBuckets());
	}

	void cacheConfidence(ArrayList<Comparison> group, int index, int buckets){
		if(query==null || !CladeConfidence.enabled){return;}
		float[] vals=CladeConfidence.profile(group, index, buckets);
		int[] levels=CladeConfidence.activeLevels();
		if(vals==null){vals=legacyProfile(); levels=CONF_LEVELS;}
		//Sorted ascending to enforce monotonicity: a hit cannot be likelier correct
		//at species than at domain, so the profile is forced non-decreasing by rank.
		Arrays.sort(vals);
		cachedConfidence=vals;
		cachedLevels=levels;
	}

	/** The legacy per-hit profile over the 8 V1 levels. */
	private float[] legacyProfile(){
		float[] vals=new float[CONF_LEVELS.length];
		for(int i=0; i<CONF_LEVELS.length; i++){
			vals[i]=CladeConfidence.probCorrect(confidenceLength(), gcdif, strdif, hhdif,
					cagadif, k3dif, k4dif, k5dif, CONF_LEVELS[i]);
		}
		return vals;
	}

	/** Cached profile if present, else a freshly computed legacy one.
	 *  Null when the confidence model is disabled (confidence=f), so the ConfLevel column reads
	 *  "None" and the Confidence profile is empty -- no confidence rather than a sigmoid guess. */
	private float[] sortedConfidence(){
		if(!CladeConfidence.enabled){return null;}
		if(cachedConfidence!=null){return cachedConfidence;}
		if(query==null){return null;}
		float[] vals=legacyProfile();
		Arrays.sort(vals);
		return vals;
	}

	/** Levels matching whatever sortedConfidence() just returned. */
	private int[] sortedLevels(){
		return cachedConfidence!=null ? cachedLevels : CONF_LEVELS;
	}

	public int confidentLevel(float threshold){
		float[] sc=sortedConfidence();
		if(sc==null){return -1;}
		final int[] lv=sortedLevels();
		for(int i=0; i<sc.length; i++){
			if(sc[i]>=threshold){return lv[i];}
		}
		return -1;
	}

	public void appendConfidenceString(ByteBuilder bb){
		float[] sc=sortedConfidence();
		if(sc==null){return;}
		final int[] lv=sortedLevels();
		for(int i=sc.length-1; i>=0; i--){
			if(sc[i]<0){continue;}
			if(i<sc.length-1){bb.append(';');}
			bb.append(TaxTree.levelToStringShort(lv[i])).append(':');
			bb.append(sc[i]*100, 1);
		}
	}

	public void appendConfidentLevel(ByteBuilder bb, float threshold){
		float[] sc=sortedConfidence();
		if(sc==null){bb.append("None"); return;}
		final int[] lv=sortedLevels();
		for(int i=0; i<sc.length; i++){
			if(sc[i]>=threshold){
				bb.append(TaxTree.levelToString(lv[i]));
				bb.append(':').append(sc[i]*100, 1);
				return;
			}
		}
		bb.append("None");
	}

	/**
	 * Returns a string representation of this Comparison.
	 *
	 * @return A descriptive string, or null if the reference Clade is null
	 */
	public String toString() {
		if(ref==null) {return null;}
		return toBytes(null).toString();
	}
	
	/**
	 * Creates a detailed text representation of this Comparison.
	 * Includes reference taxon ID, name, and all difference measures.
	 * If a taxonomy tree is available, also includes taxonomic information.
	 * 
	 * @param bb ByteBuilder to append to, or null to create a new one
	 * @return The ByteBuilder with appended Comparison information
	 */
	public synchronized ByteBuilder toBytes(ByteBuilder bb) {
		if(ref==null) {return bb;}
		if(bb==null) {bb=new ByteBuilder();}
		bb.append("tid=").append(ref.taxID).append("\tname=").append(ref.name);
		if(query!=null){bb.append("\tconfidence="); appendConfidentLevel(bb, confThreshold);}
		if(sketchLCA>=0){bb.append("\tSketchLCA=").append(TaxTree.levelToString(sketchLCA));}
		bb.nl();
		bb.append("gcdif=").append(gcdif, 5).append("\tsdif=").append(strdif, 5);
		bb.append("\thhdif=").append(hhdif, 5).append("\tcagadif=").append(cagadif, 5);
		if(calcCladeEntropy || entdif<0.5f) {bb.append("\tedif=").append(entdif, 5);}
		bb.append("\tk3dif=").append(k3dif, 6).append("\tk4dif=").append(k4dif, 6);
		bb.append("\tk5dif=").append(k5dif, 6);
		if(ssudif<1) {bb.append("\tssu=").append(1-ssudif, 4);}
		if(ani>=0){bb.append("\tani=").append(ani, 4);}
		if(wkid>=0){bb.append("\twkid=").append(wkid, 4);}
		if(kid>=0){bb.append("\tkid=").append(kid, 4);}
		if(completeness>=0){bb.append("\tcomp=").append(completeness, 4);}
		if(kmerMatches>=0){bb.append("\tmatches=").append(kmerMatches);}
		if(ref!=null && (tree!=null || ref.lineage!=null)) {bb.nl().append(lineage());}
		if(query!=null){bb.nl(); appendConfidenceString(bb);}
		return bb;
	}
	
	/**
	 * Appends human-readable comparison results to a ByteBuilder.
	 * Includes both query and top hit information.
	 * 
	 * @param bb ByteBuilder to append to, or null to create a new one
	 * @return The ByteBuilder with appended human-readable results
	 */
	synchronized ByteBuilder appendResultHuman(ByteBuilder bb, int hitNum) {
		if(bb==null) {bb=new ByteBuilder();}
		if(hitNum==0) {bb.append("Query:\t").append(query.toString()).nl();}
		bb.append("Hit").append(hitNum+1).colon().tab();
		return toBytes(bb);
	}
	
	public static ByteBuilder tabularHeader() {
		ByteBuilder bb=new ByteBuilder();
		bb.append("#k5dif\tk4dif\tGCdif");
		if(Clade.callSSU){bb.append("\tSSU");}
		bb.append("\tConfLevel");
		if(Clade.MAKE_DDLS){bb.append("\tANI\tWKID\tKID");}
		bb.append("\tTaxID\tBases\tName");
		return bb;
	}

	synchronized ByteBuilder appendResultTabular(ByteBuilder bb, int hitNum) {
		if(bb==null){bb=new ByteBuilder();}
		if(hitNum==0 && query!=null){
			bb.append("\nQuery:\t").append(query.name!=null ? query.name : "?");
			bb.append("\tBases:\t").append(query.bases);
			bb.append("\tContigs:\t").append(query.contigs);
			bb.append("\tGC:\t").append(query.gc, 4);
			bb.nl();
			bb.append(tabularHeader());
			bb.nl();
		}
		if(ref==null){return bb;}
		bb.append(k5dif, 5);
		bb.tab().append(k4dif, 5);
		bb.tab().append(gcdif, 5);
		if(Clade.callSSU){bb.tab().append(1-ssudif, 4);}
		bb.tab();
		appendConfidentLevel(bb, confThreshold);
		if(Clade.MAKE_DDLS){
			bb.tab().append(ani>=0 ? ani : -1, 4);
			bb.tab().append(wkid>=0 ? wkid : -1, 4);
			bb.tab().append(kid>=0 ? kid : -1, 4);
		}
		bb.tab().append(ref.taxID);
		bb.tab().append(ref.bases);
		bb.tab().append(ref.name!=null ? ref.name : "?");
		bb.nl();
		return bb;
	}

	/**
	 * Creates a header line for machine-readable output format.
	 *
	 * @param printQTID Whether to include the query taxon ID column
	 * @return ByteBuilder containing the header line
	 */
	public static ByteBuilder machineHeader(boolean printQTID) {
		ByteBuilder bb=new ByteBuilder();
		bb.appendt("#QueryName");
		if(printQTID) {bb.appendt("Q_TaxID");}
		bb.appendt("Q_GC");
		bb.appendt("Q_Bases");
		bb.appendt("Q_Contigs");
		bb.appendt("RefName");
		bb.appendt("R_TaxID");
		bb.appendt("R_GC");
		bb.appendt("R_Bases");
		bb.appendt("R_Contigs");
		bb.appendt("R_Level");
		bb.appendt("GCdif");
		bb.appendt("STRdif");
		bb.appendt("HHdif");
		bb.appendt("CAGAdif");
		if(calcCladeEntropy) {bb.appendt("ENTdif");}
		bb.appendt("k3dif");
		bb.appendt("k4dif");
		bb.append("k5dif");
		if(Clade.callSSU) {bb.tab().append("ssuID");}
		if(Clade.MAKE_DDLS){bb.append("\tANI\tWKID\tKID\tCompleteness\tKmerMatches\tR_Cardinality");}
		bb.append("\tlineage");
		bb.append("\tConfLevel\tConfidence");
		if(CladeIndex.USE_SKETCH_INDEX){bb.append("\tSketch_LCA");}
		//Appended LAST, and only on request, so existing column positions never shift.
		//RankingScore (the NN ranking output) follows CompositeScore (the heuristic); both under printComposite.
		if(printComposite){bb.append("\tCompositeScore").append("\tRankingScore");}
		return bb;
	}
	
	/**
	 * Appends machine-readable comparison results to a ByteBuilder.
	 * Format matches the header created by machineHeader().
	 * 
	 * @param printQTID Whether to include the query taxon ID
	 * @param bb ByteBuilder to append to, or null to create a new one
	 * @return The ByteBuilder with appended machine-readable results
	 */
	synchronized ByteBuilder appendResultMachine(boolean printQTID, ByteBuilder bb) {
		if(bb==null) {bb=new ByteBuilder();}
		Clade q=query;
		Clade r=ref;

		final String qname=(q.name==null ? "null" : q.name);
		final String rname=(r.name==null ? "null" : r.name);
		bb.appendt(qname.replace('\t', ' '));
		if(printQTID) {bb.appendt(q.taxID);}
		bb.appendt(q.gc, 3);
		bb.appendt(q.bases);
		bb.appendt(q.contigs);
		bb.appendt(rname.replace('\t', ' '));
		bb.appendt(r.taxID);
		bb.appendt(r.gc, 3);
		bb.appendt(r.bases);
		bb.appendt(r.contigs);
		bb.appendt(TaxTree.levelToString(r.level));
		bb.appendt(gcdif, 5);
		bb.appendt(strdif, 5);
		bb.appendt(hhdif, 5);
		bb.appendt(cagadif, 5);
		if(calcCladeEntropy) {bb.appendt(entdif, 5);}
		bb.appendt(k3dif, 5);
		bb.appendt(k4dif, 5);
		bb.append(k5dif, 5);
		if(Clade.callSSU) {bb.tab().append(1-ssudif, 4);}
		if(Clade.MAKE_DDLS){
			bb.tab().append(ani>=0 ? ani : -1, 4);
			bb.tab().append(wkid>=0 ? wkid : -1, 4);
			bb.tab().append(kid>=0 ? kid : -1, 4);
			bb.tab().append(completeness>=0 ? completeness : -1, 4);
			bb.tab().append(kmerMatches);
			bb.tab().append(ref.ddl!=null ? ref.ddl.cardinality() : 0);
		}
		bb.tab().append(lineage());

		bb.tab();
		appendConfidentLevel(bb, confThreshold);
		bb.tab();
		appendConfidenceString(bb);
		if(CladeIndex.USE_SKETCH_INDEX){
			bb.tab().append(sketchLCA>=0 ? TaxTree.levelToString(sketchLCA) : ".");
		}
		if(printComposite){
			bb.tab().append(composite, 6);
			bb.tab().append(Float.isFinite(rankingScore) ? rankingScore : -1f, 6); //NN ranking score; -1 = not scored
		}
		return bb;
	}
	
	/**
	 * Gets the taxonomic lineage of the reference Clade.
	 * 
	 * @return Formatted taxonomic lineage string
	 */
	CharSequence lineage() {
		CharSequence lineage=ref.safeLineage();
		return lineage==null ? "NA" : lineage;
	}
	
	/**
	 * Composite score combining kmer distance, sketch similarity, SSU identity, and LCA depth.
	 * Higher is better. Formula from quickclade_composite_ranking.md.
	 * @param lcaLevel TaxTree level of the LCA between this hit and the top hit from the other list
	 */
	float compositeScore(int lcaLevel) {
		float kd=(k5dif<1f) ? k5dif : (k4dif<1f ? 2f*k4dif : 1f);
		float ssu=(ssudif<1f) ? (1f-ssudif) : 0.5f;
		float wk=Math.max(wkid, 0f);
		int m=Math.max(kmerMatches, 0);
		int lca=(lcaLevel>=1 && lcaLevel<=19) ? lcaLevel : TaxTree.LIFE;

		double kmerFactor=1.005-Math.sqrt(kd+0.005);
		double sketchFactor=Math.sqrt(Math.log((wk+1.0)*(m+10.0))*invLog2);
		double ssuFactor=Math.sqrt(Math.max(ssu, 0.6));
		lca=Math.min(lca, 9);
		double lcaFactor=(18.0-lca)*(18.0-lca);

		double product=kmerFactor*sketchFactor*ssuFactor*lcaFactor;
		if(product<=0) return 0;
		return (float)Math.sqrt(Math.sqrt(product));
	}

	/**
	 * Calculates a weighted composite measure for comparison ranking.
	 * Gives highest weight to 5-mer differences, with smaller weights for other measures.
	 *
	 * @return The weighted comparison value (lower is more similar)
	 */
	float pivot() {
		return (k5dif+k4dif*0.05f+k3dif*0.03f+strdif*0.02f+8*ssudif
				+(1-Math.max(0, kid))*0.01f);
	}
	
	/**
	 * Compares two Comparison objects to determine relative ordering.
	 * Uses a multi-tier comparison based on k-mer, GC, and other differences.
	 * 
	 * @param b The Comparison to compare against
	 * @return -1 if this is more similar than b, 1 if less similar, 0 if equal
	 */
	@Override
	public int compareTo(Comparison b) {
		if(k5dif<1 || b.k5dif<1 || ssudif<1 || b.ssudif<1) {
			float pa=pivot();
			float pb=b.pivot();
			return pa<pb ? -1 : pa>pb ? 1 : 0;
		}
		if(k5dif!=b.k5dif) {return k5dif<b.k5dif ? -1 : 1;}
		if(k4dif!=b.k4dif) {return k4dif<b.k4dif ? -1 : 1;}
		if(k3dif!=b.k3dif) {return k3dif<b.k3dif ? -1 : 1;}
		if(gcdif!=b.gcdif) {return gcdif<b.gcdif ? -1 : 1;}
		if(strdif!=b.strdif) {return strdif<b.strdif ? -1 : 1;}
		if(entdif!=b.entdif) {return entdif<b.entdif ? -1 : 1;}
		return 0;
	}
	
	/**
	 * Determines if this comparison represents a correct classification.
	 * A correct classification is when query and reference have the same taxonomic ID.
	 * 
	 * @return true if both query and reference have the same non-zero taxonomic ID
	 */
	boolean correct() {
		return ref!=null && query.taxID!=0 && query.taxID==ref.taxID;
	}
	
	/**
	 * Determines if this comparison represents an incorrect classification.
	 * An incorrect classification is when query and reference have different taxonomic IDs.
	 * 
	 * @return true if both query and reference have different non-zero taxonomic IDs
	 */
	boolean incorrect() {
		return ref!=null && query.taxID!=0 && ref.taxID!=0 && query.taxID!=ref.taxID;
	}
	
	/**
	 * Finds the taxonomic level of the lowest common ancestor between query and reference.
	 * Higher return values indicate more distant relationships.
	 * 
	 * @return Taxonomic level of the common ancestor, or TaxTree.LIFE if not determinable
	 */
	int correctLevel() {
		if(ref==null || query==null || query.taxID==0 || 
				ref.taxID==0 || CladeObject.tree==null) {
			return TaxTree.LIFE;
		}
		return Math.max(0, CladeObject.tree.commonAncestorLevel(query.taxID, ref.taxID));
	}
	
	/**
	 * Gets the current comparison cutoff multiplier value.
	 * 
	 * @return The current comparisonCutoffMult value
	 */
	public static float ccm() {return comparisonCutoffMult;}
	
	/**
	 * Sets the comparison cutoff multiplier used in early exit optimizations.
	 * 
	 * @param f The new multiplier value (must be non-negative)
	 */
	public static void setComparisonCutoffMult(float f) {
		assert(f>=0);
		comparisonCutoffMult=f;
//		comparisonCutoffMult2=f*f;
	}
	
	/**
	 * Sets the secondary comparison cutoff multiplier used in early exit optimizations.
	 * 
	 * @param f The new multiplier value (must be non-negative)
	 */
	public static void setComparisonCutoffMult2(float f) {
		assert(f>=0);
		comparisonCutoffMult2=f;
	}
	
	/** The query Clade being compared */
	Clade query;

	public Clade ref;
	
	/** GC content difference between query and reference */
	float gcdif=1;
	/** Strandedness difference between query and reference */
	float strdif=1;
	/** Homo-het difference between query and reference */
	float hhdif=1;
	/** caga difference between query and reference */
	float cagadif=1;
	/** Entropy difference between query and reference */
	float entdif=1;
	/** 3-mer profile difference between query and reference */
	float k3dif=1;
	/** 4-mer profile difference between query and reference */
	float k4dif=1;
	/** 5-mer profile difference between query and reference */
	float k5dif=1;
	
	/**
	 * Small subunit rRNA sequence difference (1 - identity) between query and reference
	 */
	float ssudif=1;
	boolean k5Measured;
	float exactSsuIdentity=-1;
	int exactSsuCopy=-1;
	boolean exactSsuIs16;

	/** ANI estimated from DDL 31-mer identity. -1 when not computed. */
	float ani=-1;
	/** Weighted kmer identity (matches / query sketch size). -1 when not computed. */
	float wkid=-1;
	/** Kmer identity (matches / max sketch size). -1 when not computed. */
	float kid=-1;
	/** Completeness estimate from DDL bucket asymmetry. -1 when not computed. */
	float completeness=-1;
	/** Number of matching DDL buckets (excluding empty-empty). -1 when not computed. */
	int kmerMatches=-1;

	/** compositeScore from the display sort, cached so it is computed once per hit
	 *  rather than O(n log n) times inside the comparator, and so it can be printed. */
	float composite=-1;
	float rankingScore=Float.NEGATIVE_INFINITY;

	int sketchTaxID=-1;
	String sketchName;
	int sketchMatches=-1;
	int sketchLCA=-1;
	boolean isSketchHit;
	/** Matching 19-mer SSU sketch buckets. Positive only for an SSU index nominee. */
	int ssuIndexMatches;
	/** This comparison was first introduced by the SSU index, after both older sources ran. */
	boolean isSsuIndexOnly;
	float[] cachedConfidence;
	/** Taxonomic levels matching cachedConfidence, since V1 caches 8 and V2 caches 9. */
	int[] cachedLevels;

	public static float confThreshold=0.90f;
	/** Emit the ranking score as a trailing machine-format column (printcomposite=t). */
	public static boolean printComposite=false;

	private static final int[] CONF_LEVELS={
		TaxTree.SPECIES, TaxTree.GENUS, TaxTree.FAMILY, TaxTree.ORDER,
		TaxTree.CLASS, TaxTree.PHYLUM, TaxTree.KINGDOM, TaxTree.DOMAIN
	};

	/** Whether to use early exit optimization to avoid unnecessary calculations */
	static boolean earlyExit=true;
	/** Multiplier for 4-mer cutoff in early exit tests */
	private static float comparisonCutoffMult=1.2f;
	/** Multiplier for 3-mer cutoff in early exit tests; 1.0 is better for ABS, 1.5 for ABSCOMP */
	private static float comparisonCutoffMult2=1.6f;
	
	static final double invLog2=1.0/Math.log(2);

	static long minK5Bases=3000;
	static long minK4Bases=600;
	static float k4Mult=2f;
	static float k3Mult=4f;
	
}
