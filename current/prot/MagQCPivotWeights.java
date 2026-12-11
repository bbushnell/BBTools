package prot;

import java.util.Map;

import structures.ByteBuilder;

/** Optional pivot-component ablations matching the retained GC replay arithmetic.
 * The all-default setting is represented by null and leaves the original score untouched.
 * @author Brian Bushnell, Yoimiya
 */
public final class MagQCPivotWeights{

	public static final String HITS_KEY="pivothitsweight",LENGTH_KEY="pivotlengthweight",GC_KEY="pivotgcrawweight";
	public static final class Settings{
		private Settings(final double hits_,final double length_,final double gc_){hits=hits_;length=length_;gc=gc_;}
		private final double hits,length,gc;
	}
	public static Settings take(final Map<String,String> options){
		require(options!=null,"Pivot weights require the parsed caller options");
		final double hits=take(options,HITS_KEY,1),length=take(options,LENGTH_KEY,1),gc=take(options,GC_KEY,0);
		return hits==1 && length==1 && gc==0 ? null : new Settings(hits,length,gc);
	}
	private static double take(final Map<String,String> options,final String key,final double fallback){
		final String text=options.remove(key);
		final double value=text==null ? fallback : Double.parseDouble(text);
		require(Double.isFinite(value) && value>=0,"Pivot component weights must be finite and nonnegative: "+key);
		return value;
	}
	public static MagQCPivotWeights load(final Settings settings,final FamilyReferenceLoader.StructuralMetadata metadata){
		if(settings==null){return null;}
		require(metadata!=null,"Pivot ablations require the saved family statistics used by the replay");
		return new MagQCPivotWeights(settings,metadata);
	}
	private MagQCPivotWeights(final Settings settings,final FamilyReferenceLoader.StructuralMetadata metadata){
		hitsWeight=settings.hits;lengthWeight=settings.length;gcRawWeight=settings.gc;
		families=metadata.lengthMeans.length;
		means=needsQueryMetrics() ? metadata.gcMeans.clone() : null;
		sds=needsQueryMetrics() ? metadata.gcSampleSds.clone() : null;
		hasGc=needsQueryMetrics() ? metadata.hasGc.clone() : null;
		require(families>0 && (hasGc==null || means.length==families && sds.length==families && hasGc.length==families),
			"Pivot statistics must cover the complete physical-family roster");
		if(hasGc!=null){for(int i=0;i<families;i++){if(hasGc[i]){
			require(Double.isFinite(means[i]) && means[i]>=0 && means[i]<=1 && Double.isFinite(sds[i]) && sds[i]>=0,
				"Available family GC statistics must retain finite fraction means and sample SDs; rank="+i);
		}}}
	}
	public int familyCount(){return families;}
	public boolean needsQueryMetrics(){return gcRawWeight>0;}

	/** Preserve the producer's sqrt/sqrt and subtraction/addition order, including its SD floor.
	 * NA query/family GC and zero SD contribute zero, exactly as in the saved trace replay. */
	public double score(final int rank,final int queryLength,final double hits,final double median,
			final double cosine,final double pivot,final MagQCWholeGeneAssigner.QueryMetrics query){
		assert(rank>=0 && rank<families && queryLength>0 && Double.isFinite(hits) && hits>=0 &&
			Double.isFinite(median) && median>0 && Double.isFinite(cosine) && Double.isFinite(pivot)) :
			"The fixed-family join and shared ranking validation supply one finite captured candidate";
		require(!needsQueryMetrics() || query!=null,
			"An enabled GC pivot term needs explicit query metrics, including an explicit missing-GC flag");
		final double ratio=Math.min(queryLength,median)/Math.max(queryLength,median);
		final double lengthTerm=hits*Math.sqrt(Math.sqrt(ratio));
		final double lengthCorrection=lengthTerm-hits,cosineTerm=1.5*cosine;
		final double remainder=pivot-lengthTerm-cosineTerm;
		double gcRaw=0;
		if(needsQueryMetrics() && query.hasGc && hasGc[rank]){
			gcRaw=Math.abs((query.gc-means[rank])/Math.max(sds[rank],1e-12))*sds[rank];
		}
		final double result=hitsWeight*hits+lengthWeight*lengthCorrection+cosineTerm+remainder-gcRawWeight*gcRaw;
		require(Double.isFinite(result),"Pivot component weights must not produce a nonfinite ranking score");
		return result;
	}
	public void appendSummary(final ByteBuilder out,final boolean comments){
		require(out!=null,"The caller report must identify enabled pivot component weights");
		final String prefix=comments ? "#" : "";
		out.append(prefix).append(HITS_KEY).tab().append(Double.toString(hitsWeight)).nl();
		out.append(prefix).append(LENGTH_KEY).tab().append(Double.toString(lengthWeight)).nl();
		out.append(prefix).append(GC_KEY).tab().append(Double.toString(gcRawWeight)).nl();
	}
	private static void require(final boolean condition,final String reason){
		if(!condition){throw new IllegalArgumentException(reason);}
	}
	private final int families;
	private final double hitsWeight,lengthWeight,gcRawWeight;
	private final double[] means,sds;
	private final boolean[] hasGc;
}
