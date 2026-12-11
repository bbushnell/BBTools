package prot;

import structures.ByteBuilder;

/** Default-off, family-normalized composition coordinates appended to combined25.
 * The original vectors remain unchanged; each query owns reusable scalar scratch.
 * @author Brian Bushnell, Yoimiya */
public final class MagQCCompositionCosine{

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
		weight=weight_;live=live_.clone();hasGc=hasGc_.clone();
		familyCoordinates=new double[Math.multiplyExact(n,4)];
		final double[][] values={lengths,gc,hh,caga};
		double squares=0;int count=0;
		for(int f=0;f<n;f++){
			if(!live[f]){continue;}
			require(vectors[f]!=null && vectors[f].length==25 && Double.isFinite(lengths[f]) && lengths[f]>0,
				"Every live family needs its unchanged combined25 vector and positive mean AA length");
			count++;
			for(double value:vectors[f]){
				require(Double.isFinite(value) && value>=0,"Original combined25 coordinates must remain finite and nonnegative");
				squares+=value*value;
			}
			for(int d=0;d<4;d++){
				if(d==1 && !hasGc[f]){continue;}
				final double value=d==0 ? Math.log(lengths[f]) : values[d][f];
				require(Double.isFinite(value) && (d==0 || value>=0 && value<=1),
					"Live family composition fractions must be finite and in [0,1]");
				means[d]+=value;counts[d]++;
			}
		}
		require(count>0 && Double.isFinite(squares),"Global RMS requires at least one live family and finite squared coordinates");
		liveFamilies=count;rms25=Math.sqrt(squares/(count*25.0));
		for(int d=0;d<4;d++){if(counts[d]>0){means[d]/=counts[d];}}
		for(int f=0;f<n;f++){
			if(!live[f]){continue;}
			for(int d=0;d<4;d++){
				if(d==1 && !hasGc[f]){continue;}
				final double value=d==0 ? Math.log(lengths[f]) : values[d][f];
				final double delta=value-means[d];
				sds[d]+=delta*delta;
			}
		}
		for(int d=0;d<4;d++){
			sds[d]=counts[d]>1 ? Math.sqrt(sds[d]/(counts[d]-1)) : 0;
			scales[d]=weight*rms25/Math.max(sds[d],EPSILON);
			require(Double.isFinite(means[d]) && Double.isFinite(sds[d]) && Double.isFinite(scales[d]),
				"Family-derived composition moments and scales must be finite");
		}
		for(int f=0;f<n;f++){
			if(!live[f]){continue;}
			for(int d=0;d<4;d++){
				if(d==1 && !hasGc[f]){continue;}
				final double value=d==0 ? Math.log(lengths[f]) : values[d][f];
				familyCoordinates[4*f+d]=(value-means[d])*scales[d];
				require(Double.isFinite(familyCoordinates[4*f+d]),
					"Normalized family coordinates must be finite before assignment workers are created");
			}
		}
	}

	/** Transform once per query, never once per candidate. */
	public void prepare(final int length, final MagQCWholeGeneAssigner.QueryMetrics metrics, final Query out){
		require(length>0 && metrics!=null && out!=null,
			"Enabled composition cosine needs the exact query length and GC/HH/CAGA measurements");
		out.owner=null;
		out.hasGc=metrics.hasGc;
		out.values[0]=(Math.log(length)-means[0])*scales[0];
		out.values[1]=metrics.hasGc ? (metrics.gc-means[1])*scales[1] : 0;
		out.values[2]=(metrics.hh-means[2])*scales[2];
		out.values[3]=(metrics.caga-means[3])*scales[3];
		for(double value:out.values){require(Double.isFinite(value),"Query composition transform must remain finite");}
		out.owner=this;
	}

	/** Omit GC from both sides when either is unavailable; retain the existing [0,1] similarity contract. */
	public double cosine(final int family, final double[] query25, final double[] reference25,
			final double queryNorm, final double referenceNorm, final Query query){
		require(family>=0 && family<live.length && live[family] && query!=null && query.owner==this,
			"Composition cosine needs a live family and query scratch prepared by this same normalizer");
		if(weight==0){return FamilyTailCascade.combinedCosine(query25,reference25,queryNorm,referenceNorm);}
		assert(query25!=null && reference25!=null && query25.length==25 && reference25.length==25 &&
			Double.isFinite(queryNorm) && queryNorm>=0 && Double.isFinite(referenceNorm) && referenceNorm>=0) :
			"FamilyAssignment.rankCandidate passes the unchanged combined25 vectors and their actual norms";
		double dot=0,q2=queryNorm*queryNorm,r2=referenceNorm*referenceNorm;
		for(int j=0;j<25;j++){dot+=query25[j]*reference25[j];}
		for(int d=0;d<4;d++){
			if(d==1 && (!query.hasGc || !hasGc[family])){continue;}
			final double q=query.values[d],r=familyCoordinates[4*family+d];
			dot+=q*r;q2+=q*q;r2+=r*r;
		}
		require(Double.isFinite(dot) && Double.isFinite(q2) && Double.isFinite(r2),
			"The extended vector dot product and squared norms must be finite");
		if(q2==0 || r2==0){return 0;}
		final double value=dot/(Math.sqrt(q2)*Math.sqrt(r2));
		require(Double.isFinite(value),"The extended cosine must be finite before applying the existing range clamp");
		return Math.max(0,Math.min(1,value));
	}

	/** Actual family-derived normalization values make each experimental arm reproducible. */
	public void appendSummary(final ByteBuilder out){
		appendSummary(out,false);
	}
	/** Product reports require commented metadata; comparison summaries use ordinary key/value rows. */
	public void appendSummary(final ByteBuilder out,final boolean comment){
		require(out!=null,"Composition normalization is written to the existing comparison summary");
		final String prefix=comment ? "#" : "";
		out.append(prefix).append("metriccosineweight").tab().appendSlow(weight).nl();
		out.append(prefix).append("metriccosine_rms25").tab().appendSlow(rms25).nl();
		out.append(prefix).append("metriccosine_live_families").tab().append(liveFamilies).nl();
		for(int d=0;d<4;d++){
			out.append(prefix).append("metriccosine_moment").tab().append(NAMES[d]).tab().append(counts[d]).tab()
				.appendSlow(means[d]).tab().appendSlow(sds[d]).nl();
		}
	}

	/** One instance per assignment worker; allocation is outside the query loop. */
	public static final class Query{
		private final double[] values=new double[4];
		private boolean hasGc;
		private MagQCCompositionCosine owner;
	}

	private static void require(final boolean pass, final String why){
		if(!pass){throw new IllegalArgumentException(why);}
	}
	private static final double EPSILON=1e-12;
	private static final String[] NAMES={"log_length","gc","hh","caga"};
	private final boolean[] live,hasGc;
	private final double[] familyCoordinates;
	private final double[] means=new double[4],sds=new double[4],scales=new double[4];
	private final int[] counts=new int[4];
	private final double weight,rms25;
	private final int liveFamilies;
}

