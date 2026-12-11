package prot;

import java.util.Arrays;

/** Pre-alignment features shared by the candidate model comparison and live scoring. */
public final class MagQCRejectVariantFeatures{
	public enum Layout{
		A12_ABS(false,false,false,12), A12_SIGNED(false,true,false,12),
		A13_ABS(true,false,false,13), A13_SIGNED(true,true,false,13),
		B17_ABS(false,false,true,17), B17_SIGNED(false,true,true,17),
		B18_ABS(true,false,true,18), B18_SIGNED(true,true,true,18),
		C24(false,false,false,24), C17(false,false,false,17);

		Layout(boolean size_,boolean signed_,boolean shortlist_,int width_){
			size=size_;signed=signed_;shortlist=shortlist_;width=width_;
		}
		public final int width;
		final boolean size,signed,shortlist;
	}

	public static final class Family{
		/** Means and SDs in length, GC, CAGA, HH order. NaN denotes missing statistics. */
		public Family(double lm,double ls,double gm,double gs,double cm,double cs,double hm,double hs,long members){
			mean=new double[]{lm,gm,cm,hm};sd=new double[]{ls,gs,cs,hs};
			for(int i=0;i<mean.length;i++){
				require(Double.isNaN(mean[i]) && Double.isNaN(sd[i]) ||
					Double.isFinite(mean[i]) && Double.isFinite(sd[i]) && sd[i]>=0 && mean[i]>=0 &&
					(i==0 || mean[i]<=1),"Invalid measured candidate family statistics");
				meanFeature[i]=Double.isNaN(mean[i]) ? -1 : i==0 ? scaled(lm,256) : (float)mean[i];
				sdFeature[i]=Double.isNaN(sd[i]) ? -1 : scaled(sd[i],i==0 ? 32 : 0.05);
			}
			require(members>=0,"Family size must be nonnegative");
			sizeFeature=(float)Math.min(1,Math.log1p(members)/Math.log1p(1_000_000));
		}
		final double[] mean,sd;
		final float[] meanFeature=new float[4],sdFeature=new float[4];
		final float sizeFeature;
	}

	public static void fill(Layout layout,float[] out,Family family,int length,double gc,double caga,double hh,
			int rank,double hits,double top,double cosine,double pivot){
		if(layout==Layout.C17 || layout==Layout.C24){
			MagQCCandidateRejector.features(out,hits,top,cosine,rank,pivot,length,
				z(family,0,length),z(family,1,gc),z(family,3,hh),z(family,2,caga));
			if(layout==Layout.C24){
				// C020 has equal score/pivot fields and six disabled diagonal features.
				System.arraycopy(out,5,out,12,12);
				out[5]=out[4];
				Arrays.fill(out,6,12,0);
			}
			return;
		}
		metric(out,0,family,length,layout.signed,64);
		metric(out,1,family,gc,layout.signed,0.05);
		metric(out,2,family,caga,layout.signed,0.05);
		metric(out,3,family,hh,layout.signed,0.05);
		int tail=12;
		if(layout.size){out[tail++]=family.sizeFeature;}
		if(layout.shortlist){
			out[tail++]=scaled(hits,32);
			out[tail++]=(float)(hits/Math.max(1e-12,hits+top));
			out[tail++]=(float)(0.5+0.5*Math.max(-1,Math.min(1,cosine)));
			out[tail++]=scaled(rank,8);
			out[tail]=signed(pivot,1);
		}
	}

	private static void metric(float[] out,int metric,Family family,double query,boolean signed,double scale){
		final int start=metric*3;
		out[start]=family.meanFeature[metric];
		out[start+1]=family.sdFeature[metric];
		final double delta=query-family.mean[metric];
		out[start+2]=Double.isNaN(delta) ? -1 : signed ? signed(delta,scale) : scaled(Math.abs(delta),scale);
	}

	private static float scaled(double x,double scale){return (float)(x/(x+scale));}
	private static float signed(double x,double scale){return (float)(0.5+0.5*x/(Math.abs(x)+scale));}
	private static double z(Family family,int index,double query){
		return MagQCCandidateRejector.standardized(query,family.mean[index],family.sd[index]);
	}
	private static void require(boolean ok,String message){if(!ok){throw new IllegalArgumentException(message);}}
}
