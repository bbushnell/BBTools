package cardinality;

import shared.Tools;

/**
 * Stress-tests UltraDynamicLogLog6 legacy estimates at cardinality=8000
 * across 1000 instances, reporting LDLC, DLC_SBS, LCMin, and the old EXP10 formula.
 *
 * @author Brian Bushnell
 */
public class TestEXP10 {

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	public static void main(String[] args){
		final int buckets=2048;
		final int numInstances=args.length>0 ? Integer.parseInt(args[0]) : 1000;
		final int testCard=args.length>1 ? Integer.parseInt(args[1]) : 8000;

		double ldlcSum=0, dlcSbsSum=0, lcMinSum=0;
		int count=0;

		for(int inst=0; inst<numInstances; inst++){
			final UltraDynamicLogLog6 udll=new UltraDynamicLogLog6(buckets, 31, -1, 0);
			long seed=inst*12345678901L+42;
			for(int card=1; card<=testCard; card++){
				seed=Tools.hash64shift(seed);
				udll.hashAndStore(seed);
			}
			final double[] udlc=udll.udlcEstimate();
			ldlcSum+=udlc[0];
			dlcSbsSum+=udlc[1];
			lcMinSum+=udlc[3];
			count++;
		}

		System.out.printf("After %d instances at card=%d:%n", count, testCard);
		System.out.printf("Avg LDLC = %.2f%n", ldlcSum/count);
		System.out.printf("Avg DLC_SBS = %.2f%n", dlcSbsSum/count);
		System.out.printf("Avg LCMin = %.2f%n", lcMinSum/count);
		System.out.printf("Ratio LDLC/DLC_SBS = %.4f%n", (ldlcSum/count)/(dlcSbsSum/count));

		// The legacy EXP10 blend is not returned by udlcEstimate(); report it separately.
		final double ldlc=ldlcSum/count;
		final double dlcSbs=dlcSbsSum/count;
		double legacyExp10=ldlc;
		if(dlcSbs>0 && ldlc>0){
			final double ratio=ldlc/dlcSbs;
			final double shrinkage=Math.min(2.0, Math.max(0.5, 2.0/ratio));
			legacyExp10=ldlc*Math.pow(shrinkage, 0.3);
			System.out.printf("Shrinkage factor = %.4f, legacy EXP10 result = %.2f%n", shrinkage, legacyExp10);
		}
	}

}
