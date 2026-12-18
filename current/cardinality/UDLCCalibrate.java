package cardinality;

import shared.Tools;

/**
 * UDLL6 calibration: outputs raw LDLC, DLC_SBS, and HC estimates at every checkpoint.
 * Blending and normalization are done outside this driver.
 *
 * @author Brian Bushnell
 */
public class UDLCCalibrate {

	/*--------------------------------------------------------------*/
	/*----------------        Static Main          ----------------*/
	/*--------------------------------------------------------------*/

	public static void main(String[] args){
		int buckets=2048;
		int numDDLs=4000;
		for(String arg : args){
			final String[] ab=arg.split("=");
			if(ab[0].equals("buckets")){buckets=Integer.parseInt(ab[1]);}
			else if(ab[0].equals("ddls")){numDDLs=Integer.parseInt(ab[1]);}
		}
		final int maxCard=buckets*256;

		// Build checkpoint array
		int nc=0;
		for(int c=1; c<=maxCard; c=(int)(c*1.01)+1){nc++;}
		final int[] checks=new int[nc];
		int ci=0;
		for(int c=1; c<=maxCard; c=(int)(c*1.01)+1){checks[ci++]=c;}

		// Accumulators
		final double[] fgraDisabledSum=new double[nc];
		final double[] ldlcSum=new double[nc], dlcSbsSum=new double[nc], hcSum=new double[nc];
		final double[] fgraDisabledAbsSum=new double[nc];
		final double[] ldlcAbsSum=new double[nc];

		for(int inst=0; inst<numDDLs; inst++){
			final UltraDynamicLogLog6 udll=new UltraDynamicLogLog6(buckets, 31, -1, 0);
			long seed=inst*999999937L+42;
			int nextCheck=0;
			for(int card=1; card<=maxCard && nextCheck<nc; card++){
				seed=Tools.hash64shift(seed);
				udll.hashAndStore(seed);
				if(card==checks[nextCheck]){
					final double fgraDisabled=udll.fgraEstimate();
					final double[] layers=udll.udlcEstimate();
					fgraDisabledSum[nextCheck]+=fgraDisabled;
					fgraDisabledAbsSum[nextCheck]+=Math.abs(fgraDisabled-card)/(double)card;
					ldlcSum[nextCheck]+=layers[0];
					ldlcAbsSum[nextCheck]+=Math.abs(layers[0]-card)/(double)card;
					dlcSbsSum[nextCheck]+=layers[1];
					hcSum[nextCheck]+=layers[2];
					nextCheck++;
				}
			}
		}

		System.out.println("TrueCard\tFGRA_disabled\tLDLC\tDLC_SBS\tHC\tFGRA_disabled_abs\tLDLC_abs");
		for(int i=0; i<nc; i++){
			System.out.printf("%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.6f\t%.6f%n",
				checks[i],
				fgraDisabledSum[i]/numDDLs,
				ldlcSum[i]/numDDLs,
				dlcSbsSum[i]/numDDLs,
				hcSum[i]/numDDLs,
				fgraDisabledAbsSum[i]/numDDLs,
				ldlcAbsSum[i]/numDDLs);
		}
	}
}
