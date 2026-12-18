package cardinality;

import shared.Tools;

/**
 * Quick test: UDLL6 legacy estimates at various cardinalities.
 * Prints LDLC, DLC_SBS, HC, LCMin, and the disabled FGRA slot for each checkpoint.
 *
 * @author Brian Bushnell
 */
public class UDLCTest {

	/*--------------------------------------------------------------*/
	/*----------------        Static Main          ----------------*/
	/*--------------------------------------------------------------*/

	public static void main(String[] args){
		final int buckets=2048;
		final int numInstances=args.length>0 ? Integer.parseInt(args[0]) : 1000;
		final int maxCard=args.length>1 ? Integer.parseInt(args[1]) : buckets*16; // 32768, well past the blend zone

		System.out.println("TrueCard\tFGRA_disabled\tLDLC\tDLC_SBS\tHC\tLCMin\tFGRA_disabled_err\tLDLC_err\tLCMin_err");

		// Checkpoints at ~10% intervals
		final double[] fgraDisabledSum=new double[maxCard+1];
		final double[] ldlcSum=new double[maxCard+1];
		final double[] dlcSbsSum=new double[maxCard+1];
		final double[] hcSum=new double[maxCard+1];
		final double[] lcMinSum=new double[maxCard+1];
		final int[] counts=new int[maxCard+1];

		for(int inst=0; inst<numInstances; inst++){
			final UltraDynamicLogLog6 udll=new UltraDynamicLogLog6(buckets, 31, -1, 0);
			long seed=inst*12345678901L+42;
			for(int card=1; card<=maxCard; card++){
				seed=Tools.hash64shift(seed);
				udll.hashAndStore(seed);
				// Report at checkpoints
				if(card==1 || card==2 || card==5 || card==10 || card==20 || card==50 ||
				   card==100 || card==200 || card==500 || card==1000 || card==2000 ||
				   card==4000 || card==8000 || card==16000 || card==maxCard){
					final double fgraDisabled=udll.fgraEstimate();
					final double[] udlc=udll.udlcEstimate();
					fgraDisabledSum[card]+=fgraDisabled;
					ldlcSum[card]+=udlc[0];
					dlcSbsSum[card]+=udlc[1];
					hcSum[card]+=udlc[2];
					lcMinSum[card]+=udlc[3];
					counts[card]++;
				}
			}
		}

		// Print averages
		for(int card=1; card<=maxCard; card++){
			if(counts[card]==0){continue;}
			final double n=counts[card];
			final double fgraDisabled=fgraDisabledSum[card]/n;
			final double ldlc=ldlcSum[card]/n;
			final double dlcSbs=dlcSbsSum[card]/n;
			final double hc=hcSum[card]/n;
			final double lcMin=lcMinSum[card]/n;
			final double fgraDisabledErr=Math.abs(fgraDisabled-card)/card;
			final double ldlcErr=Math.abs(ldlc-card)/card;
			final double lcMinErr=Math.abs(lcMin-card)/card;
			System.out.printf("%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%.5f\t%.5f\t%.5f%n",
				card, fgraDisabled, ldlc, dlcSbs, hc, lcMin, fgraDisabledErr, ldlcErr, lcMinErr);
		}
	}
}
