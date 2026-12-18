package cardinality;

import shared.Tools;

/**
 * Dense UDLL6 test: 1% checkpoints from 8B to 16B (16384-32768 at 2048 buckets).
 * Prints per-checkpoint signed error for the legacy LDLC, DLC_SBS, and HC slots.
 *
 * @author Brian Bushnell
 */
public class UDLCDense {

	/*--------------------------------------------------------------*/
	/*----------------        Static Main          ----------------*/
	/*--------------------------------------------------------------*/

	public static void main(String[] args){
		final int buckets=args.length>0 ? Integer.parseInt(args[0]) : 2048;
		final int numInstances=args.length>1 ? Integer.parseInt(args[1]) : 2000;
		final int startCard=buckets*8;   // 16384
		final int endCard=buckets*16;    // 32768

		// Dense checkpoints: ~1% increments
		int numChecks=0;
		for(int card=startCard; card<=endCard; card=(int)(card*1.01)+1){numChecks++;}
		final int[] checkpoints=new int[numChecks];
		int ci=0;
		for(int card=startCard; card<=endCard; card=(int)(card*1.01)+1){checkpoints[ci++]=card;}

		// Accumulators
		final double[] fgraDisabledErr=new double[numChecks];
		final double[] ldlcErr=new double[numChecks];
		final double[] dlcSbsErr=new double[numChecks];
		final double[] hcErr=new double[numChecks];
		final double[] fgraDisabledAbs=new double[numChecks];
		final double[] ldlcAbs=new double[numChecks];
		final double[] dlcSbsAbs=new double[numChecks];
		final double[] hcAbs=new double[numChecks];

		for(int inst=0; inst<numInstances; inst++){
			final UltraDynamicLogLog6 udll=new UltraDynamicLogLog6(buckets, 31, -1, 0);
			long seed=inst*999999937L+42;
			int nextCheck=0;
			for(int card=1; card<=endCard && nextCheck<numChecks; card++){
				seed=Tools.hash64shift(seed);
				udll.hashAndStore(seed);
				if(card==checkpoints[nextCheck]){
					final double fgraDisabled=udll.fgraEstimate();
					final double[] udlc=udll.udlcEstimate();
					final double ldlc=udlc[0], dlcSbs=udlc[1], hc=udlc[2];
					fgraDisabledErr[nextCheck]+=(fgraDisabled-card)/card;
					ldlcErr[nextCheck]+=(ldlc-card)/card;
					if(dlcSbs>0){dlcSbsErr[nextCheck]+=(dlcSbs-card)/card;}
					if(hc>0){hcErr[nextCheck]+=(hc-card)/card;}
					fgraDisabledAbs[nextCheck]+=Math.abs(fgraDisabled-card)/card;
					ldlcAbs[nextCheck]+=Math.abs(ldlc-card)/card;
					if(dlcSbs>0){dlcSbsAbs[nextCheck]+=Math.abs(dlcSbs-card)/card;}
					if(hc>0){hcAbs[nextCheck]+=Math.abs(hc-card)/card;}
					nextCheck++;
				}
			}
		}

		// Print header and data
		System.out.println("TrueCard\tFGRA_disabled_signed\tLDLC_signed\tDLC_SBS_signed\tHC_signed\tFGRA_disabled_abs\tLDLC_abs\tDLC_SBS_abs\tHC_abs");
		for(int i=0; i<numChecks; i++){
			System.out.printf("%d\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f%n",
				checkpoints[i],
				fgraDisabledErr[i]/numInstances, ldlcErr[i]/numInstances,
				dlcSbsErr[i]/numInstances, hcErr[i]/numInstances,
				fgraDisabledAbs[i]/numInstances, ldlcAbs[i]/numInstances,
				dlcSbsAbs[i]/numInstances, hcAbs[i]/numInstances);
		}
	}
}
