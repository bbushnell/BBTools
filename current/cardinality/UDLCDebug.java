package cardinality;

import shared.Tools;

/**
 * Debug: 8-bucket UDLL6, print registers and legacy estimate slots.
 *
 * @author Brian Bushnell
 */
public class UDLCDebug {

	/*--------------------------------------------------------------*/
	/*----------------        Static Main          ----------------*/
	/*--------------------------------------------------------------*/

	public static void main(String[] args){
		final int buckets=8;
		final int numInstances=args.length>0 ? Integer.parseInt(args[0]) : 10000;

		// Print averages at checkpoints
		final int[] checkpoints={4, 8, 16, 32, 64, 128, 256};
		System.out.println("=== Averaged over "+numInstances+" instances, 8 buckets ===");
		System.out.println("Card\tFGRA_disabled\tLDLC\tDLC_SBS\tHC");
		for(int card : checkpoints){
			double fgraDisabledSum=0, ldlcSum=0, dlcSbsSum=0, hcSum=0;
			for(int inst=0; inst<numInstances; inst++){
				final UltraDynamicLogLog6 udll=new UltraDynamicLogLog6(buckets, 31, -1, 0);
				long seed=inst*999999937L+card*12345L;
				for(int c=0; c<card; c++){
					seed=Tools.hash64shift(seed);
					udll.hashAndStore(seed);
				}
				fgraDisabledSum+=udll.fgraEstimate();
				final double[] udlc=udll.udlcEstimate();
				ldlcSum+=udlc[0];
				dlcSbsSum+=udlc[1];
				hcSum+=udlc[2];
			}
			System.out.printf("%d\t%.1f\t%.1f\t%.1f\t%.1f%n",
				card, fgraDisabledSum/numInstances, ldlcSum/numInstances, dlcSbsSum/numInstances, hcSum/numInstances);
		}

		// Print detailed single instances
		for(int card : new int[]{16, 32, 64}){
			System.out.printf("%n=== Single instance, card=%d, 8 buckets ===%n", card);
			final UltraDynamicLogLog6 udll=new UltraDynamicLogLog6(buckets, 31, -1, 0);
			long seed=12345L;
			for(int c=0; c<card; c++){
				seed=Tools.hash64shift(seed);
				udll.hashAndStore(seed);
			}
			udll.printRegisters();
			final double[] udlc=udll.udlcEstimate();
			System.out.printf("FGRA_disabled=%.2f  LDLC=%.2f  DLC_SBS=%.2f  HC=%.2f%n",
				udll.fgraEstimate(), udlc[0], udlc[1], udlc[2]);
		}
	}
}
