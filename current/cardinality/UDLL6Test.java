package cardinality;

/**
 * Print UDLL6 converted register distributions at card=16384, 512 buckets.
 *
 * @author Brian Bushnell
 */
public class UDLL6Test {

	/*--------------------------------------------------------------*/
	/*----------------        Static Main          ----------------*/
	/*--------------------------------------------------------------*/

	public static void main(String[] args){
		final int buckets=512;
		final int k=31;
		final long seed=12345L;

		CardinalityTracker.clampToAdded=false;
		//TRACE removed in UDLL6 rewrite
		final UltraDynamicLogLog6 udll=new UltraDynamicLogLog6(buckets, k, seed, 0);

		for(long i=1; i<=16384; i++){
			udll.add(i);
		}
		udll.lastCardinality=-1;

		System.out.println("UDLL6 mz="+udll.getMinZeros());
		System.out.println("UDLL6 fgra_disabled="+udll.fgraEstimate());
		System.out.println("ULLc comparison unavailable: no ULLc estimator is wired in this driver.");

		// Convert every relative register to absolute Ertl format
		final int p=Integer.numberOfTrailingZeros(buckets); // log2(buckets)
		final int regOffset=4*(udll.getMinZeros()+p-1-2);
		int nonZero=0;
		for(int b=0; b<buckets; b++){
			final int ur=udll.getRegister(b)&0x3F;
			final int urAbs=(ur==0) ? 0 : Math.min(ur+regOffset, 255);
			if(urAbs>0){nonZero++;}
			if(b<10){
				System.out.printf("  bucket=%d  udll6_rel=%d  udll6_abs=%d%n", b, ur, urAbs);
			}
		}
		System.out.println("Nonzero converted UDLL6 buckets: "+nonZero+"/"+buckets);
	}
}
