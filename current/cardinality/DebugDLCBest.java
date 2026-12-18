package cardinality;

import rand.FastRandomXoshiro;

/**
 * Debug tool: creates one DLL2 with io=t, adds elements to ~600K,
 * then prints full NLZ state and DLCBest calculation step by step.
 *
 * @author Eru, Chloe
 */
public class DebugDLCBest{

	/*--------------------------------------------------------------*/
	/*----------------        Main Method          ----------------*/
	/*--------------------------------------------------------------*/

	public static void main(String[] args){
		long targetCard=600000;
		for(String arg : args){
			final String[] s=arg.split("=", 2);
			if(s.length!=2 || !s[0].equals("card")){
				throw new IllegalArgumentException("Expected card=<positive input count>: "+arg);
			}
			targetCard=Long.parseLong(s[1]);
		}
		if(targetCard<=0){throw new IllegalArgumentException("card must be positive: "+targetCard);}

		DynamicLogLog2.IGNORE_OVERFLOW=true;
		final DynamicLogLog2 dll=new DynamicLogLog2(2048, 31, 42, 0);
		final FastRandomXoshiro rng=new FastRandomXoshiro(42);
		for(long i=0; i<targetCard; i++){
			dll.add(rng.nextLong());
		}

		// Force summarize to populate nlzCounts
		dll.rawEstimates();
		final int[] nlz=dll.nlzCounts;

		final int empties=nlz[0];
		int total=empties;
		int lowestActive=-1;
		int highestActive=-1;
		for(int k=0; k+1<nlz.length; k++){
			if(nlz[k+1]>0){
				total+=nlz[k+1];
				if(lowestActive<0){lowestActive=k;}
				highestActive=k;
			}
		}
		if(lowestActive<0){throw new IllegalStateException("No active register tiers after "+targetCard+" inputs");}

		System.out.println("=== DLL2 Debug at trueCard="+targetCard+" ===");
		System.out.println("B=2048, IGNORE_OVERFLOW="+DynamicLogLog2.IGNORE_OVERFLOW);
		System.out.println();

		// Print NLZ histogram
		System.out.println("Empties (nlz[0]): "+empties);
		for(int k=lowestActive; k<=highestActive; k++){
			if(nlz[k+1]>0){
				System.out.println("  absNlz="+k+": "+nlz[k+1]+" buckets");
			}
		}
		System.out.println("Total buckets: "+total);
		System.out.println("Lowest active tier (=minZeros): "+lowestActive);
		System.out.println("Highest active tier: "+highestActive);
		System.out.println();

		// Now trace DLCBest calculation
		final int B=2048;
		final int V=empties;
		final double target=B*0.25; // =512
		System.out.println("DLCBest target V_k = "+target);
		System.out.println();

		final int startTier=lowestActive;
		int vk=V;
		int bestTier=startTier;
		double bestDist=Math.abs(vk-target);

		System.out.println("Tier-by-tier V_k and occupancy:");
		System.out.printf("  tier=%d: V_k=%d, occ=%d, dist=%.1f%n", startTier, vk, B-vk, bestDist);

		final int[] vks=new int[66];
		vks[startTier]=vk;
		for(int tier=startTier+1; tier<=highestActive+1 && tier<66; tier++){
			if(tier<nlz.length){vk+=nlz[tier];} // nlz[tier] = buckets at absNlz=tier-1
			vks[tier]=vk;
			final double dist=Math.abs(vk-target);
			String marker="";
			if(dist<bestDist && vk>=1 && vk<B){
				bestDist=dist;
				bestTier=tier;
				marker=" <-- new best";
			}
			System.out.printf("  tier=%d: V_k=%d, occ=%d, dist=%.1f%s%n",
				tier, vk, B-vk, dist, marker);
			if(vk>=B){break;}
		}

		System.out.println();
		System.out.println("Selected bestTier="+bestTier+", V_k="+vks[bestTier]+", occ="+(B-vks[bestTier]));

		// Now show what dlcFromVk does
		final int bestVk=vks[bestTier];
		final double rawEst=(1L<<bestTier)*(double)B*Math.log((double)B/Math.max(bestVk, 0.5));
		System.out.println();
		System.out.println("Raw LC estimate: 2^"+bestTier+" * "+B+" * ln("+B+"/"+bestVk+") = "+rawEst);
		System.out.println("Signed error (raw): "+(rawEst-targetCard)/(double)targetCard);

		// Now check correction
		final int nativeRelTiers=3;
		final int topStoredTier=startTier+nativeRelTiers-1;
		System.out.println();
		System.out.println("nativeRelTiers="+nativeRelTiers);
		System.out.println("topStoredTier = startTier+2 = "+topStoredTier);
		System.out.println("bestTier="+bestTier+" == topStoredTier? "+(bestTier==topStoredTier));

		// The correction check in dlcFromVk:
		// cfTier = topStoredTier (only correct when tier == topStoredTier)
		// if(tier < overflowTier) return raw  --> tier < topStoredTier means NO correction
		// So correction fires when tier >= topStoredTier, i.e., tier == topStoredTier
		final boolean wouldCorrect=(bestTier>=topStoredTier);
		System.out.println("Would correction fire? "+wouldCorrect);

		if(wouldCorrect){
			final double x=Math.log((double)B/bestVk)/Math.log(2);
			final double err=CorrectionFactor.dlcTierSignedErr(x, CorrectionFactor.DLC_TIER_ERR_DLL2);
			final double cf=1.0/(1.0+err);
			final double corrected=rawEst*cf;
			final int occ=B-bestVk;
			System.out.println("x = log2(B/V_k) = "+x);
			System.out.println("Polynomial signed err = "+err);
			System.out.println("CF = 1/(1+err) = "+cf);
			System.out.println("Corrected estimate = "+corrected);
			System.out.println("Corrected signed error = "+(corrected-targetCard)/(double)targetCard);
			System.out.println("Occupancy = "+occ+", min occ threshold = "+(int)(B*0.70));
			System.out.println("Passes occ guard? "+(occ>=B*0.70));
		}

		// Also show what CardStats actually computes
		System.out.println();
		System.out.println("=== Actual CardStats output ===");
		dll.rawEstimates();
		// DLCBest is at index 13 in the legacy array
		final CardStats s=new CardStats(null, nlz, 0, 0, 0, 0,
			B, 0, targetCard, null, 2048, 0,
			3, CorrectionFactor.DLC_TIER_ERR_DLL2);
		System.out.println("dlcBestF = "+s.dlcBest());
		System.out.println("dlcBest signed err = "+(s.dlcBest()-targetCard)/(double)targetCard);
		System.out.println("lcMinF = "+s.lcMin());
		System.out.println("dlcRawF = "+s.dlcRaw());
	}
}
