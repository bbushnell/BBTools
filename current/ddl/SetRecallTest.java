package ddl;

import java.util.Arrays;

import map.IntHashSet;
import shared.Timer;

/**
 * Perfect-recall test for IntHashSet (Brian's method): feed it X values from a seeded RNG, then
 * RESET the seed, regenerate the same X values, and assert every one is still retrievable.
 *
 * Two regimes, because the real workload does both:
 *   A) FRESH sets of growing size (like the per-kmer genus sets: 1 .. thousands of members).
 *   B) ONE set, reused across many rounds via clear() (like `promoted` in DDLBlacklistMaker, which
 *      is a single IntHashSet cleared once per kmer per rank -- tens of millions of clear() calls).
 * Regime B is the one that has never been validated, and IntHashSet's `invalid` sentinel is a
 * RANDOM NEGATIVE int per instance with a resetInvalid() rehash path, so reuse is worth proving.
 *
 * Duplicates are expected from an RNG, so the invariant is not size==X; it is:
 *   every generated value is contained, AND size == number of DISTINCT generated values.
 *
 * Usage: java ddl.SetRecallTest [rounds] [maxSetSize]
 *
 * @author Noire
 * @date July 14, 2026
 */
public class SetRecallTest {

	public static void main(String[] args){
		final int rounds=(args.length>0 ? Integer.parseInt(args[0]) : 200000);
		final int maxSize=(args.length>1 ? Integer.parseInt(args[1]) : 6000);
		if(rounds<0 || maxSize<1){throw new IllegalArgumentException("Expected nonnegative rounds and a positive maximum set size");}
		Timer t=new Timer();

		long badFresh=0, badReused=0, badSizeFresh=0, badSizeReused=0;
		final IntHashSet reused=new IntHashSet(256);//Regime B: the SAME set, cleared every round
		int[] values=new int[0];

		for(int r=0; r<rounds; r++){
			final int n=1+(int)(mix(r)%maxSize);
			final long seed=0x5DEECE66DL^r;
			if(values.length<n){values=new int[n];}

			//Regime A: a fresh set, like a per-kmer genus set
			final IntHashSet fresh=new IntHashSet(4);
			long rng=seed;
			for(int i=0; i<n; i++){rng=next(rng); fresh.add(val(rng));}

			//Regime B: the reused set, like `promoted`
			reused.clear();
			rng=seed;
			for(int i=0; i<n; i++){rng=next(rng); reused.add(val(rng));}

			//Reset the RNG and demand perfect recall of every value we fed in
			rng=seed;
			for(int i=0; i<n; i++){
				rng=next(rng);
				final int v=values[i]=val(rng);
				if(!fresh.contains(v)){badFresh++;}
				if(!reused.contains(v)){badReused++;}
			}

			//Distinct-count invariant: size must equal the number of distinct values generated
			// Sort the generated values to check the distinct count independently of IntHashSet.
			final int distinct=countDistinct(values, n);
			if(fresh.size()!=distinct){badSizeFresh++;}
			if(reused.size()!=distinct){badSizeReused++;}

			if(r>0 && r%50000==0){System.err.println("  round "+r+"...");}
		}

		t.stop();
		System.err.println("\n=== IntHashSet recall over "+rounds+" rounds (sets up to "+maxSize+") ===");
		System.err.println("  fresh  set: missing values="+badFresh+"  wrong size="+badSizeFresh);
		System.err.println("  reused set: missing values="+badReused+"  wrong size="+badSizeReused);
		final boolean clean=(badFresh+badReused+badSizeFresh+badSizeReused)==0;
		System.err.println(clean ? "  VERDICT: CLEAN" : "  VERDICT: *** CORRUPTION ***");
		System.err.println("Time: \t"+t);
		if(!clean){throw new IllegalStateException("IntHashSet recall verification failed");}
	}

	/** Sorts the used prefix and counts transitions between distinct values. */
	static int countDistinct(int[] values, int length){
		Arrays.sort(values, 0, length);
		int count=0;
		for(int i=0; i<length; i++){
			if(i==0 || values[i]!=values[i-1]){count++;}
		}
		return count;
	}

	/** Positive values, wide range, so duplicates are possible but not dominant. */
	private static int val(long rng){return 1+(int)((rng>>>17)&0x7FFFFFF);}
	private static long next(long rng){return rng*0x5DEECE66DL+0xBL;}
	private static long mix(long x){x^=x>>>33; x*=0xff51afd7ed558ccdL; x^=x>>>33; return x&0x7FFFFFFF;}
}
