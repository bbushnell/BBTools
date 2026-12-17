package fun;

import shared.Random;

/**
 * Monte Carlo simulation for analyzing product distribution and placement of
 * random float triples within constrained ranges.
 * Estimates how a Palworld Pal's HP, Attack, and Defense talent rolls rank together
 * by comparing their combined multiplier with random rolls.
 *
 * Performs probabilistic simulations to calculate placement metrics for
 * three-dimensional product spaces, comparing base input values against
 * randomly generated values within the range [1.0, 1.3].
 *
 * @author Brian Bushnell
 */
public class PalSim {
	
	/**
	 * Executes Monte Carlo simulation to analyze product placement statistics.
	 *
	 * If any input exceeds 0.3, scales all three by 0.3 before comparison.
	 *
	 * Takes three float parameters representing multipliers (a0, b0, c0) and
	 * optionally the number of simulations to run. Calculates four different
	 * placement metrics: simulation-based probability, raw product placement,
	 * cubic root placement, and linear placement.
	 *
	 * @param args Command line arguments:
	 * [0] a0 - First multiplier
	 * [1] b0 - Second multiplier
	 * [2] c0 - Third multiplier
	 * [3] sims - Number of simulations (optional, default 1000000)
	 */
	public static void main(String[] args) {
		float a0=Float.parseFloat(args[0]);
		float b0=Float.parseFloat(args[1]);
		float c0=Float.parseFloat(args[2]);
		if(a0>0.3f || b0>0.3f || c0>0.3f) {a0*=0.3f; b0*=0.3f; c0*=0.3f;}
		assert(a0>=0 && a0<=0.3f);
		assert(b0>=0 && b0<=0.3f);
		assert(c0>=0 && c0<=0.3f);
		final long sims=(args.length>3 ? Long.parseLong(args[3]) : 1000000);
		if(sims<1){throw new IllegalArgumentException("Number of simulations must be positive.");}
		final Random randy=shared.Shared.random();
		final float product0=(1+a0)*(1+b0)*(1+c0);
		final float maxProduct=1.3f*1.3f*1.3f;
		
		long betterCount=0;
		for(long i=0; i<sims; i++) {
			final float a=randy.nextFloat()*0.3f+1f;
			final float b=randy.nextFloat()*0.3f+1f;
			final float c=randy.nextFloat()*0.3f+1f;
			final float product=a*b*c;
			betterCount+=(product0>=product ? 1 : 0);
		}
		
		final float ratio=betterCount/(float)sims;
		final float rawPlacement=(product0-1)/(maxProduct-1);
		final double third=1.0/3.0;
		final double rootPlacement=(Math.pow(product0, third)-1)/(Math.pow(maxProduct, third)-1);
		final double linearPlacement=(a0+b0+c0)/(0.9);

		System.out.println("sim:\t"+String.format("%.3f%%", ratio*100));
		System.out.println("raw:\t"+String.format("%.3f%%", rawPlacement*100));
		System.out.println("root:\t"+String.format("%.3f%%", rootPlacement*100));
		System.out.println("linear:\t"+String.format("%.3f%%", linearPlacement*100));
	}
	
}
