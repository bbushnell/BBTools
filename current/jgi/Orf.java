package jgi;

import java.util.Arrays;

import shared.Tools;
import structures.CoverageArray;

/**
 * Represents an Open Reading Frame (ORF) with coverage analysis capabilities.
 * Stores a named inclusive coordinate interval with mutable coverage metrics
 * and provides comparison functionality for sorting ORFs. Coverage accessors
 * read the current public fields.
 *
 * @author Brian Bushnell
 * @date May 13, 2013
 */
public class Orf implements Comparable<Orf>{

	/**
	 * Constructs an ORF with name, coordinates, and strand.
	 * The assertion permits {@code stop>start} and the special pair {@code 0,0}.
	 * @param name_ ORF identifier
	 * @param start_ Start position
	 * @param stop_ Inclusive stop position
	 * @param strand_ Strand orientation
	 */
	public Orf(String name_, int start_, int stop_, byte strand_){
		name=name_;
		start=start_;
		stop=stop_;
		strand=strand_;
		assert(stop>start || (start==0 && stop==0));
	}

	@Override
	public String toString(){return name+"\t"+start+"\t"+stop+"\t"+strand;}

	/** Returns ORF length in bases (stop - start + 1).
	 * Uses inclusive int arithmetic without coordinate validation or an overflow guard.
	 * @return Current interval length */
	public int length(){return stop-start+1;}

	/** Calculates average coverage depth across the ORF.
	 * Returns the current {@code baseDepth/(double)length()} or 0 for nonpositive length.
	 * @return Current average base depth */
	public double avgCoverage(){
		int len=length();
		return len<=0 ? 0 : baseDepth/(double)len;
	}

	/** Fraction of bases with coverage {@code > 1} across the ORF when the
	 * count was populated by {@link #readCoverageArray(CoverageArray)}.
	 * Uses the current {@code baseCoverage/(double)length()} or 0 for nonpositive length.
	 * @return Current fraction of covered bases */
	public double fractionCovered(){
		int len=length();
		return len<=0 ? 0 : baseCoverage/(double)len;
	}

	/**
	 * Reads coverage from a CoverageArray, sampling inclusive indices
	 * {@code start..stop} into a new array and populating depth statistics.
	 * A computed length below 1 or null CoverageArray returns null before changing metrics.
	 * Valid calls reset baseCoverage, baseDepth, minDepth, maxDepth, medianDepth,
	 * and stdevDepth. The method leaves readDepth as supplied by the caller.
	 * Counts bases with coverage {@code > 1} toward coverage/depth. Only those
	 * bases contribute to baseCoverage, baseDepth, minDepth, and maxDepth.
	 * If baseDepth is positive, the array is sorted and medianDepth takes the upper
	 * middle value for even lengths; stdevDepth uses all sampled values.
	 * Otherwise medianDepth and stdevDepth remain 0, minDepth remains
	 * Integer.MAX_VALUE, and maxDepth remains 0.
	 * @param ca Coverage array source
	 * @return Coverage values, sorted only when baseDepth is positive, or null if invalid
	 */
	public int[] readCoverageArray(CoverageArray ca){
		final int len=length();
		if(len<1 || ca==null){return null;}
		final int[] array=new int[len];

		baseCoverage=0;
		baseDepth=0;
		minDepth=Integer.MAX_VALUE;
		maxDepth=0;
		medianDepth=0;
		stdevDepth=0;

		for(int i=start, j=0; i<=stop; i++, j++){
			int cov=ca.get(i);
			array[j]=cov;
			if(cov>1){
				baseCoverage++;
				baseDepth+=cov;
				minDepth=Tools.min(minDepth, cov);
				maxDepth=Tools.max(maxDepth, cov);
			}
		}
		if(baseDepth>0){
			Arrays.sort(array);
			medianDepth=array[array.length/2];
			stdevDepth=Tools.standardDeviation(array);
		}
		return array;
	}

	/**
	 * Compares ORFs for sorting by name, then by start position, stop position, and strand.
	 * Uses reverse ordering for positions (higher positions first) when the
	 * subtraction fits in an int.
	 * Returns the first nonzero result from {@code name.compareTo(o.name)},
	 * then {@code o.start-start}, {@code o.stop-stop}, and {@code o.strand-strand}.
	 * Requires non-null names; coordinate subtraction can overflow.
	 * @param o The other ORF to compare to
	 * @return Negative, zero, or positive for less than, equal to, or greater than
	 */
	@Override
	public int compareTo(Orf o){
		int x=name.compareTo(o.name);
		if(x!=0){return x;}
		x=o.start-start;
		if(x!=0){return x;}
		x=o.stop-stop;
		if(x!=0){return x;}
		return o.strand-strand;
	}

	/**
	 * Tests equality with Orf instances and subclasses through compareTo.
	 * @param o Other object
	 * @return true if o is an Orf with the same comparison fields, false otherwise
	 */
	@Override
	public boolean equals(Object o){return o instanceof Orf && equals((Orf)o);}
	/**
	 * Tests equality by delegating to compareTo (all comparison fields equal)
	 * for a nonnull ORF.
	 * @param o Other ORF
	 * @return true if o is non-null and has the same comparison fields, false otherwise
	 */
	public boolean equals(Orf o){return o!=null && compareTo(o)==0;}

	/** Returns a hash mixed from the name, start, stop, and strand fields. */
	@Override
	public int hashCode(){return Integer.rotateLeft(name.hashCode(), 16)^(start<<8)^(stop)^strand;}

	public String name;
	public int start;
	public int stop;
	public byte strand;

	public long baseCoverage;
	public long readDepth=0;
	public long baseDepth=0;
	public long minDepth=0;
	public long maxDepth=0;
	public long medianDepth=0;
	public double stdevDepth=0;
}
