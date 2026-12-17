package jgi;

import java.util.ArrayList;
import shared.Random;

import barcode.CountBarcodes;
import dna.AminoAcid;
import shared.Shared;
import shared.Timer;
import shared.Tools;

/**
 * Estimates a lower bound on the number of DNA barcodes with the specified
 * hamming-distance constraint.
 * Uses a greedy algorithm to select barcodes from all possible k-mer sequences,
 * ensuring each selected barcode differs from all others by at least the minimum
 * hamming distance. Includes both deterministic and randomized search strategies.
 * Runs the deterministic scan once, then keeps the best result across that scan
 * and any requested randomized trials.
 *
 * @author Brian Bushnell
 * @date Jul 10, 2014
 */
public class GreedyBarCodeFinder{
	/** Parses arguments, runs the search, and reports the best lower bound found. */
	public static void main(String[] args){
		Timer t=new Timer();

		GreedyBarCodeFinder finder=new GreedyBarCodeFinder(args);
		int best=finder.find(finder.rounds);

		t.stop();
		System.err.println("There are at least "+best+" codes of length "+finder.k+" with mutual hamming distance at least "+finder.hdist);
		System.err.println("Time: \t"+t);
	}

	/**
	 * Parses k and hdist from the first two arguments, with rounds defaulting
	 * to 20 when the third argument is absent. Valid k values are 1..15.
	 */
	public GreedyBarCodeFinder(String[] args){
		k=Integer.parseInt(args[0]);
		hdist=Integer.parseInt(args[1]);
		rounds=(args.length>2 ? Integer.parseInt(args[2]) : 20);
		validateK(k);
	}

	/**
	 * Runs the deterministic scan and any positive-round randomized trials.
	 * Zero or negative rounds add no randomized trials.
	 *
	 * @param rounds randomized trial count
	 * @return largest accepted-barcode count observed
	 */
	public int find(int rounds){
		ArrayList<String> list=new ArrayList<String>(1024);
		final int space=1<<(2*k);

		int[] set=new int[(int)space];

		int best=mainOld(k, hdist, list);
		for(int i=0; i<rounds; i++){best=Tools.max(best, test(k, hdist, set, list, null));}
		return best;
	}

	/**
	 * Greedily scans k-mers from 0 to the exclusive {@code 1L << (2*k)} bound.
	 * Caller lists are cleared and populated; a null list is allocated locally.
	 *
	 * @param k barcode length from 1..15
	 * @param list optional accepted-barcode destination
	 * @return accepted-barcode count
	 */
	static int mainOld(int k, int hdist, ArrayList<String> list){
		validateK(k);
		final long space=1L<<(2*k);
		if(list==null){list=new ArrayList<String>(1024);}else{list.clear();}

		for(long kmer=0; kmer<space; kmer++){
			String s=AminoAcid.kmerToString(kmer, k);
			int dist=CountBarcodes.calcHdist(s, list);
			if(dist>=hdist){list.add(s);}
		}

		return list.size();
	}

	/**
	 * Allocates a local scratch for shuffle, leaving caller scratch unchanged. When
	 * caller scratch is nonnull, the wrapper ignores its length and allocates space for every k-mer.
	 *
	 * @param k barcode length from 1..15
	 * @param set null/non-null flag for helper scratch allocation
	 * @param list optional accepted-barcode destination
	 * @return accepted-barcode count
	 */
	static int test(int k, int hdist, int[] set, ArrayList<String> list){
		validateK(k);
		final int space=1<<(2*k);
		return test(k, hdist, set==null ? null : new int[(int)space], list, null);
	}

	/**
	 * Refills supplied scratch, then uses the default RNG when randy is null. The helper
	 * fills nonnull scratch in numeric order and
	 * shuffles in place with nextInt(set.length-i) in increasing-index order.
	 * Supplied lists are cleared and populated after shuffle; null lists are
	 * allocated locally. Null RNGs are defaulted before null scratch fails.
	 * Null scratch fails before list mutation.
	 *
	 * @param set shuffle scratch mutated in place
	 * @param list optional accepted-barcode destination
	 * @param randy shuffle RNG, or null for Shared.threadLocalRandom()
	 * @return accepted-barcode count
	 */
	private static int test(int k, int hdist, int[] set, ArrayList<String> list, Random randy){
		if(set!=null){for(int i=0; i<set.length; i++){set[i]=i;}}
		if(randy==null){randy=Shared.threadLocalRandom();}
		for(int i=0; i<set.length; i++){
			int x=i+randy.nextInt(set.length-i);
			int temp=set[i];
			set[i]=set[x];
			set[x]=temp;
		}

		if(list==null){list=new ArrayList<String>(1024);}else{list.clear();}

		for(long kmer : set){
			String s=AminoAcid.kmerToString(kmer, k);
			int dist=CountBarcodes.calcHdist(s, list);
			if(dist>=hdist){list.add(s);}
		}

		return list.size();
	}

	/** Rejects empty barcodes and lengths whose full k-mer space exceeds a positive int. */
	private static void validateK(int k){
		if(k<1 || k>15){throw new IllegalArgumentException("k must be in 1..15: "+k);}
	}

	/** Parsed barcode length used in the shifted deterministic and scratch bounds. */
	private final int k;
	/** Threshold compared with values returned by CountBarcodes.calcHdist(s, list). */
	private final int hdist;
	/** Requested randomized-trial count; defaults to 20 when not supplied. */
	private int rounds;

	/** Legacy homopolymer field, unused by this deterministic or randomized search. */
	static int MAX_HOMOPOLYMER_LENGTH=99;
}
