package driver;

import dna.AminoAcid;
import dna.ChromosomeArray;
import dna.Data;
import dna.Gene;
import shared.Shared;
import shared.Tools;
import structures.Range;

/**
 * Command-line utility for extracting and manipulating genomic sequences from chromosomes.
 * Retrieves genomic sequence segments by chromosome, location, and optional strand.
 * Supports flexible chromosome and location input parsing with genomic build selection.
 *
 * @author Brian Bushnell
 * @date 2013
 */
public class GetSequence {
	
	/**
	 * Main entry point for genomic sequence extraction.
	 * Parses command-line arguments for chromosome, build, strand, and coordinates.
	 * Extracts sequences from specified genomic regions and outputs original and
	 * reverse complement sequences with amino acid translations.
	 *
	 * Supports command-line format:
	 * - build=N (genome build selection)
	 * - chrN (chromosome specification)
	 * - + or - (strand specification, currently only + supported)
	 * - coordinate ranges in formats: start-end, [start,end], (start,end)
	 *
	 * @param args Command-line arguments including build, chromosome, strand, and coordinates
	 */
	public static void main(String[] args){
		
		int chrom=-1;
		Integer build=null;
		
		/** Change base to zero or one for the coordinates mode */
		int base=0;
		
//		char c=args[1].charAt(0);
//		if(c=='+'){strand=Gene.PLUS;}
//		else if(c=='-'){strand=Gene.MINUS;}
//		else{assert(false) : "Invalid strand: "+args[1];}
		
		int firstLoc=-1;
		for(int i=0; i<args.length && firstLoc<0; i++){
			if(args[i].isEmpty()){throw new IllegalArgumentException("Empty argument");}
			char x=args[i].charAt(0);
			if(x=='b'){
//					Data.GENOME_BUILD=Gene.toBuild(args[i]);
				build=Gene.toBuild(args[i]);
			}else if(Tools.isDigit(x) || x=='[' || x=='('){
				firstLoc=i;
			}else{
				if(args[i].startsWith("chr")){
					chrom=Gene.toChromosome(args[i]);
				}else if(x=='+' || x=='-'){
					requirePlus(Gene.toStrand(args[i]));
				}else{
					throw new IllegalArgumentException("Bad parameter: "+args[i]);
				}
			}
		}

//		System.out.println(Data.GENOME_BUILD);
//		System.out.println(chrom);
//		System.out.println(strand);

		if(firstLoc<0){throw new IllegalArgumentException("At least one coordinate range is required");}
		if(chrom<0){throw new IllegalArgumentException("A chromosome must be specified as chrN");}
		if(build!=null){Data.setGenome(build);}
		ChromosomeArray cha=Data.getChromosome(chrom);

		String[] array=new String[args.length];

//		System.out.println("firstLoc="+firstLoc+"/"+args.length);
		for(int i=firstLoc; i<args.length; i++){
//			System.out.println("Processing "+args[i]);
			args[i]=normalizeRange(args[i]);
			
			Range r=Range.toRange(args[i]);
			array[i]=cha.getString((int)r.a-base, (int)r.b-base);
		}
		
		String combined="";
		
		System.out.println("Chrom Bounds: "+cha.minIndex+"-"+cha.maxIndex+" ("+cha.array.length+")");
		
		for(int i=firstLoc; i<array.length; i++){
			System.out.println("\nchr"+chrom+" ("+args[i]+") = \n"+array[i]);
//			System.out.println("AAs:\t"+AminoAcid.stringToAAs(array[i]));
			combined+=array[i];
			String s=AminoAcid.reverseComplementBases(array[i]);
			System.out.println("\n"+s+" (rcomp)");
//			System.out.println("AAs:\t"+AminoAcid.stringToAAs(s));
		}

		System.out.println("\nAAs:\n"+AminoAcid.stringToAAs(combined));
		System.out.println("\nAAs (reverse comp):\n"+AminoAcid.stringToAAs(AminoAcid.reverseComplementBases(combined)));
	}

	/** Converts this command's bracketed coordinate pairs to the shared range notation. */
	private static String normalizeRange(String argument){
		String range=argument.trim();
		if(range.startsWith("[") || range.startsWith("(")){
			final String closing=(range.startsWith("[") ? "]" : ")");
			if(!range.endsWith(closing)){throw new IllegalArgumentException("Invalid range: "+argument);}
			range=range.substring(1, range.length()-1).trim();
			final int comma=range.indexOf(',');
			if(comma>=0 && range.indexOf('-')<0){
				final String start=range.substring(0, comma).trim();
				final String stop=range.substring(comma+1).trim();
				if(start.isEmpty() || stop.isEmpty() || stop.indexOf(',')>=0){
					throw new IllegalArgumentException("Invalid range: "+argument);
				}
				return start+"-"+stop;
			}
		}
		return range.replace(",", "");
	}

	private static void requirePlus(byte strand){
		if(strand!=Shared.PLUS){throw new IllegalArgumentException("Only the plus strand is supported");}
	}
	
	/**
	 * Retrieves a single base from a specified chromosome at a given position.
	 * @param chrom Chromosome number (1-based)
	 * @param a Genomic position on the chromosome
	 * @return Base value at the specified position
	 */
	public static byte get(int chrom, int a){
		ChromosomeArray cha=Data.getChromosome(chrom);
		return cha.get(a);
	}
	
	/**
	 * Retrieves a genomic sequence from a chromosome between two positions.
	 * Uses positive strand by default.
	 *
	 * @param chrom Chromosome number (1-based)
	 * @param a Start position (inclusive)
	 * @param b End position (inclusive)
	 * @return Genomic sequence as a string between positions a and b
	 */
	public static String get(int chrom, int a, int b){
		return get(chrom, a, b, Shared.PLUS);
	}
	
	/**
	 * Retrieves a genomic sequence from a chromosome between two positions on specified strand.
	 * Currently only supports positive strand (Shared.PLUS).
	 *
	 * @param chrom Chromosome number (1-based)
	 * @param a Start position (inclusive)
	 * @param b End position (inclusive)
	 * @param strand Strand orientation (currently only Shared.PLUS supported)
	 * @return Genomic sequence as a string between positions a and b
	 */
	public static String get(int chrom, int a, int b, byte strand){
		requirePlus(strand);
		ChromosomeArray cha=Data.getChromosome(chrom);
		return cha.getString(a, b);
	}
	
	
	
	
	
}
