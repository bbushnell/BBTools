package jgi;

import java.util.Arrays;
import java.util.Comparator;

import dna.AminoAcid;
import fileIO.FileFormat;
import parse.Parse;
import shared.Timer;
import shared.Tools;
import stream.Read;
import template.BBTool_ST;

/**
 * Generates small-k canonical kmer-frequency profiles for each read.
 * Ambiguous bases break the active kmer window, and entries are attached to
 * each read in descending count order, with optional count labels.
 * @author Brian Bushnell
 * @date Feb 19, 2015
 */
public class SmallKmerFrequency extends BBTool_ST{
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Entry point that constructs the tool and runs processing with timing.
	 * @param args Command-line arguments
	 */
	public static void main(String[] args){
		Timer t=new Timer();
		FileFormat.PRINT_WARNING=false;
		SmallKmerFrequency bbt=new SmallKmerFrequency(args);
		bbt.process(t);
	}
	
	/** Sets default parameters: k=2, display=3, and numeric counts disabled. */
	@Override
	protected void setDefaults(){
		k=2;
		display=3;
		addNumbers=false;
	}

	/**
	 * Parses arguments, builds the canonical kmer index and count storage, and
	 * prepares attachment-output metadata.
	 * @param args Command-line arguments
	 */
	public SmallKmerFrequency(String[] args){
		super(args);
		reparse(args);
		
		kmerIndex=makeKmerIndex(k);
		maxKmer=Tools.max(kmerIndex);
		counts=new int[maxKmer+1];
		//TODO JGI280: Documented k=0 conflicts with positive-capacity label construction; choose validation policy later.
		display=Tools.min(display, counts.length);
		if(out1!=null){
			ffout1=FileFormat.testOutput(out1, FileFormat.ATTACHMENT, ".info", true, overwrite, append, false);
		}
		kmers=new Kmer[counts.length];
		for(int i=0; i<kmerIndex.length; i++){
			int index=kmerIndex[i];
			if(kmers[index]==null){
				kmers[index]=new Kmer();
				kmers[index].s=AminoAcid.kmerToString(i, k);
				kmers[index].num=i;
			}
		}
//		System.err.println(Arrays.toString(kmers));
	}
	
	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Parses tool-specific arguments for k, display, and optional per-kmer count
	 * labels: addnumbers, number, count, numbers, and counts.
	 * @param arg Full argument string
	 * @param a Argument key
	 * @param b Argument value
	 * @return true if the argument was handled
	 */
	@Override
	public boolean parseArgument(String arg, String a, String b){
		if(a.equals("k")){
			k=Integer.parseInt(b);
			return true;
		}else if(a.equals("display")){
			display=Integer.parseInt(b);
			return true;
		}else if(a.equals("addnumbers") || a.equals("number") || a.equals("count") || a.equals("numbers") || a.equals("counts")){
			addNumbers=Parse.parseBoolean(b);
			return true;
		}
		return false;
	}
	
	/**
	 * Creates independent canonical kmer profiles for each read in a pair and
	 * attaches ID-first results without line terminators.
	 * @param r1 First read (may be null)
	 * @param r2 Second read (may be null)
	 * @return true on success
	 */
	@Override
	protected boolean processReadPair(Read r1, Read r2){
		if(r1!=null){
			makeKmerProfile(r1.bases, counts, true);
			sb.append(r1.id);
			Arrays.sort(kmers, numComparator);
			for(int i=0; i<counts.length; i++){
				kmers[i].count=counts[i];
			}
			Arrays.sort(kmers, countComparator);
			for(int i=0; i<display && kmers[i].count>0; i++){
				sb.append('\t');
				sb.append(kmers[i].s);
				if(addNumbers){sb.append('=').append(kmers[i].count);}
			}
//			sb.append('\n');
			r1.obj=sb.toString();
			sb.setLength(0);
		}
		if(r2!=null){
			makeKmerProfile(r2.bases, counts, true);
			sb.append(r2.id);
			Arrays.sort(kmers, numComparator);
			for(int i=0; i<counts.length; i++){
				kmers[i].count=counts[i];
			}
			Arrays.sort(kmers, countComparator);
			for(int i=0; i<display && kmers[i].count>0; i++){
				sb.append('\t');
				sb.append(kmers[i].s);
				if(addNumbers){sb.append('=').append(kmers[i].count);}
			}
//			sb.append('\n');
			r2.obj=sb.toString();
			sb.setLength(0);
		}
		return true;
	}
	
	/**
	 * Generates a canonical kmer count array for a sequence.  Ambiguous bases
	 * reset the rolling key and length without clearing counts already observed.
	 * @param bases Input bases
	 * @param array_ Reusable count array (allocated if null)
	 * @param clear Whether to zero the array before counting
	 * @return The populated count array
	 */
	private final int[] makeKmerProfile(byte[] bases, int[] array_, boolean clear){
		final int nbits=2*k;
		final int[] array=(array_==null ? new int[maxKmer+1] : array_);
		final int mask=~((-1)<<(nbits));
		if(clear){Arrays.fill(array, 0);} //TODO: Can be cleared faster using an IntList.
		
		int keysCounted=0;
		
		int len=0;
		int kmer=0;
		for(byte b : bases){
			int x=AminoAcid.baseToNumber[b];
			if(x<0){
				len=0;
				kmer=0;
			}else{
				kmer=((kmer<<2)|x)&mask;
				len++;
				if(len>=k){
					int rkmer=AminoAcid.reverseComplementBinaryFast(kmer, k);
					keysCounted++;
					array[kmerIndex[Tools.min(kmer, rkmer)]]++;
				}
			}
		}
		return array;
	}
	
	/** Satisfies the BBTool_ST startup hook; no subclass work is needed. */
	@Override
	protected void startupSubclass(){}
	
	/** Satisfies the BBTool_ST shutdown hook; no subclass work is needed. */
	@Override
	protected void shutdownSubclass(){}
	
	/**
	 * Satisfies the BBTool_ST stats hook; no subclass stats are emitted.
	 * @param t Timer tracking execution
	 * @param readsIn Reads processed
	 * @param basesIn Bases processed
	 */
	@Override
	protected void showStatsSubclass(Timer t, long readsIn, long basesIn){}
	
	private class Kmer{
		
		/** Canonical DNA label. */
		String s;
		/** Count for the current read. */
		int count=0;
		/** Raw-encoded representative kmer, for deterministic restoration before count-sorting. */
		int num;
		
		@Override
		public String toString(){return "("+s+","+num+","+count+")";}
		
	}
	
	private static class NumComparator implements Comparator<Kmer>{
		
		@Override
		public int compare(Kmer a, Kmer b){
			return a.num-b.num;
		}
		
	}
	
	private static class CountComparator implements Comparator<Kmer>{
		
		@Override
		public int compare(Kmer a, Kmer b){
			return b.count-a.count;
		}
		
	}
	
	/**
	 * Builds a raw-encoded kmer-to-index map, placing forward kmers and their
	 * reverse complements in the same dense counter slot.
	 * @param n Kmer length
	 * @return Mapping from raw-encoded kmer value to canonical index
	 */
	public static final int[] makeKmerIndex(final int n){
		final int max=(1<<(2*n))-1;
		int[] array=new int[max+1];
		
		int count=0;
		for(int i=0; i<=max; i++){
			final int a=i, b=AminoAcid.reverseComplementBinaryFast(i, n);
			int min=Tools.min(a, b);
			if(min==a){
				array[a]=array[b]=count;
				count++;
			}
		}
//		assert(false) : Arrays.toString(array);
		return array;
	}
	
	/** Requests shared-header handling from the output factory. */
	@Override
	protected final boolean useSharedHeader(){return true;}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	private static final NumComparator numComparator=new NumComparator();
	private static final CountComparator countComparator=new CountComparator();
	
	/** Kmer length in bases. */
	private int k;
	/** Maximum positive-count entries to emit per read. */
	private int display;
	/** True to append =count after each emitted kmer label. */
	private boolean addNumbers;
	/** Highest canonical kmer index. */
	private final int maxKmer;
	/** Maps raw-encoded kmers to canonical count-array indexes. */
	private final int[] kmerIndex;
	/** Reusable counts for the current read. */
	private final int[] counts;
	/** Reusable output builder. */
	private final StringBuilder sb=new StringBuilder();
	
	/** Canonical kmer descriptors, reused for every read. */
	private final Kmer[] kmers;
	
}
