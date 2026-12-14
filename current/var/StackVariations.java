package var;

import java.io.File;
import java.util.ArrayList;
import java.util.HashMap;

import dna.Data;
import fileIO.TextStreamWriter;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;

/**
 * Processes genetic variation data by stacking, merging, and filtering Varlet objects.
 * Combines variation calls from sequencing data to reduce noise and improve accuracy.
 * Provides strict and light filtering modes for quality control of variant calls.
 * @author Brian Bushnell
 */
public class StackVariations {
	
	/**
	 * Program entry point for variation stacking and filtering.
	 * Parses command-line arguments and processes variation files by chromosome.
	 * @param args Command-line arguments including input/output patterns and options
	 */
	public static void main(String[] args){
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, new Object() { }.getClass().getEnclosingClass(), false);
			args=pp.args;
			//outstream=pp.outstream;
		}
		
		Timer t=new Timer();
		
		String inPattern=args[0];
		String outPattern=args[1];
		
		assert(!inPattern.equalsIgnoreCase(outPattern));
		
		int minChrom=-1;
		int maxChrom=-1;
		
		boolean filter=false;
		
		for(String arg : args){
			final String s=arg.toLowerCase();
			String[] split=s.split("=");
			String a=split[0];
			String b=split.length>1 ? split[1] : null;
			
			if(a.equalsIgnoreCase("filter")){
				if(b==null){filter=true;}
				else if(b.equals("1") || b.startsWith("t")){filter=true;}
				else if(b.equals("0") || b.startsWith("f")){filter=false;}
				else{throw new RuntimeException("Unknown parameter "+arg);}
			}else if(a.equalsIgnoreCase("strict")){
				if(b==null){STRICT=true;}
				else if(b.equals("1") || b.startsWith("t")){STRICT=true;}
				else if(b.equals("0") || b.startsWith("f")){STRICT=false;}
				else{throw new RuntimeException("Unknown parameter "+arg);}
			}else if(a.equals("genome") || a.equals("build")){
				Data.setGenome(Integer.parseInt(b));
				if(minChrom==-1){minChrom=1;}
				if(maxChrom==-1){maxChrom=Data.numChroms;}
			}else if(a.equals("minchrom")){
				minChrom=Integer.parseInt(b);
			}else if(a.equals("maxchrom")){
				maxChrom=Integer.parseInt(b);
			}else if(a.equals("threads") || a.equals("t")){
				THREADS=Integer.parseInt(b);
			}else{
//				System.err.println("************* "+s);
			}
		}
		
		assert(minChrom>=0 && maxChrom>=minChrom) : "Please set minchrom and maxchrom.";
		
//		for(byte i=minChrom; i<=maxChrom; i++){
//			String fname1=inPattern.replace("#", i+"");
//			String fname2=outPattern.replace("#", i+"");
//			assert(new File(fname1).exists());
//			assert(!new File(fname2).exists());
//			processFile(fname1, fname2, filter);
//		}
		
		runThreaded(inPattern, outPattern, minChrom, maxChrom, filter);
		
		t.stop();
		System.out.println("Input Vars:        \t"+(totalIn_global-totalInNR_global));
		System.out.println("Input No-ref:      \t"+totalInNR_global);
		System.out.println("Input Delta Length:\t"+deltaLenIn_global);
		System.out.println();
		System.out.println("Kept Vars:         \t"+(totalKept_global-totalKeptNR_global));
		System.out.println("Kept No-ref:       \t"+totalKeptNR_global);
		System.out.println("Kept Snp:          \t"+snpKept_global);
		System.out.println("Kept Del:          \t"+delKept_global+"\t\tLength: \t"+delLenKept_global);
		System.out.println("Kept Ins:          \t"+insKept_global+"\t\tLength: \t"+insLenKept_global);
		System.out.println("Kept Sub:          \t"+subKept_global+"\t\tLength: \t"+subLenKept_global);
		System.out.println("Kept Delta Length: \t"+deltaLenKept_global);
		System.out.println("Kept Avg Score:    \t"+(scoreKept_global/(Tools.max(1, totalKept_global))));
		System.out.println();
		System.out.println("Dropped Vars:      \t"+(totalDropped_global-totalDroppedNR_global));
		System.out.println("Dropped No-ref:    \t"+totalDroppedNR_global);
		System.out.println("Dropped Avg Score: \t"+(scoreDropped_global/Tools.max(1, totalDropped_global)));
		System.out.println();
		System.out.println("Time: \t"+t);
	}
	
	/**
	 * Executes multi-threaded processing of variation files across chromosomes.
	 * Creates worker threads for each chromosome and aggregates results.
	 *
	 * @param inPattern Input file pattern with '#' placeholder for chromosome number
	 * @param outPattern Output file pattern with '#' placeholder for chromosome number
	 * @param minChrom Minimum chromosome number to process
	 * @param maxChrom Maximum chromosome number to process
	 * @param filter Whether to apply quality filtering to variations
	 */
	public static final void runThreaded(String inPattern, String outPattern, int minChrom, int maxChrom, boolean filter){
		if(THREADS<1){throw new IllegalArgumentException("Threads must be positive: "+THREADS);}
		ArrayList<SVThread> svts=new ArrayList<SVThread>();
		for(int i=minChrom; i<=maxChrom; i++){
			String fname1=inPattern.replace("#", i+"");
			String fname2=outPattern.replace("#", i+"");
			assert(!fname1.equalsIgnoreCase(fname2));
			assert(new File(fname1).exists());
//			assert(!new File(fname2).exists());
			addThread(1);
			SVThread svt=new SVThread(fname1, fname2, filter);
			svts.add(svt);
			new Thread(svt).start();
		}
		waitForThreads();
		for(SVThread svt : svts){
			if(svt.error!=null){throw new RuntimeException("Worker failed for "+svt.fname1, svt.error);}

			snpKept_global+=svt.snpKept;
			delKept_global+=svt.delKept;
			insKept_global+=svt.insKept;
			subKept_global+=svt.subKept;
			delLenKept_global+=svt.delLenKept;
			insLenKept_global+=svt.insLenKept;
			subLenKept_global+=svt.subLenKept;
			deltaLenKept_global+=svt.deltaLenKept;

			deltaLenIn_global+=svt.deltaLenIn;
			totalIn_global+=svt.totalIn;
			totalInNR_global+=svt.totalInNR;
			totalKept_global+=svt.totalKept;
			totalDropped_global+=svt.totalDropped;
			totalKeptNR_global+=svt.totalKeptNR;
			totalDroppedNR_global+=svt.totalDroppedNR;
			scoreKept_global+=svt.scoreKept;
			scoreDropped_global+=svt.scoreDropped;
		}
	}
	
	
	/**
	 * Evaluates whether a SNP variation passes strict quality filters.
	 * Applies different thresholds based on strand coverage balance.
	 * Uses higher stringency than other variation types.
	 *
	 * @param v The Varlet representing the SNP to evaluate
	 * @return true if the SNP passes all filtering criteria
	 */
	public static boolean passesFilterSNP(Varlet v){
		

			//Best so far:

			if(STRICT){
				
				if(v.endDist<3){return false;}
				if(v.tailDist<10){return false;}

				//NOTE!  Last thing I did was make this more strict by adding 1 to all the num reads/unique reads required.
				if(v.minStrandReads()>=2){
					
					if(v.errors>2){return false;}
					if(v.expectedErrors>1.5f){return false;}
//					if(v.expectedErrors-v.errors>3f){return false;}
					if(v.maxReadQuality()<18){return false;}
					if(v.avgReadQuality()<13){return false;}
					if(v.maxVarQuality()<26){return false;}
					if(v.avgVarQuality()<18){return false;}
					if(v.numReads<4){return false;}
					if(v.numSemiUniqueReads<4){return false;}
					if(v.numUniqueReads<2){return false;}
					if(v.paired<3){return false;}
					
				}else if(v.minStrandReads()>=1){
					
					if(v.errors>2){return false;}
					if(v.expectedErrors>1.2f){return false;}
//					if(v.expectedErrors-v.errors>3f){return false;}
					if(v.maxReadQuality()<19){return false;}
					if(v.avgReadQuality()<14){return false;}
					if(v.maxVarQuality()<28){return false;}
					if(v.avgVarQuality()<19){return false;}
					if(v.numReads<3){return false;}
					if(v.numSemiUniqueReads<3){return false;}
					if(v.numUniqueReads<2){return false;}
					if(v.paired<3){return false;}
					
				}else{
					if(v.endDist<8){return false;}
					if(v.tailDist<14){return false;}
					
					if(v.errors>0){return false;}
					if(v.expectedErrors>0.5f){return false;}
//					if(v.expectedErrors-v.errors>2f){return false;}
					if(v.maxReadQuality()<21){return false;}
					if(v.avgReadQuality()<17){return false;}
					if(v.maxVarQuality()<30){return false;}
					if(v.avgVarQuality()<21){return false;}
					if(v.numReads<6){return false;}
					if(v.numSemiUniqueReads<5){return false;}
					if(v.numUniqueReads<3){return false;}
					if(v.paired<5){return false;}
					if(v.score()<8100){return false;}
				}
				
//				else{
//					if(v.endDist<8){return false;}
//					if(v.tailDist<14){return false;}
//
//					if(v.errors>0){return false;}
//					if(v.expectedErrors>0.5f){return false;}
////					if(v.expectedErrors-v.errors>2f){return false;}
//					if(v.maxReadQuality()<21){return false;}
//					if(v.avgReadQuality()<17){return false;}
//					if(v.maxVarQuality()<30){return false;}
//					if(v.avgVarQuality()<21){return false;}
//					if(v.numReads<5){return false;}
//					if(v.numSemiUniqueReads<4){return false;}
//					if(v.numUniqueReads<2){return false;}
//					if(v.paired<4){return false;}
//					if(v.score()<8100){return false;}
//				}

			}else{
				
				assert(false) : "disabled";

			}
			
		
		
		return true;
	}
	
	/**
	 * Evaluates whether a non-SNP variation passes strict quality filters.
	 * Applies slightly relaxed quality thresholds compared to SNP filtering.
	 * Handles insertions, deletions, and complex variations.
	 *
	 * @param v The Varlet representing the variation to evaluate
	 * @return true if the variation passes all filtering criteria
	 */
	public static boolean passesFilterOther(Varlet v){
		
		
			
				if(v.endDist<3){return false;}
				if(v.tailDist<10){return false;}

				//NOTE!  Last thing I did was make this more strict by adding 1 to all the num reads/unique reads required.
				if(v.minStrandReads()>=2){
					
					if(v.errors>2){return false;}
					if(v.expectedErrors>1.5f){return false;}
//					if(v.expectedErrors-v.errors>3f){return false;}
					if(v.maxReadQuality()<16){return false;}
					if(v.avgReadQuality()<12){return false;}
					if(v.maxVarQuality()<26){return false;}
					if(v.avgVarQuality()<16){return false;}
					if(v.numReads<4){return false;}
					if(v.numSemiUniqueReads<4){return false;}
					if(v.numUniqueReads<2){return false;}
					if(v.paired<3){return false;}
					
				}else if(v.minStrandReads()>=1){
					
					if(v.errors>2){return false;}
					if(v.expectedErrors>1.2f){return false;}
//					if(v.expectedErrors-v.errors>3f){return false;}
					if(v.maxReadQuality()<17){return false;}
					if(v.avgReadQuality()<13){return false;}
					if(v.maxVarQuality()<28){return false;}
					if(v.avgVarQuality()<17){return false;}
					if(v.numReads<4){return false;}
					if(v.numSemiUniqueReads<4){return false;}
					if(v.numUniqueReads<2){return false;}
					if(v.paired<3){return false;}
					
				}else{
					if(v.endDist<8){return false;}
					if(v.tailDist<14){return false;}
					
					if(v.errors>0){return false;}
					if(v.expectedErrors>0.5f){return false;}
//					if(v.expectedErrors-v.errors>2f){return false;}
					if(v.maxReadQuality()<20){return false;}
					if(v.avgReadQuality()<16){return false;}
					if(v.maxVarQuality()<30){return false;}
					if(v.avgVarQuality()<20){return false;}
					if(v.numReads<6){return false;}
					if(v.numSemiUniqueReads<5){return false;}
					if(v.numUniqueReads<3){return false;}
					if(v.paired<5){return false;}
					if(v.score()<6500){return false;}
				}
				
			
			
		
		
		return true;
	}
	
	
	/**
	 * Merges identical variation calls from multiple reads into single Varlets.
	 * Groups variations by genomic position and type, then combines evidence.
	 * Applies minimum read count thresholds to retain high-confidence calls.
	 *
	 * @param vars List of individual Varlets to merge
	 * @return Merged list with combined evidence for each unique variation
	 */
	public static ArrayList<Varlet> mergeAll(ArrayList<Varlet> vars){
		if(vars==null || vars.size()==0){return null;}
		ArrayList<Varlet> out=new ArrayList<Varlet>(8+vars.size()/16);
		Shared.sort(vars);
		
		ArrayList<Varlet> temp=new ArrayList<Varlet>(64);
		for(int i=0; i<vars.size(); i++){
//			while(vars.get(i).beginLoc<3746582){i++;}
			Varlet v=vars.get(i);
//			System.err.println("Grabbed "+v.beginLoc+" ~ "+v.call);
			if(temp.isEmpty()){
//				System.err.println("Adding "+v.beginLoc+" ~ "+v.call);
				temp.add(v);
			}else{
				if(v.equals(temp.get(0))){
					temp.add(v);
//					System.err.println("Adding "+v.beginLoc+" ~ "+v.call);
				}else{
//					System.err.println("Merging "+temp.size()+" x "+v.beginLoc+" ~ "+v.call);
					Varlet result=mergeEqualVarlets(temp);
					if(passesMinReadsToKeep(result)){out.add(result);}
					temp.clear();
					temp.add(v);
				}
			}
			
			
		}
		
		if(!temp.isEmpty()){
			Varlet result=mergeEqualVarlets(temp);
			if(passesMinReadsToKeep(result)){out.add(result);}
			temp.clear();
		}
		
		{//For testing
			Shared.sort(out); //Should already be sorted...
			for(int i=1; i<out.size(); i++){
				assert(!out.get(i).equals(out.get(i-1)));
			}
		}
		
		
		if(verbose){System.err.println("out.size="+out.size());}
		
		return out;
	}
	
	private static boolean passesMinReadsToKeep(Varlet v){
		if(v.numReads>MIN_READS_TO_KEEP){return true;}
		if(v.numReads<MIN_READS_TO_KEEP){return false;}
		return v.maxVarQuality()>=MIN_QUALITY_AT_MIN_READS &&
				v.errors<=MAX_ERRORS_AT_MIN_READS &&
				v.expectedErrors<=MAX_EXPECTED_ERRORS_AT_MIN_READS &&
				(v.paired>0 || !REQUIRE_PAIRED_AT_MIN_READS);
	}

	/**
	 * Combines multiple identical Varlets into a single high-confidence call.
	 * Aggregates read counts, quality scores, and strand information.
	 * Preserves best mapping scores and error metrics across merged reads.
	 *
	 * @param vars List of identical Varlets to merge into one
	 * @return Single Varlet with combined evidence from all input Varlets
	 */
	public static Varlet mergeEqualVarlets(ArrayList<Varlet> vars){
		
//		System.err.println("Merging "+vars.size()+" vars.");
		
		if(vars.size()==1){return vars.get(0);}

		HashMap<Integer, ArrayList<Varlet>> plus=new HashMap<Integer, ArrayList<Varlet>>(Tools.min(8, vars.size()));
		HashMap<Integer, ArrayList<Varlet>> minus=new HashMap<Integer, ArrayList<Varlet>>(Tools.min(8, vars.size()));
		
		int numReads=0;
		int numSemiUniqueReads=0;
		int numUniqueReads=0;
		int pairedReads=0;
		int plusReads1=0;
		int minusReads1=0;
		int plusReads2=0;
		int minusReads2=0;

		int totalQuality=0;
		int totalVarQuality=0;
		
		int maxReadQuality=0;
		int maxVarQuality=0;

		int maxMapScore=0;
		int bestLen=0;
		int minReadStart=Integer.MAX_VALUE;
		int maxReadStop=-999999;
		
		int maxHeadDist=-1;
		int maxTailDist=-1;
		int maxEndDist=-1;
		
		Varlet bestVar=null;
		
		int minErrors=999;
		float minExpectedErrors=999f;
		
		for(Varlet v : vars){
			
			numReads+=v.numReads;
			numSemiUniqueReads+=v.numSemiUniqueReads;
			plusReads1+=v.numPlusReads1;
			minusReads1+=v.numMinusReads1;
			plusReads2+=v.numPlusReads2;
			minusReads2+=v.numMinusReads2;
			
			if(v.errors<minErrors || (v.errors<=minErrors && v.maxReadQuality()>maxReadQuality)){
				bestVar=v;
			}
			
			totalQuality+=v.avgReadQuality()*v.numReads;
			maxReadQuality=Tools.max(maxReadQuality, v.maxReadQuality());
			
			totalVarQuality+=v.avgVarQuality()*v.numReads;
			maxVarQuality=Tools.max(maxVarQuality, v.maxVarQuality());
			
			if(bestLen==0 || (v.mapScore>=maxMapScore && v.readLen>=bestLen)){
				bestLen=v.readLen;
			}

			maxHeadDist=Tools.max(maxHeadDist, v.headDist);
			maxTailDist=Tools.max(maxTailDist, v.tailDist);
			maxEndDist=Tools.max(maxEndDist, v.endDist);
			
			minErrors=Tools.min(minErrors, v.errors);
			minExpectedErrors=Tools.min(minExpectedErrors, v.expectedErrors);
			maxMapScore=Tools.max(maxMapScore, v.mapScore);
			minReadStart=Tools.min(minReadStart, v.readStart);
			maxReadStop=Tools.max(maxReadStop, v.readStop);
			assert(minReadStart<maxReadStop) : "\n"+minReadStart+"\n"+maxReadStop+"\n"+v.toText();
			
			pairedReads+=v.paired;
			
			if(v.strand==Shared.PLUS){
				ArrayList<Varlet> value=plus.get(v.readStart);
				if(value==null){
					numUniqueReads++;
					value=new ArrayList<Varlet>(2);
					plus.put(v.readStart, value);
				}
				value.add(v);
			}else{
				ArrayList<Varlet> value=minus.get(v.readStop);
				if(value==null){
					numUniqueReads++;
					value=new ArrayList<Varlet>(2);
					minus.put(v.readStop, value);
				}
				value.add(v);
			}
		}
		
//		byte plusReads=(byte) ((plus.isEmpty() ? 0 : 1)+(minus.isEmpty() ? 0 : 1));
		
		float avgVarQuality=totalVarQuality/(float)numReads;
		float avgReadQuality=totalQuality/(float)numReads;

		int netQuality=(int)Math.ceil((avgVarQuality+maxVarQuality)/2);
		int netReadQuality=(int)Math.ceil((avgReadQuality+maxReadQuality)/2);
		
		Varlet v=new Varlet(bestVar.chromosome, ((plusReads1+plusReads2>0) && (minusReads1+minusReads2>0) ? Shared.PLUS : bestVar.strand),
				bestVar.beginLoc, bestVar.endLoc, bestVar.matchStart, bestVar.matchStop, bestVar.varType, bestVar.ref, bestVar.call,
				netQuality, netReadQuality, maxMapScore, minErrors, minExpectedErrors, pairedReads, bestVar.readID, bestLen,
				minReadStart, maxReadStop, numReads, maxHeadDist, maxTailDist, maxEndDist, bestVar.pairNum());
		
		
		v.setMaxReadQuality(maxReadQuality);
		v.setMaxVarQuality(maxVarQuality);
		v.setAvgReadQuality((int)Math.ceil(avgReadQuality));
		v.setAvgVarQuality((int)Math.ceil(avgVarQuality));
		
		v.numSemiUniqueReads=(short)numSemiUniqueReads;
		v.numUniqueReads=(short)numUniqueReads;
		v.numPlusReads1=(short)plusReads1;
		v.numMinusReads1=(short)minusReads1;
		v.numPlusReads2=(short)plusReads2;
		v.numMinusReads2=(short)minusReads2;
		assert(plusReads1+minusReads1+plusReads2+minusReads2==numSemiUniqueReads);
		
		assert(v.numReads>=v.numSemiUniqueReads);
		assert(v.numSemiUniqueReads>=v.numUniqueReads);
		
		//This assertion is only correct if stacking is done from raw, uncombined varlets.
		assert(v.numSemiUniqueReads==vars.size()) : "\n"+vars.size()+", "+v.numReads+", "+v.numSemiUniqueReads+", "+v.numUniqueReads
			+"\n"+v.toText();
		
		assert(v.numUniqueReads<=v.numReads && v.numUniqueReads>0);
		assert(v.numUniqueReads==plus.size()+minus.size()) : "numUniqueReads="+numUniqueReads+
		", v.numUniqueReads="+v.numUniqueReads+", v.numReads="+v.numReads
		+", plus.size()="+plus.size()+", minus.size()="+minus.size()+"\n"+vars+"\n";
		
		return v;
	}
	
	
	/** Worker thread for processing variation files from individual chromosomes.
	 * Handles file I/O, merging, filtering, and statistics collection. */
	private static class SVThread implements Runnable {
		
		/**
		 * Constructs a worker thread for processing a single chromosome file.
		 * @param fname1_ Input variation file path
		 * @param fname2_ Output variation file path
		 * @param filter_ Whether to apply quality filtering
		 */
		public SVThread(String fname1_, String fname2_, boolean filter_){
			fname1=fname1_;
			fname2=fname2_;
			filter=filter_;
		}
		
		@Override
		public void run() {
//			addThread(1);
			try {
				assert(activeThreads>0);
				processFile(fname1, fname2, filter);
			}catch(Throwable t){
				error=t;
				if(t instanceof Error){throw (Error)t;}
				if(t instanceof RuntimeException){throw (RuntimeException)t;}
				throw new RuntimeException(t);
			}finally {
				addThread(-1);
			}
		}
		
		/**
		 * Processes a single variation file through the complete pipeline.
		 * Reads input, merges identical calls, applies filtering, and writes output.
		 * Updates thread-local statistics counters.
		 *
		 * @param inName Input file path containing variation calls
		 * @param outName Output file path for processed variations
		 * @param filter Whether to apply quality filtering
		 * @return List of processed Varlets after merging and filtering
		 */
		private final ArrayList<Varlet> processFile(String inName, String outName, boolean filter){
			
			ArrayList<Varlet> initial=Varlet.fromTextFile(inName);
			
			for(Varlet v : initial){
				if(v.varType==Variation.NOREF){totalInNR++;}
				totalIn++;
			}
			
			if(verbose){System.err.println("Initial:  \t"+initial.size());}
			ArrayList<Varlet> merged=mergeAll(initial);
			initial=null;
			if(verbose){System.err.println("Merged:   \t"+merged.size());}
			ArrayList<Varlet> out;
			if(!filter){
//				System.out.println("Not filtering.");
				out=merged;
				for(Varlet v : out){
					if(v!=null){
						totalKept++;
						scoreKept+=v.score();
					}
				}
			}else{
//				System.out.println("Filtering.");
				out=filterLight(merged);
//				System.out.println("Filtered: \t"+out.size());
			}
			merged=null;
			if(out==null){out=new ArrayList<Varlet>(1);}
			out.trimToSize();
			if(verbose){if(verbose){System.err.println("Out:       \t"+out.size());}}
			
			if(outName!=null){
				
				TextStreamWriter tsw=new TextStreamWriter(outName, true, false, false);
				tsw.start();
				tsw.println(Varlet.textHeader());
				for(Varlet v : out){
					StringBuilder sb=v.toText();
					sb.append('\n');
					tsw.print(sb);
				}
				tsw.poison();
				
			}
			return out;
		}
		
		
		/**
		 * Applies light quality filtering to variation calls.
		 * Uses more permissive thresholds than strict filtering modes.
		 * Updates statistics for kept and dropped variations.
		 *
		 * @param vars List of merged Varlets to filter
		 * @return Filtered list with low-quality variations removed
		 */
		private final ArrayList<Varlet> filterLight(ArrayList<Varlet> vars){
			if(vars==null || vars.size()==0){return null;}
			
			int dropped=0;
			for(int i=0; i<vars.size(); i++){
				Varlet v=vars.get(i);
				
				int dif=v.lengthDif();
				deltaLenIn+=dif;
				
				boolean passes=true;
				if(v.varType==Variation.NOCALL){
					passes=false;
				}else if(v.numSemiUniqueReads<2){
					passes=false;
				}else if(v.endDist<6 || v.tailDist<10){
					passes=false;
				}else if(v.maxVarQuality()<24){
					passes=false;
				}else if(v.expectedErrors>2){
					passes=false;
				}
				
				if(passes && STRICT){
					passes=passesFilterLight(v);
				}
				
				if(passes){
					if(v.varType==Variation.NOREF){totalKeptNR++;}
					else if(v.varType==Variation.SNP){snpKept++;}
					else if(v.varType==Variation.DEL){
						delKept++;
//						delLenKept-=v.lengthRef();
						delLenKept+=dif;
					}
					else if(v.varType==Variation.INS){
						insKept++;
//						insLenKept+=v.lengthVar();
						insLenKept+=dif;
					}
					else if(v.varType==Variation.DELINS){
						subKept++;
//						subLenKept+=(v.lengthRef()-v.lengthVar());
						subLenKept+=dif;
					}
					totalKept++;
					scoreKept+=v.score();
					deltaLenKept+=dif;
				}else{
					vars.set(i, null);
					if(v.varType==Variation.NOREF){totalDroppedNR++;}
					dropped++;
					scoreDropped+=v.score();
				}
			}
			totalDropped+=dropped;
			if(dropped>0){
				Tools.condenseStrict(vars);
			}
			return vars;
		}
		
		/**
		 * Evaluates whether a variation passes light quality filtering.
		 * Uses relaxed thresholds compared to strict filtering modes.
		 * Adjusts criteria based on strand coverage balance.
		 *
		 * @param v The Varlet to evaluate
		 * @return true if the variation passes light filtering criteria
		 */
		private static boolean passesFilterLight(Varlet v){
			if(v.endDist<4){return false;}
			if(v.tailDist<10){return false;}
			
			//NOTE!  Last thing I did was make this more strict by adding 1 to all the num reads/unique reads required.
			if(v.minStrandReads()>=2){

				if(v.errors>2){return false;}
				if(v.expectedErrors>1.4f){return false;}
				//			if(v.expectedErrors-v.errors>3f){return false;}
				if(v.maxReadQuality()<17){return false;}
				if(v.avgReadQuality()<13){return false;}
				if(v.maxVarQuality()<26){return false;}
				if(v.avgVarQuality()<17){return false;}
				if(v.numReads<3){return false;}
				if(v.numSemiUniqueReads<3){return false;}
				if(v.numUniqueReads<2){return false;}
//				if(v.paired<3){return false;}
				if(v.score()<8200){return false;}

			}else if(v.minStrandReads()>=1){
				if(v.endDist<7){return false;}
				if(v.tailDist<12){return false;}

				if(v.errors>2){return false;}
				if(v.expectedErrors>1.1f){return false;}
				//			if(v.expectedErrors-v.errors>3f){return false;}
				if(v.maxReadQuality()<18){return false;}
				if(v.avgReadQuality()<14){return false;}
				if(v.maxVarQuality()<28){return false;}
				if(v.avgVarQuality()<18){return false;}
				if(v.numReads<4){return false;}
				if(v.numSemiUniqueReads<3){return false;}
				if(v.numUniqueReads<2){return false;}
//				if(v.paired<3){return false;}
				if(v.score()<8020){return false;}
			}else{
				if(v.endDist<8){return false;}
				if(v.tailDist<14){return false;}

				if(v.errors>0){return false;}
				if(v.expectedErrors>0.5f){return false;}
				//			if(v.expectedErrors-v.errors>2f){return false;}
				if(v.maxReadQuality()<21){return false;}
				if(v.avgReadQuality()<17){return false;}
				if(v.maxVarQuality()<30){return false;}
				if(v.avgVarQuality()<21){return false;}
				if(v.numReads<6){return false;}
				if(v.numSemiUniqueReads<5){return false;}
				if(v.numUniqueReads<3){return false;}
//				if(v.paired<5){return false;}
				if(v.score()<7670){return false;}
			}
			return true;
		}
		
		/** Total length difference of variations that passed filtering */
		private long deltaLenKept=0;
		/** Number of SNPs retained after filtering */
		private long snpKept=0;
		/** Number of deletions retained after filtering */
		private long delKept=0;
		/** Number of insertions retained after filtering */
		private long insKept=0;
		/** Number of substitutions retained after filtering */
		private long subKept=0;
		/** Total length of deletions retained after filtering */
		private long delLenKept=0;
		/** Total length of insertions retained after filtering */
		private long insLenKept=0;
		/** Total length of substitutions retained after filtering */
		private long subLenKept=0;
		
		/** Total length difference of input variations processed */
		private long deltaLenIn=0;
		/** Total number of input variations processed */
		private long totalIn=0;
		/** Total number of input no-reference variations processed */
		private long totalInNR=0;
		/** Total number of variations retained after filtering */
		private long totalKept=0;
		/** Total number of no-reference variations retained after filtering */
		private long totalKeptNR=0;
		/** Total number of variations dropped during filtering */
		private long totalDropped=0;
		/** Total number of no-reference variations dropped during filtering */
		private long totalDroppedNR=0;
		/** Cumulative score of variations retained after filtering */
		private long scoreKept=0;
		/** Cumulative score of variations dropped during filtering */
		private long scoreDropped=0;
		
		/** Input file path for this thread's processing task */
		private final String fname1;
		/** Output file path for this thread's processing task */
		private final String fname2;
		/** Whether to apply quality filtering in this thread */
		private final boolean filter;
		/** Worker failure, if any */
		private Throwable error=null;
	}
	
	/**
	 * Thread-safe method to manage active thread count.
	 * Blocks if adding threads would exceed the maximum allowed.
	 * @param x Number of threads to add (positive) or remove (negative)
	 * @return Current number of active threads after modification
	 */
	private static int addThread(int x){
		synchronized(THREADLOCK){
			while(x>0 && activeThreads>=THREADS){
				try {
					THREADLOCK.wait();
				} catch (InterruptedException e) {
					throw new RuntimeException(e);
				}
			}
			activeThreads+=x;
			if(x<0){THREADLOCK.notifyAll();}
			return activeThreads;
		}
	}

	/**
	 * Waits for all currently active worker threads to finish.
	 */
	private static void waitForThreads(){
		synchronized(THREADLOCK){
			while(activeThreads>0){
				try {
					THREADLOCK.wait();
				} catch (InterruptedException e) {
					throw new RuntimeException(e);
				}
			}
		}
	}


	/** Global counter for total length difference of retained variations */
	public static long deltaLenKept_global=0;
	/** Global counter for total length difference of input variations */
	public static long deltaLenIn_global=0;
	
	/** Global counter for SNPs retained across all threads */
	public static long snpKept_global=0;
	/** Global counter for deletions retained across all threads */
	public static long delKept_global=0;
	/** Global counter for insertions retained across all threads */
	public static long insKept_global=0;
	/** Global counter for substitutions retained across all threads */
	public static long subKept_global=0;
	/** Global counter for total length of deletions retained */
	public static long delLenKept_global=0;
	/** Global counter for total length of insertions retained */
	public static long insLenKept_global=0;
	/** Global counter for total length of substitutions retained */
	public static long subLenKept_global=0;
	
	/** Global counter for total variations processed across all threads */
	public static long totalIn_global=0;
	/** Global counter for total no-reference variations processed */
	public static long totalInNR_global=0;
	/** Global counter for total variations retained across all threads */
	public static long totalKept_global=0;
	/** Global counter for total variations dropped across all threads */
	public static long totalDropped_global=0;
	/** Global counter for no-reference variations retained */
	public static long totalKeptNR_global=0;
	/** Global counter for no-reference variations dropped */
	public static long totalDroppedNR_global=0;
	/** Global cumulative score of variations retained */
	public static long scoreKept_global=0;
	/** Global cumulative score of variations dropped */
	public static long scoreDropped_global=0;
	
	/** Current number of active processing threads */
	private static int activeThreads=0;
	
	/** Synchronization object for thread management */
	private static final String THREADLOCK=new String("THREADLOCK");
	/** Maximum number of concurrent processing threads */
	private static int THREADS=3;
	/** Minimum read count required to retain a variation call */
	public static final int MIN_READS_TO_KEEP=1;
	/** Minimum quality score required when at minimum read threshold */
	public static final int MIN_QUALITY_AT_MIN_READS=14;
	/** Maximum errors allowed when at minimum read threshold */
	public static final int MAX_ERRORS_AT_MIN_READS=2;
	/** Maximum expected errors allowed when at minimum read threshold */
	public static final int MAX_EXPECTED_ERRORS_AT_MIN_READS=4;
	/** Whether paired reads are required when at minimum read threshold */
	public static final boolean REQUIRE_PAIRED_AT_MIN_READS=true;
	/** Enable strict filtering mode with stringent quality thresholds */
	public static boolean STRICT=false;
	/** Enable very strict filtering mode (currently unused) */
	public static boolean VSTRICT=false;
	/** Enable ultra-strict filtering mode (currently unused) */
	public static boolean USTRICT=false;
	
	/** Enable verbose output for debugging information */
	public static final boolean verbose=false;
}
