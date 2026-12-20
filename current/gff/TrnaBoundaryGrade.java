package gff;

import java.io.*;
import java.util.*;

/**
 * ONE-OFF grading tool, not a shipped feature. Reports both-exact/5'-exact/
 * 3'-exact tRNA boundary accuracy on a benchmark -- the standard metric names
 * this project already uses (see the trna skill's eval_anticodon3.sh figures,
 * e.g. "81.0% both-exact / 91.9% 5'-exact"), computed the fast way (batch
 * callgenes + overlap matching, no per-genome JVM). Built for Part 3's
 * with-vs-without NN-refiner grading decision. Uses the same overlap-matching
 * rule as gff.TrnaBoundaryOffsetHist.
 *
 * Usage: java gff.TrnaBoundaryGrade <calledGff> <refDir1> [refDir2 ...]
 */
public class TrnaBoundaryGrade {

	public static void main(String[] args) throws IOException {
		if(args.length<2){
			throw new IllegalArgumentException("Usage: TrnaBoundaryGrade <calledGff> <refDir1> [refDir2 ...]");
		}
		String calledPath=args[0];
		Map<String,String> refPaths=new HashMap<String,String>();
		for(int i=1; i<args.length; i++){
			TrnaReportIO.collectRefPaths(new File(args[i]), refPaths);
		}

		Map<String,List<int[]>> calledByContig=TrnaReportIO.parseGff(calledPath, false);

		Set<String> tids=new TreeSet<String>();
		for(String contig : calledByContig.keySet()){
			String tid=extractTid(contig);
			if(tid!=null){tids.add(tid);}
		}
		tids.addAll(refPaths.keySet());

		int matched=0, unmatchedRef=0, bothExact=0, startExact=0, stopExact=0, genomesProcessed=0;

		for(String tid : tids){
			String refPath=refPaths.get(tid);
			if(refPath==null){continue;}
			genomesProcessed++;
			Map<String,List<int[]>> refByContig=TrnaReportIO.parseGff(refPath, true);
			for(Map.Entry<String,List<int[]>> e : refByContig.entrySet()){
				String contig=e.getKey();
				List<int[]> refLoci=e.getValue();
				List<int[]> calledLoci=calledByContig.get(contig);
				if(calledLoci==null){calledLoci=Collections.emptyList();}
				boolean[] claimed=new boolean[calledLoci.size()];
				for(int[] ref : refLoci){
					int bestIdx=-1, bestOverlap=-1;
					for(int i=0; i<calledLoci.size(); i++){
						if(claimed[i]){continue;}
						int[] c=calledLoci.get(i);
						if(c[2]!=ref[2]){continue;}
						int ov=overlap(c[0], c[1], ref[0], ref[1]);
						if(ov>0 && ov>bestOverlap){bestOverlap=ov; bestIdx=i;}
					}
					if(bestIdx>=0){
						claimed[bestIdx]=true;
						int[] c=calledLoci.get(bestIdx);
						final boolean sExact, eExact;
						if(ref[2]>=0){sExact=(c[0]==ref[0]); eExact=(c[1]==ref[1]);}
						else{sExact=(c[1]==ref[1]); eExact=(c[0]==ref[0]);}
						if(sExact){startExact++;}
						if(eExact){stopExact++;}
						if(sExact && eExact){bothExact++;}
						matched++;
					}else{
						unmatchedRef++;
					}
				}
			}
		}

		final int totalRef=matched+unmatchedRef;
		System.out.println("Genomes with a matched reference: "+genomesProcessed+" / "+tids.size());
		System.out.println("Total reference tRNA loci: "+totalRef);
		System.out.println("Matched (overlap-matched, same-strand) loci: "+matched+" ("
			+TrnaReportIO.ratio(matched, totalRef)+" recall)");
		System.out.println("Unmatched reference loci (false negatives): "+unmatchedRef);
		System.out.println();
		System.out.printf("both-exact: %d / %d = %s%n", bothExact, matched, TrnaReportIO.ratio(bothExact, matched));
		System.out.printf("5'-exact (start): %d / %d = %s%n", startExact, matched, TrnaReportIO.ratio(startExact, matched));
		System.out.printf("3'-exact (stop): %d / %d = %s%n", stopExact, matched, TrnaReportIO.ratio(stopExact, matched));
		System.out.println();
		System.out.printf("both-exact (of total ref, i.e. accounts for FNs too): %s%n", TrnaReportIO.ratio(bothExact, totalRef));
	}

	private static String extractTid(String contig){
		String[] split=contig.split("\\|");
		return split.length>=2 ? split[1] : null;
	}

	private static int overlap(int a1, int a2, int b1, int b2){
		return Math.max(0, Math.min(a2, b2)-Math.max(a1, b1)+1);
	}
}
