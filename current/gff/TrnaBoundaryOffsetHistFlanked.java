package gff;

import java.io.*;
import java.util.*;

/**
 * ONE-OFF diagnostic, not a shipped feature. Histograms signed outward tRNA
 * start/stop offsets using the full ~2M-record leak-fixed flanked training
 * corpus as ground truth (each record's true tRNA span is lflank+1 ..
 * length-rflank, from CutGff's own lflank=/rflank= header fields), instead of
 * the smaller 203-genome benchmark's overlap-matched external references.
 * Much larger N for a statistically robust boundary-offset distribution.
 * Delete once this question is fully absorbed into the boundary-NN plan.
 *
 * Usage: java gff.TrnaBoundaryOffsetHistFlanked <flankedCorpusFasta> <calledGff>
 * calledGff must be callgenes.sh output run directly on flankedCorpusFasta
 * (one record = one "contig"; contig IDs in the GFF are the first
 * whitespace-delimited token of each FASTA header, same truncation CallGenes
 * itself applies -- verified directly against real output before writing this).
 */
public class TrnaBoundaryOffsetHistFlanked {

	public static void main(String[] args) throws IOException {
		if(args.length!=2){
			throw new IllegalArgumentException("Usage: TrnaBoundaryOffsetHistFlanked <flankedCorpusFasta> <calledGff>");
		}
		String fastaPath=args[0];
		String calledPath=args[1];

		Map<String,int[]> truth=parseTruth(fastaPath); // id -> {lflank, rflank, totalLen}
		System.err.println("Truth records parsed: "+truth.size());

		Map<String,List<int[]>> calledByContig=TrnaReportIO.parseGff(calledPath, false);
		System.err.println("Contigs with >=1 called tRNA: "+calledByContig.size());

		TreeMap<Integer,Integer> startHist=new TreeMap<Integer,Integer>();
		TreeMap<Integer,Integer> stopHist=new TreeMap<Integer,Integer>();
		int matched=0, missed=0;

		for(Map.Entry<String,int[]> e : truth.entrySet()){
			String id=e.getKey();
			int[] t=e.getValue();
			int trueStart=t[0]+1; // lflank+1, 1-based
			int trueEnd=t[2]-t[1]; // totalLen - rflank
			List<int[]> calls=calledByContig.get(id);
			if(calls==null || calls.isEmpty()){missed++; continue;}
			int bestIdx=-1, bestOverlap=-1;
			for(int i=0; i<calls.size(); i++){
				int[] c=calls.get(i);
				int ov=overlap(c[0], c[1], trueStart, trueEnd);
				if(ov>bestOverlap){bestOverlap=ov; bestIdx=i;}
			}
			int[] c=calls.get(bestIdx);
			int startOff=trueStart-c[0];
			int stopOff=c[1]-trueEnd;
			bump(startHist, startOff);
			bump(stopHist, stopOff);
			matched++;
		}

		System.out.println("Matched: "+matched+"  Missed (no call on this record): "+missed);
		printHist("START (5')", startHist, matched);
		printHist("STOP (3')", stopHist, matched);
	}

	private static Map<String,int[]> parseTruth(String path) throws IOException {
		Map<String,int[]> map=new HashMap<String,int[]>();
		String id=null;
		int lflank=0, rflank=0, length=0;
		try(BufferedReader reader=new BufferedReader(new FileReader(path))){
			long lineNumber=0;
			for(String line=reader.readLine(); line!=null; line=reader.readLine()){
				lineNumber++;
				if(line.isEmpty()){continue;}
				if(line.charAt(0)=='>'){
					if(id!=null){putTruth(map, path, id, lflank, rflank, length);}
					String[] header=line.substring(1).trim().split("\\s+");
					id=header[0];
					String location=path+":"+lineNumber;
					if(id.isEmpty()){throw new IOException("Missing FASTA identifier at "+location);}
					lflank=parseIntField(header, "lflank=", location);
					rflank=parseIntField(header, "rflank=", location);
					length=0;
				}else{
					if(id==null){throw new IOException("Missing FASTA header at "+path+":"+lineNumber);}
					length+=line.trim().length();
				}
			}
		}
		if(id!=null){putTruth(map, path, id, lflank, rflank, length);}
		return map;
	}

	private static void putTruth(Map<String,int[]> map, String path, String id, int left, int right,
			int length) throws IOException {
		if((long)left+right>=length){
			throw new IOException("Flanks leave no span for record "+id+" in "+path);
		}
		map.put(id, new int[]{left, right, length});
	}

	/** Reads one of the nonnegative flank lengths appended by CutGff. */
	private static int parseIntField(String[] header, String key, String location) throws IOException {
		for(int i=1; i<header.length; i++){
			if(header[i].startsWith(key)){
				try{
					int value=Integer.parseInt(header[i].substring(key.length()));
					if(value<0){throw new IOException("Negative "+key+" at "+location);}
					return value;
				}catch(NumberFormatException e){
					throw new IOException("Invalid "+key+" at "+location, e);
				}
			}
		}
		throw new IOException("Missing "+key+" at "+location);
	}

	private static int overlap(int a1, int a2, int b1, int b2){
		return Math.max(0, Math.min(a2, b2)-Math.max(a1, b1)+1);
	}

	private static void bump(TreeMap<Integer,Integer> hist, int offset){
		Integer v=hist.get(offset);
		hist.put(offset, v==null ? 1 : v+1);
	}

	private static void printHist(String label, TreeMap<Integer,Integer> hist, int total){
		System.out.println();
		System.out.println("=== "+label+" offset histogram (positive extends outward) ===");
		int within1=0, within2=0, within4=0; long sumAbs=0;
		int minOff=Integer.MAX_VALUE, maxOff=Integer.MIN_VALUE;
		for(Map.Entry<Integer,Integer> e : hist.entrySet()){
			int off=e.getKey(), c=e.getValue();
			if(Math.abs(off)<=1){within1+=c;}
			if(Math.abs(off)<=2){within2+=c;}
			if(Math.abs(off)<=4){within4+=c;}
			sumAbs+=(long)Math.abs(off)*c;
			minOff=Math.min(minOff, off);
			maxOff=Math.max(maxOff, off);
		}
		for(int off=Math.max(minOff,-10); off<=Math.min(maxOff,10); off++){
			Integer c=hist.get(off);
			System.out.println((off>=0?"+":"")+off+"\t"+(c==null?0:c));
		}
		long tailBelow=0, tailAbove=0;
		for(Map.Entry<Integer,Integer> e : hist.entrySet()){
			if(e.getKey()<-10){tailBelow+=e.getValue();}
			if(e.getKey()>10){tailAbove+=e.getValue();}
		}
		if(tailBelow>0){System.out.println("< -10\t"+tailBelow);}
		if(tailAbove>0){System.out.println("> +10\t"+tailAbove);}
		System.out.println("range: "+(hist.isEmpty() ? "N/A" : "["+minOff+", "+maxOff+"]"));
		System.out.printf("within +-1bp: %d / %d = %s%n", within1, total, TrnaReportIO.ratio(within1, total));
		System.out.printf("within +-2bp: %d / %d = %s%n", within2, total, TrnaReportIO.ratio(within2, total));
		System.out.printf("within +-4bp: %d / %d = %s%n", within4, total, TrnaReportIO.ratio(within4, total));
		System.out.printf("mean |offset|: %s%n", TrnaReportIO.ratio(sumAbs, total));
	}
}
