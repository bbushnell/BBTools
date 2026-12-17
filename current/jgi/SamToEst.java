package jgi;


import java.io.File;
import java.io.PrintStream;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;

import align2.BBMap;
import dna.Data;
import dna.Scaffold;
import fileIO.ByteFile;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import fileIO.TextStreamWriter;
import parse.LineParser1;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.KillSwitch;
import shared.Shared;
import shared.Tools;
import stream.Read;
import stream.SamLine;
import structures.LongList;
import tracker.ReadStats;

/**
 * Processes SAM files of mapped ESTs (Expressed Sequence Tags).
 * Reports how completely EST reads align to reference scaffolds.
 * <p>
 * Existing SAM/BAM input is read directly through the BBTools file layer.  FASTA/FASTQ
 * input is first aligned with BBMap using its ordered flag, then processed as SAM text.  Records belonging
 * to the same normalized EST name must be contiguous; query names ending in "_part_"
 * plus 1-5 digits and a nonempty prefix are grouped with that prefix.
 * </p>
 * <p>
 * Only non-secondary records are accepted unless {@link #USE_SECONDARY} is true.
 * Reference scaffold counts come from leading {@code @SQ} header lines, with
 * duplicate rows counted separately; later {@code @SQ} lines are parsed without
 * changing the reference totals.  The output counts accepted EST groups, whole EST
 * lengths assigned by matching-base thresholds to all/most/some/zero buckets,
 * groups that overlap multiple references in addition to their main bucket, and
 * D/N CIGAR runs at least {@link #minIntron} bases long.
 * </p>
 * @author Brian Bushnell
 * @date Sep 27, 2013
 */
public class SamToEst{
	
	/**
	 * Parses arguments, defaults the output report to stdout, and processes one input.
	 */
	public static void main(String[] args){
		
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, new Object(){}.getClass().getEnclosingClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
			ByteFile.FORCE_MODE_BF2=true;
		}
		
		ReadWrite.USE_UNPIGZ=true;
		
		String est=null, stats=null, ref=null, sam=null;
		float fractionForAllCaptured=0.98f;
		
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			
			if(Parser.parseCommonStatic(arg, a, b)){
				//do nothing
			}else if(Parser.parseZip(arg, a, b)){
				//do nothing
			}else if(Parser.parseQuality(arg, a, b)){
				//do nothing
			}else if(a.equals("in") || a.equals("input") || a.equals("in1") || a.equals("sam")){
				sam=b;
			}else if(a.equals("out") || a.equals("output") || a.equals("stats")){
				stats=b;
			}else if(a.equals("ref")){
				ref=b;
			}else if(a.equals("est")){
				est=b;
			}else if(a.equals("fraction")){
				fractionForAllCaptured=Float.parseFloat(b);
			}else if(a.equals("append") || a.equals("app")){
				append=ReadStats.append=Parse.parseBoolean(b);
			}else if(a.equals("overwrite") || a.equals("ow")){
				overwrite=Parse.parseBoolean(b);
			}else if(sam==null && i==0 && Tools.looksLikeInputStream(arg)){
				sam=arg;
			}else if(stats==null && i==1 && !arg.contains("=")){
				stats=arg;
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
				//				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}
		
		{//Process parser fields
			Parser.processQuality();
		}
		
		if(stats==null){stats="stdout";}
		SamToEst ste=new SamToEst(sam, stats, ref, est, fractionForAllCaptured);
		ste.process();
		
		//Close the print stream if it was redirected
		Shared.closeStream(outstream);
	}
	
	/**
	 * Creates a converter for an already selected input, report path, metadata paths,
	 * and all-bases matching threshold.  A null report path suppresses report writing.
	 */
	public SamToEst(String in_, String stats_, String ref_, String est_, float fractionForAll_){
		in=in_;
		stats=stats_;
		ref=ref_;
		estFile=est_;
		fractionForAll=fractionForAll_;
	}
	
	/**
	 * Aligns FASTA/FASTQ EST input with BBMap when {@link #in} is not already SAM/BAM.
	 */
	private void align(){
		FileFormat ff=FileFormat.testInput(in, FileFormat.SAM, null, false, false);
		if(ff==null || ff.samOrBam() || (!ff.fastq() && !ff.fasta())){return;}
		String sam=in+".mapped.sam.gz";
		String[] args=new String[]{"in="+in, "ref="+ref, "out="+sam, 
			"k=13", "maxindel=100000", "customtag", "ordered", "nodisk"};
		BBMap.main(args);
		in=sam;
		ranBBMap=true;
	}
	
	/**
	 * Reads headers and accepted alignment records into this instance's existing
	 * counters, accumulates contiguous normalized-name EST groups, and writes the
	 * final summary report when {@link #stats} is non-null.
	 */
	public void process(){
		align();
		HashMap<String, EST> table=new HashMap<String, EST>(initialSize);
		ByteFile tf=ByteFile.makeByteFile(in, true);
		LineParser1 lp=new LineParser1('\t');
		byte[] line=null;
		
		String program=null;
		String version=null;
		
		boolean bbmap=false;
		float bbversion=-1;
		
		for(line=tf.nextLine(); line!=null && line[0]=='@'; line=tf.nextLine()){
			lp.set(line);
			//Header type is field 0; Scaffold reads the following tags.
			final String a=lp.parseString(0);
			
			if(a.equals("@SQ")){
				Scaffold sc=new Scaffold(lp);
//				assert(!table.containsKey(sc.name)) : "\nDuplicate scaffold name!\n"+sc+"\n\n"+table.get(sc.name);
//				table.put(sc.name, sc);
				refBases+=sc.length;
				refCount++;
			}else if(a.equals("@PG")){
				lp.set(line);
				for(int i=1, terms=lp.terms(); i<terms; i++){
					String s=lp.parseString(i);
					if(s.startsWith("PN:")){
						String s2=s.substring(3);
						if(s2.equalsIgnoreCase("bbmap") || s2.startsWith("BBMap")){bbmap=true;}
						if(program==null){program=Data.forceIntern(s.substring(3));}
					}else if(s.startsWith("VN:")){
						if(bbmap && bbversion<0){bbversion=Float.parseFloat(s.substring(3));}
						if(version==null){version=Data.forceIntern(s.substring(3));}
					}
				}
			}else if(a.equals("@RG")){
				//Do nothing
			}else if(a.equals("@HD")){
				//Do nothing
			}else if(a.equals("@CO")){
				//Do nothing
			}else{
//				assert(false) : line;
			}
		}
		
		EST current=null;
		boolean err=false;
		for(; line!=null; line=tf.nextLine()){
			
			if(line.length==0){
				
			}else if(line[0]=='@'){
				if(!err){
					outstream.println("Unexpected header line: "+line);
					outstream.println("This should not cause problems, and is probably due to concatenated sam files.\n" +
							"Supressing future unexpected header warnings.");
					err=true;
				}
				
				if(Tools.startsWith(line, "@SQ")){
					Scaffold sc=new Scaffold(lp.set(line));
//					if(!table.containsKey(sc.name)){
//						table.put(sc.name, sc);
//						refBases+=sc.length;
//						refCount++;
//					}
				}
			}else{
				
				SamLine sl=new SamLine(lp.set(line));
				if(USE_SECONDARY || sl.nonSecondary()){
					
					if(sl.mapped() && sl.cigar!=null){
						String cigar=sl.cigar;
						if(cigar.contains("D") || cigar.contains("N")){
							int len=0;
							for(int i=0; i<cigar.length(); i++){
								char c=cigar.charAt(i);
								if(Tools.isDigit(c)){
									len=(len*10)+(c-'0');
								}else{
									if(c=='D' || c=='N'){
										introns.increment(len, 1);
									}
									len=0;
								}
							}
						}
					}
					
//					final Scaffold scaf=table.get(new String(sl.rname()));
//					assert(scaf!=null) : "Can't find "+new String(sl.rname());
//					final int a=Tools.max(sl.start(), 0);
//					final int b=Tools.min(sl.stop2(), scaf.length-1);
//					scaf.basehits+=(b-a+1);
					String name=sl.qname;
					int x=name.lastIndexOf('_');
					//Strip a trailing _part_N token after a nonempty prefix for grouping;
					//the parsed part number is historical.
					int part=1;
//					if(x>0){
					if(x>5 && name.charAt(x-5)=='_' && name.charAt(x-4)=='p' && name.charAt(x-3)=='a' && name.charAt(x-2)=='r' && name.charAt(x-1)=='t'){
						int partlen=name.length()-x-1;
						if(partlen>0 && partlen<6){
							int p2=0;
							for(int i=x+1; i<name.length(); i++){
								char c=name.charAt(i);
								int c2=c-'0';
								if(c2<0 || c2>9){
									p2=-1;
									break;
								}
							}
							if(p2>-1){
								part=p2;
								name=name.substring(0, x-5);
//								name=name.substring(0, x);
//								if(current!=null && !current.name.equals(name)){
//									//Special case test for sequences that already end with underscore number
//									if(name.length()>current.name.length()+1 && name.startsWith(current.name) && name.charAt(current.name.length())=='_'){
//										boolean specialCase=true;
//										for(int i=x+1; i<name.length(); i++){
//											char c=name.charAt(i);
//											int c2=c-'0';
//											if(c2<0 || c2>9){
//												specialCase=false;
//												break;
//											}
//										}
//										if(specialCase){name=current.name;}
//									}
//								}
							}else{
//								assert(false) : x+"\t"+p2+"\t"+name;
							}
						}else{
//							assert(false) : x+"\t"+name;
						}
					}else{
//						assert(false) : x+"\t"+name;
					}
					if(current==null || !current.name.equals(name)){
//						assert(part==1) : "Sam file must be in input order.  Run BBMap with the 'ordered' flag.\n"+part+"\n"+sl.qname;
						if(current!=null){addEst(current);}
						current=new EST(name);
					}
					current.add(sl);
				}
			}
		}
		if(current!=null){addEst(current);}
		tf.close();
		
		if(stats!=null){
			final TextStreamWriter tsw=new TextStreamWriter(stats, overwrite, false, false);
			tsw.start();
			
//			numRef:              786
//			numEst:            30985
//			EST-good:          30312 (   97.83%)
//			EST-best:          30312 (   97.83%)
//			EST-miss:            379 (    1.22%)
//			EST-zero:            294 (    0.95%)
			
//			tsw.println("EST-good:\t"+good+"\t"++"");
//			tsw.println("EST-best:\t"+best+"\t"++"");
//			tsw.println("EST-miss:\t"+miss+"\t"++"");
//			tsw.println("EST-zero:\t"+zero+"\t"++"");
			
			boolean oldStyle=false;

			if(oldStyle){
				tsw.println("ref:\t"+ref);
				tsw.println("est:\t"+estFile);
				tsw.println("sam:\t"+in);

				tsw.println("numRef:\t"+refCount+"\t"+refBases);
				tsw.println("numEst:\t"+estCount+"\t"+estBases);
				tsw.println("type\t#ests\t%ests\t#bases\t%bases");
			}else{

				tsw.println("ref_file="+ref);
				tsw.println("est_file="+estFile);
				tsw.println("sam_file="+in);

				tsw.println("n_ref_scaffolds="+refCount);
				tsw.println("n_ref_bases="+refBases);
				tsw.println("n_est="+estCount);
				tsw.println("n_est_bases="+estBases);
				tsw.println("type\tn_est\tpct_est\tn_bases\tpct_bases");
			}
			
			double multE=100.0/estCount;
			double multB=100.0/estBases;

			double allBasesPct=multE*allBasesMapped;
			double mostBasesPct=multE*mostBasesMapped;
			double someBasesPct=multE*someBasesMapped;
			double noBasesPct=multE*noBasesMapped;
			double multiScaffoldPct=multE*multiScaffold;
			
			double allBasesPctB=multB*allBasesMappedB;
			double mostBasesPctB=multB*mostBasesMappedB;
			double someBasesPctB=multB*someBasesMappedB;
			double noBasesPctB=multB*noBasesMappedB;
			double multiScaffoldPctB=multB*multiScaffoldB;
			
			int min=0, max=0, median=0;
			long sum=0, count=0;
			for(int i=minIntron; i<introns.size; i++){
				long x=introns.get(i);
				if(x>0){
					if(min==0){min=i;}
					max=i;
					sum+=(i*x);
					count+=x;
				}
			}
			if(count>0){ //If there are any introns
				long half=(count+1)/2; //50th percentile of number of introns
				assert(half<=count);
				long count2=0; //Current sum of length
				for(int i=minIntron; count2<half; i++){
					long x=introns.get(i);
					if(x>0){
						count2+=x;
						median=i;
					}
				}
			}
			
			tsw.println("all:\t"+allBasesMapped+"\t"+Tools.format("%.4f%%", allBasesPct)+"\t"+allBasesMappedB+"\t"+Tools.format("%.4f%%", allBasesPctB));
			tsw.println("most:\t"+mostBasesMapped+"\t"+Tools.format("%.4f%%", mostBasesPct)+"\t"+mostBasesMappedB+"\t"+Tools.format("%.4f%%", mostBasesPctB));
			tsw.println("some:\t"+someBasesMapped+"\t"+Tools.format("%.4f%%", someBasesPct)+"\t"+someBasesMappedB+"\t"+Tools.format("%.4f%%", someBasesPctB));
			tsw.println("zero:\t"+noBasesMapped+"\t"+Tools.format("%.4f%%", noBasesPct)+"\t"+noBasesMappedB+"\t"+Tools.format("%.4f%%", noBasesPctB));
			tsw.println("multi:\t"+multiScaffold+"\t"+Tools.format("%.4f%%", multiScaffoldPct)+"\t"+multiScaffoldB+"\t"+Tools.format("%.4f%%", multiScaffoldPctB));
//			tsw.println("numIntrons:\t"+count);
//			tsw.println("minIntron:\t"+min);
//			tsw.println("maxIntron:\t"+max);
//			tsw.println("medIntron:\t"+median);
//			tsw.println("avgIntron:\t"+(long)(sum/(double)(Tools.max(count, 1))));
			tsw.println("introns\tmin\tmax\tmedian\taverage");
			tsw.println(count+"\t"+min+"\t"+max+"\t"+median+"\t"+Tools.format("%.1f", (sum/(double)(Tools.max(count, 1)))));

			tsw.poisonAndWait();
		}
		if(ranBBMap && deleteTemp){new File(in).delete();}
	}

	/**
	 * Adds one complete EST group to the report counters.
	 */
	private void addEst(EST est){
//		outstream.println("\n"+est);
		estCount++;
		partCount+=est.parts;
		estBases+=est.length;
		estBasesMapped+=est.mappedLength;
		partCountMapped+=est.mappedParts;
		
		for(int i=0; i<est.msdicn.length; i++){
			msdicnOverall[i]+=est.msdicn[i];
		}
		
		if(est.scafnames.size()>1){
			multiScaffold++;
			multiScaffoldB+=est.length;
		}
		
		if(est.mappedParts==est.parts){
//			outstream.print("A");
			allPartsMapped++;
		}else if(est.mappedParts>=Tools.max(1, est.parts/2)){
//			outstream.print("B");
			mostPartsMapped++;
		}else if(est.mappedParts>0){
//			outstream.print("C");
			somePartsMapped++;
		}else{
//			outstream.print("D");
			noPartsMapped++;
		}
		
		//Base columns add the whole EST length to one bucket: all uses
		//match>=length*fractionForAll, most uses match>=length/2 with
		//integer division, and some uses match>0.
		int match=est.match();
		if(match>=(est.length*fractionForAll)){
//			outstream.print("E");
			allBasesMapped++;
			allBasesMappedB+=est.length;
		}else if(match>=est.length/2){
//			outstream.print("F");
			mostBasesMapped++;
			mostBasesMappedB+=est.length;
		}else if(match>0){
//			outstream.print("G");
			someBasesMapped++;
			someBasesMappedB+=est.length;
		}else{
//			outstream.print("H");
			noBasesMapped++;
			noBasesMappedB+=est.length;
		}
	}
	
	/** Minimum match fraction for assigning an EST to the all-bases bucket. */
	public final float fractionForAll;
	/** Input path, or the temporary BBMap SAM path after FASTA/FASTQ alignment. */
	public String in;
	/** Output stats path. */
	public final String stats;
	/** Reference path used by BBMap for FASTA/FASTQ input and echoed to the report. */
	public final String ref;
	/** EST path echoed to the report. */
	public final String estFile;
	/** True after this invocation generated {@link #in} by running BBMap. */
	public boolean ranBBMap=false;
	/** Attempt to delete the temporary BBMap SAM when this invocation generated it. */
	public boolean deleteTemp=true;
	
	/** Sum of lengths from leading @SQ header lines. */
	public long refBases=0;
	/** Sum of accepted EST group lengths. */
	public long estBases=0;
	/** Sum of full SEQ lengths for mapped, accepted EST records. */
	public long estBasesMapped=0;

	/** Number of reference scaffolds from leading @SQ header lines. */
	public long refCount=0;
	/** Number of accepted EST groups. */
	public long estCount=0;
	/** Number of accepted records in those EST groups. */
	public long partCount=0;
	/** Number of mapped accepted records in those EST groups. */
	public long partCountMapped=0;
	
	/** Legacy-unused EST classification counters. */
	public long good=0, best=0, miss=0, zero=0;
	/** EST groups and bases that overlap more than one reference, reported in addition to the main buckets. */
	public long multiScaffold=0, multiScaffoldB=0;
	/** EST-group buckets by mapped part count. */
	public long allPartsMapped=0, mostPartsMapped=0, somePartsMapped=0, noPartsMapped=0;
	/** EST-group buckets by matched base count. */
	public long allBasesMapped=0, mostBasesMapped=0, someBasesMapped=0, noBasesMapped=0;
	/** Whole EST lengths assigned to the matched-base buckets. */
	public long allBasesMappedB=0, mostBasesMappedB=0, someBasesMappedB=0, noBasesMappedB=0;
	/** Aggregate match/substitution/deletion/insertion/clip/N vector: m/S/D/I/(C,X,Y)/(N,R). */
	public long[] msdicnOverall=new long[6];
	/** Histogram of D/N CIGAR run lengths. */
	public LongList introns=new LongList(1);
	
	/** Initial capacity of the presently unused table allocated in process(). */
	public int initialSize=4096;
	/** Retained flag; not read by this class. */
	public boolean ADD_FROM_REF=true;
	/** If true, include secondary alignments in EST groups. */
	public boolean USE_SECONDARY=false;
	/** Minimum D/N CIGAR run length included in intron statistics. */
	public static int minIntron=10;
	/** Allows overwriting the report path. */
	public static boolean overwrite=true;
	/** Parsed for compatibility; the main report writer is constructed with append disabled. */
	public static boolean append=false;
//	public HashMap<String, EST> //Only needed if sam file is unordered.
	
	/** Diagnostic stream supplied by the pre-parser. */
	static PrintStream outstream=System.err;
	
	/**
	 * One contiguous group of accepted SAM records sharing a normalized EST name.
	 */
	public static class EST{
		
		/** Creates a contiguous group for one normalized EST name. */
		public EST(String name_){
			name=name_;
			outstream.println("New EST: "+name);
		}
		
		/** Adds one accepted SAM alignment to this EST group. */
		public void add(SamLine sl){
			outstream.println("Adding samline "+sl.qname+" to EST "+name);
			parts++;
//			length+=sl.seq.length();
			length+=sl.seq.length;
			if(sl.mapped()){
//				mappedLength+=sl.seq.length();
				mappedLength+=sl.seq.length;
				mappedParts++;
				if(sl.cigar!=null){
					String matchTag=sl.matchTag();
					
					int[] temp;
					if(matchTag==null){
						temp=SamLine.cigarToMsdic(sl.cigar);
					}else{
						temp=Read.matchToMsdicn(matchTag.getBytes());
					}
					for(int i=0; i<temp.length; i++){
						msdicn[i]+=temp[i];
					}
				}
				if(sl.rname()!=null){
					scafnames.add(new String(sl.rname()));
				}
			}
		}
		
		/** Returns the number of matching bases in this EST group. */
		public int match(){return msdicn[0];}
		
		/** Formats this group for debug output. */
		@Override
		public String toString(){
			StringBuilder sb=new StringBuilder();
			sb.append(name).append('\t');
			sb.append(length).append('\t');
			sb.append(mappedLength).append('\t');
			sb.append(parts).append('\t');
			sb.append(mappedParts).append('\t');
			sb.append(Arrays.toString(msdicn)).append('\t');
			sb.append(scafnames).append('\t');
			return sb.toString();
		}
		
		/** Normalized group name after any trailing _part_N suffix is stripped. */
		final String name;
		/** Total full SEQ length and full SEQ length in mapped records. */
		int length=0, mappedLength=0;
		/** Accepted record count and mapped accepted record count. */
		int parts=0, mappedParts=0;
		/** Distinct reference names from mapped records in this EST group. */
		HashSet<String> scafnames=new HashSet<String>(4);
		
		/** Per-group m/S/D/I/(C,X,Y)/(N,R) vector. */
		int[] msdicn=KillSwitch.allocInt1D(6);
		
	}
	
}
