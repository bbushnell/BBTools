package ddl;

import static ddl.DDLSSULoader.addRiboReferences;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.concurrent.atomic.AtomicLong;

import bin.GeneTools;
import cardinality.DynamicDemiLog;
import parse.Parse;
import parse.Parser;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import idaligner.QuantumAligner;
import prok.ProkObject;
import server.ServerTools;
import shared.Resources;
import shared.Shared;
import structures.StringNum;
import shared.Timer;
import shared.Tools;
import stream.Read;
import stream.StreamerFactory;
import structures.ByteBuilder;
import structures.IntList;

/**
 * SSU-specific comparison tool.  Compares 16S/18S ribosomal sequences
 * against a pre-built SSU reference database using DDL sketching.
 *
 * Two modes:
 *   Default: input sequences are assumed to be SSUs.  Each is classified
 *     as 16S or 18S by alignment against consensus sequences.
 *   Call mode: input is genomic sequence.  Gene-calling finds SSUs,
 *     potentially multiple per contig.
 *
 * @author Noire, Brian Bushnell
 * @date May 19, 2026
 */
public class SSUCompare {

	public static void main(String[] args){
		if(args.length<1){
			System.err.println("Usage: SSUCompare <ssu1.fa> [ssu2.fa ...] ref=<ssu_ddls.tsv> [records=5]");
			System.err.println("   or: SSUCompare <genome.fa> call ref=<ssu_ddls.tsv>");
			System.exit(1);
		}

		int k=19, buckets=128, maxRecords=5, minHits=DEFAULT_MIN_HITS, buffer=0;
		boolean useIndex=true, callMode=false, alignSSU=true, banSelf=false;
		boolean local=false, loud=false, callSetByUser=false;
		String address=null;
		String refFile=null, ref16sFile=null, ref18sFile=null, refITSFile=null, queryFile=null;
		String lookupName=null;
		int lookupTid=-1;
		int typeMask=0;
		String literal=null;
		ArrayList<String> inFiles=new ArrayList<>();
		DDLFormatter formatter=new DDLFormatter();
		formatter.printRank=true;
		formatter.printQLen=true;
		formatter.printRLen=true;
		Parser parser=new Parser();
		DynamicDemiLog.setExponent(4);

		for(int i=0; i<args.length; i++){
			String[] split=Parse.splitOnFirst(args[i], '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(a.equals("name") || a.equals("organism")){lookupName=b;}
			else if((a.equals("tid") || a.equals("taxid")) && b!=null){lookupTid=Integer.parseInt(b);}
			else if(formatter.parse(args[i], a, b)){/* handled */}
			else if(a.equals("k")){k=Integer.parseInt(b);}
			else if(a.equals("exponent") || a.equals("ebits")){DynamicDemiLog.setExponent(Integer.parseInt(b));}
			else if(a.equals("buckets")){buckets=Integer.parseInt(b);}
			else if(a.equals("ref")){refFile=b;}
			else if(a.equals("ref16s") || a.equals("ref16")){ref16sFile=b;}
			else if(a.equals("ref18s") || a.equals("ref18")){ref18sFile=b;}
			else if(a.equals("refits") || a.equals("itsref")){refITSFile=b;}
			else if(a.equals("literal")){literal=b;}
			else if(a.equals("its")){typeMask|=1<<DDLRecord.RIBO_ITS;}
			else if(a.equals("16s")){typeMask|=1<<DDLRecord.RIBO_16S;}
			else if(a.equals("18s")){typeMask|=1<<DDLRecord.RIBO_18S;}
			else if(a.equals("ssu")){typeMask|=(1<<DDLRecord.RIBO_16S)|(1<<DDLRecord.RIBO_18S);}
			else if(a.equals("qf") || a.equals("queryfile")){queryFile=b;}
			else if(a.equals("records") || a.equals("maxrecords")){maxRecords=Integer.parseInt(b);}
			else if(a.equals("minhits")){minHits=Integer.parseInt(b);}
			else if(a.equals("buffer")){buffer=Integer.parseInt(b);}
			else if(a.equals("index")){useIndex=Parse.parseBoolean(b);}
				else if(a.equals("csr") || a.equals("ddlcsr") || a.equals("packedindex")){DDLIndexBase.USE_CSR=Parse.parseBoolean(b);}
				else if(a.equals("csr2") || a.equals("index2") || a.equals("packed2")){DDLIndexBase.USE_CSR2=Parse.parseBoolean(b);}
			else if(a.equals("call") || a.equals("callssu")){callMode=Parse.parseBoolean(b); callSetByUser=true;}
			else if(a.equals("align") || a.equals("alignssu")){alignSSU=Parse.parseBoolean(b);}
			else if(a.equals("banself")){banSelf=Parse.parseBoolean(b);}
			else if(a.equals("loud")){loud=Parse.parseBoolean(b);}
			else if(a.equals("address")){address=b;}
			else if(a.equals("local")){local=Parse.parseBoolean(b);}
			else if(a.equals("server")){local=!Parse.parseBoolean(b);}
			else if(a.equals("in")){inFiles.add(b);}
			else if(parser.parse(args[i], a, b)){/* handled */}
			else if(!a.startsWith("-") && (b==null || new File(args[i]).isFile())){inFiles.add(args[i]);}
		}

		int threads=Shared.threads();

		if(!DynamicDemiLog.blacklistExists()){
			String blPath=dna.Data.findPath("?riboDDLBlacklist.fa.gz", false);
			if(blPath!=null){DynamicDemiLog.loadBlacklist(blPath, k);}
		}

		if(!callMode && !callSetByUser && queryFile==null && lookupName==null && lookupTid<0 && literal==null && !inFiles.isEmpty()){
			if(hasLongSequence(inFiles)){
				System.err.println("WARNING: Input contains sequences longer than "+MAX_SSU_LEN+"bp.");
				System.err.println("Switching to gene-calling mode. Use call=f to force SSU mode.");
				callMode=true;
			}
		}

		if(!local && address==null && refFile==null && ref16sFile==null && ref18sFile==null && refITSFile==null){
			address=DEFAULT_ADDRESS;
		}
		if(address!=null && !local){
			if(lookupName!=null || lookupTid>=0){
				sendLookupToServer(address, lookupName, lookupTid, typeMask, formatter);
			}else if(queryFile!=null){
				throw new IllegalArgumentException("Prebuilt DDL query files (qf=) require local=t and a local reference database");
			}else if(literal!=null){
				sendLiteralToServer(address, literal, maxRecords, minHits, buffer, formatter);
			}else{
				sendToServer(inFiles, address, callMode, maxRecords, minHits, buffer, formatter);
			}
			return;
		}

		if(refFile==null && ref16sFile==null && ref18sFile==null && refITSFile==null){
			refFile=Resources.find("?riboSketchDDL.tsv.gz");
		}

		if(lookupName!=null || lookupTid>=0){
			lookupMode(refFile, ref16sFile, ref18sFile, refITSFile, lookupName, lookupTid, typeMask, k, threads, formatter);
			return;
		}

		if(queryFile==null && inFiles.isEmpty() && literal==null){
			System.err.println("ERROR: no input files, queryfile, or literal specified.");
			System.exit(1);
		}

		formatter.useAlignmentANI=true;
		formatter.printSSU=false;
		formatter.printBases=false;
		formatter.printCompleteness=false;
		formatter.printQueryName=false;
		formatter.printType=true;
		formatter.printFile=true;
		formatter.printContig=true;
		formatter.printStart=true;
		formatter.printStrand=true;

		run(inFiles, queryFile, literal, refFile, ref16sFile, ref18sFile, refITSFile, k, buckets, maxRecords, buffer, minHits, useIndex, callMode, alignSSU, banSelf, threads, loud, formatter);
	}

	private static void run(ArrayList<String> inFiles, String queryFile, String literal, String refPath, String ref16sPath, String ref18sPath, String refITSPath,
			int k, int buckets, int maxRecords, int buffer, int minHits, boolean useIndex, boolean callMode,
			boolean alignSSU, boolean banSelf, int threads, boolean loud, DDLFormatter formatter){
		Timer t=new Timer();
		if(loud){System.err.println("SSUCompare: "+(callMode ? "call" : "ssu")+" mode  threads="+threads
			+"  k="+k+"  exponent="+DynamicDemiLog.exponentBits()+"  buckets="+buckets);}

		/* --- Load refs --- */

		long ts=System.nanoTime();
		ArrayList<DDLRecord> refs=new ArrayList<>();
		map.IntObjectMap<byte[]>[] maps=DDLSSULoader.loadSSUMapsDefaults();
		map.IntObjectMap<byte[]> map16=maps[0], map18=maps[1];
		map.IntObjectMap<byte[]> mapITS=DDLSSULoader.loadITSMapDefault();

		if(ref16sPath!=null || ref18sPath!=null){
			addRiboReferences(refs, ref16sPath, k, threads, map16, DDLRecord.RIBO_16S);
			addRiboReferences(refs, ref18sPath, k, threads, map18, DDLRecord.RIBO_18S);
		}else if(refPath!=null){
			System.err.println("Loading references from "+refPath+"...");
			refs=DDLLoaderMT.loadFile(refPath, k, threads);
			int a16=0, a18=0, aITS=0;
			for(DDLRecord rec : refs){
				if(rec.taxID<=0){continue;}
				boolean isITS=(rec.filename!=null && (rec.filename.contains("its") || rec.filename.contains("ITS")));
				boolean is16S=(rec.filename!=null && rec.filename.contains("16S"));
				boolean is18S=(rec.filename!=null && rec.filename.contains("18S"));
				if(isITS && mapITS!=null){
					byte[] seq=mapITS.get(rec.taxID);
					if(seq!=null){rec.rITS=seq; aITS++;}
				}else if(is16S && map16!=null){
					byte[] seq=map16.get(rec.taxID);
					if(seq!=null){rec.r16S=seq; a16++;}
				}else if(is18S && map18!=null){
					byte[] seq=map18.get(rec.taxID);
					if(seq!=null){rec.r18S=seq; a18++;}
				}else if(map16!=null){
					byte[] seq=map16.get(rec.taxID);
					if(seq!=null){rec.r16S=seq; a16++;}
					else if(map18!=null){
						seq=map18.get(rec.taxID);
						if(seq!=null){rec.r18S=seq; a18++;}
					}
				}
			}
			System.err.println("Attached "+a16+" 16S, "+a18+" 18S, "+aITS+" ITS sequences to "+refs.size()+" refs.");
		}

		addRiboReferences(refs, refITSPath, k, threads, mapITS, DDLRecord.RIBO_ITS);
		long tRefLoad=System.nanoTime()-ts;
		System.err.println("Total: "+refs.size()+" reference DDLs in "+fmt(tRefLoad)+" seconds.");
		long tSSULoad=0;

		DDLIndexBase index=null;
		if(useIndex && !refs.isEmpty()){
			ts=System.nanoTime();
			index=DDLIndexBase.create(refs.get(0).ddl.buckets);
			index.addAll(refs, threads);
			long tIndex=System.nanoTime()-ts;
			System.err.println("Built index in "+fmt(tIndex)+" seconds.");
		}

		/* --- Load queries --- */

		ts=System.nanoTime();
		ArrayList<DDLRecord> queries;
		if(queryFile!=null){
			System.err.println("Loading pre-built queries from "+queryFile+"...");
			queries=DDLLoaderMT.loadFile(queryFile, k, threads);
			if(alignSSU){
				int qa16=0, qa18=0;
				for(DDLRecord rec : queries){
					if(rec.taxID<=0){continue;}
					boolean is16S=(rec.filename!=null && rec.filename.contains("16S"));
					boolean is18S=(rec.filename!=null && rec.filename.contains("18S"));
					if(is16S && map16!=null){
						byte[] seq=map16.get(rec.taxID);
						if(seq!=null){rec.r16S=seq; qa16++;}
					}else if(is18S && map18!=null){
						byte[] seq=map18.get(rec.taxID);
						if(seq!=null){rec.r18S=seq; qa18++;}
					}else if(map16!=null){
						byte[] seq=map16.get(rec.taxID);
						if(seq!=null){rec.r16S=seq; qa16++;}
						else if(map18!=null){
							seq=map18.get(rec.taxID);
							if(seq!=null){rec.r18S=seq; qa18++;}
						}
					}
				}
				System.err.println("Attached "+qa16+" 16S and "+qa18+" 18S to "+queries.size()+" queries.");
			}
		}else if(literal!=null){
			queries=loadLiteral(literal, k, buckets);
		}else if(callMode){
			queries=loadCallMode(inFiles, k, buckets, threads);
		}else{
			queries=loadSSUMode(inFiles, k, buckets);
		}
		long tQueryLoad=System.nanoTime()-ts;
		System.err.println("Loaded "+queries.size()+" SSU queries in "+fmt(tQueryLoad)+" seconds.");

		if(queries.isEmpty()){
			System.err.println("No SSU queries found.");
			t.stop();
			System.err.println("Total time: \t"+t);
			return;
		}

		/* --- Compare --- */

		final int nRefs=refs.size();
		final int nQueries=queries.size();

		@SuppressWarnings("unchecked")
		final ArrayList<DDLComparison>[] allResults=new ArrayList[nQueries];
		final AtomicLong nextQuery=new AtomicLong(0);
		final AtomicLong totalComparisons=new AtomicLong(0);

		ts=System.nanoTime();
		CompareThread[] workers=new CompareThread[Math.min(threads, nQueries)];
		for(int wi=0; wi<workers.length; wi++){
			workers[wi]=new CompareThread(queries, refs, nextQuery, allResults,
				nQueries, nRefs, k, maxRecords, buffer, minHits, index!=null, index,
				totalComparisons, alignSSU, banSelf);
		}
		CompareThread.startAndJoin(workers, nextQuery, nQueries);
		long tCompare=System.nanoTime()-ts;

		long totalAlignments=0;
		for(CompareThread w : workers){totalAlignments+=w.alignCountT;}
		System.err.println("Compared "+nQueries+" queries x "+nRefs+" refs in "+fmt(tCompare)+"s"
			+"  ("+totalAlignments+" SSU alignments inline)");

		/* --- Format --- */

		ts=System.nanoTime();
		ByteBuilder bb=new ByteBuilder();
		boolean json=formatter.format==DDLFormatter.FORMAT_JSON;
		if(json){formatter.jsonStart(bb);}else{formatter.header(bb);}
		for(int qi=0; qi<nQueries; qi++){
			if(allResults[qi]==null){continue;}
			int rank=0;
			for(DDLComparison c : allResults[qi]){
				if(c.equal<minHits){continue;}
				c.rank=++rank;
				formatter.format(c, bb);
			}
		}
		if(json){formatter.jsonEnd(bb);}
		DDLFormatter.writeResults(bb);
		long tFormat=System.nanoTime()-ts;

		t.stop();
		if(loud){
			System.err.println("\nSubphase timing:");
			System.err.println("  Ref load:      \t"+fmt(tRefLoad)+"s");
			System.err.println("  SSU attach:    \t"+fmt(tSSULoad)+"s");
			System.err.println("  Query load:    \t"+fmt(tQueryLoad)+"s  ("+nQueries+" queries)");
			System.err.println("  Compare+align: \t"+fmt(tCompare)+"s  ("+totalAlignments+" alignments)");
			System.err.println("  Format:        \t"+fmt(tFormat)+"s");
		}
		System.err.println("Total time: \t"+t);
	}

	/*--------------------------------------------------------------*/
	/*----------------     Lookup Mode              ----------------*/
	/*--------------------------------------------------------------*/

	private static void lookupMode(String refPath, String ref16sPath, String ref18sPath, String refITSPath, String lookupName, int lookupTid,
			int typeMask, int k, int threads, DDLFormatter formatter){
		ArrayList<DDLRecord> refs=new ArrayList<>();
		final boolean separateSSU=(ref16sPath!=null || ref18sPath!=null);
		map.IntObjectMap<byte[]>[] maps=(separateSSU || refPath!=null) ? DDLSSULoader.loadSSUMapsDefaults() : null;
		map.IntObjectMap<byte[]> mapITS=(!separateSSU || refITSPath!=null) ? DDLSSULoader.loadITSMapDefault() : null;
		if(separateSSU){
			addRiboReferences(refs, ref16sPath, k, threads, maps[0], DDLRecord.RIBO_16S);
			addRiboReferences(refs, ref18sPath, k, threads, maps[1], DDLRecord.RIBO_18S);
		}else if(refPath!=null){
			map.IntObjectMap<byte[]> map16=maps[0], map18=maps[1];
			System.err.println("Loading references from "+refPath+"...");
			refs=DDLLoaderMT.loadFile(refPath, k, threads);
			System.err.println("Loaded "+refs.size()+" refs.");
			for(DDLRecord rec : refs){
				if(rec.taxID<=0){continue;}
				boolean isITS=(rec.filename!=null && (rec.filename.contains("its") || rec.filename.contains("ITS")));
				if(isITS && mapITS!=null){
					byte[] seq=mapITS.get(rec.taxID); if(seq!=null){rec.rITS=seq;}
				}else{
					if(map16!=null){byte[] seq=map16.get(rec.taxID); if(seq!=null){rec.r16S=seq;}}
					if(rec.r16S==null && map18!=null){byte[] seq=map18.get(rec.taxID); if(seq!=null){rec.r18S=seq;}}
				}
			}
		}

		addRiboReferences(refs, refITSPath, k, threads, mapITS, DDLRecord.RIBO_ITS);
		IntList results=new IntList(4);
		if(lookupTid>=0){
			for(int i=0; i<refs.size(); i++){
				if(refs.get(i).taxID==lookupTid){results.add(i);}
			}
		}else{
			String key=lookupName.toLowerCase().replace(' ', '_');

			HashMap<String, IntList> fullNameMap=new HashMap<>();
			HashMap<String, IntList> abbrNameMap=new HashMap<>();
			for(int i=0; i<refs.size(); i++){
				DDLRecord rec=refs.get(i);
				if(rec.name==null){continue;}
				String full=rec.name.toLowerCase().replace(' ', '_');
				fullNameMap.computeIfAbsent(full, x -> new IntList(1)).add(i);
				String abbr=abbreviate(rec.name);
				if(abbr!=null){abbrNameMap.computeIfAbsent(abbr, x -> new IntList(1)).add(i);}
			}

			IntList matches=fullNameMap.get(key);
			if(matches==null){matches=abbrNameMap.get(key);}
			if(matches!=null){
				results.addAll(matches);
			}else{
				for(java.util.Map.Entry<String, IntList> e : fullNameMap.entrySet()){
					if(e.getKey().startsWith(key)){results.addAll(e.getValue());}
				}
			}
		}

		int reported=0;
		ByteBuilder bb=new ByteBuilder();
		bb.append("TID\tType\tName");
		if(formatter.printLineage){bb.append("\tLineage");}
		bb.append("\tSequence").nl();
		for(int i=0; i<results.size; i++){
			int index=results.get(i);
			DDLRecord rec=refs.get(index);
			// A separate reference declares the type even when its sequence is unavailable.
			int type=rec.reportedRiboType();
			if(typeMask!=0 && (typeMask&(1<<type))==0){continue;}
			reported++;
			bb.append(rec.taxID).tab();
			bb.append(DDLRecord.riboName(type)).tab();
			bb.append(rec.name!=null ? rec.name : "-");
			if(formatter.printLineage){bb.tab().append(rec.lineage!=null ? rec.lineage : "-");}
			bb.tab().append(DDLFormatter.seqString(rec));
			bb.nl();
		}
		if(reported==0){System.err.println("No matching records found.");return;}
		DDLFormatter.writeResults(bb);
		System.err.println("Found "+reported+" matching record(s).");
	}

	private static String abbreviate(String name){
		if(name==null || name.length()<3){return null;}
		String[] parts=name.toLowerCase().split("\\s+");
		if(parts.length<2){return null;}
		return parts[0].charAt(0)+"."+parts[1];
	}

	/*--------------------------------------------------------------*/
	/*----------------     Mode 1: SSU Input        ----------------*/
	/*--------------------------------------------------------------*/

	private static ArrayList<DDLRecord> loadSSUMode(ArrayList<String> inFiles, int k, int buckets){
		byte[] consensus16S=load16SConsensus();
		byte[] consensus18S=load18SConsensus();
		QuantumAligner aligner=new QuantumAligner();
		ArrayList<DDLRecord> queries=new ArrayList<>();

		for(String fname : inFiles){
			FileFormat ff=FileFormat.testInput(fname, FileFormat.FASTA, null, true, true);
			ArrayList<Read> reads=StreamerFactory.getReads(-1, false, ff, null, null, null);
			for(Read r : reads){
				if(r.bases==null || r.length()<50){continue;}
				DDLRecord rec=classifyAndSketch(r.bases, r.id, k, buckets, consensus16S, consensus18S, aligner);
				rec.filename=new File(fname).getName();
				queries.add(rec);
			}
		}
		return queries;
	}

	/*--------------------------------------------------------------*/
	/*----------------    Sequence Classification    ----------------*/
	/*--------------------------------------------------------------*/

	private static final float SSU_CONFIDENT=0.64f;
	private static final float ITS_CEILING=0.56f;

	private static byte[][] all16SConsensus;
	private static byte[][] all18SConsensus;

	private static void loadAllConsensus(){
		if(all16SConsensus!=null){return;}
		Read[] c16=ProkObject.loadConsensusSequenceType("16S", true, true);
		Read[] c18=ProkObject.loadConsensusSequenceType("18S", true, false);
		all16SConsensus=new byte[c16.length][];
		for(int i=0; i<c16.length; i++){all16SConsensus[i]=c16[i].bases;}
		all18SConsensus=new byte[c18.length][];
		for(int i=0; i<c18.length; i++){all18SConsensus[i]=c18[i].bases;}
	}

	private static DDLRecord classifyAndSketch(byte[] bases, String name, int k, int buckets,
			byte[] consensus16S, byte[] consensus18S, QuantumAligner aligner){

		// Step 1: universal consensus
		float u16=(consensus16S!=null ? aligner.align(bases, consensus16S) : 0);
		float u18=(consensus18S!=null ? aligner.align(bases, consensus18S) : 0);
		float uBest=Tools.max(u16, u18);

		int type=-1; // -1=undecided
		if(uBest>=SSU_CONFIDENT){
			type=(u16>=u18 ? 0 : 1); // 0=16S, 1=18S
		}else{
			// Step 2: all subtypes
			loadAllConsensus();
			float best16=u16;
			for(byte[] con : all16SConsensus){best16=Tools.max(best16, aligner.align(bases, con));}
			float best18=u18;
			for(byte[] con : all18SConsensus){best18=Tools.max(best18, aligner.align(bases, con));}
			float bestAll=Tools.max(best16, best18);
			if(bestAll>=SSU_CONFIDENT){
				type=(best16>=best18 ? 0 : 1);
			}else if(bestAll<ITS_CEILING){
				type=2; // ITS
			}
			// else type=-1 → unknown, set all types
		}

		Read r=new Read(bases, null, name, 0);
		DynamicDemiLog ddl=DynamicDemiLog.create(buckets, k, 12345L, 0f, true);
		ddl.hash(r);
		DDLRecord rec=new DDLRecord(ddl, -1, -1, name);
		rec.bases=r.length();
		rec.contigs=1;
		rec.cardinality=ddl.cardinality();
		rec.contigName=name;
		rec.ssuStart=0;
		rec.ssuStrand=(byte)'+';
		if(type==0){rec.r16S=bases;}
		else if(type==1){rec.r18S=bases;}
		else if(type==2){rec.rITS=bases;}
		else{rec.r16S=bases; rec.r18S=bases; rec.rITS=bases;} // unknown: align to everything
		return rec;
	}

	/*--------------------------------------------------------------*/
	/*----------------     Literal Mode              ----------------*/
	/*--------------------------------------------------------------*/

	private static ArrayList<DDLRecord> loadLiteral(String seq, int k, int buckets){
		byte[] consensus16S=load16SConsensus();
		byte[] consensus18S=load18SConsensus();
		QuantumAligner aligner=new QuantumAligner();
		DDLRecord rec=classifyAndSketch(seq.getBytes(), "literal", k, buckets, consensus16S, consensus18S, aligner);
		rec.filename="literal";
		ArrayList<DDLRecord> queries=new ArrayList<>();
		queries.add(rec);
		return queries;
	}

	/*--------------------------------------------------------------*/
	/*----------------     Mode 2: Call Mode         ----------------*/
	/*--------------------------------------------------------------*/

	private static ArrayList<DDLRecord> loadCallMode(ArrayList<String> inFiles, int k, int buckets, int threads){
		ProkObject.callCDS=false;
		ProkObject.calltRNA=false;
		ProkObject.call23S=false;
		ProkObject.call5S=false;
		GeneTools.loadPGM();

		ArrayList<DDLRecord> queries=new ArrayList<>();
		for(String fname : inFiles){
			ArrayList<SSURecord> ssus=DDLQueryLoaderSF.findAllSSU(fname, threads, MIN_GENE_CALL_LENGTH);
			System.err.println("Found "+ssus.size()+" SSU sequences in "+fname);
			for(SSURecord ssu : ssus){
				String cname=ssu.contigName;
				if(cname!=null && cname.indexOf(' ')>0){cname=cname.substring(0, cname.indexOf(' '));}
				Read r=new Read(ssu.bases, null, cname+":"+ssu.start+(char)ssu.strand, 0);
				DynamicDemiLog ddl=DynamicDemiLog.create(buckets, k, 12345L, 0f, true);
				ddl.hash(r);
				DDLRecord rec=new DDLRecord(ddl, -1, -1, r.id);
				rec.bases=ssu.bases.length;
				rec.contigs=1;
				rec.cardinality=ddl.cardinality();
				rec.filename=new File(ssu.fileName).getName();
				rec.contigName=cname;
				rec.ssuStart=ssu.start;
				rec.ssuStrand=ssu.strand;
				if(ssu.is16S()){rec.r16S=ssu.bases;}else{rec.r18S=ssu.bases;}
				queries.add(rec);
			}
		}
		return queries;
	}

	/*--------------------------------------------------------------*/
	/*----------------          Helpers             ----------------*/
	/*--------------------------------------------------------------*/

	/** Attaches SSU bytes to refs, ensuring each ref gets only ONE type.
	 * A ref from the 16S file gets r16S only; a ref from 18S gets r18S only.
	 * If a TaxID appears in both files, each ref entry retains only its type. */
	private static void attachSSUSeparate(ArrayList<DDLRecord> refs){
		map.IntObjectMap<byte[]>[] maps=DDLSSULoader.loadSSUMapsDefaults();
		map.IntObjectMap<byte[]> map16=maps[0], map18=maps[1];
		int a16=0, a18=0;
		for(DDLRecord rec : refs){
			if(rec.taxID<=0){continue;}
			byte[] s16=(map16!=null ? map16.get(rec.taxID) : null);
			byte[] s18=(map18!=null ? map18.get(rec.taxID) : null);
			if(s16!=null && s18!=null){
				if(rec.r16S==null && rec.r18S==null){
					rec.r16S=s16; a16++;
				}
			}else if(s16!=null){
				rec.r16S=s16; a16++;
			}else if(s18!=null){
				rec.r18S=s18; a18++;
			}
		}
		System.err.println("Attached "+a16+" 16S and "+a18+" 18S sequences to "+refs.size()+" refs.");
	}

	/** Type classification uses the first (universal) reference, never a merged library. */
	static byte[] load16SConsensus(){
		return loadFirstSequence(new prok.FamilyResourceResolver().resolve("16S", "consensus", null).path);
	}
	/** The SSU classifier retains the first legacy reference, not the modern ten-model library. */
	static byte[] load18SConsensus(){
		return loadFirstSequence(new prok.FamilyResourceResolver().legacyConsensus("euk18S").path);
	}

	private static byte[] loadFirstSequence(String path){
		String resolved=dna.Data.findPath(path);
		if(resolved==null){System.err.println("Warning: consensus file not found: "+path); return null;}
		FileFormat ff=FileFormat.testInput(resolved, FileFormat.FASTA, null, true, true);
		ArrayList<Read> reads=StreamerFactory.getReads(-1, false, ff, null, null, null);
		return (reads!=null && !reads.isEmpty()) ? reads.get(0).bases : null;
	}

	private static String fmt(long nanos){return String.format("%.3f", nanos*1e-9);}

	private static boolean hasLongSequence(ArrayList<String> inFiles){
		for(String fname : inFiles){
			FileFormat ff=FileFormat.testInput(fname, FileFormat.FASTA, null, true, true);
			ArrayList<Read> reads=StreamerFactory.getReads(1, false, ff, null, null, null);
			if(reads!=null && !reads.isEmpty() && reads.get(0).length()>MAX_SSU_LEN){return true;}
		}
		return false;
	}


	/*--------------------------------------------------------------*/
	/*----------------       Client Mode            ----------------*/
	/*--------------------------------------------------------------*/

	private static void sendToServer(ArrayList<String> inFiles, String address, boolean callMode,
			int maxRecords, int minHits, int buffer, DDLFormatter formatter){
		if(inFiles.isEmpty()){
			throw new IllegalArgumentException("Remote comparison requires an input file or literal sequence");
		}
		ByteBuilder bb=comparisonRequest(maxRecords,minHits,buffer,formatter);
		int headerLength=bb.length();
		if(callMode){
			ProkObject.callCDS=false;
			ProkObject.calltRNA=false;
			ProkObject.call23S=false;
			ProkObject.call5S=false;
			GeneTools.loadPGM();
			int totalSSU=0;
			for(String fname : inFiles){
				ArrayList<SSURecord> ssus=DDLQueryLoaderSF.findAllSSU(fname, 1, MIN_GENE_CALL_LENGTH);
				System.err.println("Found "+ssus.size()+" SSU sequences in "+fname);
				for(SSURecord ssu : ssus){
					String cname=ssu.contigName;
					if(cname!=null && cname.indexOf(' ')>0){cname=cname.substring(0, cname.indexOf(' '));}
					bb.append('>').append(cname).append(':').append(ssu.start).append((char)ssu.strand).append('\n');
					bb.append(ssu.bases).append('\n');
				}
				totalSSU+=ssus.size();
			}
			System.err.println("Gene-called "+totalSSU+" SSUs locally, sending to server.");
		}else{
			byte[] bufferBytes=new byte[16384];
			for(String fname : inFiles){
				int start=bb.length();
				try(InputStream in=ReadWrite.getManagedInputStream(fname, false, true)){
					for(int n; (n=in.read(bufferBytes))!=-1;){
						if(n==0){continue;}
						if(bb.length()==start && !bb.endsWith('\n') && bufferBytes[0]!='\n'){bb.nl();}
						bb.append(bufferBytes,n);
					}
				}catch(IOException e){
					throw new IllegalStateException("Could not read SSU input "+fname,e);
				}
			}
		}
		if(bb.length()==headerLength){
			System.err.println("No query data to send to the SSU server.");
			DDLFormatter.writeResults(DDLFormatter.emptySSUReport(formatter.format==DDLFormatter.FORMAT_JSON));
			return;
		}
		System.err.println("Sending "+bb.length()+" bytes to "+address);
		sendRequest(bb,address);
	}

	private static void sendLookupToServer(String address, String lookupName, int lookupTid,
			int typeMask, DDLFormatter formatter){
		ByteBuilder bb=new ByteBuilder();
		if(formatter.format==DDLFormatter.FORMAT_JSON){bb.append("//json\n");}
		if(formatter.printLineage){bb.append("//lineage=t\n");}
		for(int type : new int[]{DDLRecord.RIBO_16S,DDLRecord.RIBO_18S,DDLRecord.RIBO_ITS}){
			if((typeMask&(1<<type))!=0){bb.append("//rtype=").append(DDLRecord.riboName(type)).append('\n');}
		}
		if(lookupTid>=0){
			bb.append("//tid=").append(lookupTid).append('\n');
		}else{
			appendQueryValue(bb, "//name=", lookupName);
		}
		System.err.println("Sending lookup to "+address);
		sendRequest(bb,address);
	}

	private static void sendLiteralToServer(String address, String literal,
			int maxRecords, int minHits, int buffer, DDLFormatter formatter){
		ByteBuilder bb=comparisonRequest(maxRecords,minHits,buffer,formatter);
		appendQueryValue(bb, "//literal=", literal);
		System.err.println("Sending "+literal.length()+" bases to "+address);
		sendRequest(bb,address);
	}

	private static ByteBuilder comparisonRequest(int maxRecords, int minHits, int buffer, DDLFormatter formatter){
		ByteBuilder bb=new ByteBuilder();
		bb.append("//records=").append(maxRecords).append('\n');
		bb.append("//minhits=").append(minHits).append('\n');
		if(buffer>0){bb.append("//buffer=").append(buffer).append('\n');}
		if(formatter.printLineage){bb.append("//lineage=t\n");}
		if(!formatter.printRank){bb.append("//rank=f\n");}
		if(!formatter.printName){bb.append("//printname=f\n");}
		if(!formatter.printTaxID){bb.append("//printtid=f\n");}
		if(formatter.format==DDLFormatter.FORMAT_JSON){bb.append("//json\n");}
		if(!formatter.printQLen){bb.append("//qlen=f\n");}
		if(!formatter.printRLen){bb.append("//rlen=f\n");}
		if(formatter.printSequence){bb.append("//sequence=t\n");}
		return bb;
	}

	private static void sendRequest(ByteBuilder bb, String address){
		StringNum result=ServerTools.sendAndReceive(bb.toBytes(), address);
		if(result==null || result.n<100){throw new IllegalStateException("No response from SSU server at "+address);}
		if(result.n<200 || result.n>=300){
			throw new IllegalStateException("SSU server at "+address+" returned HTTP "+result.n+
					(result.s==null ? "" : ": "+result.s));
		}
		if(result.s==null){throw new IllegalStateException("Empty response from SSU server at "+address+" (HTTP "+result.n+")");}
		DDLFormatter.writeResults(result.s);
	}

	private static void appendQueryValue(ByteBuilder bb, String prefix, String value){
		for(int i=0; i<value.length(); i++){
			char c=value.charAt(i);
			if(c>127 || c=='\n' || c=='\r'){
				throw new IllegalArgumentException("Remote query values must fit on one ASCII line");
			}
		}
		bb.append(prefix).append(value).append('\n');
	}

	private static final int MIN_GENE_CALL_LENGTH=800;
	private static final int MAX_SSU_LEN=4000;
	static final int DEFAULT_MIN_HITS=5;
	private static final String DEFAULT_ADDRESS="https://bbmapservers.jgi.doe.gov/sendclade/findssu/";
}
