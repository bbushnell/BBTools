package ddl;

import java.io.PrintStream;

import cardinality.DynamicDemiLog;
import java.util.ArrayList;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import parse.LineParser1;
import shared.KillSwitch;
import shared.Tools;
import structures.ByteBuilder;

/**
 * Reads and writes DDLRecord objects (DynamicDemiLog + metadata) in
 * A48-encoded TSV format.
 *
 * File format:
 * <pre>
 * #tid	504728
 * #name	Meiothermus ruber
 * #file	Mruber.fna.gz
 * #bases	3097457
 * #contigs	1
 * #gc	0.634
 * #len	2048
 * 0m:	$g2	bCT	...	(tab-separated A48 bucket values)
 * </pre>
 *
 * @author Brian Bushnell, Ady
 * @date April 17, 2026
 */
public class DDLLoader {

	/*--------------------------------------------------------------*/
	/*----------------        Loading Methods       ----------------*/
	/*--------------------------------------------------------------*/

	/** Parses a tab-delimited A48 data line into a DynamicDemiLog (legacy absolute format).
	 * @param line Raw byte line (A48-encoded bucket values)
	 * @param lp LineParser1 (caller should NOT have called lp.set yet)
	 * @param k K-mer length
	 * @return Populated DynamicDemiLog */
	public static DynamicDemiLog parseDDL(byte[] line, LineParser1 lp, int k){
		return parseDDL(line, lp, k, -1);
	}

	/** Parses a tab-delimited A48 data line into a DynamicDemiLog.
	 * @param line Raw byte line (A48-encoded bucket values)
	 * @param lp LineParser1 (caller should NOT have called lp.set yet)
	 * @param k K-mer length
	 * @param offset GlobalNLZ offset; -1 for legacy absolute format, >=0 for relative
	 * @return Populated DynamicDemiLog */
	public static DynamicDemiLog parseDDL(byte[] line, LineParser1 lp, int k, int offset){
		return parseDDL(line, lp, k, offset, null);
	}

	public static DynamicDemiLog parseDDL(byte[] line, LineParser1 lp, int k, int offset, long[] kmers){
		lp.set(line);
		final int terms=lp.terms();
		final char[] loaded=new char[terms];
		for(int i=0; i<terms; i++){
			loaded[i]=(char)lp.parseLongA48(i);
		}
		return DynamicDemiLog.fromArray(loaded, -1, null, k, offset, kmers);
	}

	/** Parses a tab-delimited A48 kmer data line into a long array. */
	public static long[] parseKmers(byte[] line, LineParser1 lp){
		lp.set(line);
		final int terms=lp.terms();
		final long[] kmers=new long[terms];
		for(int i=0; i<terms; i++){
			kmers[i]=lp.parseLongA48(i);
		}
		return kmers;
	}

	/** Loads all DDLRecords from a TSV file.
	 * @param path Input file path (may be gzipped)
	 * @param k K-mer length
	 * @return List of loaded records */
	public static ArrayList<DDLRecord> loadFile(String path, int k){
		return loadFile(path, k, null);
	}

	/** Collects this input's headers for a format conversion, including an explicit zero seed. */
	static ArrayList<DDLRecord> loadFile(String path, int k, FileHeader header){
		final FileFormat ff=FileFormat.testInput(path, FileFormat.TEXT, null, false, true);
		final ByteFile bf=ByteFile.makeByteFile(ff);
		final ArrayList<DDLRecord> records;
		try{
			records=readRecords(bf, k, path, header);
		}catch(RuntimeException | Error failure){
			try{bf.close();}
			catch(RuntimeException | Error closeFailure){
				if(closeFailure!=failure){failure.addSuppressed(closeFailure);}
			}
			throw failure;
		}
		if(bf.close()){throw new IllegalStateException("Error reading DDL file "+path);}
		if(Thread.currentThread().isInterrupted()){
			throw new IllegalStateException("Interrupted while loading DDL file "+path, new InterruptedException(path));
		}
		return records;
	}

	private static ArrayList<DDLRecord> readRecords(ByteFile bf, int k, String path, FileHeader header){
		final ArrayList<DDLRecord> records=new ArrayList<>();
		final LineParser1 lp=new LineParser1('\t');

		long currentId=-1;
		int currentTid=-1;
		String currentName=null, currentFile=null, currentOrigin=null, currentLineage=null;
		long currentBases=0;
		int currentContigs=0;
		float currentGC=-1;
		int currentOffset=-1; // -1 = legacy absolute format
		boolean currentHasKmers=false;

		for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
			if(line.length<1){continue;}
			if(line[0]=='#'){
				lp.set(line);
				if(lp.terms()<2){continue;}
				if(lp.termEquals("#k", 0)){
					final int declaredK=(int)lp.parseLong(1);
					setFileK(declaredK, path);
					if(header!=null && declaredK>0){k=declaredK; header.k=declaredK;}
				}
				else if(lp.termEquals("#seed", 0)){if(header!=null){header.seed=lp.parseLong(1);}} //file-level seed, retained during format conversion
				else if(lp.termEquals("#exponent", 0)){DynamicDemiLog.setExponent((int)lp.parseLong(1), true, path);}
				else if(lp.termEquals("#id", 0)){currentId=lp.parseLong(1);}
				else if(lp.termEquals("#tid", 0)){currentTid=(int)lp.parseLong(1);}
				else if(lp.termEquals("#name", 0)){currentName=lp.parseString(1);}
				else if(lp.termEquals("#file", 0)){currentFile=lp.parseString(1);}
				else if(lp.termEquals("#bases", 0)){currentBases=lp.parseLong(1);}
				else if(lp.termEquals("#contigs", 0)){currentContigs=(int)lp.parseLong(1);}
				else if(lp.termEquals("#gc", 0)){currentGC=lp.parseFloat(1);}
				else if(lp.termEquals("#origin", 0)){currentOrigin=lp.parseString(1);}
				else if(lp.termEquals("#lineage", 0)){currentLineage=lp.parseString(1);}
				else if(lp.termEquals("#offset", 0)){currentOffset=(int)lp.parseLong(1);}
				else if(lp.termEquals("#haskmers", 0)){currentHasKmers=lp.parseLong(1)>0;}
				else if(lp.termEquals("#blacklist", 0)){
					final String blacklist=lp.parseString(1);
					lastBlacklistHeader=blacklist;
					if(header!=null){header.blacklist=blacklist;}
				}
				else if(lp.termEquals("#date", 0)){/*file-level, informational*/}
				continue;
			}

			long[] kmers=null;
			if(currentHasKmers){
				//Safe to read kmerLine before parsing 'line' below: ByteFile.nextLine() returns a fresh
				//array per call (copyOfRange), so this does not alias or overwrite the pending data line.
				byte[] kmerLine=bf.nextLine();
				if(kmerLine!=null && kmerLine.length>0){
					kmers=parseKmers(kmerLine, lp);
				}
			}

			DynamicDemiLog ddl=parseDDL(line, lp, k, currentOffset, kmers);
			DDLRecord rec=new DDLRecord(ddl, currentId, currentTid, currentName);
			rec.filename=currentFile;
			rec.bases=currentBases;
			rec.contigs=currentContigs;
			rec.gc=currentGC;
			rec.origin=currentOrigin;
			rec.lineage=currentLineage;
			rec.cardinality=ddl.cardinality();
			records.add(rec);

			currentId=-1L; currentTid=-1; currentName=null; currentFile=null; currentOrigin=null; currentLineage=null;
			currentBases=0; currentContigs=0; currentGC=-1; currentOffset=-1; currentHasKmers=false;
		}
		return records;
	}

	/** Record a file's #k, dying loudly if a previously-seen file used a different k.
	 * Mirrors DynamicDemiLog.setExponent's cross-file validation: k-mer length is a
	 * per-sketch property, so sketches written at different k cannot be merged or
	 * compared.  The established value is readable via fileK() (e.g. by DDLMerger, to
	 * propagate the correct k to its output). */
	public static synchronized void setFileK(int k, String source){
		if(k<=0){return;}
		assert(fileK<0 || fileK==k) : KillSwitch.assertDie(
			"k mismatch: "+fileKSource+" set k="+fileK+", but "
			+(source==null ? "a later file" : source)+" has k="+k+".\n"
			+"K-mer length is a per-sketch property; sketches written at different k cannot "
			+"be merged or compared.  Rebuild one side at the other's k, or process separately.");
		fileK=k;
		fileKSource=(source==null ? "a sketch file" : source);
	}

	/** The k established from #k headers during loadFile/peekK, or -1 if none seen. */
	public static int fileK(){return fileK;}

	/** Reads only the file-level #k header without loading records, returning -1 if no #k
	 * precedes the first record.  Cheap (stops at the first record boundary); does not
	 * touch the validated fileK() global. */
	public static int peekK(String path){
		final FileFormat ff=FileFormat.testInput(path, FileFormat.TEXT, null, false, true);
		final ByteFile bf=ByteFile.makeByteFile(ff);
		final LineParser1 lp=new LineParser1('\t');
		int result=-1;
		for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
			if(line.length<1){continue;}
			if(line[0]!='#'){break;}
			lp.set(line);
			if(lp.terms()<2){continue;}
			if(lp.termEquals("#k", 0)){result=(int)lp.parseLong(1); break;}
			if(lp.termEquals("#id", 0) || lp.termEquals("#tid", 0)){break;}//reached records
		}
		bf.close();
		return result;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Writing Methods       ----------------*/
	/*--------------------------------------------------------------*/

	/** Writes DDLRecords to a TSV file.
	 * @param records List of records to write
	 * @param path Output file path (may end in .gz)
	 * @param overwrite Overwrite existing files */
	public static void writeFile(ArrayList<DDLRecord> records, String path, boolean overwrite){
		writeFile(records, path, overwrite, -1, -1, null);
	}

	public static void writeFile(ArrayList<DDLRecord> records, String path,
			boolean overwrite, int k, long seed){
		writeFile(records, path, overwrite, k, seed, null);
	}

	public static void writeFile(ArrayList<DDLRecord> records, String path,
			boolean overwrite, int k, long seed, String blacklistFile){
		final FileHeader header=new FileHeader(k);
		if(seed!=0){header.seed=seed;}
		header.blacklist=blacklistFile;
		writeFile(records, path, overwrite, header);
	}

	static final class FileHeader {
		FileHeader(int k_){k=k_;}
		int k;
		Long seed;
		String blacklist;
	}

	static void writeFile(ArrayList<DDLRecord> records, String path, boolean overwrite, FileHeader header){
		final FileFormat ff=FileFormat.testOutput(path, FileFormat.TEXT, null, false, overwrite, false, false);
		final ByteStreamWriter bsw=new ByteStreamWriter(ff);
		bsw.start();
		final ByteBuilder bb=new ByteBuilder();
		//Write file-level header
		if(header.k>0){bb.append("#k").tab().append(header.k).nl();}
		if(header.seed!=null){bb.append("#seed").tab().append(header.seed.longValue()).nl();}
		bb.append("#exponent").tab().append(DynamicDemiLog.exponentBits()).nl();
		if(header.blacklist!=null){bb.append("#blacklist").tab().append(header.blacklist).nl();}
		bb.append("#date").tab().append(new java.text.SimpleDateFormat("yyyy-MM-dd").format(new java.util.Date())).nl();
		if(bb.length()>0){
			bsw.print(bb);
			bb.clear();
		}
		for(int i=0; i<records.size(); i++){
			appendRecord(bb, records.get(i));
			bsw.print(bb);
			bb.clear();
		}
		bsw.poisonAndWait();
	}

	/** Appends a full record (headers + A48 data) to a ByteBuilder. */
	public static void appendRecord(ByteBuilder bb, DDLRecord rec){
		if(rec.id>=0){bb.append("#id").tab().append(rec.id).nl();}
		if(rec.taxID>=0){bb.append("#tid").tab().append(rec.taxID).nl();}
		if(rec.name!=null){bb.append("#name").tab().append(rec.name).nl();}
		if(rec.filename!=null){bb.append("#file").tab().append(rec.filename).nl();}
		if(rec.bases>0){bb.append("#bases").tab().append(rec.bases).nl();}
		if(rec.contigs>0){bb.append("#contigs").tab().append(rec.contigs).nl();}
		if(rec.gc>=0){bb.append("#gc").tab().append(rec.gc, 4).nl();}
		if(rec.origin!=null){bb.append("#origin").tab().append(rec.origin).nl();}
		if(rec.lineage!=null){bb.append("#lineage").tab().append(rec.lineage).nl();}
		bb.append("#len").tab().append(rec.ddl.buckets).nl();
		if(rec.ddl.hasKmers()){bb.append("#haskmers").tab().append(1).nl();}
		final int floor=rec.ddl.getGlobalNLZ();
		assert(floor<57) : "Bad offset in appendRecord: "+floor;
		// A register at the floor with a zero mantissa would encode as the empty bucket.
		final char floorKey=(char)(floor<<(16-DynamicDemiLog.exponentBits()));
		final int offset=(floor>0 && Tools.indexOf(rec.ddl.maxArray(), floorKey)>=0 ? 0 : floor);
		if(offset>=0){bb.append("#offset").tab().append(offset).nl();}
		if(offset>0){rec.ddl.toBytesRelative(bb);}
		else{rec.ddl.toBytes(bb);}
		bb.nl();
		if(rec.ddl.hasKmers()){
			rec.ddl.toBytesKmers(bb);
			bb.nl();
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Last #blacklist header value seen during loadFile(). Set during parsing,
	 * readable by callers (e.g., DDLMerger) to propagate to output. */
	public static String lastBlacklistHeader;

	/** File-level k established from a #k header, validated across all files in a process
	 * (see setFileK).  -1 = unset. */
	private static int fileK=-1;
	private static String fileKSource=null;

	/*--------------------------------------------------------------*/
	/*----------------           Constants          ----------------*/
	/*--------------------------------------------------------------*/

	private static final PrintStream outstream=System.err;
}
