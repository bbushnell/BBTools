package ddl;

import java.io.File;

import cardinality.CardinalityTracker;
import cardinality.DynamicDemiLog;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import map.IntObjectMap;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicReference;

import dna.AminoAcid;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.Parser;
import shared.Shared;
import shared.Timer;
import parse.Parse;
import shared.Tools;
import stream.Read;
import stream.Streamer;
import stream.StreamerFactory;
import structures.ByteBuilder;
import structures.ListNum;
import tax.PrintTaxonomy;
import tax.TaxNode;
import tax.TaxTree;
import ukmer.Kmer;

/**
 * Builds DynamicDemiLog sketches from FASTA/FASTQ files and writes them
 * as A48-encoded TSV. Supports perfile (with multithreading), persequence,
 * and pertid modes. In pertid mode all sequences sharing a taxID are merged
 * into one sketch ACROSS all input files (one record per taxID for the whole
 * input set); use DDLMerger for organelle-aware separate-vs-merged control.
 *
 * Usage: DDLWriter in=a.fa,b.fa out=ddls.tsv.gz [k=31] [buckets=2048]
 *
 * @author Brian Bushnell, Ady
 * @date April 17, 2026
 */
public class DDLWriter {

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	public static void main(String[] args){
		Timer t=new Timer();
		DDLWriter dw=new DDLWriter(args);
		dw.process(t);
	}

	public DDLWriter(String[] args){
		Shared.capBufferLen(200);
		Shared.capBuffers(8);
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		//Genome sketching defaults to exponent 5, which trades unreachable high cardinalities for an
		//extra mantissa bit.  Set before parsing so an 'exponent=' flag still wins, and before loading
		//so a sketch file's #exponent header still wins over both.
		DynamicDemiLog.setExponent(5);

		Parser parser=new Parser();
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;

			if(a.equals("k")){
				k=Integer.parseInt(b);
			}else if(a.equals("buckets")){
				buckets=Integer.parseInt(b);
			}else if(a.equals("seed")){
				seed=Long.parseLong(b);
			}else if(a.equals("mode")){
				if(b.equalsIgnoreCase("perfile")){mode=PER_FILE;}
				else if(b.equalsIgnoreCase("persequence") || b.equalsIgnoreCase("percontig")){mode=PER_SEQUENCE;}
				else if(b.equalsIgnoreCase("pertid") || b.equalsIgnoreCase("pertaxid")){mode=PER_TID;}
				else{throw new RuntimeException("Unknown mode: "+b);}
			}else if(a.equals("perfile")){
				mode=PER_FILE;
			}else if(a.equals("persequence") || a.equals("percontig")){
				mode=PER_SEQUENCE;
			}else if(a.equals("pertid") || a.equals("pertaxid")){
				mode=PER_TID;
			}else if(a.equals("parsetaxid") || a.equals("parsetid")){
				parseTaxid=Parse.parseBoolean(b);
			}else if(a.equals("exponent") || a.equals("ebits")){
				DynamicDemiLog.setExponent(Integer.parseInt(b));
			}else if(a.equals("lineage") || a.equals("writelineage")){
				writeLineage=Parse.parseBoolean(b);
			}else if(a.equals("usetree") || a.equals("canonicalize") || a.equals("canonicalizetaxid")){
				useTree=Parse.parseBoolean(b);
			}else if(a.equals("kmers") || a.equals("storekmers")){
				storeKmers=Parse.parseBoolean(b);
			}else if(a.equals("blacklist")){
				blacklistFile=b;
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(parser.parse(arg, a, b)){
				//do nothing
			}else if(Tools.looksLikeInputStream(arg) && inFiles==null){
				inFiles=arg.split(",");
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
			}
		}

		{
			Parser.processQuality();
			overwrite=parser.overwrite;
			out=parser.out1;
			if(inFiles==null && parser.in1!=null){
				inFiles=parser.in1.split(",");
			}
		}

		assert(inFiles!=null && inFiles.length>0) : "No input files specified.";
		assert(out!=null) : "No output file specified.";
	}

	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	void process(Timer t){
		if(k<1){throw new IllegalArgumentException("Expected a positive k-mer length: "+k);}
		k=Kmer.getKbig(k);
		if(seed==-1){seed=CardinalityTracker.defaultSeed;}
		if(blacklistFile!=null){DynamicDemiLog.loadBlacklist(blacklistFile, k);}
		if(mode==PER_FILE){processPerFile(t);}
		else if(mode==PER_SEQUENCE){processPerSequence(t);}
		else if(mode==PER_TID){processPerTid(t);}
		else{throw new RuntimeException("Unknown mode: "+mode);}
	}

	void processPerFile(Timer t){
		final int threads=Tools.min(Shared.threads(), inFiles.length);
		if(threads>1){processPerFileMulti(t, threads); return;}

		final ArrayList<DDLRecord> records=new ArrayList<DDLRecord>();
		for(int f=0; f<inFiles.length; f++){
			DDLRecord rec=processOneFile(f);
			if(rec!=null){records.add(rec);}
		}
		if(writeLineage || useTree){attachLineage(records, writeLineage, useTree);}
		writeRecords(records);

		t.stop();
		outstream.println("Wrote "+records.size()+" DDL sketches to "+out);
		outstream.println("Time: \t"+t);
	}

	void processPerFileMulti(Timer t, int threads){
		final List<DDLRecord> allRecords=
			Collections.synchronizedList(new ArrayList<DDLRecord>());
		final AtomicInteger fileIndex=new AtomicInteger(0);
		final AtomicReference<Throwable> failure=new AtomicReference<>();

		Thread[] workers=new Thread[threads];
		for(int i=0; i<threads; i++){
			workers[i]=new Thread("DDLWriter-"+i){
				@Override
				public void run(){
					for(int f=fileIndex.getAndIncrement(); f<inFiles.length && failure.get()==null;
						f=fileIndex.getAndIncrement()){
						DDLRecord rec=processOneFile(f);
						if(rec!=null){allRecords.add(rec);}
					}
				}
			};
		}
		startAndJoin(workers, failure);

		//Sort by id (load order) for deterministic output
		ArrayList<DDLRecord> records=new ArrayList<>(allRecords);
		records.sort((a, b) -> Long.compare(a.id, b.id));
		if(writeLineage || useTree){attachLineage(records, writeLineage, useTree);}
		writeRecords(records);

		t.stop();
		outstream.println("Wrote "+records.size()+" DDL sketches to "+out+" using "+threads+" threads");
		outstream.println("Time: \t"+t);
	}

	/** Process a single file, returning one DDLRecord. Thread-safe. */
	private DDLRecord processOneFile(int f){
		final String path=inFiles[f];
		if(verbose){outstream.println("Processing "+path);}

		DynamicDemiLog ddl=DynamicDemiLog.create(buckets, k, seed, 0f, false, storeKmers);

		final FileFormat ff=FileFormat.testInput(path, FileFormat.FASTA, null, true, true);
		final Streamer cris=StreamerFactory.getReadInputStream(-1, false, ff, null, -1);

		long bases=0;
		final long[] gc=new long[2];
		int contigs=0;
		int taxID=-1;
		String firstName=null;
		Throwable primary=null;
		try{
			cris.start();
			for(ListNum<Read> ln=cris.nextList(); ln!=null; ln=cris.nextList()){
				try{
					final ArrayList<Read> list=ln.list;
					if(list==null){continue;}
					for(Read r : list){
						ddl.hash(r);
						bases+=r.pairLength();
						contigs++;
						if(r.mate!=null){contigs++;}
						if(firstName==null){firstName=r.id;}
						addBaseCounts(r, gc);
						if(r.mate!=null){addBaseCounts(r.mate, gc);}
					}
				}finally{
					cris.returnList(ln);
				}
			}
		}catch(RuntimeException | Error e){
			primary=e;
			throw e;
		}finally{
			closeInput(cris, path, primary);
		}

		if(parseTaxid){
			taxID=parseTID(new File(path).getName());
			if(taxID<1 && firstName!=null){taxID=parseTID(firstName);}
		}

		DDLRecord rec=new DDLRecord(ddl, f, taxID, baseName(path));
		rec.filename=new File(path).getName();
		rec.bases=bases;
		rec.contigs=contigs;
		rec.cardinality=ddl.cardinality();
		if(gc[0]+gc[1]>0){rec.gc=gc[0]*1f/(gc[0]+gc[1]);}
		return rec;
	}

	void processPerSequence(Timer t){
		final ArrayList<DDLRecord> records=new ArrayList<DDLRecord>();
		final long[] gc=new long[2];

		for(int f=0; f<inFiles.length; f++){
			final String path=inFiles[f];
			final String filename=new File(path).getName();
			if(verbose){outstream.println("Processing "+path);}

			final FileFormat ff=FileFormat.testInput(path, FileFormat.FASTA, null, true, true);
			final Streamer cris=StreamerFactory.getReadInputStream(-1, false, ff, null, -1);
			Throwable primary=null;
			try{
				cris.start();
				for(ListNum<Read> ln=cris.nextList(); ln!=null; ln=cris.nextList()){
					try{
						final ArrayList<Read> list=ln.list;
						if(list==null){continue;}
						for(Read r : list){
							records.add(sequenceRecord(r, records.size(), filename, gc));
							if(r.mate!=null){records.add(sequenceRecord(r.mate, records.size(), filename, gc));}
						}
					}finally{
						cris.returnList(ln);
					}
				}
			}catch(RuntimeException | Error e){
				primary=e;
				throw e;
			}finally{
				closeInput(cris, path, primary);
			}
		}

		if(writeLineage || useTree){attachLineage(records, writeLineage, useTree);}
		writeRecords(records);

		t.stop();
		outstream.println("Wrote "+records.size()+" DDL sketches to "+out);
		outstream.println("Time: \t"+t);
	}

	void processPerTid(Timer t){
		//[ddl/DDLWriter#001 FIXED] All sequences sharing a taxID are merged into ONE sketch, ACROSS all input
		//files: the tidMap/gcMap are shared over every file and the output is written ONCE after the last file.
		//(Previously these were per-file, so multi-file input either crashed on file 2 with ow=f or silently kept
		//only the last file's records with ow=t.) Organelle-aware separate-vs-merged handling is left to DDLMerger
		//and its merge* flags; DDLWriter pertid keeps it simple: one record per taxID across the whole input set.
		final int threads=Shared.threads();
		final IntObjectMap<DDLRecord> tidMap=new IntObjectMap<DDLRecord>(DDLRecord.class);
		final IntObjectMap<long[]> gcMap=new IntObjectMap<long[]>(long[].class);
		for(int f=0; f<inFiles.length; f++){
			final String path=inFiles[f];
			if(verbose){outstream.println("Processing "+path);}

			final FileFormat ff=FileFormat.testInput(path, FileFormat.FASTA, null, true, true);
			final Streamer cris=StreamerFactory.getReadInputStream(-1, false, ff, null, -1);

			final String fileName=new File(path).getName();
			final TidWorker[] workers=new TidWorker[threads];
			final AtomicReference<Throwable> failure=new AtomicReference<>();
			Throwable primary=null;
			try{
				for(int i=0; i<threads; i++){workers[i]=new TidWorker(cris, i, fileName, failure);}
				cris.start();
				startAndJoin(workers, failure);
			}catch(RuntimeException | Error e){
				primary=e;
				throw e;
			}finally{
				closeInput(cris, path, primary);
			}

			//Merge thread-local maps into the shared tidMap; synchronize on each worker
			for(TidWorker w : workers){
				synchronized(w){
					for(int tid : w.tidMap.toArray()){
						DDLRecord partial=w.tidMap.get(tid);
						long[] partialGC=w.gcMap.get(tid);
						DDLRecord keeper=tidMap.get(tid);
						if(keeper==null){
							tidMap.put(tid, partial);
							gcMap.put(tid, partialGC);
						}else{
							//Keep whichever was observed first (lower id);
							//merge donor's data into keeper
							DDLRecord kept, donor;
							long[] keptGC, donorGC;
							if(partial.id<keeper.id){
								kept=partial; donor=keeper;
								keptGC=partialGC; donorGC=gcMap.get(tid);
								tidMap.put(tid, kept);
								gcMap.put(tid, keptGC);
							}else{
								kept=keeper; donor=partial;
								keptGC=gcMap.get(tid); donorGC=partialGC;
							}
							kept.ddl.add(donor.ddl);
							kept.bases+=donor.bases;
							kept.contigs+=donor.contigs;
							keptGC[0]+=donorGC[0];
							keptGC[1]+=donorGC[1];
						}
					}
				}
			}
		}

		//Finalize and sort ONCE across all files
		ArrayList<DDLRecord> records=new ArrayList<DDLRecord>();
		for(int tid : tidMap.toArray()){
			DDLRecord rec=tidMap.get(tid);
			rec.cardinality=rec.ddl.cardinality();
			long[] gc=gcMap.get(tid);
			if(gc!=null && gc[0]+gc[1]>0){rec.gc=gc[0]*1f/(gc[0]+gc[1]);}
			records.add(rec);
		}
		Collections.sort(records);
		if(writeLineage || useTree){attachLineage(records, writeLineage, useTree);}
		writeRecords(records);

		t.stop();
		outstream.println("Wrote "+records.size()+" DDL sketches to "+out+" using "+threads+" threads");
		outstream.println("Time: \t"+t);
	}

	/** Worker thread for multithreaded pertid mode.
	 * Each thread has its own tidMap/gcMap — no contention. */
	class TidWorker extends Thread {
		TidWorker(Streamer cris_, int tid_, String fileName_, AtomicReference<Throwable> failure_){
			cris=cris_;
			threadId=tid_;
			fileName=fileName_;
			failure=failure_;
		}

		@Override
		public void run(){
			synchronized(this){
				for(ListNum<Read> ln=cris.nextList(); ln!=null; ln=cris.nextList()){
					try{
						final ArrayList<Read> list=ln.list;
						if(list==null || failure.get()!=null){continue;}
						for(Read r : list){
							long id=(r.mate==null ? r.numericID : 2*r.numericID);
							addSequence(r, id);
							if(r.mate!=null){addSequence(r.mate, id+1);}
						}
					}catch(RuntimeException | Error e){
						// Let the shared reader finish after a batch processor fails.
						failure.compareAndSet(null, e);
					}finally{
						cris.returnList(ln);
					}
				}
			}
		}

		private void addSequence(Read r, long id){
			int tid=parseTID(r.id);
			if(tid<1){return;}
			DDLRecord rec=tidMap.get(tid);
			if(rec==null){
				DynamicDemiLog ddl=DynamicDemiLog.create(buckets, k, seed, 0f, false, storeKmers);
				rec=new DDLRecord(ddl, id, tid, r.id);
				rec.filename=fileName;
				tidMap.put(tid, rec);
				gcMap.put(tid, new long[2]);
			}
			if(r.length()>=k){rec.ddl.hash(r.bases, r.quality);}
			rec.bases+=r.length();
			rec.contigs++;
			addBaseCounts(r, gcMap.get(tid));
		}

		final IntObjectMap<DDLRecord> tidMap=new IntObjectMap<DDLRecord>(DDLRecord.class);
		final IntObjectMap<long[]> gcMap=new IntObjectMap<long[]>(long[].class);
		private final Streamer cris;
		private final String fileName;
		private final AtomicReference<Throwable> failure;
		final int threadId;
	}

	/*--------------------------------------------------------------*/
	/*----------------        Helper Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Waits for all started workers and propagates their first failure before output. */
	private static void startAndJoin(Thread[] workers, AtomicReference<Throwable> failure){
		int started=0;
		InterruptedException interrupted=null;
		try{
			for(Thread worker : workers){
				worker.setUncaughtExceptionHandler((thread, error)->failure.compareAndSet(null, error));
				worker.start();
				started++;
			}
		}finally{
			for(int i=0; i<started; i++){
				while(workers[i].isAlive()){
					try{workers[i].join();}
					catch(InterruptedException e){interrupted=e;}
				}
			}
			if(interrupted!=null){Thread.currentThread().interrupt();}
		}
		if(Thread.currentThread().isInterrupted()){
			throw new IllegalStateException("Interrupted while waiting for DDLWriter workers", interrupted);
		}
		final Throwable cause=failure.get();
		if(cause!=null){throw new IllegalStateException("DDLWriter worker failed", cause);}
	}

	/** Closes input while preserving the original processing failure. */
	private static void closeInput(Streamer input, String path, Throwable primary){
		final boolean interrupted=Thread.currentThread().isInterrupted();
		try{
			if(ReadWrite.closeStream(input) && primary==null){
				throw new IllegalStateException("Error reading DDL input: "+path);
			}
		}catch(RuntimeException | Error closing){
			if(primary==null){throw closing;}
			if(primary!=closing){primary.addSuppressed(closing);}
		}finally{
			if(interrupted){Thread.currentThread().interrupt();}
		}
	}

	private DDLRecord sequenceRecord(Read r, int id, String filename, long[] gc){
		int taxID=-1;
		if(parseTaxid){
			taxID=parseTID(r.id);
			assert(taxID>0) : "parseTaxid=true but no TID in header: "+r.id;
		}
		DynamicDemiLog ddl=DynamicDemiLog.create(buckets, k, seed, 0f, false, storeKmers);
		if(r.length()>=k){ddl.hash(r.bases, r.quality);}
		DDLRecord rec=new DDLRecord(ddl, id, taxID, r.id);
		rec.filename=filename;
		rec.bases=r.length();
		rec.contigs=1;
		rec.cardinality=ddl.cardinality();
		gc[0]=gc[1]=0;
		addBaseCounts(r, gc);
		if(gc[0]+gc[1]>0){rec.gc=gc[0]*1f/(gc[0]+gc[1]);}
		return rec;
	}

	private static void addBaseCounts(Read r, long[] gc){
		if(r.bases==null){return;}
		int g=0, at=0;
		for(byte b : r.bases){
			int x=AminoAcid.baseToNumber[b];
			if(x==1 || x==2){g++;}
			else if(x==0 || x==3){at++;}
		}
		gc[0]+=g;
		gc[1]+=at;
	}

	/** Every sketch produced here has a known seed, including zero. */
	private void writeRecords(ArrayList<DDLRecord> records){
		final DDLLoader.FileHeader header=new DDLLoader.FileHeader(k);
		header.seed=seed;
		header.blacklist=blacklistFile;
		DDLLoader.writeFile(records, out, overwrite, header);
	}

	static void attachLineage(ArrayList<DDLRecord> records, boolean writeLineage, boolean canonicalize){
		TaxTree tree=TaxTree.sharedTree();
		if(tree==null){
			if(writeLineage){outstream.println("WARNING: Could not load TaxTree; lineage will not be written.");}
			else if(canonicalize){outstream.println("WARNING: Could not load TaxTree; taxIDs will not be canonicalized.");}
			return;
		}
		int attached=0, remapped=0;
		for(DDLRecord rec : records){
			if(rec.taxID>0){
				TaxNode tn=tree.getNode(rec.taxID);
				if(tn!=null){
					//Resolve merged/synonym taxIDs to the current node id, exactly as
					//CladeLoader.remapKeptTids does, so sketch and spectra DBs agree.
					if(canonicalize && rec.taxID!=tn.id){rec.taxID=tn.id; remapped++;}
					if(writeLineage){
						rec.lineage=PrintTaxonomy.makeTaxLine(tree, tn, 0, TaxTree.SUPERKINGDOM_E, true, true).toString();
						rec.name=tn.name;
						attached++;
					}
				}
			}
		}
		if(writeLineage){outstream.println("Attached lineage to "+attached+"/"+records.size()+" records.");}
		if(canonicalize){outstream.println("Canonicalized "+remapped+"/"+records.size()+" taxIDs via tree.");}
	}

	/** Extracts base filename without path or extensions. */
	static String baseName(String path){
		String name=new File(path).getName();
		while(name.contains(".")){
			name=name.substring(0, name.lastIndexOf('.'));
		}
		return name;
	}

	static int parseTID(String s){
		return TaxTree.parseTaxID(s);
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	private String[] inFiles;
	private String out;
	private int k=31;
	private int buckets=2048;
	private long seed=12345L;
	private int mode=PER_FILE;
	private boolean overwrite=false;
	private boolean verbose=false;
	private boolean parseTaxid=true;
	private boolean writeLineage=true;
	/** Canonicalize each record's taxID to the tree's current node id, resolving
	 * merged/synonym NCBI taxIDs (getNode follows mergedMap).  Matches
	 * CladeLoader.remapKeptTids so the sketch and spectra DBs agree on taxID.
	 * Requires the tree; a no-op when the tree is absent. */
	private boolean useTree=true;
	private boolean storeKmers=false;
	private String blacklistFile=null;

	/*--------------------------------------------------------------*/
	/*----------------           Constants          ----------------*/
	/*--------------------------------------------------------------*/

	static final int PER_FILE=0, PER_SEQUENCE=1, PER_TID=2;
	private static final PrintStream outstream=System.err;
}
