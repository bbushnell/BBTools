package ddl;

import java.util.ArrayList;
import java.util.concurrent.atomic.AtomicReference;

import cardinality.DynamicDemiLog;
import fileIO.ByteFile;
import fileIO.FileFormat;
import parse.LineParser1;
import shared.Shared;
import shared.Tools;
import stream.JobQueue;
import structures.ListNum;

/**
 * Multithreaded DDL file loader using producer-consumer pattern.
 * Single producer reads lines and bundles complete DDL records;
 * N worker threads parse records into DDLRecord objects in parallel.
 *
 * @author Eru
 * @date April 2026
 */
public class DDLLoaderMT {

	public static ArrayList<DDLRecord> loadFile(String path, int k){
		return loadFile(path, k, Shared.threads());
	}

	public static ArrayList<DDLRecord> loadFile(String path, int k, int threads){
		return loadFile(path, k, threads, 0);
	}

	public static ArrayList<DDLRecord> loadFile(String path, int k, int threads, int byteFileType){
		return loadFile(path, k, threads, byteFileType, null);
	}

	static ArrayList<DDLRecord> loadFile(String path, int k, int threads, int byteFileType, DDLLoader.FileHeader fileHeader){
		if(threads<2){return DDLLoader.loadFile(path, k, fileHeader);}

		final FileFormat ff=FileFormat.testInput(path, FileFormat.TEXT, null, false, true);
		final ByteFile bf=ByteFile.makeByteFile(ff, byteFileType);

		final JobQueue<ListNum<ArrayList<byte[]>>> queue=
				new JobQueue<>(threads+4, true, true, 0);

		final ArrayList<ArrayList<DDLRecord>> parsedBatches=new ArrayList<>();
		final Thread[] workers=new Thread[threads];
		final AtomicReference<Throwable> failure=new AtomicReference<>();
		long produced=0;
		int started=0;
		try{
			for(int i=0; i<threads; i++){
				workers[i]=new Thread(() -> {
					try{consume(queue, parsedBatches, k);}
					catch(RuntimeException | Error cause){abort(queue, failure, cause);}
				}, "DDLLoaderMT-"+i);
				workers[i].start();
				started++;
			}
			produced=produce(bf, queue, path, failure, fileHeader);
		}catch(RuntimeException | Error cause){
			abort(queue, failure, cause);
		}

		boolean interrupted=Thread.interrupted();
		if(interrupted){abort(queue, failure, new InterruptedException(path));}
		for(int i=0; i<started; i++){
			while(workers[i].isAlive()){
				try{workers[i].join();}
				catch(InterruptedException cause){
					interrupted=true;
					abort(queue, failure, cause);
				}
			}
		}
		try{
			if(bf.close()){abort(queue, failure, new IllegalStateException("Error reading DDL file "+path));}
		}catch(RuntimeException | Error cause){
			abort(queue, failure, cause);
		}
		if(interrupted){Thread.currentThread().interrupt();}
		final Throwable cause=failure.get();
		if(cause instanceof RuntimeException){throw (RuntimeException)cause;}
		if(cause instanceof Error){throw (Error)cause;}
		if(cause!=null || Thread.currentThread().isInterrupted()){
			throw new IllegalStateException("Interrupted while loading DDL file "+path,
					cause==null ? new InterruptedException(path) : cause);
		}

		final ArrayList<DDLRecord> merged=new ArrayList<>();
		for(ArrayList<DDLRecord> results : parsedBatches){
			merged.addAll(results);
		}
		if(merged.size()!=produced){
			throw new IllegalStateException("Read "+produced+" DDL records from "+path+" but workers returned "+merged.size());
		}
		return merged;
	}

	private static void abort(JobQueue<ListNum<ArrayList<byte[]>>> queue,
			AtomicReference<Throwable> failure, Throwable cause){
		if(failure.compareAndSet(null, cause)){
			queue.poison(new ListNum<>(null, 0, true, false), true);
		}else{
			final Throwable first=failure.get();
			if(first!=cause){first.addSuppressed(cause);}
		}
	}

	private static final byte[] PREFIX_HAS_KMERS="#haskmers\t".getBytes();
	private static final byte[] PREFIX_EXPONENT="#exponent".getBytes();
	private static final byte[] PREFIX_K="#k".getBytes();
	private static final byte[] PREFIX_SEED="#seed\t".getBytes();
	private static final byte[] PREFIX_BLACKLIST="#blacklist\t".getBytes();

	private static long produce(ByteFile bf,
			JobQueue<ListNum<ArrayList<byte[]>>> queue, String path, AtomicReference<Throwable> failure, DDLLoader.FileHeader fileHeader){
		long id=0, records=0;
		ArrayList<ArrayList<byte[]>> bundle=new ArrayList<>(RECORDS_PER_BUNDLE);
		ArrayList<byte[]> currentRecord=new ArrayList<>(12);

		final LineParser1 header=new LineParser1('\t');
		boolean hasKmers=false;
		for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
			if(failure.get()!=null || Thread.currentThread().isInterrupted()){return records;}
			if(line.length<1){continue;}
			if(Tools.startsWith(line, PREFIX_EXPONENT, 0)){
				header.set(line);
				if(header.terms()>=2){DynamicDemiLog.setExponent((int)header.parseLong(1), true, path);}
				continue;
			}
			if(Tools.startsWith(line, PREFIX_K, 0)){
				header.set(line);
				if(header.terms()>=2){
					final int k=(int)header.parseLong(1);
					DDLLoader.setFileK(k, path);
					if(fileHeader!=null && k>0){fileHeader.k=k;}
				}
				continue;
			}
			if(fileHeader!=null && line[0]=='#'){
				if(Tools.startsWith(line, PREFIX_SEED, 0)){
					header.set(line);
					if(header.terms()>=2){fileHeader.seed=header.parseLong(1);}
					continue;
				}
				if(Tools.startsWith(line, PREFIX_BLACKLIST, 0)){
					header.set(line);
					if(header.terms()>=2){fileHeader.blacklist=header.parseString(1);}
					continue;
				}
			}
			currentRecord.add(line);
			if(line[0]=='#'){
				if(Tools.startsWith(line, PREFIX_HAS_KMERS, 0)){
					header.set(line);
					hasKmers=header.terms()>=2 && header.parseLong(1)>0;
				}
				continue;
			}
			// The bucket array ends the record, followed by its optional literal k-mer array.
			// Record IDs and taxIDs are independent headers and may occur together or be absent.
			if(hasKmers){
				byte[] kmers=bf.nextLine();
				if(kmers!=null){currentRecord.add(kmers);}
				hasKmers=false;
			}
			bundle.add(currentRecord);
			records++;
			currentRecord=new ArrayList<>(12);
			if(bundle.size()>=RECORDS_PER_BUNDLE){
				queue.add(new ListNum<>(bundle, id++));
				bundle=new ArrayList<>(RECORDS_PER_BUNDLE);
			}
		}

		// Queue the final bundle in order, even when the last data bundle was exactly full.
		queue.add(new ListNum<>(bundle, id, false, true));
		return records;
	}

	private static void consume(JobQueue<ListNum<ArrayList<byte[]>>> queue,
			ArrayList<ArrayList<DDLRecord>> parsedBatches, int k){
		final LineParser1 lp=new LineParser1('\t');
		for(ListNum<ArrayList<byte[]>> batch=queue.take();
				batch!=null; batch=queue.take()){
			final ArrayList<DDLRecord> results=new ArrayList<>(batch.size());
			for(ArrayList<byte[]> recordLines : batch){
				DDLRecord rec=parseRecord(recordLines, lp, k);
				if(rec!=null){results.add(rec);}
			}
			// Workers can finish out of order. Keep each parsed bundle at its input position.
			final int index=Math.toIntExact(batch.id);
			synchronized(parsedBatches){
				while(parsedBatches.size()<=index){parsedBatches.add(null);}
				parsedBatches.set(index, results);
			}
		}
	}

	private static DDLRecord parseRecord(ArrayList<byte[]> lines, LineParser1 lp, int k){
		long recId=-1;
		int tid=-1;
		String name=null, file=null, origin=null, lineage=null;
		long bases=0;
		int contigs=0;
		float gc=-1;
		int offset=-1;
		boolean hasKmers=false;
		//A kmer-bearing record has TWO non-# lines: the DDL bucket data, then the kmer data (matching
		//DDLLoader.appendRecord's write order).  Keep them separate; the last-line-wins idiom would
		//silently drop the DDL line and parse the kmer line as buckets.
		byte[] dataLine=null, kmerLine=null;

		for(byte[] line : lines){
			if(line.length<1){continue;}
			if(line[0]=='#'){
				lp.set(line);
				if(lp.terms()<2){continue;}
				if(lp.termEquals("#id", 0)){recId=lp.parseLong(1);}
				else if(lp.termEquals("#tid", 0)){tid=(int)lp.parseLong(1);}
				else if(lp.termEquals("#name", 0)){name=lp.parseString(1);}
				else if(lp.termEquals("#file", 0)){file=lp.parseString(1);}
				else if(lp.termEquals("#bases", 0)){bases=lp.parseLong(1);}
				else if(lp.termEquals("#contigs", 0)){contigs=(int)lp.parseLong(1);}
				else if(lp.termEquals("#gc", 0)){gc=lp.parseFloat(1);}
				else if(lp.termEquals("#origin", 0)){origin=lp.parseString(1);}
				else if(lp.termEquals("#lineage", 0)){lineage=lp.parseString(1);}
				else if(lp.termEquals("#offset", 0)){offset=(int)lp.parseLong(1);}
				else if(lp.termEquals("#haskmers", 0)){hasKmers=lp.parseLong(1)>0;}
			}else if(dataLine==null){
				dataLine=line;
			}else{
				kmerLine=line;
			}
		}

		if(dataLine==null){return null;}

		long[] kmers=null;
		if(hasKmers && kmerLine!=null && kmerLine.length>0){
			kmers=DDLLoader.parseKmers(kmerLine, lp);
		}
		DynamicDemiLog ddl=DDLLoader.parseDDL(dataLine, lp, k, offset, kmers);
		DDLRecord rec=new DDLRecord(ddl, recId, tid, name);
		rec.filename=file;
		rec.bases=bases;
		rec.contigs=contigs;
		rec.gc=gc;
		rec.origin=origin;
		rec.lineage=lineage;
		rec.cardinality=ddl.cardinality();
		return rec;
	}

	private static final int RECORDS_PER_BUNDLE=32;

}
