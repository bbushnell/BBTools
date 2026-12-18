package prot;

import java.io.InputStream;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.concurrent.atomic.AtomicReference;

import fileIO.ByteFile;
import fileIO.ByteFile1;
import fileIO.FileFormat;
import parse.LineParser1;
import structures.ListNum;

/** Workers pull aligned five-line records and retain private parsed batches.
 * The master combines them in physical file order only after all workers join.
 * No additional producer, work queue, reference hashing or second input pass.
 * @author Keqing
 */
public final class FamilyReferenceLoader{

	private FamilyReferenceLoader(){}

	public static final String STRUCTURAL_METADATA_HEADER="rank\tfamily_id\tmembers\tresidues\tlength_median\thydrophobicity_mean\tlength_mean\tlength_sample_sd\tgc_mean\tgc_sample_sd\thh\tcaga";
	public static final String STRUCTURAL_METADATA_HEADER_V2=STRUCTURAL_METADATA_HEADER+"\thh_sample_sd\tcaga_sample_sd";

	/** Small ranking/length table accompanies the normal reference payload. Reserved fields stay unavailable. */
	public static final class StructuralMetadata{
		/**
		 * Reads optional canonical DDL layout metadata before the table header.
		 * Without that line, stored keys use the legacy 16-bit layout. Every live
		 * family's stored registers are checked against the selected layout;
		 * loading does not convert or re-encode those keys.
		 */
		public StructuralMetadata(Loaded references,String path){
			if(references==null || !references.structuralOnly){throw new IllegalArgumentException("Metadata requires structural references");}
			final int n=references.all.length;
			lengthMedians=new double[references.live.length];kdMeans=new double[lengthMedians.length];
			lengthMeans=new double[n];lengthSampleSds=new double[n];
			gcMeans=new double[n];gcSampleSds=new double[n];hhMeans=new double[n];hhSampleSds=new double[n];
			cagaMeans=new double[n];cagaSampleSds=new double[n];hasGc=new boolean[n];hasDimers=new boolean[n];
			java.util.Arrays.fill(lengthMeans,Double.NaN);
			final ByteFile input=ByteFile.makeByteFile1(path,false);
			final LineParser1 row=new LineParser1('\t');
			int physical=0,live=0;
			ddl.DDLKeyLayout layout=ddl.DDLKeyLayout.LEGACY16;
			try{
				byte[] header=input.nextLine();
				if(header!=null && header.length>0 && header[0]=='#'){
					layout=ddl.DDLKeyLayout.fromMetadata(new String(header,java.nio.charset.StandardCharsets.US_ASCII));
					header=input.nextLine();
				}
				final boolean measured=java.util.Arrays.equals(header,STRUCTURAL_METADATA_HEADER_V2.getBytes(java.nio.charset.StandardCharsets.US_ASCII));
				if(!measured && !java.util.Arrays.equals(header,STRUCTURAL_METADATA_HEADER.getBytes(java.nio.charset.StandardCharsets.US_ASCII))){
					throw new IllegalArgumentException("Unexpected saved member metadata header");
				}
				for(byte[] line=input.nextLine();line!=null;line=input.nextLine()){
					row.set(line);
					if(row.terms()!=(measured ? 14 : 12) || physical>=n){throw new IllegalArgumentException("Unexpected saved member row");}
					final FamilyReference f=references.all[physical++];
					if(row.parseInt(0)!=f.rank || !row.termEquals(f.id,1) || row.parseLong(2)!=f.members || row.parseLong(3)!=f.residues){
						throw new IllegalArgumentException("Saved metadata family/census differs: "+f.id);
					}
					if(!measured || f.members==0){
						for(int col=8;col<row.terms();col++){if(!row.termEquals("NA",col)){throw new IllegalArgumentException("Unmeasured GC/HH/CAGA fields must be NA");}}
					}else{
						hasGc[f.rank]=moments(row,8,9,f,gcMeans,gcSampleSds);
						final boolean hh=moments(row,10,12,f,hhMeans,hhSampleSds);
						final boolean caga=moments(row,11,13,f,cagaMeans,cagaSampleSds);
						if(hh!=caga){throw new IllegalArgumentException("HH and CAGA must describe the same measured member set");}
						hasDimers[f.rank]=hh;
					}
					if(f.members==0){
						for(int col=4;col<8;col++){if(!row.termEquals("NA",col)){throw new IllegalArgumentException("Empty family has no length statistics");}}
						continue;
					}
					lengthMedians[live]=finite(row,4);kdMeans[live++]=finite(row,5);
					final double mean=finite(row,6),sd=finite(row,7);
					if(mean!=(double)f.residues/f.members || sd<0 || f.members==1 && sd!=0 || lengthMedians[live-1]<=0){
						throw new IllegalArgumentException("Inconsistent saved length statistics: "+f.id);
					}
					lengthMeans[f.rank]=mean;lengthSampleSds[f.rank]=sd;
				}
			}finally{if(input.close()){throw new IllegalStateException("Saved member metadata read failed");}}
			if(physical!=n || live!=references.live.length){throw new IllegalArgumentException("Incomplete saved member metadata");}
			keyLayout=layout;
			for(final FamilyReference family:references.live){
				for(final char key:family.ddl){
					if(!layout.validStored(key)){throw new IllegalArgumentException("Saved DDL key violates "+layout.name+" storage: "+family.id);}
				}
			}
		}
		private static double finite(LineParser1 row,int col){
			final double x=Double.parseDouble(row.parseString(col));
			if(!Double.isFinite(x)){throw new IllegalArgumentException("Nonfinite saved family statistic");}
			return x;
		}
		private static boolean moments(LineParser1 row,int meanCol,int sdCol,FamilyReference f,double[] means,double[] sds){
			if(row.termEquals("NA",meanCol)){
				if(!row.termEquals("NA",sdCol)){throw new IllegalArgumentException("Unavailable mean must have unavailable sample SD");}
				return false;
			}
			final double mean=finite(row,meanCol),sd=finite(row,sdCol);
			if(mean<0 || mean>1 || sd<0 || sd>1 || f.members==1 && sd!=0){
				throw new IllegalArgumentException("Invalid saved composition moments for family "+f.id);
			}
			means[f.rank]=mean;sds[f.rank]=sd;return true;
		}
		public final double[] lengthMedians,kdMeans,lengthMeans,lengthSampleSds;
		/** Indexed by physical rank. Presence bits guard inactive zero array entries. */
		public final double[] gcMeans,gcSampleSds,hhMeans,hhSampleSds,cagaMeans,cagaSampleSds;
		public final boolean[] hasGc,hasDimers;
		/** Validated layout for the stored live-family DDL keys, defaulting to legacy16 when no descriptor is present. */
		public final ddl.DDLKeyLayout keyLayout;
	}

	/** Validates an already constructed roster without serialization or parsing.
	 * Records own immutable payloads; copy only the outer array so caller reuse cannot reorder it.
	 */
	public static Loaded fromMemory(FamilyReferenceCodec.Header header, FamilyReference[] records){
		return fromMemory(header, records, false);
	}

	/** Caller explicitly promises to honor the returned header's geometry and span at every scoring site. */
	public static Loaded fromMemoryMetricBound(FamilyReferenceCodec.Header header, FamilyReference[] records){
		return fromMemory(header, records, true);
	}

	/** Resident structure has no fitted gates. The explicit structural wire loader
	 * preserves this mode; ordinary wire/fromMemory entries must never infer it.
	 * An explicit fixed policy supplies acceptance at the cascade boundary. */
	static Loaded fromMemoryStructural(FamilyReferenceCodec.Header header,FamilyReference[] records){
		if(header==null || records==null || records.length!=header.totalFamilies || records.length>1000000 || header.scalarZ!=0){
			throw new IllegalArgumentException("Structural references require matching resident census and no fitted scalar gates");
		}
		return validate(header,records.clone(),0,true,true);
	}

	private static Loaded fromMemory(FamilyReferenceCodec.Header header, FamilyReference[] records, boolean metricAware){
		if(header==null || records==null || records.length!=header.totalFamilies || records.length>1000000){
			throw new IllegalArgumentException("Resident references require a matching header and at most1000000 families");
		}
		if(FamilyReferenceCodec.structuralSchema(header.schema)){
			throw new IllegalArgumentException("Structural references require explicit fixed-policy loading, including resident records");
		}
		return validate(header, records.clone(), 0, metricAware);
	}

	/** Uses 200-line ByteFile1 batches, including the five-line header record.
	 * The caller must configure process-wide reader/decompression settings before
	 * loading, without concurrent readers changing those settings. Batch limits
	 * are restored after every load, including failures.
	 */
	public static Loaded load(String path, int threads, int maxFamilies){
		return load(path, threads, maxFamilies, false);
	}

	/** Accepts explicit package metrics as well as legacy files. The consumer must use header.alignmentMetric;
	 * this entry point is deliberately separate so old scoring clients fail closed on new packages.
	 */
	public static Loaded loadMetricBound(String path, int threads, int maxFamilies){
		return load(path, threads, maxFamilies, true);
	}

	/** Only the fixed-policy cascade may load the explicit member-derived wire schema. */
	public static Loaded loadStructural(String path,int threads,int maxFamilies){
		return load(path,threads,maxFamilies,true,true);
	}

	private static Loaded load(String path, int threads, int maxFamilies, boolean metricAware){
		return load(path,threads,maxFamilies,metricAware,false);
	}

	private static Loaded load(String path,int threads,int maxFamilies,boolean metricAware,boolean structural){
		if(path==null || path.isEmpty() || threads<1 || maxFamilies<0){
			throw new IllegalArgumentException("Require a reference path, positive threads and nonnegative maxFamilies");
		}
		if(FamilyReferenceA48.recognizes(path)){
			return FamilyReferenceA48.load(path, maxFamilies, metricAware, structural);
		}
		final long start=System.nanoTime();
		final Metrics metrics=new Metrics();
		final int oldLines=ByteFile.TARGET_LIST_SIZE, oldBytes=ByteFile.TARGET_LIST_BYTES;
		ByteFile input=null;
		Loaded loaded;
		Throwable failure=null;
		try{
			ByteFile.TARGET_LIST_SIZE=LINES_PER_BLOCK;
			ByteFile.TARGET_LIST_BYTES=100_000_000;
			// BF1 honors the fixed line limit in both scalar and SIMD paths.
			// Its inherited nextList serializes claims and supplies firstRecordNum.
			input=new ByteFile1(FileFormat.testInput(path, FileFormat.TEXT, null, false, true));
			final InputStream backend=input.is();
			metrics.inputClass=backend==null ? "unavailable" : backend.getClass().getName();
			metrics.open=System.nanoTime()-start;
			final int count=Math.min(threads, 1+maxFamilies/FAMILIES_PER_BLOCK);
			final ProcessThread[] workers=readWorkers(input, count, maxFamilies, metrics, metricAware);
			final long mergeStart=System.nanoTime();
			FamilyReferenceCodec.Header header=null;
			int blocks=0;
			for(ProcessThread worker : workers){
				blocks=Math.addExact(blocks, worker.blocks.size());
				if(worker.header!=null){
					if(header!=null){throw new IllegalArgumentException("Duplicate reference header batch");}
					header=worker.header;
				}
			}
			if(header==null){throw new IllegalArgumentException("Missing five-line reference header");}
			if(structural!=FamilyReferenceCodec.structuralSchema(header.schema)){
				throw new IllegalArgumentException("Saved structural profiles require the explicit fixed-policy loader");
			}
			final FamilyReference[] all=new FamilyReference[header.totalFamilies];
			for(ProcessThread worker : workers){
				for(ParsedBlock block : worker.blocks){
					if(block.first>all.length-block.records.length){
						throw new IllegalArgumentException("Family block exceeds header census at ordinal "+block.first);
					}
					for(int i=0; i<block.records.length; i++){
						final int ordinal=block.first+i;
						if(all[ordinal]!=null){throw new IllegalArgumentException("Duplicate family ordinal "+ordinal);}
						all[ordinal]=block.records[i];
					}
				}
			}
			metrics.merge=System.nanoTime()-mergeStart;
			final long censusStart=System.nanoTime();
			loaded=validate(header, all, blocks, metricAware,structural);
			metrics.census=System.nanoTime()-censusStart;
		}catch(Throwable problem){failure=problem; throw propagate(problem);}
		finally{
			final long closeStart=System.nanoTime();
			try{
				if(input!=null && input.close()){throw new IllegalStateException("Error reading or closing family reference: "+path);}
			}catch(Throwable closeFailure){
				if(failure!=null){failure.addSuppressed(closeFailure);}else{throw propagate(closeFailure);}
			}finally{
				metrics.close=System.nanoTime()-closeStart;
				ByteFile.TARGET_LIST_SIZE=oldLines; ByteFile.TARGET_LIST_BYTES=oldBytes;
			}
		}
		return new Loaded(loaded, new Timing(metrics, System.nanoTime()-start));
	}

	/** All worker state is private until join; a first failure stops further claims. */
	private static ProcessThread[] readWorkers(ByteFile input, int count, int maxFamilies, Metrics metrics, boolean metricAware){
		assert(input!=null && count>0) : "Worker claims require an open reader and at least one parser";
		final long start=System.nanoTime();
		final AtomicReference<Throwable> failure=new AtomicReference<>();
		final AtomicReference<FamilyReferenceCodec.Header> sharedHeader=new AtomicReference<>();
		final ProcessThread[] workers=new ProcessThread[count];
		for(int i=0; i<count; i++){workers[i]=new ProcessThread(input, maxFamilies, failure, sharedHeader, i, metricAware);}
		int started=0;
		boolean interrupted=false;
		try{
			if(count==1){workers[0].run();}
			else{for(ProcessThread worker : workers){worker.start(); started++;}}
		}catch(Throwable problem){failure.compareAndSet(null, problem);}
		finally{
			for(int i=0; i<started; i++){
				boolean joined=false;
				while(!joined){
					try{workers[i].join(); joined=true;}
					catch(InterruptedException problem){interrupted=true; failure.compareAndSet(null, problem);}
				}
			}
			for(ProcessThread worker : workers){
				metrics.readWorker+=worker.readNanos;
				metrics.parseWorker+=worker.parseNanos;
				metrics.codec.add(worker.codecTiming);
			}
			metrics.workers=System.nanoTime()-start;
			if(interrupted){Thread.currentThread().interrupt();}
		}
		if(failure.get()!=null){throw propagate(failure.get());}
		return workers;
	}

	/** Checks the whole-file identity contract and builds the live-only search view. */
	private static Loaded validate(FamilyReferenceCodec.Header header, FamilyReference[] all, int blocks, boolean metricAware){
		return validate(header,all,blocks,metricAware,false);
	}

	private static Loaded validate(FamilyReferenceCodec.Header header,FamilyReference[] all,int blocks,
			boolean metricAware,boolean structuralOnly){
		assert(all.length==header.totalFamilies) : "Result storage is allocated from the validated header census";
		if(!metricAware && !header.alignmentMetric.same(FamilyAlignmentMetric.LEGACY)){
			throw new IllegalArgumentException("Metric-bound references require an explicitly metric-aware scoring consumer");
		}
		final boolean[] ranks=new boolean[all.length];
		final boolean explicitAlignment=FamilyReferenceCodec.alignmentStateSchema(header.schema);
		final boolean explicitCosine=FamilyReferenceCodec.cosineStateSchema(header.schema);
		final HashSet<String> ids=new HashSet<>();
		final FamilyReference[] live=new FamilyReference[header.liveFamilies];
		int next=0;
		long members=0, residues=0, words=0;
		for(int i=0; i<all.length; i++){
			final FamilyReference family=all[i];
			if(family==null){throw new IllegalArgumentException("Missing family at file ordinal "+i+" of "+all.length);}
			// Wire formula floors/states describe fitted packages. Resident structure instead
			// requires absent calibration below; it never grants acceptance from these zeros.
			if(!structuralOnly){FamilyReferenceCodec.validateGates(family,header);}
			if(header.scalarZ==0 && family.scalarMask!=0){throw new IllegalArgumentException("Scalar-enabled family in a z=0 package: "+family.id);}
			if(family.rank>=ranks.length || ranks[family.rank]){throw new IllegalArgumentException("Duplicate or out-of-range family rank: "+family.rank);}
			ranks[family.rank]=true;
			if(!ids.add(family.id)){throw new IllegalArgumentException("Duplicate family ID: "+family.id);}
			if(family.members>0){
				if(family.ddl.length!=header.width){
					throw new IllegalArgumentException("Reference DDL width disagrees with package header: "+family.id+
						" observed="+family.ddl.length+" expected="+header.width);
				}
				if(structuralOnly){
					if(!family.explicitAlignmentCalibration || !family.explicitCosineCalibration ||
						family.alignmentCalibration!=FamilyReference.AlignmentCalibration.UNAVAILABLE ||
						family.cosineCalibration!=FamilyReference.CosineCalibration.UNAVAILABLE || family.scalarMask!=0 ||
						family.cosineLower!=0 || family.identityLower!=0 || family.blosumLower!=0 ||
						family.cosineAccept!=0 || family.identityUpper!=0 || family.blosumFinal!=0){
						throw new IllegalArgumentException("Structural live rows must declare absent calibration and zero unused gates: "+family.id);
					}
				}else if(family.explicitAlignmentCalibration!=explicitAlignment){
					throw new IllegalArgumentException("Reference alignment-state row disagrees with package header: "+family.id);
				}
				if(!structuralOnly && family.explicitCosineCalibration!=explicitCosine){
					throw new IllegalArgumentException("Reference cosine-state row disagrees with package header: "+family.id);
				}
				if(family.spectrum.length!=header.spectrumWidth){
					throw new IllegalArgumentException("Reference spectrum width disagrees with package header: "+family.id+
						" observed="+family.spectrum.length+" expected="+header.spectrumWidth);
				}
				if(next==live.length){throw new IllegalArgumentException("Live family count exceeds header census");}
				live[next++]=family;
			}
			try{
				members=Math.addExact(members, family.members);
				residues=Math.addExact(residues, family.residues);
				words=Math.addExact(words, family.validWords);
			}catch(ArithmeticException problem){throw new IllegalArgumentException("Family count total overflow at "+family.id, problem);}
		}
		if(next!=header.liveFamilies || all.length-next!=header.emptyFamilies){
			throw new IllegalArgumentException("Reference live/empty census does not match header");
		}
		return new Loaded(header, all, live, members, residues, words, blocks, structuralOnly);
	}

	static Loaded fromDecodedWire(final FamilyReferenceCodec.Header header, final FamilyReference[] all,
			final int blocks, final boolean metricAware, final boolean structuralOnly){
		if(header==null || all==null || all.length!=header.totalFamilies || all.length>1000000){
			throw new IllegalArgumentException("Decoded references require a matching header and at most1000000 families");
		}
		return validate(header, all, blocks, metricAware, structuralOnly);
	}

	private static RuntimeException propagate(Throwable problem){
		if(problem instanceof Error){throw (Error)problem;}
		if(problem instanceof RuntimeException){return (RuntimeException)problem;}
		return new IllegalStateException("Family reference loading failed", problem);
	}

	/** Published arrays: all follows physical order; live excludes only zero-member rows. */
	public static final class Loaded{
		private Loaded(Loaded data, Timing timing){
			header=data.header; all=data.all; live=data.live; members=data.members;
			residues=data.residues; validWords=data.validWords; blocks=data.blocks; this.timing=timing;
			structuralOnly=data.structuralOnly;
		}
		private Loaded(FamilyReferenceCodec.Header header, FamilyReference[] all, FamilyReference[] live,
				long members, long residues, long validWords, int blocks,boolean structuralOnly_){
			this.header=header; this.all=all; this.live=live; this.members=members;
			this.residues=residues; this.validWords=validWords; this.blocks=blocks; timing=null;
			structuralOnly=structuralOnly_;
		}
		public final FamilyReferenceCodec.Header header;
		public final FamilyReference[] all, live;
		public final long members, residues, validWords;
		/** Physical 200-line batches, including the batch containing the header. */
		public final int blocks;
		public final Timing timing;
		/** True only for the explicit resident entry; never a wire-schema or measured-gate claim. */
		public final boolean structuralOnly;
	}

	/** Master phases are disjoint. Worker read/parse sums overlap each other and
	 * workerPhaseWallNanos; reading includes the ByteFile monitor and decompression waits. */
	public static final class Timing{
		private Timing(Metrics m, long total){
			totalWallNanos=total; openWallNanos=m.open; workerPhaseWallNanos=m.workers;
			readBatchWorkerNanos=m.readWorker; parseWorkerNanos=m.parseWorker;
			mergeWallNanos=m.merge; censusWallNanos=m.census; closeWallNanos=m.close;
			parsedRecords=m.codec.records; metadataGatesWorkerNanos=m.codec.metadataGatesNanos;
			consensusDdlWorkerNanos=m.codec.consensusDdlNanos; spectrumWorkerNanos=m.codec.spectrumNanos;
			dtoNormWorkerNanos=m.codec.dtoNormNanos;
			inputClass=m.inputClass;
			assert(total>=m.open+m.workers+m.merge+m.census+m.close) : "Disjoint master phases must fit within loader wall time";
		}
		public final long totalWallNanos,openWallNanos,workerPhaseWallNanos,mergeWallNanos,censusWallNanos,closeWallNanos;
		public final long readBatchWorkerNanos,parseWorkerNanos,parsedRecords;
		public final long metadataGatesWorkerNanos,consensusDdlWorkerNanos,spectrumWorkerNanos,dtoNormWorkerNanos;
		public final String inputClass;
	}

	private static final class Metrics{
		long open,workers,readWorker,parseWorker,merge,census,close;
		final FamilyReferenceCodec.ParseTiming codec=new FamilyReferenceCodec.ParseTiming();
		String inputClass;
	}

	private static final class ProcessThread extends Thread{
		ProcessThread(ByteFile input, int maxFamilies, AtomicReference<Throwable> failure,
				AtomicReference<FamilyReferenceCodec.Header> sharedHeader, int id, boolean metricAware){
			super("FamilyReferenceLoader-"+id);
			this.input=input; this.maxFamilies=maxFamilies; this.failure=failure;
			this.sharedHeader=sharedHeader; this.metricAware=metricAware;
		}
		@Override
		public void run(){
			try{
				final LineParser1 parser=new LineParser1('\t');
				while(failure.get()==null){
					if(Thread.currentThread().isInterrupted()){throw new InterruptedException("Reference parser interrupted");}
					final long readStart=System.nanoTime();
					final ListNum<byte[]> lines;
					try{lines=input.nextList();}finally{readNanos+=System.nanoTime()-readStart;}
					if(lines==null){break;}
					final long parseStart=System.nanoTime();
					try{parse(lines, parser);}finally{parseNanos+=System.nanoTime()-parseStart;}
				}
			}catch(Throwable problem){failure.compareAndSet(null, problem);}
		}
		private void parse(ListNum<byte[]> batch, LineParser1 parser){
			final int size=batch.size();
			if(size<1 || size>LINES_PER_BLOCK || size%FamilyReferenceCodec.LINES_PER_FAMILY!=0 ||
				batch.firstRecordNum<0 || batch.firstRecordNum%FamilyReferenceCodec.LINES_PER_FAMILY!=0){
				throw new IllegalArgumentException("Incomplete or misaligned five-line batch at line "+batch.firstRecordNum+", lines="+size);
			}
			final byte[][] lines=batch.list.toArray(new byte[size][]);
			final boolean first=batch.firstRecordNum==0;
			final int offset=first ? FamilyReferenceCodec.LINES_PER_FAMILY : 0;
			final FamilyReferenceCodec.Header parseHeader;
			if(first){
				header=metricAware ? FamilyReferenceCodec.parseMetricBoundHeader(lines, 0, parser) :
					FamilyReferenceCodec.parseHeader(lines, 0, parser);
				if(header.totalFamilies>maxFamilies){throw new IllegalArgumentException("Reference census exceeds maxFamilies="+maxFamilies);}
				if(!sharedHeader.compareAndSet(null, header)){throw new IllegalArgumentException("Duplicate reference header batch");}
				parseHeader=header;
			}else{parseHeader=awaitHeader();}
			final long ordinal=first ? 0 : batch.firstRecordNum/FamilyReferenceCodec.LINES_PER_FAMILY-1;
			final int count=(size-offset)/FamilyReferenceCodec.LINES_PER_FAMILY;
			if(ordinal>maxFamilies-count){throw new IllegalArgumentException("Reference data exceeds maxFamilies at ordinal "+ordinal);}
			final FamilyReference[] records=new FamilyReference[count];
			for(int i=0; i<count; i++){
				try{records[i]=FamilyReferenceCodec.parseFiveLinesAnySpectrum(lines,
					offset+i*FamilyReferenceCodec.LINES_PER_FAMILY, parser, codecTiming, parseHeader);}
				catch(IllegalArgumentException problem){throw new IllegalArgumentException("Invalid family at file ordinal "+(ordinal+i)+": "+problem.getMessage(), problem);}
			}
			blocks.add(new ParsedBlock((int)ordinal, records));
		}
		private FamilyReferenceCodec.Header awaitHeader(){
			FamilyReferenceCodec.Header h=null;
			while((h=sharedHeader.get())==null){
				final Throwable problem=failure.get();
				if(problem!=null){throw propagate(problem);}
				Thread.yield();
			}
			return h;
		}
		private final ByteFile input;
		private final int maxFamilies;
		private final AtomicReference<Throwable> failure;
		private final AtomicReference<FamilyReferenceCodec.Header> sharedHeader;
		private final boolean metricAware;
		private final ArrayList<ParsedBlock> blocks=new ArrayList<>();
		private FamilyReferenceCodec.Header header;
		private long readNanos,parseNanos;
		private final FamilyReferenceCodec.ParseTiming codecTiming=new FamilyReferenceCodec.ParseTiming();
	}

	private static final class ParsedBlock{
		ParsedBlock(int first, FamilyReference[] records){
			assert(first>=0 && records!=null) : "A parsed batch retains its physical family origin and owned records";
			this.first=first; this.records=records;
		}
		final int first;
		final FamilyReference[] records;
	}

	public static final int FAMILIES_PER_BLOCK=40;
	public static final int LINES_PER_BLOCK=200;
}
