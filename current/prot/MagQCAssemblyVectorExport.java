package prot;

import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Locale;

import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import parse.LineParser1;
import parse.Parse;
import structures.ByteBuilder;

/**
 * Exports exact native serving inputs for an existing assembly benchmark.
 * Calls the unchanged public batch engine and retains its already-formatted rows;
 * it does not reconstruct features or attach training labels.
 *
 * Each vector row carries the input path. Selected gene calls can also be exported
 * during the same run.
 *
 * @author Yoimiya
 */
public final class MagQCAssemblyVectorExport{

	/**
	 * Accepts public ProkCC options plus vectors=NEW, expectedinputs=N and optional calls=NEW.
	 *
	 * Runs the public assembly batch, checks the retained vector widths, and writes
	 * the vector file in batch order. The optional selected-call file requires the
	 * embedded caller profile and expanded serving assignment. The report, vector,
	 * and selected-call paths must be distinct. A failure may leave partial output.
	 *
	 * @param args Public batch options plus a new {@code vectors} output, positive
	 *        {@code expectedinputs}, and optional new {@code calls} output
	 * @throws Exception If the batch or export fails
	 */
	public static void main(String[] args) throws Exception{
		String vectors=null, calls=null;
		int expected=-1;
		final ArrayList<String> forwarded=new ArrayList<String>();
		for(String arg:args){
			final int eq=arg.indexOf('=');
			final String key=(eq<0 ? arg : arg.substring(0, eq)).toLowerCase(Locale.ROOT);
			if(key.equals("vectors")){
				if(vectors!=null || eq<0){throw new IllegalArgumentException("Specify vectors= once");}
				vectors=arg.substring(eq+1);
			}else if(key.equals("calls")){
				if(calls!=null || eq<0){throw new IllegalArgumentException("Specify calls= once");}
				calls=arg.substring(eq+1);
			}else if(key.equals("expectedinputs")){
				if(expected!=-1 || eq<0){throw new IllegalArgumentException("Specify expectedinputs= once");}
				expected=Parse.parseIntKMG(arg.substring(eq+1));
			}else{forwarded.add(arg);}
		}
		if(vectors==null || vectors.isEmpty() || expected<1){
			throw new IllegalArgumentException("vectors=NEW and positive expectedinputs= are required");
		}
		final FileFormat output=FileFormat.testOutput(vectors, FileFormat.TEXT, null, true, false, false, false);
		if(output.stdio() || output.devnull() || !output.canWrite()){
			throw new IllegalArgumentException("Vector output must be a new writable file: "+vectors);
		}
		final String[] nativeArgs=forwarded.toArray(new String[forwarded.size()]);
		final String report=MagQCAssemblyBatch.parseOptions(nativeArgs).get("out");
		if(report!=null && Paths.get(report).toAbsolutePath().normalize().equals(Paths.get(vectors).toAbsolutePath().normalize())){
			throw new IllegalArgumentException("Report and vector outputs must be distinct");
		}
		final MagQCAssemblyBatch batch=new MagQCAssemblyBatch(nativeArgs, true);
		if(calls==null){batch.process();}
		else{
			batch.requireCallCapture();
			if(calls.isEmpty() || samePath(calls, vectors) || report!=null && samePath(calls, report)){
				throw new IllegalArgumentException("Call, vector and report outputs must be distinct named files");
			}
			for(final MagQCAssemblyBatch.Job job:batch.jobs){
				if(job.path.indexOf('\t')>=0 || job.path.indexOf('\n')>=0 || job.path.indexOf('\r')>=0){
					throw new IllegalArgumentException("Input path cannot be represented in the selected-call table: "+job.path);
				}
			}
			try(final CallCapture capture=new CallCapture(calls, batch.jobs)){
				batch.process();
				capture.verifyComplete();
			}
			System.out.println("SELECTED_CALL_EXPORT_PASS bins="+batch.jobs.size());
		}
		final LineParser1 parser=new LineParser1('\t');
		for(MagQCAssemblyBatch.Job job:batch.jobs){
			if(job.vector==null || job.vector.length==0 || job.vector[job.vector.length-1]!='\n'){
				throw new IllegalStateException("Native formatter did not retain a complete row: "+job.path);
			}
			if(job.path.indexOf('\t')>=0 || job.path.indexOf('\n')>=0 || job.path.indexOf('\r')>=0){
				throw new IllegalArgumentException("Input path cannot be represented in TSV: "+job.path);
			}
			parser.set(job.vector);
			if(parser.terms()!=expected){
				throw new IllegalStateException("Serving input width "+parser.terms()+" != "+expected+": "+job.path);
			}
		}
		write(output, batch, expected);
		System.out.println("ASSEMBLY_VECTOR_EXPORT_PASS rows="+batch.jobs.size()+" inputs="+expected);
	}

	/** Compares normalized absolute paths without resolving symbolic links. */
	private static boolean samePath(final String a, final String b){
		assert(a!=null && b!=null) : "Output aliases are checked only after named paths are parsed";
		return Paths.get(a).toAbsolutePath().normalize().equals(Paths.get(b).toAbsolutePath().normalize());
	}

	/**
	 * Uses one writer and worker buffers. Bins may interleave but each bin retains native call order.
	 *
	 * Each bin has its own observer. A worker checks the 65,536-byte flush
	 * threshold after adding a complete row, so one row can exceed it. The
	 * caller closes the writer after the batch workers join.
	 */
	static final class CallCapture implements AutoCloseable{
		/** Starts the selected-call file and attaches a fresh observer to each job. */
		CallCapture(final String path, final ArrayList<MagQCAssemblyBatch.Job> jobs){
			final FileFormat format=FileFormat.testOutput(path, FileFormat.TEXT, null, true, false, false, false);
			if(format==null || format.stdio() || format.devnull() || !format.canWrite()){
				throw new IllegalArgumentException("Selected calls require a new writable file: "+path);
			}
			finished=new boolean[jobs.size()];
			for(int i=0; i<jobs.size(); i++){
				final MagQCAssemblyBatch.Job job=jobs.get(i);
				if(job.index!=i || job.callObserver!=null){throw new IllegalStateException("Each native bin requires one fresh call observer");}
			}
			writer=new ByteStreamWriter(format);
			try{
				writer.start();
				writer.print(new ByteBuilder("#schema\tmagqc_selected_calls_v1\n#bins\t").append(jobs.size())
					.append("\n#coordinates\tzero_based_inclusive\n#text\tutf8_percent_escape_controls_and_percent")
					.append("\n#columns\tbin_id\tcontig_key\tsequence_id\tstart\tstop\tstrand\tframe\ttype")
					.append("\tncrna_family\ttrna_model\tanticodon\tstart_truncated\tstop_truncated\tncrna_partial")
					.append("\torf_score_f32bits\tstart_score_f32bits\tstop_score_f32bits\tkmer_score_f32bits\n"));
				for(int i=0; i<jobs.size(); i++){jobs.get(i).callObserver=new Sink(jobs.get(i).path, i);}
			}catch(RuntimeException|Error failure){
				try{
					if(writer.getState()==Thread.State.NEW){writer.closeBeforeStart();}
					else if(writer.poisonAndWait()){throw new IllegalStateException("Selected-call writer startup cleanup failed");}
				}catch(RuntimeException|Error cleanup){failure.addSuppressed(cleanup);}
				throw failure;
			}
		}
		/** Requires every bin to finish after the batch workers have joined. */
		void verifyComplete(){
			for(int i=0; i<finished.length; i++){
				if(!finished[i]){throw new IllegalStateException("Selected-call export did not finish bin "+i);}
			}
		}
		/** Closes the writer and reports any write error after all producers stop. */
		@Override
		public void close(){
			if(writer.poisonAndWait()){throw new IllegalStateException("Failed writing selected calls");}
		}
		private final class Sink implements FastaInCacheRowBuilder.CallObserver{
			Sink(final String bin_, final int index_){
				bin=MagQCReplayText.appendCapture(new ByteBuilder(), bin_).toBytes();
				index=index_;
			}
			/** Copies the call's original contig coordinates and raw score bits into the bin's buffer. */
			@Override
			public void feature(final stream.Read read, final String contig, final prok.Orf orf){
				if(orf==null || read==null || contig==null || finished[index] || orf.start<0 ||
					orf.stop<orf.start || orf.stop>=read.length()){
					throw new IllegalStateException("Call capture requires an unfinished bin and original contig coordinates");
				}
				if(buffer==null){buffer=new ByteBuilder(65536);}
				// Reuse the native genome-capture encoding; GFF rounds scores and truncates non-ASCII names.
				if(read!=lastContig){
					final ByteBuilder text=new ByteBuilder();
					MagQCReplayText.appendCapture(text, contig).tab();
					MagQCReplayText.appendCapture(text, read.id).tab();
					contigPrefix=text.toBytes();
					lastContig=read;
				}
				buffer.append(bin).tab().append(contigPrefix);
				buffer.append(orf.start).tab().append(orf.stop).tab().append(orf.strand).tab()
					.append(orf.frame).tab().append(orf.type).tab();
				MagQCReplayText.appendCapture(buffer, orf.ncrnaFamily).tab();
				MagQCReplayText.appendCapture(buffer, orf.trnaModel).tab();
				MagQCReplayText.appendCapture(buffer, orf.trnaAnticodon).tab();
				buffer.append(orf.startTruncated).tab().append(orf.stopTruncated).tab().append(orf.ncrnaPartial).tab()
					.append(Float.floatToRawIntBits(orf.orfScore)).tab().append(Float.floatToRawIntBits(orf.startScore)).tab()
					.append(Float.floatToRawIntBits(orf.stopScore)).tab().append(Float.floatToRawIntBits(orf.kmerScore)).nl();
				if(buffer.length()>=65536){flush();}
			}
			private void flush(){
				if(buffer!=null && buffer.length()>0){
					// ByteStreamWriter.print copies into its shared buffer; protect that copy once per block.
					synchronized(writer){writer.print(buffer);}
					buffer.clear();
				}
			}
			/** Flushes the final block and marks the bin complete exactly once. */
			@Override
			public void finish(){
				if(finished[index]){throw new IllegalStateException("A bin's selected calls were completed twice");}
				flush();
				buffer=null;
				lastContig=null;
				contigPrefix=null;
				finished[index]=true;
			}
			private final byte[] bin;
			private final int index;
			private ByteBuilder buffer;
			private stream.Read lastContig;
			private byte[] contigPrefix;
		}
		private final ByteStreamWriter writer;
		private final boolean[] finished;
	}

	/**
	 * Writes input-path keys followed by unchanged native feature bytes, in report order.
	 *
	 * Writes caller provenance before the retained vector rows.
	 *
	 * @param output Output file description
	 * @param batch Completed batch with validated paths and retained feature rows
	 * @param expected Number of feature fields per row, excluding the path
	 */
	static void write(FileFormat output, MagQCAssemblyBatch batch, int expected){
		final ArrayList<MagQCAssemblyBatch.Job> jobs=batch.jobs;
		assert(expected>0 && !jobs.isEmpty()) : "Native batch output requires positive width and at least one completed bin";
		final ByteStreamWriter writer=new ByteStreamWriter(output);
		final ByteBuilder row=new ByteBuilder(131072);
		writer.start();
		try{
			row.append("#schema\tmagqc_serving_vectors_v1\n#inputs\t").append(expected).nl();
			batch.appendCallerOptions(row);
			writer.print(row);
			for(MagQCAssemblyBatch.Job job:jobs){
				row.clear().append(job.path).tab().append(job.vector);
				writer.print(row.toBytes());
			}
		}finally{
			if(writer.poisonAndWait()){throw new IllegalStateException("Failed writing retained native serving vectors");}
		}
	}
}
