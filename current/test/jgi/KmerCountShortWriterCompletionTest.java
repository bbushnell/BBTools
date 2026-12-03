package test.jgi;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Arrays;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicReference;

import fileIO.FileFormat;
import jgi.KmerCountShort;
import stream.Read;

/**
 * Fresh-JVM KmerCountShort stdout writer-completion checks.
 * <p>
 * Each run invokes one public helper or public main call while stdout is replaced
 * by a fixture-owned {@link PrintStream}.  The fixture records the product call's
 * return or exception before any test-side drain/join, so baseline cleanup cannot
 * hide silent late-flush failures.  Expected usage:
 * {@code case=public-tsv-healthy|public-fasta-healthy|public-tsv-late-flush|}
 * {@code public-fasta-late-flush|process-tsv-healthy|process-fasta-healthy|}
 * {@code process-tsv-late-flush|process-fasta-late-flush expect=baseline|fixed}.
 *
 * @author Jean
 */
public final class KmerCountShortWriterCompletionTest{

	/** Runs one fixture case. */
	public static void main(final String[] args) throws Exception{
		boolean assertions=false;
		assert(assertions=true);
		if(!assertions){throw new IllegalStateException("Run with -ea.");}
		final Config config=new Config(args);
		final Spec spec=Spec.of(config.caseName);
		final ControlledStdout stdout=new ControlledStdout(spec.lateFlush);
		final CountSnapshot publicCounts=new CountSnapshot();
		final PrintStream saved=System.out;
		Outcome outcome=null;
		Throwable failure=null;
		boolean writerTerminal=false;
		try{
			System.setOut(stdout.stream);
			try{
				outcome=Outcome.call(new ProductCall(){
					@Override
					public void run() throws Exception{runProduct(spec, config.workdir, publicCounts);}
				});
				final boolean completedAtReturn=stdout.completed() && stdout.writerTerminal();
				checkProductOutcome(spec, config.fixed, outcome, completedAtReturn);
			}catch(final Throwable t){
				failure=t;
			}
			try{
				stdout.awaitTerminal();
				writerTerminal=true;
			}catch(final Throwable t){
				failFast(addFailure(failure, t));
			}
			try{
				stdout.disarmAndWriteMarker();
			}catch(final Throwable t){
				failure=addFailure(failure, t);
			}
			try{
				publicCounts.checkUnchanged();
			}catch(final Throwable t){
				failure=addFailure(failure, t);
			}
		}finally{
			if(writerTerminal){System.setOut(saved);}
		}
		if(failure!=null){rethrow(failure);}
		checkFinalState(spec, config.fixed, stdout, outcome);
		System.out.println(config.caseName+'\t'+config.expect+'\t'+stdout.flushes());
	}

	/** Dispatches exactly one product path. */
	private static void runProduct(final Spec spec, final Path workdir,
			final CountSnapshot publicCounts) throws Exception{
		if(spec.process){
			final boolean saved=Read.VALIDATE_IN_CONSTRUCTOR;
			Throwable failure=null;
			Read.VALIDATE_IN_CONSTRUCTOR=false;
			try{
				Files.write(workdir.resolve("kmercountshort-writer-completion.fq"), FASTQ);
				KmerCountShort.main(productArgs(workdir.resolve("kmercountshort-writer-completion.fq"), spec));
			}catch(final Throwable t){
				failure=t;
			}finally{
				final boolean restored=Read.VALIDATE_IN_CONSTRUCTOR==false;
				Read.VALIDATE_IN_CONSTRUCTOR=saved;
				if(!restored){
					failure=addFailure(failure,
						new AssertionError("Read validation was not restored after process()."));
				}
			}
			if(failure!=null){rethrow(failure);}
		}else{
			final long[] counts=publicCounts();
			publicCounts.capture(counts);
			final FileFormat ff=FileFormat.testOutput(spec.stdoutName(),
				spec.fasta ? FileFormat.FASTA : FileFormat.TXT, null, true, true, false, false);
			if(spec.fasta){
				KmerCountShort.printKmersFasta(ff, counts, 2, 1, true, false);
			}else{
				KmerCountShort.printKmersTSV(ff, "Kmer\tCount", counts, 2, 1, true, false);
			}
		}
	}

	/** Builds the public-main arguments for one process case. */
	private static String[] productArgs(final Path input, final Spec spec){
		return new String[] {
			"in="+input.toString(),
			"out="+spec.stdoutName(),
			"k=2",
			"rcomp=t",
			"reverse=f",
			"mincount=1",
			"threads=1",
			"overwrite=t",
			"append=f",
			"reads=-1",
			"interleaved=f",
			"fastaminread=1",
			"fastareadlen=0",
			"qin=33"
		};
	}

	/** Counts the six literal two-base windows AA, AT, TT, CC, CG and GG. */
	private static long[] publicCounts(){
		final long[] counts=new long[16];
		counts[0]=1;  // AA
		counts[3]=1;  // AT
		counts[5]=1;  // CC
		counts[6]=1;  // CG
		counts[10]=1; // GG
		counts[15]=1; // TT
		checkPublicCounts(counts);
		return counts;
	}

	/** Checks that the public-helper vector encodes only the intended raw windows. */
	private static void checkPublicCounts(final long[] counts){
		assert(counts.length==16) : "k=2 public vector must have 16 buckets.";
		assert(counts[0]==1 && counts[3]==1 && counts[5]==1 && counts[6]==1 &&
			counts[10]==1 && counts[15]==1) :
			"Public vector must contain one AA, AT, CC, CG, GG and TT window.";
		long sum=0;
		for(final long count : counts){sum+=count;}
		assert(sum==6) : "Public vector must contain exactly six raw windows.";
	}

	/** Verifies the outcome observed before any fixture-side writer drain. */
	private static void checkProductOutcome(final Spec spec, final boolean fixed,
			final Outcome outcome, final boolean completedAtReturn){
		assert(outcome!=null) : "Product outcome must be recorded.";
		if(spec.lateFlush){
			if(fixed){
				assert(outcome.failure!=null) : "Fixed late-flush case must report writer failure.";
				if(spec.process){
					checkFailure(outcome.failure, FINAL_PROCESS_ERROR, "process");
				}else{
					checkFailure(outcome.failure, spec.publicFailureMessage(), spec.publicMethod());
				}
			}else{
				assert(outcome.failure==null) : "Baseline must ignore terminal writer status.";
			}
		}else{
			assert(outcome.failure==null) : "Healthy case must return normally: "+outcome.failure;
		}
		if(fixed){
			assert(completedAtReturn) : "Fixed helper/process must wait for writer finalization.";
		}
	}

	/** Verifies bytes and retained late-flush status after fixture-owned cleanup. */
	private static void checkFinalState(final Spec spec, final boolean fixed,
			final ControlledStdout stdout, final Outcome outcome){
		assert(stdout.closeCount()==0) : "Borrowed stdout must not be closed.";
		assert(stdout.markerAccepted()) : "Borrowed stdout must accept a later owner marker.";
		assert(Arrays.equals(spec.expectedBytes(), stdout.productBytes())) :
			"Unexpected stdout: "+new String(stdout.productBytes(), StandardCharsets.US_ASCII);
		if(spec.lateFlush){
			assert(stdout.failedFlushes()>0) : "Late-flush case must reach controlled finalization failure.";
		}
		if(fixed && spec.process && spec.lateFlush){
			checkFailure(outcome.failure, FINAL_PROCESS_ERROR, "process");
		}
	}

	/** Checks the product RuntimeException contract and exact KmerCountShort origin. */
	private static void checkFailure(final RuntimeException failure, final String message,
			final String method){
		assert(failure!=null) : "Expected a product RuntimeException.";
		for(final Throwable suppressed : failure.getSuppressed()){
			if(suppressed instanceof AssertionError &&
					"Read validation was not restored after process().".equals(suppressed.getMessage())){
				throw new AssertionError("Process did not restore read validation.", failure);
			}
		}
		assert(failure.getClass()==RuntimeException.class) :
			"Product failure must be exactly RuntimeException: "+failure.getClass();
		assert(message.equals(failure.getMessage())) :
			"Product failure must use the selected message: "+failure;
		final StackTraceElement[] trace=failure.getStackTrace();
		assert(trace.length>0) : "Product failure must retain its origin stack.";
		assert("jgi.KmerCountShort".equals(trace[0].getClassName()) &&
			method.equals(trace[0].getMethodName())) :
			"Product failure must originate in KmerCountShort."+method+": "+trace[0];
	}

	/** Adds a cleanup failure after a primary failure without losing either one. */
	private static Throwable addFailure(final Throwable primary, final Throwable cleanup){
		if(primary==null){return cleanup;}
		if(primary!=cleanup){primary.addSuppressed(cleanup);}
		return primary;
	}

	/** Rethrows the retained failure with its original unchecked or checked type. */
	private static void rethrow(final Throwable failure) throws Exception{
		if(failure instanceof Exception){throw (Exception)failure;}
		if(failure instanceof Error){throw (Error)failure;}
		throw new RuntimeException(failure);
	}

	/** Prints terminal-cleanup diagnostics and exits this isolated fixture JVM. */
	private static void failFast(final Throwable failure){
		System.err.println("KmerCountShort writer fixture could not prove terminal cleanup.");
		if(failure!=null){failure.printStackTrace(System.err);}
		System.err.flush();
		System.exit(97);
		throw new AssertionError("System.exit returned after terminal cleanup failure.");
	}

	/** Parsed fixture arguments. */
	private static final class Config{
		/** Parses required key-value arguments. */
		Config(final String[] args){
			if(args==null){throw new IllegalArgumentException("Arguments may not be null.");}
			for(final String arg : args){
				final int equals=arg.indexOf('=');
				if(equals<1){throw new IllegalArgumentException("Expected key=value: "+arg);}
				final String key=arg.substring(0, equals);
				final String value=arg.substring(equals+1);
				if("case".equals(key)){
					caseName=value;
				}else if("expect".equals(key)){
					expect=value;
				}else if("workdir".equals(key)){
					workdir=Paths.get(value);
				}else{
					throw new IllegalArgumentException("Unknown fixture option: "+key);
				}
			}
			if(caseName==null){throw new IllegalArgumentException("Missing case.");}
			if(!"baseline".equals(expect) && !"fixed".equals(expect)){
				throw new IllegalArgumentException("expect=baseline|fixed required.");
			}
			if(workdir==null){workdir=Paths.get(".");}
			fixed="fixed".equals(expect);
		}
		String caseName, expect;
		boolean fixed;
		Path workdir;
	}

	/** One selected case. */
	private static final class Spec{
		/** Builds a fixture case from its exact name. */
		static Spec of(final String name){
			final boolean process=name.startsWith("process-");
			final boolean pub=name.startsWith("public-");
			final boolean tsv=name.indexOf("-tsv-")>=0;
			final boolean fasta=name.indexOf("-fasta-")>=0;
			final boolean healthy=name.endsWith("-healthy");
			final boolean late=name.endsWith("-late-flush");
			if(process==pub || tsv==fasta || healthy==late){
				throw new IllegalArgumentException("Unsupported case: "+name);
			}
			return new Spec(process, fasta, late);
		}
		/** Captures one case shape. */
		Spec(final boolean process_, final boolean fasta_, final boolean lateFlush_){
			process=process_;
			fasta=fasta_;
			lateFlush=lateFlush_;
		}
		/** Returns the stdout pseudo-filename routed to System.out by ReadWrite. */
		String stdoutName(){return fasta ? "stdout.fa" : "stdout.tsv";}
		/** Returns the literal healthy output for this format. */
		byte[] expectedBytes(){return fasta ? EXPECTED_FASTA : EXPECTED_TSV;}
		/** Returns the selected public wrapper failure message. */
		String publicFailureMessage(){
			return fasta ? PUBLIC_FASTA_ERROR : PUBLIC_TSV_ERROR;
		}
		/** Returns the selected public wrapper method name. */
		String publicMethod(){
			return fasta ? "printKmersFasta" : "printKmersTSV";
		}
		final boolean process, fasta, lateFlush;
	}

	/** Product outcome captured before test-side cleanup. */
	private static final class Outcome{
		/** Runs one product call and retains its unchecked failure, if any. */
		static Outcome call(final ProductCall call) throws Exception{
			RuntimeException failure=null;
			try{call.run();}
			catch(RuntimeException e){failure=e;}
			return new Outcome(failure);
		}
		/** Records the product failure. */
		Outcome(final RuntimeException failure_){failure=failure_;}
		final RuntimeException failure;
	}

	/** A product invocation that may throw checked fixture setup failures. */
	private static interface ProductCall{
		void run() throws Exception;
	}

	/** Exact public-helper count array and pre-call clone. */
	private static final class CountSnapshot{
		/** Retains the exact array passed to a public helper. */
		void capture(final long[] counts_){
			assert(counts==null) : "Only one public count vector may be captured.";
			counts=counts_;
			before=counts_.clone();
		}
		/** Verifies the public helper did not mutate the retained count vector. */
		void checkUnchanged(){
			if(counts==null){return;}
			assert(Arrays.equals(before, counts)) : "Public helper must not mutate its count vector.";
		}
		long[] counts;
		long[] before;
	}

	/** Fixture-owned stdout replacement and raw sink. */
	private static final class ControlledStdout{
		/** Builds stdout with optional late flush failure. */
		ControlledStdout(final boolean lateFlush){
			sink=new Sink(lateFlush);
			stream=new FaultPrintStream(sink);
		}
		/** True once product finalization reached stdout flush. */
		boolean completed(){return sink.flushes.get()>0;}
		/** Number of flushes observed. */
		int flushes(){return sink.flushes.get();}
		/** Number of controlled failed flushes observed. */
		int failedFlushes(){return sink.failedFlushes.get();}
		/** Number of close attempts delegated to the borrowed raw stream. */
		int closeCount(){return sink.closes.get();}
		/** Product bytes, excluding the later-owner marker. */
		byte[] productBytes(){return sink.productBytes();}
		/** Whether the marker written after product cleanup reached the raw stream. */
		boolean markerAccepted(){return sink.markerAccepted();}
		/** True when the exact observed writer is no longer alive. */
		boolean writerTerminal(){
			final Thread writer=sink.writer.get();
			return writer!=null && !writer.isAlive();
		}
		/** Waits for finalization and joins the exact recorded writer. */
		void awaitTerminal() throws InterruptedException{
			if(!sink.flushed.await(TIMEOUT_MILLIS, TimeUnit.MILLISECONDS)){
				throw new AssertionError("Timed out waiting for writer finalization.");
			}
			final Thread writer=sink.writer.get();
			if(writer==null){throw new AssertionError("Writer thread was not recorded.");}
			writer.join(TIMEOUT_MILLIS);
			if(writer.isAlive()){throw new AssertionError("Timed out joining writer thread.");}
		}
		/** Clears retained error status and proves a later owner can keep using stdout. */
		void disarmAndWriteMarker(){
			sink.failOnFlush=false;
			stream.clearRetainedError();
			stream.write(AFTER, 0, AFTER.length);
			stream.flush();
		}
		final Sink sink;
		final FaultPrintStream stream;
	}

	/** PrintStream exposing retained-error cleanup only to its owning fixture. */
	private static final class FaultPrintStream extends PrintStream{
		/** Builds a non-autoflush ASCII stream. */
		FaultPrintStream(final Sink sink){super(sink, false);}
		/** Clears retained PrintStream status before a later-owner marker. */
		void clearRetainedError(){clearError();}
	}

	/** Raw stdout backend that records product finalization and optionally rejects flush. */
	private static final class Sink extends OutputStream{
		/** Builds a backend that can fail during final flush. */
		Sink(final boolean failOnFlush_){failOnFlush=failOnFlush_;}
		@Override
		public void write(final int value){
			writer.compareAndSet(null, Thread.currentThread());
			bytes.write(value);
		}
		@Override
		public void write(final byte[] data, final int off, final int len){
			writer.compareAndSet(null, Thread.currentThread());
			bytes.write(data, off, len);
		}
		@Override
		public void flush() throws IOException{
			writer.compareAndSet(null, Thread.currentThread());
			flushes.incrementAndGet();
			flushed.countDown();
			if(failOnFlush){
				failedFlushes.incrementAndGet();
				throw new IOException("Controlled KmerCountShort stdout flush failure");
			}
		}
		@Override
		public void close(){closes.incrementAndGet();}
		/** Bytes before the later-owner marker. */
		byte[] productBytes(){
			final byte[] all=bytes.toByteArray();
			final int length=markerAccepted() ? all.length-AFTER.length : all.length;
			return Arrays.copyOf(all, length);
		}
		/** True if the final bytes are the later-owner marker. */
		boolean markerAccepted(){
			final byte[] all=bytes.toByteArray();
			if(all.length<AFTER.length){return false;}
			for(int i=0, offset=all.length-AFTER.length; i<AFTER.length; i++){
				if(all[offset+i]!=AFTER[i]){return false;}
			}
			return true;
		}
		final ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		final CountDownLatch flushed=new CountDownLatch(1);
		final AtomicReference<Thread> writer=new AtomicReference<Thread>();
		final AtomicInteger flushes=new AtomicInteger();
		final AtomicInteger failedFlushes=new AtomicInteger();
		final AtomicInteger closes=new AtomicInteger();
		volatile boolean failOnFlush;
	}

	/** Maximum wait for writer finalization in the fresh fixture JVM. */
	private static final long TIMEOUT_MILLIS=5000;
	/** KmerCountShort's process-level final aggregate error. */
	private static final String FINAL_PROCESS_ERROR=
		"jgi.KmerCountShort terminated in an error state; the output may be corrupt.";
	/** Selected public TSV wrapper failure contract. */
	private static final String PUBLIC_TSV_ERROR="KmerCountShort failed to write TSV kmer output.";
	/** Selected public FASTA wrapper failure contract. */
	private static final String PUBLIC_FASTA_ERROR="KmerCountShort failed to write FASTA kmer output.";
	/** Literal two-read FASTQ used by process cases. */
	private static final byte[] FASTQ=("@r0\nAATT\n+\nIIII\n"+
		"@r1\nCCGG\n+\nIIII\n").getBytes(StandardCharsets.US_ASCII);
	/** Folded TSV expected for the six AA/AT/TT/CC/CG/GG windows. */
	private static final byte[] EXPECTED_TSV=("Kmer\tCount\nAA\t2\nAT\t1\nCC\t2\nCG\t1\n")
		.getBytes(StandardCharsets.US_ASCII);
	/** Folded FASTA expected for the six AA/AT/TT/CC/CG/GG windows. */
	private static final byte[] EXPECTED_FASTA=(">2\nAA\n>1\nAT\n>2\nCC\n>1\nCG\n")
		.getBytes(StandardCharsets.US_ASCII);
	/** Later-owner marker proving borrowed stdout remains open. */
	private static final byte[] AFTER="|after".getBytes(StandardCharsets.US_ASCII);
}
