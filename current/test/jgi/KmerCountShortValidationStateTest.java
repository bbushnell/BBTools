package test.jgi;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;

import jgi.KmerCountShort;
import shared.Shared;
import stream.Read;

/**
 * Fresh-JVM KmerCountShort read-validation restoration checks.
 * <p>
 * Expected usage: {@code case=csfasta-failure|healthy expect=baseline|fixed
 * workdir=<dir>}. Each invocation runs exactly one public-main product path.
 *
 * @author Jean
 */
public final class KmerCountShortValidationStateTest{

	/** Runs one fixture case. */
	public static void main(final String[] args) throws Exception{
		boolean assertions=false;
		assert(assertions=true);
		if(!assertions){throw new IllegalStateException("Run with -ea.");}
		final Config config=new Config(args);
		Throwable failure=null;
		final boolean savedValidate=Read.VALIDATE_IN_CONSTRUCTOR;
		final boolean savedUseMpi=Shared.USE_MPI;
		final int savedThreads=Shared.threads();
		try{
			Shared.setThreads(4);
			Shared.USE_MPI=false;
			Read.VALIDATE_IN_CONSTRUCTOR=true;
			if("csfasta-failure".equals(config.caseName)){
				runCsfastaFailure(config);
			}else if("healthy".equals(config.caseName)){
				runHealthy(config);
			}else{
				throw new IllegalArgumentException("Unknown case: "+config.caseName);
			}
		}catch(final Throwable t){
			failure=t;
		}finally{
			try{
				Read.VALIDATE_IN_CONSTRUCTOR=savedValidate;
				Shared.USE_MPI=savedUseMpi;
				Shared.setThreads(savedThreads);
			}catch(final Throwable t){
				if(failure==null){failure=t;}
				else{failure.addSuppressed(t);}
			}
		}
		if(failure!=null){rethrow(failure);}
		System.out.println(config.caseName+'\t'+config.expect+"\tPASS");
	}

	/** Runs the unsupported-CSFASTA failure case through public main. */
	private static void runCsfastaFailure(final Config config) throws Exception{
		final Path input=config.workdir.resolve("kmercountshort-validation-state.csfasta");
		Files.write(input, CSFASTA);
		RuntimeException failure=null;
		Boolean observed=null;
		try{
			KmerCountShort.main(productArgs(input, null));
		}catch(final RuntimeException e){
			failure=e;
			observed=Boolean.valueOf(Read.VALIDATE_IN_CONSTRUCTOR);
		}
		final StackTraceElement top=(failure==null || failure.getStackTrace().length<1 ?
			null : failure.getStackTrace()[0]);
		final Throwable evidenceFailure=writeCsfastaResult(config.workdir, failure, top,
			observed);
		Throwable assertionFailure=null;
		try{
			check(failure!=null, "CSFASTA product path must throw.");
			check(failure.getClass()==RuntimeException.class,
				"CSFASTA product failure must be exactly RuntimeException: "+failure.getClass());
			check("csfasta is no longer supported.".equals(failure.getMessage()),
				"Unexpected CSFASTA failure message: "+failure.getMessage());
			check(top!=null, "CSFASTA failure must retain a stack.");
			check("stream.ConcurrentReadInputStream".equals(top.getClassName()) &&
				"getReadInputStream".equals(top.getMethodName()),
				"CSFASTA failure must originate in CRIS dispatch: "+top);
			check(observed!=null,
				"Fixture must observe the flag immediately after the product exception.");
			check(observed.booleanValue()==config.fixed,
				"Unexpected validation flag after CSFASTA failure; fixed="+config.fixed+
				", observed="+observed);
		}catch(final Throwable t){
			assertionFailure=t;
		}
		rethrowWithSuppressed(assertionFailure, evidenceFailure);
	}

	/** Runs the ordinary healthy case through public main and verifies exact output. */
	private static void runHealthy(final Config config) throws Exception{
		final Path input=config.workdir.resolve("kmercountshort-validation-state.fq");
		final Path output=config.workdir.resolve("kmercountshort-validation-state.tsv");
		Files.write(input, FASTQ);
		Files.deleteIfExists(output);
		final PrintStream savedErr=System.err;
		final ByteArrayOutputStream capturedErr=new ByteArrayOutputStream();
		try{
			System.setErr(new PrintStream(capturedErr, true, StandardCharsets.UTF_8.name()));
			KmerCountShort.main(productArgs(input, output));
		}finally{
			System.setErr(savedErr);
		}
		check(Read.VALIDATE_IN_CONSTRUCTOR,
			"Healthy KmerCountShort.main must restore Read.VALIDATE_IN_CONSTRUCTOR.");
		check(Files.isRegularFile(output), "Healthy case must create TSV output: "+output);
		final byte[] actual=Files.readAllBytes(output);
		check(equals(EXPECTED_TSV, actual),
			"Unexpected healthy TSV output: "+new String(actual, StandardCharsets.US_ASCII));
		final String stderr=capturedErr.toString(StandardCharsets.UTF_8.name());
		final Throwable evidenceFailure=writeProductStderr(config.workdir, stderr);
		Throwable assertionFailure=null;
		try{
			checkCounts(stderr);
		}catch(final Throwable t){
			assertionFailure=t;
		}
		rethrowWithSuppressed(assertionFailure, evidenceFailure);
	}

	/** Writes the observed unsupported-input result for external review. */
	private static Throwable writeCsfastaResult(final Path workdir,
			final RuntimeException failure, final StackTraceElement top,
			final Boolean observed){
		try{
			final String actualClass=(failure==null ? "none" : failure.getClass().getName());
			final String actualMessage=(failure==null ? "" : String.valueOf(failure.getMessage()));
			final String actualTop=(top==null ? "none" :
				top.getClassName()+'.'+top.getMethodName());
			final String text="expectedClass\texpectedMessage\texpectedTopFrame"+
				"\tactualClass\tactualMessage\tactualTopFrame\tobservedFlag\n"+
				"java.lang.RuntimeException\tcsfasta is no longer supported."+
				"\tstream.ConcurrentReadInputStream.getReadInputStream"+
				'\t'+actualClass+'\t'+actualMessage+'\t'+actualTop+'\t'+
				String.valueOf(observed)+"\n";
			Files.write(workdir.resolve("case-result.tsv"),
				text.getBytes(StandardCharsets.UTF_8));
			return null;
		}catch(final Throwable t){
			return t;
		}
	}

	/** Writes the product diagnostics emitted by the healthy case. */
	private static Throwable writeProductStderr(final Path workdir, final String stderr){
		try{
			Files.write(workdir.resolve("product.stderr.txt"),
				stderr.getBytes(StandardCharsets.UTF_8));
			return null;
		}catch(final Throwable t){
			return t;
		}
	}

	/** Verifies exact healthy case read and base accounting in stderr. */
	private static void checkCounts(final String stderr){
		final String pattern="(?s).*Reads Processed:\\s+2\\s+\\t[-0-9.]+k reads/sec\\n"+
			"Bases Processed:\\s+8\\s+\\t[-0-9.]+m bases/sec.*";
		check(stderr.matches(pattern), "Healthy case must report 2 reads and 8 bases: "+stderr);
	}

	/** Product arguments shared by both public-main cases. */
	private static String[] productArgs(final Path input, final Path output){
		return new String[]{
			"in="+input,
			"out="+(output==null ? "null" : output.toString()),
			"k=2",
			"rcomp=t",
			"reverse=f",
			"mincount=1",
			"t=4",
			"usempi=f",
			"overwrite=t",
			"append=f",
			"reads=-1",
			"interleaved=f",
			"fastaminread=1",
			"fastareadlen=0",
			"qin=33"
		};
	}

	/** Compares two byte arrays exactly. */
	private static boolean equals(final byte[] a, final byte[] b){
		if(a.length!=b.length){return false;}
		for(int i=0; i<a.length; i++){
			if(a[i]!=b[i]){return false;}
		}
		return true;
	}

	/** Throws an AssertionError with a stable message when a condition fails. */
	private static void check(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	/** Rethrows the assertion failure while preserving any evidence write failure. */
	private static void rethrowWithSuppressed(final Throwable assertionFailure,
			final Throwable evidenceFailure) throws Exception{
		if(assertionFailure!=null && evidenceFailure!=null){
			assertionFailure.addSuppressed(evidenceFailure);
		}
		if(assertionFailure!=null){rethrow(assertionFailure);}
		if(evidenceFailure!=null){rethrow(evidenceFailure);}
	}

	/** Rethrows the original fixture or product failure. */
	private static void rethrow(final Throwable failure) throws Exception{
		if(failure instanceof Error){throw (Error)failure;}
		if(failure instanceof Exception){throw (Exception)failure;}
		throw new RuntimeException(failure);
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

	/** Tiny real CSFASTA input; CRIS rejects the format before reading these bytes. */
	private static final byte[] CSFASTA=(">r0\nT0123\n").getBytes(StandardCharsets.US_ASCII);
	/** Literal two-read FASTQ used by the ordinary healthy case. */
	private static final byte[] FASTQ=("@r0\nAATT\n+\nIIII\n"+
		"@r1\nCCGG\n+\nIIII\n").getBytes(StandardCharsets.US_ASCII);
	/** Folded TSV expected for the six AA/AT/TT/CC/CG/GG windows. */
	private static final byte[] EXPECTED_TSV=("Kmer\tCount\nAA\t2\nAT\t1\nCC\t2\nCG\t1\n")
		.getBytes(StandardCharsets.US_ASCII);

}
