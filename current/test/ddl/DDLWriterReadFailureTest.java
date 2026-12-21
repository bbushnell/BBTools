package test.ddl;

import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicReference;

import ddl.DDLWriter;
import fileIO.ReadWrite;
import shared.Shared;

/** Checks that unavailable input and worker results cannot publish partial sketches. */
public final class DDLWriterReadFailureTest {

	public static void main(String[] args) throws Exception{
		final String mode=(args.length==0 ? "all" : args[0]);
		final int savedThreads=Shared.threads(), savedBuffer=Shared.bufferLen();
		final int savedBuffers=Shared.numBuffers();
		final boolean savePigz=ReadWrite.USE_PIGZ, saveUnpigz=ReadWrite.USE_UNPIGZ;
		final Path dir=Files.createTempDirectory("ddl-writer-read-failure-");
		final Path good=dir.resolve("good.fq"), bad=dir.resolve("bad.fq"), out=dir.resolve("out.tsv");
		try{
			StringBuilder fastq=new StringBuilder();
			for(int i=0; i<250; i++){
				fastq.append("@tid|").append(700+i%3).append("|synthetic-").append(i)
					.append("\nACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIII\n");
			}
			Files.write(good, fastq.toString().getBytes(StandardCharsets.US_ASCII));
			fastq.append("@tid|700|truncated\nACGTACGTACGTACGTACGTACGT\n+\n");
			Files.write(bad, fastq.toString().getBytes(StandardCharsets.US_ASCII));

			switch(mode){
				case "all":
					failRead("perfile", bad.toString(), bad, out, 1);
					failRead("persequence", good+","+bad, bad, out, 3);
					failRead("pertid", good+","+bad, bad, out, 1);
					failRead("pertid", good+","+bad, bad, out, 3);
					checkUnchangedOutput(good, bad, out);
					checkWorkerFailure();
					break;
				case "perfile": failRead(mode, bad.toString(), bad, out, 1); break;
				case "persequence": failRead(mode, bad.toString(), bad, out, 3); break;
				case "pertid": failRead(mode, bad.toString(), bad, out, 3); break;
				default: throw new IllegalArgumentException(mode);
			}
			System.out.println("DDL_WRITER_READ_FAILURE_TEST_PASS "+mode);
		}finally{
			Shared.setThreads(savedThreads);
			Shared.setBufferLen(savedBuffer);
			Shared.setBuffers(savedBuffers);
			ReadWrite.USE_PIGZ=savePigz;
			ReadWrite.USE_UNPIGZ=saveUnpigz;
			for(Path path : Arrays.asList(out, good, bad, dir)){Files.deleteIfExists(path);}
		}
	}

	private static void checkUnchangedOutput(Path good, Path bad, Path out) throws Exception{
		byte[] previous="existing output\n".getBytes(StandardCharsets.US_ASCII);
		Files.write(out, previous);
		expectFailure("perfile", good+","+bad, bad, out, 3);
		check(Arrays.equals(previous, Files.readAllBytes(out)), "A failed parallel load replaced existing output.");
	}

	private static void failRead(String mode, String inputs, Path bad, Path out, int threads){
		expectFailure(mode, inputs, bad, out, threads);
		check(!Files.exists(out), "A failed read created output for "+mode);
	}

	private static void expectFailure(String mode, String inputs, Path bad, Path out, int threads){
		try{
			DDLWriter.main(new String[]{"mode="+mode, "in="+inputs, "out="+out, "ow=t",
				"lineage=f", "usetree=f", "k=13", "buckets=64", "t="+threads});
			throw new AssertionError("Truncated FASTQ returned success in "+mode+" with "+threads+" workers.");
		}catch(IllegalStateException failure){
			for(Throwable cause=failure; cause!=null; cause=cause.getCause()){
				final String message=cause.getMessage();
				if(message!=null && message.contains("Error reading DDL input") && message.contains(bad.toString())){
					return;
				}
			}
			throw new AssertionError("Expected a read failure naming "+bad, failure);
		}
	}

	private static void checkWorkerFailure() throws Exception{
		Method method=DDLWriter.class.getDeclaredMethod("startAndJoin", Thread[].class, AtomicReference.class);
		method.setAccessible(true);
		RuntimeException expected=new IllegalStateException("synthetic worker failure");
		AtomicBoolean finished=new AtomicBoolean();
		Thread[] workers={new Thread(()->{throw expected;}), new Thread(()->finished.set(true))};
		try{
			method.invoke(null, workers, new AtomicReference<Throwable>());
			throw new AssertionError("The worker exception was lost.");
		}catch(InvocationTargetException e){
			final Throwable outer=e.getCause();
			check(outer instanceof IllegalStateException && outer.getCause()==expected,
				"The caller must see the original worker failure.");
			check(finished.get(), "A started worker remained unjoined.");
		}
	}

	private static void check(boolean good, String message){
		if(!good){throw new AssertionError(message);}
	}
}
