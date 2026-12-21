package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Random;

import cardinality.DynamicDemiLog;
import ddl.MultithreadedSketchLoader;
import shared.Shared;

/** Checks batches and read status using short synthetic sequence files. */
public final class MultithreadedSketchLoaderTest {

	public static void main(String[] args) throws Exception{
		String scope=(args.length==0 ? "all" : args[0]);
		Path dir=Files.createTempDirectory("ddl-sketch-loader-");
		Path fasta=dir.resolve("reads.fa"), fastq=dir.resolve("reads.fq");
		Path emptyFasta=dir.resolve("empty.fa"), emptyFastq=dir.resolve("empty.fq");
		Path partial=dir.resolve("partial.fq");
		final int savedThreads=Shared.threads(), savedBufferLength=Shared.bufferLen();
		try{
			Shared.setThreads(4);
			Shared.setBufferLen(16);
			Files.createFile(emptyFasta);
			Files.createFile(emptyFastq);
			DynamicDemiLog expected=writeFixtures(fasta, fastq, partial);
			switch(scope){
				case "all":
					checkParity(fasta, fastq, expected);
					checkEmpty(emptyFasta, emptyFastq);
					checkFailure(partial, 1);
					checkFailure(partial, 3);
					break;
				case "parity": checkParity(fasta, fastq, expected); break;
				case "empty": checkEmpty(emptyFasta, emptyFastq); break;
				case "failure1": checkFailure(partial, 1); break;
				case "failure3": checkFailure(partial, 3); break;
				default: throw new IllegalArgumentException(scope);
			}
			System.out.println("DDL_MULTITHREADED_SKETCH_LOADER_TEST_PASS "+scope);
		}finally{
			Shared.setBufferLen(savedBufferLength);
			Shared.setThreads(savedThreads);
			for(Path file : Arrays.asList(fasta, fastq, emptyFasta, emptyFastq, partial, dir)){
				Files.deleteIfExists(file);
			}
		}
	}

	private static DynamicDemiLog writeFixtures(Path fasta, Path fastq, Path partial) throws Exception{
		DynamicDemiLog expected=DynamicDemiLog.create(BUCKETS, K, SEED, 0, true);
		StringBuilder fa=new StringBuilder(), fq=new StringBuilder();
		Random random=new Random(41);
		final byte[] choices={'A', 'C', 'G', 'T'};
		byte[] bases=new byte[64];
		char[] quality=new char[bases.length];
		Arrays.fill(quality, 'I');
		for(int id=0; id<129; id++){
			for(int i=0; i<bases.length; i++){bases[i]=choices[random.nextInt(choices.length)];}
			expected.hash(bases, null);
			String name="synthetic-"+id;
			String sequence=new String(bases, StandardCharsets.US_ASCII);
			fa.append('>').append(name).append('\n').append(sequence).append('\n');
			fq.append('@').append(name).append('\n').append(sequence).append("\n+\n").append(quality).append('\n');
		}
		Files.write(fasta, fa.toString().getBytes(StandardCharsets.US_ASCII));
		Files.write(fastq, fq.toString().getBytes(StandardCharsets.US_ASCII));
		fq.append("@incomplete\nACGTACGT\n+\n");
		Files.write(partial, fq.toString().getBytes(StandardCharsets.US_ASCII));
		return expected;
	}

	private static void checkParity(Path fasta, Path fastq, DynamicDemiLog expected){
		check(expected.filledBuckets()>0, "The independent control must occupy registers.");
		for(Path file : Arrays.asList(fasta, fastq)){
			for(int threads : new int[]{1, 3}){
				DynamicDemiLog loaded=load(file, threads);
				check(Arrays.equals(expected.toAbsoluteArray(), loaded.toAbsoluteArray()),
					"Register mismatch for "+file+" at "+threads+" workers");
				check(Arrays.equals(expected.counts16(), loaded.counts16()),
					"Register count mismatch for "+file+" at "+threads+" workers");
				check(expected.cardinality()==loaded.cardinality() && expected.filledBuckets()==loaded.filledBuckets(),
					"Sketch totals differ for "+file+" at "+threads+" workers");
			}
		}
	}

	private static void checkEmpty(Path fasta, Path fastq){
		DynamicDemiLog expected=DynamicDemiLog.create(BUCKETS, K, SEED, 0, true);
		for(Path file : Arrays.asList(fasta, fastq)){
			for(int threads : new int[]{1, 3}){
				DynamicDemiLog loaded=load(file, threads);
				check(Arrays.equals(expected.toAbsoluteArray(), loaded.toAbsoluteArray())
					&& Arrays.equals(expected.counts16(), loaded.counts16())
					&& loaded.filledBuckets()==0 && loaded.cardinality()==expected.cardinality(),
					"Wrong empty sketch for "+file+" at "+threads+" workers");
			}
		}
	}

	private static void checkFailure(Path partial, int threads){
		try{
			load(partial, threads);
			throw new AssertionError("Truncated FASTQ returned a sketch with "+threads+" workers.");
		}catch(IllegalStateException expected){
			check(expected.getMessage().contains(partial.toString()), "Read failure omitted the input path.");
		}
	}

	private static DynamicDemiLog load(Path file, int threads){
		return (DynamicDemiLog)MultithreadedSketchLoader.loadTrackerFromSequence(
			file.toString(), "DDL", BUCKETS, K, SEED, 0, true, threads);
	}

	private static void check(boolean condition, String message){
		if(!condition){throw new AssertionError(message);}
	}

	private static final int BUCKETS=64, K=13;
	private static final long SEED=12345L;
}
