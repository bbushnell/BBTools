package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;

import ddl.SketchCompare;

/** Checks that neither input can produce a comparison after a truncated FASTQ record. */
public final class SketchCompareReadFailureTest {

	public static void main(String[] args) throws Exception{
		final Path dir=Files.createTempDirectory("sketch-compare-read-failure-");
		final Path good=dir.resolve("good.fq"), bad=dir.resolve("truncated.fq");
		try{
			final StringBuilder fastq=new StringBuilder();
			for(int i=0; i<250; i++){
				fastq.append("@synthetic-").append(i)
						.append("\nACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIII\n");
			}
			Files.write(good, fastq.toString().getBytes(StandardCharsets.US_ASCII));
			fastq.append("@truncated\nACGTACGTACGTACGTACGTACGT\n+\n");
			Files.write(bad, fastq.toString().getBytes(StandardCharsets.US_ASCII));
			for(String type : new String[]{"ddl", "ll6"}){
				expectFailure(bad, good, bad, type);
				expectFailure(good, bad, bad, type);
			}
		}finally{
			Files.deleteIfExists(bad);
			Files.deleteIfExists(good);
			Files.deleteIfExists(dir);
		}
		System.out.println("SKETCH_COMPARE_READ_FAILURE_TEST_PASS");
	}

	private static void expectFailure(Path first, Path second, Path bad, String type) throws Exception{
		final PrintStream original=System.out;
		final ByteArrayOutputStream output=new ByteArrayOutputStream();
		try(PrintStream capture=new PrintStream(output, true, "UTF-8")){
			System.setOut(capture);
			try{
				SketchCompare.main(new String[]{first.toString(), second.toString(),
						"k=13", "buckets=64", "type="+type});
				throw new AssertionError(type+" compared a truncated input: "+bad);
			}catch(IllegalStateException failure){
				if(!("Error reading sketch input: "+bad).equals(failure.getMessage())){throw failure;}
				if(output.size()!=0){throw new AssertionError(type+" printed a partial comparison.");}
			}finally{
				System.setOut(original);
			}
		}
	}
}
