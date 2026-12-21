package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

import ddl.SSUCompare;

/** Runs local lookup and comparison with equals signs in option values and filenames. */
public final class SSUCompareFilenameTest{
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ssu=files=");
		Path ref=dir.resolve("ref.tsv"), reads=dir.resolve("reads.fa");
		try{
			Files.write(ref,Arrays.asList("#k\t19","#exponent\t4","#name\tSample=one","0\t1\t2\t3",
					"#name\tSample=two","3\t2\t1\t0"),StandardCharsets.US_ASCII);
			String lookup=report("local=t","ref="+ref,"name=Sample=one","t=1");
			if(!lookup.contains("\tSample=one\t") || lookup.contains("\tSample=two\t")){
				throw new AssertionError("Lookup must preserve the entire name: "+lookup);
			}
			Files.write(reads,Arrays.asList(">sample","ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"),StandardCharsets.US_ASCII);
			String[] options={"local=t","ref="+ref,"t=1","call=f","index=f","align=f","buckets=4","minhits=0","in="+reads};
			String named=report(options);
			options[options.length-1]=reads.toString();
			String positional=report(options);
			if(!named.contains("\treads.fa\tsample\t") || !named.equals(positional)){
				throw new AssertionError("Named and positional input must report the same reads");
			}
		}finally{
			Files.deleteIfExists(reads);
			Files.deleteIfExists(ref);
			Files.delete(dir);
		}
	}

	private static String report(String... args) throws Exception{
		ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		PrintStream original=System.out;
		try(PrintStream capture=new PrintStream(bytes,true,"UTF-8")){
			System.setOut(capture);
			SSUCompare.main(args);
		}finally{System.setOut(original);}
		return bytes.toString("UTF-8");
	}
}
