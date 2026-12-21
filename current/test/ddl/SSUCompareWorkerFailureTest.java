package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

import ddl.SSUCompare;

/** A completed first query must not appear in a report if comparison of the second query fails. */
public final class SSUCompareWorkerFailureTest{
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ssu-worker-");
		Path ref=dir.resolve("ref.tsv"), queries=dir.resolve("queries.tsv");
		PrintStream previous=System.out;
		ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		try(PrintStream out=new PrintStream(bytes)){
			Files.write(ref,Arrays.asList("#k\t19","#exponent\t4","#name\tReference","0\t1\t2\t3"),StandardCharsets.US_ASCII);
			Files.write(queries,Arrays.asList("#k\t19","#exponent\t4","#name\tFirst","0\t1\t2\t3",
					"#name\tSecond","0\t1\t2\t3\t4\t5\t6\t7"),StandardCharsets.US_ASCII);
			System.setOut(out);
			SSUCompare.main(new String[]{"local=t","t=1","index=f","align=f","minhits=1","qf="+queries,"ref="+ref});
			throw new AssertionError("SSU comparison returned after its worker failed");
		}catch(IllegalStateException e){
			if(!(e.getCause() instanceof IllegalArgumentException) || !e.getCause().getMessage().contains("equal bucket counts")){
				throw new AssertionError("Lost comparison failure", e);
			}
			if(bytes.size()!=0){throw new AssertionError("Partial SSU report emitted");}
		}finally{
			System.setOut(previous);
			Files.deleteIfExists(queries);
			Files.deleteIfExists(ref);
			Files.delete(dir);
		}
	}
}
