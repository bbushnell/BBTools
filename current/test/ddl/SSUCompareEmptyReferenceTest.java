package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.concurrent.atomic.AtomicReference;

import ddl.SSUCompare;

/** Empty reference sets give the same formatted report with and without an index. */
public final class SSUCompareEmptyReferenceTest{
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ssu-empty-ref-");
		Path ref=dir.resolve("empty.tsv"), query=dir.resolve("query.tsv");
		Thread.UncaughtExceptionHandler previous=Thread.getDefaultUncaughtExceptionHandler();
		AtomicReference<Throwable> workerFailure=new AtomicReference<>();
		try{
			Thread.setDefaultUncaughtExceptionHandler((t,e)->workerFailure.compareAndSet(null,e));
			Files.write(query,Arrays.asList("#k\t19","#exponent\t4","#name\tquery","0\t1\t2\t3"),StandardCharsets.US_ASCII);
			for(String reference : new String[]{"","#k\t19\n#exponent\t4\n"}){
				Files.write(ref,reference.getBytes(StandardCharsets.US_ASCII));
				for(String format : new String[]{"tab","json"}){
					String plain=report(ref,query,false,format), indexed=report(ref,query,true,format);
					boolean empty=format.equals("json") ? plain.replaceAll("\\s","").equals("[]") :
						plain.startsWith("ANI\t") && plain.indexOf('\n')==plain.length()-1;
					if(!empty || !indexed.equals(plain)){throw new AssertionError("Unexpected empty "+format+" output: "+indexed);}
				}
			}
			if(workerFailure.get()!=null){throw new AssertionError("Comparison worker failed",workerFailure.get());}
		}finally{
			Thread.setDefaultUncaughtExceptionHandler(previous);
			Files.deleteIfExists(query);
			Files.deleteIfExists(ref);
			Files.delete(dir);
		}
	}

	private static String report(Path ref, Path query, boolean index, String format) throws Exception{
		ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		PrintStream old=System.out;
		try(PrintStream capture=new PrintStream(bytes,true,"UTF-8")){
			System.setOut(capture);
			SSUCompare.main(new String[]{"local=t","t=2","ref="+ref,"qf="+query,"align=f","index="+index,"format="+format});
		}finally{System.setOut(old);}
		return bytes.toString("UTF-8");
	}
}
