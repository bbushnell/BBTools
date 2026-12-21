package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Random;

import ddl.ANIBenchmark;
import ukmer.Kmer;

/** A comparison must finish reading both inputs before it reports similarity. */
public final class ANIBenchmarkInputTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-ani-");
		Path ref=dir.resolve("ref.fa"), query=dir.resolve("query=x.fa"), bad=dir.resolve("partial.fq");
		boolean packed=Kmer.PACKED;
		try{
			Random random=new Random(17);
			char[] sequence=new char[512];
			for(int i=0; i<sequence.length; i++){sequence[i]="ACGT".charAt(random.nextInt(4));}
			Files.write(ref, Arrays.asList(">ref",new String(sequence)),StandardCharsets.US_ASCII);
			sequence[128]=(sequence[128]=='A' ? 'C' : 'A');
			Files.write(query, Arrays.asList(">query",new String(sequence)),StandardCharsets.US_ASCII);
			Kmer.PACKED=false;
			String exact=compare(ref, query, 32);
			String[] fields=exact.trim().split("\t");
			if(fields.length!=6 || Integer.parseInt(fields[2])<1 || !exact.equals(compare(ref, query, 33))){
				throw new AssertionError("Expected six fields and equal results at the same effective k: "+exact);
			}
			Files.write(bad, Arrays.asList("@good","ACGTACGT","+","IIIIIIII","@short","ACGT","+"),StandardCharsets.US_ASCII);
			for(boolean badFirst : new boolean[]{false,true}){
				try{
					compare(badFirst ? bad : ref, badFirst ? ref : bad, 5);
					throw new AssertionError("Reported a comparison after a truncated read");
				}catch(IllegalStateException expected){
					if(!expected.getMessage().contains(bad.toString())){throw expected;}
				}
			}
		}finally{
			Kmer.PACKED=packed;
			for(Path p : Arrays.asList(bad,query,ref,dir)){Files.deleteIfExists(p);}
		}
	}

	private static String compare(Path ref, Path query, int k) throws Exception{
		ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		PrintStream previous=System.out;
		try(PrintStream capture=new PrintStream(bytes)){
			System.setOut(capture);
			ANIBenchmark.main(new String[]{ref.toString(),query.toString(),"k="+k,"buckets=128"});
		}catch(RuntimeException e){
			if(bytes.size()!=0){throw new AssertionError("Failed comparison wrote to stdout", e);}
			throw e;
		}finally{System.setOut(previous);}
		return bytes.toString("UTF-8");
	}
}
