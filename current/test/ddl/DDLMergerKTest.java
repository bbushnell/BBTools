package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import ddl.DDLMerger;

/** Checks k selection in both merger modes against the same records with known k. */
public class DDLMergerKTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-merge-k-");
		Path a=dir.resolve("a.tsv"), b=dir.resolve("b.tsv"), out=dir.resolve("out.tsv");
		try{
			for(boolean base : new boolean[]{false,true}){
				writeRecord(a, 1, true);
				writeRecord(b, 2, true);
				List<String> expected=merge(a, b, out, base, false);
				if(!expected.contains("#k\t25") || !expected.contains("#tid\t1") || !expected.contains("#tid\t2")){
					throw new AssertionError("Invalid control output: "+expected);
				}
				writeRecord(a, 1, false);
				if(!merge(a, b, out, base, false).equals(expected)){
					throw new AssertionError("Failed to adopt k from the second file, base="+base);
				}
				writeRecord(b, 2, false);
				if(!merge(a, b, out, base, true).equals(expected)){
					throw new AssertionError("Failed to retain explicit k, base="+base);
				}
				try{
					merge(a, b, out, base, false);
					throw new AssertionError("Accepted unknown k, base="+base);
				}catch(IllegalArgumentException e){
					if(!e.getMessage().contains("specify k=") || Files.exists(out)){throw e;}
				}
			}
		}finally{
			Files.deleteIfExists(out);
			Files.deleteIfExists(a);
			Files.deleteIfExists(b);
			Files.delete(dir);
		}
	}

	private static void writeRecord(Path path, int tid, boolean header) throws Exception{
		ArrayList<String> lines=new ArrayList<>();
		if(header){lines.add("#k\t25");}
		lines.add("#tid\t"+tid);
		lines.add("0\t1\t2\t3");
		Files.write(path, lines, StandardCharsets.UTF_8);
	}

	private static List<String> merge(Path a, Path b, Path out, boolean base, boolean explicit) throws Exception{
		Files.deleteIfExists(out);
		ArrayList<String> args=new ArrayList<>(Arrays.asList("out="+out,"t=1"));
		if(base){args.add("base="+a); args.add("in="+b);}
		else{args.add("in="+a+","+b);}
		if(explicit){args.add("k=25");}
		DDLMerger.main(args.toArray(new String[0]));
		return Files.readAllLines(out, StandardCharsets.UTF_8);
	}
}
