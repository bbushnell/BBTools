package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import ddl.DDLConverter;

/** Conversion retains each file's declared sketch parameters and uses k= only as a fallback. */
public final class DDLConverterHeaderTest {
	public static void main(String[] args) throws Exception{
		final Path dir=Files.createTempDirectory("ddl-headers-");
		final Path input=dir.resolve("input.tsv"), output=dir.resolve("output.tsv");
		try{
			check(input, output, "#k\t25\n#seed\t12345\n#blacklist\tmask=a.fa\n", 25, "12345", "mask=a.fa");
			check(input, output, "#seed\t0\n", 17, "0", null);
			check(input, output, "", 17, null, null);
		}finally{
			Files.deleteIfExists(output);
			Files.deleteIfExists(input);
			Files.deleteIfExists(dir);
		}
	}

	private static void check(Path input, Path output, String header, int k, String seed, String blacklist) throws Exception{
		Files.write(input, (header+"#id\t7\n#len\t4\n0\t1\t2\t3\n").getBytes(StandardCharsets.UTF_8));
		DDLConverter.main(new String[]{"in="+input, "out="+output, "k=17", "ow=t"});
		List<String> lines=Files.readAllLines(output, StandardCharsets.UTF_8);
		header(lines, "#k", Integer.toString(k));
		header(lines, "#seed", seed);
		header(lines, "#blacklist", blacklist);
		if(!lines.contains("#id\t7") || !lines.contains("0\t1\t2\t3")){throw new AssertionError("Record changed");}
	}

	private static void header(List<String> lines, String key, String expected){
		int hits=0;
		for(String line : lines){
			if(line.startsWith(key+"\t")){
				hits++;
				if(!line.equals(key+"\t"+expected)){throw new AssertionError("Unexpected "+line);}
			}
		}
		if(hits!=(expected==null ? 0 : 1)){throw new AssertionError("Wrong count for "+key+": "+hits);}
	}
}
