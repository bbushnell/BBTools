package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import ddl.DDLMerger;

/** A one-file merge retains the declared seed and blacklist independently of the worker count.
 * Both merge modes also retain headers shared by all inputs. */
public final class DDLMergerHeaderTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-merger-header-");
		Path in=dir.resolve("in.tsv"), extra=dir.resolve("extra.tsv"), out=dir.resolve("out.tsv");
		try{
			for(int threads : new int[]{1,2}){
				check(in, extra, out, threads, "#seed\t789", "#blacklist\tprior-screen.fa");
				check(in, extra, out, threads, "#seed\t0");
				check(in, extra, out, threads);
			}
		}finally{
			Files.deleteIfExists(out);
			Files.deleteIfExists(extra);
			Files.deleteIfExists(in);
			Files.delete(dir);
		}
	}

	private static void check(Path in, Path extra, Path out, int threads, String... headers) throws Exception{
		List<String> input=new ArrayList<>(Arrays.asList("#k\t25"));
		input.addAll(Arrays.asList(headers));
		input.add("#name\tcontrol");
		input.add("0\t1\t2\t3");
		Files.write(in, input, StandardCharsets.UTF_8);
		input.set(input.size()-2, "#name\textra");
		Files.write(extra, input, StandardCharsets.UTF_8);
		DDLMerger.main(new String[]{"in="+in, "out="+out, "ow=t", "t="+threads});
		checkOutput(out, threads, headers, false);
		DDLMerger.main(new String[]{"in="+in+","+extra, "out="+out, "ow=t", "t="+threads});
		checkOutput(out, threads, headers, true);
		DDLMerger.main(new String[]{"base="+extra, "in="+in, "out="+out, "ow=t", "t="+threads});
		checkOutput(out, threads, headers, true);
	}

	private static void checkOutput(Path out, int threads, String[] headers, boolean hasExtra) throws Exception{
		List<String> output=Files.readAllLines(out, StandardCharsets.UTF_8);
		List<String> actual=new ArrayList<>();
		for(String line : output){
			if(line.startsWith("#seed\t") || line.startsWith("#blacklist\t")){actual.add(line);}
		}
		if(!actual.equals(Arrays.asList(headers)) || !output.contains("#name\tcontrol") || !output.contains("0\t1\t2\t3")){
			throw new AssertionError("Unexpected merged output with "+threads+" workers: "+output);
		}
		if(output.contains("#name\textra")!=hasExtra){throw new AssertionError("Wrong records: "+output);}
	}
}
