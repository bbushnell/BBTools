package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;

import ddl.MergeDDLBlacklists;

/** The merge keeps the first record for a canonical kmer and rejects unsafe output paths. */
public final class MergeDDLBlacklistsFileTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-merge-files-");
		Path first=dir.resolve("a=first.fa"), second=dir.resolve("second.fa"), out=dir.resolve("out=merged.fa");
		try{
			Files.write(first, Arrays.asList(">first label","AC","CC",">other","CCCC"), StandardCharsets.US_ASCII);
			Files.write(second, Arrays.asList(">reverse duplicate","GGGT",">new","AAAA"), StandardCharsets.US_ASCII);
			String inputs=first+","+second;
			merge(inputs, out, false);
			List<String> expected=Arrays.asList(">first label","ACCC",">other","CCCC",">new","AAAA");
			if(!Files.readAllLines(out,StandardCharsets.US_ASCII).equals(expected)){throw new AssertionError("Wrong merged records");}
			reject(inputs, out, false);
			reject(inputs+","+dir.resolve("missing.fa"), out, true);
			byte[] original=Files.readAllBytes(second);
			reject(inputs, dir.resolve(".").resolve(second.getFileName()), true);
			if(!Arrays.equals(original, Files.readAllBytes(second)) ||
				!Files.readAllLines(out,StandardCharsets.US_ASCII).equals(expected)){
				throw new AssertionError("Rejected merge changed an existing file");
			}
			MergeDDLBlacklists.main(new String[]{"in="+inputs,"out="+out,"ow=t"});
			if(!Files.readAllLines(out,StandardCharsets.US_ASCII).equals(expected)){throw new AssertionError("Inferred k changed the merge");}
			Files.write(second, Arrays.asList(">short","AAA"), StandardCharsets.US_ASCII);
			reject(inputs, out, true);
			try{
				MergeDDLBlacklists.main(new String[]{"in="+inputs,"out="+out,"ow=t"});
				throw new AssertionError("Accepted mixed kmer lengths");
			}catch(IllegalArgumentException expectedFailure){
				if(!expectedFailure.getMessage().contains("Expected 4 bases")){throw expectedFailure;}
			}
			Files.write(second, Arrays.asList(">undefined","ACNC"), StandardCharsets.US_ASCII);
			reject(inputs, out, true);
			Files.write(second, Arrays.asList("ACCC",">named","ACCC"), StandardCharsets.US_ASCII);
			reject(inputs, out, true);
		}finally{
			for(Path path : Arrays.asList(out,second,first,dir)){Files.deleteIfExists(path);}
		}
	}

	private static void reject(String inputs, Path output, boolean overwrite){
		try{merge(inputs,output,overwrite);}
		catch(IllegalArgumentException expected){return;}
		throw new AssertionError("Accepted an unsafe merge to "+output);
	}

	private static void merge(String inputs, Path output, boolean overwrite){
		MergeDDLBlacklists.main(new String[]{"in="+inputs,"out="+output,"k=4","ow="+overwrite});
	}
}
