package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;

import ddl.DDLWriter;

/** Pairing the same FASTQ records must preserve every sketch, name, taxon and base count. */
public final class DDLWriterPairedTest {
	public static void main(String[] args) throws Exception{
		final Path dir=Files.createTempDirectory("ddl-writer-paired-");
		final Path input=dir.resolve("reads.fq"), output=dir.resolve("out.tsv");
		try{
			Files.write(input, Arrays.asList("@tid|7|one/1","AAAAATTTTT","+","IIIIIIIIII",
				"@tid|7|one/2","CCCCCGGGGGNN","+","IIIIIIIIIIII",
				"@tid|11|two/1","AAAAAA","+","IIIIII","@tid|12|two/2","GGGGGG","+","IIIIII"), StandardCharsets.US_ASCII);
			for(String mode : new String[]{"perfile","persequence","pertid"}){
				List<String> separate=write(input, output, mode, false);
				List<String> paired=write(input, output, mode, true);
				if(!separate.equals(paired)){throw new AssertionError(mode+" pairing changed output: "+paired);}
				if(mode.equals("perfile")){
					if(!paired.containsAll(Arrays.asList("#bases\t34","#contigs\t4","#gc\t0.5000"))){
						throw new AssertionError("Wrong file totals: "+paired);
					}
				}else if(mode.equals("persequence")){
					if(!paired.contains("#name\ttid|7|one/2") || !paired.contains("#id\t3")){
						throw new AssertionError("Missing sequence: "+paired);
					}
				}else if(!paired.containsAll(Arrays.asList("#tid\t7","#tid\t11","#tid\t12","#bases\t22","#contigs\t2"))){
					throw new AssertionError("Wrong taxon totals: "+paired);
				}
			}
		}finally{
			Files.deleteIfExists(output);
			Files.deleteIfExists(input);
			Files.delete(dir);
		}
	}

	private static List<String> write(Path input, Path output, String mode, boolean paired) throws Exception{
		DDLWriter.main(new String[]{"in="+input, "out="+output, "ow=t", "mode="+mode, "interleaved="+paired,
			"k=5", "buckets=16", "kmers=t", "lineage=f", "usetree=f", "t=2"});
		List<String> lines=Files.readAllLines(output, StandardCharsets.US_ASCII);
		lines.removeIf(line -> line.startsWith("#date\t"));
		return lines;
	}
}
