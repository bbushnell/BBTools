package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;

import cardinality.CardinalityTracker;
import ddl.DDLWriter;
import ukmer.Kmer;

/** Checks that the writer records the seed and k actually used to build each sketch. */
public final class DDLWriterHeaderTest {
	public static void main(String[] args) throws Exception{
		final Path dir=Files.createTempDirectory("ddl-writer-header-");
		final Path input=dir.resolve("input=a.fa"), second=dir.resolve("input=b.fa"), output=dir.resolve("out=x.tsv");
		final boolean packed=Kmer.PACKED;
		final long defaultSeed=CardinalityTracker.defaultSeed;
		try{
			Files.write(input, Arrays.asList(">tid|7|alpha",
				"ACGTAGCTAGCATGAATGCGCGTATCGTATATAAGTTGCATGCACTCAGTACGCTTAACGGTATTAGCTAGGGTCC"), StandardCharsets.US_ASCII);
			Files.copy(input, second);
			Kmer.PACKED=false;
			CardinalityTracker.defaultSeed=789;
			for(String mode : new String[]{"perfile","persequence","pertid"}){
				write(input.toString(), output, mode, 13, 0, 1);
				checkHeader(output, 13, 0);
			}
			write(input+","+second, output, "perfile", 13, 0, 2);
			checkHeader(output, 13, 0);
			write(input.toString(), output, "perfile", 33, -1, 1);
			List<String> inherited=checkHeader(output, 32, 789);
			write(input.toString(), output, "perfile", 32, 789, 1);
			if(!checkHeader(output, 32, 789).equals(inherited)){throw new AssertionError("Effective settings produced different records");}
		}finally{
			Kmer.PACKED=packed;
			CardinalityTracker.defaultSeed=defaultSeed;
			Files.deleteIfExists(output);
			Files.deleteIfExists(second);
			Files.deleteIfExists(input);
			Files.delete(dir);
		}
	}

	private static void write(String input, Path output, String mode, int k, long seed, int threads){
		DDLWriter.main(new String[]{"in="+input, "out="+output, "mode="+mode, "k="+k, "seed="+seed,
			"t="+threads, "buckets=16", "lineage=f", "usetree=f", "ow=t"});
	}

	private static List<String> checkHeader(Path output, int k, long seed) throws Exception{
		List<String> lines=Files.readAllLines(output, StandardCharsets.US_ASCII);
		if(!lines.contains("#k\t"+k) || !lines.contains("#seed\t"+seed) || !lines.contains("#file\tinput=a.fa")){
			throw new AssertionError("Unexpected DDL output: "+lines);
		}
		lines.removeIf(line -> line.startsWith("#date\t"));
		return lines;
	}
}
