package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;

import ddl.DDLFamilyProfiles;
import fileIO.ReadWrite;
import shared.Shared;

/** Checks ambiguous headers, overflowing member counts and a corrected manifest. */
public final class DDLFamilyManifestTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-family-manifest-");
		Path manifest=dir.resolve("families.tsv"), fasta=dir.resolve("retained.faa"), out=dir.resolve("result");
		boolean amino=Shared.AMINO_IN, pigz=ReadWrite.USE_PIGZ, unpigz=ReadWrite.USE_UNPIGZ;
		int threads=Shared.threads();
		try{
			String memberPin=write(fasta, ">member\nACDEFGHIKLMN\n");
			String row="F1\tretained.faa\t1\t"+memberPin+"\n";
			String header="family_id\tfasta_file\tassigned_count\tfasta_sha80\n";
			String pin=write(manifest, "family_id\t"+header+"other\t"+row);
			try{
				build(manifest, pin, out);
				throw new AssertionError("Conflicting family_id columns were accepted");
			}catch(IllegalArgumentException e){
				if(!e.getMessage().contains("Duplicate manifest column family_id")){throw e;}
			}
			if(Files.exists(out)){throw new AssertionError("Rejected header created an output directory");}
			checkCountFailure(manifest, out, header+"F1\tretained.faa\t4294967297\t"+memberPin+"\n", "assigned_count");
			String tails="directory\tfamily_id\tmembers\tresidues\tretained_sha80\n";
			checkCountFailure(manifest, out, tails+dir+"\tF1\t1\t18446744073709551628\t"+memberPin+"\n", "residues");
			build(manifest, write(manifest, header+row), out);
			if(!Files.isRegularFile(out.resolve("PASS"))){throw new AssertionError("Corrected manifest failed");}
			checkShortMemberPositions(manifest, fasta, dir.resolve("positions"), header);
			System.out.println("DDL family manifest checks passed");
		}finally{
			Shared.setThreads(threads);
			Shared.AMINO_IN=amino;
			ReadWrite.USE_PIGZ=pigz;
			ReadWrite.USE_UNPIGZ=unpigz;
			deleteOutput(out);
			for(Path path : Arrays.asList(manifest, fasta, dir)){Files.deleteIfExists(path);}
		}
	}

	private static void checkShortMemberPositions(Path manifest, Path fasta, Path out, String header) throws Exception{
		String memberPin=write(fasta, ">short\nACDE\n>at-k\nACDEF\n");
		String pin=write(manifest, header+"F1\tretained.faa\t2\t"+memberPin+"\n");
		try{
			DDLFamilyProfiles.main(new String[]{"manifest="+manifest, "manifestsha80="+pin, "namespace=demo",
				"out="+out, "k=5", "widths=1024", "positional=t", "positions=t"});
			List<String> summary=Files.readAllLines(out.resolve("summary.tsv"), StandardCharsets.US_ASCII);
			List<String> fields=Arrays.asList(summary.get(0).split("\t"));
			String[] values=summary.get(1).split("\t");
			if(!values[fields.indexOf("members")].equals("2") || !values[fields.indexOf("residues")].equals("9")
				|| !values[fields.indexOf("valid_words")].equals("1") || !Files.isRegularFile(out.resolve("PASS"))){
				throw new AssertionError("Wrong positional output for lengths four and five");
			}
		}finally{
			deleteOutput(out);
		}
	}

	private static void deleteOutput(Path out) throws java.io.IOException{
		for(String name : Arrays.asList("profiles.tsv.gz", "summary.tsv", "recipe.txt", "PASS")){
			Files.deleteIfExists(out.resolve(name));
		}
		Files.deleteIfExists(out);
	}

	private static void checkCountFailure(Path manifest, Path out, String text, String field) throws Exception{
		try{
			build(manifest, write(manifest, text), out);
			throw new AssertionError("Overflowing "+field+" was accepted");
		}catch(IllegalArgumentException e){
			if(!e.getMessage().contains(field) || !e.getMessage().contains("F1")){throw e;}
		}
		if(Files.exists(out.resolve("PASS"))){throw new AssertionError("Invalid count marked successful");}
		Files.deleteIfExists(out.resolve("profiles.tsv.gz"));
		Files.deleteIfExists(out);
	}

	private static void build(Path manifest, String pin, Path out) throws Exception{
		DDLFamilyProfiles.main(new String[]{"manifest="+manifest, "manifestsha80="+pin, "namespace=demo",
			"out="+out, "k=4", "widths=128"});
	}

	private static String write(Path path, String text) throws Exception{
		byte[] bytes=text.getBytes(StandardCharsets.US_ASCII);
		Files.write(path, bytes);
		byte[] digest=MessageDigest.getInstance("SHA-256").digest(bytes);
		StringBuilder pin=new StringBuilder(20);
		for(int i=digest.length-10; i<digest.length; i++){pin.append(String.format(Locale.ROOT,"%02x",digest[i]&255));}
		return pin.toString();
	}
}
