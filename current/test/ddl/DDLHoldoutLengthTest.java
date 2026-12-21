package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import ddl.DDLFamilyHoldout;
import fileIO.ReadWrite;
import fileIO.Sha80;
import shared.Shared;

/** Exercises the holdout command with alternating member lengths at and above its historical maximum. */
public final class DDLHoldoutLengthTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-holdout-length-");
		Path families=dir.resolve("families.tsv"), chunk=dir.resolve("members.tsv"), chunks=dir.resolve("chunks.tsv");
		Path out=dir.resolve("result");
		int threads=Shared.threads();
		boolean amino=Shared.AMINO_IN, pigz=ReadWrite.USE_PIGZ, unpigz=ReadWrite.USE_UNPIGZ;
		try{
			ArrayList<String> rows=new ArrayList<>();
			rows.add(DDLFamilyHoldout.MEMBER_HEADER);
			int ordinal=0;
			for(int length : new int[]{201, 200, 202, 201}){
				char[] member=new char[length];
				Arrays.fill(member, 'A');
				rows.add("1\tsmall\tg|q"+ordinal+"\tg\t"+ordinal+"\t"+new String(member));
				ordinal++;
			}
			Files.write(chunk, rows, StandardCharsets.US_ASCII);
			Files.write(chunks, Arrays.asList(DDLFamilyHoldout.CHUNK_HEADER,
				"b00\t0\t"+chunk+"\t"+Sha80.file(chunk.toString())+"\t4\t804"), StandardCharsets.US_ASCII);
			Files.write(families, Arrays.asList(DDLFamilyHoldout.FAMILY_HEADER, "0\tempty\t0", "1\tsmall\t4294967300"), StandardCharsets.US_ASCII);
			try{
				run(families, chunks, out);
				throw new AssertionError("Overflowing assigned count was accepted as four members");
			}catch(IllegalArgumentException e){
				if(!e.getMessage().contains("assigned") || !e.getMessage().contains(families.toString())){throw e;}
			}
			if(Files.exists(out)){throw new AssertionError("Invalid roster created output");}
			Files.write(families, Arrays.asList(DDLFamilyHoldout.FAMILY_HEADER, "0\tempty\t0", "1\tsmall\t4"), StandardCharsets.US_ASCII);
			run(families, chunks, out);
			List<String> split=Files.readAllLines(out.resolve("split.tsv"), StandardCharsets.US_ASCII);
			if(!split.equals(Arrays.asList(DDLFamilyHoldout.SPLIT_HEADER,
				"0\tempty\t0\t0\t0\t0\t0\t0\tNO_ASSIGNED_MEMBERS\t",
				"1\tsmall\t4\t4\t0\t804\t0\t788\tTRAIN_ONLY\t00"))){
				throw new AssertionError("Incorrect split or residue totals: "+split);
			}
			if(!Files.isRegularFile(out.resolve("PASS")) || Files.size(out.resolve("heldout.faa"))!=0){
				throw new AssertionError("Training-only holdout result is incomplete");
			}
			System.out.println("DDL holdout length checks passed");
		}finally{
			Shared.setThreads(threads);
			Shared.AMINO_IN=amino;
			ReadWrite.USE_PIGZ=pigz;
			ReadWrite.USE_UNPIGZ=unpigz;
			if(Files.isDirectory(out)){
				try(DirectoryStream<Path> files=Files.newDirectoryStream(out)){
					for(Path file : files){Files.delete(file);}
				}
				Files.delete(out);
			}
			for(Path path : Arrays.asList(chunks, chunk, families, dir)){Files.deleteIfExists(path);}
		}
	}

	private static void run(Path families, Path chunks, Path out) throws Exception{
		DDLFamilyHoldout.run(new String[]{"families="+families, "familiessha80="+Sha80.file(families.toString()),
			"chunks="+chunks, "chunkssha80="+Sha80.file(chunks.toString()), "bucket=0", "buckets=1",
			"expectedfamilies=2", "expectedmembers=4", "expectedbatches=1", "maxbucketmembers=4",
			"maxbucketbytes=2048", "out="+out, "splitseed=42", "minmemberaa=1", "maxmemberaa=202"});
	}
}
