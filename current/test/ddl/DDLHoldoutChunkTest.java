package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

import ddl.DDLFamilyHoldout;
import fileIO.ReadWrite;
import fileIO.Sha80;
import shared.Shared;

/** Empty chunks still have identities. Equal bytes in distinct files are allowed. */
public final class DDLHoldoutChunkTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-holdout-chunks-");
		Path roster=dir.resolve("families.tsv"), manifest=dir.resolve("chunks.tsv"), out=dir.resolve("out");
		Path first=dir.resolve("first.tsv"), second=dir.resolve("second.tsv");
		int threads=Shared.threads();
		boolean amino=Shared.AMINO_IN, pigz=ReadWrite.USE_PIGZ, unpigz=ReadWrite.USE_UNPIGZ;
		try{
			Files.write(roster, Arrays.asList(DDLFamilyHoldout.FAMILY_HEADER, "0\tempty\t0"), StandardCharsets.US_ASCII);
			Files.write(first, Arrays.asList(DDLFamilyHoldout.MEMBER_HEADER), StandardCharsets.US_ASCII);
			Files.copy(first, second);
			String suffix="\t"+Sha80.file(first.toString())+"\t0\t0";
			for(Path next : Arrays.asList(dir.resolve(".").resolve(first.getFileName()), second)){
				Files.write(manifest, Arrays.asList(DDLFamilyHoldout.CHUNK_HEADER, "b00\t0\t"+first+suffix,
					"b01\t0\t"+next+suffix), StandardCharsets.US_ASCII);
				try{
					DDLFamilyHoldout.run(new String[]{"families="+roster, "familiessha80="+Sha80.file(roster.toString()),
						"chunks="+manifest, "chunkssha80="+Sha80.file(manifest.toString()), "bucket=0", "buckets=1",
						"expectedfamilies=1", "expectedmembers=0", "expectedbatches=2", "maxbucketmembers=1",
						"maxbucketbytes=1", "out="+out, "splitseed=42"});
					if(!next.equals(second) || !Files.isRegularFile(out.resolve("PASS"))){
						throw new AssertionError("Unexpected success or missing PASS for "+next);
					}
				}catch(IllegalArgumentException e){
					if(next.equals(second) || Files.exists(out) || !e.getMessage().contains("chunk file appears more than once")){throw e;}
				}
			}
			System.out.println("DDL holdout chunk identity checks passed");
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
			for(Path path : Arrays.asList(roster, manifest, first, second, dir)){Files.deleteIfExists(path);}
		}
	}
}
