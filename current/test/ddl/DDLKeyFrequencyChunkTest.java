package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

import ddl.DDLFamilyHoldout;
import ddl.DDLKeyFrequency;
import fileIO.Sha80;

/** A selected chunk can be read only once, even if the manifest spells its path two ways. */
public final class DDLKeyFrequencyChunkTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-duplicate-chunk-");
		Path chunk=dir.resolve("part.tsv"), manifest=dir.resolve("manifest.tsv"), out=dir.resolve("out");
		try{
			char[] residues=new char[100];
			Arrays.fill(residues, 'A');
			Files.write(chunk, Arrays.asList(DDLFamilyHoldout.MEMBER_HEADER,
				"0\tfamily\tquery\tgenome\t0\t"+new String(residues)), StandardCharsets.US_ASCII);
			String suffix="\t"+Sha80.file(chunk.toString())+"\t1\t100";
			Files.write(manifest, Arrays.asList(DDLFamilyHoldout.CHUNK_HEADER,
				"b00\t0\t"+chunk+suffix, "b01\t0\t"+dir.resolve(".").resolve("part.tsv")+suffix), StandardCharsets.UTF_8);
			try{
				DDLKeyFrequency.main(new String[]{"mode=members", "chunks="+manifest,
					"chunkssha80="+Sha80.file(manifest.toString()), "expected=2", "buckets=128", "out="+out});
				throw new AssertionError("Counted a single selected chunk twice");
			}catch(IllegalArgumentException expected){
				if(!expected.getMessage().contains("chunk file appears more than once")){throw expected;}
			}
			if(Files.exists(out)){throw new AssertionError("Published output for a duplicate chunk");}
		}finally{
			if(Files.isDirectory(out)){
				try(java.nio.file.DirectoryStream<Path> files=Files.newDirectoryStream(out)){
					for(Path file : files){Files.delete(file);}
				}
				Files.delete(out);
			}
			Files.deleteIfExists(manifest);
			Files.deleteIfExists(chunk);
			Files.delete(dir);
		}
	}
}
