package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;

import ddl.DDLRecord;
import ddl.DDLSSULoader;
import stream.FASTQ;

/** Checks attachment by taxID for empty resources and separate or interleaved records. */
public final class DDLSSULoaderTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-ssu-map-");
		Path empty=dir.resolve("empty.fa"), reads=dir.resolve("paired.fq");
		boolean test=FASTQ.TEST_INTERLEAVED, force=FASTQ.FORCE_INTERLEAVED;
		try{
			Files.createFile(empty);
			Files.write(reads, Arrays.asList("@tid|7|a/1","AAAA","+","IIII",
				"@tid_8_b/2","CCCC","+","IIII","@tid|7|c/1","GGGG","+","IIII",
				"@unlabeled/2","TTTT","+","IIII"), StandardCharsets.US_ASCII);
			if(args.length==0 || args[0].equals("empty")){
				ArrayList<DDLRecord> records=records();
				DDLSSULoader.loadAndAttach(records, empty.toString(), empty.toString());
				for(DDLRecord rec : records){if(rec.hasSSU()){throw new AssertionError("Empty resource supplied a sequence");}}
			}
			if(args.length==0 || args[0].equals("pairs")){
				for(boolean paired : new boolean[]{false,true}){
					FASTQ.TEST_INTERLEAVED=false;
					FASTQ.FORCE_INTERLEAVED=paired;
					ArrayList<DDLRecord> records=records();
					byte[] previous={'T'};
					records.get(0).r16S=previous;
					DDLSSULoader.loadAndAttach(records, reads.toString(), reads.toString());
					if(records.get(0).r16S!=previous || !equal(records.get(0).r18S,"GGGG") ||
						!equal(records.get(1).r16S,"CCCC") || !equal(records.get(1).r18S,"CCCC") ||
						records.get(2).hasSSU() || records.get(3).hasSSU()){
						throw new AssertionError("Wrong SSU attachments, paired="+paired);
					}
				}
			}
		}finally{
			FASTQ.TEST_INTERLEAVED=test; FASTQ.FORCE_INTERLEAVED=force;
			for(Path p : Arrays.asList(reads,empty,dir)){Files.deleteIfExists(p);}
		}
	}

	private static boolean equal(byte[] actual, String expected){
		return Arrays.equals(actual, expected.getBytes(StandardCharsets.US_ASCII));
	}

	private static ArrayList<DDLRecord> records(){
		ArrayList<DDLRecord> records=new ArrayList<>();
		for(int tid : new int[]{7,8,99,-1}){records.add(new DDLRecord(null,records.size(),tid,null));}
		return records;
	}
}
