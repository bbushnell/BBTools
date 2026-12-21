package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;

import ddl.DDLQueryLoaderSF;
import ddl.DDLRecord;
import stream.FASTQ;

/** Checks truncated queries and per-sequence accounting for interleaved input. */
public final class DDLQueryInputTest {

	public static void main(String[] args) throws Exception{
		Path path=Files.createTempFile("ddl-query-", ".fq");
		try{
			StringBuilder text=new StringBuilder();
			for(int i=0; i<250; i++){
				text.append("@query-").append(i).append("\nACGTCGTA\n+\nIIIIIIII\n");
			}
			Files.write(path, text.toString().getBytes(StandardCharsets.US_ASCII));
			for(int threads : new int[]{1, 3}){
				checkInput(path.toString(), threads, true);
			}
			text.append("@truncated\nACGTCGTA\n+\n");
			Files.write(path, text.toString().getBytes(StandardCharsets.US_ASCII));
			for(int threads : new int[]{1, 3}){
				checkInput(path.toString(), threads, false);
			}
			checkPairs(path);
		}finally{
			Files.deleteIfExists(path);
		}
		System.out.println("DDL query input checks passed");
	}

	/** Both input representations must retain the same records and sketch counts. */
	private static void checkPairs(Path path) throws Exception{
		StringBuilder text=new StringBuilder();
		for(int i=0; i<300; i++){
			text.append("@pair-").append(i).append("/1\nAAAAA\n+\nIIIII\n");
			text.append("@pair-").append(i).append("/2\nCCCCCGGGGG\n+\nIIIIIIIIII\n");
		}
		Files.write(path, text.toString().getBytes(StandardCharsets.US_ASCII));
		String file=path.toString();
		boolean force=FASTQ.FORCE_INTERLEAVED, test=FASTQ.TEST_INTERLEAVED;
		try{
			FASTQ.TEST_INTERLEAVED=false;
			for(int threads : new int[]{1, 3}){
				FASTQ.FORCE_INTERLEAVED=false;
				DDLRecord separate=DDLQueryLoaderSF.loadPerFile(file, 64, 5, false, threads);
				FASTQ.FORCE_INTERLEAVED=true;
				DDLRecord paired=DDLQueryLoaderSF.loadPerFile(file, 64, 5, false, threads);
				if(paired.contigs!=600 || paired.bases!=4500){throw new AssertionError("Wrong paired totals");}
				checkSameRecord(separate, paired);
				for(int min : new int[]{5, 10}){
					FASTQ.FORCE_INTERLEAVED=false;
					ArrayList<DDLRecord> expected=DDLQueryLoaderSF.loadPerContig(file, 64, 5, false, threads, min);
					FASTQ.FORCE_INTERLEAVED=true;
					ArrayList<DDLRecord> actual=DDLQueryLoaderSF.loadPerContig(file, 64, 5, false, threads, min);
					if(actual.size()!=(min==5 ? 600 : 300) || expected.size()!=actual.size()){
						throw new AssertionError("Wrong paired record count for minimum length "+min);
					}
					for(int i=0; i<actual.size(); i++){checkSameRecord(expected.get(i), actual.get(i));}
				}
			}
		}finally{
			FASTQ.FORCE_INTERLEAVED=force;
			FASTQ.TEST_INTERLEAVED=test;
		}
	}

	private static void checkSameRecord(DDLRecord expected, DDLRecord actual){
		if(!actual.name.equals(expected.name) || actual.bases!=expected.bases || actual.contigs!=expected.contigs
				|| !Arrays.equals(actual.ddl.toAbsoluteArray(), expected.ddl.toAbsoluteArray())
				|| !Arrays.equals(actual.ddl.counts16(), expected.ddl.counts16())){
			throw new AssertionError("Paired input changed record "+expected.name);
		}
	}

	private static void checkInput(String path, int threads, boolean valid){
		for(int mode=0; mode<3; mode++){
			try{
				if(mode==0){
					DDLRecord record=DDLQueryLoaderSF.loadPerFile(path, 64, 5, false, threads);
					if(valid && (record.contigs!=250 || record.bases!=2000)){
						throw new AssertionError("Wrong file totals");
					}
				}else if(mode==1){
					ArrayList<DDLRecord> records=DDLQueryLoaderSF.loadPerContig(path, 64, 5, false, threads, 8);
					if(valid){
						if(records.size()!=250){throw new AssertionError("Wrong contig count");}
						for(int i=0; i<records.size(); i++){
							if(!("query-"+i).equals(records.get(i).name)){throw new AssertionError("Wrong input order");}
						}
					}
				}else if(!DDLQueryLoaderSF.findAllSSU(path, threads, 800).isEmpty()){
					throw new AssertionError("Short records yielded an SSU");
				}
				if(!valid){throw new AssertionError("Mode "+mode+" accepted truncated input");}
			}catch(IllegalStateException e){
				if(valid || !("Error reading DDL query: "+path).equals(e.getMessage())){throw e;}
			}
		}
	}
}
