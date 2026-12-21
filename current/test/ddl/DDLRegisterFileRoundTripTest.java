package test.ddl;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;

import cardinality.DynamicDemiLog;
import ddl.DDLLoader;
import ddl.DDLRecord;

/** An occupied register and an empty bucket must stay distinct when a TSV sketch is reloaded. */
public final class DDLRegisterFileRoundTripTest {
	public static void main(String[] args) throws Exception{
		final int tier=1<<(16-DynamicDemiLog.exponentBits());
		final char floor=(char)(2*tier);
		final char next=(char)(floor+1);
		final char higher=(char)(floor+tier);
		final char[][] rows={
			{floor, next, higher, floor},
			{next, higher, next, higher},
			{0, floor, next, higher}
		};
		final long[] kmers={2, 3, 5, 7};
		ArrayList<DDLRecord> records=new ArrayList<>();
		for(int i=0; i<rows.length; i++){
			DynamicDemiLog sketch=DynamicDemiLog.fromArray(rows[i], -1, null, 31, -1, kmers);
			records.add(new DDLRecord(sketch, i+10, -1, "row"+i));
		}

		Path file=Files.createTempFile("ddl-register-roundtrip-", ".tsv");
		try{
			DDLLoader.writeFile(records, file.toString(), true, 31, -1);
			ArrayList<DDLRecord> loaded=DDLLoader.loadFile(file.toString(), 31);
			if(loaded.size()!=rows.length){throw new AssertionError("Record count: "+loaded.size());}
			for(int i=0; i<rows.length; i++){
				DDLRecord rec=loaded.get(i);
				if(rec.id!=i+10 || !("row"+i).equals(rec.name)){throw new AssertionError("Record identity at row "+i);}
				if(!Arrays.equals(rec.ddl.maxArray(), rows[i])){throw new AssertionError("Register values changed in row "+i);}
				if(!Arrays.equals(rec.ddl.kmerArray(), kmers)){throw new AssertionError("Kmer values changed in row "+i);}
				if(rec.ddl.getGlobalNLZ()!=records.get(i).ddl.getGlobalNLZ()){throw new AssertionError("Reloaded floor at row "+i);}
			}
		}finally{Files.deleteIfExists(file);}
	}
}
