package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

import ddl.DDLLoaderMT;
import ddl.DDLRecord;

/** IDs, taxonomy and optional kmer rows stay with their sketches across worker bundle boundaries. */
public final class DDLLoaderMTRecordTest {
	public static void main(String[] args) throws Exception{
		for(int count : new int[]{0, 31, 32, 33, 64, 67, 256}){checkCount(count);}
	}

	private static void checkCount(int count) throws Exception{
		final StringBuilder text=new StringBuilder("#k\t31\n#exponent\t6\n");
		for(int i=0; i<count; i++){
			if(i%4<2){text.append("#id\t").append(1000+i).append('\n');}
			if(i%2==0){text.append("#tid\t").append(2000+i).append('\n');}
			text.append("#name\trow").append(i).append('\n');
			if(i%3==0){text.append("#haskmers\t1\n");}
			text.append("0\t1\t2\t3\n");
			if(i%3==0){text.append("4\t5\t6\t7\n");}
		}
		final Path file=Files.createTempFile("ddl-records-", ".tsv");
		try{
			Files.write(file, text.toString().getBytes(StandardCharsets.US_ASCII));
			for(int workers : new int[]{1, 2, 4}){
				final boolean[] seen=new boolean[count];
				for(DDLRecord record : DDLLoaderMT.loadFile(file.toString(), 31, workers)){
					if(record.name==null || !record.name.startsWith("row")){throw new AssertionError("Lost record name");}
					final int i=Integer.parseInt(record.name.substring(3));
					if(i<0 || i>=count || seen[i]){throw new AssertionError("Unexpected record "+record.name);}
					seen[i]=true;
					final long id=(i%4<2 ? 1000+i : -1);
					final int tid=(i%2==0 ? 2000+i : -1);
					if(record.id!=id || record.taxID!=tid){throw new AssertionError("Wrong IDs for "+record.name+" with "+workers+" workers: "+record.id+", "+record.taxID);}
					if(!Arrays.equals(record.ddl.maxArray(), new char[]{0,1,2,3})){throw new AssertionError("Wrong registers for "+record.name);}
					final long[] kmers=(i%3==0 ? new long[]{4,5,6,7} : null);
					if(!Arrays.equals(record.ddl.kmerArray(), kmers)){throw new AssertionError("Wrong kmers for "+record.name);}
				}
				for(int i=0; i<count; i++){if(!seen[i]){throw new AssertionError("Missing row"+i+" with "+workers+" workers");}}
			}
		}finally{Files.deleteIfExists(file);}
	}
}
