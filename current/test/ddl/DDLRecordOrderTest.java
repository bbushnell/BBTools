package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;

import ddl.DDLMerger;
import ddl.DDLRecord;

/** Natural ordering compares taxonomic IDs before sequence IDs, including the unknown taxon. */
public final class DDLRecordOrderTest {
	public static void main(String[] args) throws Exception{
		int[] taxa={-1,0,1,Integer.MAX_VALUE};
		long[] ids={Long.MIN_VALUE,-1,0,Long.MAX_VALUE};
		for(int ta : taxa){
			for(int tb : taxa){
				for(long ia : ids){
					for(long ib : ids){
						DDLRecord a=new DDLRecord(null,ia,ta,null);
						DDLRecord b=new DDLRecord(null,ib,tb,null);
						int expected=(ta==tb ? Long.compare(ia,ib) : Integer.compare(ta,tb));
						if(Integer.signum(a.compareTo(b))!=expected){
							throw new AssertionError("Incorrect order for ("+ta+", "+ia+") and ("+tb+", "+ib+")");
						}
					}
				}
			}
		}
		checkMergedOrder();
	}

	private static void checkMergedOrder() throws Exception{
		final Path dir=Files.createTempDirectory("ddl-record-order-");
		final Path base=dir.resolve("base.tsv"), extra=dir.resolve("extra.tsv"), out=dir.resolve("out.tsv");
		try{
			Files.write(base, Arrays.asList("#k\t25", "#id\t10", "#name\tunknown", "0\t1\t2\t3",
					"#id\t11", "#tid\t2147483647", "#name\thighest", "0\t1\t2\t3"), StandardCharsets.UTF_8);
			Files.write(extra, Arrays.asList("#k\t25"), StandardCharsets.UTF_8);
			DDLMerger.main(new String[]{"base="+base, "in="+extra, "out="+out, "sortbytaxa=f", "t=1"});
			ArrayList<String> names=new ArrayList<>();
			for(String line : Files.readAllLines(out, StandardCharsets.UTF_8)){
				if(line.startsWith("#name\t")){names.add(line.substring(6));}
			}
			if(!names.equals(Arrays.asList("unknown", "highest"))){throw new AssertionError("Merged order: "+names);}
		}finally{
			Files.deleteIfExists(out);
			Files.deleteIfExists(extra);
			Files.deleteIfExists(base);
			Files.deleteIfExists(dir);
		}
	}
}
