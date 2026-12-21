package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

import ddl.DDLFamilyProfiles;
import ddl.DDLFamilySearch;
import fileIO.Sha80;

/** Profile row dimensions must fit their declared integer fields before selecting a matching row. */
public final class DDLSearchDimensionsTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-search-dimensions-");
		Path list=dir.resolve("list.tsv"), profile=dir.resolve("profiles.tsv"), summary=dir.resolve("summary.tsv");
		try{
			for(boolean wide : new boolean[]{false,true}){
				String header="namespace\tk\tseed\texponent\tgeometry", data="fixture\t4\t0\t6\texact4";
				if(wide){header+="\tversion\tregisterbits\tencoding"; data+="\t2\t32\tuint32-decimal";}
				Files.write(summary, Arrays.asList(header,data), StandardCharsets.US_ASCII);
				for(String[] fields : new String[][]{{"1","1"},{"1","2147483647"},{"4294967297","1"},{"1","4294967297"},
					{"1x","1"},{"1","1x"},{"","1"},{"1",""}}){
					String width=fields[0], members=fields[1];
					String row="fixture\tF\t"+width+"\t"+members+"\t10\t7\tnonempty\t1\t1\t1";
					if(wide){row+="\t2\t32\t4\t0\t6\tuint32-decimal";}
					Files.write(profile, Arrays.asList(wide ? DDLFamilyProfiles.HEADER32 : DDLFamilyProfiles.HEADER16,row), StandardCharsets.US_ASCII);
					String entry="profiles.tsv\t"+Sha80.file(profile.toString())+"\t"+Sha80.file(summary.toString());
					Files.write(list, Arrays.asList(entry), StandardCharsets.US_ASCII);
					boolean valid=width.equals("1") && (members.equals("1") || members.equals("2147483647"));
					try{
						DDLFamilySearch.Index index=wide ? DDLFamilySearch.loadForSearch32(list,1,"nonempty",4,0,6,false,false,false) :
							DDLFamilySearch.loadForSearch(list,1,"nonempty",4,0,false,false,false);
						if(!valid || !Arrays.equals(index.names,new String[]{"fixture:F"})){
							throw new AssertionError("Unexpected profile load for width="+width+" members="+members);
						}
					}catch(IllegalArgumentException e){
						String field=width.equals("1") ? "members" : "buckets";
						if(valid || !e.getMessage().contains(field) || !e.getMessage().contains(profile.toString())){throw e;}
					}
				}
			}
			checkWideEmptyWinner(list,profile,summary);
			System.out.println("DDL search dimension checks passed");
		}finally{
			for(Path path : Arrays.asList(list,profile,summary,dir)){Files.deleteIfExists(path);}
		}
	}

	/** Zero wins an empty/nonempty tie, but cannot win a bucket occupied by every member. */
	private static void checkWideEmptyWinner(Path list, Path profile, Path summary) throws Exception{
		Files.write(summary,Arrays.asList("namespace\tk\tseed\texponent\tversion\tregisterbits\tencoding",
			"fixture\t4\t0\t6\t2\t32\tuint32-decimal"),StandardCharsets.US_ASCII);
		for(int occupied : new int[]{1,2}){
			String row="fixture\tF\t1\t2\t10\t4\tliteral\t0\t"+(2-occupied)+"\t"+occupied+"\t2\t32\t4\t0\t6\tuint32-decimal";
			Files.write(profile,Arrays.asList(DDLFamilyProfiles.HEADER32,row),StandardCharsets.US_ASCII);
			Files.write(list,Arrays.asList("profiles.tsv\t"+Sha80.file(profile.toString())+"\t"+Sha80.file(summary.toString())),StandardCharsets.US_ASCII);
			for(boolean counted : new boolean[]{false,true}){
				try{
					DDLFamilySearch.loadForSearch32(list,1,"literal",4,0,6,false,counted,false);
					if(occupied==2){throw new AssertionError("A register with no empty votes cannot have an empty literal winner");}
				}catch(IllegalArgumentException e){
					if(occupied!=2 || !e.getMessage().contains("bucket 0")){throw e;}
				}
			}
		}
	}
}
