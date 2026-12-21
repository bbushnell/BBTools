package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

import ddl.DDLFamilyProfiles;
import ddl.DDLFamilySearch;
import ddl.ProteinKmerGeometry;
import fileIO.Sha80;

/** Checks full text count arrays and the distinct semantics of literal and policy-selected keys. */
public final class DDLSearchRegisterTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-search-registers-");
		Path summary=dir.resolve("summary.tsv"), profile=dir.resolve("profiles.tsv"), list=dir.resolve("list.tsv");
		try{
			Files.write(summary, Arrays.asList("namespace\tk\tseed\texponent\tgeometry","fixture\t4\t0\t6\texact4"),StandardCharsets.US_ASCII);
			for(String[] fields : new String[][]{
				{"literal","0,0","3,2","0,1","valid"},
				{"nonempty","7,0","0,0","0,2","valid"},
				{"nonempty","7,8","1,2","1,2","valid"},
				{"literal","0,0","0,2","3,1","invalid"},
				{"nonempty","1,2","1","1,2","invalid"},
				{"nonempty","1,2","1,1","1,","invalid"},
				{"nonempty","1,2","1,1","1,4","invalid"},
				{"nonempty","1,2","1,2","1,1","invalid"}}){
				String mode=fields[0];
				writeRow(list,profile,summary,DDLFamilyProfiles.HEADER16,mode,fields[1],fields[2],fields[3],"");
				for(boolean counted : new boolean[]{false,true}){
					try{
						DDLFamilySearch.Index index=DDLFamilySearch.loadForSearch(list,2,mode,4,0,false,counted,false);
						if(fields[4].equals("invalid") || index.families()!=1){throw new AssertionError(Arrays.toString(fields));}
					}catch(IllegalArgumentException e){
						if(fields[4].equals("valid") || !e.getMessage().contains(profile.toString())){throw e;}
					}
				}
			}
			writeRow(list,profile,summary,DDLFamilyProfiles.HEADER16_CONSENSUS_BOUND,"nonempty","0,7","0,1","2,2","\t1\t123a");
			DDLFamilySearch.StructuralInputs inputs=new DDLFamilySearch.StructuralInputs();
			DDLFamilySearch.Index index=DDLFamilySearch.loadForAttributionStructural(list,2,ProteinKmerGeometry.exact(4),0,
				DDLFamilyProfiles.SKETCH_PLAIN,4,8,inputs);
			inputs.verify();
			if(!Arrays.equals(index.profileCopy(0),new char[]{0,7}) || index.consensusKeyCount(0)!=1 ||
					index.consensusKeySignatureV1(0)!=0x123aL){throw new AssertionError("Lost consensus-bound profile data");}
			System.out.println("Legacy profile register checks passed");
		}finally{
			for(Path file : Arrays.asList(list,profile,summary,dir)){Files.deleteIfExists(file);}
		}
	}
	private static void writeRow(Path list,Path profile,Path summary,String header,String mode,String values,
			String support,String occupancy,String extra) throws Exception{
		String row="fixture\tF\t2\t3\t15\t6\t"+mode+"\t"+values+"\t"+support+"\t"+occupancy+extra;
		Files.write(profile,Arrays.asList(header,row),StandardCharsets.US_ASCII);
		Files.write(list,Arrays.asList("profiles.tsv\t"+Sha80.file(profile.toString())+"\t"+Sha80.file(summary.toString())),StandardCharsets.US_ASCII);
	}
}
