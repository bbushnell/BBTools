package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.FileSystemException;
import java.util.Arrays;

import ddl.DDLFamilyProfiles;
import ddl.DDLFamilySearch;
import ddl.ProteinKmerGeometry;
import fileIO.Sha80;

/** Reads the same profile using its directory name and a directory link followed by a parent component. */
public final class DDLSearchDirectoryLinkTest {
	public static void main(String[] args) throws Exception{
		Path root=Files.createTempDirectory("ddl-search-directory-link-");
		Path library=root.resolve("library"), child=library.resolve("child"), link=root.resolve("alias");
		Path summary=library.resolve("summary.tsv"), profile=library.resolve("profiles.tsv"), list=root.resolve("list.tsv");
		try{
			Files.createDirectories(child);
			try{Files.createSymbolicLink(link,child);}
			catch(UnsupportedOperationException | FileSystemException e){
				System.out.println("Skipped directory link check: "+e);
				return;
			}
			for(boolean wide : new boolean[]{false,true}){
				String header="namespace\tk\tseed\texponent\tgeometry", metadata="demo\t4\t0\t6\texact4";
				String row="demo\tF\t2\t1\t10\t7\tnonempty\t1,0\t1,0\t1,0";
				if(wide){
					header+="\tversion\tregisterbits\tencoding";
					metadata+="\t2\t32\tuint32-decimal";
					row+="\t2\t32\t4\t0\t6\tuint32-decimal";
				}
				Files.write(summary,Arrays.asList(header,metadata),StandardCharsets.US_ASCII);
				Files.write(profile,Arrays.asList(wide ? DDLFamilyProfiles.HEADER32 : DDLFamilyProfiles.HEADER16,row),StandardCharsets.US_ASCII);
				String pins="\t"+Sha80.file(profile.toString())+"\t"+Sha80.file(summary.toString());
				for(String entry : Arrays.asList("library/profiles.tsv","alias/../profiles.tsv")){
					Files.write(list,Arrays.asList(entry+pins),StandardCharsets.US_ASCII);
					if(wide){
						DDLFamilySearch.Index idx=DDLFamilySearch.loadForSearch32(list,2,"nonempty",4,0,6,false,false,false);
						if(!Arrays.equals(idx.profileCopy32(0),new int[]{1,0})){throw new AssertionError(entry);}
					}else{
						DDLFamilySearch.StructuralInputs inputs=new DDLFamilySearch.StructuralInputs();
						DDLFamilySearch.Index idx=DDLFamilySearch.loadForAttributionStructural(list,2,ProteinKmerGeometry.exact(4),
							0,DDLFamilyProfiles.SKETCH_PLAIN,4,8,inputs);
						inputs.verify();
						if(!Arrays.equals(idx.profileCopy(0),new char[]{1,0})){throw new AssertionError(entry);}
					}
				}
			}
			System.out.println("DDL directory link checks passed");
		}finally{
			for(Path path : Arrays.asList(list,profile,summary,link,child,library,root)){Files.deleteIfExists(path);}
		}
	}
}
