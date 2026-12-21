package test.ddl;

import java.nio.charset.StandardCharsets;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

import ddl.DDLFamilyProfiles;
import ddl.DDLFamilySearch;
import fileIO.ReadWrite;
import fileIO.Sha80;
import shared.Shared;

/** Experimental profile exports must be readable through the family-header size boundary. */
public final class DDLFormatHeaderTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-format-header-");
		Path profile=dir.resolve("profiles.tsv"), summary=dir.resolve("summary.tsv"), list=dir.resolve("list.tsv");
		Path query=dir.resolve("query.fa"), valid=dir.resolve("valid"), invalid=dir.resolve("invalid");
		int threads=Shared.threads();
		boolean amino=Shared.AMINO_IN, pigz=ReadWrite.USE_PIGZ, unpigz=ReadWrite.USE_UNPIGZ;
		try{
			Files.write(summary,Arrays.asList("namespace\tk\tseed\texponent\tgeometry","demo\t4\t0\t6\texact4"),StandardCharsets.US_ASCII);
			Files.write(query,Arrays.asList(">query","ACDEFGHIK"),StandardCharsets.US_ASCII);
			char[] id=new char[4073];
			Arrays.fill(id,'x');
			String atLimit=new String(id);
			StringBuilder bins=new StringBuilder("1");
			for(int b=1;b<128;b++){bins.append(",0");}
			String fields="\t128\t1\t12\t9\tnonempty\t"+bins+"\t"+bins+"\t"+bins;
			for(boolean over : new boolean[]{false,true}){
				String name=over ? atLimit+"x" : atLimit;
				Files.write(profile,Arrays.asList(DDLFamilyProfiles.HEADER16,"demo\tshort"+fields,"demo\t"+name+fields),StandardCharsets.US_ASCII);
				Files.write(list,Arrays.asList("profiles.tsv\t"+Sha80.file(profile.toString())+"\t"+Sha80.file(summary.toString())),StandardCharsets.US_ASCII);
				Path out=over ? invalid : valid;
				try{
					DDLFamilySearch.main(new String[]{"profileslist="+list,"listsha80="+Sha80.file(list.toString()),"in="+query,
						"insha80="+Sha80.file(query.toString()),"out="+out,"buckets=128","k=4","mode=nonempty","formats=t","counts=t","indexed=f"});
					if(over){throw new AssertionError("Published an unreadable family header");}
				}catch(IllegalArgumentException e){
					if(!over || !e.getMessage().contains("4097 bytes")){throw e;}
				}
				for(String encoding : new String[]{"u16","a48-triplet","a48-stream16","a48"}){
					Path file=out.resolve("library_"+encoding+".bgz");
					if(over){
						if(Files.exists(file) || Files.exists(out.resolve("PASS"))){throw new AssertionError("Partial export");}
					}else{
						DDLFamilySearch.LoadedProfiles data=DDLFamilySearch.loadEncoded(file,2);
						if(!data.names[1].equals("demo:"+name) || data.rows[1][0]!=1 || data.counts[1][0]!=1){
							throw new AssertionError("Boundary row did not round-trip in "+encoding);
						}
					}
				}
			}
			System.out.println("DDL export header checks passed");
		}finally{
			Shared.setThreads(threads); Shared.AMINO_IN=amino;
			ReadWrite.USE_PIGZ=pigz; ReadWrite.USE_UNPIGZ=unpigz;
			for(Path out : Arrays.asList(valid,invalid)){
				if(Files.isDirectory(out)){
					try(DirectoryStream<Path> files=Files.newDirectoryStream(out)){for(Path file : files){Files.delete(file);}}
					Files.delete(out);
				}
			}
			for(Path path : Arrays.asList(query,list,profile,summary,dir)){Files.deleteIfExists(path);}
		}
	}
}
