package test.ddl;

import java.io.ByteArrayOutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.zip.GZIPOutputStream;

import ddl.ProteinKmerFrequency;
import fileIO.ReadWrite;
import shared.Shared;

/** Distinguishes an incomplete gzip trailer from the wrong number of FASTA records. */
public final class ProteinKmerFrequencyInputTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("protein-census-input-"), out=dir.resolve("out");
		Path plain=dir.resolve("reads.faa"), damaged=dir.resolve("reads.faa.gz");
		int threads=Shared.threads(), zipThreads=ReadWrite.MAX_ZIP_THREADS(), level=ReadWrite.ZIPLEVEL;
		boolean setZip=ReadWrite.SET_ZIP_THREADS, amino=Shared.AMINO_IN, pigz=ReadWrite.USE_PIGZ;
		boolean unpigz=ReadWrite.USE_UNPIGZ, forceBgzip=ReadWrite.FORCE_BGZIP, bgzip=ReadWrite.USE_BGZIP;
		try{
			byte[] fasta=">one\nAAAAAA\n>two\nCCCCCC\n".getBytes(StandardCharsets.US_ASCII);
			Files.write(plain,fasta);
			ByteArrayOutputStream bytes=new ByteArrayOutputStream();
			try(GZIPOutputStream gzip=new GZIPOutputStream(bytes)){gzip.write(fasta);}
			Files.write(damaged,Arrays.copyOf(bytes.toByteArray(),bytes.size()-5));
			reject(damaged,out,2,"Error reading protein input: "+damaged);
			reject(plain,out,3,"Expected 3 protein records in "+plain+"; read 2");
			reject(plain,out,1,"Expected 1 protein records in "+plain+"; encountered record 2");
			System.out.println("Protein census input diagnostics passed");
		}finally{
			Shared.setThreads(threads); Shared.AMINO_IN=amino;
			ReadWrite.setZipThreads(zipThreads); ReadWrite.SET_ZIP_THREADS=setZip; ReadWrite.ZIPLEVEL=level;
			ReadWrite.USE_PIGZ=pigz; ReadWrite.USE_UNPIGZ=unpigz;
			ReadWrite.FORCE_BGZIP=forceBgzip; ReadWrite.USE_BGZIP=bgzip;
			if(Files.isDirectory(out)){
				try(java.nio.file.DirectoryStream<Path> files=Files.newDirectoryStream(out)){
					for(Path path : files){Files.delete(path);}
				}
				Files.delete(out);
			}
			for(Path path : Arrays.asList(damaged,plain,dir)){Files.deleteIfExists(path);}
		}
	}
	private static void reject(Path input, Path out, int expected, String message) throws Exception{
		try{
			ProteinKmerFrequency.main(new String[]{"in="+input,"out="+out,"expected="+expected,
				"k=5","minaa=1","maxaa=20","population=real","insha80=unmeasured","top=2"});
			throw new AssertionError("Accepted "+input+" with expected="+expected);
		}catch(IllegalArgumentException e){
			if(!message.equals(e.getMessage())){throw new AssertionError("Wrong diagnostic for "+input,e);}
		}
		if(Files.exists(out)){throw new AssertionError("Rejected input created a census directory");}
	}
}
