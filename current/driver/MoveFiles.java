package driver;

import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;

import shared.Tools;


/**
 * Utility for organizing files by chromosome number into subdirectories.
 * Copies files matching chromosome patterns (chr1-chr22) into corresponding
 * subdirectories, preserving the sources and any existing destination files.
 * @author Brian Bushnell
 */
public class MoveFiles {
	
	
	/**
	 * Main entry point for file organization by chromosome.
	 * Takes a root directory path as argument, scans for files matching chromosome
	 * patterns (chr1-chr22), creates subdirectories for each chromosome, and copies
	 * matching files into appropriate subdirectories.
	 * @param args Command line arguments where args[0] is the root directory path
	 */
	public static void main(String[] args){
		
		if(args.length==0){throw new IllegalArgumentException("A root directory is required.");}
		String root=args[0].replace('\\', '/');
		
		File dir=new File(root);
		File[] files=dir.listFiles();
		if(files==null){throw new IllegalArgumentException("Could not list root directory: "+root);}
		// Match the last digit run so chr1 and chr11 are handled separately.
		for(int chrom=1; chrom<=22; chrom++){
			
			String key="chr"+chrom;
			
			File dest=new File(root+"/"+key);
			try{Files.createDirectories(dest.toPath());}
			catch(IOException e){throw new UncheckedIOException("Could not prepare copy destination: "+dest, e);}
			
			for(File f : files){
				String name=f.getName();
				if(name.contains("/")){
					name=name.substring(name.lastIndexOf("/")+1);
				}
				final String name2=name;
				
				if(name.contains(".")){
					name=name.substring(0,name.lastIndexOf("."));
				}
				
				while(name.length()>1 && !Tools.isDigit(name.charAt(name.length()-1))){
					name=name.substring(0, name.length()-1);
				}
				name=name.toLowerCase();
				
				if(f.isFile() && name.endsWith("chr"+chrom)){
					copyFile(f.toPath(), dest.toPath().resolve(name2));
				}
			}
		}
		
	}

	
	/**
	 * Copies a complete file into place without replacing an occupied destination.
	 * @param src Source file to preserve
	 * @param dst Destination path
	 */
	private static void copyFile(Path src, Path dst){
		try{
			if(Files.exists(dst, LinkOption.NOFOLLOW_LINKS)){throw new FileAlreadyExistsException(dst.toString());}
			Path temp=Files.createTempFile(dst.getParent(), ".copy-", ".tmp");
			try{
				Files.copy(src, temp, StandardCopyOption.REPLACE_EXISTING);
				Files.move(temp, dst);
			}finally{
				Files.deleteIfExists(temp);
			}
		}catch(IOException e){
			throw new UncheckedIOException("Could not copy "+src+" to "+dst, e);
		}
	}
	
	
}
