package bin;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.ArrayList;

import dna.Data;
import fileIO.FileFormat;
import fileIO.ReadWrite;

/** Verifies output file identity before either contig renamer starts processing. */
final class RenamerPaths {

	RenamerPaths(String tool_, boolean allowExisting_){
		tool=tool_;
		allowExisting=allowExisting_;
	}

	void addInput(String input){
		if(input==null){return;}
		String name=input.trim().replace('\\', '/');
		File file=new File(name);
		protectedPaths.add(file);
		if(!file.exists() && name.indexOf('/')<0 && !FileFormat.isStdin(name)){
			// ReadWrite can fall back to a bare filename beneath the class root.
			protectedPaths.add(new File(Data.ROOT_CURRENT+"/"+name));
		}
	}

	void checkOutput(String output, boolean forceBam){
		if(output==null){return;}
		String name=output.trim().replace('\\', '/');
		if(name.equals("/dev/null")){return;}
		String stream=null;
		if(name.equals("stdout") || name.startsWith("stdout.")){stream="stdout";}
		else if(name.equals("stderr") || name.startsWith("stderr.")){stream="stderr";}
		if(stream!=null){
			if(stream.equals(firstStream)){
				throw new IllegalArgumentException("Both "+tool+" outputs select "+stream+".");
			}
			firstStream=stream;
			// Plain writers borrow the stream. Some compression backends open the literal path.
			if(!ReadWrite.isCompressed(name) && !forceBam && !FileFormat.isBamFile(name)){return;}
		}
		File literal=new File(name);
		// Raw output translates bars; some compressor backends use the literal filename.
		File raw=new File(name.replace('|', '_'));
		try{
			checkFile(literal);
			if(!raw.equals(literal)){checkFile(raw);}
		}catch(IOException e){
			throw new IllegalArgumentException("Cannot verify "+tool+" output "+name, e);
		}
		protectedPaths.add(literal);
		if(!raw.equals(literal)){protectedPaths.add(raw);}
	}

	private void checkFile(File destination) throws IOException{
		boolean exists=destination.exists();
		if(!exists && Files.isSymbolicLink(destination.toPath())){
			throw new IllegalArgumentException("Output is a dangling symbolic link: "+destination);
		}
		File canonical=destination.getCanonicalFile();
		for(File other : protectedPaths){
			if(canonical.equals(other.getCanonicalFile()) ||
					(exists && other.exists() && Files.isSameFile(destination.toPath(), other.toPath()))){
				throw new IllegalArgumentException(tool+" output "+destination+" overlaps "+other);
			}
		}
		if(exists && (!allowExisting || destination.isDirectory())){
			throw new IllegalArgumentException("Cannot write "+tool+" output "+destination+
					(destination.isDirectory() ? ": destination is a directory." : " with overwrite=f."));
		}
	}

	private final String tool;
	private final boolean allowExisting;
	private final ArrayList<File> protectedPaths=new ArrayList<File>();
	private String firstStream;
}
