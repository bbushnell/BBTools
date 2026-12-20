package gff;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;

import fileIO.FileFormat;

/** Common output checks and attribute encoding for the annotation format converters. */
final class GffConversion {

	private GffConversion(){}

	/** Rejects an existing output that names the input file, including links. */
	static void checkDistinct(FileFormat input, FileFormat output){
		if(input==null || output==null || !input.file() || !output.file()){return;}
		Path target=Paths.get(output.name());
		try{
			if(Files.exists(target) && Files.isSameFile(Paths.get(input.name()), target)){
				throw new IllegalArgumentException("Input and output refer to the same file: "+target);
			}
		}catch(IOException e){throw new UncheckedIOException("Could not compare input and output filenames", e);}
	}

	/** Escapes reserved GFF3 attribute characters in a single unencoded value. */
	static String escapeValue(String value){
		return value.replace("%", "%25").replace(";", "%3B").replace("=", "%3D")
				.replace("&", "%26").replace(",", "%2C").replace("\t", "%09")
				.replace("\r", "%0D").replace("\n", "%0A");
	}
}
