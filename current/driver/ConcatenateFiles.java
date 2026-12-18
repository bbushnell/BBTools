package driver;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.PrintWriter;
import java.io.UncheckedIOException;
import java.util.ArrayList;
import java.util.Arrays;

import fileIO.ReadWrite;
import shared.Timer;

/**
 * Utility for concatenating multiple files into a single output file.
 * Supports both directory-based concatenation and pattern-based sequence file merging.
 * Provides binary file copying for general use and specialized FASTA processing.
 * @author Brian Bushnell
 */
public class ConcatenateFiles {
	
	/**
	 * Program entry point for file concatenation operations.
	 * Routes to directory concatenation if input path is a directory,
	 * otherwise performs pattern-based concatenation for sequence files.
	 *
	 * @param args Command-line arguments where args[0] is input path/pattern
	 * and args[1] is optional output path
	 */
	public static void main(String[] args){
		
		if(args.length==0){throw new IllegalArgumentException("Usage: ConcatenateFiles <input> [output]");}
		Timer t=new Timer();
		final String in=args[0];
		final String out=(args.length>1 ? args[1] : null);
		if(new File(in).isDirectory()){
			try {
				concatenateDirectory(in, out);
			} catch (IOException e) {
				throw new UncheckedIOException("Could not concatenate "+in, e);
			}
		}else{
			concatenatePattern(in, out);
		}
		t.stop();
		System.err.println(t);
		
	}
	
	/**
	 * Concatenates chromosome-specific sequence files using a numbered pattern.
	 * Replaces '#' placeholder in basename with chromosome numbers 1-25.
	 * Outputs FASTA format with chromosome headers, filtering out existing headers.
	 * Note: Contains human-specific logic as indicated by assertion.
	 *
	 * @param basename File pattern with '#' placeholder for chromosome number
	 * @param out Output filename, or null to auto-generate by replacing '#' with 'ALL'
	 */
	public static void concatenatePattern(final String basename, final String out){
		//n [ConcatenateFiles note] concatenatePattern is HARD-DISABLED under -ea by this assert(false) (hardcoded chrom 1-25,
		//n human-specific). main() routes here for any NON-directory `in` → so `ConcatenateFiles <file>` AssertionErrors with -ea;
		//n runs the human-specific path only with -da.
		assert(false) : "This is human-specific.";
		String outname=(out==null ? basename.replace("#", "ALL") : out);
		ArrayList<String> inputs=new ArrayList<String>(25);
		for(int chrom=1; chrom<26; chrom++){
			inputs.add(basename.replace("#", ""+chrom));
		}
		try{
			ConcatenationOutput.write(inputs, outname, true, false, true, stream -> {
				PrintWriter writer=new PrintWriter(stream);
				for(int i=0; i<inputs.size(); i++){
					writer.println(">chr"+(i+1));
					ConcatenationOutput.readLines(inputs.get(i), line -> {
						char c=line.charAt(0);
						if(c!='>' && c!=';'){writer.println(line);}
					});
					System.err.print(".");
				}
				if(writer.checkError()){throw new IOException("Error writing output: "+outname);}
			});
		}catch(IOException e){
			throw new UncheckedIOException("Could not concatenate "+basename, e);
		}
	}
	
	/**
	 * Concatenates all files in a directory using binary copying.
	 * Reads directory contents, sorts files alphabetically, and copies each file's
	 * content to the output stream using a 32KB buffer for efficiency.
	 * Skips the output file itself if it exists in the same directory.
	 *
	 * @param in Input directory path containing files to concatenate
	 * @param out Output file path, or null/"stdout" for standard output
	 * @throws IOException If directory cannot be read or file I/O operations fail
	 */
	public static void concatenateDirectory(final String in, String out) throws IOException{
		String outname=(out==null ? "stdout" : out);
		
		final byte[] buf=new byte[32768];
		
		final File dir=new File(in);
		final File[] files=dir.listFiles();
		if(files==null){throw new IOException("Could not list input directory: "+in);}
		Arrays.sort(files);
		
		ArrayList<String> inputs=new ArrayList<String>(files.length);
		for(File f : files){
			if(f.isFile() && !ConcatenationOutput.isOutputEntry(f, outname)){
				inputs.add(f.getAbsolutePath());
			}
		}
		ConcatenationOutput.write(inputs, outname, true, false, true, os -> {
			for(String fname : inputs){
				System.err.println("Processing "+fname);
				try(InputStream is=ReadWrite.getInputStream(fname, false, false, true)){
					for(int lim=is.read(buf); lim>=0; lim=is.read(buf)){
						os.write(buf, 0, lim);
					}
				}
				System.err.print(".");
			}
		});
	}
	
	
}
