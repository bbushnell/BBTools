package driver;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;

import fileIO.ByteFile;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.LineParser1;
import parse.Parse;
import shared.Shared;
import shared.Tools;
import stream.SamLine;

/**
 * Selects reads from SAM files containing specific CIGAR operations above a minimum length.
 * Filters reads based on match, substitution, deletion, insertion, or clipping operations.
 * Processes SAM format input and outputs matching reads in SAM format.
 *
 * @author Brian Bushnell
 * @date Jun 21, 2013
 */
public final class SelectReads {
	
	public static void main(String[] args) throws IOException{
		if(args.length<2){throw new IllegalArgumentException("Need 2 file names: <input> <output>");}
		
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());
		
		
		int minlen=1;
		long reads=Long.MAX_VALUE;
		char symbol='D';
		if(args.length>2){
			if(args[2].isEmpty()){throw new IllegalArgumentException("Expected a CIGAR operation");}
			symbol=args[2].charAt(0);
		}
		if(args.length>3){minlen=Integer.parseInt(args[3]);}
		if(args.length>4){reads=Parse.parseKMG(args[4]);}
		
		final int index=cigarIndex(Tools.toUpperCase(symbol));
		final FileFormat output=FileFormat.testOutput(args[1], FileFormat.TEXT, null, true, true, false, false);
		final Path destination=(output.stdio() || output.devnull()) ? null : Paths.get(output.name());
		if(destination!=null && !Tools.isSpecialInputName(args[0])){
			final Path input=Paths.get(args[0]);
			if(input.toAbsolutePath().equals(destination.toAbsolutePath())
					|| (Files.exists(input) && Files.exists(destination) && Files.isSameFile(input, destination))){
				throw new IllegalArgumentException("Input and output must be different files: "+destination);
			}
		}
		final ByteFile tf=ByteFile.makeByteFile(args[0], true);
		final LineParser1 lp=new LineParser1('\t');
		final ByteStreamWriter tsw;
		try{
			// Atomically reserve a new file before the writer opens it.
			if(destination!=null){Files.createFile(destination);}
			tsw=new ByteStreamWriter(output);
		}catch(IOException | RuntimeException e){
			tf.close();
			throw e;
		}
		tsw.start();
		final boolean error;
		try{
			for(byte[] line=tf.nextLine(); line!=null; line=tf.nextLine()){
				if(line[0]=='@'){
					tsw.println(line);
				}else{
					if((reads=reads-1)<0){break;}
					SamLine sl=new SamLine(lp.set(line));
					if(testLine(sl, minlen, index)){tsw.println(line);}
				}
			}
		}finally{
			error=tf.close()|tsw.poisonAndWait();
		}
		if(error){throw new IOException("Error selecting reads from "+args[0]+" into "+args[1]);}
	}

	/** Maps each CIGAR selector directly to its maximum-length statistic. */
	private static int cigarIndex(char symbol){
		switch(symbol){
			case 'M': case '=': return 0;
			case 'X': return 1;
			case 'D': case 'N': return 2;
			case 'I': return 3;
			case 'C': case 'S': case 'H': case 'P': return 4;
			default: throw new IllegalArgumentException("Unknown CIGAR operation: "+symbol);
		}
	}
	
	
	private static boolean testLine(SamLine sl, int minlen, int index){
		assert(sl!=null);
		if(!sl.mapped() || sl.cigar==null){return false;}
		int[] msdic=sl.cigarToMdsiMax(sl.cigar);
		return (msdic!=null && msdic[index]>=minlen);
	}
	
}
