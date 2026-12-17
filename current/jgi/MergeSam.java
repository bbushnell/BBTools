package jgi;

import java.io.File;
import java.io.PrintStream;
import java.util.ArrayList;

import fileIO.ByteFile;
import fileIO.ByteFile1;
import fileIO.ByteFile2;
import fileIO.ByteStreamWriter;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.ConcurrentGenericReadInputStream;
import stream.FastaReadInputStream;

/**
 * Merges multiple SAM files while filtering out invalid entries.
 * Copies nonempty lines from each input sequentially.
 *
 * Header handling is one global state across the run. Lines beginning with '@' are written
 * to the main output only until the first non-header line is processed from any input;
 * later headers are suppressed from the main output and written to invalid= when that
 * stream is configured. Non-header lines are written unchanged, and empty lines are ignored.
 *
 * @author Brian Bushnell
 * @date March 8, 2017
 */
public class MergeSam{

	/**
	 * Command-line entry point; on the normal path, closes a redirected status
	 * stream after constructing and running one timed merge.
	 * @param args Command line arguments
	 */
	public static void main(String[] args){
		Timer t=new Timer();
		MergeSam x=new MergeSam(args);
		x.process(t);

		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Parses command-line arguments and creates the input, main-output, and optional invalid-output format descriptors.
	 * Accepts repeated in= flags; existing positional files when the legacy split leaves {@code b==null}
	 * and the whole argument exists as a file; out=; invalid=; lines=; verbose=; and standard
	 * Parser flags such as ow=. When legacy splitting yields a value, {@code in=},
	 * {@code out=}, and {@code invalid=} retain the full suffix after the first equals sign;
	 * missing-value spellings keep legacy handling.
	 * Requires at least one input entry, then compares normalized descriptor names
	 * case-insensitively for real-file primary/invalid/input collisions.
	 * Non-file descriptors are ignored; inputs are compared only with outputs, so repeated inputs are allowed.
	 * {@code lines<=0} is treated as unlimited.
	 * @param args Command-line arguments
	 */
	public MergeSam(String[] args){

		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}

		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());

		Parser parser=new Parser();
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=arg.split("=");
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			String fullValue=(split.length>1 ? arg.substring(arg.indexOf('=')+1) : b);

			if(a.equals("invalid")){
				outInvalid=fullValue;
			}else if(a.equals("lines")){
				maxLines=Long.parseLong(b);
				if(maxLines<0){maxLines=Long.MAX_VALUE;}
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
				ByteFile1.verbose=verbose;
				ByteFile2.verbose=verbose;
				stream.FastaReadInputStream.verbose=verbose;
				ConcurrentGenericReadInputStream.verbose=verbose;
				stream.FastqReadInputStream.verbose=verbose;
				ReadWrite.verbose=verbose;
			}else if(a.equals("in")){
				in.add(fullValue);
			}else if(a.equals("out")){
				// Preserve old positional/no-value handling while retaining full named output suffixes.
				out=(split.length>1 ? arg.substring(arg.indexOf('=')+1) : b);
			}else if(b==null && new File(arg).exists()){
				in.add(arg);
			}else if(parser.parse(arg, a, b)){//Parse standard flags in the parser
				//do nothing
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
				//				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}

		{//Process parser fields
			overwrite=parser.overwrite;
			append=parser.append;
		}

		assert(FastaReadInputStream.settingsOK());

		if(in==null || in.isEmpty()){throw new RuntimeException("Error - at least one input file is required.");}

		if(out!=null && out.equalsIgnoreCase("null")){out=null;}

		if(!Tools.testOutputFiles(overwrite, append, false, out)){
			outstream.println((out==null)+", "+out);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output files "+out+"\n");
		}

		ffout=FileFormat.testOutput(out, FileFormat.SAM, null, true, overwrite, append, false);
		ffoutInvalid=FileFormat.testOutput(outInvalid, FileFormat.SAM, null, true, overwrite, append, false);
		ffin=FileFormat.testInputList(in, FileFormat.SAM, null, true, true);
		checkFileCollisions(ffout, ffoutInvalid, ffin);
	}

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Reads each input sequentially and writes each nonempty line according to the global header state.
	 * A line starting with '@' is valid only before any non-header line has been processed; the first
	 * non-header line turns header mode off for the rest of the run, including later files. Suppressed
	 * headers count as processed invalid lines and, when invalid= is set, are copied there.
	 * A positive lines= limit stops processing lines once linesProcessed reaches the limit; later
	 * inputs are still opened, queried for their first line, and closed. On the normal
	 * processing path, closes all readers and writers, then throws if any close reported an error.
	 * @param t Timer for reporting elapsed time and processed byte/line counts
	 */
	void process(Timer t){

		ByteStreamWriter bsw=null;
		if(ffout!=null){
			bsw=new ByteStreamWriter(ffout);
			bsw.start();
		}

		ByteStreamWriter bswInvalid=null;
		if(ffoutInvalid!=null){
			bswInvalid=new ByteStreamWriter(ffoutInvalid);
			bswInvalid.start();
		}

		boolean headerMode=true;
		for(int fnum=0; fnum<ffin.length; fnum++){

			ByteFile bf=ByteFile.makeByteFile(ffin[fnum]);

			byte[] line=bf.nextLine();

			while(line!=null){
				if(line.length>0){
					if(maxLines>0 && linesProcessed>=maxLines){break;}
					linesProcessed++;
					bytesProcessed+=line.length;

					boolean valid=true;
					if(line[0]=='@'){valid=headerMode;}else{headerMode=false;}

					if(valid){
						linesValid++;
						if(bsw!=null){
							bsw.println(line);
						}
					}else{
						if(bswInvalid!=null){
							bswInvalid.println(line);
						}
					}
				}
				line=bf.nextLine();
			}

			errorState|=bf.close();
		}

		if(bsw!=null){errorState|=bsw.poisonAndWait();}
		if(bswInvalid!=null){errorState|=bswInvalid.poisonAndWait();}

		t.stop();
		outstream.println(Tools.timeLinesBytesProcessed(t, linesProcessed, bytesProcessed, 8));

		outstream.println();
		outstream.println("Valid Lines:       \t"+linesValid);
		outstream.println("Invalid Lines:     \t"+(linesProcessed-linesValid));

		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Rejects real-file output/output and output/input collisions; input/input pairs are not compared. */
	private static void checkFileCollisions(final FileFormat ffout, final FileFormat ffoutInvalid, final FileFormat[] ffin){
		assert(ffin!=null && ffin.length>0) :
			"MergeSam rejects empty input lists and FileFormat.testInputList preserves their size; observed count="+
			(ffin==null ? -1 : ffin.length);
		final String primary=fileName(ffout);
		final String invalid=fileName(ffoutInvalid);
		if(primary!=null && invalid!=null && primary.equalsIgnoreCase(invalid)){
			throw new RuntimeException("Primary output collides with invalid output: "+primary);
		}
		for(final FileFormat ff : ffin){
			final String input=fileName(ff);
			if(input!=null){
				if(primary!=null && primary.equalsIgnoreCase(input)){
					throw new RuntimeException("Primary output collides with input file: "+primary);
				}
				if(invalid!=null && invalid.equalsIgnoreCase(input)){
					throw new RuntimeException("Invalid output collides with input file: "+invalid);
				}
			}
		}
	}

	/** Returns the normalized FileFormat name only for real files. */
	private static String fileName(final FileFormat ff){
		return ff==null || !ff.file() ? null : ff.name();
	}

	/*--------------------------------------------------------------*/
	/*----------------           Fields             ----------------*/
	/*--------------------------------------------------------------*/

	private ArrayList<String> in=new ArrayList<String>();
	private String out="stdout.sam";
	private String outInvalid=null;

	private long linesProcessed=0;
	private long linesValid=0;
	private long bytesProcessed=0;

	private long maxLines=Long.MAX_VALUE;

	private final FileFormat[] ffin;
	private final FileFormat ffout;
	private final FileFormat ffoutInvalid;

	private PrintStream outstream=System.err;
	public static boolean verbose=false;
	public boolean errorState=false;
	private boolean overwrite=true;
	private boolean append=false;

}
