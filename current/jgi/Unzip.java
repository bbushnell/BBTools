package jgi;

import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;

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

/**
 * Decompresses compressed files using BBTools infrastructure.
 * Supports gzip and bzip2 compressed files with streaming decompression.
 * Streams bytes from one input to one output using BBTools I/O handlers.
 * Input decompression and output compression depend on filename extensions and codec settings.
 * The copy loop handles byte chunks without parsing sequence records.
 *
 * @author Brian Bushnell
 * @date May 9, 2016
 */
public class Unzip{
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Entry point for copying one input to one output through BBTools I/O handlers.
	 * Creates an Unzip instance, processes the input and output streams, and closes
	 * a redirected status stream after processing returns normally.
	 * @param args Command-line arguments including input and output file paths
	 */
	public static void main(String[] args){
		//Start a timer immediately upon code entrance.
		Timer t=new Timer();

		//Create an instance of this class
		Unzip x=new Unzip(args);

		//Run the object
		x.process(t);

		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}

	/**
	 * Parses arguments, validates file paths, and initializes file formats.
	 * Normalizes the input filename and configures compression, shared input settings,
	 * and diagnostic output. The processing method opens the data streams.
	 * The invalid= path stored during parsing is later converted to FileFormat
	 * metadata but is not opened by this class.
	 * @param args command line arguments for this invocation
	 */
	public Unzip(String[] args){
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, /*getClass()*/null, false);
			args=pp.args;
			outstream=pp.outstream;
		}

		//Set shared static variables prior to parsing
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());

		{//Parse the arguments
			final Parser parser=parse(args);
			overwrite=parser.overwrite;
			append=parser.append;

			in1=parser.in1;

			out1=parser.out1;
		}

		fixExtensions(); //Add or remove .gz or .bz2 as needed
		if(out1==null){throw new RuntimeException("Error - at least one output file is required.");}
		checkFileExistence(); //Ensure files can be read and written
		checkStatics(); //Adjust file-related static fields as needed for this program

		ffout1=FileFormat.testOutput(out1, FileFormat.TXT, null, true, overwrite, append, false);
		ffoutInvalid=FileFormat.testOutput(outInvalid, FileFormat.TXT, null, true, overwrite, append, false);
		ffin1=FileFormat.testInput(in1, FileFormat.TXT, null, true, true);
	}

	/*--------------------------------------------------------------*/
	/*----------------    Initialization Helpers    ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Parses command-line arguments for byte-stream copying and codec selection.
	 * Splits key/value arguments at the first equals sign and handles them locally
	 * or delegates to the shared Parser.
	 * Local options are invalid=, which stores the invalid-output path;
	 * lines=, which updates maxLines without affecting the copy loop; and verbose=,
	 * which is mirrored to related file-I/O diagnostics during parsing.
	 * @param args command line argument strings
	 * @return Configured Parser object with parsed settings for common file and overwrite/append options
	 */
	private Parser parse(String[] args){
		Parser parser=new Parser();
		parser.overwrite=true;
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			if(b!=null && b.equalsIgnoreCase("null")){b=null;}

			if(a.equals("invalid")){
				outInvalid=b;
			}else if(a.equals("lines")){
				maxLines=Long.parseLong(b);
				if(maxLines<0){maxLines=Long.MAX_VALUE;}
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
				ByteFile1.verbose=verbose;
				ByteFile2.verbose=verbose;
				ReadWrite.verbose=verbose;
			}else if(parser.parse(arg, a, b)){
				//do nothing
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
				//				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}

		return parser;
	}

	/**
	 * Adjusts file extensions for compressed formats.
	 * Automatically detects and handles .gz and .bz2 extensions.
	 * Validates that at least one input file is specified.
	 */
	private void fixExtensions(){
		in1=Tools.fixExtension(in1);
		if(in1==null){throw new RuntimeException("Error - at least one input file is required.");}
	}

	/**
	 * Validates input and output file accessibility.
	 * Ensures input files exist and are readable, output files can be written.
	 * Checks for duplicate file specifications in arguments.
	 */
	private void checkFileExistence(){
		//Ensure output files can be written
		if(!Tools.testOutputFiles(overwrite, append, false, out1)){
			outstream.println((out1==null)+", "+out1);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output file "+out1+"\n");
		}

		//Ensure input files can be read
		if(!Tools.testInputFiles(false, true, in1)){throw new RuntimeException("\nCan't read some input files.\n");}

		//Ensure that no file was specified multiple times
		if(!Tools.testForDuplicateFiles(true, in1, out1)){throw new RuntimeException("\nSome file names were specified multiple times.\n");}
	}

	/**
	 * Configures static file handling parameters.
	 * Optimizes ByteFile mode selection based on available thread count.
	 * Forces BF2 mode for multi-threaded operations when appropriate.
	 */
	private static void checkStatics(){
		//Adjust the number of threads for input file reading
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){ByteFile.FORCE_MODE_BF2=true;}

//		if(!ByteFile.FORCE_MODE_BF2){
//			ByteFile.FORCE_MODE_BF2=false;
//			ByteFile.FORCE_MODE_BF1=true;
//		}
	}

	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Opens the configured input stream and output writer, then copies bytes. After
	 * processInner returns, normal cleanup closes the stream and calls poisonAndWait
	 * to request writer shutdown and await its normal path. Retained read, close, or
	 * writer errors are then thrown as a RuntimeException; unchecked exceptions
	 * during copying or cleanup can bypass remaining cleanup.
	 * @param t timer started at program entry
	 */
	void process(Timer t){
		InputStream is=ReadWrite.getInputStream(ffin1.name(), false, true);
		ByteStreamWriter bsw=makeBSW(ffout1);

//		assert(false) : "Header goes here.";
		if(bsw!=null){
//			assert(false) : "Header goes here.";
		}

		processInner(is, bsw);

		try{is.close();}catch(IOException e){
			errorState=true;
			e.printStackTrace();
		}
		if(bsw!=null){errorState|=bsw.poisonAndWait();}

		t.stop();

		if(showSpeed){
			outstream.println(Tools.timeLinesBytesProcessed(t, 1, bytesProcessed, 8));

			outstream.println();
			outstream.println("Bytes Processed:   \t"+bytesProcessed);
		}

		if(errorState){throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");}
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Reads positive-length chunks until the input returns zero or EOF, or until an
	 * IOException is caught. Each positive input read length is added to
	 * bytesProcessed before print is called for that buffer.
	 * @param is input stream to read
	 * @param bsw output writer used for each positive-length chunk
	 */
	private void processInner(InputStream is, ByteStreamWriter bsw){
		final byte[] buffer=new byte[65536<<2];

		int len=0;
		try{len=is.read(buffer);}catch(IOException e){
			errorState=true;
			e.printStackTrace();
		}
		while(len>0){
			bytesProcessed+=len;
			bsw.print(buffer, len);
			len=0;
			try{len=is.read(buffer);}catch(IOException e){
				errorState=true;
				e.printStackTrace();
			}
		}
	}

	/**
	 * Starts a ByteStreamWriter for non-null output metadata.
	 * @param ff output metadata for the writer, or null for no writer
	 * @return a started writer, or null when {@code ff} is null
	 */
	private static ByteStreamWriter makeBSW(FileFormat ff){
		if(ff==null){return null;}
		ByteStreamWriter bsw=new ByteStreamWriter(ff);
		bsw.start();
		return bsw;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Primary input path parsed from common in= handling. */
	private String in1=null;
	/** Primary output path parsed from common out= handling. */
	private String out1=null;
	/** Parsed invalid= path; metadata is constructed but no writer is opened for it. */
	private String outInvalid=null;

	/*--------------------------------------------------------------*/

	/** Sum of positive input read lengths added before print is called for each buffer. */
	private long bytesProcessed=0;

	/** Parsed lines= limit; currently not read by the copy loop. */
	private long maxLines=Long.MAX_VALUE;

	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Input FileFormat metadata used to open the input stream. */
	private final FileFormat ffin1;
	/** Output FileFormat metadata used to start the primary writer. */
	private final FileFormat ffout1;
	/** Invalid-output FileFormat metadata constructed from invalid= but never opened. */
	private final FileFormat ffoutInvalid;

	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/

	/** Status and diagnostic stream, possibly redirected by PreParser. */
	private PrintStream outstream=System.err;
	/** Stores parsed verbose= value mirrored to ByteFile1, ByteFile2, and ReadWrite. */
	public static boolean verbose=false;
	/** Set when close or read errors are caught or the writer reports an error. */
	public boolean errorState=false;
	/** Guards throughput reporting; no local parser branch sets it. */
	public boolean showSpeed=false;
	/** Whether output files may be overwritten. */
	private boolean overwrite=true;
	/** Whether output files may be appended. */
	private boolean append=false;
}
