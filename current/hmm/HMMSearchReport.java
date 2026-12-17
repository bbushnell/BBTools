package hmm;

import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.HashMap;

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
 * Processes Hidden Markov Model (HMM) search output files.
 * Loads HMM search results, parses individual result lines, and builds
 * a comprehensive protein summary mapping for analysis.
 * Supports compressed input files and provides timing statistics.
 *
 * @author Brian Bushnell
 * @date April 9, 2020
 */
public class HMMSearchReport{
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Program entry point for HMM search report processing.
	 * Creates a timer, instantiates HMMSearchReport, processes the input,
	 * and handles output stream cleanup.
	 * @param args Command-line arguments for input file and options
	 */
	public static void main(String[] args){
		//Start a timer immediately upon code entrance.
		Timer t=new Timer();
		
		//Create an instance of this class
		HMMSearchReport x=new HMMSearchReport(args);
		
		//Run the object and close the print stream if it was redirected.
		try{x.process(t);}finally{Shared.closeStream(x.outstream);}
	}
	
	/**
	 * Constructs HMMSearchReport with command-line argument parsing.
	 * Handles preprocessing, argument parsing, file extension fixing,
	 * file existence verification, and input format setup.
	 * @param args Command-line arguments including input file path
	 */
	public HMMSearchReport(String[] args){
		//Preparse block for help, config files, and outstream
		PreParser pp=new PreParser(args, null, false);
		outstream=pp.outstream;
		try{
			final Parser parser=parse(pp.args);
			overwrite=parser.overwrite;
			append=parser.append;
			if(parser.in1==null){throw new IllegalArgumentException("At least one input file is required.");}
			//Add or remove .gz or .bz2 as needed
			String in=Tools.fixExtension(parser.in1.trim().replace('\\', '/'));
			ffin=FileFormat.testInput(in, FileFormat.TXT, null, true, true);
			ffout=FileFormat.testOutput(parser.out1, FileFormat.TXT, null, true, overwrite, append, false);
			checkFileExistence();
			checkStatics();
		}catch(RuntimeException | Error e){
			Shared.closeStream(outstream);
			throw e;
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------    Initialization Helpers    ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Parses command-line arguments using shared Parser framework.
	 * Handles verbose flag configuration and validates all parameters.
	 * Unknown parameters throw IllegalArgumentException.
	 *
	 * @param args Array of command-line arguments to parse
	 * @return Configured Parser instance with parsed settings
	 */
	private Parser parse(String[] args){
		
		Parser parser=new Parser();
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase(java.util.Locale.ROOT);
			String b=split.length>1 ? split[1] : null;
			if(b!=null && b.equalsIgnoreCase("null")){b=null;}

			if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
				ByteFile1.verbose=verbose;
				ByteFile2.verbose=verbose;
				ReadWrite.verbose=verbose;
			}else if(parser.parse(arg, a, b)){
				//do nothing
			}else{
				throw new IllegalArgumentException("Unknown parameter "+arg);
			}
		}
		
		return parser;
	}
	
	/** Ensures the input file can be read and the output file, if supplied, can be written.
	 * Rejects an output path that refers to the input file. */
	private void checkFileExistence(){
		final String in=ffin.name();
		if(!Tools.testInputFiles(false, true, in)){throw new IllegalArgumentException("Cannot read input file "+in);}
		if(ffout==null){return;}
		final String out=ffout.name();
		if(out.indexOf('|')>=0){throw new IllegalArgumentException("Output paths cannot contain '|': "+out);}
		if(Files.exists(Paths.get(out)) && Files.exists(Paths.get(in))){
			try{
				if(Files.isSameFile(Paths.get(in), Paths.get(out))){
					throw new IllegalArgumentException("Output refers to input file "+in);
				}
			}catch(java.io.IOException e){throw new IllegalArgumentException("Cannot check input file "+in, e);}
		}
		final String checked=Files.isRegularFile(Paths.get(out)) ? Paths.get(out).toAbsolutePath().toString() : out;
		if(!Tools.testOutputFiles(overwrite, append, false, checked)){
			throw new IllegalArgumentException("Cannot write output file "+out);
		}
	}
	
	/**
	 * Adjusts file-related static fields for optimal performance.
	 * Forces ByteFile2 mode when using more than 2 threads for
	 * improved input file reading performance.
	 */
	private static void checkStatics(){
		//Adjust the number of threads for input file reading
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
			ByteFile.FORCE_MODE_BF2=true;
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Reads all lines, builds the per-protein summary map, prints timing, and closes the stream. */
	void process(Timer t){
		
		ByteFile bf=ByteFile.makeByteFile(ffin);
		ByteStreamWriter bsw=null;
		try{
			bsw=makeBSW(ffout);
			processInner(bf, bsw);
		}finally{
			errorState|=bf.close();
			if(bsw!=null){errorState|=bsw.poisonAndWait();}
		}
		
		t.stop();
		
		outstream.println(Tools.timeLinesBytesProcessed(t, linesProcessed, bytesProcessed, 8));
		
//		outstream.println();
//		outstream.println("Valid Lines:       \t"+linesOut);
//		outstream.println("Invalid Lines:     \t"+(linesProcessed-linesOut));
		
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Skips blank and {@code #} comment lines. Adds every parsed line to the summary map.
	 * Emits one target, target length and model name per domain row, in input order. */
	private void processInner(ByteFile bf, ByteStreamWriter bsw){
		for(byte[] raw=bf.nextLine(); raw!=null; raw=bf.nextLine()){
			if(raw.length==0){continue;}
			linesProcessed++;
			bytesProcessed+=raw.length+1L;
			int start=0;
			while(start<raw.length && (raw[start]==' ' || raw[start]=='\t')){start++;}
			if(start==raw.length || raw[start]=='#'){continue;}
			HMMSearchLine line=new HMMSearchLine(raw);
			addToMap(line);
			if(bsw==null){outstream.println(line);}else{bsw.print(line.toText().nl());}
		}
	}
	
	/** Adds a parsed line to the ProteinSummary for its target name, creating one if absent. */
	private void addToMap(HMMSearchLine line){
		ProteinSummary ps=map.get(line.name);
		if(ps==null){
			ps=new ProteinSummary(line.name);
			map.put(line.name, ps);
		}
		ps.add(line);
	}
	
	/** Creates and starts a ByteStreamWriter for ff, or returns null if ff is null. */
	private static ByteStreamWriter makeBSW(FileFormat ff){
		if(ff==null){return null;}
		ByteStreamWriter bsw=new ByteStreamWriter(ff);
		bsw.start();
		return bsw;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/
	
	public HashMap<String, ProteinSummary> map=new HashMap<String, ProteinSummary>();
	
	/*--------------------------------------------------------------*/
	
	private long linesProcessed=0;
	private long bytesProcessed=0;
//	private long linesOut=0;
//	private long bytesOut=0;
	
	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	private final FileFormat ffin;
	private final FileFormat ffout;
	
	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	private PrintStream outstream=System.err;
	public static boolean verbose=false;
	public boolean errorState=false;
	private boolean overwrite=true;
	private boolean append=false;
	
}
