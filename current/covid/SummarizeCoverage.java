package covid;

import java.io.File;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.LinkedHashSet;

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
import structures.ByteBuilder;

/**
 * Processes base coverage files and generates summary statistics.
 * Reads coverage depth files and outputs statistics including average coverage
 * and percentage of bases at various coverage thresholds (1x, 2x, 3x, etc.).
 *
 * @author Brian Bushnell
 * @date April 5, 2020
 */
public class SummarizeCoverage{
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Program entry point.
	 * @param args Command line arguments */
	public static void main(String[] args){
		//Start a timer immediately upon code entrance.
		Timer t=new Timer();
		
		//Create an instance of this class
		SummarizeCoverage x=new SummarizeCoverage(args);
		
		//Run the object and close the print stream if it was redirected.
		try{x.process(t);}finally{Shared.closeStream(x.outstream);}
	}
	
	/**
	 * Constructor that parses command line arguments and initializes the program.
	 * Sets up input/output files, configures threading, and validates file access.
	 * @param args Command line arguments
	 */
	public SummarizeCoverage(String[] args){
		//Preparse block for help, config files, and outstream
		PreParser pp=new PreParser(args, null, false);
		outstream=pp.outstream;
		try{
			ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
			ReadWrite.setZipThreads(Shared.threads());
			final Parser parser=parse(pp.args);
			overwrite=parser.overwrite;
			append=parser.append;
			ffout1=FileFormat.testOutput(parser.out1, FileFormat.TXT, null, true, overwrite, append, false);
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
	 * Parses command line arguments and configures program parameters.
	 * Supports parameters for maximum lines, reference length, verbosity,
	 * and input file specification.
	 *
	 * @param args Command line arguments to parse
	 * @return Configured Parser object with parsed settings
	 */
	private Parser parse(String[] args){
		
		Parser parser=new Parser();
		parser.out1="stdout.txt";
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase(java.util.Locale.ROOT);
			String b=split.length>1 ? split[1] : null;
			if(b!=null && b.equalsIgnoreCase("null")){b=null;}

			if(a.equals("lines")){
				maxLines=Long.parseLong(b);
				if(maxLines<0){maxLines=Long.MAX_VALUE;}
			}else if(a.equals("refbases") || a.equals("refsize") || a.equals("reflen")){
				refLen=Long.parseLong(b);
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
				ByteFile1.verbose=verbose;
				ByteFile2.verbose=verbose;
				ReadWrite.verbose=verbose;
			}else if(parser.parse(arg, a, b)){
				if(parser.in1!=null){
					in.add(parser.in1.trim().replace('\\', '/'));
					parser.in1=null;
				}
			}else{
				String input=arg.trim().replace('\\', '/');
				if(!new File(input).isFile()){throw new IllegalArgumentException("Unknown parameter "+arg);}
				in.add(input);
			}
		}
		
		return parser;
	}
	
	/** Verifies that input files can be read and output files can be written.
	 * Rejects an output path that refers to an input file.
	 * Throws RuntimeException if file access validation fails. */
	private void checkFileExistence(){
		if(in.isEmpty()){throw new IllegalArgumentException("At least one input file is required.");}
		//Ensure input files can be read
		if(!Tools.testInputFiles(false, true, in.toArray(new String[0]))){
			throw new RuntimeException("\nCan't read some input files.\n");  
		}
		
		if(ffout1==null){return;}
		final String out=ffout1.name();
		if(out.indexOf('|')>=0){throw new IllegalArgumentException("Output paths cannot contain '|': "+out);}
		final Path destination=Paths.get(out);
		if(Files.exists(destination)){
			for(String input : in){
				if(!Files.exists(Paths.get(input))){continue;}
				try{
					if(Files.isSameFile(Paths.get(input), destination)){
						throw new IllegalArgumentException("Output refers to input file "+input);
					}
				}catch(java.io.IOException e){throw new IllegalArgumentException("Cannot check input file "+input, e);}
			}
		}
		final String checked=Files.isRegularFile(destination) ? destination.toAbsolutePath().toString() : out;
		if(!Tools.testOutputFiles(overwrite, append, false, checked)){
			throw new IllegalArgumentException("Cannot write output file "+out);
		}
	}
	
	/** Adjusts file reading mode based on available threads.
	 * Forces ByteFile2 mode when more than 2 threads are available. */
	private static void checkStatics(){
		//Adjust the number of threads for input file reading
		if(!ByteFile.FORCE_MODE_BF1 && !ByteFile.FORCE_MODE_BF2 && Shared.threads()>2){
			ByteFile.FORCE_MODE_BF2=true;
		}
		
//		if(!ByteFile.FORCE_MODE_BF2){
//			ByteFile.FORCE_MODE_BF2=false;
//			ByteFile.FORCE_MODE_BF1=true;
//		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Reads each input basecov file, builds the coverage histogram, and writes summary stats. */
	void process(Timer t){

		ByteStreamWriter bsw=makeBSW(ffout1);
		
		if(bsw!=null){
//			bsw.println("#Sample\tAvgCov\t%<1x\t%<2x\t%<3x\t%<4x\t%<5x\t%<10x\t%<20x");
			String header="#Sample\tAvgCov\t%>=1x\t%>=2x\t%>=3x\t%>=4x\t%>=5x\t%>=10x\t%>=20x";
			bsw.println(header);
		}
		
		try{
			for(String fname : in){
				FileFormat ffin=FileFormat.testInput(fname, FileFormat.TXT, null, true, true);
				ByteFile bf=ByteFile.makeByteFile(ffin);
				String name=ReadWrite.stripToCore(fname);
				if(name.toLowerCase().endsWith("_basecov")){
					name=name.substring(0, name.lastIndexOf('_'));
				}
				try{
					processInner(bf, bsw, name);
				}finally{
					errorState|=bf.close();
				}
			}
		}finally{
			if(bsw!=null){errorState|=bsw.poisonAndWait();}
		}
		
		t.stop();
		
		outstream.println(Tools.timeLinesBytesProcessed(t, linesProcessed, bytesProcessed, 8));
		
		outstream.println();
		outstream.println("Coverage rows:     \t"+coverageRows);
		outstream.println("Samples:           \t"+in.size());
		
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------         Inner Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Builds a depth histogram for one file, converts it to cumulative %>=Nx, and writes one summary row. */
	private void processInner(ByteFile bf, ByteStreamWriter bsw, String name){
		byte[] line=bf.nextLine();
		final int max=20;
		long[] hist=new long[max+1];
		long covSum=0;
		while(line!=null){
			if(line.length>0){
				if(linesProcessed>=maxLines){break;}
				linesProcessed++;
				bytesProcessed+=(line.length+1);
				
				final boolean valid=(line[0]!='#');
				
				if(valid){
					int tab=Tools.lastIndexOf(line, (byte)'\t');
					int cov=Parse.parseInt(line, tab+1);
					if(cov<0){throw new IllegalArgumentException("Negative coverage in "+name);}
					coverageRows++;
					covSum+=cov;
					hist[Tools.min(max, cov)]++;
				}else{
					//Parse it if desired
				}
			}
			line=bf.nextLine();
		}
		long len=simd.Vector.sum(hist);
		if(refLen>0){
			if(refLen<len){throw new IllegalArgumentException("Reference length is smaller than the number of coverage rows for "+name);}
			len=refLen;
		}
		final double mult=1.0/Tools.max(1, len);
		
		final ByteBuilder bb=new ByteBuilder();
		//Change to cumulative
		for(int i=hist.length-1; i>0; i--){
			hist[i-1]+=hist[i];
		}
		bb.append(name).tab();
		bb.append(covSum*mult, 2).tab();
		bb.append(hist[1]*mult*100, 2).tab();
		bb.append(hist[2]*mult*100, 2).tab();
		bb.append(hist[3]*mult*100, 2).tab();
		bb.append(hist[4]*mult*100, 2).tab();
		bb.append(hist[5]*mult*100, 2).tab();
		bb.append(hist[10]*mult*100, 2).tab();
		bb.append(hist[20]*mult*100, 2).nl();
		if(bsw!=null){bsw.print(bb);}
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
	
	private LinkedHashSet<String> in=new LinkedHashSet<String>();
	
	/*--------------------------------------------------------------*/
	
	private long linesProcessed=0;
	private long coverageRows=0;
	private long bytesProcessed=0;
	
	private long maxLines=Long.MAX_VALUE;
	
	private long refLen=-1;
	
	/*--------------------------------------------------------------*/
	/*----------------         Final Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
//	private final FileFormat ffin1;
	private final FileFormat ffout1;
	
	/*--------------------------------------------------------------*/
	/*----------------        Common Fields         ----------------*/
	/*--------------------------------------------------------------*/
	
	private PrintStream outstream=System.err;
	public static boolean verbose=false;
	public boolean errorState=false;
	private boolean overwrite=true;
	private boolean append=false;
	
}
