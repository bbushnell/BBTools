package jgi;

import java.io.File;
import java.io.PrintStream;
import java.util.ArrayList;

import fileIO.FileFormat;
import fileIO.ReadWrite;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import stream.SamLine;
import stream.Streamer;
import stream.StreamerFactory;
import stream.Writer;
import stream.WriterFactory;
import structures.ListNum;

/**
 * Merges multiple SAM or BAM files into a single output file when output is configured.
 * This concatenation passes SamLine batches between the format-specific Streamer
 * and Writer. The line-oriented {@link MergeSam} reads text lines through ByteFile.
 * The merge gives no guarantee of coordinate order.
 *
 * The output header is taken from the first input file. A nonnull header is copied into a new
 * list with its @HD sort-order declarations changed to SO:unsorted; a missing @HD
 * line is inserted. A null header remains null. Reference dictionaries are assumed
 * compatible and are not compared or reconciled here.
 *
 * A finite reads/maxreads setting limits alignment records across all inputs.
 * Mates and secondary or supplementary alignments count separately, so a limit
 * can split a pair or group. The logical quota excludes header loading, and
 * reader buffering may read ahead.
 *
 * Inputs are drained sequentially, with increasing batch IDs across files.
 * The selected backends provide threading and serialization. The driver passes
 * SamLine objects directly without reconstructing reads from CIGAR/MD tags, so
 * it needs no reference sequence. The writer serializes those objects in the
 * selected output format.
 *
 * @author UMP45
 * @date June 7, 2026
 */
public class MergeSam2{
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/** Program entry point.
	 * @param args Command line arguments */
	public static void main(String[] args){
		Timer t=new Timer();
		MergeSam2 x=new MergeSam2(args);
		x.process(t);

		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}

	/**
	 * Constructs a MergeSam2 instance from command-line arguments.
	 * Collects input files (positional or in=), the output file, and standard flags.
	 * @param args Command line arguments
	 */
	public MergeSam2(String[] args){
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
			if(b!=null && b.equalsIgnoreCase("null")){b=null;}

			if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(a.equals("in")){
				//Allow comma-delimited lists as well as repeated in= flags
				for(String s : b.split(",")){in.add(s);}
			}else if(a.equals("out")){
				// Keep legacy positional/no-value classification; preserve the full output value.
				out=(split.length>1 ? arg.substring(arg.indexOf('=')+1) : b);
			}else if(b==null && new File(arg).exists()){
				in.add(arg);//Positional input file (matches mergesam.sh usage)
			}else if(parser.parse(arg, a, b)){//Parse standard flags (ow, zl, t, etc.)
				//do nothing
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
			}
		}

		{//Process parser fields
			overwrite=parser.overwrite;
			append=parser.append;
			maxReads=parser.maxReads;
		}

		if(out!=null && out.equalsIgnoreCase("null")){out=null;}

		if(in.isEmpty()){throw new RuntimeException("Error - at least one input file is required.");}

		// Reject file-name collisions before header loading or writer creation can alter an input.
		// Match FileFormat's name normalization without changing the stored arguments.
		if(out!=null){
			final String outName=out.trim().replace('\\', '/');
			if(!outName.equals("/dev/null") && !outName.equals("stdout") && !outName.startsWith("stdout.") &&
					!outName.equals("stderr") && !outName.startsWith("stderr.")){
				for(String input : in){
					final String inName=input.trim().replace('\\', '/');
					if(!inName.startsWith("jar:") && outName.equalsIgnoreCase(inName)){
						throw new RuntimeException("Output file matches input file: out="+out+", in="+input);
					}
				}
			}
		}
		if(!Tools.testOutputFiles(overwrite, append, false, out)){
			outstream.println((out==null)+", "+out);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output file "+out+"\n");
		}
		if(!Tools.testInputFiles(false, true, in.toArray(new String[0]))){
			throw new RuntimeException("\nCan't read some input files.\n");
		}

		//SAM as the default format; the actual .sam/.bam extension on each file overrides it.
		ffout=FileFormat.testOutput(out, FileFormat.SAM, null, true, overwrite, append, false);
		ffin=FileFormat.testInputList(in, FileFormat.SAM, null, true, true);
	}

	/*--------------------------------------------------------------*/
	/*----------------         Outer Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * The output header is loaded once from the first input file.
	 * Prepares an optional shared writer and drains each started input's SamLine
	 * batches in turn. A finite record quota is shared
	 * across inputs; no further main reader is started once it is exhausted.
	 * Transforms a nonnull header with
	 * {@link #forceUnsorted(ArrayList)} and reports observed input/output counts
	 * after normal completion.
	 * @param t Timer for tracking execution time, stopped and reported at normal completion
	 */
	void process(Timer t){
		//Take the header from the first input file, forced to SO:unsorted when nonnull.
		//A concatenation merge gives no guarantee of global order.
		final ArrayList<byte[]> header=forceUnsorted(StreamerFactory.loadSharedHeader(ffin[0]));

		//Single shared output writer for all inputs
		final Writer fw=(ffout==null ? null : WriterFactory.makeWriter(ffout, null, -1, header, false));
		if(fw!=null){fw.start();}

		readsProcessed=readsOut=0;
		basesProcessed=basesOut=0;

		//Globally-ascending batch id across all input files
		long id=0;

		//Drain each input file in turn into the shared writer
		for(FileFormat ff : ffin){
			if(maxReads>=0 && readsProcessed>=maxReads){break;}
			final long remaining=(maxReads<0 ? -1 : maxReads-readsProcessed);
			final Streamer ss=StreamerFactory.makeStreamer(ff, 0, false, remaining, false, false, -1);
			ss.start();
			if(verbose){outstream.println("Started streamer for "+ff.name());}

			//makeReads=false: stream raw SamLines and give those objects to the writer for serialization.
			for(ListNum<SamLine> ln=ss.nextLines(); ln!=null && ln.size()>0; ln=ss.nextLines()){
				for(SamLine sl : ln){
					readsProcessed++;
					basesProcessed+=sl.lengthOrZero();
				}
				if(fw!=null){fw.addLines(new ListNum<SamLine>(ln.list, id));}
				id++;
			}

			ReadWrite.closeStream(ss);
		}

		if(fw!=null){
			errorState|=fw.poisonAndWait();
			readsOut=fw.readsWritten();
			basesOut=fw.basesWritten();
		}

		t.stop();
		outstream.println(Tools.timeReadsBasesProcessed(t, readsProcessed, basesProcessed, 8));
		outstream.println(Tools.readsBasesOut(readsProcessed, basesProcessed, readsOut, basesOut, 8, false));

		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}

	/**
	 * Returns null for a null header; otherwise creates a new header list marked SO:unsorted.
	 * Rewrites each existing {@code SO:} token and appends {@code SO:unsorted} if
	 * a line beginning with {@code @HD} lacks one. Rebuilds all such lines and
	 * synthesizes a minimal {@code @HD} line at the front if the header has none.
	 * The input list and line arrays are not modified; arrays for other lines are
	 * shared with the result. This helper does not validate or reconcile the header.
	 * @param header First input's header lines, or null; not modified
	 * @return null for a null header, otherwise a new list with transformed sort-order declarations
	 */
	private static ArrayList<byte[]> forceUnsorted(ArrayList<byte[]> header){
		if(header==null){return header;}
		final ArrayList<byte[]> out=new ArrayList<byte[]>(header.size()+1);
		boolean foundHD=false;
		for(byte[] lineBytes : header){
			String line=new String(lineBytes);
			if(line.startsWith("@HD")){
				foundHD=true;
				String[] fields=line.split("\t");
				boolean foundSO=false;
				StringBuilder sb=new StringBuilder();
				for(int j=0; j<fields.length; j++){
					if(j>0){sb.append('\t');}
					if(fields[j].startsWith("SO:")){
						sb.append("SO:unsorted");
						foundSO=true;
					}else{
						sb.append(fields[j]);
					}
				}
				if(!foundSO){sb.append("\tSO:unsorted");}
				out.add(sb.toString().getBytes());
			}else{
				out.add(lineBytes);
			}
		}
		if(!foundHD){out.add(0, "@HD\tVN:1.6\tSO:unsorted".getBytes());}
		return out;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	private final ArrayList<String> in=new ArrayList<String>();
	private String out="stdout.sam";

	/** Total alignment-record quota across inputs; negative is unlimited, zero merges no records. */
	private long maxReads=-1;

	protected long readsProcessed=0;
	protected long basesProcessed=0;
	protected long readsOut=0;
	protected long basesOut=0;

	private final FileFormat[] ffin;
	private final FileFormat ffout;

	private PrintStream outstream=System.err;
	public static boolean verbose=false;
	public boolean errorState=false;
	private boolean overwrite=true;
	private boolean append=false;
}
