package jgi;

import java.io.File;
import java.io.PrintStream;
import java.io.UnsupportedEncodingException;

import fileIO.ReadWrite;
import fileIO.TextFile;
import fileIO.TextStreamWriter;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;
import tracker.ReadStats;

/**
 * Legacy printable-ASCII cleanup for lines already decoded by TextFile's default-charset reader.
 * Encodes each line with the default charset, decodes those bytes as UTF-8, then applies fixHeader.
 * Empty lines terminate the process; this legacy tool is not a general Unicode transcoder.
 *
 * @author Brian Bushnell
 * @date Apr 21, 2015
 */
public class UnicodeToAscii{
	
	/** Run conversion and close the redirected output stream on normal return. */
	public static void main(String[] args){
		Timer t=new Timer();
		UnicodeToAscii x=new UnicodeToAscii(args);
		x.process(t);
		
		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}
	
	/**
	 * Parse common BBTools file flags, the legacy verbose flag, and positional
	 * input/output. Parser.parse handles named in/out/in2/out2/overwrite/append
	 * flags; otherwise index 0 becomes in1 only when in1 is unset and the
	 * argument looks like an input stream, and index 1 becomes out1 only when
	 * out1 is unset and the argument has no '='.
	 */
	public UnicodeToAscii(String[] args){
		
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
			String[] split=Parse.splitOnFirst(arg, '=');
			// Preserve parameter values that contain '='.
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			
			if(parser.parse(arg, a, b)){
				//do nothing
			}else if(a.equals("null")){
				// do nothing
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(parser.in1==null && i==0 && Tools.looksLikeInputStream(arg)){
				parser.in1=arg;
			}else if(parser.out1==null && i==1 && !arg.contains("=")){
				parser.out1=arg;
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
				//				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}
		
		{//Process parser fields
			in1=parser.in1;
			in2=parser.in2;

			out1=parser.out1;
			out2=parser.out2;
			
			overwrite=parser.overwrite;
			append=parser.append;
		}
		
		// Expand paired paths even though unicode2ascii.sh advertises only in/out.
		if(in1!=null && in2==null && in1.indexOf('#')>-1 && !new File(in1).exists()){
			in2=in1.replace("#", "2");
			in1=in1.replace("#", "1");
		}
		if(out1!=null && out2==null && out1.indexOf('#')>-1){
			out2=out1.replace("#", "2");
			out1=out1.replace("#", "1");
		}
		
		if(in1==null){throw new RuntimeException("Error - at least one input file is required.");}
		
		// Convert literal null outputs before checking overwrite/append policy.
		if(out1!=null && out1.equalsIgnoreCase("null")){out1=null;}
		if(out2!=null && out2.equalsIgnoreCase("null")){out2=null;}
		
		// Check output existence policy and configured-name collisions before conversion.
		if(!Tools.testOutputFiles(overwrite, append, false, out1, out2)){
			outstream.println((out1==null)+", "+(out2==null)+", "+out1+", "+out2);
			throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output files "+out1+", "+out2+"\n");
		}
		if(!Tools.testForDuplicateFiles(true, in1, in2, out1, out2) || !ReadStats.testFiles(false)){
			throw new RuntimeException("Duplicate filenames are not allowed.");
		}
	}
	
	/**
	 * Process complete input/output pairs; missing output mates keep the legacy
	 * silent skip behavior, and the Timer argument is unused. If pair processing returns normally, retained close/join
	 * errors are reported after every complete pair is processed. Other exceptions
	 * still stop traversal.
	 */
	private void process(Timer t){
		boolean errorState=false;

		if(in1!=null && out1!=null){errorState|=process(in1, out1);}
		if(in2!=null && out2!=null){errorState|=process(in2, out2);}
		
		if(errorState){throw new RuntimeException("UnicodeToAscii terminated in an error state.");}
	}
		
	/**
	 * Convert one default-decoded text stream on the normal path; there is no
	 * final cleanup block.
	 * @return true if input close or output join retained an error
	 */
	private boolean process(String infile, String outfile){
		TextFile tf=new TextFile(infile, true);
		TextStreamWriter tsw=new TextStreamWriter(outfile, overwrite, append, true);
		tsw.start();
		for(String line=tf.readLine(false); line!=null; line=tf.readLine(false)){
			String line2=line;
			try{
				line2=new String(line.getBytes(), "UTF-8");
			}catch(UnsupportedEncodingException e){
				try{
					line2=new String(line.getBytes(), "UTF-16");
				}catch(UnsupportedEncodingException e1){}
			}
			tsw.println(Tools.fixHeader(line2, false, true));
//			tsw.println(Normalizer.normalize(line, Normalizer.Form.NFD));
		}
		boolean errorState=tf.close();
		errorState|=tsw.poisonAndWait();
		return errorState;
	}
	
	/** Status/error stream, possibly redirected by PreParser. */
	private PrintStream outstream=System.err;

	/** Input paths after Parser handling and optional # expansion. */
	private String in1, in2;
	/** Output paths after Parser handling and optional # expansion. */
	private String out1, out2;
	/** Parsed for legacy compatibility but otherwise unused. */
	@SuppressWarnings("unused")
	private boolean verbose=false;
	/** Overwrite policy forwarded from Parser. */
	private boolean overwrite=true;
	/** Append policy forwarded from Parser. */
	private boolean append=false;
	
}
