package driver;

import java.io.IOException;
import java.io.PrintStream;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Collection;
import java.util.LinkedHashSet;

import fileIO.FileFormat;
import fileIO.ReadWrite;
import fileIO.TextFile;
import fileIO.TextStreamWriter;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;

/**
 * Counts shared lines between sets of text files by exact match or substring.
 * Reads two sets of input files and creates output files showing the number
 * of shared lines between each file in set 1 and each file in set 2.
 * Supports case-insensitive matching, string replacement, and prefix mode.
 *
 * @author Brian Bushnell
 */
public class CountSharedLines {

	public static void main(String[] args){
		Timer t=new Timer();
		CountSharedLines x=new CountSharedLines(args);
		x.process(t);
		
		//Close the print stream if it was redirected
		Shared.closeStream(x.outstream);
	}
	
	public CountSharedLines(String[] args){
		
		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, getClass(), false);
			args=pp.args;
			outstream=pp.outstream;
		}
		
		Shared.capBuffers(4);
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=true;
		ReadWrite.setZipThreads(Shared.threads());
		
		Parser parser=new Parser();
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			String[] split=arg.split("=", 2);
			String a=split[0].toLowerCase();
			String b=split.length>1 && !split[1].isEmpty() ? split[1] : null;

			if(parser.parseCommon(arg, a, b)){
				//do nothing
			}else if(a.equals("in") || a.equals("in1")){
				if(b!=null){
					String[] x=b.split(",");
					for(String s : x){
						in1.add(s);
					}
				}
			}else if(a.equals("names") || a.equals("in2")){
				if(b!=null){
					String[] x=b.split(",");
					for(String s : x){
						in2.add(s);
					}
				}
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
				ReadWrite.verbose=verbose;
			}else if(a.equals("lines") || a.equals("maxlines")){
				maxLines=Parse.parseKMG(b);
			}else if(a.equals("substrings") || a.equals("substring")){
				if(b==null){b="t";}
				if(b.equalsIgnoreCase("header") || b.equalsIgnoreCase("line")){
					lineSubstringOfName=true;
					nameSubstringOfLine=false;
				}else if(b.equalsIgnoreCase("name")){
					nameSubstringOfLine=true;
					lineSubstringOfName=false;
				}else{
					nameSubstringOfLine=lineSubstringOfName=Parse.parseBoolean(b);
				}
			}else if(a.equals("prefix") || a.equals("prefixmode")){
				prefixMode=Parse.parseBoolean(b);
			}else if(a.equals("replace")){
				assert(b!=null) : "Bad parameter: "+arg;
				String[] split2=b.split(",");
				assert(split2.length==2);
				replace1=split2[0];
				replace2=split2[1];
			}else if(a.equals("casesensitive") || a.equals("case")){
				ignoreCase=!Parse.parseBoolean(b);
			}else if(a.equals("include") || a.equals("retain") || a.equals("exclude") || a.equals("remove")){
				// Historical FilterLines options. CountSharedLines always reports shared lines.
			}else{
				outstream.println("Unknown parameter "+args[i]);
				assert(false) : "Unknown parameter "+args[i];
				//				throw new RuntimeException("Unknown parameter "+args[i]);
			}
		}

//		{
//			String[] x=in1.toArray(new String[in1.size()]);
//			in1.clear();
//			for(String s : x){
//				Tools.addNames(s, in1);
//			}
//			x=in2.toArray(new String[in2.size()]);
//			in2.clear();
//			for(String s : x){
//				Tools.addNames(s, in2);
//			}
//		}
		
		{//Process parser fields
			overwrite=parser.overwrite;
			append=parser.append;
		}
		
		//FIXED (G11 2026-07-02, Brian-auth) [driver/CountSharedLines#001] in1/in2 are inline-initialized LinkedHashSets (never null), so the old `in1==null||in2==null` guard could never fire and a no-input run silently no-op'd. Now `.isEmpty()` correctly errors when either set has no files.
		if(in1.isEmpty() || in2.isEmpty()){throw new RuntimeException("Error - at least one input file is required from each set.");}
	}
	
	final static String getOutputName(String fname){
		fname=fname.replaceAll("\\\\", "/");
		if(!fname.contains("/")){fname="./"+fname;}
		int idx=fname.lastIndexOf('/');
		final String out=fname.substring(0, idx+1)+"out_"+fname.substring(idx+1);
		return out;
	}
	
	void process(Timer t){
		checkFiles();

		for(String fname : in1){
			processInner(fname, getOutputName(fname), in2);
		}
		for(String fname : in2){
			processInner(fname, getOutputName(fname), in1);
		}
		
		t.stop();
		
		outstream.println("\nTime:               "+t);
		
		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
			
	}

	/** Check every input and derived output before opening the first report. */
	private void checkFiles(){
		LinkedHashSet<String> inputs=new LinkedHashSet<String>(in1);
		inputs.addAll(in2);
		Tools.testInputFiles(true, true, inputs.toArray(new String[0]));
		for(String input : inputs){
			String outputName=getOutputName(input);
			Path output=Paths.get(outputName);
			if(Files.exists(output)){
				for(String source : inputs){
					Path path=Paths.get(source);
					try{
						if(Files.exists(path) && Files.isSameFile(path, output)){
							throw new IllegalArgumentException("Output "+outputName+" would overwrite input "+source);
						}
					}catch(IOException e){throw new UncheckedIOException("Could not compare "+source+" with "+outputName, e);}
				}
			}
			if(!Tools.testOutputFiles(overwrite, append, true, outputName)){
				throw new IllegalArgumentException("Cannot write output "+outputName);
			}
		}
	}
	
	LinkedHashSet<String> getContents(String fname){
		final FileFormat ff=FileFormat.testInput(fname, FileFormat.TEXT, null, true, true);
		final LinkedHashSet<String> set=new LinkedHashSet<String>();
		final TextFile tf=new TextFile(ff);
		
		for(long n=0; maxLines<0 || n<maxLines; n++){
			String line0=tf.readLine(true);
			if(line0==null){break;}
			String line=(ignoreCase ? line0.toLowerCase() : line0);
			if(replace1!=null){line=line.replace(replace1, replace2);}
			if(prefixMode){
				for(int x=0; x<line.length(); x++){
					if(Character.isWhitespace(line.charAt(x))){
						line=line.substring(0, x).trim();
						break;
					}
				}
			}
			set.add(line);
		}
		errorState|=tf.close();
		return set;
	}
	
	void processInner(String fnameIn, String fnameOut, Collection<String> list){
		
		final LinkedHashSet<String> set1=getContents(fnameIn);
		final FileFormat ffout=FileFormat.testOutput(fnameOut, FileFormat.TEXT, null, true, overwrite, append, false);
		
		final TextStreamWriter tsw;
		if(ffout!=null){
			tsw=new TextStreamWriter(ffout);
			tsw.start();
		}else{tsw=null;}
		
		try{
			for(String fname2 : list){
				long shared=0;
				final LinkedHashSet<String> set2=getContents(fname2);
				for(String s : set1){
					if(matches(s, set2)){shared++;}
				}
				if(tsw!=null){
					tsw.print(ReadWrite.stripToCore(fname2)+"\t"+shared+"\n");
				}
			}
		}finally{
			if(tsw!=null){errorState|=tsw.poisonAndWait();}
		}
	}

	private boolean matches(String line, LinkedHashSet<String> names){
		if(names.contains(line)){return true;}
		if(lineSubstringOfName || nameSubstringOfLine){
			for(String name : names){
				if((lineSubstringOfName && name.contains(line)) || (nameSubstringOfLine && line.contains(name))){return true;}
			}
		}
		return false;
	}
	
	/*--------------------------------------------------------------*/
	
	
	/*--------------------------------------------------------------*/

	private LinkedHashSet<String> in1=new LinkedHashSet<String>();
	private LinkedHashSet<String> in2=new LinkedHashSet<String>();
	
	/*--------------------------------------------------------------*/
	
	private boolean nameSubstringOfLine=false;
	private boolean lineSubstringOfName=false;
	private boolean ignoreCase=true;
	private boolean prefixMode=false;
	private long maxLines=-1;

	private String replace1=null;
	private String replace2=null;
	
	
	/*--------------------------------------------------------------*/
	
	private PrintStream outstream=System.err;
	public static boolean verbose=false;
	public boolean errorState=false;
	private boolean overwrite=true;
	private boolean append=false;
	private boolean useSharedHeader=false;
	
}
