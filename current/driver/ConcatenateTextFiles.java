package driver;

import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;

import fileIO.ReadWrite;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Timer;
import tracker.ReadStats;

public class ConcatenateTextFiles {
	
	public static void main(String[] args){

		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, new Object() { }.getClass().getEnclosingClass(), false);
			args=pp.args;
			//outstream=pp.outstream;
		}
		
		Timer t=new Timer();
		
		if(ReadWrite.ZIPLEVEL<6){ReadWrite.ZIPLEVEL=6;}
		
		for(int i=0; i<args.length; i++){
			final String arg=args[i];
			final String[] split=arg.split("=");
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			
			if(Parser.parseZip(arg, a, b)){
				//do nothing
			}else if(a.equals("append") || a.equals("app")){
				append=ReadStats.append=Parse.parseBoolean(b);
			}else if(a.equals("overwrite") || a.equals("ow")){
				overwrite=Parse.parseBoolean(b);
			}else{
				concatenate(args[i].split(",", -1));
			}
				
		}
		t.stop();
		System.out.println();
		System.out.println("Time: \t"+t);
	}

	private static void concatenate(String[] split) {
		if(split.length<2 || split[split.length-1].isEmpty()){
			throw new IllegalArgumentException("Specify input and output: input1,input2,...,output");
		}
		String outname=split[split.length-1];
		ArrayList<String> inputs=new ArrayList<String>();
		HashSet<Path> activeDirectories=new HashSet<Path>();
		try{
			for(int i=0; i<split.length-1; i++){
				collectInputs(split[i], outname, inputs, activeDirectories);
			}
			ConcatenationOutput.writeText(inputs, outname, overwrite, append, allowSubprocess);
		}catch(IOException e){
			throw new UncheckedIOException("Could not concatenate into "+outname, e);
		}
	}

	private static void collectInputs(String name, String output, ArrayList<String> inputs,
			HashSet<Path> activeDirectories) throws IOException {
		System.out.println("Processing term "+name);
		File file=new File(name);
		if(!file.isDirectory()){
			inputs.add(name);
			return;
		}
		Path directory=file.toPath().toRealPath();
		if(!activeDirectories.add(directory)){throw new IOException("Input directory cycle: "+name);}
		try{
			File[] contents=file.listFiles();
			if(contents==null){throw new IOException("Could not list input directory: "+name);}
			for(File child : contents){
				if(!ConcatenationOutput.isOutputEntry(child, output)){
					collectInputs(child.getAbsolutePath(), output, inputs, activeDirectories);
				}
			}
		}finally{
			activeDirectories.remove(directory);
		}
	}

	public static final int MAX_LISTS=8;
	public static final int LIST_SIZE=100;
	public static boolean overwrite=true;
	public static boolean append=false;
	public static boolean allowSubprocess=true;
	
}
