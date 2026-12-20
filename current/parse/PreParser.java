package parse;

import java.io.FileNotFoundException;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.function.BiConsumer;

import fileIO.ByteFile1;
import json.JsonObject;
import shared.KillSwitch;
import shared.MetadataWriter;
import shared.Shared;
import stream.NullOutputStream;

/**
 * Performs the first parsing pass over tool command lines.
 * <p>
 * This removes Java flags and selected process-wide options, records whether
 * options such as config files, JSON mode, or Java flags were encountered, and
 * leaves the remaining arguments for tool-specific parsers.
 */
public class PreParser{
	
	/**
	 * Auxiliary constructor with default print stream and auto-exit enabled.
	 * @param args_ Command line arguments
	 * @param c Class object of the caller
	 * @param printVersion True if the BBTools version should be printed
	 */
	public PreParser(final String[] args_, final Class<?> c, boolean printVersion){
		this(args_, System.err, c, printVersion, true, true);
	}
	
	/**
	 * Auxiliary constructor with auto-exit and parameter removal enabled.
	 *
	 * @param args_ Command line arguments
	 * @param defaultPrintStream Print stream that will be used if not overridden
	 * @param c Class object of the caller
	 * @param printVersion True if the BBTools version should be printed
	 */
	public PreParser(final String[] args_, PrintStream defaultPrintStream,
			final Class<?> c, boolean printVersion){
		this(args_, defaultPrintStream, c, printVersion, true, true);
	}
	
	/**
	 * Pre-parses command line arguments with legacy normalization defaults.
	 * Handles leading hyphens, Java flags, output stream redirection, and help/version info.
	 * Sets up JSON output mode if requested and initializes the filtered argument array.
	 *
	 * @param args0 Original command line arguments
	 * @param defaultPrintStream Print stream that will be used if not overridden
	 * @param c Class object of the caller for identification
	 * @param printVersion True if the BBTools version should be printed
	 * @param removeKnown Remove parameters from args that are parsed here
	 * @param autoExit Exit if there is a version or help flag
	 */
	public PreParser(final String[] args0, PrintStream defaultPrintStream,
			final Class<?> c, boolean printVersion, boolean removeKnown,
			boolean autoExit){
		this(args0, defaultPrintStream, c, printVersion, removeKnown, autoExit, false);
	}

	/**
	 * Pre-parses options, optionally preserving signs on positional integers.
	 * Existing constructors retain legacy leading-hyphen normalization. The opt-in
	 * keeps a single minus followed by ASCII digits, including -0, without checking
	 * numeric range. Other tokens still undergo normal option recognition and filtering.
	 * Config expansion precedes this check, so retained numeric signs do not depend
	 * on positional indices or on how many global options were removed.
	 * @param args0 Original command line arguments
	 * @param defaultPrintStream Print stream used unless overridden
	 * @param c Caller class for identification
	 * @param printVersion Whether to print the BBTools version
	 * @param removeKnown Whether to remove options handled here when supported
	 * @param autoExit Whether help/version handling may exit
	 * @param preserveNumericSigns Whether bare minus-prefixed ASCII integers retain their sign
	 */
	public PreParser(final String[] args0, PrintStream defaultPrintStream,
			final Class<?> c, boolean printVersion, boolean removeKnown,
			boolean autoExit, boolean preserveNumericSigns){
		this(args0, defaultPrintStream, c, printVersion, removeKnown, autoExit, preserveNumericSigns, null);
	}

	/**
	 * Optionally validates the filtered arguments and all diagnostic redirects
	 * in command order, after config expansion and before opening any redirect.
	 * An empty redirect list means the default print stream is used.
	 */
	public PreParser(final String[] args0, PrintStream defaultPrintStream,
			final Class<?> c, boolean printVersion, boolean removeKnown,
			boolean autoExit, boolean preserveNumericSigns, BiConsumer<String[], String[]> validateDestinations){
		original=args0;
		if(Shared.COMMAND_LINE==null){Shared.COMMAND_LINE=(original==null ? null : original.clone());}
		if(Shared.mainClass==null){Shared.mainClass=c;}
		
		Parser.parseHelp(args0, autoExit);
		
		String[] args=Parser.parseConfig(args0);
		this.config=(args!=args0);
		
		final ArrayList<String> unknown=new ArrayList<String>(args.length);
		int removed=0, hyphens=0;

		OutstreamReplacement output=new OutstreamReplacement(defaultPrintStream==null ? System.err : defaultPrintStream, false);
		final ArrayList<String> redirects=(validateDestinations==null ? null : new ArrayList<String>());
		boolean help=false, jflag=false, json=false;
		for(int i=0; i<args.length; i++){
			String s=args[i];
			boolean remove=false;
			if(Parser.isJavaFlag(s)){
				jflag=true;
				remove=true;
			}else if(s==null){
				remove=true;
			}else{
				
//				while(a.charAt(0)=='-' && (a.indexOf('.')<0 || i>1 ||
//						!new File(a).exists())){a=a.substring(1);} //Another possibility
				
				if(s.length()>0 && s.charAt(0)=='-' &&
						!(preserveNumericSigns && isNegativeIntegerToken(s))){
					int cnt=1;
					while(cnt<s.length() && s.charAt(cnt)=='-'){cnt++;}
					s=s.substring(cnt);
					hyphens+=cnt;
					args[i]=s;//Note that this mutates the original.  Moral:  Don't use hyphens.
				}
				
//				final String[] split=s.split("=");
				final String[] split=Parse.splitOnFirst(s, '=');
				assert(split.length<3) : "To many '=' signs: "+s; //This can't happen anymore
				assert(split!=null && split.length>0) :
					"Please do not put spaces around = symbols.\n"+
					"Syntax is 'arg=value' with no spaces.";
				final String a=split[0].toLowerCase();
				String b=split.length>1 ? split[1] : null;
				if(b==null){
					//do nothing
				}else if("null".equalsIgnoreCase(b)){//Replace "null" with nothing
					b=null;
					args[i]=s=(a+"=");
				}
				
				if(a.equals("outstream")){
					if(redirects==null){output=replaceOutstream(output, b);}
					else{redirects.add(b);}
					remove=removeKnown;
				}else if(a.equals("json")){
					json=Parse.parseBoolean(b);
				}else if(a.equals("proxyhost")){
					proxyhost=b;
					remove=true;
				}else if(a.equals("proxyport")){
					proxyport=b;
					remove=true;
				}else if(a.equals("silent")){
					silent=Parse.parseBoolean(b);
				}else if(a.equals("printexecuting")){
					printExecuting=Parse.parseBoolean(b);
					remove=true;
				}else if(a.equals("metadatafile")){
					MetadataWriter.fnameStatic=b;
					remove=true;
				}else if(a.equals("bufferbf") || a.equals("bufferbf1")){//for testing
					ByteFile1.BUFFERED=Parse.parseBoolean(b);
					remove=true;
				}
			}
			
			if(remove){removed++;}
			else{unknown.add(s);}
		}
		this.args=(removed==0 ? args : unknown.toArray(new String[0]));
		if(redirects!=null){
			validateDestinations.accept(this.args, redirects.toArray(new String[0]));
			for(String redirect:redirects){output=replaceOutstream(output, redirect);}
		}
		outstream=output.outstream;
		this.help=help;
		this.jflag=jflag;
		this.hyphens=hyphens;
		this.json=json;
		
		if(json){
			jsonObject=new JsonObject();
			if(c!=null && printExecuting){
				jsonObject.add("commandLine", c.getName()+" "+Arrays.toString(original));
			}
			if(printVersion){jsonObject.add("version", Shared.BBTOOLS_VERSION_STRING);}
			jsonObject.add("memory", Shared.memTotal());
			jsonObject.add("assertions", Shared.EA());
			jsonObject.add("javaVersion", Shared.javaVersion);
			jsonObject.add("JVM_args", Shared.JVM_ARGS());
		}else if(!silent){
			if(c!=null && printExecuting){
				outstream.println("Executing "+c.getName()+" "+Arrays.toString(original));
			}
			if(printVersion){outstream.println("Version "+Shared.BBTOOLS_VERSION_STRING);}
			if(c!=null || printVersion){outstream.println();}
		}
	}
	
	/** True for a minus followed by one or more ASCII digits; does not parse a magnitude. */
	private static boolean isNegativeIntegerToken(String s){
		if(s.length()<2 || s.charAt(0)!='-'){return false;}
		for(int i=1; i<s.length(); i++){
			final char c=s.charAt(i);
			if(c<'0' || c>'9'){return false;}
		}
		return true;
	}

	/**
	 * Reports whether lowercase {@code amino} is explicitly enabled in an argument list.
	 * Arguments with mixed-case names or names that merely start with {@code amino},
	 * such as {@code aminopath}, are ignored.
	 *
	 * @param args Arguments to scan
	 * @return The last exact lowercase {@code amino} flag value, or false if absent
	 */
	public static boolean isAmino(String[] args){
		boolean amino=false;
		for(String arg : args){
			if(arg!=null && arg.startsWith("amino")){
				final String[] split=Parse.splitOnFirst(arg, '=');
				assert(split.length<3) : "To many '=' signs: "+arg;
				final String a=split[0].toLowerCase();
				String b=split.length>1 ? split[1] : null;
				if(a.equals("amino")){amino=Parse.parseBoolean(b);}
			}
		}
		return amino;
	}

	/**
	 * Counts leading hyphens on non-Java arguments.
	 * Java flags are skipped so that leading JVM option hyphens are not counted.
	 *
	 * @param args Arguments to inspect
	 * @return Number of leading hyphen characters counted
	 */
	public static int stripHyphens(String[] args){
		int stripped=0;
		for(int i=0; i<args.length; i++){
			String arg=args[i];
			if(Parser.isJavaFlag(arg)){
				//Do nothing
			}else if(arg.length()>0 && arg.charAt(0)=='-'){
				int cnt=1;
				while(cnt<arg.length() && arg.charAt(cnt)=='-'){cnt++;}
				arg=arg.substring(cnt);
				stripped+=cnt;
			}
		}
		return stripped;
	}
	
	/**
	 * Resolves an outstream option to a print stream and its ownership.
	 * Null-like values silence output with constructor-owned streams,
	 * {@code stdout} and {@code stderr} borrow their system streams,
	 * and other values open constructor-owned file streams.
	 *
	 * @param b Stream specifier from the outstream flag
	 * @return PrintStream and ownership for the requested destination
	 * @throws FileNotFoundException If the output path cannot be opened
	 */
	private static OutstreamReplacement parseOutstream(final String b)
			throws FileNotFoundException{
		if(b==null || b.equalsIgnoreCase("null")){
			return new OutstreamReplacement(new PrintStream(new NullOutputStream()), true);
		}
		final PrintStream stream=diagnosticStandardStream(b);
		return stream==null ? new OutstreamReplacement(new PrintStream(b), true) : new OutstreamReplacement(stream, false);
	}

	/** Returns the borrowed standard stream for a diagnostic redirect, if any. */
	public static PrintStream diagnosticStandardStream(String name){
		if(name==null){return null;}
		if(name.equalsIgnoreCase("stdout") || name.startsWith("stdout.") ||
				name.equals("System.out") || name.equalsIgnoreCase("sysout")){return System.out;}
		if(name.equalsIgnoreCase("stderr") || name.startsWith("stderr.") || name.equals("System.err")){return System.err;}
		return null;
	}

	/** Opens the replacement before closing the previous owned stream. */
	private static OutstreamReplacement replaceOutstream(OutstreamReplacement current, String name){
		try{
			final OutstreamReplacement replacement=parseOutstream(name);
			if(current.owned){current.outstream.close();}
			return replacement;
		}catch(FileNotFoundException e){
			e.printStackTrace();
			if(current.owned){current.outstream.close();}
			KillSwitch.kill("Unable to process argument outstream="+name);
			return current;
		}
	}

	/** Stream resolved from an outstream option and whether this constructor owns it. */
	private static final class OutstreamReplacement{
		OutstreamReplacement(PrintStream outstream_, boolean owned_){
			outstream=outstream_;
			owned=owned_;
		}

		/** Selected output stream. */
		final PrintStream outstream;
		/** True when the constructor opened and must close this stream on replacement. */
		final boolean owned;
	}
	
	/** Original argument array reference, after any in-place normalization. */
	public final String[] original;
	/** Arguments remaining after recognized pre-parser options are removed. */
	public final String[] args;
	/**
	 * Selected output stream for status and version messages. File and null streams
	 * are constructor-created; default and explicit System streams are borrowed.
	 * The caller must close the final constructor-created stream; borrowed streams
	 * retain their original ownership.
	 */
	public final PrintStream outstream;
	/** Always false after construction; recognized help may exit when autoExit is enabled. */
	public final boolean help;
	/** True when a config file expanded the original arguments. */
	public final boolean config;
	/** True when at least one Java flag was removed. */
	public final boolean jflag;
	/** True when JSON status output is enabled. */
	public final boolean json;
	/** Number of leading hyphens removed from non-Java arguments. */
	public final int hyphens;
	/** Parsed proxy port from {@code proxyport}, or null when unset. */
	public String proxyport=null;
	/** Parsed proxy host from {@code proxyhost}, or null when unset. */
	public String proxyhost=null;
	/** JSON status object; populated only when {@link #json} is true. */
	public JsonObject jsonObject; 

	/** Process-global control for command-line echoing. */
	public static boolean printExecuting=true;
	/** Process-global control for startup status output. */
	public static boolean silent=false;
	
}
