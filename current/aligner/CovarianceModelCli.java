package aligner;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Locale;

import dna.Data;
import fileIO.FileFormat;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;

/** Command-line options and preflight checks shared by the three CM scorers. */
final class CovarianceModelCli {

	enum Mode {CYK, SEARCH, SCORE_ONLY}

	CovarianceModelCli(String[] args, Class<?> caller, Mode mode_){
		mode=mode_;
		maxCells=(mode==Mode.SEARCH ? 200000000 : 50000000);
		preParser=new PreParser(args, System.err, caller, false, true, true, false,
			(filtered, redirects)->parseAndValidate(filtered, redirects, args));
	}

	private void parseAndValidate(String[] args, String[] redirects, String[] original){
		for(String arg:args){
			final int eq=arg.indexOf('=');
			require(eq>0, "Expected flag=value");
			final String key=arg.substring(0, eq).toLowerCase(Locale.ROOT), value=arg.substring(eq+1);
			if(key.equals("model")){model=value;}
			else if(key.equals("maxcells")){maxCells=Parse.parseKMG(value);}
			else if(mode!=Mode.SEARCH && key.equals("local")){local=Parse.parseBoolean(value);}
			else if(mode!=Mode.SCORE_ONLY && key.equals("trace")){trace=value;}
			else if(mode!=Mode.SCORE_ONLY && key.equals("coordinates")){coordinates=value;}
			else if(mode==Mode.SEARCH && key.equals("ties")){ties=value;}
			else if(mode==Mode.SEARCH && key.equals("maxwindow")){maxWindow=Parse.parseIntKMG(value);}
			else{require(parser.parse(arg, key, value), "Unknown argument: "+key);}
		}
		require(model!=null && parser.in1!=null && parser.out1!=null, "Bind model=, in= and out=");
		require(mode==Mode.SCORE_ONLY || trace!=null && coordinates!=null, "Bind trace= and coordinates=");
		require(mode!=Mode.SEARCH || ties!=null && maxWindow>0, "Bind ties= and positive maxwindow=");
		Shared.setThreads(1);

		final ArrayList<Destination> data=new ArrayList<Destination>();
		try{
			add(data, input(model, fileFormatName(model)));
			add(data, input(parser.in1, fileFormatName(parser.in1)));
			// Parser.parseConfig expands one level. TextFile normalizes slashes without trimming.
			for(String arg:original){
				if(arg!=null && arg.regionMatches(true, 0, "config=", 0, 7)){
					for(String path:arg.substring(7).split(",")){
						data.add(input("config="+path, path.replace('\\', '/')));
					}
				}
			}
			for(String name:new String[]{parser.out1, trace, coordinates, ties}){
				if(name!=null){add(data, output(name));}
			}
			checkDiagnostics(data, redirects);
		}catch(IOException e){
			throw new IllegalArgumentException("Could not compare input/output destinations", e);
		}
	}

	private static Destination input(String arg, String name) throws IOException {
		File file=new File(name);
		if(!file.exists() && !name.startsWith("jar:")){
			final String lower=name.toLowerCase(Locale.ROOT);
			if(lower.equals("stdin") || lower.startsWith("stdin.")){
				return new Destination(arg, System.in, null, null);
			}
			if(name.indexOf('/')<0 && Data.ROOT_CURRENT!=null){
				final File bundled=new File(Data.ROOT_CURRENT, name);
				if(bundled.exists()){file=bundled;}
			}
		}
		return new Destination(arg, null, file.getCanonicalFile(), null);
	}

	private static Destination output(String arg) throws IOException {
		final String name=fileFormatName(arg);
		final PrintStream stream=rawOutputStream(name);
		final File raw=(stream==null ? outputFile(name.replace('|', '_')) : null);
		// Optional codec backends can open a literal path instead of the raw writer.
		final File alternate=(!FileFormat.testOutput(name, FileFormat.TEXT, null, true, true, false, false).raw()
				&& (stream==System.err || name.indexOf('|')>=0) ? outputFile(name) : null);
		return new Destination(arg, stream, raw, alternate);
	}

	private static String fileFormatName(String name){
		final String normalized=name.trim().replace('\\', '/');
		require(!normalized.isEmpty(), "Empty CM input/output path");
		return normalized;
	}

	/** The raw writer recognizes these case-sensitive names before opening files. */
	private static PrintStream rawOutputStream(String name){
		if(name.equals("stdout") || name.startsWith("stdout.")){return System.out;}
		if(name.equals("stderr") || name.startsWith("stderr.")){return System.err;}
		return null;
	}

	private static File outputFile(String name) throws IOException {
		final File file=new File(name);
		for(Path path=file.toPath().toAbsolutePath(); path!=null; path=path.getParent()){
			if(Files.isSymbolicLink(path) && !Files.exists(path)){
				throw new IllegalArgumentException("Output uses an unresolved symbolic link: "+name);
			}
		}
		return file.getCanonicalFile();
	}

	private static void checkDiagnostics(ArrayList<Destination> data, String[] redirects) throws IOException {
		if(redirects.length==0){
			checkDistinct(data, new Destination("default diagnostics", System.err, null, null));
			return;
		}
		for(int i=0; i<redirects.length; i++){
			final String name=redirects[i];
			if(name==null || name.equalsIgnoreCase("null")){continue;}
			final PrintStream stream=PreParser.diagnosticStandardStream(name);
			// Every diagnostic file is opened, but only the final borrowed stream is written.
			if(stream==null){checkDistinct(data, new Destination("outstream="+name, null, outputFile(name), null));}
			else if(i==redirects.length-1){checkDistinct(data, new Destination("outstream="+name, stream, null, null));}
		}
	}

	private static void add(ArrayList<Destination> data, Destination destination) throws IOException {
		checkDistinct(data, destination);
		data.add(destination);
	}

	private static void checkDistinct(ArrayList<Destination> data, Destination destination) throws IOException {
		for(Destination prior:data){
			if(destination.aliases(prior)){
				throw new IllegalArgumentException("Input/output paths must differ: "+prior.arg+" and "+destination.arg);
			}
		}
	}

	private static boolean sameFile(File a, File b) throws IOException {
		return a!=null && b!=null && (a.equals(b) ||
				(a.exists() && b.exists() && Files.isSameFile(a.toPath(), b.toPath())));
	}

	private static final class Destination {
		Destination(String arg_, Object stream_, File file_, File alternate_){
			arg=arg_;stream=stream_;file=file_;alternate=alternate_;
		}

		boolean aliases(Destination other) throws IOException {
			return (stream!=null && stream==other.stream) || sameFile(file, other.file) ||
				sameFile(alternate, other.file) || sameFile(file, other.alternate) || sameFile(alternate, other.alternate);
		}

		final String arg;
		final Object stream;
		final File file, alternate;
	}

	private static void require(boolean ok, String why){if(!ok){throw new IllegalArgumentException(why);}}

	final Parser parser=new Parser();
	final PreParser preParser;
	private final Mode mode;
	String model, trace, coordinates, ties;
	long maxCells;
	int maxWindow;
	boolean local;
}
