package jgi;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Locale;

import fileIO.FileFormat;
import fileIO.ReadWrite;
import fileIO.TextStreamWriter;
import parse.Parse;
import parse.Parser;
import parse.PreParser;
import shared.Shared;
import shared.Timer;
import shared.Tools;

/**
 * Converts one sequential or interleaved PHYLIP alignment to FASTA, using
 * fixed-width or whitespace-delimited names. Checks dimensions before writing.
 * Output honors overwrite and append settings; append takes precedence.
 *
 * @author Brian Bushnell
 * @date Oct 3, 2014
 */
public class PhylipToFasta{

	/**
	 * Runs conversion and finalizes diagnostics after normal or exceptional processing.
	 * Shared.closeStream preserves System.out and System.err.
	 * The constructor handles diagnostic cleanup if it does not return successfully.
	 * @param args Command-line options and supported positional input/output names
	 */
	public static void main(String[] args){
		Timer t=new Timer();
		PhylipToFasta x=new PhylipToFasta(args);
		try{
			x.process(t);
		}finally{
			//JGI-162: close adopted diagnostics on every exit, preserving System streams.
			Shared.closeStream(x.outstream);
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Parses options, adopts diagnostics, and prepares input and output descriptors.
	 * Enables external gzip support and applies shared quality settings. Copies parsed
	 * input/output names and overwrite/append flags, requires an input name, and performs
	 * output preflight before descriptor creation. On unsuccessful construction, calls
	 * Shared.closeStream, preserving System.out and System.err.
	 * @param args Command-line options and supported positional filenames
	 */
	public PhylipToFasta(String[] args){
		boolean success=false;
		try{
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
				//JGI-159: preserve complete values, but retain the old empty-value null behavior.
				final int equals=arg.indexOf('=');
				String a=(equals<0 ? arg : arg.substring(0, equals)).toLowerCase();
				String b=(equals<0 || equals==arg.length()-1 ? null : arg.substring(equals+1));

				if(a.equals("layout")){
					layout=parseMode(Layout.class, b);
				}else if(a.equals("names")){
					names=parseMode(Names.class, b);
				}else if(a.equals("dot")){
					dots=parseMode(Dots.class, b);
				}else if(parser.parse(arg, a, b)){
					//do nothing
				}else if(a.equals("verbose")){
					verbose=Parse.parseBoolean(b);
					ReadWrite.verbose=verbose;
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
				Parser.processQuality();

				in1=parser.in1;

				out1=parser.out1;
				//JGI-158: parsing these flags is not enough; the output descriptor needs them.
				overwrite=parser.overwrite;
				append=parser.append;
			}

			if(in1==null){throw new RuntimeException("Error - at least one input file is required.");}

			if(out1!=null && out1.equalsIgnoreCase("null")){out1=null;}

			if(!Tools.testOutputFiles(overwrite, append, false, out1)){
				outstream.println((out1==null)+", "+out1);
				throw new RuntimeException("\n\noverwrite="+overwrite+"; Can't write to output files "+out1+"\n");
			}

			ffout1=FileFormat.testOutput(out1, FileFormat.FASTA, null, true, overwrite, append, false);

			ffin1=FileFormat.testInput(in1, FileFormat.PHYLIP, ".phylip", true, true);
			success=true;
		}finally{
			//The caller cannot close our adopted diagnostics if construction does not return.
			if(!success){Shared.closeStream(outstream);}
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------           Methods            ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Reads and validates one alignment before opening its FASTA output.
	 * Buffers the complete alignment in memory.
	 * Closes owned input and decoder resources before writing, leaving borrowed
	 * {@code System.in} open. When FASTA output is configured, waits for its
	 * writer and reports any writer error at the final check.
	 * Reports record and base counts in the final summary.
	 * @param t Timer stopped when conversion reaches its final summary
	 * @throws RuntimeException If input reading or closure fails, or the writer reports an error
	 */
	void process(Timer t){
		final Alignment alignment;
		try(final InputStream input=ReadWrite.getManagedInputStream(ffin1.name(), true, ffin1.allowSubprocess());
			final BufferedReader reader=new BufferedReader(new InputStreamReader(input), 32768)){
			alignment=readAlignment(reader);
		}catch(final IOException e){
			throw new RuntimeException("Error reading or closing "+ffin1.name(), e);
		}
		final int reads=alignment.ids.length;
		final long bases=(long)reads*alignment.seqs[0].length();
		if(ffout1!=null){
			TextStreamWriter tsw=new TextStreamWriter(ffout1);
			tsw.start();
			for(int i=0; i<reads; i++){
				tsw.println(">"+alignment.ids[i]);
				tsw.println(alignment.seqs[i]);
			}
			errorState|=tsw.poisonAndWait();
		}
		t.stop();
		outstream.println(Tools.timeReadsBasesProcessed(t, reads, bases, 8));

		if(errorState){
			throw new RuntimeException(getClass().getName()+" terminated in an error state; the output may be corrupt.");
		}
	}

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	private enum Layout {AUTO, SEQUENTIAL, INTERLEAVED}
	private enum Names {AUTO, STRICT, RELAXED}
	private enum Dots {KEEP, MATCH, GAP}

	private Layout layout=Layout.AUTO;
	private Names names=Names.AUTO;
	private Dots dots=Dots.KEEP;

	private static <T extends Enum<T>> T parseMode(Class<T> type, String value){
		if(value!=null){
			try{return Enum.valueOf(type, value.toUpperCase(Locale.ROOT));}
			catch(IllegalArgumentException ignored){}
		}
		throw new IllegalArgumentException("Invalid "+type.getSimpleName()+" setting '"+value+
			"'; expected one of "+java.util.Arrays.toString(type.getEnumConstants()));
	}

	private Alignment readAlignment(BufferedReader reader) throws IOException{
		//The first logical line gives the taxon and site counts, optionally followed by I or S.
		String header=nextLogicalLine(reader); //first line is some numbers
		String[] fields=(header==null ? new String[0] : header.trim().split("\\s+"));
		if(fields.length<2 || fields.length>3){
			throw new IllegalArgumentException("Expected a PHYLIP header with taxon and site counts and optional I/S.");
		}
		final int taxa=Integer.parseInt(fields[0]), sites=Integer.parseInt(fields[1]);
		if(taxa<1 || sites<0){throw new IllegalArgumentException("Invalid PHYLIP dimensions: "+header);}
		Layout requested=layout;
		if(fields.length==3){
			Layout hint;
			if("I".equalsIgnoreCase(fields[2])){hint=Layout.INTERLEAVED;}
			else if("S".equalsIgnoreCase(fields[2])){hint=Layout.SEQUENTIAL;}
			else{throw new IllegalArgumentException("Unknown PHYLIP layout indicator: "+fields[2]);}
			if(layout!=Layout.AUTO && layout!=hint){throw new IllegalArgumentException("Layout conflicts with PHYLIP header: "+header);}
			requested=hint;
		}
		ArrayList<String> lines=new ArrayList<String>();
		for(String line=nextLogicalLine(reader); line!=null; line=nextLogicalLine(reader)){lines.add(line);}
		if(lines.size()<taxa){throw new IllegalArgumentException("Too few records for "+taxa+" PHYLIP taxa.");}

		Alignment result=null;
		for(Names style : Names.values()){
			if(style==Names.AUTO || (names!=Names.AUTO && names!=style)){continue;}
			for(Layout order : Layout.values()){
				if(order==Layout.AUTO || (requested!=Layout.AUTO && requested!=order)){continue;}
				// A single line per taxon has the same meaning under either layout.
				if(requested==Layout.AUTO && order==Layout.INTERLEAVED && lines.size()==taxa){continue;}
				for(int labeled=0; labeled<=1; labeled++){
					if(labeled==1 && (order!=Layout.INTERLEAVED || lines.size()==taxa)){break;}
					Alignment candidate=parseAlignment(lines, taxa, sites, style, order, labeled==1);
					if(candidate==null){continue;}
					if(result!=null && !result.sameAs(candidate)){
						throw new IllegalArgumentException("Ambiguous PHYLIP alignment; specify layout=sequential or interleaved and names=strict or relaxed.");
					}
					result=candidate;
				}
			}
		}
		if(result==null){
			throw new IllegalArgumentException("PHYLIP records do not match the declared "+taxa+" taxa and "+sites+" sites.");
		}
		if(dots!=Dots.KEEP){result.convertDots(dots);}
		return result;
	}

	/** Tries one dialect; a mismatch allows autodetection to try the next. */
	private static Alignment parseAlignment(ArrayList<String> lines, int taxa, int sites, Names style,
			Layout order, boolean repeatedNames){
		Alignment result=new Alignment(taxa);
		int taxon=0;
		for(int i=0; i<lines.size(); i++){
			String line=lines.get(i);
			boolean first=result.ids[taxon]==null;
			int start=0;
			if(first || repeatedNames){
				if(style==Names.STRICT){
					if(line.length()<10){return null;}
					start=10;
				}else{
					while(start<line.length() && Character.isWhitespace(line.charAt(start))){start++;}
					while(start<line.length() && !Character.isWhitespace(line.charAt(start))){start++;}
				}
				String name=line.substring(0, start).trim();
				if(name.isEmpty()){return null;}
				if(first){result.ids[taxon]=name;}
				else if(!result.ids[taxon].equals(name)){return null;}
			}
			StringBuilder seq=result.seqs[taxon];
			for(int pos=start; pos<line.length(); pos++){
				char c=line.charAt(pos);
				if(Character.isWhitespace(c) || (c>='0' && c<='9')){continue;}
				if(!Character.isLetter(c) && c!='-' && c!='?' && c!='*' && c!='.'){return null;}
				if(seq.length()>=sites){return null;}
				seq.append(c);
			}
			if(order==Layout.INTERLEAVED){
				if(taxon>0 && seq.length()!=result.seqs[0].length()){return null;}
				if(++taxon==taxa){
					taxon=0;
					if(seq.length()==sites && i+1<lines.size()){return null;}
				}
			}else if(seq.length()==sites && ++taxon==taxa){
				if(i+1!=lines.size()){return null;}
				break;
			}
		}
		for(int i=0; i<taxa; i++){
			if(result.ids[i]==null || result.seqs[i].length()!=sites){return null;}
		}
		return result;
	}

	private static class Alignment{
		Alignment(int taxa){
			ids=new String[taxa];
			seqs=new StringBuilder[taxa];
			for(int i=0; i<taxa; i++){seqs[i]=new StringBuilder();}
		}

		boolean sameAs(Alignment other){
			if(!java.util.Arrays.equals(ids, other.ids)){return false;}
			for(int i=0; i<seqs.length; i++){
				for(int j=0; j<seqs[i].length(); j++){
					if(seqs[i].charAt(j)!=other.seqs[i].charAt(j)){return false;}
				}
			}
			return true;
		}

		void convertDots(Dots mode){
			for(int i=0; i<seqs.length; i++){
				StringBuilder seq=seqs[i];
				for(int j=0; j<seq.length(); j++){
					if(seq.charAt(j)!='.'){continue;}
					if(mode==Dots.MATCH && i==0){throw new IllegalArgumentException("A match dot in the first taxon has no reference at site "+(j+1));}
					seq.setCharAt(j, mode==Dots.GAP ? '-' : seqs[0].charAt(j));
				}
			}
		}

		final String[] ids;
		final StringBuilder[] seqs;
	}

	/**
	 * Returns the next retained line without trimming its contents.
	 * Skips empty lines and lines with Character.isWhitespace endpoints whose
	 * String.trim result is empty, preserving the existing blank-line predicate.
	 * @param reader Reader to advance; this method does not close it
	 * @return Untrimmed retained line, or null at end of input
	 * @throws IOException If reading a line fails
	 */
	private static String nextLogicalLine(final BufferedReader reader) throws IOException{
		String line;
		while((line=reader.readLine())!=null){
			if(line.length()==0){continue;}
			if(Character.isWhitespace(line.charAt(0)) && Character.isWhitespace(line.charAt(line.length()-1))
					&& line.trim().length()==0){continue;}
			return line;
		}
		return null;
	}

	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Input path retained from parsed options. */
	private String in1=null;

	/** Nullable output path used for preflight and descriptor creation. */
	private String out1=null;

	/** Input descriptor used to open the managed input stream. */
	private final FileFormat ffin1;
	/** Output descriptor; a null value suppresses writing. */
	private final FileFormat ffout1;

	/** Diagnostics passed to Shared.closeStream after processing or unsuccessful construction. */
	private PrintStream outstream=System.err;
	/** Shared verbose flag; parsing verbose also updates ReadWrite.verbose. */
	public static boolean verbose=false;
	/** Accumulated writer error flag, checked before process returns successfully. */
	public boolean errorState=false;
	/** Whether output preflight and descriptor creation allow replacement. */
	private boolean overwrite=true;
	/** Whether output preflight and the descriptor request appending. */
	private boolean append=false;

}
