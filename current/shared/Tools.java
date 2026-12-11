package shared;

import java.io.File;
import java.io.PrintStream;
import java.io.PrintWriter;
import java.io.StringWriter;
import java.math.BigInteger;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Collection;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.atomic.AtomicIntegerArray;
import java.util.concurrent.atomic.AtomicLongArray;
import java.util.regex.Pattern;

import dna.AminoAcid;
import dna.Data;
import fileIO.ByteFile;
import fileIO.FileFormat;
import fileIO.ReadWrite;
import map.IntHashSet;
import parse.Parse;
import simd.Vector;
import stream.Read;
import stream.ReadInputStream;
import stream.SamLine;
import stream.SiteScore;
import structures.ByteBuilder;
import structures.CoverageArray;
import structures.DoubleList;
import structures.IntList;
import structures.Point;

/**
 * Collection of utility methods for bioinformatics file handling and data processing.
 * Provides string formatting, file validation, numeric utilities, character classification,
 * and sequence processing functions used throughout BBTools.
 * @author Brian Bushnell
 */
public final class Tools{
	
	/**
	 * Test method for weighted average calculations.
	 * Generates random arrays and compares weighted vs simple mean calculations.
	 * @param args Command-line arguments (unused)
	 */
	public static void main(String[] args){
		
		long[] array=new long[1000];
		for(int i=0; i<10; i++){
			for(int j=0; j<array.length; j++){
				array[j]=(int)Math.round((Math.random()*100));
			}
			System.err.println(Tools.format("%.2f",weightedAverage(array)));
			System.err.println(Tools.format("%.2f",mean(array)));
			//				System.err.println(Tools.format("%.2f",median(array)));
			Arrays.sort(array);
			System.err.println(Tools.format("%.2f",weightedAverage(array)));
			System.err.println(Tools.format("%.2f",mean(array)));
//			System.err.println(Arrays.toString(array));
			System.err.println("\n");
		}
		
	}
	
	/**
	 * Locale-safe string formatting using ROOT locale.
	 * Ensures consistent number formatting across different system locales.
	 *
	 * @param s Format string with placeholders
	 * @param args Arguments to substitute into format string
	 * @return Formatted string using ROOT locale
	 */
	public static final String format(String s, Object...args){
		return String.format(Locale.ROOT, s, args);
	}
	
	/**
	 * Creates pluralized form of a noun based on count.
	 * Adds 's' suffix for counts other than 1.
	 *
	 * @param s Base noun to pluralize
	 * @param count Number to determine singular/plural form
	 * @return String in format "count noun" or "count nouns"
	 */
	public static String plural(String s, int count){
		return count+" "+(count==1 ? s : s+"s");
	}
	
	/** Fits y=intercept+slope*x over the populated x-coordinate prefix.
	 * Does not mutate either list. Empty or zero-variance inputs have no unique
	 * finite fit; the arithmetic may return NaN or infinity without rejecting them.
	 * Historical note by Brian: this function was mostly written by a 2024 AI,
	 * then modified by him.
	 * @param xcoords Non-null x coordinates; size determines the sample count
	 * @param ycoords Non-null y coordinates containing at least xcoords.size values
	 * @return New two-element array containing intercept, then slope */
	public static double[] linearRegression(DoubleList xcoords, DoubleList ycoords){
		int n=xcoords.size;
		double sumX=0;
		double sumY=0;
		double sumXY=0;
		double sumXX=0;

		for(int i=0; i<n; i++){
			final double x=xcoords.get(i), y=ycoords.get(i);
			sumX+=x;
			sumY+=y;
			sumXY+=x*y;
			sumXX+=x*x;
		}

		double b=(n*sumXY-sumX*sumY)/(n*sumXX-sumX*sumX);
		double a=(sumY-b*sumX)/n;

		return new double[] {a, b};
	}
	
	/** Fits y=intercept+slope*x over a fractional interval of the supplied order.
	 * Uses indices [round(lowFraction*size),round(highFraction*size)); no sorting
	 * or mutation occurs. Sort first if the interval is intended to exclude ordered
	 * outliers. Empty selections or constant x values may yield NaN or infinity.
	 * Historical note by Brian: based on the requested AI version, with his limits added.
	 * @param list Non-null list of non-null points in the desired selection order
	 * @param lowFraction Inclusive lower fraction, from zero through highFraction
	 * @param highFraction Exclusive upper fraction, no greater than one
	 * @return New two-element array containing intercept, then slope */
	public static double[] linearRegression(List<Point> list, double lowFraction, double highFraction){
		int n0=list.size();
		double sumX=0;
		double sumY=0;
		double sumXY=0;
		double sumXX=0;

		final int minIndex, maxIndex;
		minIndex=(int)Math.round(lowFraction*n0);
		maxIndex=(int)Math.round(highFraction*n0);
		int n=maxIndex-minIndex;//FIXED [shared/Tools#001]: was +1, but the loop sums [minIndex,maxIndex) = (maxIndex-minIndex) points; n must equal that count for the least-squares formula.
		
		for(int i=minIndex; i<maxIndex; i++){
			final Point p=list.get(i);
			final double x=p.x, y=p.y;
			sumX+=x;
			sumY+=y;
			sumXY+=x*y;
			sumXX+=x*x;
		}

		final double b=(n*sumXY-sumX*sumY)/(n*sumXX-sumX*sumX);
		final double a=(sumY-b*sumX)/n;

		return new double[] {a, b};
	}
	
	/**
	 * Loads integers from comma-delimited string or files into a hash set.
	 * Removes duplicates and provides fast lookup capability.
	 * @param numbers Comma-delimited integers or filenames containing integers
	 * @return IntHashSet containing unique integers, or null if input is empty
	 */
	public static IntHashSet loadIntSet(String numbers){
		IntList list=loadIntegers(numbers);
		if(list==null || list.isEmpty()){return null;}
		IntHashSet set=new IntHashSet((int)((list.size*5L)/4));
		set.addAll(list);
		return set;
	}
	
	/** Loads comma-separated nonnegative integer literals or existing file paths.
	 * Files normally contain one integer per line; a line that fails integer
	 * parsing is retried as a comma-separated specification. Retains duplicates
	 * and input order. File read/close failures are reported to the caller.
	 * @param numbers Specification, or null
	 * @return New list containing the loaded values, or null for a null specification */
	public static IntList loadIntegers(String numbers){
		return loadIntegers(numbers, null);
	}
	
	/**
	 * Recursively loads integers from comma-delimited string or files.
	 * Handles mixed input of direct numbers and filenames.
	 *
	 * @param numbers Comma-delimited integers or filenames
	 * @param list Existing list to append to, or null to create new
	 * @return IntList with loaded integers appended
	 */
	private static IntList loadIntegers(String numbers, IntList list){
		if(numbers==null){return list;}
		if(list==null){list=new IntList();}
		String[] array=commaPattern.split(numbers);
		for(String s : array){
			if(Tools.isDigit(s.charAt(0)) && Tools.isDigit(s.charAt(s.length()-1))){
				final int x=Integer.parseInt(s);
				list.add(x);
			}else if(new File(s).exists()){
				ByteFile tf=ByteFile.makeByteFile(s, false);
				Throwable failure=null;
				try{
					for(byte[] line=tf.nextLine(); line!=null; line=tf.nextLine()){
						try{
							list.add(Parse.parseInt(line, 0));
						}catch(Throwable e){//In case there is a comma-delimited line in the file
							loadIntegers(new String(line), list);
						}
					}
				}catch(RuntimeException | Error e){
					failure=e;
					throw e;
				}finally{
					if(tf.close()){
						final RuntimeException error=new RuntimeException("Error reading integer list from "+s);
						if(failure!=null){failure.addSuppressed(error);}
						else{throw error;}
					}
				}
			}else{
				assert(false) : "Invalid number or file "+s;
			}
		}
		return list;
	}

	/**
	 * Checks if input file exists or is a special input name.
	 * Recognizes "stdin" and "stdin.X" as valid inputs.
	 * @param fname Filename to check
	 * @return true if file exists or is stdin, false otherwise
	 */
	public static boolean existsInput(String fname){
		if(fname==null){return false;}
		if(fname.equalsIgnoreCase("stdin") || fname.startsWith("stdin.")){return true;}
		File f=new File(fname);
		return f.exists();
	}

	/** Checks for permission to read files, and input name collisions. */
	public static boolean testOutputFiles(boolean overwrite, boolean append, boolean allowDuplicates, ArrayList<String>...args){
		if(args==null || args.length==0){return true;}
		ArrayList<String> list=new ArrayList<String>();
		for(ArrayList<String> als : args){
			if(als!=null){
				list.addAll(als);
			}
		}
		return testOutputFiles(overwrite, append, allowDuplicates, list.toArray(new String[list.size()]));
	}
	
	/** Checks for permission to overwrite files, and output name collisions. */
	public static boolean testOutputFiles(boolean overwrite, boolean append, boolean allowDuplicates, String...args){
		if(args==null || args.length==0){return true;}
		HashSet<String> set=new HashSet<String>(args.length*2);
		int terms=0;
		for(String s : args){
			if(s!=null){
				if(isOutputFileName(s)){
					terms++;
					
					if(!overwrite && !append && new File(s).exists()){
						assert(overwrite) : "File "+s+" exists and overwrite=false";
						return false;
					}
					
					if(!allowDuplicates && set.contains(s)){
						assert(false) : "Duplicate file "+s+" was specified for multiple output streams.";
						return false;
					}
					
					set.add(s);
				}
			}
		}
		return true;
	}
	
	/** Checks for permission to read files, and input name collisions. */
	@SafeVarargs
	public static boolean testInputFiles(boolean allowDuplicates, boolean throwException, ArrayList<String>...args){
		if(args==null || args.length==0){return true;}
		ArrayList<String> list=new ArrayList<String>();
		for(ArrayList<String> als : args){
			if(als!=null){
				list.addAll(als);
			}
		}
		return testInputFiles(allowDuplicates, throwException, list.toArray(new String[list.size()]));
	}
	
	/** Checks for permission to read files, and input name collisions. */
	public static boolean testInputFiles(boolean allowDuplicates, boolean throwException, String[]...args){
		if(args==null || args.length==0){return true;}
		for(String[] s : args){
			if(!testInputFiles(allowDuplicates, throwException, s)){return false;}
		}
		return true;
	}
	
	/** Checks for permission to read files, and input name collisions. */
	public static boolean testInputFilesALA(boolean allowDuplicates, boolean throwException, ArrayList<String> list1, ArrayList<String> list2, String...args){
		ArrayList<String> list3=new ArrayList<String>();
		if(list1!=null){list3.addAll(list1);}
		if(list2!=null){list3.addAll(list2);}
		if(args!=null){for(String s : args){list3.add(s);}}
		return testInputFiles(allowDuplicates, throwException, list3.toArray(new String[0]));
	}
	
	/** Checks for permission to read files, and input name collisions. */
	public static boolean testInputFiles(boolean allowDuplicates, boolean throwException, String...args){
		if(args==null || args.length==0){return true;}
		HashSet<String> set=new HashSet<String>(args.length*2);
		int terms=0;
		for(String s : args){
			if(s!=null){
				String s2=s.toLowerCase();
				if(canRead(s)){
					terms++;
				}else{
					if(throwException){throw new RuntimeException("Can't read file '"+s+"'");}
					return false;
				}

				if(!allowDuplicates && set.contains(s2)){
					if(throwException){throw new RuntimeException("Duplicate file "+s+" was specified for multiple input streams.");}
					return false;
				}

				set.add(s2);
			}
		}
		return true;
	}

	/** Checks for permission to overwrite files, and output name collisions. */
	public static boolean testForDuplicateFilesALA(boolean throwException, ArrayList<String> list1, ArrayList<String> list2, String...args){
		ArrayList<String> list3=new ArrayList<String>();
		if(list1!=null){list3.addAll(list1);}
		if(list2!=null){list3.addAll(list2);}
		if(args!=null){for(String s : args){list3.add(s);}}
		return testForDuplicateFiles(throwException, list3.toArray(new String[0]));
	}
	
	/** Checks for permission to overwrite files, and output name collisions.
	 * @return True if no problems are detected */
	public static boolean testForDuplicateFiles(boolean throwException, String...args){
		if(args==null || args.length==0){return true;}
		HashSet<String> set=new HashSet<String>(args.length*2);
		int terms=0;
		for(String s0 : args){
			if(s0!=null){
				String s=s0.toLowerCase();
				terms++;
				if(set.contains(s) && !s.equals("stdout") && !s.startsWith("stdout.") && !s.equals("stderr") && !s.startsWith("stderr.")){
					if(throwException){throw new RuntimeException("File '"+s0+"' was specified multiple times.");}
					return false;
				}
				set.add(s);
			}
		}
		return true;
	}
	
	/**
	 * Determines if a file can be written given current permissions and settings.
	 * Handles special output names and existing file overwrite policies.
	 *
	 * @param s Filename to test for write capability
	 * @param overwrite Whether existing files can be overwritten
	 * @return true if file can be written, false otherwise
	 */
	public static final boolean canWrite(String s, boolean overwrite){
		if(isNullFileName(s) || isSpecialOutputName(s)){return true;}
		File f=new File(s);
		if(f.exists()){return overwrite && f.canWrite();}
		return true;
	}
	
//	public static final boolean outputDestinationExists(String s){
//		if(isNullFileName(s)){return false;}
//		if(isSpecialOutputName(s)){return false;}
//		File f=new File(s);
//		return f.exists();
//	}
	
	/**
	 * Determines if string represents a real output filename.
	 * Returns false for null filenames and special output names.
	 * @param s Filename to test
	 * @return true if s represents a real output file, false if null or special
	 */
	public static final boolean isOutputFileName(String s){
		return !(isNullFileName(s) || isSpecialOutputName(s));
	}
	
	/**
	 * Determines if filename represents null or empty output.
	 * Recognizes "null", "none", and whitespace-only strings.
	 * @param s Filename to test
	 * @return true if filename is null/empty, false otherwise
	 */
	public static final boolean isNullFileName(String s){
		if(s==null || s.equalsIgnoreCase("null") || s.equalsIgnoreCase("none")){return true;}
		for(int i=0; i<s.length(); i++){
			if(!Character.isWhitespace(s.charAt(i))){return false;}
		}
		return true;
	}
	
	/**
	 * Determines if filename represents special output stream.
	 * Recognizes stdout, stderr, /dev/null, and variants.
	 * @param s Filename to test
	 * @return true if filename is special output stream, false otherwise
	 */
	public static final boolean isSpecialOutputName(String s){
		if(s==null){return false;}
		s=s.toLowerCase();
		return s.equals("stdout") || s.equals("stderr") || s.equals("standardout") || s.equals("standarderr")
				|| s.equals("/dev/null") || s.startsWith("stdout.") || s.startsWith("stderr.");
	}
	
	/**
	 * Determines if filename represents special input stream.
	 * Recognizes stdin, standardin, and jar: protocol inputs.
	 * @param s Filename to test
	 * @return true if filename is special input stream, false otherwise
	 */
	public static final boolean isSpecialInputName(String s){
		if(s==null){return false;}
		s=s.toLowerCase();
		return s.equals("stdin") || s.equals("standardin") || s.startsWith("stdin.") || s.startsWith("jar:");
	}
	
	/**
	 * Determines if a file can be read.
	 * Handles special input names and regular file permissions.
	 * @param s Filename to test for read capability
	 * @return true if file can be read, false otherwise
	 */
	public static final boolean canRead(String s){
		if(s==null){return false;}
		if(isSpecialInputName(s)){return true;}
		File f=new File(s);
		return f.canRead();
	}

	/**
	 * Adds valid filenames to list after checking existence and special cases.
	 * Handles comma-separated lists and special filename patterns.
	 *
	 * @param b Filename or comma-separated list of filenames
	 * @param list ArrayList to add valid filenames to
	 * @return true if any files were successfully added, false otherwise
	 */
	public static boolean addFiles(String b, ArrayList<String> list){
		if(b==null){
			list.clear();
			return true;
		}
		
		boolean added=false;
		boolean failed=false;
		if(b.indexOf(',')>0){
			for(String s : b.split(",")){
				boolean x=addFiles(s, list);
				added|=x;
				failed|=!x;
			}
		}else{
			String s=b;
			if(b.indexOf('@')>0 && !new File(b).exists()){s=b.split("@")[0];}//What is this for?
			if(new File(s).exists() || s.equalsIgnoreCase("stdin") || s.toLowerCase().startsWith("stdin.")){
				list.add(b);
				return true;
			}else if(s.lastIndexOf('#')>0){//For pound replacement
				list.add(b);
				return true;
			}else{
				return false;
			}
		}
		return added&!failed;
	}
	
	/**
	 * Fills all positions in a 2D byte matrix with the specified value.
	 * @param matrix 2D byte array to fill
	 * @param b Value to fill matrix with
	 */
	public static void fill(byte[][] matrix, byte b){
		for(byte[] line : matrix){Arrays.fill(line, b);}
	}

	/**
	 * Copies values from source array to target array element by element.
	 * Arrays must be same length.
	 * @param target Destination array to fill
	 * @param source Source array to copy values from
	 */
	public static void fill(int[] target, int[] source){
		for(int i=0; i<target.length; i++){
			target[i]=source[i];
		}
	}

	/**
	 * Checks if integer array is sorted in ascending order.
	 * Returns true for null or single-element arrays.
	 * @param array Integer array to check
	 * @return true if array is sorted ascending, false otherwise
	 */
	public static boolean isSorted(final int[] array){
		if(array==null || array.length<2){return true;}
		for(int i=1; i<array.length; i++){
			if(array[i]<array[i-1]){return false;}
		}
		return true;
	}
	
	/**
	 * Attempts to fix file extensions by checking for compressed versions.
	 * Only operates if Shared.FIX_EXTENSIONS is enabled.
	 * @param fnames Array of filenames to process
	 * @return Array with potentially corrected extensions
	 */
	public static String[] fixExtension(String[] fnames){
		if(!Shared.FIX_EXTENSIONS){return fnames;}
		if(fnames==null){return fnames;}
		for(int i=0; i<fnames.length; i++){
			fnames[i]=fixExtension(fnames[i]);
		}
		return fnames;
	}
	
	/**
	 * Attempts to fix file extensions by checking for compressed versions.
	 * Only operates if Shared.FIX_EXTENSIONS is enabled.
	 * @param fnames ArrayList of filenames to process
	 * @return ArrayList with potentially corrected extensions
	 */
	public static ArrayList<String> fixExtension(ArrayList<String> fnames){
		if(!Shared.FIX_EXTENSIONS){return fnames;}
		if(fnames==null){return fnames;}
		for(int i=0; i<fnames.size(); i++){
			fnames.set(i,fixExtension(fnames.get(i)));
		}
		return fnames;
	}
	
	/**
	 * Attempts to fix single filename extension by checking for compressed versions.
	 * Tries removing .gz/.bz2 extensions or adding them to find existing files.
	 * @param fname Filename to process
	 * @return Filename with potentially corrected extension
	 */
	public static String fixExtension(String fname){
		if(!Shared.FIX_EXTENSIONS){return fname;}
		if(fname==null || fname.startsWith("stdin") || new File(fname).exists()){return fname;}
		final String[] suffixes=new String[] {".gz", ".bz2"};
		for(String suffix : suffixes){
			if(fname.endsWith(suffix)){
				String sub=fname.substring(0, fname.length()-suffix.length());
				if(new File(sub).exists()){return sub;}
				else{return fname;}
			}
		}
		for(String suffix : suffixes){
			String s=fname+suffix;
			if(new File(s).exists()){return s;}
		}
		return fname;
	}

	/**
	 * Right-pads a number with spaces to reach specified width.
	 * @param number Number to convert and pad
	 * @param pad Minimum width of resulting string
	 * @return Right-padded string representation of number
	 */
	public static String padRight(long number, int pad){
		String s=number+"";
		while(s.length()<pad){s=s+" ";}
		return s;
	}

	/**
	 * Right-pads a string with spaces to reach specified width.
	 * @param s String to pad
	 * @param pad Minimum width of resulting string
	 * @return Right-padded string
	 */
	public static String padRight(String s, int pad){
		while(s.length()<pad){s=s+" ";}
		return s;
	}

	/**
	 * Left-pads a number with spaces to reach specified width.
	 * @param number Number to convert and pad
	 * @param pad Minimum width of resulting string
	 * @return Left-padded string representation of number
	 */
	public static String padLeft(long number, int pad){
		String s=number+"";
		while(s.length()<pad){s=" "+s;}
		return s;
	}

	/**
	 * Left-pads a string with spaces to reach specified width.
	 * @param s String to pad
	 * @param pad Minimum width of resulting string
	 * @return Left-padded string
	 */
	public static String padLeft(String s, int pad){
		while(s.length()<pad){s=" "+s;}
		return s;
	}

	/**
	 * Formats large numbers with K/M/B/T/Q suffixes and left-pads result.
	 * Uses thresholds to convert to abbreviated forms when enabled.
	 *
	 * @param number Number to format and pad
	 * @param pad Minimum width of resulting string
	 * @return Formatted and padded number string
	 */
	public static String padKMB(long number, int pad){
		String s;
		if(Shared.OUTPUT_KMG){
			if(number<1000000){s=""+number;}
			else if(number<100000000){s=""+(number/1000)+"k";}
			else if(number<100000000000L){s=""+(number/1000000)+"m";}
			else if(number<100000000000000L){s=""+(number/1000000000)+"b";}
			else if(number<100000000000000000L){s=""+(number/1000000000000L)+"t";}
			else{s=""+(number/1000000000000000L)+"q";}
		}else{
			s=""+number;
		}
		while(s.length()<pad){s=" "+s;}
		return s;
	}
	
	/**
	 * Formats timing and throughput information for read/base processing.
	 * Combines timer display with calculated processing rates.
	 *
	 * @param t Timer containing elapsed execution time
	 * @param reads Number of reads processed
	 * @param bases Number of bases processed
	 * @param pad Padding width for number formatting
	 * @return Formatted timing and throughput string
	 */
	public static String timeReadsBasesProcessed(Timer t, long reads, long bases, int pad){
		return time(t, pad)+"\n"+readsBasesProcessed(t.elapsed, reads, bases, pad);
	}
	
	/**
	 * Formats timing and throughput information for ZMW/read/base processing.
	 * Includes Zero Mode Waveguide metrics for PacBio data processing.
	 *
	 * @param t Timer containing elapsed execution time
	 * @param ZMWs Number of ZMWs processed
	 * @param reads Number of reads processed
	 * @param bases Number of bases processed
	 * @param pad Padding width for number formatting
	 * @return Formatted timing and throughput string
	 */
	public static String timeZMWsReadsBasesProcessed(Timer t, long ZMWs, long reads, long bases, int pad){
		return time(t, pad)+"\n"+ZMWsReadsBasesProcessed(t.elapsed, ZMWs, reads, bases, pad);
	}
	
	/**
	 * Formats timing and throughput information for query/comparison processing.
	 * Used in alignment and comparison operations.
	 *
	 * @param t Timer containing elapsed execution time
	 * @param x Number of queries processed
	 * @param y Number of comparisons processed
	 * @param pad Padding width for number formatting
	 * @return Formatted timing and throughput string
	 */
	public static String timeQueriesComparisonsProcessed(Timer t, long x, long y, int pad){
		return time(t, pad)+"\n"+queriesComparisonsProcessed(t.elapsed, x, y, pad);
	}
	
	/**
	 * Formats timer information for display.
	 * @param t Timer to format
	 * @param pad Padding parameter (currently unused)
	 * @return Formatted timer string
	 */
	public static String time(Timer t, int pad){
		return ("Time:                         \t"+t);
	}
	
	/** Formats labeled read/base counts in a new builder, supplying a colon if needed.
	 * @param term Label preceding the counts
	 * @param reads Read count to display
	 * @param bases Base count to display
	 * @param pad1 Minimum output width through the read count
	 * @param pad2 Minimum width from the end of the read unit through the base count
	 * @return New builder containing counts and singular/plural units */
	public static ByteBuilder typeReadsBases(String term, long reads, long bases, int pad1, int pad2){
		ByteBuilder bb=new ByteBuilder();
		bb.append(term);
		if(!Tools.endsWith(term, ':')){bb.append(':');}
		int len1=Long.toString(reads).length();
		int len2=Long.toString(bases).length();
		while(bb.length+len1<pad1){bb.space();}
		bb.append(reads).append(reads==1 ? " read " : " reads");
		int len1b=bb.length;
		while(bb.length-len1b+len2<pad2){bb.space();}
		bb.append(bases).append(bases==1 ? " base" : " bases");
		return bb;
	}

	/** Formats selected counts and percentages of positive totals in a new builder.
	 * Omits a percentage when its total is nonpositive. Percentage formatting uses
	 * the JVM default locale, unlike {@link #format(String, Object[])}.
	 * @param term Label preceding the counts
	 * @param reads Total reads, used as the percentage denominator
	 * @param reads2 Selected reads to display
	 * @param bases Total bases, used as the percentage denominator
	 * @param bases2 Selected bases to display
	 * @param pad1 Minimum output width through the selected read count
	 * @param pad2 Width from the read unit through the base count, including read-percentage text
	 * @return New builder containing selected counts and available percentages */
	public static ByteBuilder typeReadsBases(String term, long reads, long reads2, long bases, long bases2, int pad1, int pad2){
		ByteBuilder bb=new ByteBuilder();
		bb.append(term);
		if(!Tools.endsWith(term, ':')){bb.append(':');}
		String readPct=(reads>0) ? String.format(" (%.2f%%)", reads2*100.0/reads) : "";
		String basePct=(bases>0) ? String.format(" (%.2f%%)", bases2*100.0/bases) : "";
		int len1=Long.toString(reads2).length();
		while(bb.length+len1<pad1){bb.space();}
		bb.append(reads2);
		bb.append(reads2==1 ? " read" : " reads");
		int posAfterReads=bb.length;
		bb.append(readPct);
		// Base padding starts at the read unit, before its percentage text.
		int len2=Long.toString(bases2).length();
		while(bb.length-posAfterReads+len2<pad2){bb.space();}
		bb.append(bases2);
		bb.append(bases2==1 ? " base" : " bases");
		bb.append(basePct);
		return bb;
	}
	
	/**
	 * Calculates and formats processing throughput for reads and bases.
	 * Computes rates per second based on elapsed nanoseconds.
	 *
	 * @param elapsed Elapsed time in nanoseconds
	 * @param reads Number of reads processed
	 * @param bases Number of bases processed
	 * @param pad Padding width for number formatting
	 * @return Formatted throughput statistics
	 */
	public static String readsBasesProcessed(long elapsed, long reads, long bases, int pad){
		double rpnano=reads/(double)elapsed;
		double bpnano=bases/(double)elapsed;

		String rstring=padKMB(reads, pad);
		String bstring=padKMB(bases, pad);
		StringBuilder sb=new StringBuilder();
		sb.append("Reads Processed:    ").append(rstring).append(Tools.format(" \t%.2fk reads/sec", rpnano*1000000)).append('\n');
		sb.append("Bases Processed:    ").append(bstring).append(Tools.format(" \t%.2fm bases/sec", bpnano*1000));
		return sb.toString();
	}
	
	/**
	 * Formats arbitrary count statistics with consistent spacing.
	 * Creates aligned output for various counted items.
	 *
	 * @param things Description of items being counted
	 * @param amt Number of items processed
	 * @param pad Padding width for number formatting
	 * @return Formatted count string with consistent alignment
	 */
	public static String things(String things, long amt, int pad){
		String rstring=padKMB(amt, pad);
		StringBuilder sb=new StringBuilder();
		sb.append(things).append(": ");
		while(sb.length()<"Reads Processed:    ".length()){sb.append(' ');}//dif could be added to pad instead
		return sb.append(rstring).toString();
	}
	
	/**
	 * Calculates and formats processing throughput for ZMWs, reads, and bases.
	 * Specialized for PacBio data processing with ZMW metrics.
	 *
	 * @param elapsed Elapsed time in nanoseconds
	 * @param ZMWs Number of ZMWs processed
	 * @param reads Number of reads processed
	 * @param bases Number of bases processed
	 * @param pad Padding width for number formatting
	 * @return Formatted throughput statistics including ZMW rates
	 */
	public static String ZMWsReadsBasesProcessed(long elapsed, long ZMWs, long reads, long bases, int pad){
		double zpnano=ZMWs/(double)elapsed;
		double rpnano=reads/(double)elapsed;
		double bpnano=bases/(double)elapsed;

		String zstring=padKMB(ZMWs, pad);
		String rstring=padKMB(reads, pad);
		String bstring=padKMB(bases, pad);
		StringBuilder sb=new StringBuilder();
		sb.append("ZMWs Processed:     ").append(zstring).append(Tools.format(" \t%.2fk ZMWs/sec", zpnano*1000000)).append('\n');
		sb.append("Reads Processed:    ").append(rstring).append(Tools.format(" \t%.2fk reads/sec", rpnano*1000000)).append('\n');
		sb.append("Bases Processed:    ").append(bstring).append(Tools.format(" \t%.2fm bases/sec", bpnano*1000));
		return sb.toString();
	}
	
	/**
	 * Calculates and formats processing throughput for queries and comparisons.
	 * Used for alignment and search operation statistics.
	 *
	 * @param elapsed Elapsed time in nanoseconds
	 * @param queries Number of queries processed
	 * @param comparisons Number of comparisons performed
	 * @param pad Padding width for number formatting
	 * @return Formatted throughput statistics for query/comparison operations
	 */
	public static String queriesComparisonsProcessed(long elapsed, long queries, long comparisons, int pad){
		double rpnano=queries/(double)elapsed;
		double bpnano=comparisons/(double)elapsed;

		String rstring=padKMB(queries, pad);
		String bstring=padKMB(comparisons, pad);
		StringBuilder sb=new StringBuilder();
		sb.append("Queries:            ").append(rstring).append(Tools.format(" \t%.2f queries/sec", rpnano*1000000000)).append('\n');
		sb.append("Comparisons:        ").append(bstring).append(Tools.format(" \t%.2f comparisons/sec", bpnano*1000000000));
		return sb.toString();
	}
	
	/**
	 * Formats timing and throughput information for sketch processing.
	 * Combines timer display with sketch/key processing rates.
	 *
	 * @param t Timer containing elapsed execution time
	 * @param sketchesProcessed Number of sketches processed
	 * @param keysProcessed Number of keys processed
	 * @param pad Padding width for number formatting
	 * @return Formatted timing and sketch throughput string
	 */
	public static String timeSketchesKeysProcessed(Timer t, long sketchesProcessed, long keysProcessed, int pad){
		return time(t, pad)+"\n"+sketchesKeysProcessed(t.elapsed, sketchesProcessed, keysProcessed, pad);
	}
	
	/**
	 * Calculates and formats processing throughput for sketches and keys.
	 * Used in MinHash and sketch-based comparison operations.
	 *
	 * @param elapsed Elapsed time in nanoseconds
	 * @param sketches Number of sketches processed
	 * @param keys Number of keys processed
	 * @param pad Padding width for number formatting
	 * @return Formatted throughput statistics for sketch operations
	 */
	public static String sketchesKeysProcessed(long elapsed, long sketches, long keys, int pad){
		double rpnano=sketches/(double)elapsed;
		double bpnano=keys/(double)elapsed;

		String rstring=padKMB(sketches, pad);
		String bstring=padKMB(keys, pad);
		StringBuilder sb=new StringBuilder();
		sb.append("Sketches Processed: ").append(rstring).append(Tools.format(" \t%.2fk sketches/sec", rpnano*1000000)).append('\n');
		sb.append("Keys Processed:     ").append(bstring).append(Tools.format(" \t%.2fm keys/sec", bpnano*1000));
		return sb.toString();
	}
	
	/**
	 * Formats output statistics showing reads/bases written with optional percentages.
	 * Calculates retention percentages when enabled.
	 *
	 * @param readsIn Total reads input
	 * @param basesIn Total bases input
	 * @param readsOut Reads written to output
	 * @param basesOut Bases written to output
	 * @param pad Padding width for number formatting
	 * @param percent Whether to include percentage calculations
	 * @return Formatted output statistics
	 */
	public static String readsBasesOut(long readsIn, long basesIn, long readsOut, long basesOut, int pad, boolean percent){
		double rpct=readsOut*100.0/readsIn;
		double bpct=basesOut*100.0/basesIn;
		String rstring=padKMB(readsOut, pad);
		String bstring=padKMB(basesOut, pad);
		StringBuilder sb=new StringBuilder();
		sb.append("Reads Out:          ").append(rstring).append(percent ? Tools.format(" \t%.2f%%", rpct) : "").append('\n');
		sb.append("Bases Out:          ").append(bstring).append(percent ? Tools.format(" \t%.2f%%", bpct) : "");
		return sb.toString();
	}
	
	/**
	 * Calculates and formats output throughput for reads and bases.
	 * Shows writing rates based on elapsed time.
	 *
	 * @param elapsed Elapsed time in nanoseconds
	 * @param reads Number of reads written
	 * @param bases Number of bases written
	 * @param pad Padding width for number formatting
	 * @return Formatted output throughput statistics
	 */
	public static String readsBasesOut(long elapsed, long reads, long bases, int pad){
		double rpnano=reads/(double)elapsed;
		double bpnano=bases/(double)elapsed;

		String rstring=padKMB(reads, pad);
		String bstring=padKMB(bases, pad);
		StringBuilder sb=new StringBuilder();
		sb.append("Reads Out:          ").append(rstring).append(Tools.format(" \t%.2fk reads/sec", rpnano*1000000)).append('\n');
		sb.append("Bases Out:          ").append(bstring).append(Tools.format(" \t%.2fm bases/sec", bpnano*1000));
		return sb.toString();
	}
	
	/**
	 * Formats output statistics for ZMWs, reads, and bases with optional percentages.
	 * Specialized for PacBio data processing output metrics.
	 *
	 * @param ZMWsIn Total ZMWs input
	 * @param readsIn Total reads input
	 * @param basesIn Total bases input
	 * @param ZMWsOut ZMWs written to output
	 * @param readsOut Reads written to output
	 * @param basesOut Bases written to output
	 * @param pad Padding width for number formatting
	 * @param percent Whether to include percentage calculations
	 * @return Formatted output statistics including ZMW metrics
	 */
	public static String ZMWsReadsBasesOut(long ZMWsIn, long readsIn, long basesIn, long ZMWsOut, long readsOut, long basesOut, int pad, boolean percent){
		double zpct=ZMWsOut*100.0/ZMWsIn;
		double rpct=readsOut*100.0/readsIn;
		double bpct=basesOut*100.0/basesIn;
		String zstring=padKMB(ZMWsOut, pad);
		String rstring=padKMB(readsOut, pad);
		String bstring=padKMB(basesOut, pad);
		StringBuilder sb=new StringBuilder();
		sb.append("ZMWs Out:           ").append(zstring).append(percent ? Tools.format(" \t%.2f%%", zpct) : "").append('\n');
		sb.append("Reads Out:          ").append(rstring).append(percent ? Tools.format(" \t%.2f%%", rpct) : "").append('\n');
		sb.append("Bases Out:          ").append(bstring).append(percent ? Tools.format(" \t%.2f%%", bpct) : "");
		return sb.toString();
	}
	
	/**
	 * Formats a number with percentage and consistent text alignment.
	 * Creates uniformly aligned output for statistical displays.
	 *
	 * @param text Description text to display
	 * @param number Count value to display
	 * @param percent Percentage value to display
	 * @param decimals Number of decimal places for percentage
	 * @param pad Padding width for number formatting
	 * @return Formatted string with aligned text, number, and percentage
	 */
	public static String numberPercent(String text, long number, double percent, int decimals, int pad){
		String rstring=padLeft(number, pad);
		StringBuilder sb=new StringBuilder();
		while(text.length()<20){text+=" ";}
		sb.append(text).append(rstring).append(Tools.format(" \t%."+decimals+"f%%", percent));
		return sb.toString();
	}
	
	/**
	 * Formats a double value with consistent text alignment.
	 * Creates uniformly aligned output for statistical displays.
	 *
	 * @param text Description text to display
	 * @param number Double value to display
	 * @param decimals Number of decimal places to show
	 * @param pad Padding width for number formatting
	 * @return Formatted string with aligned text and number
	 */
	public static String number(String text, double number, int decimals, int pad){
		String rstring=padLeft(Tools.format("%."+decimals+"f", number), pad);
		StringBuilder sb=new StringBuilder();
		while(text.length()<20){text+=" ";}
		sb.append(text).append(rstring);
		return sb.toString();
	}
	
	/**
	 * Formats a long value with consistent text alignment.
	 * Creates uniformly aligned output for statistical displays.
	 *
	 * @param text Description text to display
	 * @param number Long value to display
	 * @param pad Padding width for number formatting
	 * @return Formatted string with aligned text and number
	 */
	public static String number(String text, long number, int pad){
		String rstring=padLeft(""+number, pad);
		StringBuilder sb=new StringBuilder();
		while(text.length()<20){text+=" ";}
		sb.append(text).append(rstring);
		return sb.toString();
	}
	
	/**
	 * Formats a string value with consistent text alignment.
	 * Creates uniformly aligned output for displaying string values.
	 *
	 * @param text Description text to display
	 * @param value String value to display
	 * @param pad Padding width for value formatting
	 * @return Formatted string with aligned text and value
	 */
	public static String string(String text, String value, int pad){
		String rstring=padLeft(value, pad);
		StringBuilder sb=new StringBuilder();
		while(text.length()<20){text+=" ";}
		sb.append(text).append(rstring);
		return sb.toString();
	}
	
	/**
	 * Formats timing and throughput information for line/byte processing.
	 * Combines timer display with line and byte processing rates.
	 *
	 * @param t Timer containing elapsed execution time
	 * @param linesProcessed Number of lines processed
	 * @param bytesProcessed Number of bytes processed
	 * @param pad Padding width for number formatting
	 * @return Formatted timing and line/byte throughput string
	 */
	public static String timeLinesBytesProcessed(Timer t, long linesProcessed, long bytesProcessed, int pad){
		return ("Time:                         \t"+t+"\n"+linesBytesProcessed(t.elapsed, linesProcessed, bytesProcessed, pad));
	}
	
	/**
	 * Calculates and formats processing throughput for lines and bytes.
	 * Used for file processing operations.
	 *
	 * @param elapsed Elapsed time in nanoseconds
	 * @param lines Number of lines processed
	 * @param bytes Number of bytes processed
	 * @param pad Padding width for number formatting
	 * @return Formatted throughput statistics for line/byte operations
	 */
	public static String linesBytesProcessed(long elapsed, long lines, long bytes, int pad){
		double rpnano=lines/(double)elapsed;
		double bpnano=bytes/(double)elapsed;

		String rstring=padKMB(lines, pad);
		String bstring=padKMB(bytes, pad);
		StringBuilder sb=new StringBuilder();
		sb.append("Lines Processed:    ").append(rstring).append(Tools.format(" \t%.2fk lines/sec", rpnano*1000000)).append('\n');
		sb.append("Bytes Processed:    ").append(bstring).append(Tools.format(" \t%.2fm bytes/sec", bpnano*1000));
		return sb.toString();
	}
	
	/**
	 * Formats timing and throughput information for line processing.
	 * Shows timer and line processing rate.
	 *
	 * @param t Timer containing elapsed execution time
	 * @param linesProcessed Number of lines processed
	 * @param pad Padding width for number formatting
	 * @return Formatted timing and line throughput string
	 */
	public static String timeLinesProcessed(Timer t, long linesProcessed, int pad){
		return ("Time:                         \t"+t+"\n"+linesProcessed(t.elapsed, linesProcessed, pad));
	}
	
	/**
	 * Calculates and formats processing throughput for lines.
	 * Shows lines processed per second.
	 *
	 * @param elapsed Elapsed time in nanoseconds
	 * @param lines Number of lines processed
	 * @param pad Padding width for number formatting
	 * @return Formatted line processing throughput
	 */
	public static String linesProcessed(long elapsed, long lines, int pad){
		double rpnano=lines/(double)elapsed;

		String rstring=padKMB(lines, pad);
		StringBuilder sb=new StringBuilder();
		sb.append("Lines Processed:    ").append(rstring).append(Tools.format(" \t%.2fk lines/sec", rpnano*1000000));
		return sb.toString();
	}
	
	/**
	 * Calculates and formats processing throughput for arbitrary items.
	 * Scales the count to items, thousands of items, or millions of items per second.
	 *
	 * @param elapsed Elapsed time in nanoseconds
	 * @param count Number of items processed
	 * @param pad Padding width for number formatting
	 * @param name Singular name of items being counted
	 * @return Formatted throughput statistics with appropriate rate scaling
	 */
	public static String thingsProcessed(long elapsed, long count, int pad, String name){
		double tpnano=(count/(double)elapsed)*1000;
		String rateString=null;
		if(tpnano>=1){
			rateString=Tools.format(" \t%.2fm %s/sec", tpnano, name.toLowerCase());
		}else if(tpnano>=0.001){
			tpnano*=1000;
			rateString=Tools.format(" \t%.2fk %s/sec", tpnano, name.toLowerCase());
		}else{
			tpnano*=1000000;
			rateString=Tools.format(" \t%.2f %s/sec", tpnano, name.toLowerCase());
		}

		String tstring=padKMB(count, pad);
		StringBuilder sb=new StringBuilder();
		sb.append(name).append(" Processed: ");
		while(sb.length()<20){sb.append(' ');}
		sb.append(tstring).append(rateString);
		return sb.toString();
	}
	
	/**
	 * Formats output statistics for lines and bytes with optional percentages.
	 * Shows retention rates when enabled.
	 *
	 * @param linesIn Total lines input
	 * @param bytesIn Total bytes input
	 * @param linesOut Lines written to output
	 * @param bytesOut Bytes written to output
	 * @param pad Padding width for number formatting
	 * @param percent Whether to include percentage calculations
	 * @return Formatted output statistics for lines and bytes
	 */
	public static String linesBytesOut(long linesIn, long bytesIn, long linesOut, long bytesOut, int pad, boolean percent){
		double rpct=linesOut*100.0/linesIn;
		double bpct=bytesOut*100.0/bytesIn;
		String rstring=padKMB(linesOut, pad);
		String bstring=padKMB(bytesOut, pad);
		StringBuilder sb=new StringBuilder();
		sb.append("Lines Out:          ").append(rstring).append(percent ? Tools.format(" \t%.2f%%", rpct) : "").append('\n');
		sb.append("Bytes Out:          ").append(bstring).append(percent ? Tools.format(" \t%.2f%%", bpct) : "");
		return sb.toString();
	}

	/**
	 * Splits byte array into subarray segments using delimiter.
	 * Creates new byte arrays for each segment between delimiters.
	 *
	 * @param line Byte array to split
	 * @param start Starting index for split operation
	 * @param delimiter Byte value to use as separator
	 * @return ArrayList containing byte arrays for each split segment
	 */
	public static ArrayList<byte[]> split(byte[] line, int start, byte delimiter){
		if(line.length<start){return null;}
		int a=start-1, b=start;
		ArrayList<byte[]> list=new ArrayList<byte[]>(8);
		while(b<line.length){
			byte c=line[b];
			if(c==delimiter){
				list.add(Arrays.copyOfRange(line, a+1, b));
				a=b;
			}
			b++;
		}
		list.add(Arrays.copyOfRange(line, a+1, b));
		return list;
	}

	/**
	 * Breaks long reads into smaller fragments within size constraints.
	 * Removes reads below minimum length and fragments reads above maximum length.
	 *
	 * @param list ArrayList of reads to process (modified in-place)
	 * @param max Maximum read length (unlimited when less than one)
	 * @param min Minimum read length to retain
	 * @param outstream Optional debug output stream for fragment coordinates
	 */
	public static void breakReads(ArrayList<Read> list, final int max, int min, final PrintStream outstream){
		if(!containsReadsOutsideSizeRange(list, min, max)){return;}
		assert(max>0 || min>0) : "min or max read length must be positive.";
		assert(max<1 || max>=min) : "max read length must be at least min read length: "+max+"<"+min;
		min=Tools.max(0, min);
		
		ArrayList<Read> temp=new ArrayList<Read>(list.size()*2);
		for(Read r : list){
			if(r==null || r.bases==null){
				temp.add(r);
			}else if(r.length()<min){
				temp.add(null);
			}else if(max<1 || r.length()<=max){
				temp.add(r);
			}else{
				final byte[] bases=r.bases;
				final byte[] quals=r.quality;
				final String name=r.id;
				final int limit=bases.length-min;
				for(int num=1, start=0, stop=max; start<bases.length && start<=limit; num++, start+=max, stop+=max){
					if(outstream!=null){
						outstream.println(bases.length+", "+start+", "+stop);
						if(quals!=null){outstream.println(quals.length+", "+start+", "+stop);}
					}
					stop=Tools.min(stop, bases.length);
					byte[] b2=KillSwitch.copyOfRange(bases, start, stop);
					byte[] q2=(quals==null ? null : KillSwitch.copyOfRange(quals, start, stop));
					String n2=name+"_"+num;
					Read r2=new Read(b2, q2, n2, r.numericID, r.flags);
					r2.setMapped(false);
					temp.add(r2);
				}
			}
		}
		list.clear();
		list.ensureCapacity(temp.size());
//		list.addAll(temp);
		for(Read r : temp){
			if(r!=null){list.add(r);}
		}
	}
	
	/**
	 * Checks if any reads in list exceed the specified size limit.
	 * Validates compatibility with breaklength operations.
	 *
	 * @param list ArrayList of reads to check
	 * @param size Maximum size threshold
	 * @return true if any reads exceed size limit, false otherwise
	 */
	private static boolean containsReadsAboveSize(ArrayList<Read> list, int size){
		for(Read r : list){
			if(r!=null && r.bases!=null){
				if(r.length()>size){
					assert(r.mate==null) : "Read of length "+r.length()+">"+size+". Paired input is incompatible with 'breaklength'";
					return true;
				}
			}
		}
		return false;
	}
	
	/**
	 * Checks if any reads fall outside specified size range.
	 * Validates compatibility with size filtering operations.
	 *
	 * @param list ArrayList of reads to check
	 * @param min Minimum size threshold
	 * @param max Maximum size threshold (unlimited when nonpositive)
	 * @return true if any reads are outside size range, false otherwise
	 */
	private static boolean containsReadsOutsideSizeRange(ArrayList<Read> list, int min, int max){
		for(Read r : list){
			if(r!=null && r.bases!=null){
				if((max>0 && r.length()>max) || r.length()<min){
					assert(r.mate==null) : "Read of length "+r.length()+" outside of range "+min+"-"+max+". Paired input is incompatible with 'breaklength'";
					return true;
				}
			}
		}
		return false;
	}
	
	/**
	 * Shifts array elements right by specified amount, losing rightmost elements.
	 * Moves elements from left positions to right positions.
	 * @param array Byte array to shift (modified in-place)
	 * @param amt Number of positions to shift right
	 */
	public static void shiftRight(final byte[] array, final int amt){
		for(int i=array.length-1-amt, j=array.length-1; i>=0; i--, j--){
			array[j]=array[i];
		}
	}
	
	/**
	 * Shifts array elements left by specified amount, losing leftmost elements.
	 * Moves elements from right positions to left positions.
	 * @param array Byte array to shift (modified in-place)
	 * @param amt Number of positions to shift left
	 */
	public static void shiftLeft(final byte[] array, final int amt){
		for(int i=amt, j=0; i<array.length; i++, j++){
			array[j]=array[i];
		}
	}
	/**
	 * Returns the last character of a string as integer.
	 * Returns -1 for null or empty strings.
	 * @param s String to examine
	 * @return Last character as int, or -1 if string is null/empty
	 */
	public static int lastChar(String s){
		return s==null || s.length()<1 ? -1 : s.charAt(s.length()-1);
	}
	
	/**
	 * Tests if string starts with prefix, ignoring case differences.
	 * Uses custom toLowerCase for consistent behavior.
	 *
	 * @param s String to test
	 * @param prefix Prefix to match against
	 * @return true if s starts with prefix (case-insensitive), false otherwise
	 */
	public static boolean startsWithIgnoreCase(String s, String prefix){
		if(s==null || s.length()<prefix.length()){return false;}
		for(int i=0; i<prefix.length(); i++){
			if(Tools.toLowerCase(s.charAt(i))!=Tools.toLowerCase(prefix.charAt(i))){
				return false;
			}
		}
		return true;
	}
	
	/** Iterative guess-and-check using a one-way formula */
	public static double observedToActualCoverage_iterative(double y, double error){
		double guess=y-0.95/Math.pow(y, 1.4);
		double y2=actualToObservedCoverage(guess);
		double dif=y-y2;
		for(int i=0; i<20 && Math.abs(dif)>error; i++){
			guess=guess+dif*0.9;
			y2=actualToObservedCoverage(guess);
			dif=y-y2;
		}
		return guess;
	}
	
	/** Derived from curve-fitting simulated data.
	 * Yields actual kmer coverage from observed kmer coverage.
	 * Not perfectly accurate but the deviation is typically under 5%. */
	public static double observedToActualCoverage(double y){
		return Tools.max(0, y-Math.exp(-0.885*(y-1)));
	}
	
	/** Derived from curve-fitting simulated data.
	 * Yields observed kmer coverage from actual kmer coverage.
	 * Not perfectly accurate but the deviation is typically under 10%. */
	private static double actualToObservedCoverage(double x){
		return x+Math.exp(-0.597*x);
	}

	/**
	 * Converts k-mer coverage to equivalent read coverage.
	 * Accounts for multiple k-mers per read based on read length.
	 *
	 * @param cov K-mer coverage value
	 * @param readlen Average read length
	 * @param k K-mer size
	 * @return Equivalent read coverage
	 */
	public static double kmerToReadCoverage(double cov, double readlen, int k){
		return readlen<=k ? 0 : cov*readlen/(readlen-k+1);
	}

	/**
	 * Converts read coverage to equivalent k-mer coverage.
	 * Accounts for multiple k-mers per read based on read length.
	 *
	 * @param cov Read coverage value
	 * @param readlen Average read length
	 * @param k K-mer size
	 * @return Equivalent k-mer coverage
	 */
	public static double readToKmerCoverage(double cov, double readlen, int k){
		return readlen<=k ? 0 : cov*(readlen-k+1)/readlen;
	}
	
	/**
	 * Tests if string represents a valid numeric value.
	 * Allows optional leading minus sign and single decimal point.
	 * @param s String to test
	 * @return true if string is numeric, false otherwise
	 */
	public static boolean isNumeric(String s){
		if(s==null || s.length()<1){return false;}
		char first=s.charAt(0);
		int dots=0, signs=0, nums=0;
		if(first=='-'){signs++;}
		else if(first>='0' && first<='9'){nums++;}
		else if(first=='.'){dots++;}
		else{return false;}
		
		for(int i=1; i<s.length(); i++){
			char c=s.charAt(i);
			if(c>='0' && c<='9'){nums++;}
			else if(c=='.'){dots++;}
			else{return false;}
		}
		return nums>0 && dots<=1;
	}
	
	/**
	 * Converts all bytes in array to uppercase in-place.
	 * Modifies the original array.
	 * @param s Byte array to convert (modified in-place)
	 */
	public static void toUpperCase(byte[] s){
		Vector.toUpperCase(s);//Delegates to SIMD-accelerated Vector.toUpperCase (same AminoAcid.toUpperCase table; null-safe).
	}

	/**
	 * Counts the number of letter characters in a string.
	 * Uses custom letter classification logic.
	 * @param a String to count letters in
	 * @return Number of letter characters found
	 */
	public static int countLetters(String a){
		int count=0;
		for(int i=0; i<a.length(); i++){
			count+=(isLetter(a.charAt(i)) ? 1 : 0);
		}
		return count;
	}

	/**
	 * Counts array elements that are greater than the specified bound.
	 * @param array Integer array to examine
	 * @param bound Threshold value for comparison
	 * @return Number of elements greater than bound
	 */
	public static int countGreaterThan(int[] array, int bound){
		int gt=0;
		for(int x : array){gt+=(x>bound ? 1 : 0);}
		return gt;
	}
	
	/** Tests if character is digit or sign using lookup table */
	public static boolean isDigitOrSign(int c){return (c<0 || c>127) ? false : signOrDigitMap[c];}//[shared/Tools#002]
	/** Tests if character is numeric using lookup table */
	public static boolean isNumeric(int c){return (c<0 || c>127) ? false : numericMap[c];}//[shared/Tools#002]
	/** Tests if character is digit (0-9) */
	public static boolean isDigit(int c){return c>='0' && c<='9';}
	/** Tests if character is letter using lookup table */
	public static boolean isLetter(int c){return (c<0 || c>127) ? false : letterMap[c];}//[shared/Tools#002]
	/** Tests if character is letter or digit */
	public static boolean isLetterOrDigit(int c){return (c<0 || c>127) ? false : isDigit(c) || letterMap[c];}//[shared/Tools#002]
	/** Tests if character is uppercase (A-Z) */
	public static boolean isUpperCase(int c){return c>='A' && c<='Z';}
	/** Tests if character is lowercase (a-z) */
	public static boolean isLowerCase(int c){return c>='a' && c<='z';}
	/** Converts character to uppercase, returns unchanged if not lowercase */
	public static int toUpperCase(int c){return c<'a' || c>'z' ? c : c-32;}//Lookup array may be faster but would need to deal with negatives
	/** Converts character to lowercase, returns unchanged if not uppercase */
	public static int toLowerCase(int c){return c<'A' || c>'Z' ? c : c+32;}
	
	/** Tests if byte value is digit or sign using lookup table */
	public static boolean isDigitOrSign(byte c){return c<0 ? false : signOrDigitMap[c];}
	/** Tests if byte value is numeric using lookup table */
	public static boolean isNumeric(byte c){return c<0 ? false : numericMap[c];}
	/** Tests if byte value is digit (0-9) */
	public static boolean isDigit(byte c){return c>='0' && c<='9';}
	/** Tests if byte value is letter using lookup table */
	public static boolean isLetter(byte c){return c<0 ? false : letterMap[c];}
	/** Tests if byte value is letter or digit */
	public static boolean isLetterOrDigit(byte c){return c<0 ? false : isDigit(c) || letterMap[c];}
	/** Tests if byte value is uppercase (A-Z) */
	public static boolean isUpperCase(byte c){return c>='A' && c<='Z';}
	/** Tests if byte value is lowercase (a-z) */
	public static boolean isLowerCase(byte c){return c>='a' && c<='z';}
	/** Converts ASCII lowercase to uppercase; preserves all other byte values. */
	public static byte toUpperCase(byte c){return AminoAcid.toUpperCase[c&255];}
	/** Converts byte to lowercase, returns unchanged if not uppercase */
	public static byte toLowerCase(byte c){return c<'A' || c>'Z' ? c : (byte)(c+32);}
	
	/** Tests if char is digit or sign using lookup table */
	public static boolean isDigitOrSign(char c){return c>127 ? false : signOrDigitMap[c];}
	/** Tests if char is numeric using lookup table */
	public static boolean isNumeric(char c){return c>127 ? false : numericMap[c];}
	/** Tests if char is digit (0-9) */
	public static boolean isDigit(char c){return c>='0' && c<='9';}
	/** Tests if char is letter using lookup table */
	public static boolean isLetter(char c){return c>127 ? false : letterMap[c];}
	/** Tests if char is letter or digit */
	public static boolean isLetterOrDigit(char c){return c>127 ? false : isDigit(c) || letterMap[c];}//FIXED [shared/Tools#002]: was c<0 (never true for char) - inconsistent with sibling char overloads; maps are size 128 so c>=128 would AIOOBE.
	/** Tests if char is uppercase (A-Z) */
	public static boolean isUpperCase(char c){return c>='A' && c<='Z';}
	/** Tests if char is lowercase (a-z) */
	public static boolean isLowerCase(char c){return c>='a' && c<='z';}
	/** Converts char to uppercase, returns unchanged if not lowercase */
	public static char toUpperCase(char c){return c<'a' || c>'z' ? c : (char)(c-32);}
	/** Converts char to lowercase, returns unchanged if not uppercase */
	public static char toLowerCase(char c){return c<'A' || c>'Z' ? c : (char)(c+32);}
	
	//Taken from https://stackoverflow.com/questions/1149703/how-can-i-convert-a-stack-trace-to-a-string
	/**
	 * Converts exception stack trace to string format.
	 * Uses StringWriter and PrintWriter for complete trace capture.
	 * @param t Throwable to convert to string
	 * @return String representation of complete stack trace
	 */
	public static String toString(Throwable t){
		StringWriter sw = new StringWriter();
		PrintWriter pw = new PrintWriter(sw);
		t.printStackTrace(pw);
		String sStackTrace = sw.toString();
		return sStackTrace;
	}
	/**
	 * Counts valid k-mers in sequence, handling ambiguous bases.
	 * Resets count on undefined bases and continues with defined regions.
	 *
	 * @param bases Sequence bases to analyze
	 * @param k K-mer length
	 * @return Total number of valid k-mers in sequence
	 */
	public static int countKmers(byte[] bases, int k){
		if(bases==null || bases.length<k || k<1){return 0;}
		int len=0;
		int kmers=0;
		for(byte b : bases){
			if(AminoAcid.isFullyDefined(b)){len++;}
			else{
				if(len>=k){kmers=kmers+len-k+1;}
				len=0;
			}
		}
		if(len>=k){kmers=kmers+len-k+1;}
		return kmers;
	}
	
	/**
	 * Counts expected number of correct k-mers based on quality scores.
	 * Uses sliding window probability calculation with quality score tables.
	 *
	 * @param quals Quality score array
	 * @param k K-mer length
	 * @return Expected number of correctly sequenced k-mers
	 */
	public static double countCorrectKmers(byte[] quals, int k){
		if(quals==null || quals.length<k || k<1){return 0;}
		int len=0;
		double kmers=0;
		double prob=1;
		for(int i=0; i<quals.length; i++){
			final byte q=quals[i];
			if(q>0){
				len++;
				prob=prob*align2.QualityTools.PROB_CORRECT[q];
				if(len>k){
					byte oldq=quals[i-k];
					prob=prob*align2.QualityTools.PROB_CORRECT_INVERSE[oldq];
				}
				if(len>=k){kmers+=prob;}
			}else{
				len=0;
				prob=1;
			}
		}
		return kmers;
	}
	
	
	/**
	 * Estimates uncompressed size of file based on format and compression.
	 * Uses compression ratios specific to bioinformatics file types.
	 * @param fname Filename to estimate size for
	 * @return Estimated uncompressed size in bytes, or -1 if unavailable
	 */
	public static long estimateFileSize(String fname){
		FileFormat ff=FileFormat.testInput(fname, FileFormat.FASTQ, null, false, false);
		if(ff==null || ff.stdio()){return -1;}

		double mult=1;
		if(ff.compressed()){
			//FIXED [shared/Tools#003]: was a standalone "if(ff.bam()){mult=6;}" followed by "if(ff.fasta()){mult=5;}else{mult=4;}" - for BAM the 6 was overwritten to 4 by the else (BAM is not FASTA).  Chained to else-if so BAM keeps 6.
			if(ff.bam()){mult=6;}
			else if(ff.fasta()){mult=5;}
			else{mult=4;}
		}

		File f=new File(fname);
		long size=f.length();
		double diskEstimate=size*mult;
		return (long)diskEstimate;
	}
	
	/** Estimates retained-read memory and uncompressed FASTQ size from file size and a sample.
	 * Ratios are relative to the input's on-disk bytes, not measured peak heap usage.
	 * Attached mates contribute separately to the sample's read count. An empty sample
	 * produces zero size/count estimates and NaN ratios. No input contents are changed.
	 * @param fname Input path; an unresolved descriptor or standard stream returns null
	 * @param readsToFetch Sample limit forwarded to the input loader, raised to at least 200
	 * @param extraOverheadPerRead Additional retained bytes per sampled read
	 * @param earlyExit Permit a fixed-ratio estimate without reading when conservative
	 * size/count checks pass; this shortcut ignores extraOverheadPerRead and lowComplexity
	 * @param lowComplexity Assume more compressible bases in the compressed-sample model
	 * @return {memory bytes, uncompressed FASTQ bytes, memory/input ratio,
	 * FASTQ/input ratio, individual read count}, or null as described above
	 */
	public static double[] estimateFileMemory(String fname, int readsToFetch, double extraOverheadPerRead, boolean earlyExit, boolean lowComplexity){
		
		FileFormat ff=FileFormat.testInput(fname, FileFormat.FASTQ, null, false, false);
		if(ff==null || ff.stdio()){return null;}

		File f=new File(fname);
		final long size=f.length();
		
		if(earlyExit){
			
			long available=Shared.memFree();
			
			
			double memRatio, diskRatio, readRatio;
			if(ff.compressed()){
				memRatio=40;
				diskRatio=5;
			}else{
				memRatio=8;
				diskRatio=1;
			}
			readRatio=diskRatio/100;
			
			long memEstimate=(long)(memRatio*size);
			long diskEstimate=(long)(diskRatio*size);
			long readsEstimate=(long)(readRatio*size);
			
//			System.err.println(memEstimate+", "+available+", "+(memEstimate*1.5)+", "+readsEstimate+", "+(memEstimate*2.1<available)+", "+(readsEstimate*5<Integer.MAX_VALUE));
			
			if(memEstimate*2.1<available && readsEstimate*4<Integer.MAX_VALUE){
				return new double[] {memEstimate, diskEstimate, memRatio, diskRatio, readsEstimate};
			}
		}
//		assert(false) : earlyExit;
		readsToFetch=Tools.max(readsToFetch, 200);
		ff=FileFormat.testInput(fname, FileFormat.FASTQ, null, ff.compressed() && !ff.gzip(), true);
		ArrayList<Read> reads=ReadInputStream.toReads(ff, readsToFetch);
		long minBytes=Integer.MAX_VALUE;
		long maxBytes=1;
		long sumBytes=0;
		long minMem=Integer.MAX_VALUE;
		long maxMem=1;
		long sumMem=0;
		long minLen=Integer.MAX_VALUE;
		long maxLen=1;
		long sumLen=0;
		long minQLen=Integer.MAX_VALUE;
		long maxQLen=1;
		long sumQLen=0;
		long minHdr=Integer.MAX_VALUE;
		long maxHdr=1;
		long sumHdr=0;
		long readCount=0;
		
		BitSet qualities=new BitSet();
		
		if(reads==null || reads.size()<1){
			minBytes=maxBytes=minLen=maxLen=minMem=maxMem=minHdr=maxHdr=1;
		}else{
			for(Read r1 : reads){
				long x;
				readCount++;
				
				x=r1.length();
				minLen=min(minLen, x);
				maxLen=max(maxLen, x);
				sumLen+=x;
				
				x=r1.qlength();
				minQLen=min(minQLen, x);
				maxQLen=max(maxQLen, x);
				sumQLen+=x;
				
				if(x>0){
					for(byte q : r1.quality){qualities.set(q);}
				}
				
				x=r1.countBytes();
				minMem=min(minMem, x);
				maxMem=max(maxMem, x);
				sumMem+=x;
				
				x=r1.id.length();
				minHdr=min(minHdr, x);
				maxHdr=max(maxHdr, x);
				sumHdr+=x;
				
				x=r1.countFastqBytes();
				minBytes=min(minBytes, x);
				maxBytes=max(maxBytes, x);
				sumBytes+=x;
				
				Read r2=r1.mate;
				if(r2!=null){
					readCount++;
					
					x=r2.length();
					minLen=min(minLen, x);
					maxLen=max(maxLen, x);
					sumLen+=x;
					
					x=r2.qlength();
					minQLen=min(minQLen, x);
					maxQLen=max(maxQLen, x);
					sumQLen+=x;
					
					if(x>0){
						for(byte q : r2.quality){qualities.set(q);}
					}
					
					x=r2.countBytes();
					minMem=min(minMem, x);
					maxMem=max(maxMem, x);
					sumMem+=x;
					
					x=r2.id.length();
					minHdr=min(minHdr, x);
					maxHdr=max(maxHdr, x);
					sumHdr+=x;
					
					x=r2.countFastqBytes();
					minBytes=min(minBytes, x);
					maxBytes=max(maxBytes, x);
					sumBytes+=x;
				}
			}
		}
		
		int numQualities=Tools.max(2, qualities.cardinality());
		double bitsPerQuality=(Math.log(numQualities)/Math.log(2));
		boolean binned=numQualities<=8;
		
		double compressedSize;
		if(ff.compressed()){
			compressedSize=0.125*( //bytes per bit
					0.2*sumHdr //Repetitive header characters
					+(lowComplexity ? 0.5 : 1.5)*sumLen
					+(binned ? 0.5 : 2.5)*sumQLen
					+(4*6*readCount) //@, +, and newline
					+(8*2*readCount) //Actual information content of a typical header
					);
			if(ff.bz2() || ff.fqz()){
				compressedSize*=0.83;
			}
		}else{
			compressedSize=sumBytes;
		}
		double memRatio=(sumMem+readCount*extraOverheadPerRead)/compressedSize;
		double diskRatio=sumBytes/compressedSize;
		
		long memEstimate=(long)(memRatio*size);
		long diskEstimate=(long)(diskRatio*size);
		double readRatio=readCount/(double)(Tools.max(1, sumBytes));
		long readEstimate=(long)(readRatio*diskEstimate);
//		assert(false) : readCount+", "+sumBytes+", "+readRatio+", "+size;

//		System.err.println("compressedSize="+compressedSize);
//		System.err.println("memRatio="+memRatio);
//		System.err.println("diskRatio="+diskRatio);
		
//		assert(false) : diskEstimate+", "+minBytes+", "+
//		double worstCase=estimate*1.75;
		return new double[] {memEstimate, diskEstimate, memRatio, diskRatio, readEstimate};
	}
	
	/**
	 * Generates a random boolean value using the provided Random instance.
	 * @param randy Random number generator to use
	 * @return Random boolean value
	 */
	public static final boolean nextBoolean(Random randy){
		return randy.nextBoolean();
//		int r=randy.nextInt()&0x7FFFFFFF;
//		return r%294439>=147219;
	}
	
	/**
	 * Creates a new array containing the reciprocal of each element.
	 * Computes 1/x for each element in the input array.
	 * @param array Input array to invert
	 * @return New array with reciprocal values
	 */
	public static float[] inverse(float[] array){
		float[] out=new float[array.length];
		for(int i=0; i<array.length; i++){
//			out[i]=1/max(array[i], 1000000000f); //What was this line for?  Changed to to below line.
			out[i]=1/array[i];
		}
		return out;
	}

	/**
	 * Creates a new array containing the reciprocal of each element.
	 * Computes 1/x for each element in the input array.
	 * @param array Input array to invert
	 * @return New array with reciprocal values
	 */
	public static double[] inverse(double[] array){
		double[] out=new double[array.length];
		for(int i=0; i<array.length; i++){
			out[i]=1/array[i];
		}
		return out;
	}
	
	/** Ensures headers consist of printable ASCII characters. */
	public static boolean checkHeader(String s){
		if(s==null || s.length()<1){return false;}
		boolean ok=true;
		for(int i=0; i<s.length() && ok; i++){
			char c=s.charAt(i);
			ok=(c>=32 && c<=126);
		}
		return ok;
	}
	
	/** Changes headers to consist of printable ASCII characters. */
	public static String fixHeader(String s, boolean allowNull, boolean processAssertions){
//		assert(false) : new String(specialChars);
		if(checkHeader(s)){return s;}
		if(s==null || s.length()==0){
			if(processAssertions && !allowNull){KillSwitch.kill("Sequence found with null header (unfixable).  To bypass, set allownullheader=true.");}
			return "";
		}
		StringBuilder sb=new StringBuilder(s.length());
		for(int i=0; i<s.length(); i++){
			final char c=s.charAt(i), d;
			
			if(c>=0 && c<=255){
				d=specialChars[c];
			}else{
				d='X';
			}
//			System.err.println(c+"="+(int)c);
			sb.append(d);
		}
		return sb.toString();
	}

	/**
	 * Finds the position of the second highest value in the array.
	 * Returns the index position containing the second largest element.
	 * @param array Input array to search
	 * @return Index position of second highest value
	 */
	public static int secondHighestPosition(int[] array){
		int maxP, maxP2;
		if(array[0]>=array[1]){
			maxP=0;
			maxP2=1;
		}else{
			maxP=1;
			maxP2=0;
		}
		for(int i=2; i<array.length; i++){
			int x=array[i];
			if(x>array[maxP2]){
				if(x>=array[maxP]){
					maxP2=maxP;
					maxP=i;
				}else{
					maxP2=i;
				}
			}
		}
		return maxP2;
	}
	
	/** Expands a file/directory/comma specification into a new list.
	 * Format flags filter directory children only; see the Collection overload. */
	public static ArrayList<String> getFileOrFiles(String b, boolean fasta, boolean fastq, boolean sam, boolean any){
		return (ArrayList<String>)getFileOrFiles(b, (Collection<String>)null, fasta, fastq, sam, any);
	}
	
	/** Appends expanded paths to list, or allocates a new ArrayList when list is null.
	 * Returns the same supplied list; format flags filter directory children only. */
	public static ArrayList<String> getFileOrFiles(String b, ArrayList<String> list, boolean fasta, boolean fastq, boolean sam, boolean any){
		return (ArrayList<String>)getFileOrFiles(b, (Collection<String>)list, fasta, fastq, sam, any);
	}
	
	/** Expands each input specification into a new list without modifying in.
	 * Null input returns null; individual entries must be non-null. */
	public static ArrayList<String> getFileOrFiles(ArrayList<String> in, boolean fasta, boolean fastq, boolean sam, boolean any){
		if(in==null){return null;}
		ArrayList<String> out=new ArrayList<String>(in.size());
		for(String path : in){getFileOrFiles(path, out, fasta, fastq, sam, any);}
		return out;
	}
	
	
	/**
	 * Appends explicit paths or one level of matching directory children.
	 * An existing file matching the entire specification takes precedence over
	 * comma splitting. Tokens are not trimmed. Explicit files, nonexistent paths
	 * and stream names are retained without extension filtering; directory children
	 * must be regular files and pass a selected filter. Child paths are absolute,
	 * in directory-listing order. No recursive traversal occurs; duplicate handling
	 * follows the supplied collection.
	 * @param b Non-null file, directory or comma-separated specification
	 * @param list Destination collection, or null to allocate an ArrayList
	 * @param fasta Accept FASTA extensions among directory children
	 * @param fastq Accept FASTQ extensions among directory children
	 * @param sam Accept SAM/BAM extensions among directory children
	 * @param any Accept all regular directory children regardless of extension
	 * @return Supplied collection, or the newly allocated ArrayList
	 */
	public static Collection<String> getFileOrFiles(String b, Collection<String> list, boolean fasta, boolean fastq, boolean sam, boolean any){
		if(list==null){list=new ArrayList<String>();}
		{
			File f=new File(b);
			if(f.exists() && f.isFile()){
				list.add(b);
				return list;
			}
		}
		String[] split=b.split(",");
		for(String s : split){
			File f=new File(s);
			if(f.isDirectory()){
				for(File f2 : f.listFiles()){
					if(f2.isFile()){
						String name=f2.getName().toLowerCase();
						String ext=ReadWrite.rawExtension(name);
						
						boolean pass=any || (fasta && FileFormat.isFastaExt(ext)) || 
								(fastq && FileFormat.isFastqExt(ext)) || (sam && FileFormat.isSamOrBamExt(ext));
						
						if(pass){
							String s2=f2.getAbsolutePath();
							list.add(s2);
						}
					}
				}
			}else{
				list.add(s);//Handles things like stdin
			}
		}
		return list;
	}
	
	/**
	 * Converts adapter specification to list of byte arrays.
	 * Handles both literal sequences and files containing adapter sequences.
	 * Validates nucleotide sequences and truncates to maximum length.
	 *
	 * @param name Adapter name, sequence, or filename
	 * @param maxLength Maximum adapter length to retain
	 * @return List of adapter sequences as byte arrays, or null if none found
	 */
	public static ArrayList<byte[]> toAdapterList(String name, int maxLength){
		if(maxLength<1){maxLength=Integer.MAX_VALUE;}
		if(name==null){return null;}
		String[] split;
		
		LinkedHashSet<String> set=new LinkedHashSet<String>(); //Prevents duplicates
		if(new File(name).exists()){
			split=new String[] {name};
		}else{
			split=name.split(",");
		}
		for(String s : split){
			if(new File(s).exists()){
				ArrayList<Read> reads=ReadInputStream.toReads(s, FileFormat.FASTA, -1);
				for(Read r : reads){
					if(r!=null && r.length()>0){
						byte[] array=checkAdapter(r.bases, maxLength);
						if(array.length>0){set.add(new String(array));}
					}
				}
			}else{
				byte[] array=checkAdapter(s.getBytes(), maxLength);
				if(array.length>0){set.add(new String(array));}
			}
		}
		
		if(set.isEmpty()){return null;}
		ArrayList<byte[]> list=new ArrayList<byte[]>(set.size());
		for(String s : set){
			list.add(s.getBytes());
		}
		return list;
	}
	
	/**
	 * Validates and processes an adapter sequence.
	 * Truncates to maximum length, validates nucleotides, converts degenerate
	 * bases to N, and removes trailing N characters.
	 *
	 * @param array Adapter sequence to validate
	 * @param maxLength Maximum length allowed
	 * @return Processed adapter sequence
	 * @throws RuntimeException If invalid nucleotides are found
	 */
	private static byte[] checkAdapter(byte[] array, int maxLength){
		if(array.length>maxLength){array=Arrays.copyOf(array, maxLength);}
		
		for(int i=0; i<array.length; i++){
			byte b=array[i];
			int x=AminoAcid.baseToNumberExtended[b];
			if(x<0 || !Tools.isLetter(b) || !Tools.isUpperCase(b)){
				throw new RuntimeException("Invalid nucleotide "+(char)b+" in literal sequence "+new String(array)+"\n"
					+ "If this was supposed to be a filename, the file was not found.");
			}
			if(AminoAcid.baseToNumber[b]<0){array[i]='N';}//Degenerate symbols become N
		}
		
		int trailingNs=0;
		for(int i=array.length-1; i>=0; i--){
			if(array[i]=='N'){trailingNs++;}
			else{break;}//FIXED [shared/Tools#004]: without this break the loop counted ALL Ns (including internal ones, e.g. from degenerate bases converted to N above), not just trailing ones, so Arrays.copyOf truncated real bases off the end.
		}
		if(trailingNs>0){
			array=Arrays.copyOf(array, array.length-trailingNs);
		}
		return array;
	}
	
	/**
	 * Converts adapter specification to array of byte arrays.
	 * @param name Adapter name, sequence, or filename
	 * @param maxLength Maximum adapter length
	 * @return Array of adapter sequences, or null if none found
	 */
	public static byte[][] toAdapters(String name, final int maxLength){
		ArrayList<byte[]> list=toAdapterList(name, maxLength);
		return list==null ? null : list.toArray(new byte[list.size()][]);
	}
	
	/** Adds a literal name or names extracted from an existing file.
	 * Existing paths take precedence over literal names. Text contributes nonempty
	 * lines; FASTA/FASTQ contributes headers without the first marker; SAM contributes
	 * nonempty record names. This lightweight extraction does not validate complete
	 * sequence records. File order and the destination's duplicate policy are retained.
	 * Owned input is closed and reported input errors propagate. On failure, names
	 * already inserted remain in the caller's collection; there is no rollback.
	 * @param s Non-null literal name or input path
	 * @param names Non-null mutable destination
	 * @param allowSubprocess Whether the byte reader may use subprocess decompression
	 * @return Number of successful Collection.add calls, excluding rejected duplicates
	 */
	public static final int addNames(String s, Collection<String> names, boolean allowSubprocess){
		int added=0;
		if(new File(s).exists()){

			int[] vector=FileFormat.testFormat(s, false, false);
			final int type=vector[0];
			final ByteFile bf=ByteFile.makeByteFile(s, allowSubprocess);
			Throwable failure=null;
			try{
				if(type==FileFormat.FASTQ){
					int num=0;
					for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine(), num++){
						if((num&3)==0 && line.length>0){
							if(names.add(new String(line, 1, line.length-1))){added++;}
						}
					}
				}else if(type==FileFormat.FASTA){
					for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
						if(line.length>0 && line[0]=='>'){
							if(names.add(new String(line, 1, line.length-1))){added++;}
						}
					}
				}else if(type==FileFormat.SAM){
					for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
						if(line.length>0 && line[0]!='@'){
							final String name=SamLine.parseNameOnly(line);
							if(name!=null && name.length()>0 && names.add(name)){added++;}
						}
					}
				}else{
					for(byte[] line=bf.nextLine(); line!=null; line=bf.nextLine()){
						if(line.length>0 && names.add(new String(line))){added++;}
					}
				}
			}catch(RuntimeException | Error e){
				failure=e;
				throw e;
			}finally{
				try{
					if(bf.close()){throw new RuntimeException("Error reading names from "+s);}
				}catch(RuntimeException | Error closing){
					if(failure==null){throw closing;}
					if(failure!=closing){failure.addSuppressed(closing);}
				}
			}
		}else{
			added=names.add(s) ? 1 : 0;
		}
		return added;
	}
	
	/**
	 * Make copies of any read with ambiguous bases to represent all possible non-ambiguous representations.
	 * @param reads A list of reads
	 * @param minlen minimum length of reads to replicate
	 * @return A list of reads with no ambiguity codes.
	 */
	public static ArrayList<Read> replicateAmbiguous(ArrayList<Read> reads, int minlen){
		ArrayList<Read> out=new ArrayList<Read>();
		for(Read r1 : reads){
			final Read r2=r1.mate;
			r1.mate=null;
			
			if(r1.containsUndefined() && r1.length()>=minlen){
				ArrayList<Read> temp=makeReplicates(r1);
				out.addAll(temp);
			}else{
				out.add(r1);
			}
			if(r2!=null){
				r2.mate=null;
				if(r2.containsUndefined() && r2.length()>=minlen){
					ArrayList<Read> temp=makeReplicates(r2);
					out.addAll(temp);
				}else{
					out.add(r2);
				}
			}
		}
		return out;
	}
	
	/**
	 * Make copies of this read to represent all possible non-ambiguous representations.
	 * Return a list of all fully-defined versions.
	 * @param r A read to replicate
	 * @return A list of reads with no ambiguity codes.
	 */
	public static ArrayList<Read> makeReplicates(final Read r){
//		System.err.println("\n***Called makeReplicates("+new String(r.bases)+")");
		ArrayList<Read> temp=null;
		if(!r.containsUndefined()){
			temp=new ArrayList<Read>();
			temp.add(r);
			return temp;
		}
		final byte[] bases=r.bases;
		for(int i=0; i<r.bases.length; i++){
			byte b=bases[i];
			if(!AminoAcid.isFullyDefined(b)){
				temp=replicateAtPosition(r, i);
				break;
			}
		}
		assert(temp!=null);
		final ArrayList<Read> out;
		if(temp.get(0).containsUndefined()){
			out=new ArrayList<Read>();
			for(Read rr : temp){
				out.addAll(makeReplicates(rr));
			}
		}else{
			out=temp;
		}
		return out;
	}
	
	/**
	 * Expands one ambiguous nucleotide into one read per permitted A/C/G/T base.
	 * Copies each bases array; other reference fields follow Read.clone's shallow
	 * copying. If present, the source quality at pos is first set to FAKE_QUAL.
	 * @param r Source read with a supported ambiguous nucleotide at pos
	 * @param pos Zero-based ambiguous-base position
	 * @return New list of reads with independent bases and shared quality state
	 */
	private static ArrayList<Read> replicateAtPosition(final Read r, final int pos){
//		System.err.println("Called replicateAtPosition("+new String(r.bases)+", "+pos+")");
		if(r.quality!=null){
			r.quality[pos]=Shared.FAKE_QUAL;
		}
		final byte[] bases=r.bases;
		final byte b=bases[pos];
		final int num=AminoAcid.baseToNumberExtended[b]&0xF;
		assert(num>0 && Integer.bitCount(num)>1 && Integer.bitCount(num)<=4) : b+", "+num;
		ArrayList<Read> out=new ArrayList<Read>(4);
		for(int i=0; i<4; i++){
			int mask=(1<<i);
			if((num&mask)==mask){
				Read rr=r.clone();
				rr.bases=rr.bases.clone();
				rr.bases[pos]=AminoAcid.numberToBase[i];
//				System.err.println("Added clone ("+new String(rr.bases)+")");
				out.add(rr);
			}
		}
		return out;
	}
	
	/** Searches the entire forward orientation before trying the reverse complement.
	 * Returns the first qualifying offset in the chosen orientation, or -1. A forward
	 * match takes precedence over any earlier reverse-complement match. Arrays must be
	 * non-null and maxMismatches nonnegative; bytes compare literally, including Ns.
	 * If reverse search is needed, small's bytes must be valid indices in
	 * baseToComplementExtended, as required by containsReverse. */
	public static final int locationOf(final byte[] big, final byte[] small, final int maxMismatches){
		int x=containsForward(big, small, maxMismatches);
		return x>=0 ? x : containsReverse(big, small, maxMismatches);
	}
	
	/** Finds the first full placement with at most maxMismatches unequal byte pairs.
	 * Arrays must be non-null and maxMismatches nonnegative. Returns -1 if absent,
	 * or zero for an empty query; the input arrays are neither changed nor copied. */
	public static final int containsForward(final byte[] big, final byte[] small, final int maxMismatches){
		final int ilimit=big.length-small.length;
//		System.err.println("Entering: ilimit="+ilimit+", maxMismatches="+maxMismatches+", small.length="+small.length);
		for(int i=0; i<=ilimit; i++){
			int mismatches=0;
			for(int j=0; j<small.length && mismatches<=maxMismatches; j++){
				final byte b=big[i+j];
				final byte s=small[j];
				if(b!=s){mismatches++;}
			}
			if(mismatches<=maxMismatches){
//				System.err.println("Returning "+i+", mismatches="+mismatches);
				return i;
			}
		}
		return -1;
	}
	
	/** Finds the first placement of small's reverse complement within big, or -1.
	 * Arrays must be non-null, maxMismatches nonnegative, and small's bytes valid indices
	 * in baseToComplementExtended. Complemented bytes compare literally; no ambiguity
	 * wildcard expansion occurs. An empty query matches at zero. Inputs are unchanged. */
	public static final int containsReverse(final byte[] big, final byte[] small, final int maxMismatches){
		final int ilimit=big.length-small.length;
		for(int i=0; i<=ilimit; i++){
			int mismatches=0;
			for(int j=0, k=small.length-1; j<small.length && mismatches<=maxMismatches; j++, k--){
				final byte b=big[i+j];
				final byte s=AminoAcid.baseToComplementExtended[small[k]];
				if(b!=s){mismatches++;}
			}
			if(mismatches<=maxMismatches){return i;}
		}
		return -1;
	}
	
	/** Removes null elements by shrinking the list.  May change list order. */
	public static final <X> int condense(ArrayList<X> list){
		if(list==null || list.size()==0){return 0;}
		int removed=0;
		
		for(int i=list.size()-1; i>=0; i--){
			if(list.get(i)==null){
				removed++;
				X last=list.get(list.size()-1);
				list.set(i, last);
				list.remove(list.size()-1);
			}
		}
		return removed;
	}
	
	/** Removes null elements by shrinking the list.  Will not change list order. */
	public static final <X> int condenseStrict(ArrayList<X> list){
		if(list==null || list.size()==0){return 0;}
		int removed=0;
		
		int insertPos=0;
		for(int i=0; i<list.size(); i++){
			X x=list.get(i);
			if(x!=null){
				if(insertPos!=i){
					assert(insertPos<i);
					while(list.get(insertPos)!=null){insertPos++;}
					assert(insertPos<i && list.get(insertPos)==null) : insertPos+", "+i; //slow, temporary
					list.set(i, null);
					list.set(insertPos, x);
				}
				insertPos++;
			}else{
				removed++;
			}
		}
		for(int i=0; i<removed; i++){
			X x=list.remove(list.size()-1);
			assert(x==null);
		}
		return removed;
	}
	
	/** Removes null elements by shrinking the array.  Will not change array order. */
	public static final <X> X[] condenseStrict(X[] array){
		if(array==null){return array;}
		int nulls=0;
		for(X x : array){if(x==null){nulls++;}}
		if(nulls==0){return array;}
		X[] array2=Arrays.copyOf(array, array.length-nulls);
		
		int j=0;
		for(X x : array){
			if(x!=null){
				array2[j]=x;
				j++;
			}
		}
		return array2;
	}
	
	/** Creates a new list without null elements. */
	public static final <X> ArrayList<X> condenseNew(ArrayList<X> list){
		ArrayList<X> temp=new ArrayList<X>(list.size());
		for(X x : list){
			if(x!=null){temp.add(x);}
		}
		return temp;
	}
	
	//This should also be correct.  I'm not sure which is faster.
//	/** Removes null elements by shrinking the list.  Will not change list order. */
//	public static final <X> int condenseStrict(ArrayList<X> list){
//		if(list==null || list.size()==0){return 0;}
//		int removed=0;
//		int last=0;
//
//		for(int i=0; i<list.size(); i++){
//			X x=list.get(i);
//			if(x==null){
//				removed++;
//			}else{
//				while(last<i && list.get(last)!=null){last++;}
//				assert(last==i || list.get(last)==null);
//				if(last!=i){
//					assert(last<i);
//					list.set(last, x);
//					list.set(i, null);
//				}
//			}
//		}
//		for(int i=0; i<removed; i++){
//			X x=list.remove(list.size()-1);
//			assert(x==null);
//		}
//		return removed;
//	}
	

//	public static final int trimSiteList(ArrayList<SiteScore> ssl, float fractionOfMax, boolean retainPaired){
////		assert(false);
//		if(ssl==null || ssl.size()==0){return -999999;}
//		if(ssl.size()==1){return ssl.get(0).score;}
//		int maxScore=-999999;
//		for(SiteScore ss : ssl){
//			maxScore=Tools.max(maxScore, ss.score);
//		}
//
//		int cutoff=(int) (maxScore*fractionOfMax);
//		trimSitesBelowCutoff(ssl, cutoff, retainPaired);
////		trimSitesBelowCutoffInplace(ssl, cutoff);
//		return maxScore;
//	}
	
	/** minSitesToRetain should be set to 1 if the list is not sorted by score (for efficiency of removal).  Otherwise, it can be higher. */
	public static final int trimSiteList(ArrayList<SiteScore> ssl, float fractionOfMax, boolean retainPaired, boolean retainSemiperfect,
			int minSitesToRetain, int maxSitesToRetain){
//		assert(false);
		if(ssl==null || ssl.size()==0){return -999999;}
		if(ssl.size()==1){return ssl.get(0).score;}
		int maxScore=-999999;
		
		if(minSitesToRetain>1 && minSitesToRetain<ssl.size()){
			assert(inOrder(ssl));
			maxScore=ssl.get(0).score;
		}else{
			for(SiteScore ss : ssl){
				maxScore=Tools.max(maxScore, ss.score);
			}
		}
		
		int cutoff=(int) (maxScore*fractionOfMax);
		trimSitesBelowCutoff(ssl, cutoff, retainPaired, retainSemiperfect, minSitesToRetain, maxSitesToRetain);
		return maxScore;
	}
	
	/** minSitesToRetain should be set to 1 if the list is not sorted by score.  Otherwise, it can be higher. */
	public static final void trimSiteListByMax(ArrayList<SiteScore> ssl, int cutoff, boolean retainPaired, boolean retainSemiperfect,
			int minSitesToRetain, int maxSitesToRetain){
//		assert(false);
		if(ssl==null || ssl.size()==0){return;}
		if(ssl.size()==1){return;}
		
		trimSitesBelowCutoff(ssl, cutoff, retainPaired, retainSemiperfect, minSitesToRetain, maxSitesToRetain);
	}
	
	/**
	 * Checks if list elements are in ascending sorted order.
	 * Uses compareTo method to verify each element is less than or equal to next.
	 * @param list List to check for ordering
	 * @return true if list is sorted in ascending order, false otherwise
	 */
	public static final <X extends Comparable<? super X>> boolean inOrder(ArrayList<X> list){
		if(list==null || list.size()<2){return true;}
		for(int i=1; i<list.size(); i++){
			X xa=list.get(i-1);
			X xb=list.get(i);
			if(xa.compareTo(xb)>0){return false;}
		}
		return true;
	}
	

	
	/**
	 * Merges duplicate alignment sites with same genomic position.
	 * Combines scoring information from sites that map to identical locations.
	 * Optionally merges sites with different gap structures at same position.
	 *
	 * @param list List of SiteScore objects to merge
	 * @param doAssertions Whether to perform assertion checks
	 * @param mergeDifferentGaps Whether to merge sites with different gap patterns
	 * @return Number of sites removed through merging
	 */
	public static final int mergeDuplicateSites(ArrayList<SiteScore> list, boolean doAssertions, boolean mergeDifferentGaps){
		if(list==null || list.size()<2){return 0;}
		Shared.sort(list, SiteScore.PCOMP);
		
		int removed=0;
		
		SiteScore a=list.get(0);
		for(int i=1; i<list.size(); i++){
			SiteScore b=list.get(i);
			if(a.positionalMatch(b, true)){
				
				if(doAssertions){
					if(!(a.perfect==b.perfect ||
							(a.perfect && (a.score>b.score || a.slowScore>b.slowScore)))){
						throw new RuntimeException("\n"+SiteScore.header()+"\n"+a.toText()+"\n"+b.toText()+"\n");
					}

					assert(a.perfect==b.perfect ||
							(a.perfect && (a.score>b.score || a.slowScore>b.slowScore))) :
								"\n"+SiteScore.header()+"\n"+a.toText()+"\n"+b.toText()+"\n";
				}
				
				a.setSlowScore(max(a.slowScore, b.slowScore));
//				a.setPairedScore(a.pairedScore<=0 && b.pairedScore<=0 ? 0 : max(a.slowScore+1, a.pairedScore, b.pairedScore));
				a.setPairedScore((a.pairedScore<=a.slowScore && b.pairedScore<=a.slowScore) ? 0 : max(0, a.pairedScore, b.pairedScore));
				a.setScore(max(a.score, b.score));
				a.perfect=(a.perfect || b.perfect);
				a.semiperfect=(a.semiperfect || b.semiperfect);
				
				removed++;
				list.set(i, null);
			}else if(mergeDifferentGaps && a.positionalMatch(b, false)){ //Same outermost boundaries, different gaps
				
				SiteScore better=null;
				if(a.score!=b.score){
					better=(a.score>b.score ? a : b);
				}else if(a.slowScore!=b.slowScore){
					better=(a.slowScore>b.slowScore ? a : b);
				}else if(a.pairedScore!=b.pairedScore){
					better=(a.pairedScore>b.pairedScore ? a : b);
				}else{
					better=a;
				}
				
				a.setSlowScore(max(a.slowScore, b.slowScore));
				a.setPairedScore((a.pairedScore<=a.slowScore && b.pairedScore<=a.slowScore) ? 0 : max(0, a.pairedScore, b.pairedScore));
				a.setScore(max(a.score, b.score));
				a.perfect=(a.perfect || b.perfect);//TODO: This is not correct.  And perfect sites should not have gaps anyway.
				a.semiperfect=(a.semiperfect || b.semiperfect);
				a.gaps=better.gaps;
				
				removed++;
				list.set(i, null);
			}
			else{
				a=b;
			}
		}

//		if(removed>0){condense(list);}
		if(removed>0){condenseStrict(list);}
		return removed;
	}
	

	
	/**
	 * Removes lower-quality overlapping alignment sites.
	 * Identifies overlapping sites on same strand and removes inferior ones.
	 * Uses complex scoring hierarchy including perfect, semiperfect, and regular scores.
	 *
	 * @param list List of SiteScore objects to process
	 * @param subsumeIfOnlyStartMatches Whether to subsume when only start positions match
	 * @param subsumeInexact Whether to subsume inexact alignments
	 * @return Number of sites removed
	 */
	public static final int subsumeOverlappingSites(ArrayList<SiteScore> list, boolean subsumeIfOnlyStartMatches, boolean subsumeInexact){
		if(list==null || list.size()<2){return 0;}
		Shared.sort(list, SiteScore.PCOMP);
		
		int removed=0;
		
		
		for(int i=0; i<list.size(); i++){
			SiteScore a=list.get(i);
			
			assert(a==null || !a.perfect || a.semiperfect);
			
			boolean overlappingA=true;
			if(a!=null){
				for(int j=i+1; overlappingA && j<list.size(); j++){
					SiteScore b=list.get(j);
					assert(b==null || !b.perfect || b.semiperfect);
					if(b!=null){
						overlappingA=(a.chrom==b.chrom && b.start<a.stop && b.stop>a.start);
						if(overlappingA && a.strand==b.strand){
							
							SiteScore better=null;
							if(a.perfect!=b.perfect){
								better=a.perfect ? a : b;
							}else if(a.semiperfect!=b.semiperfect){
								better=a.semiperfect ? a : b;
							}else if(a.score!=b.score){
								better=(a.score>b.score ? a : b);
							}else if(a.slowScore!=b.slowScore){
								better=(a.slowScore>b.slowScore ? a : b);
							}else if(a.pairedScore!=b.pairedScore){
								better=(a.pairedScore>b.pairedScore ? a : b);
							//FIXED [shared/Tools#009]: this condition DUPLICATED the pairedScore test above (always false here), so the
							//quickScore tiebreak was dead code and control fell to else{better=a}. Now correctly tests a.quickScore!=b.quickScore.
							}else if(a.quickScore!=b.quickScore){
								better=(a.quickScore>b.quickScore ? a : b);
							}else{
								better=a;
							}
							
//							if((a.perfect && b.perfect) || (a.semiperfect && b.semiperfect)){
							if(a.semiperfect && b.semiperfect){
								if(a.start==b.start || a.stop==b.stop){
									list.set(i, better);
									list.set(j, null);
									removed++;
									a=better;
								}else{
									//retain both of them
								}
							}else if(a.perfect || b.perfect){
								list.set(i, better);
								list.set(j, null);
								removed++;
								a=better;
							}else if(a.semiperfect || b.semiperfect){
								if(a.start==b.start && a.stop==b.stop){
									list.set(i, better);
									list.set(j, null);
									removed++;
									a=better;
								}else{
									//retain both of them
								}
							}else if(subsumeInexact || (a.start==b.start && (subsumeIfOnlyStartMatches || a.stop==b.stop))){
								assert(!a.semiperfect && !a.perfect && !b.semiperfect && !b.perfect);
								a.setLimits(min(a.start, b.start), max(a.stop, b.stop));
								a.setSlowScore(max(a.slowScore, b.slowScore));
								a.setPairedScore(a.pairedScore<=0 && b.pairedScore<=0 ? 0 : max(a.slowScore+1, a.pairedScore, b.pairedScore));
								a.quickScore=max(a.quickScore, b.quickScore);
								a.setScore(max(a.score, b.score, a.pairedScore));
								a.gaps=better.gaps;//Warning!  Merging gaps would be better; this could cause out-of-bounds.
								//TODO: Test for a subsumption length limit.
								list.set(j, null);
								removed++;
							}
						}
					}
				}
			}
		}
		
//		if(removed>0){condense(list);}
		if(removed>0){condenseStrict(list);}
		return removed;
	}
	

	
	/**
	 * Removes overlapping alignment sites, keeping the best scoring ones.
	 * More conservative than subsume - only removes when sites clearly overlap
	 * and one is superior in score.
	 *
	 * @param list List of SiteScore objects to process
	 * @param requireAMatchingEnd Whether overlapping sites must share start or end
	 * @return Number of sites removed
	 */
	public static final int removeOverlappingSites(ArrayList<SiteScore> list, boolean requireAMatchingEnd){
		if(list==null || list.size()<2){return 0;}
		Shared.sort(list, SiteScore.PCOMP);
		
		int removed=0;
		
		
		for(int i=0; i<list.size(); i++){
			SiteScore a=list.get(i);
			boolean overlappingA=true;
			if(a!=null){
				for(int j=i+1; overlappingA && j<list.size(); j++){
					SiteScore b=list.get(j);
					if(b!=null){
						overlappingA=(a.chrom==b.chrom && b.start<a.stop && b.stop>a.start);
						if(overlappingA && a.strand==b.strand){
							
							SiteScore better=null;
							if(a.perfect!=b.perfect){
								better=a.perfect ? a : b;
							}else if(a.score!=b.score){
								better=(a.score>b.score ? a : b);
							}else if(a.slowScore!=b.slowScore){
								better=(a.slowScore>b.slowScore ? a : b);
							}else if(a.pairedScore!=b.pairedScore){
								better=(a.pairedScore>b.pairedScore ? a : b);
							//FIXED [shared/Tools#009]: this condition DUPLICATED the pairedScore test above (always false here), so the
							//quickScore tiebreak was dead code and control fell to else{better=a}. Now correctly tests a.quickScore!=b.quickScore.
							}else if(a.quickScore!=b.quickScore){
								better=(a.quickScore>b.quickScore ? a : b);
							}else{
								better=a;
							}
							
							if(a.start==b.start && a.stop==b.stop){
								list.set(i, better);
								list.set(j, null);
								a=better;
								removed++;
							}else if(a.start==b.start || a.stop==b.stop){ //In this case they cannot both be perfect
								list.set(i, better);
								list.set(j, null);
								a=better;
								removed++;
							}else if(!requireAMatchingEnd && a.score!=b.score){
								list.set(i, better);
								list.set(j, null);
								a=better;
								removed++;
							}
						}
					}
				}
			}
		}
		
//		if(removed>0){condense(list);}
		if(removed>0){condenseStrict(list);}
		return removed;
	}
	

	
	/** Counts eligible alternatives to the best mapping for ambiguity detection.
	 * Requires non-null sites in descending score order and a nonnegative threshold;
	 * the list and sites must remain stable during the call. Uses the inclusive
	 * int cutoff best.score-thresh. Counts the best site, then each eligible site
	 * unless it shares a start or stop with the best site on the same chromosome.
	 * Strand is not distinguished by that heuristic; other alternatives are not
	 * deduplicated against each other. Null or empty lists return zero. */
	public static final int countTopScores(ArrayList<SiteScore> list, int thresh){
		assert(thresh>=0) : thresh;
		if(list==null){return 0;}
		final int size=list.size();
		if(size<2){return size;}
		int count=1;
		final SiteScore ss=list.get(0);
		final int limit=ss.score-thresh;
		final int start=ss.start, stop=ss.stop, chrom=ss.chrom;
		
		for(int i=1; i<size; i++){
			final SiteScore ss2=list.get(i);
			if(ss2.score<limit){break;}
			if(ss2.start==start || ss2.stop==stop){
				if(ss2.chrom!=chrom){count++;}
			}else{
				count++;
			}
		}
		return count;
	}
	

	
	/** Assumes list is sorted by NON-PAIRED score.
	 * Returns number removed. */
	public static final int removeLowQualitySitesPaired(ArrayList<SiteScore> list, int maxSwScore, float multSingle, float multPaired){
		if(list==null || list.size()==0){return 0;}
		
		assert(multSingle>=multPaired);
		
		int initialSize=list.size();
		final int swScoreThresh=(int)(maxSwScore*multSingle); //Change low-quality alignments to no-hits.
		final int swScoreThreshPaired=(int)(maxSwScore*multPaired);
		if(list.get(0).score<swScoreThreshPaired){list.clear(); return initialSize;}
		
		for(int i=list.size()-1; i>=0; i--){
			SiteScore ss=list.get(i);
			assert(ss.score==ss.slowScore) : ss.quickScore+", "+ss.slowScore+", "+ss.pairedScore+", "+ss.score+"\n"+ss;
			assert(i==0 || ss.slowScore<=list.get(i-1).slowScore) : "List is not sorted by singleton score!";
			if(ss.pairedScore>0){
				assert(ss.pairedScore>ss.quickScore || ss.pairedScore>ss.slowScore) : ss;
				if(ss.slowScore<swScoreThreshPaired){list.remove(i);}
			}else{
				assert(ss.pairedScore<=0) : ss.toText();
				if(ss.slowScore<swScoreThresh){list.remove(i);}
			}
		}
		
		return initialSize-list.size();
	}
	

	
//	/** Assumes list is sorted by NON-PAIRED score.
//	 * Returns number removed. */
//	public static final int removeLowQualitySitesUnpaired(ArrayList<SiteScore> list, int maxSwScore, float multSingle){
//		if(list==null || list.size()==0){return 0;}
//
//		int initialSize=list.size();
//		final int swScoreThresh=(int)(maxSwScore*multSingle); //Change low-quality alignments to no-hits.
//		if(list.get(0).score<swScoreThresh){list.clear(); return initialSize;}
//
////		for(int i=list.size()-1; i>=0; i--){
//		for(int i=list.size()-1; i>1; i--){
//			SiteScore ss=list.get(i);
//			assert(ss.score==ss.slowScore);
//			assert(i==0 || ss.slowScore<=list.get(i-1).slowScore) : "List is not sorted by singleton score!";
//			assert(ss.pairedScore==0) : ss.toText();
//			if(ss.slowScore<swScoreThresh){list.remove(i);}
//		}
//
//		return initialSize-list.size();
//	}

	
	/** Assumes list is sorted by NON-PAIRED score.
	 * Returns number removed. */
	public static final int removeLowQualitySitesUnpaired(ArrayList<SiteScore> list, int thresh){
		if(list==null || list.size()==0){return 0;}
		
		int initialSize=list.size();
		if(list.get(0).score<thresh){list.clear(); return initialSize;}
		
//		for(int i=list.size()-1; i>=0; i--){
		for(int i=list.size()-1; i>1; i--){
			SiteScore ss=list.get(i);
			assert(ss.score==ss.slowScore || (ss.score<=0 && ss.slowScore<=0)) : ss;
			assert(i==0 || ss.slowScore<=list.get(i-1).slowScore) : "List is not sorted by singleton score!";
			assert(ss.pairedScore<=0) : ss.toText();
			if(ss.slowScore<thresh){list.remove(i);}
		}
		
		return initialSize-list.size();
	}
	

	
	/** Assumes list is sorted by NON-PAIRED score.
	 * Returns number removed. */
	public static final int removeLowQualitySitesPaired2(ArrayList<SiteScore> list, int maxSwScore, float multSingle, float multPaired, int expectedSites){
		if(list==null || list.size()==0){return 0;}
		
		assert(multSingle>=multPaired);
		
		int initialSize=list.size();
		final int swScoreThresh=(int)(maxSwScore*multSingle); //Change low-quality alignments to no-hits.
		final int swScoreThreshPaired=(int)(maxSwScore*multPaired);
		final int swScoreThresh2=(int)(maxSwScore*multSingle*1.2f);
		final int swScoreThreshPaired2=(int)(maxSwScore*multPaired*1.1f);
		if(list.get(0).score<swScoreThreshPaired){list.clear(); return initialSize;}
		final int nthBest=list.get(Tools.min(list.size(), expectedSites)-1).score-maxSwScore/64;
		
		for(int i=list.size()-1, min=expectedSites*2; i>min; i--){
			if(list.get(i).slowScore>=nthBest){break;}
			list.remove(i);
		}
		
		for(int i=list.size()-1; i>=0; i--){
			SiteScore ss=list.get(i);
			assert(ss.score==ss.slowScore);
			assert(i==0 || ss.slowScore<=list.get(i-1).slowScore) : "List is not sorted by singleton score!";
			if(ss.pairedScore>0){
				int thresh=(i>=expectedSites ? swScoreThreshPaired2 : swScoreThreshPaired);
				assert(ss.pairedScore>ss.quickScore || ss.pairedScore>ss.slowScore) : ss;
				if(ss.slowScore<thresh){list.remove(i);}
			}else{
				int thresh=(i>=expectedSites ? swScoreThresh2 : swScoreThresh);
//				assert(ss.pairedScore==0) : ss.toText(); //Disable in case of negative values
				if(ss.slowScore<thresh){list.remove(i);}
			}
		}
		
		return initialSize-list.size();
	}
	

	
	/** Assumes list is sorted by NON-PAIRED score.
	 * Returns number removed.
	 * This has a couple of changes (like potentially removing the second-best site) that make it applicable to SKIMMER not MAPPER.
	 * */
	public static final int removeLowQualitySitesUnpaired2(ArrayList<SiteScore> list, int maxSwScore, float multSingle, int expectedSites){
		if(list==null || list.size()==0){return 0;}
		
		for(int i=expectedSites/2; i<list.size(); i++){
			if(list.get(i).perfect){expectedSites++;}
		}
		
		int initialSize=list.size();
		final int swScoreThresh=(int)(maxSwScore*multSingle); //Change low-quality alignments to no-hits.
		final int swScoreThresh2=(int)(maxSwScore*multSingle*1.2f); //Change low-quality alignments to no-hits.
		if(list.get(0).score<swScoreThresh){list.clear(); return initialSize;}
		final int nthBest=list.get(Tools.min(list.size(), expectedSites)-1).score-maxSwScore/64;
		
		for(int i=list.size()-1, min=expectedSites*2; i>min; i--){
			if(list.get(i).slowScore>=nthBest){break;}
			list.remove(i);
		}
		
//		for(int i=list.size()-1; i>=0; i--){
		for(int i=list.size()-1; i>=1; i--){
			SiteScore ss=list.get(i);
			assert(ss.score==ss.slowScore);
			assert(i==0 || ss.slowScore<=list.get(i-1).slowScore) : "List is not sorted by singleton score!";
			assert(ss.pairedScore<=0) : ss.toText(); //This was "==0" but that makes the assertion fire for negative values.
			int thresh=(i>=expectedSites ? swScoreThresh2 : swScoreThresh);
			if(ss.slowScore<thresh){list.remove(i);}
		}
		
		return initialSize-list.size();
	}
	
	
//	public static final void trimSitesBelowCutoff(ArrayList<SiteScore> ssl, int cutoff, boolean retainPaired){
//		trimSitesBelowCutoff(ssl, cutoff, retainPaired, 1);
//	}
	
	
//	public static final void trimSitesBelowCutoff(ArrayList<SiteScore> ssl, int cutoff, boolean retainPaired, int minSitesToRetain){
////		assert(false);
//		assert(minSitesToRetain>=1);
//		if(ssl==null || ssl.size()<minSitesToRetain){return;}
//
//		ArrayList<SiteScore> ssl2=new ArrayList<SiteScore>(ssl.size());
//		for(SiteScore ss : ssl){
//			if(ss.score>=cutoff || (retainPaired && ss.pairedScore>0)){
//				ssl2.add(ss);
//			}
//		}
//
////		Shared.sort(ssl2);
////		System.err.println("Cutoff: "+cutoff);
////		for(SiteScore ss : ssl2){
////			System.err.print("("+ss.chrom+", "+ss.score+"), ");
////		}
////		System.err.println();
//
//		if(ssl2.size()==ssl.size()){return;}
////		System.err.println("cutoff: "+cutoff+",\tsize: "+ssl.size()+" -> "+ssl2.size());
//		ssl.clear();
//		ssl.addAll(ssl2);
//	}
	
	
	/**
	 * Removes low-scoring alignment sites from list while maintaining minimum count.
	 * Processes sites in reverse order to preserve indices during removal.
	 * @param ssl Site score list to filter
	 * @param cutoff Minimum score threshold
	 * @param retainPaired Whether to keep paired sites regardless of score
	 * @param retainSemiperfect Whether to keep semiperfect sites regardless of score
	 * @param minSitesToRetain Minimum sites to keep
	 * @param maxSitesToRetain Maximum sites to keep
	 */
	public static final void trimSitesBelowCutoff(ArrayList<SiteScore> ssl, int cutoff, boolean retainPaired, boolean retainSemiperfect,
			int minSitesToRetain, int maxSitesToRetain){
//		assert(false);
		assert(minSitesToRetain>=1);
		assert(maxSitesToRetain>minSitesToRetain) : maxSitesToRetain+", "+minSitesToRetain+"\nError - maxsites2 must be greater than "+minSitesToRetain+"!";
		if(ssl==null || ssl.size()<=minSitesToRetain){return;}
		while(ssl.size()>maxSitesToRetain){ssl.remove(ssl.size()-1);}
		
		int removed=0;
		final int maxToRemove=ssl.size()-minSitesToRetain;
		
		assert(minSitesToRetain==1 || inOrder(ssl));
		
		if(retainPaired){
			for(int i=ssl.size()-1; i>=0; i--){
				SiteScore ss=ssl.get(i);
				if(!retainSemiperfect || !ss.semiperfect){
					if(ss.score<cutoff && ss.pairedScore<=0){
						ssl.set(i, null);
						removed++;
						if(removed>=maxToRemove){
							assert(removed==maxToRemove);
							break;
						}
					}
				}
			}
		}else{
			for(int i=ssl.size()-1; i>=0; i--){
				SiteScore ss=ssl.get(i);
				if(!retainSemiperfect || !ss.semiperfect){
					if(ss.score<cutoff){
						ssl.set(i, null);
						removed++;
						if(removed>=maxToRemove){
							assert(removed==maxToRemove);
							break;
						}
					}
				}
			}
		}
		
		if(removed>0){
			condenseStrict(ssl);
		}
		assert(ssl.size()>=minSitesToRetain);
	}
	
	//Messes up order
//	public static final void trimSitesBelowCutoffInplace(ArrayList<SiteScore> ssl, int cutoff, boolean retainPaired){
////		assert(false);
//		if(ssl==null || ssl.size()<2){return;}
//
//		for(int i=0; i<ssl.size(); i++){
//			SiteScore ss=ssl.get(i);
//			if(ss.score<cutoff && (!retainPaired || ss.pairedScore==0)){
//				SiteScore temp=ssl.remove(ssl.size()-1);
//				if(i<ssl.size()){
//					ssl.set(i, temp);
//					i--;
//				}
//			}
//		}
//	}
	
	/**
	 * Creates safe string representation of byte array with printable character preview.
	 * Shows both numeric array format and ASCII interpretation if printable.
	 * @param array Byte array to convert
	 * @return String representation with both numeric and ASCII views
	 */
	public static CharSequence toStringSafe(byte[] array){
		if(array==null){return "null";}
		StringBuilder sb=new StringBuilder();
		sb.append(Arrays.toString(array));
		if(array.length<1 || array[0]<32 || array[0]>126){return sb;}
		sb.append('\n');
		for(int i=0; i<array.length; i++){
			byte b=array[i];
			if(b<32 || b>126){break;}
			sb.append((char)b);
		}
		return sb;
	}
	
	/**
	 * Tests equality between two long arrays element-by-element.
	 * @param a First long array
	 * @param b Second long array
	 * @return True if arrays are equal in length and all elements match
	 */
	public static boolean equals(long[] a, long[] b){
		if(a==b){return true;}
		if(a==null || b==null){return false;}
		if(a.length!=b.length){return false;}
		for(int i=0; i<a.length; i++){
			if(a[i]!=b[i]){return false;}
		}
		return true;
	}
	
	/**
	 * Tests equality between two int arrays element-by-element.
	 * @param a First int array
	 * @param b Second int array
	 * @return True if arrays are equal in length and all elements match
	 */
	public static boolean equals(int[] a, int[] b){
		if(a==b){return true;}
		if(a==null || b==null){return false;}
		if(a.length!=b.length){return false;}
		for(int i=0; i<a.length; i++){
			if(a[i]!=b[i]){return false;}
		}
		return true;
	}
	
	/**
	 * Tests equality between two float arrays element-by-element.
	 * @param a First float array
	 * @param b Second float array
	 * @return True if arrays are equal in length and all elements match
	 */
	public static boolean equals(float[] a, float[] b){
		if(a==b){return true;}
		if(a==null || b==null){return false;}
		if(a.length!=b.length){return false;}
		for(int i=0; i<a.length; i++){
			if(a[i]!=b[i]){return false;}
		}
		return true;
	}
	
	/**
	 * Tests equality between two byte arrays element-by-element.
	 * @param a First byte array
	 * @param b Second byte array
	 * @return True if arrays are equal in length and all elements match
	 */
	public static boolean equals(byte[] a, byte[] b){//TODO: Vectorize
		if(a==b){return true;}
		if(a==null || b==null){return false;}
		if(a.length!=b.length){return false;}
		for(int i=0; i<a.length; i++){
			if(a[i]!=b[i]){return false;}
		}
		return true;
	}
	
	/**
	 * Tests equality between String and byte array character-by-character.
	 * @param a String to compare
	 * @param b Byte array to compare
	 * @return True if string and array have same length and matching characters
	 */
	public static boolean equals(String a, byte[] b){
		if(a==null || b==null){
			return (a==null && b==null);
		}
		if(a.length()!=b.length){return false;}
		for(int i=0; i<b.length; i++){
			if(a.charAt(i)!=b[i]){return false;}
		}
		return true;
	}
	
	/**
	 * Tests equality between substring regions of two strings.
	 * @param a First string
	 * @param b Second string
	 * @param from Starting index (inclusive)
	 * @param toExclusive Ending index (exclusive)
	 * @return True if substring regions match
	 */
	public static boolean equalsSubstring(String a, String b, int from, int toExclusive){
		if(a==null || b==null || a.length()<toExclusive || b.length()<toExclusive){return false;}
		boolean equal=true;
		for(int i=from; i<toExclusive && equal; i++){
			equal=(a.charAt(i)==b.charAt(i));
		}
		return equal;
	}
	
	/** Compares b at exactly start, without searching later offsets.
	 * @param a Reference bytes
	 * @param b Query bytes
	 * @param start Nonnegative reference offset
	 * @return True for a complete match or two null arrays; false for one null array
	 */
	public static boolean contains(byte[] a, byte[] b, int start){
		if(a==null || b==null){
			return (a==null && b==null);
		}
		if(a.length-start<b.length){return false;}
		for(int i=start, j=0; j<b.length; i++, j++){
			if(a[i]!=b[j]){return false;}
		}
		return true;
	}
	
	/** Compares b at exactly start using UTF-16 code units, without searching later offsets.
	 * @param a Reference string
	 * @param b Query string
	 * @param start Nonnegative reference offset
	 * @return True for a complete match or two null strings; false for one null string
	 */
	public static boolean contains(String a, String b, int start){
		if(a==null || b==null){
			return (a==null && b==null);
		}
		if(a.length()-start<b.length()){return false;}
		for(int i=start, j=0; j<b.length(); i++, j++){
			if(a.charAt(i)!=b.charAt(j)){return false;}
		}
		return true;
	}
	
	/** Tests a string at the beginning of a byte array without decoding or case folding.
	 * @param array Reference bytes; null returns false
	 * @param s Query UTF-16 code units compared directly with signed bytes; null returns false
	 * @return True for a complete prefix match, including an empty query in a non-null array
	 */
	public static boolean startsWith(byte[] array, String s){
		return startsWith(array, s, 0);
	}

	/**
	 * Tests equality between byte array and string.
	 * @param array Byte array to compare
	 * @param s String to compare
	 * @return True if array and string have same length and matching characters
	 */
	public static boolean equals(byte[] array, String s){
		return array.length==s.length() && startsWith(array, s, 0);
	}
	
	/** Tests a byte prefix literally, without case folding.
	 * @param array Reference bytes; null returns false
	 * @param s Query bytes; null returns false
	 * @return True if the complete prefix matches, including an empty query
	 */
	public static boolean startsWith(byte[] array, byte[] s){
		return startsWith(array, s, 0);
	}
	
	/** Tests a string suffix without decoding or case folding.
	 * @param array Reference bytes; null returns false
	 * @param s Query UTF-16 code units compared directly with signed bytes; null returns false
	 * @return True if the complete suffix matches, including an empty query
	 */
	public static boolean endsWith(byte[] array, String s){
		if(s==null || array==null){return false;}
		if(s.length()>array.length){return false;}
		for(int i=s.length()-1, j=array.length-1; i>=0 && j>=0; i--, j--){
			if(s.charAt(i)!=array[j]){return false;}
		}
		return true;
	}
	
	/**
	 * Tests if string ends with alphabetic character.
	 * @param s String to test
	 * @return True if string is non-empty and ends with letter
	 */
	public static boolean endsWithLetter(String s){
		if(s==null || s.length()==0){return false;}
		return Character.isLetter(s.charAt(s.length()-1));
	}
	
	/** Tests the final UTF-16 code unit; null or empty strings return false. */
	public static boolean endsWith(String s, char c){
		if(s==null || s.length()==0){return false;}
		return s.charAt(s.length()-1)==c;
	}
	
	/**
	 * Tests if byte array ends with alphabetic character.
	 * @param s Byte array to test
	 * @return True if array is non-empty and ends with letter
	 */
	public static boolean endsWithLetter(byte[] s){
		if(s==null || s.length==0){return false;}
		return Character.isLetter(s[s.length-1]);
	}
	
	/**
	 * Tests the first UTF-16 character without changing the string.
	 * @param s String to inspect; null or empty returns false
	 * @param b Character to match
	 * @return True if the first character equals b
	 */
	public static boolean startsWith(String s, char b){
		return s!=null && s.length()>0 && s.charAt(0)==b;
	}
	
	/**
	 * Compares the first UTF-16 character with the signed byte value.
	 * @param s String to inspect; null or empty returns false
	 * @param b Byte value to match; negative values cannot match a UTF-16 character
	 * @return True if the first character equals b
	 */
	public static boolean startsWith(String s, byte b){
		return s!=null && s.length()>0 && s.charAt(0)==b;
	}
	
	/** Tests the first byte after narrowing b to its low eight bits.
	 * @param array Reference bytes; null or empty returns false
	 * @param b Character narrowed to byte
	 * @return True if the first byte equals the narrowed character
	 */
	public static boolean startsWith(byte[] array, char b){
		return startsWith(array, (byte)b, 0);
	}
	
	/** Tests the first byte literally, without case folding.
	 * @param array Reference bytes; null or empty returns false
	 * @param b Byte to match
	 * @return True if the first byte equals b
	 */
	public static boolean startsWith(byte[] array, byte b){
		return startsWith(array, b, 0);
	}
	
	/** Tests one byte at a nonnegative offset.
	 * @param array Reference bytes; null returns false
	 * @param b Byte to match
	 * @param initialPos Nonnegative reference offset
	 * @return True if a byte exists at the offset and equals b
	 */
	public static boolean startsWith(byte[] array, byte b, int initialPos){
		if(array==null || array.length-initialPos<1){return false;}
		return array[initialPos]==b;
	}
	
	/** Tests a string at exactly the supplied offset without decoding or case folding.
	 * @param array Reference bytes; null returns false
	 * @param s Query UTF-16 code units compared directly with signed bytes; null returns false
	 * @param initialPos Nonnegative reference offset
	 * @return True if the complete query fits and matches; an empty query matches at the array end
	 */
	public static boolean startsWith(byte[] array, String s, int initialPos){
		//FIXED [shared/Tools.startsWith#001]: was `for(i=initialPos; i<s.length(); i++) array[i] vs s.charAt(i)` (same index into both) + guard `array.length+initialPos<s.length()`. That only matched the intended "does array AT initialPos begin with s" contract when initialPos==0; for initialPos>=s.length() the loop was empty → returned true unconditionally (var2 SN:/LN:/AD= asserts vacuous; FindAncestor mis-stripped non-gi| tokens). Now compares array[initialPos+i] vs s[i]; guard needs array long enough to hold s at initialPos.
		if(array==null || s==null || array.length-initialPos<s.length()){return false;}
		for(int i=0; i<s.length(); i++){
			if(array[initialPos+i]!=s.charAt(i)){return false;}
		}
		return true;
	}
	
	/** Tests a byte query at exactly the supplied offset without case folding.
	 * @param array Reference bytes; null returns false
	 * @param s Query bytes; null returns false
	 * @param initialPos Nonnegative reference offset
	 * @return True if the complete query fits and matches; an empty query matches at the array end
	 */
	public static boolean startsWith(byte[] array, byte[] s, int initialPos){
		//FIXED [shared/Tools.startsWith#001]: identical defect to the String twin above — same-index compare + wrong guard made initialPos>0 broken (empty loop → true). Now array[initialPos+i] vs s[i].
		if(array==null || s==null || array.length-initialPos<s.length){return false;}
		for(int i=0; i<s.length; i++){
			if(array[initialPos+i]!=s[i]){return false;}
		}
		return true;
	}

	/**
	 * Lexicographically compares two byte arrays.
	 * Uses signed byte ordering, with null before non-null arrays. Returns a
	 * negative value, zero, or a positive value for less than, equal, or greater than.
	 * @param a First byte array
	 * @param b Second byte array
	 * @return Comparison result
	 */
	public static int compare(byte[] a, byte[] b){
		if(a==b){return 0;}
		if(a==null){return -1;}
		if(b==null){return 1;}
		int lim=min(a.length, b.length);
		for(int i=0; i<lim; i++){
			if(a[i]!=b[i]){return a[i]-b[i];}
		}
		return a.length-b.length;
	}

	/**
	 * Fills three-dimensional long array with specified value.
	 * @param matrix 3D array to fill
	 * @param x Value to fill with
	 */
	public static void fill(long[][][] matrix, int x){
		for(long[][] sub : matrix){
			fill(sub, x);
		}
	}

	/**
	 * Fills two-dimensional long array with specified value.
	 * @param matrix 2D array to fill
	 * @param x Value to fill with
	 */
	public static void fill(long[][] matrix, int x){
		for(long[] sub : matrix){
			if(sub!=null){Arrays.fill(sub, x);}
		}
	}

	//TODO: Vectorize all below
	/**
	 * Computes sum of byte array elements as integer.
	 * @param array Byte array to sum
	 * @return Sum of array elements as int
	 */
	public static int sumInt(byte[] array){
		long x=0;
		for(byte y : array){x+=y;}
		assert(x<=Integer.MAX_VALUE && x>=Integer.MIN_VALUE) : x;
		return (int)x;
	}

	/** Scales in place, rounding each product to long and narrowing to int.
	 * Int narrowing can wrap; Math.round's NaN/saturation rules apply first.
	 * @return The supplied non-null array */
	public static int[] multiplyBy(int[] array, double mult){
		for(int i=0; i<array.length; i++){
			array[i]=(int)Math.round(array[i]*mult);
		}
		return array;
	}

	/** Scales in place with ordinary float arithmetic; returns the supplied array. */
	public static float[] multiplyBy(float[] array, float mult){
		for(int i=0; i<array.length; i++){
			array[i]=array[i]*mult;
		}
		return array;
	}

	/** Scales in place via double products and Math.round, including its saturation rules.
	 * @return The supplied non-null array */
	public static long[] multiplyBy(long[] array, double mult){
		for(int i=0; i<array.length; i++){
			array[i]=Math.round(array[i]*mult);
		}
		return array;
	}

	/** Scales each row in place using the long-array rounding contract.
	 * The matrix and all rows must be non-null. Shared rows are visited for each
	 * occurrence; returns the supplied matrix. */
	public static long[][] multiplyBy(long[][] matrix, double mult){
		for(long[] array : matrix){
			multiplyBy(array, mult);
		}
		return matrix;
	}

	/** Scales all nested rows in place and returns the supplied matrix.
	 * All nested arrays must be non-null; shared rows are visited for each occurrence. */
	public static long[][][] multiplyBy(long[][][] matrix, double mult){
		for(long[][] array : matrix){
			multiplyBy(array, mult);
		}
		return matrix;
	}

	/**
	 * Adds corresponding elements of two int arrays in-place.
	 * @param array Target array to modify
	 * @param incr Array of values to add
	 */
	public static void add(int[] array, int[] incr){
		for(int i=0; i<array.length; i++){
			array[i]+=incr[i];
		}
	}

	/** Adds incr to each element of the supplied non-null array in place. */
	public static void add(float[] array, float incr){
		for(int i=0; i<array.length; i++){
			array[i]+=incr;
		}
	}

	/**
	 * Adds corresponding elements of two atomic long arrays thread-safely.
	 * @param array Target atomic array to modify
	 * @param incr Atomic array of values to add
	 */
	public static void add(AtomicLongArray array, AtomicLongArray incr){
		for(int i=0; i<array.length(); i++){
			array.addAndGet(i, incr.get(i));
		}
	}

	/**
	 * Adds corresponding elements of two long arrays in-place.
	 * @param array Target array to modify
	 * @param incr Array of values to add
	 */
	public static void add(long[] array, long[] incr){
		for(int i=0; i<array.length; i++){
			array[i]+=incr[i];
		}
	}

	/**
	 * Adds corresponding elements of two 2D long arrays in-place.
	 * @param array Target 2D array to modify
	 * @param incr 2D array of values to add
	 */
	public static void add(long[][] array, long[][] incr){
		for(int i=0; i<array.length; i++){
			if(array[i]!=null){add(array[i], incr[i]);}
		}
	}

	/**
	 * Adds corresponding elements of two 3D long arrays in-place.
	 * @param array Target 3D array to modify
	 * @param incr 3D array of values to add
	 */
	public static void add(long[][][] array, long[][][] incr){
		for(int i=0; i<array.length; i++){
			add(array[i], incr[i]);
		}
	}

	/**
	 * Adds corresponding elements of two double arrays in-place.
	 * @param array Target array to modify
	 * @param incr Array of values to add
	 */
	public static void add(double[] array, double[] incr){
		for(int i=0; i<array.length; i++){
			array[i]+=incr[i];
		}
	}

	/**
	 * Computes sum of float array using vectorized operations.
	 * @param array Float array to sum
	 * @return Sum as double
	 */
	public static double sum(float[] array){
		return Vector.sum(array);
	}

	/**
	 * Computes sum of byte array using vectorized operations.
	 * @param array Byte array to sum
	 * @return Sum as long
	 */
	public static long sum(byte[] array){
		return Vector.sum(array);
	}

	/**
	 * Computes sum of char array using vectorized operations.
	 * @param array Char array to sum
	 * @return Sum as long
	 */
	public static long sum(char[] array){
		return Vector.sum(array);
	}
	
	/**
	 * Computes sum of short array using vectorized operations.
	 * @param array Short array to sum
	 * @return Sum as long
	 */
	public static long sum(short[] array){
		return Vector.sum(array);
	}
	
	/**
	 * Computes sum of int array using vectorized operations.
	 * @param array Int array to sum
	 * @return Sum as long
	 */
	public static long sum(int[] array){
		return Vector.sum(array);
	}

	/**
	 * Computes sum of double array using vectorized operations.
	 * @param array Double array to sum
	 * @return Sum as double
	 */
	public static double sum(double[] array){
		return Vector.sum(array);
	}
	
	/**
	 * Computes sum of long array using vectorized operations.
	 * @param array Long array to sum
	 * @return Sum as long
	 */
	public static long sum(long[] array){
		return Vector.sum(array);
	}
	
	/**
	 * Computes sum of int array subrange using vectorized operations.
	 * @param array Int array to sum
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 * @return Sum of subrange as long
	 */
	public static long sum(int[] array, int from, int to){
		return Vector.sum(array, from, to);
	}
	
	/**
	 * Computes sum of long array subrange using vectorized operations.
	 * @param array Long array to sum
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 * @return Sum of subrange as long
	 */
	public static long sum(long[] array, int from, int to){
		return Vector.sum(array, from, to);
	}
	
	/**
	 * Computes sum of atomic integer array elements.
	 * @param array Atomic integer array to sum
	 * @return Sum as long
	 */
	public static long sum(AtomicIntegerArray array){
		long x=0;
		for(int i=0; i<array.length(); i++){x+=array.get(i);}
		return x;
	}
	
	/**
	 * Computes sum of atomic long array elements.
	 * @param array Atomic long array to sum
	 * @return Sum as long
	 */
	public static long sum(AtomicLongArray array){
		long x=0;
		for(int i=0; i<array.length(); i++){x+=array.get(i);}
		return x;
	}
	
	/**
	 * Computes reciprocal of array sum, returns 1/max(1,sum).
	 * @param a Int array
	 * @return Inverse of sum
	 */
	public static float invSum(int[] a){
		return 1f/Math.max(1, Vector.sum(a));
	}
	
	/**
	 * Computes arithmetic mean of int array elements.
	 * @param array Int array
	 * @return Mean value as double
	 */
	public static double mean(int[] array){
		return Vector.sum(array)/(double)array.length;
	}
	
	/**
	 * Computes arithmetic mean of long array elements.
	 * @param array Long array
	 * @return Mean value as double
	 */
	public static double mean(long[] array){
		return Vector.sum(array)/(double)array.length;
	}
	
	/**
	 * Counts non-zero elements in short array.
	 * @param array Short array to analyze
	 * @return Number of non-zero elements
	 */
	public static int cardinality(short[] array){
		int x=0;
		for(int y : array){if(y!=0){x++;}}
		return x;
	}
	
	/**
	 * Computes harmonic mean of positive int array elements.
	 * Skips zero and negative values in calculation.
	 * @param array Int array
	 * @return Harmonic mean of positive elements
	 */
	public static double harmonicMean(int[] array){
		double sum=0;
		for(int x : array){
			if(x>0){sum+=1.0/x;}
		}
		return array.length/sum;
	}
	
	/**
	 * Counts non-zero elements in int array.
	 * @param array Int array to analyze
	 * @return Number of non-zero elements
	 */
	public static int cardinality(int[] array){
		int x=0;
		for(int y : array){if(y!=0){x++;}}
		return x;
	}
	
	/**
	 * Computes position-weighted average of array values.
	 * Symmetric weights rise from one at each end toward the center. Does not sort
	 * or modify the array; sort first if central values should receive more weight.
	 * Floating-point accumulation avoids intermediate integer overflow.
	 * @param array Non-null long values in the desired weighting order
	 * @return Weighted mean, the sole value for a singleton, or zero for an empty array
	 */
	public static double weightedAverage(long[] array){
		if(array.length<2){
			return array.length==1 ? array[0] : 0;
		}
		double wsum=0;
		long div=0;
		final int mid=array.length/2;
		for(int i=0; i<mid; i++){
			wsum+=(i+1)*((double)array[i]+array[array.length-i-1]);
			div+=(i+1)*2;
		}
		if((array.length&1)==1){
			wsum+=(mid+1)*(double)array[mid];
			div+=(mid+1);
		}
		return wsum/div;
	}
	
	/**
	 * Computes weighted sum treating array as histogram.
	 * Each value is multiplied by its index position.
	 * @param array Long array representing histogram
	 * @return Weighted sum
	 */
	public static long sumHistogram(long[] array){
		long x=0;
		for(int i=1; i<array.length; i++){
			x+=(i*array[i]);
		}
		return x;
	}
	
	/**
	 * Finds minimum non-zero index in histogram array.
	 * @param array Long array representing histogram
	 * @return Index of first non-zero value, or 0 if none
	 */
	public static long minHistogram(long[] array){
		for(int i=0; i<array.length; i++){
			if(array[i]>0){return i;}
		}
		return 0;
	}
	
	/**
	 * Finds maximum non-zero index in histogram array.
	 * @param array Long array representing histogram
	 * @return Index of last non-zero value, or 0 if none
	 */
	public static long maxHistogram(long[] array){
		for(int i=array.length-1; i>=0; i--){
			if(array[i]>0){return i;}
		}
		return 0;
	}
	
	/**
	 * Converts atomic long array to regular long array.
	 * @param array Atomic long array to convert
	 * @return Regular long array copy
	 */
	public static long[] toArray(AtomicLongArray array){
		long[] x=new long[array.length()];
		for(int i=0; i<array.length(); i++){x[i]=array.get(i);}
		return x;
	}
	
	/**
	 * Converts coverage array to regular long array.
	 * @param array Coverage array to convert
	 * @return Long array containing coverage values
	 */
	public static long[] toArray(CoverageArray array){
		long[] x=new long[array.maxIndex+1];
		for(int i=0; i<=array.maxIndex; i++){x[i]=array.get(i);}
		return x;
	}
	
	/**
	 * Finds minimum value in int array.
	 * @param array Int array to search
	 * @return Minimum value found
	 */
	public static int min(int[] array){
		int min=Integer.MAX_VALUE;
		for(int y : array){if(y<min){min=y;}}
		return min;
	}
	
	/**
	 * Finds minimum value in byte array.
	 * @param array Byte array to search
	 * @return Minimum value found
	 */
	public static byte min(byte[] array){
		byte min=Byte.MAX_VALUE;
		for(byte y : array){if(y<min){min=y;}}
		return min;
	}
	
	/**
	 * Computes sum of int array elements as int value.
	 * @param array Int array to sum
	 * @return Sum as int
	 */
	public static int intSum(int[] array){
		int x=0;
		for(int y : array){x+=y;}
		return x;
	}
	
	/** 
	 * Replaces the last instance of c with r.
	 * @param s Input string, possibly null
	 * @param c Character to replace
	 * @param r Replacement character
	 * @return New string when c is present, otherwise the original reference
	 * */
	public static String replaceLastInstanceOf(String s, char c, char r){
		final int idx;
		if(s==null || (idx=s.lastIndexOf(c))<0){return s;}
		char[] array=s.toCharArray();
		array[idx]=r;
		return new String(array);
	}
	
	/**
	 * Replaces the last instance of c with the decimal representation of r.
	 * @param s Input string
	 * @param c Character to replace
	 * @param r Long value whose digits replace c
	 * @return Modified string with c replaced by r's decimal digits
	 */
	public static String replaceLastInstanceOf(String s, char c, long r){
		final int idx;
		if(s==null || (idx=s.lastIndexOf(c))<0){return s;}
		if(r==Long.MIN_VALUE){
			// -r would overflow; substitute the known string directly
			final String rep="-9223372036854775808";
			char[] array=new char[s.length()-1+rep.length()];
			s.getChars(0, idx, array, 0);
			rep.getChars(0, rep.length(), array, idx);
			s.getChars(idx+1, s.length(), array, idx+rep.length());
			return new String(array);
		}
		boolean minus=r<0;
		if(minus){r=-r;}
		int digits=1;
		for(long v=r; v>=10; v/=10){digits++;}
		if(minus){digits++;}
		char[] array=new char[s.length()-1+digits];
		s.getChars(0, idx, array, 0);
		long v=r;
		int start=idx+(minus ? 1 : 0);
		for(int j=idx+digits-1; j>=start; j--){
			array[j]=(char)('0'+(v%10));
			v/=10;
		}
		if(minus){array[idx]='-';}
		s.getChars(idx+1, s.length(), array, idx+digits);
		return new String(array);
	}

	/** Extends each run of set bits by padding positions on both sides, clipped to [0, length). */
	public static void padMask(BitSet mask, int padding, int length){
		assert(padding>=0 && mask.length()<=length);
		// Fill each gap from its original masked neighbors only.
		for(int gap=mask.nextClearBit(0); gap<length; ){
			int next=mask.nextSetBit(gap);
			int end=(next<0 ? length : next);
			int pad=min(padding, end-gap);
			if(gap>0){mask.set(gap, gap+pad);}
			if(next<0){break;}
			mask.set(next-pad, next);
			gap=mask.nextClearBit(next);
		}
	}

	/** Reverses UTF-16 code units; surrogate pairs are not kept together.
	 * @param s String to reverse; null or fewer than two code units returns the input
	 * @return Reversed string, or the unchanged input for those short cases */
	public static String reverse(String s){
		if(s==null || s.length()<2){return s;}
		char[] array=s.toCharArray();
		reverseInPlace(array);
		return new String(array);
	}
	
	/** Reverses byte array elements in-place.
	 * @param array Byte array to reverse */
	public static void reverseInPlace(final byte[] array){
		Vector.reverseInPlace(array);//Delegates to SIMD-accelerated Vector.reverseInPlace (identical reverse; null-safe).
	}
	
	/** Reverses char array elements in-place.
	 * @param array Char array to reverse */
	public static void reverseInPlace(final char[] array){
		if(array==null){return;}
		final int max=array.length/2, last=array.length-1;
		for(int i=0; i<max; i++){
			char temp=array[i];
			array[i]=array[last-i];
			array[last-i]=temp;
		}
	}
	
	/** Reverses int array elements in-place.
	 * @param array Int array to reverse */
	public static void reverseInPlace(final int[] array){
		if(array==null){return;}
		reverseInPlace(array, 0, array.length);
	}
	
	/** Reverses long array elements in-place.
	 * @param array Long array to reverse */
	public static void reverseInPlace(final long[] array){
		if(array==null){return;}
		reverseInPlace(array, 0, array.length);
	}
	
	/** Reverses float array elements in-place.
	 * @param array Float array to reverse */
	public static void reverseInPlace(final float[] array){
		if(array==null){return;}
		reverseInPlace(array, 0, array.length);
	}
	
	/** Reverses atomic integer array elements in-place thread-safely.
	 * @param array Atomic integer array to reverse */
	public static void reverseInPlace(final AtomicIntegerArray array){
		if(array==null){return;}
		reverseInPlace(array, 0, array.length());
	}
	
	/** Reverses generic array elements in-place.
	 * @param array Generic array to reverse */
	public static <X> void reverseInPlace(final X[] array){
		if(array==null){return;}
		reverseInPlace(array, 0, array.length);
	}
	
	/**
	 * Reverses subrange of generic array in-place.
	 * @param array Generic array to modify
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static <X> void reverseInPlace(final X[] array, final int from, final int to){
		if(array==null){return;}
		for(int i=from, j=to-1; i<j; i++, j--){
			X temp=array[i];
			array[i]=array[j];
			array[j]=temp;
		}
	}
	
	/**
	 * Reverses subrange of byte array in-place.
	 * @param array Byte array to modify
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static void reverseInPlace(final byte[] array, final int from, final int to){
		if(array==null){return;}
		for(int i=from, j=to-1; i<j; i++, j--){
			byte temp=array[i];
			array[i]=array[j];
			array[j]=temp;
		}
	}
	
	/**
	 * Reverses subrange of int array in-place.
	 * @param array Int array to modify
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static void reverseInPlace(final int[] array, final int from, final int to){
		if(array==null){return;}
		for(int i=from, j=to-1; i<j; i++, j--){
			int temp=array[i];
			array[i]=array[j];
			array[j]=temp;
		}
	}
	
	/**
	 * Reverses subrange of long array in-place.
	 * @param array Long array to modify
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static void reverseInPlace(final long[] array, final int from, final int to){
		if(array==null){return;}
		for(int i=from, j=to-1; i<j; i++, j--){
			long temp=array[i];
			array[i]=array[j];
			array[j]=temp;
		}
	}
	
	/**
	 * Reverses subrange of float array in-place.
	 * @param array Float array to modify
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static void reverseInPlace(final float[] array, final int from, final int to){
		if(array==null){return;}
		for(int i=from, j=to-1; i<j; i++, j--){
			float temp=array[i];
			array[i]=array[j];
			array[j]=temp;
		}
	}
	
	/**
	 * Reverses subrange of double array in-place.
	 * @param array Double array to modify
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static void reverseInPlace(final double[] array, final int from, final int to){
		if(array==null){return;}
		for(int i=from, j=to-1; i<j; i++, j--){
			double temp=array[i];
			array[i]=array[j];
			array[j]=temp;
		}
	}
	
	/**
	 * Reverses subrange of atomic integer array in-place thread-safely.
	 * @param array Atomic integer array to modify
	 * @param from Starting index (inclusive)
	 * @param to Ending index (exclusive)
	 */
	public static void reverseInPlace(final AtomicIntegerArray array, final int from, final int to){
		if(array==null){return;}
		for(int i=from, j=to-1; i<j; i++, j--){
			int temp=array.get(i);
			array.set(i, array.get(j));
			array.set(j, temp);
		}
	}
	
	/**
	 * Creates reversed copy of byte array.
	 * @param array Source byte array
	 * @return New reversed byte array
	 */
	public static byte[] reverseAndCopy(final byte[] array){
//		if(array==null){return null;}
//		byte[] copy=Arrays.copyOf(array, array.length);
//		reverseInPlace(copy);
//		return copy;
		return reverseAndCopy(array, null);
	}
	
	/**
	 * Creates reversed copy of char array.
	 * @param array Source char array
	 * @return New reversed char array
	 */
	public static char[] reverseAndCopy(final char[] array){
		return reverseAndCopy(array, null);
	}
	
	/**
	 * Creates reversed copy of int array.
	 * @param array Source int array
	 * @return New reversed int array
	 */
	public static int[] reverseAndCopy(final int[] array){
//		if(array==null){return null;}
//		int[] copy=Arrays.copyOf(array, array.length);
//		reverseInPlace(copy);
//		return copy;
		return reverseAndCopy(array, null);
	}
	
	/**
	 * Copies string characters into byte array.
	 * @param s Source string
	 * @param bs Target byte array
	 */
	public static void copy(String s, byte[] bs){
		for(int i=0; i<s.length(); i++){
			bs[i]=(byte)s.charAt(i);
		}
	}
	
	/**
	 * Creates reversed copy of byte array using provided output buffer.
	 * @param array Source byte array
	 * @param out Output buffer, created if null
	 * @return Reversed byte array (same as out parameter)
	 */
	public static byte[] reverseAndCopy(final byte[] array, byte[] out){
		if(array==null){
			assert(out==null);
			return null;
		}
		if(out==null){out=new byte[array.length];}
		assert(array.length==out.length && array!=out);
		for(int i=0, last=array.length-1; i<array.length; i++){out[i]=array[last-i];}
		return out;
	}
	
	/**
	 * Creates reversed copy of char array using provided output buffer.
	 * @param array Source char array
	 * @param out Output buffer, created if null
	 * @return Reversed char array (same as out parameter)
	 */
	public static char[] reverseAndCopy(final char[] array, char[] out){
		if(array==null){
			assert(out==null);
			return null;
		}
		if(out==null){out=new char[array.length];}
		assert(array.length==out.length && array!=out);
		for(int i=0, last=array.length-1; i<array.length; i++){out[i]=array[last-i];}
		return out;
	}
	
	/**
	 * Creates reversed copy of int array using provided output buffer.
	 * @param array Source int array
	 * @param out Output buffer, created if null
	 * @return Reversed int array (same as out parameter)
	 */
	public static int[] reverseAndCopy(final int[] array, int[] out){
		if(array==null){
			assert(out==null);
			return null;
		}
		if(out==null){out=new int[array.length];}
		assert(array.length==out.length && array!=out);
		for(int i=0, last=array.length-1; i<array.length; i++){out[i]=array[last-i];}
		return out;
	}
	
	/**
	 * Removes highest-frequency entries from 2D array based on length.
	 * Nullifies arrays that exceed the calculated length threshold.
	 * @param data 2D int array to filter
	 * @param fractionToExclude Fraction of entries to remove (0.0 to 1.0)
	 */
	public static void cullHighFreqEntries(int[][] data, float fractionToExclude){
		if(fractionToExclude<=0){return;}
		int[] count=new int[data.length];
		
		long numBases=0;
		
		for(int i=0; i<data.length; i++){
			count[i]=(data[i]==null ? 0 : data[i].length);
			numBases+=count[i];
		}
		
		int numIndicesToRemove=((int)(numBases*fractionToExclude));
		
		Arrays.sort(count);
		
		for(int i=1; i<count.length; i++){
			assert(count[i]>=count[i-1]) : "\n\ncount["+i+"]="+count[i]+"\ncount["+(i-1)+"]="+count[i-1]+"\n";
		}
		
		int pos=count.length-1;
		for(int sum=0; pos>1 && sum<numIndicesToRemove; pos--){
			sum+=count[pos];
		}
		int maxLengthToKeep2=count[pos];
		
		for(int i=0; i<data.length; i++){
			if(data[i]!=null && data[i].length>maxLengthToKeep2){data[i]=null;}
		}
	}
	
	/**
	 * Calculates length limit for culling high-frequency entries.
	 * Returns maximum length threshold without modifying data.
	 * @param data 2D int array to analyze
	 * @param fractionToExclude Fraction of entries to exclude
	 * @return Maximum length to keep
	 */
	public static int findLimitForHighFreqEntries(int[][] data, float fractionToExclude){
		if(fractionToExclude<=0){return Integer.MAX_VALUE;}
		int[] count=new int[data.length];
		
		long numBases=0;
		
		for(int i=0; i<data.length; i++){
			count[i]=(data[i]==null ? 0 : data[i].length);
			numBases+=count[i];
		}
		
		int numIndicesToRemove=((int)(numBases*fractionToExclude));
		
		Arrays.sort(count);
		
		for(int i=1; i<count.length; i++){
			assert(count[i]>=count[i-1]) : "\n\ncount["+i+"]="+count[i]+"\ncount["+(i-1)+"]="+count[i-1]+"\n";
		}
		
		int pos=count.length-1;
		for(int sum=0; pos>1 && sum<numIndicesToRemove; pos--){
			sum+=count[pos];
		}
		int maxLengthToKeep2=count[pos];
		
		return maxLengthToKeep2;
	}
	
	/**
	 * Removes arrays with clustered values from 2D dataset.
	 * Identifies clumpy patterns based on adjacent element distances.
	 * @param data 2D int array to filter
	 * @param maxDist Maximum distance between adjacent elements to consider clumped
	 * @param minLength Minimum array length to consider for culling
	 * @param fraction Minimum fraction of adjacent pairs within maxDist to cull
	 */
	public static void cullClumpyEntries(final int[][] data, final int maxDist, final int minLength, final float fraction){
		
		long total=0;
		long removedSites=0;
		long removedKeys=0;
		
		if(maxDist<=0){return;}
		for(int i=0; i<data.length; i++){
			int[] array=data[i];
			total+=(array==null ? 0 : array.length);
			if(array!=null && array.length>=minLength){
				if(isClumpy(array, maxDist, fraction)){
					removedSites+=array.length;
					removedKeys++;
					data[i]=null;
				}
			}
		}

//		System.err.println("Removed\t"+removedSites+"\t/ "+total+"\tsites," +
//				" or "+Tools.format("%.4f", (removedSites*100f/total))+"%");
//		System.err.println("Removed\t"+removedKeys+"\t/ "+data.length+"\tkeys," +
//				" or  "+Tools.format("%.4f", (removedKeys*100f/data.length))+"%");
		
	}
	
	/**
	 * Identifies indices of arrays with clustered values without modifying data.
	 * Returns set of indices that would be culled by cullClumpyEntries.
	 * @param data 2D int array to analyze
	 * @param maxDist Maximum distance between adjacent elements to consider clumped
	 * @param minLength Minimum array length to consider for banning
	 * @param fraction Minimum fraction of adjacent pairs within maxDist to ban
	 * @return Set of indices identifying clumpy entries
	 */
	public static HashSet<Integer> banClumpyEntries(final int[][] data, final int maxDist, final int minLength, final float fraction){
		
		HashSet<Integer> set=new HashSet<Integer>(128);
		
		long total=0;
		long removedSites=0;
		long removedKeys=0;
		
		if(maxDist<=0){return set;}
		
		for(int i=0; i<data.length; i++){
			int[] array=data[i];
			total+=(array==null ? 0 : array.length);
			if(array!=null && array.length>=minLength){
				if(isClumpy(array, maxDist, fraction)){
					removedSites+=array.length;
					removedKeys++;
					set.add(i);
				}
			}
		}

//		System.err.println("Banned\t"+removedSites+"\t/ "+total+"\tsites," +
//				" or "+Tools.format("%.4f", (removedSites*100f/total))+"%");
//		System.err.println("Banned\t"+removedKeys+"\t/ "+data.length+"\tkeys," +
//				" or  "+Tools.format("%.4f", (removedKeys*100f/data.length))+"%");
		
		return set;
		
	}
	
	/**
	 * Tests if sorted array has clustered values based on distance threshold.
	 * @param array Sorted int array to test
	 * @param maxDist Maximum distance between adjacent elements
	 * @param fraction Minimum fraction of adjacent pairs within maxDist
	 * @return True if array meets clumping criteria
	 */
	public static final boolean isClumpy(final int[] array, final int maxDist, final float fraction){
		if(array==null){return false;}
		int count=0;
		for(int i=1; i<array.length; i++){
			int dif=array[i]-array[i-1];
			if(dif<=maxDist){count++;}
		}
		return count>=(array.length*fraction);
	}

	/**
	 * Creates histogram of array lengths from 2D dataset.
	 * @param x 2D int array dataset
	 * @param buckets Number of histogram buckets
	 * @return Histogram array showing length distribution
	 */
	public static int[] makeLengthHistogram(int[][] x, int buckets){
		int[] lengths=new int[x.length];
		long total=0;
		for(int i=0; i<x.length; i++){
			int[] list=x[i];
			if(list!=null){
				lengths[i]=list.length;
				total+=list.length;
			}
		}
		Arrays.sort(lengths);
		
		int[] hist=new int[buckets+1];
		
		long sum=0;
		int ptr=0;
		for(int i=0; i<buckets; i++){
			long nextLimit=((total*i)+buckets/2)/buckets;
			while(ptr<lengths.length && sum<nextLimit){
				sum+=lengths[ptr];
				ptr++;
			}
			
			hist[i]=lengths[Tools.max(0, ptr-1)];
		}
		hist[hist.length-1]=lengths[lengths.length-1];
		
//		System.out.println(Arrays.toString(hist));
//		assert(false);
		return hist;
	}
	
	/**
	 * Formats large numbers with K/M/B/T suffixes.
	 * @param x Long value to format
	 * @return Formatted string with appropriate suffix
	 */
	public static String toKMG(long x){
		double div=1;
		String ext="";
		if(x>10000000000000L){
			div=1000000000000L;
			ext="T";
		}else if(x>10000000000L){
			div=1000000000L;
			ext="B";
		}else if(x>10000000){
			div=1000000;
			ext="M";
		}else if(x>100000){
			div=1000;
			ext="K";
		}
		return Tools.format("%.2f", x/div)+ext;
	}
	
	/** Replace characters in the array with different characters according to the map */
	public static int remapAndCount(byte[] remap, byte[] array){
		if(array==null){return 0;}
		assert(remap!=null);
		int swaps=0;
		for(int i=0; i<array.length; i++){
			byte a=array[i];
			byte b=remap[a];
			if(a!=b){
				array[i]=b;
				swaps++;
			}
		}
		return swaps;
	}
	
	/** Replace characters in a string with different characters according to the map */
	public static String remap(byte[] remap, String in){
		if(in==null){return in;}
		byte[] array=in.getBytes();
		int x=remapAndCount(remap, array);
		return (x>0 ? new String(array) : in);
	}
		
	/** Samples a count distribution at evenly spaced interior quantiles.
	 * Slot i selects the first observed value reaching the 1-based rank
	 * ceil(total*(2*i+1)/(2*(buckets+1))). Integer decomposition keeps these ranks
	 * exact above double's precision limit. The source must not change during this
	 * two-pass operation; atomic elements do not provide a snapshot.
	 * @param data Nonnegative observation counts indexed by observed value
	 * @param buckets One less than the output length; nonnegative and below Integer.MAX_VALUE
	 * @return Observed value indices, or a zero-filled array when there are no observations
	 * @throws IllegalArgumentException If the bucket count or an observation count is invalid
	 * @throws ArithmeticException If the total observation count exceeds long range
	 */
	public static int[] makeHistogram(AtomicLongArray data, int buckets){
		if(buckets<0 || buckets==Integer.MAX_VALUE){
			throw new IllegalArgumentException("Invalid histogram bucket count: "+buckets);
		}
		long total=0;
		for(int i=0; i<data.length(); i++){
			final long count=data.get(i);
			if(count<0){throw new IllegalArgumentException("Negative histogram count at "+i+": "+count);}
			total=Math.addExact(total, count);
		}
		final int[] hist=new int[buckets+1];
		if(total==0){return hist;}
		long sum=0;
		int ptr=0;
		for(int i=0; i<hist.length; i++){
			final long target=histogramRank(total, hist.length, i);
			while(ptr<data.length() && sum<target){
				sum=Math.addExact(sum, data.get(ptr));
				ptr++;
			}
			if(sum<target){throw new IllegalStateException("Histogram counts changed while selecting rank "+target);}
			hist[i]=ptr-1;
		}
		return hist;
	}

	/** Computes an interior midpoint rank without multiplying total by the slot index.
	 * The rounded fractional numerator is at most 2*slots^2, which fits a long
	 * for every positive int slot count. The complete rank is at most total.
	 */
	private static long histogramRank(final long total, final int slots, final int index){
		assert(total>0 && slots>0 && index>=0 && index<slots) :
			"Histogram midpoint ranks require positive counts and a valid output slot: "+total+", "+slots+", "+index;
		final long whole=total/slots, remainder=total%slots;
		final long denominator=2L*slots;
		final long fractional=(whole&1L)*slots+(2L*index+1)*remainder;
		return whole*index+whole/2+(fractional+denominator-1)/denominator;
	}
	
	/** TODO:  This (temporarily) uses a lot of memory.  Could be reduced by making an array of length max(x) and counting occurrences. */
	public static int[] makeLengthHistogram2(int[] x, int buckets, boolean verbose){
		int[] lengths=KillSwitch.copyOf(x, x.length);
		long total=sum(x);
		Shared.sort(lengths);
		
		if(verbose){
			System.out.println("Length array size:\t"+x.length);
			System.out.println("Min value:        \t"+lengths[0]);
			System.out.println("Med value:        \t"+lengths[lengths.length/2]);
			System.out.println("Max value:        \t"+lengths[lengths.length-1]);
			System.out.println("Total:            \t"+total);
		}
		
		int[] hist=new int[buckets+1];
		
		long sum=0;
		int ptr=0;
		for(int i=0; i<buckets; i++){
			long nextLimit=((total*i)+buckets/2)/buckets;
			while(ptr<lengths.length && sum<nextLimit){
				sum+=lengths[ptr];
				ptr++;
			}
			
			hist[i]=lengths[Tools.max(0, ptr-1)];
		}
		hist[hist.length-1]=lengths[lengths.length-1];
		
//		System.out.println(Arrays.toString(hist));
//		assert(false);
		return hist;
	}
	
	/**
	 * Creates a length histogram using count-based approach when max value is reasonable.
	 * Falls back to old histogram method if max value exceeds array length.
	 *
	 * @param x Array of length values to histogram
	 * @param buckets Number of histogram buckets to create
	 * @param verbose Whether to print debugging information
	 * @return Histogram array with length values at bucket boundaries
	 */
	public static int[] makeLengthHistogram3(int[] x, int buckets, boolean verbose){
		int max=max(x);
		if(max>x.length){
			Data.sysout.println("Reverted to old histogram mode.");
			return makeLengthHistogram2(x, buckets, verbose);
		}
		
		int[] counts=new int[max+1];
		long total=0;
		for(int i=0; i<x.length; i++){
			int a=x[i];
			if(a>=0){
				counts[a]++;
				total+=a;
			}
		}
		
		return makeLengthHistogram4(counts, buckets, total, verbose);
	}
	
	/** Uses counts of occurrences of lengths rather than raw lengths */
	public static int[] makeLengthHistogram4(int[] counts, int buckets, long total, boolean verbose){
		if(total<=0){
			total=0;
			for(int i=1; i<counts.length; i++){
				total+=((long)i*counts[i]);//FIXED [shared/Tools#005]: i*counts[i] was computed as int and could overflow before widening to long total.
			}
		}
		
		if(verbose){
//			System.out.println("Length array size:\t"+x.length);
//			System.out.println("Min value:        \t"+lengths[0]);
//			System.out.println("Med value:        \t"+lengths[lengths.length/2]);
//			System.out.println("Max value:        \t"+lengths[lengths.length-1]);
			System.err.println("Total:            \t"+total);
		}
		
		int[] hist=new int[buckets+1];
		
		long sum=0;
		int ptr=0;
		for(int i=0; i<buckets; i++){
			long nextLimit=((total*i)+buckets/2)/buckets;
			while(ptr<counts.length && sum<nextLimit){
				sum+=(long)counts[ptr]*ptr;//FIXED [shared/Tools#005]: counts[ptr]*ptr was int*int and overflowed (e.g. ~15M reads at length 150) before widening to long sum, corrupting the percentile-bucket boundaries.
				ptr++;
			}
			
			hist[i]=Tools.max(0, ptr-1);
		}
		hist[hist.length-1]=counts.length-1;
		
//		System.out.println(Arrays.toString(hist));
//		assert(false);
		return hist;
	}
	
	/** Averages using a long sum and integer division, truncating toward zero.
	 * @param array Values to average
	 * @return Integer average, or zero for null/empty input
	 */
	public static int averageInt(short[] array){
		return (int)(array==null || array.length==0 ? 0 : sum(array)/array.length);
	}
	
	/** Averages using a long sum and integer division, truncating toward zero.
	 * @param array Values to average
	 * @return Integer average, or zero for null/empty input
	 */
	public static int averageInt(int[] array){
		return (int)(array==null || array.length==0 ? 0 : sum(array)/array.length);
	}

	/**
	 * Calculates the double-precision average of an int array.
	 * @param array Array to average
	 * @return Double average, or 0.0 if array is null/empty
	 */
	public static double averageDouble(int[] array){
		return (array==null || array.length==0 ? 0 : sum(array)/(double)array.length);
	}

	/**
	 * Calculates the double-precision average of a float array.
	 * @param array Array to average
	 * @return Double average, or 0.0 if array is null/empty
	 */
	public static double averageDouble(float[] array){
		return (array==null || array.length==0 ? 0 : sum(array)/(double)array.length);
	}
	
	/** Returns the median of a histogram */
	public static int medianHistogram(int[] array){return percentileHistogram(array, .5);}
	
	/** Returns the median of a histogram */
	public static int medianHistogram(long[] array){return percentileHistogram(array, .5);}
	
	/** Finds the first bin whose cumulative count reaches (long)(total*fraction).
	 * Counts should be nonnegative and fraction in [0,1]. A zero target selects bin
	 * zero even when it is empty; null/empty arrays return zero. If the target is never
	 * reached, returns the last bin. Does not interpolate between bins. */
	public static int percentileHistogram(int[] array, double fraction){
		if(array==null || array.length<1){return 0;}
		long target=(long)(sum(array)*fraction);
		long sum=0;
		for(int i=0; i<array.length; i++){
			sum+=array[i];
			if(sum>=target){
				return i;
			}
		}
		return array.length-1;
	}
	
	/** Finds the first bin whose cumulative count reaches (long)(total*fraction).
	 * Counts should be nonnegative and fraction in [0,1]. A zero target selects bin
	 * zero even when it is empty; null/empty arrays return zero. If the target is never
	 * reached, returns the last bin. Representable totals retain the long target and
	 * cumulative calculation. Larger totals use exact integer counts and the floor of
	 * the total times the supplied binary double fraction; only that fallback allocates. */
	public static int percentileHistogram(long[] array, double fraction){
		if(array==null || array.length<1){return 0;}
		long total=0;
		for(long count : array){
			assert(count>=0) : "Percentile frequencies must be nonnegative for cumulative ranks: "+count;
			if(count>Long.MAX_VALUE-total){return percentileHistogramWide(array, fraction);}
			total+=count;
		}
		final long target=(long)(total*fraction);
		long sum=0;
		for(int i=0; i<array.length; i++){
			sum+=array[i];
			if(sum>=target){
				return i;
			}
		}
		return array.length-1;
	}

	/** Handles a nonnegative histogram whose total exceeds the long range.
	 * Converts the fraction's significand/exponent to an exact integer target, avoiding
	 * rounded cumulative doubles that could select the wrong bin near a boundary.
	 * NaN/nonpositive fractions select zero; fractions above one select the last bin. */
	private static int percentileHistogramWide(long[] array, double fraction){
		if(!(fraction>0)){return 0;}
		if(fraction>1){return array.length-1;}
		BigInteger total=BigInteger.ZERO;
		for(long count : array){
			assert(count>=0) : "Percentile frequencies must be nonnegative for cumulative ranks: "+count;
			total=total.add(BigInteger.valueOf(count));
		}
		final long bits=Double.doubleToLongBits(fraction);
		final int exponent=(int)((bits>>>52)&0x7ff);
		final long mantissa=(bits&0x000fffffffffffffL)|(exponent==0 ? 0 : 1L<<52);
		final int shift=(exponent==0 ? 1074 : 1075-exponent);
		final BigInteger target=total.multiply(BigInteger.valueOf(mantissa)).shiftRight(shift);
		assert(target.signum()>=0 && target.compareTo(total)<=0) :
				"A fraction in [0,1] must produce a rank within the histogram: "+fraction+", "+target+", "+total;
		BigInteger sum=BigInteger.ZERO;
		for(int i=0; i<array.length; i++){
			sum=sum.add(BigInteger.valueOf(array[i]));
			if(sum.compareTo(target)>=0){return i;}
		}
		return array.length-1;
	}
	
	/**
	 * Calculates the mode (most frequent value) from a histogram.
	 * Breaks ties by choosing the value closest to the median.
	 * @param array Histogram where array[i] contains count of values equal to i
	 * @return Index of the most frequent value
	 */
	public static int calcModeHistogram(long array[]){
		if(array==null || array.length<1){return 0;}
		int median=percentileHistogram(array, 0.5);
		int mode=0;
		long modeCount=array[mode];
		for(int i=1; i<array.length; i++){
			long count=array[i];
			if(count>modeCount || (count==modeCount && absdif(i, median)<absdif(mode, median))){
				mode=i;
				modeCount=count;
			}
		}
		return mode;
	}

	/** Returns the absolute difference between two integers */
	public static final int absdif(int a, int b){
//		return a>b ? a-b : b-a;
		return Math.abs(a-b);
	}

	/** Returns the absolute difference between two floats */
	public static final float absdif(float a, float b){
//		return a>b ? a-b : b-a;
		return Math.abs(a-b); //Tested as 4x faster
	}

	/** Returns the absolute difference between two doubles */
	public static final double absdif(double a, double b){
//		return a>b ? a-b : b-a;
		return Math.abs(a-b);
	}
	
	/** Returns the absolute difference for same-sign inputs, or Integer.MAX_VALUE
	 * whenever the signs differ. This is a conservative sign-boundary sentinel,
	 * not a general unsigned-distance calculation. */
	public static final int absdifUnsigned(int a, int b){
		return (a<0 == b<0) ? a>b ? a-b : b-a : Integer.MAX_VALUE;
	}
	
	/** True iff (a1,b1) overlaps (a2,b2) */
	public static final boolean overlap(int a1, int b1, int a2, int b2){
		assert(a1<=b1 && a2<=b2) : a1+", "+b1+", "+a2+", "+b2;
		return a2<=b1 && b2>=a1;
	}
	
	/**
	 * Calculates the length of overlap between two intervals.
	 *
	 * @param a1 Start of first interval
	 * @param b1 End of first interval
	 * @param a2 Start of second interval
	 * @param b2 End of second interval
	 * @return Length of overlap in bases, or 0 if no overlap
	 */
	public static final int overlapLength(int a1, int b1, int a2, int b2){
		if(!overlap(a1,b1,a2,b2)){return 0;}
		if(a1<=a2){
			return b1>=b2 ? b2-a2+1 : b1-a2+1;
		}else{
			return b2>=b1 ? b1-a1+1 : b2-a1+1;
		}
	}
	
	/** Is (a1, b1) within (a2, b2) ? */
	public static final boolean isWithin(int a1, int b1, int a2, int b2){
		assert(a1<=b1 && a2<=b2) : a1+", "+b1+", "+a2+", "+b2;
		return a1>=a2 && b1<=b2;
	}
	
	/**
	 * Constrains a point to lie within the specified bounds.
	 *
	 * @param point Point to constrain
	 * @param a Lower bound (inclusive)
	 * @param b Upper bound (inclusive)
	 * @return point if within bounds, otherwise the nearest bound
	 */
	public static final int constrict(int point, int a, int b){
		assert(a<=b);
		return(point<a ? a : point>b ? b : point);
	}
	
	/**
	 * Counts the number of trailing digits in a string.
	 * @param line String to examine
	 * @return Number of digits at the end of the string
	 */
	public static int trailingDigits(String line){
		for(int x=line.length()-1; x>=0; x--){
			if(!isDigit(line.charAt(x))){
				return line.length()-x-1;
			}
		}
		return line.length();
	}
	
	/**
	 * Counts the number of trailing digits in a byte array.
	 * @param line Byte array to examine
	 * @return Number of digits at the end of the array
	 */
	public static int trailingDigits(byte[] line){
		for(int x=line.length-1; x>=0; x--){
			if(!isDigit(line[x])){
				return line.length-x-1;
			}
		}
		return line.length;
	}
	
	/** Finds the first occurrence of a character in a byte array */
	public static final int indexOf(byte[] array, char b){
		return indexOf(array, (byte)b, 0);
	}
	
	/** Finds the first occurrence of a byte in a byte array */
	public static final int indexOf(byte[] array, byte b){
		return indexOf(array, b, 0);
	}
	
	/** Finds the nth occurrence of a byte in a byte array from the start */
	public static final int indexOfNth(byte[] array, byte b, int n){
		return indexOfNth(array, b, n, 0);
	}
	
	/** Finds the nth occurrence of a character in a byte array from the start */
	public static final int indexOfNth(byte[] array, char b, int n){
		return indexOfNth(array, (byte)b, n, 0);
	}
	
	/**
	 * Finds the first occurrence of a character in a string starting from a position.
	 *
	 * @param array String to search
	 * @param b Character to find
	 * @param start Starting index for search
	 * @return Index of character, or -1 if not found
	 */
	public static final int indexOf(final String array, final char b, final int start){
		int i=start;
//		System.err.println("looking for '"+b+"' ("+(int)b+") in '"+array+"'");
		while(i<array.length() && array.charAt(i)!=b){
//			System.err.println("Array["+i+"]='"+
//					Character.toString(array.charAt(i))+"'="+(int)array.charAt(i));
			i++;
		}
//		if(i<array.length()) {
//			System.err.println("Array["+i+"]='"+
//					Character.toString(array.charAt(i))+"'="+(int)array.charAt(i));
//		}
		return (i==array.length() ? -1 : i);
	}

	/** Finds the first occurrence after narrowing the character to its low eight bits.
	 * @param array Non-null byte array
	 * @param b Character narrowed to byte before comparison
	 * @param start Inclusive start in [0,array.length]
	 * @return Matching index, or -1 if absent
	 */
	public static final int indexOf(final byte[] array, final char b, final int start){return indexOf(array, (byte)b, start);}
	/**
	 * Finds the first occurrence of a byte in a byte array starting from a position.
	 *
	 * @param array Byte array to search
	 * @param b Byte to find
	 * @param start Starting index for search
	 * @return Index of byte, or -1 if not found
	 */
	public static final int indexOf(final byte[] array, final byte b, final int start){
		int i=start;
		while(i<array.length && array[i]!=b){i++;}
		return (i==array.length ? -1 : i);
	}
	
	/** Finds the nth occurrence after narrowing the character to its low eight bits.
	 * @param array Non-null byte array
	 * @param b Character narrowed to byte before comparison
	 * @param n Positive one-based occurrence number
	 * @param start Inclusive start in [0,array.length]
	 * @return Matching index, or -1 if fewer than n occurrences remain
	 */
	public static final int indexOfNth(final byte[] array, final char b, final int n, final int start){
		return indexOfNth(array, (byte)b, n, start);
	}
	
	/**
	 * Finds the nth occurrence of a byte in a byte array starting from a position.
	 *
	 * @param array Byte array to search
	 * @param b Byte to find
	 * @param n Which occurrence to find (1-based)
	 * @param start Starting index for search
	 * @return Index of the nth occurrence, or -1 if not found
	 */
	public static final int indexOfNth(final byte[] array, final byte b, final int n, final int start){
		int i=start, seen=0;
		while(i<array.length && seen<n){
			if(array[i]==b){seen++;}
			i++;
		}
		//FIXED [shared/Tools#010]: was "return (i==array.length ? -1 : i-1)", which returned -1 (not found) when the nth
		//occurrence was the LAST array element (i is incremented to array.length right after finding it). Now keyed on seen:
		//if we reached n matches, i-1 is the nth match's index regardless of position; only a genuine short-fall (seen<n) is -1.
		return seen>=n ? i-1 : -1;
	}
	
	/**
	 * Finds the first occurrence of a string within a byte array.
	 *
	 * @param ref Byte array to search
	 * @param query String to find
	 * @param start Starting index for search
	 * @return Index of string match, or -1 if not found
	 */
	public static final int indexOf(final byte[] ref, final String query, final int start){
		int i=start;
		final int lim=ref.length-query.length();
		final byte first=(byte)query.charAt(0);
		for(; i<=lim; i++){
			if(ref[i]==first && matches(ref, query, i)){return i;}
		}
		return -1;
	}
	
	/**
	 * Finds a string in a byte array that is preceded by a delimiter.
	 * Checks for a match at start, then searches for delimiter+query including a
	 * delimiter at start itself. Neither input is changed or copied.
	 *
	 * @param ref Non-null byte array to search
	 * @param query Non-null string whose UTF-16 units compare directly with signed bytes
	 * @param start Nonnegative starting index, at most ref.length
	 * @param delimiter Delimiter that must precede the query
	 * @return Index of string match (after delimiter), or -1 if not found
	 */
	public static final int indexOfDelimited(final byte[] ref, final String query, final int start, final byte delimiter){
//		assert(false) : query+", "+start+", "+new String(ref);
		final int lim=ref.length-query.length();
		if(matches(ref, query, start)){return start;}
		for(int i=start; i<lim; i++){
			if(ref[i]==delimiter && matches(ref, query, i+1)){
//				System.err.println("Returning "+(i+1));
				return i+1;
			}
		}
		return -1;
	}
	
	/**
	 * Tests if a string matches the byte array at a specific location.
	 *
	 * @param ref Reference byte array
	 * @param query String to match
	 * @param loc Starting location in ref to check
	 * @return true if query matches ref starting at loc
	 */
	private static boolean matches(byte[] ref, String query, int loc){
		if(ref.length-query.length()<loc){return false;}
		final int max=loc+query.length();
//		System.err.println("Checking "+new String(ref, loc, query.length()));
		for(int i=0; loc<max; i++, loc++){
			if(ref[loc]!=query.charAt(i)){return false;}
		}
		return true;
	}
	
	/**
	 * Trims a byte array to the first whitespace character.
	 * @param array Byte array to trim
	 * @return Trimmed array, or original array if no whitespace found
	 */
	public static final byte[] trimToWhitespace(byte[] array){
		if(array!=null){
			int index=indexOfWhitespace(array);
			if(index>=0){return Arrays.copyOf(array, index);}
		}
		return array;
	}
	
	/**
	 * Finds the first whitespace character in a byte array.
	 * @param array Byte array to search
	 * @return Index of first whitespace, or -1 if none found
	 */
	public static final int indexOfWhitespace(byte[] array){
		int i=0;
		while(i<array.length && !Character.isWhitespace(array[i])){i++;}
		return (i==array.length ? -1 : i);
	}
	
	/**
	 * Trims a string to the first whitespace character.
	 * @param array String to trim
	 * @return Trimmed string, or original string if no whitespace found
	 */
	public static final String trimToWhitespace(String array){
		if(array!=null){
			int index=indexOfWhitespace(array);
			if(index>=0){return array.substring(0, index);}
		}
		return array;
	}
	
	/**
	 * Finds the first whitespace character in a string.
	 * @param array String to search
	 * @return Index of first whitespace, or -1 if none found
	 */
	public static final int indexOfWhitespace(String array){
		int i=0;
		while(i<array.length() && !Character.isWhitespace(array.charAt(i))){i++;}
		return (i==array.length() ? -1 : i);
	}
	
	/**
	 * Finds the first occurrence of a character in a char array.
	 * @param array Char array to search
	 * @param b Character to find
	 * @return Index of character, or -1 if not found
	 */
	public static final int indexOf(char[] array, char b){
		int i=0;
		while(i<array.length && array[i]!=b){i++;}
		return (i==array.length ? -1 : i);
	}
	
	/**
	 * Finds the last occurrence of a byte in a byte array.
	 * @param array Byte array to search
	 * @param b Byte to find
	 * @return Index of last occurrence, or -1 if not found
	 */
	public static final int lastIndexOf(byte[] array, byte b){
		int i=array.length-1;
		while(i>=0 && array[i]!=b){i--;}
		return i;
	}
	
	/**
	 * Calculates the string length of a long value when converted to string.
	 * @param x Long value
	 * @return Number of characters in string representation
	 */
	public static final int stringLength(long x){
		if(x<0){
			if(x==Long.MIN_VALUE){return 20;}//FIXED [shared/Tools#006]: was Integer.MIN_VALUE/11; the long version must special-case Long.MIN_VALUE (where -x overflows), which stringifies to 20 chars.
			return lengthOf(-x)+1;
		}
		return lengthOf(x);
	}
	
	/**
	 * Calculates the string length of an int value when converted to string.
	 * @param x Int value
	 * @return Number of characters in string representation
	 */
	public static final int stringLength(int x){
		if(x<0){
			if(x==Integer.MIN_VALUE){return 11;}//FIXED [shared/Tools#006]: was Long.MIN_VALUE/20 (impossible for an int, so the guard never fired and -x overflowed); must special-case Integer.MIN_VALUE, which stringifies to 11 chars.
			return lengthOf(-x)+1;
		}
		return lengthOf(x);
	}
	
	/**
	 * Calculates the number of digits in a non-negative integer.
	 * @param x Non-negative integer
	 * @return Number of digits
	 */
	public static final int lengthOf(int x){
		assert(x>=0);
		int i=1;
		while(x>ilens[i]){i++;}
		return i;
	}
	
	/**
	 * Calculates the number of digits in a non-negative long.
	 * @param x Non-negative long
	 * @return Number of digits
	 */
	public static final int lengthOf(long x){
		assert(x>=0);
		int i=1;
		while(x>llens[i]){i++;}
		return i;
	}

	/** Returns the maximum value in a byte array */
	public static final byte max(byte[] array){return array[maxIndex(array)];}
	/** Returns the maximum value in a float array */
	public static final float max(float[] array){return Vector.max(array);}//Delegates to SIMD-accelerated Vector.max.
	
	/**
	 * Finds the index of the maximum value in a byte array.
	 * @param array Byte array to search
	 * @return Index of maximum element
	 */
	public static final int maxIndex(byte[] array){
		byte max=array[0];
		int maxIndex=0;
		for(int i=1; i<array.length; i++){
			if(array[i]>max){max=array[i];maxIndex=i;}
		}
		return maxIndex;
	}
	
	/**
	 * Finds the index of the maximum value in a float array.
	 * @param array Float array to search
	 * @return Index of maximum element
	 */
	public static final int maxIndex(float[] array){
		float max=array[0];
		int maxIndex=0;
		for(int i=1; i<array.length; i++){
			if(array[i]>max){max=array[i];maxIndex=i;}
		}
		return maxIndex;
	}

	/** Returns the maximum value in a short array */
	public static final int max(short[] array){return array[maxIndex(array)];}
	
	/**
	 * Finds the index of the maximum value in a short array.
	 * @param array Short array to search
	 * @return Index of maximum element
	 */
	public static final int maxIndex(short[] array){
		short max=array[0];
		int maxIndex=0;
		for(int i=1; i<array.length; i++){
			if(array[i]>max){max=array[i];maxIndex=i;}
		}
		return maxIndex;
	}

	/** Returns the maximum value in an int array */
	public static final int max(int[] array){return Vector.max(array);}//Delegates to SIMD-accelerated Vector.max (was array[maxIndex(array)]; Vector.max(null) returns 0 rather than NPE).
	
	/**
	 * Finds the index of the maximum value in an int array.
	 * @param array Int array to search
	 * @return Index of maximum element
	 */
	public static final int maxIndex(int[] array){
		int max=array[0], maxIndex=0;
		for(int i=1; i<array.length; i++){
			if(array[i]>max){max=array[i];maxIndex=i;}
		}
		return maxIndex;
	}

	/** Returns the maximum value in a long array */
	public static final long max(long[] array){return Vector.max(array);}//Delegates to SIMD-accelerated Vector.max.
	
	/**
	 * Finds the index of the maximum value in a long array.
	 * @param array Long array to search
	 * @return Index of maximum element
	 */
	public static final int maxIndex(long[] array){
		long max=array[0];
		int maxIndex=0;
		for(int i=1; i<array.length; i++){
			if(array[i]>max){max=array[i];maxIndex=i;}
		}
		return maxIndex;
	}
	
	/** Returns the maximum value in a double array */
	public static final double max(double[] array){return array[maxIndex(array)];}
	
	/**
	 * Finds the index of the maximum value in a double array.
	 * @param array Double array to search
	 * @return Index of maximum element
	 */
	public static final int maxIndex(double[] array){
		double max=array[0];
		int maxIndex=0;
		for(int i=1; i<array.length; i++){
			if(array[i]>max){max=array[i];maxIndex=i;}
		}
		return maxIndex;
	}
	
	/**
	 * Calculates the standard deviation of a long array.
	 * @param numbers Array of long values
	 * @return Standard deviation, or 0 if array is null/has fewer than 2 elements
	 */
	public static final double standardDeviation(long[] numbers){
		if(numbers==null || numbers.length<2){return 0;}
		long sum=sum(numbers);
		double avg=sum/(double)numbers.length;
		double sumdev2=0;
		for(int i=0; i<numbers.length; i++){
			long x=numbers[i];
			double dev=avg-x;
			sumdev2+=(dev*dev);
		}
		return Math.sqrt(sumdev2/numbers.length);
	}
	
	/**
	 * Calculates the standard deviation of a double array.
	 * @param numbers Array of double values
	 * @return Standard deviation, or 0 if array is null/has fewer than 2 elements
	 */
	public static final double standardDeviation(double[] numbers){
		if(numbers==null || numbers.length<2){return 0;}
		double sum=sum(numbers);
		double avg=sum/(double)numbers.length;
		double sumdev2=0;
		for(int i=0; i<numbers.length; i++){
			double x=numbers[i];
			double dev=avg-x;
			sumdev2+=(dev*dev);
		}
		return Math.sqrt(sumdev2/numbers.length);
	}
	
	/**
	 * Calculates the standard deviation of a float array.
	 * @param numbers Array of float values
	 * @return Standard deviation, or 0 if array is null/has fewer than 2 elements
	 */
	public static final double standardDeviation(float[] numbers){
		if(numbers==null || numbers.length<2){return 0;}
		double sum=sum(numbers);
		double avg=sum/(double)numbers.length;
		double sumdev2=0;
		for(int i=0; i<numbers.length; i++){
			double x=numbers[i];
			double dev=avg-x;
			sumdev2+=(dev*dev);
		}
		return Math.sqrt(sumdev2/numbers.length);
	}
	
	/**
	 * Calculates the standard deviation of the numbers in the array.
	 * @param numbers An array of integers.
	 * @return The standard deviation.
	 */
	public static final double standardDeviation(int[] numbers){
		if(numbers==null || numbers.length<2){return 0;}
		long sum=sum(numbers);
		double avg=sum/(double)numbers.length;
		double sumdev2=0;
		for(int i=0; i<numbers.length; i++){
			long x=numbers[i];
			double dev=avg-x;
			sumdev2+=(dev*dev);
		}
		return Math.sqrt(sumdev2/numbers.length);
	}
	
	/**
	 * Calculates the standard deviation of an AtomicIntegerArray.
	 * @param numbers AtomicIntegerArray of values
	 * @return Standard deviation, or 0 if array is null/has fewer than 2 elements
	 */
	public static final double standardDeviation(AtomicIntegerArray numbers){
		if(numbers==null || numbers.length()<2){return 0;}
		long sum=sum(numbers);
		double avg=sum/(double)numbers.length();
		double sumdev2=0;
		for(int i=0; i<numbers.length(); i++){
			long x=numbers.get(i);
			double dev=avg-x;
			sumdev2+=(dev*dev);
		}
		return Math.sqrt(sumdev2/numbers.length());
	}
	
	/**
	 * Calculates the standard deviation of a char array.
	 * @param numbers Array of char values
	 * @return Standard deviation, or 0 if array is null/has fewer than 2 elements
	 */
	public static final double standardDeviation(char[] numbers){
		if(numbers==null || numbers.length<2){return 0;}
		long sum=sum(numbers);
		double avg=sum/(double)numbers.length;
		double sumdev2=0;
		for(int i=0; i<numbers.length; i++){
			long x=numbers[i];
			double dev=avg-x;
			sumdev2+=(dev*dev);
		}
		return Math.sqrt(sumdev2/numbers.length);
	}
	
	/**
	 * Calculates the standard deviation of a short array.
	 * @param numbers Array of short values
	 * @return Standard deviation, or 0 if array is null/has fewer than 2 elements
	 */
	public static final double standardDeviation(short[] numbers){
		if(numbers==null || numbers.length<2){return 0;}
		long sum=sum(numbers);
		double avg=sum/(double)numbers.length;
		double sumdev2=0;
		for(int i=0; i<numbers.length; i++){
			long x=numbers[i];
			double dev=avg-x;
			sumdev2+=(dev*dev);
		}
		return Math.sqrt(sumdev2/numbers.length);
	}
	
	/**
	 * Calculates the weighted average of a histogram.
	 * Accumulates counts and weighted totals in double to avoid integer overflow.
	 * Does not modify the supplied counts.
	 * @param histogram Nonnegative counts, with histogram[i] counting values equal to i
	 * @return Population mean, or zero when there are no observations
	 */
	public static final double averageHistogram(long[] histogram){
		double sum=0, sum2=0;
		for(int i=0; i<histogram.length; i++){
			final double count=histogram[i];
			sum+=count;
			sum2+=count*i;
		}
		double avg=sum2/max(1d, sum);
		return avg;
	}
	
	/**
	 * Calculates the standard deviation of a char histogram.
	 * Uses population variance and floating-point weighted totals; leaves counts unchanged.
	 * @param histogram Counts, with histogram[i] counting values equal to i
	 * @return Population standard deviation, or zero when there are no observations
	 */
	public static final double standardDeviationHistogram(char[] histogram){
		long sum=max(1, sum(histogram));
		double sum2=0;
		for(int i=0; i<histogram.length; i++){
			sum2+=(double)histogram[i]*i;
		}
		double avg=sum2/(double)sum;
		double sumdev2=0;
		for(int i=0; i<histogram.length; i++){
			double dev=avg-i;
			double dev2=dev*dev;
			sumdev2+=(histogram[i]*dev2);
		}
		return Math.sqrt(sumdev2/sum);
	}
	
	/**
	 * Calculates the standard deviation of an int histogram.
	 * Uses population variance and floating-point weighted totals; leaves counts unchanged.
	 * @param histogram Nonnegative counts, with histogram[i] counting values equal to i
	 * @return Population standard deviation, or zero when there are no observations
	 */
	public static final double standardDeviationHistogram(int[] histogram){
		long sum=max(1, sum(histogram));
		double sum2=0;
		for(int i=0; i<histogram.length; i++){
			sum2+=(double)histogram[i]*i;
		}
		double avg=sum2/(double)sum;
		double sumdev2=0;
		for(int i=0; i<histogram.length; i++){
			double dev=avg-i;
			double dev2=dev*dev;
			sumdev2+=(histogram[i]*dev2);
		}
		return Math.sqrt(sumdev2/sum);
	}
	
	/**
	 * Calculates the standard deviation of a long histogram.
	 * Accumulates counts and weighted totals in double, then computes population
	 * variance in a second pass. Does not modify the supplied counts.
	 * @param histogram Nonnegative counts, with histogram[i] counting values equal to i
	 * @return Population standard deviation, or zero when there are no observations
	 */
	public static final double standardDeviationHistogram(long[] histogram){
		double sum=0, sum2=0;
		for(int i=0; i<histogram.length; i++){
			final double count=histogram[i];
			sum+=count;
			sum2+=count*i;
		}
		sum=max(1d, sum);
		double avg=sum2/sum;
		double sumdev2=0;
		for(int i=0; i<histogram.length; i++){
			double dev=avg-i;
			double dev2=dev*dev;
			sumdev2+=(histogram[i]*dev2);
		}
		return Math.sqrt(sumdev2/sum);
	}
	
	/** Estimates depth dispersion after converting event counts to unique-kmer weights.
	 * Bin i contributes histogram[i]/max(i,1) unique kmers; the event-count total
	 * divided by the unique total supplies the mean depth. Bin zero contributes to
	 * the totals but is excluded from the squared-deviation sum. Null is unsupported;
	 * empty/all-zero input returns NaN. Totals use double accumulation to avoid long overflow. */
	public static final double standardDeviationHistogramKmer(long[] histogram){
		double sum=0, sumU=0;
		for(int i=0; i<histogram.length; i++){
			long x=histogram[i];
			sum+=x;
			sumU+=(x/(double)max(i, 1));
		}
		double avg=sum/sumU;
		double sumdev2=0;
		for(int i=1; i<histogram.length; i++){
			double dev=avg-i;
			double dev2=dev*dev;
			long x=histogram[i];
			sumdev2+=((x/(double)max(i, 1))*dev2);
		}
		return Math.sqrt(sumdev2/sumU);
	}
	
	/**
	 * Calculates the standard deviation of an AtomicLongArray histogram.
	 * Totals use double accumulation. Independent entry reads across passes do not
	 * form a snapshot; callers must stabilize the counts for a final result.
	 * @param histogram Array where histogram[i] contains count of values equal to i
	 * @return Standard deviation of the histogram values
	 */
	public static final double standardDeviationHistogram(AtomicLongArray histogram){
		double sum=0, sum2=0;
		for(int i=0; i<histogram.length(); i++){
			final long count=histogram.get(i);
			sum+=count;
			sum2+=(double)count*i;
		}
		sum=max(1, sum);
		double avg=sum2/sum;
		double sumdev2=0;
		for(int i=0; i<histogram.length(); i++){
			double dev=avg-i;
			double dev2=dev*dev;
			sumdev2+=(histogram.get(i)*dev2);
		}
		return Math.sqrt(sumdev2/sum);
	}
	
	/** Atomic-array counterpart of the event-count to unique-kmer depth calculation.
	 * Bin i has weight histogram[i]/max(i,1); bin zero affects totals but not squared
	 * deviations. Empty/all-zero input returns NaN. Totals use double accumulation.
	 * Multiple passes read the entries independently: concurrent updates do not yield
	 * a consistent snapshot, so callers must stabilize the histogram for a final result. */
	public static final double standardDeviationHistogramKmer(AtomicLongArray histogram){
		double sum=0, sumU=0;
		for(int i=0; i<histogram.length(); i++){
			long x=histogram.get(i);
			sum+=x;
			sumU+=(x/(double)max(i, 1));
		}
		double avg=sum/sumU;
		double sumdev2=0;
		for(int i=1; i<histogram.length(); i++){
			double dev=avg-i;
			double dev2=dev*dev;
			long x=histogram.get(i);
			sumdev2+=((x/(double)max(i, 1))*dev2);
		}
		return Math.sqrt(sumdev2/sumU);
	}
	
	/**
	 * Downsamples a long array into fewer bins by combining adjacent elements.
	 * @param array Original array to downsample
	 * @param bins Number of bins in the output array
	 * @return Downsampled array with combined values
	 */
	public static final long[] downsample(long[] array, int bins){
		if(array==null || array.length==bins){return array;}
		assert(bins<=array.length);
		assert(bins>=0);
		long[] r=new long[bins];
		if(bins==0){return r;}
		double mult=bins/(double)array.length;
		for(int i=0; i<array.length; i++){
			int j=(int)(mult*i);
			r[j]+=array[i];
//			if(array[i]>0){System.err.println(i+"->"+j+": "+array[i]);}
		}
		return r;
	}

	
	/** Sleeps once; interruption prints a stack trace and returns early with the
	 * interrupt status cleared. Does not retry the remaining interval.
	 * @param millis Nonnegative requested sleep duration in milliseconds */
	public static final void pause(int millis){
		try{
			Thread.sleep(millis);
		}catch(InterruptedException e){
			// Preserve this helper's diagnostic-and-return interruption policy.
			e.printStackTrace();
		}
	}

	/**
	 * Determines the appropriate file extension for temporary files.
	 * Based on input/output formats and compression settings.
	 *
	 * @param ffin Input file format
	 * @param ffout Output file format
	 * @param extout Explicit extension override
	 * @return File extension string including leading dot
	 */
	public static final String getTempExt(FileFormat ffin, FileFormat ffout, String extout){
		String tempExt=".fq.gz";
		if(extout==null){
			if(ffout!=null){
				tempExt=ffout.fasta() ? ".fa" : ffout.samOrBam() ? ".sam" : ".fq";
				if(ffout.compressed()){tempExt+=".gz";}
			}else{
				tempExt=ffin.fasta() ? ".fa" : ffin.samOrBam() ? ".sam" : ".fq";
				if(ffin.compressed()){tempExt+=".gz";}
			}
		}else{
			tempExt=extout;
		}
		return tempExt;
	}

	/** Returns the minimum of two integers */
	public static final int min(int x, int y){return Math.min(x, y);}
	/** Returns the maximum of two integers */
	public static final int max(int x, int y){return Math.max(x, y);}
	/** Returns the minimum of three integers */
	public static final int min(int x, int y, int z){return Math.min(Math.min(x, y), z);}
	/** Returns the maximum of three integers */
	public static final int max(int x, int y, int z){return Math.max(Math.max(x, y), z);}
	/** Returns the minimum of four integers */
	public static final int min(int x, int y, int z, int z2){return min(min(x,y), min(z,z2));}
	/** Returns the maximum of four integers */
	public static final int max(int x, int y, int z, int z2){return max(max(x,y), max(z,z2));}
	
	//Median of 3
//	public static final int mid(int x, int y, int z){return x<y ? (x<z ? min(y, z) : x) : (y<z ? min(x, z) : y);}
	/**
	 * Returns the median of three integers.
	 *
	 * @param x First integer
	 * @param y Second integer
	 * @param z Third integer
	 * @return The middle value of the three inputs
	 */
	public static final int mid(int x, int y, int z){
	    return Math.max(Math.min(x, y), Math.min(Math.max(x, y), z));
	}

	/** Returns the minimum of two characters */
	public static final char min(char x, char y){return x<y ? x : y;}
	/** Returns the maximum of two characters */
	public static final char max(char x, char y){return x>y ? x : y;}

	/** Returns the minimum of two bytes */
	public static final byte min(byte x, byte y){return x<y ? x : y;}
	/** Returns the maximum of two bytes */
	public static final byte max(byte x, byte y){return x>y ? x : y;}
	/** Returns the minimum of three bytes */
	public static final byte min(byte x, byte y, byte z){return x<y ? min(x, z) : min(y, z);}
	/** Returns the maximum of three bytes */
	public static final byte max(byte x, byte y, byte z){return x>y ? max(x, z) : max(y, z);}
	/** Returns the minimum of four bytes */
	public static final byte min(byte x, byte y, byte z, byte a){return min(min(x, y), min(z, a));}
	/** Returns the maximum of four bytes */
	public static final byte max(byte x, byte y, byte z, byte a){return max(max(x, y), max(z, a));}

	/**
	 * Returns the median of three bytes.
	 *
	 * @param x First byte
	 * @param y Second byte
	 * @param z Third byte
	 * @return The middle value of the three inputs
	 */
	public static final byte mid(byte x, byte y, byte z){return x<y ? (x<z ? min(y, z) : x) : (y<z ? min(x, z) : y);}
	
	/** Returns the minimum of two longs */
	public static final long min(long x, long y){return Math.min(x, y);}
	/** Returns the maximum of two longs */
	public static final long max(long x, long y){return Math.max(x, y);}
	/** Returns the minimum of three longs */
	public static final long min(long x, long y, long z){return Math.min(Math.min(x, y), z);}
	/** Returns the maximum of three longs */
	public static final long max(long x, long y, long z){return Math.max(Math.max(x, y), z);}
	/** Returns the minimum of four longs */
	public static final long min(long x, long y, long z, long z2){return min(min(x,y), min(z,z2));}
	/** Returns the maximum of four longs */
	public static final long max(long x, long y, long z, long z2){return max(max(x,y), max(z,z2));}
	/**
	 * Returns the median of three longs.
	 *
	 * @param x First long
	 * @param y Second long
	 * @param z Third long
	 * @return The middle value of the three inputs
	 */
	public static final long mid(long x, long y, long z){return x<y ? (x<z ? min(y, z) : x) : (y<z ? min(x, z) : y);}
	/**
	 * Converts a long to int with bounds checking.
	 * @param x Long value to convert
	 * @return Int value clamped to Integer.MIN_VALUE/MAX_VALUE
	 */
	public static final int longToInt(long x){return x<Integer.MIN_VALUE ? Integer.MIN_VALUE : x>Integer.MAX_VALUE ? Integer.MAX_VALUE : (int)x;}
	
	/** Returns the minimum of two doubles */
	public static final double min(double x, double y){return Math.min(x, y);}
	/** Returns the maximum of two doubles */
	public static final double max(double x, double y){return Math.max(x, y);}
	/** Returns the minimum of three doubles */
	public static final double min(double x, double y, double z){return Math.min(Math.min(x, y), z);}
	/** Returns the maximum of three doubles */
	public static final double max(double x, double y, double z){return Math.max(Math.max(x, y), z);}
	/** Returns the maximum of four doubles */
	public static final double max(double w, double x, double y, double z){return max(max(w, x), max(y, z));}
	/**
	 * Returns the median of three doubles.
	 *
	 * @param x First double
	 * @param y Second double
	 * @param z Third double
	 * @return The middle value of the three inputs
	 */
	public static final double mid(double x, double y, double z){return x<y ? (x<z ? min(y, z) : x) : (y<z ? min(x, z) : y);}
	
	/** Returns the minimum of two floats */
	public static final float min(float x, float y){return Math.min(x, y);}
	/** Returns the maximum of two floats */
	public static final float max(float x, float y){return Math.max(x, y);}
	/** Returns the minimum of three floats */
	public static final float min(float x, float y, float z){return Math.min(Math.min(x, y), z);}
	/** Returns the maximum of three floats */
	public static final float max(float x, float y, float z){return Math.max(Math.max(x, y), z);}
	/** Returns the minimum of four floats */
	public static final float min(float x, float y, float z, float z2){return min(min(x, y), min(z, z2));}
	/** Returns the maximum of four floats */
	public static final float max(float x, float y, float z, float z2){return max(max(x, y), max(z, z2));}
	/**
	 * Returns the median of three floats.
	 *
	 * @param x First float
	 * @param y Second float
	 * @param z Third float
	 * @return The middle value of the three inputs
	 */
	public static final float mid(float x, float y, float z){return x<y ? (x<z ? min(y, z) : x) : (y<z ? min(x, z) : y);}

	/**
	 * Returns the minimum value in a subrange of an int array.
	 *
	 * @param array Array to search
	 * @param fromIndex Starting index (inclusive)
	 * @param toIndex Ending index (inclusive)
	 * @return Minimum value in the specified range
	 */
	public static final int min(int[] array, int fromIndex, int toIndex){
		int min=array[fromIndex];
		for(int i=fromIndex+1; i<=toIndex; i++){
			min=min(min, array[i]);
		}
		return min;
	}
	
	/**
	 * Returns the maximum value in a subrange of an int array.
	 *
	 * @param array Array to search
	 * @param fromIndex Starting index (inclusive)
	 * @param toIndex Ending index (inclusive)
	 * @return Maximum value in the specified range
	 */
	public static final int max(int[] array, int fromIndex, int toIndex){
		int max=array[fromIndex];
		for(int i=fromIndex+1; i<=toIndex; i++){
			max=max(max, array[i]);
		}
		return max;
	}
	
	/**
	 * Returns the minimum value in a subrange of a long array.
	 *
	 * @param array Array to search
	 * @param fromIndex Starting index (inclusive)
	 * @param toIndex Ending index (inclusive)
	 * @return Minimum value in the specified range
	 */
	public static final long min(long[] array, int fromIndex, int toIndex){
		long min=array[fromIndex];
		for(int i=fromIndex+1; i<=toIndex; i++){
			min=min(min, array[i]);
		}
		return min;
	}
	
	/**
	 * Returns the maximum value in a subrange of a long array.
	 *
	 * @param array Array to search
	 * @param fromIndex Starting index (inclusive)
	 * @param toIndex Ending index (inclusive)
	 * @return Maximum value in the specified range
	 */
	public static final long max(long[] array, int fromIndex, int toIndex){
		long max=array[fromIndex];
		for(int i=fromIndex+1; i<=toIndex; i++){
			max=max(max, array[i]);
		}
		return max;
	}

	/**
	 * Finds the index of the minimum value in an int array.
	 * @param array Array to search
	 * @return Index of minimum element, or -1 if array is null/empty
	 */
	public static int minIndex(int[] array){
		if(array==null || array.length<1){return -1;}
		int min=array[0];//FIXED [shared/Tools#007]: was 'float min' - int values above 2^24 lose precision as float, yielding the wrong min index; sibling maxIndex(int[]) correctly uses int.
		int index=0;
		for(int i=1; i<array.length; i++){
			if(array[i]<min){
				min=array[i];
				index=i;
			}
		}
		return index;
	}
	
	/**
	 * Trims a string at the first whitespace character.
	 * @param s String to trim
	 * @return Substring from start to first whitespace, or original string
	 */
	public static String trimWhitespace(String s){
		for(int i=0; i<s.length(); i++){
			if(Character.isWhitespace(s.charAt(i))){
				String s2=s.substring(0, i);
				return s2;
			}
		}
		return s;
	}
	
	/**
	 * Calculates GC content of a DNA sequence.
	 * @param s Byte array containing DNA bases
	 * @return GC content as fraction (0.0 to 1.0)
	 */
	public static float calcGC(byte[] s){
		if(s==null){return 0;}
		return calcGC(s, 0, s.length-1);
	}
	
	/**
	 * Calculates GC content of a DNA sequence within a specified range.
	 *
	 * @param s Byte array containing DNA bases
	 * @param from Starting index (inclusive)
	 * @param to Ending index (inclusive)
	 * @return GC content as fraction (0.0 to 1.0)
	 */
	public static float calcGC(byte[] s, int from, int to){
		if(s==null){return 0;}
		int[] acgtn=localACGTN.get();
		Arrays.fill(acgtn, 0);
		for(int i=from; i<=to; i++){
			byte b=s[i];
			int x=AminoAcid.baseToNumber4[b];
			acgtn[x]++;
		}
		int gc=acgtn[1]+acgtn[2];
		int at=acgtn[0]+acgtn[3];
		return gc/(float)(at+gc);
	}

	/** A quick hash function for byte arrays */
	public static int hash(final byte[] s, final int affixLen){
		if(s==null){return 0;}
		int code=s.length;
		final int len=min(affixLen, s.length, (s.length+1)/2);
		
		for(int i=0; i<len; i++){
			int x=baseToHashcode[s[i]];
			code=Integer.rotateLeft(code, 5)^x;
		}
		for(int i=s.length-1, min=s.length-len; i>=min; i--){
			int x=baseToHashcode[s[i]];
			code=Integer.rotateLeft(code, 5)^x;
		}
		return code;
	}
	
	/** A quick way to determine if a sequence is canonical */
	public static boolean canonical(byte[] s){
		for(int i=0, j=s.length-1; i<=j; i++, j--){
			byte a=baseToNumberExtended[s[i]], b=baseToComplementNumberExtended[s[j]];
			if(a<b){return true;}
			else if(a>b){return false;}
		}
		return true;
	}
	
	/**
	 * Converts a DNA sequence to canonical form in-place.
	 * If not already canonical, reverse-complements the sequence.
	 * @param s DNA sequence as byte array (modified in-place)
	 * @return true if sequence was reverse-complemented, false if already canonical
	 */
	public static boolean canonize(byte[] s){
		if(canonical(s)){return false;}
		Vector.reverseComplementInPlace(s);
		return true;
	}
	
	/** Taken from Thomas Wang, Jan 1997:
	 * http://web.archive.org/web/20071223173210/http://www.concentric.net/~Ttwang/tech/inthash.htm
	 * 
	 *  This is much faster than the table version.  Results seem similar.
	 */
	public static long hash64shift(long key){
		key=(~key)+(key<<21); // key=(key<<21) - key - 1;
		key=key^(key>>>24);
		key=(key+(key<<3))+(key<<8); // key*265
		key=key^(key>>>14);
		key=(key+(key<<2))+(key<<4); // key*21
		key=key^(key>>>28);
		key=key+(key<<31);
		return key;
	}

	/**
	 * SplitMix64 finalizer by Sebastiano Vigna.  This is the stateless mixing
	 * step, rather than the generator's Weyl-sequence increment; callers that
	 * need a stream are responsible for advancing their own state.
	 * @param key Value to mix
	 * @return Fully mixed 64-bit value
	 */
	public static long splitMix64(long key){
		key=(key^(key>>>30))*0xBF58476D1CE4E5B9L;
		key=(key^(key>>>27))*0x94D049BB133111EBL;
		return key^(key>>>31);
	}
	
	/**
	 * Mixes a long key into a capped nonnegative int, folding the top 2048 values.
	 * The range [0,0x7FFFF800) is below Shared.SAFE_ARRAY_LEN. This helps capped
	 * maximum-size tables, but does not make the value a valid index for an arbitrary
	 * smaller array. Callers still need an appropriate mask/modulus or sufficient
	 * backing capacity. Long-key counterpart of {@link #hash32plus(int)}.
	 *
	 * @param key The key to hash.
	 * @return A non-negative int in [0, 0x7FFFF800), below the max safe array length.
	 */
	public static int hash64plus(long key){
		key=(~key)+(key<<21);
		key=key^(key>>>24);
		key=(key+(key<<3))+(key<<8);
		key=key^(key>>>14);
		key=(key+(key<<2))+(key<<4);
		key=key^(key>>>28);
		key=key+(key<<31);
		int ikey=(int)(key&0x7FFFFFFF);//clear the sign bit -> non-negative, [0, 2^31)
		//THE CAP: fold top 2048 values down -> result ALWAYS < 0x7FFFF800 (below SAFE_ARRAY_LEN)
		return ikey<0x7FFFF800 ? ikey : (ikey-0x7FFFF800)*64;
	}
	
	/**
	 * Mixes a long key with the Murmur finalizer and caps the nonnegative result.
	 * The high 32 bits lie in [0,0x7FFFF800], below Shared.SAFE_ARRAY_LEN. Those bits
	 * still require mapping into the caller's actual table capacity. Wider-result
	 * analogue of {@link #hash64plus(long)}; arithmetic wrapping in the mixer is intentional.
	 *
	 * @param key The key to hash.
	 * @return A non-negative long whose top 32 bits lie in [0, 0x7FFFF800] (below max array length).
	 */
	public static long hash64plus2(long key){
//		key=(~key)+(key<<21);
//		key=key^(key>>>24);
//		key=(key+(key<<3))+(key<<8);
//		key=key^(key>>>14);
//		key=(key+(key<<2))+(key<<4);
//		key=key^(key>>>28);
//		key=key+(key<<31);
//		key=(key&0x7FFFFFFFFFFFFFFFL);
//		return key<0x7FFFF800FFFFFFFFL ? key : (key-0x7FFFF800FFFFFFFFL)*64;

		key^=key>>>33;
		key*=0xff51afd7ed558ccdL;
		key^=key>>>33;
		key*=0xc4ceb9fe1a85ec53L;
		key^=key>>>33;
		key=(key&0x7FFFFFFFFFFFFFFFL);//clear the sign bit -> non-negative, [0, 2^63)
		//THE CAP: keeps the high 32 bits (result>>>32) <= 0x7FFFF800, below SAFE_ARRAY_LEN
		return key<0x7FFFF800FFFFFFFFL ? key : (key-0x7FFFF800FFFFFFFFL)*64;
	}

	/** Mixes an int with shifts, XORs and wrapping arithmetic; returns signed hash bits. */
	public static int hash32shift(int key){
		key=~key+(key<<15); // key=(key<<15) - key - 1;
		key=key^(key>>>12);
		key=key+(key<<2);
		key=key^(key>>>4);
		key=key*2057; // key=(key+(key<<3))+(key<<11);
		key=key^(key>>>16);
		return key;
	}

	/**
	 * Mixes an int into [0,0x7FFFF800), folding the top 2048 nonnegative values.
	 * The cap is below Shared.SAFE_ARRAY_LEN, but a smaller backing array still
	 * requires an appropriate mask/modulus. A mask of -1 leaves the hash unchanged
	 * and is safe only when the actual capacity covers this range.
	 * See {@link #hash64plus(long)} for the long-key form.
	 *
	 * @param key The key to hash.
	 * @return A non-negative int in [0, 0x7FFFF800), below the max safe array length.
	 */
	public static int hash32plus(int key){
		key=~key+(key<<15);
		key=key^(key>>>12);
		key=key+(key<<2);
		key=key^(key>>>4);
		key=key*2057;
		key=key^(key>>>16);
		key=key&(0x7FFFFFFF);//clear the sign bit -> non-negative, [0, 2^31)
		//THE CAP: fold top 2048 values down -> result ALWAYS < 0x7FFFF800 (below SAFE_ARRAY_LEN)
		return key<0x7FFFF800 ? key : (key-0x7FFFF800)*64;
	}

	/**
	 * Hashes an int key to a nonnegative int using an integer scaling cap.
	 * Variant of {@link #hash32plus(int)} that caps by scaling instead of folding:
	 * {@code (key*4095)>>12} multiplies the non-negative key by 4095/4096, mapping
	 * [0, 2^31) into [0, 2^31 - 2^19), below Shared.SAFE_ARRAY_LEN. The caller must
	 * still map the result into its actual table capacity.
	 *
	 * @param key The key to hash.
	 * @return A non-negative int below the max safe array length.
	 */
	public static int hash32plus2(int key){
		key=~key+(key<<15);
		key=key^(key>>>12);
		key=key+(key<<2);
		key=key^(key>>>4);
		key=key*2057;
		key=key^(key>>>16);
		key=key&(0x7FFFFFFF);//clear the sign bit -> non-negative, [0, 2^31)
		//THE CAP: scale by 4095/4096 -> result in [0, 2^31 - 2^19), below SAFE_ARRAY_LEN
		return (int)((key*4095L)>>12);
	}

	/**
	 * Hashes an int key to a nonnegative int using a floating-point scaling cap.
	 * Variant of {@link #hash32plus(int)} that caps by floating-point scaling: multiplies
	 * the nonnegative key by hashMult (=16383/16384). Float rounding can include
	 * the upper endpoint 2^31-2^17; it remains below Shared.SAFE_ARRAY_LEN.
	 * The caller must still map the result into its actual table capacity.
	 *
	 * @param key The key to hash.
	 * @return A non-negative int below the max safe array length.
	 */
	public static int hash32plus3(int key){
		key=~key+(key<<15);
		key=key^(key>>>12);
		key=key+(key<<2);
		key=key^(key>>>4);
		key=key*2057;
		key=key^(key>>>16);
		key=key&(0x7FFFFFFF);//clear the sign bit -> non-negative, [0, 2^31)
		//Float rounding can reach 2^31-2^17; the result stays below SAFE_ARRAY_LEN.
		return (int)(key*hashMult);
	}

	/** Applies the 64-bit Murmur finalizer, returning signed bits with intentional overflow. */
	public static long murmur64(long key){
		key^=key>>>33;
		key*=0xff51afd7ed558ccdL;
		key^=key>>>33;
		key*=0xc4ceb9fe1a85ec53L;
		key^=key>>>33;
		return key;
	}

	/** Applies the 32-bit Murmur finalizer, returning signed bits with intentional overflow. */
	public static int murmur32(int key){
		key^=key>>>16;
		key*=0x85ebca6b;
		key^=key>>>13;
		key*=0xc2b2ae35;
		key^=key>>>16;
		return key;
	}

	/** Mixes a long key and folds its low 31 bits into [0,0x7FFFF800).
	 * This cap does not replace the caller's actual table-capacity check. */
	public static int murmur64plus(long key){
		key^=key>>>33;
		key*=0xff51afd7ed558ccdL;
		key^=key>>>33;
		key*=0xc4ceb9fe1a85ec53L;
		key^=key>>>33;
		int ikey=(int)(key&0x7FFFFFFF);
		return ikey<0x7FFFF800 ? ikey : (ikey-0x7FFFF800)*64;
	}

	/** Mixes an int key and folds its low 31 bits into [0,0x7FFFF800).
	 * This cap does not replace the caller's actual table-capacity check. */
	public static int murmur32plus(int key){
		key^=key>>>16;
		key*=0x85ebca6b;
		key^=key>>>13;
		key*=0xc2b2ae35;
		key^=key>>>16;
		key&=0x7FFFFFFF;
		return key<0x7FFFF800 ? key : (key-0x7FFFF800)*64;
	}

	/**
	 * Generates exponentially distributed random values.
	 * @param randy Random number generator
	 * @param lamda Rate parameter (lambda) of the exponential distribution
	 * @return Random value from exponential distribution
	 */
	public static double exponential(Random randy, double lamda){
//		for(int i=0; i<20; i++){
//			double p=randy.nextDouble();
//			double r=-Math.log(1-p)/lamda;
//			System.err.println(p+", "+lamda+"->"+"\n"+r);
//		}
//		assert(false);
		double p=randy.nextDouble();
		return -Math.log(1-p)/lamda;
	}
	
	/**
	 * Calculates base-2 logarithm of a value.
	 * @param d Value to take log of
	 * @return Base-2 logarithm
	 */
	public static double log2(double d){
		return Math.log(d)*invlog2;
	}
	
	/**
	 * Calculates logarithm base sqrt(2) of a value.
	 * @param d Value to take log of
	 * @return Logarithm base sqrt(2)
	 */
	public static double logRoot2(double d){
		return Math.log(d)*invlogRoot2;
	}
	
	/**
	 * Calculates logarithm base 1.2 of a value.
	 * @param d Value to take log of
	 * @return Logarithm base 1.2
	 */
	public static double log1point2(double d){
		return Math.log(d)*invlog1point2;
	}

	/** Natural logarithm of 2 */
	public static final double log2=Math.log(2);
	/** Inverse of natural logarithm of 2 (1/ln(2)) */
	public static final double invlog2=1/log2;
	/** Natural logarithm of sqrt(2) */
	private static final double logRoot2=Math.log(Math.sqrt(2));
	/** Inverse of natural logarithm of sqrt(2) */
	private static final double invlogRoot2=1/logRoot2;
	/** Natural logarithm of 1.2 */
	private static final double log1point2=Math.log(1.2);
	/** Inverse of natural logarithm of 1.2 */
	private static final double invlog1point2=1/log1point2;

	/** Lookup table for digit characters (0-9) */
	public static final boolean[] digitMap;
	/** Lookup table for sign or digit characters (0-9, -) */
	public static final boolean[] signOrDigitMap;
	/** Lookup table for numeric characters (0-9, -, .) */
	public static final boolean[] numericMap;
	/** Lookup table for letter characters (a-z, A-Z) */
	public static final boolean[] letterMap;
	
	/** ASCII equivalents for extended-ASCII characters */
	public static final char[] specialChars;
	
	/** Precomputed string lengths for integers */
	public static final int[] ilens;
	/** Precomputed string lengths for longs */
	public static final long[] llens;
	
	/* Precompiled regular expressions */
	
	/** A single whitespace */
	public static final Pattern whitespace = Pattern.compile("\\s");
	/** Multiple whitespace */
	public static final Pattern whitespacePlus = Pattern.compile("\\s+");
	/** Comma */
	public static final Pattern commaPattern = Pattern.compile(",");
	/** Dot */
	public static final Pattern dotPattern = Pattern.compile("\\.");
	/** Tab */
	public static final Pattern tabPattern = Pattern.compile("\t");
	/** Colon */
	public static final Pattern colonPattern = Pattern.compile(":");
	/** Semicolon */
	public static final Pattern semiPattern = Pattern.compile(";");
	/** Pipe */
	public static final Pattern pipePattern = Pattern.compile("\\|");
	/** Space */
	public static final Pattern spacePattern = Pattern.compile(" ");
	/** Equals */
	public static final Pattern equalsPattern = Pattern.compile("=");
	/** Equals */
	public static final Pattern underscorePattern = Pattern.compile("_");
	
	/** Flag to force use of Java's parseDouble method over native parsing */
	public static boolean FORCE_JAVA_PARSE_DOUBLE=false;
	
	static{
		digitMap=new boolean[128];
		signOrDigitMap=new boolean[128];
		numericMap=new boolean[128];
		letterMap=new boolean[128];
		for(int i='a'; i<='z'; i++){letterMap[i]=true;}
		for(int i='A'; i<='Z'; i++){letterMap[i]=true;}
		for(int i='0'; i<='9'; i++){digitMap[i]=numericMap[i]=signOrDigitMap[i]=true;}
		numericMap['-']=signOrDigitMap['-']=true;
		numericMap['.']=true;
		
		ilens=new int[Integer.toString(Integer.MAX_VALUE).length()+1];
		llens=new long[Long.toString(Long.MAX_VALUE).length()+1];
		for(int i=1, x=9; i<ilens.length; i++){
			ilens[i]=x;
			x=(x*10)+9;
		}
		ilens[ilens.length-1]=Integer.MAX_VALUE;
		for(long i=1, x=9; i<llens.length; i++){
			llens[(int)i]=x;
			x=(x*10)+9;
		}
		llens[llens.length-1]=Long.MAX_VALUE;
		
		specialChars=new char[256];
		Arrays.fill(specialChars, 'X');
		for(int i=0; i<32; i++){
			specialChars[i]=' ';
		}
		for(int i=32; i<127; i++){
			specialChars[i]=(char)i;
		}
		specialChars[127]=' ';
		specialChars[128]='C';
		specialChars[129]='u';
		specialChars[130]='e';
		specialChars[131]='a';
		specialChars[132]='a';
		specialChars[133]='a';
		specialChars[134]='a';
		specialChars[135]='c';
		specialChars[136]='e';
		specialChars[137]='e';
		specialChars[138]='e';
		specialChars[139]='i';
		specialChars[140]='i';
		specialChars[141]='i';
		specialChars[142]='S';
		specialChars[143]='S';
		specialChars[144]='E';
		specialChars[145]='a';
		specialChars[146]='a';
		specialChars[147]='o';
		specialChars[148]='o';
		specialChars[149]='o';
		specialChars[150]='u';
		specialChars[151]='u';
		specialChars[152]='y';
		specialChars[153]='O';
		specialChars[154]='U';
		specialChars[155]='c';
		specialChars[156]='L';
		specialChars[157]='Y';
		specialChars[158]='P';
		specialChars[159]='f';
		specialChars[160]='a';
		specialChars[161]='i';
		specialChars[162]='o';
		specialChars[163]='u';
		specialChars[164]='n';
		specialChars[165]='N';
		specialChars[166]='a';
		specialChars[167]='o';
		specialChars[168]='?';
		//TODO: Possible bug [shared/Tools#008] - specialChars[224] is assigned twice; the 'a' is immediately overwritten by 'B'.  Likely the second assignment was meant for a different index (e.g. 225, sharp-s -> 'B').  Cosmetic (extended-ASCII header sanitization); left unfixed - intended index uncertain.
		specialChars[224]='a';
		specialChars[224]='B';
		specialChars[230]='u';
		specialChars[252]='n';
		specialChars[253]='2';
	}

	/**
	 * Tests if a string starts with a letter character.
	 * @param a String to test
	 * @return true if first character is a letter, false otherwise
	 */
	public static final boolean startsWithLetter(String a){
		return a!=null && a.length()>0 && Character.isLetter(a.charAt(0));
	}

	/**
	 * Tests if a byte array starts with a letter character.
	 * @param a Byte array to test
	 * @return true if first byte is a letter, false otherwise
	 */
	public static final boolean startsWithLetter(byte[] a){
		return a!=null && a.length>0 && Character.isLetter(a[0]);
	}

	/**
	 * Tests if a string starts with a digit character.
	 * @param a String to test
	 * @return true if first character is a digit, false otherwise
	 */
	public static final boolean startsWithDigit(String a){
		return a!=null && a.length()>0 && Character.isDigit(a.charAt(0));
	}

	/**
	 * Tests if a string starts with a numeric character (digit or dot).
	 * Does not handle negative signs or scientific notation.
	 * @param a String to test
	 * @return true if first character is numeric, false otherwise
	 */
	public static final boolean startsWithNumeric(String a){
		if(a==null || a.length()<1){return false;}
		char c=a.charAt(0);
		return c=='.' || Character.isDigit(c);//Note: This does not handle '-' or 'e'.
	}
	
	/**
	 * Find a String in an array.
	 * @param a String to find.
	 * @param array Array of Strings.
	 * @return Index of element, or -1 if not found.
	 */
	public static final int find(String a, String[] array){
		for(int i=0; i<array.length; i++){
			if(a.equals(array[i])){return i;}
		}
		return -1;
	}
	
	/**
	 * Find a String in an array.
	 * @param a String to find.
	 * @param array Array of Strings.
	 * @return Index of element, or -1 if not found.
	 */
	public static final int findIC(String a, String[] array){
		for(int i=0; i<array.length; i++){
			if(a.equalsIgnoreCase(array[i])){return i;}
		}
		return -1;
	}
	
	/**
	 * Find a String in an array.
	 * @param a String to find.
	 * @param array Array of Strings.
	 * @return Index of element, or last index if not found.
	 */
	public static final int find2(String a, String[] array){
		for(int i=0; i<array.length; i++){
			if(a.equals(array[i])){return i;}
		}
		return array.length-1; //No assertion
	}

	/** Returns the closest index in an ascending float array using absolute differences.
	 * Returns zero for an empty or singleton array. A two-element tie selects the
	 * lower index; longer-array ties select the upper search bracket. */
	public static int binarySearch(float[] array, float key){
		if(array.length<2){return 0;}else if(array.length==2){
			return Math.abs(key-array[0])<=Math.abs(key-array[1]) ? 0 : 1;
		}
		int a=0, b=array.length-1;
		while(b>a){
			final int mid=(a+b)/2;
			final float f=array[mid];
			if(key<f){b=mid;}else if(key>f){a=mid+1;}else{return mid;}
		}
		assert(a==b) : a+", "+b;
		if(a==0){return a;}
		float dif1=Math.abs(key-array[a-1]);
		float dif2=Math.abs(key-array[a]);
		if(dif1<dif2){return a-1;}
		return a;
	}

	/**
	 * Gets the last element of an ArrayList.
	 * @param list ArrayList to get last element from
	 * @return Last element, or null if list is empty
	 */
	public static final <X> X getLast(ArrayList<X> list){
		return (list.size()>0 ? list.get(list.size()-1) : null);
	}
	
	/**
	 * Tests if a string represents a readable file path.
	 * @param s File path string
	 * @return true if path exists and is a readable file
	 */
	public static boolean isReadableFile(String s){
		if(s==null){return false;}
		File f=new File(s);
		return f.canRead() && f.isFile();
	}
	
	/**
	 * Tests if an argument looks like an input stream specification.
	 * Checks for "stdin" prefix or readable file without parameter syntax.
	 * @param arg Argument string to test
	 * @return true if argument appears to be an input stream
	 */
	public static boolean looksLikeInputStream(String arg){
		if(arg==null || arg.indexOf('=')>=0){return false;}
		return arg.toLowerCase().startsWith("stdin") || isReadableFile(arg);
	}
	
	/** Heuristically recognizes extension-bearing paths or stdout/stderr prefixes.
	 * Rejects null and arguments containing '='; does not test writability. */
	public static boolean looksLikeOutputStream(String arg){
		if(arg==null || arg.indexOf('=')>=0){return false;}
		if(looksLikeFileWithExtension(arg)){return true;}
		String lc=arg.toLowerCase();
		return lc.startsWith("stdout") || lc.startsWith("stderr");
	}
	
	/** Tests for a nonleading, nonterminal dot in the final path component.
	 * This is a naming heuristic, not a file-existence or format check.
	 * @param path Term to test; null, short terms and '=' arguments return false
	 * @return Whether the final component appears to have an extension
	 */
	public static boolean looksLikeFileWithExtension(String path){
		if(path==null || path.indexOf('=')>=0 || path.length()<3){return false;}
		int slash=Math.max(path.lastIndexOf('/'), path.lastIndexOf('\\'));
		final int dot=path.lastIndexOf('.');
		return dot>slash+1 && dot<path.length()-1;
	}
	
	/** Treats extensionless terms or existing directories as directory-like.
	 * An extensionless result need not exist on disk.
	 * @param path Term to test; null, empty and '=' arguments return false
	 * @return Whether this naming/filesystem heuristic recognizes a directory
	 */
	public static boolean looksLikeDirectory(String path){
		if(path==null || path.indexOf('=')>=0 || path.length()<1){return false;}
		int slash=Math.max(path.lastIndexOf('/'), path.lastIndexOf('\\'));
		final int dot=path.lastIndexOf('.');
		return dot<=slash || new File(path).isDirectory();
	}
	
	/** Requires a FileFormat-recognized sequence name and stdin prefix or readable file.
	 * Rejects null and '=' arguments; does not validate the complete input contents. */
	public static boolean looksLikeInputSequenceStream(String arg){
		if(arg==null || arg.indexOf('=')>=0 || !FileFormat.isSequence(arg)){return false;}
		return arg.toLowerCase().startsWith("stdin") || isReadableFile(arg);
	}
	
	/** Recognizes sequence-format output names using stream prefixes or a nonterminal dot.
	 * Rejects null and '=' arguments; does not open the output or test writability. */
	public static boolean looksLikeOutputSequenceStream(String arg){
		if(arg==null || arg.indexOf('=')>=0 || !FileFormat.isSequence(arg)){return false;}
		String lc=arg.toLowerCase();
		int dot=lc.indexOf('.');
		return lc.startsWith("stdout") || lc.startsWith("stderr") || (dot>0 && dot<lc.length()-1);
	}

	/** Sleeps until a wall-clock deadline has passed, ignoring interruptions.
	 * Each retry sleeps the full requested interval, so interruption or scheduling
	 * can extend the delay. Interrupt status is consumed rather than restored.
	 * @param millis Requested milliseconds; nonpositive values return immediately */
	public static void sleep(int millis){
		if(millis<1){return;}
		
		long until=System.currentTimeMillis()+millis;
		while(System.currentTimeMillis()<until){
			try{
				Thread.sleep(millis);
			}catch(InterruptedException e){/* Retry without restoring interrupt status. */}
		}
	}

	/** Reference to AminoAcid.baseToNumber array */
	private static final byte[] baseToNumber=AminoAcid.baseToNumber;
	/** Reference to AminoAcid.baseToNumber0 array */
	private static final byte[] baseToNumber0=AminoAcid.baseToNumber0;
	/** Reference to AminoAcid.baseToComplementNumber array */
	private static final byte[] baseToComplementNumber=AminoAcid.baseToComplementNumber;
	/** Reference to AminoAcid.baseToHashcode array */
	private static final byte[] baseToHashcode=AminoAcid.baseToHashcode;
	/** Reference to AminoAcid.baseToNumberExtended array */
	private static final byte[] baseToNumberExtended=AminoAcid.baseToNumberExtended;
	/** Reference to AminoAcid.baseToComplementNumberExtended array */
	private static final byte[] baseToComplementNumberExtended=AminoAcid.baseToComplementNumberExtended;
	/** Exactly 16383/16384, used by the floating-point hash cap. */
	private static final float hashMult=0.99993896484375f;
	
	/** Thread-local storage for ACGTN count arrays used in GC calculations */
	private static final ThreadLocal<int[]> localACGTN=new ThreadLocal<int[]>(){
		/** Allocates zeroed scratch counts for this thread's first access. */
		@Override
		protected int[] initialValue(){return new int[5];}
	};
	
}
