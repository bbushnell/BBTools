package fileIO;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import jgi.TestFormat;
import parse.LineParserS1;
import parse.Parse;
import parse.PreParser;
import shared.Tools;
import stream.Read;
import stream.bam.BamReader;

/**
 * Metadata inferred from a filename, optional content prefix, defaults and overrides.
 * Factories describe an input or output; they do not open its eventual reader/writer
 * or validate an entire file. Allowed input probing can read a prefix before overrides
 * are applied. Sequence probing temporarily changes shared FASTQ settings, so callers
 * must serialize that work and keep the relevant global configuration stable.
 * Most metadata is fixed at construction; the BGZF-signature cache and preferShreds
 * are mutable. The requested subprocess permission is stored separately from the
 * derived policy exposed by allowSubprocess(), which does not honor that permission.
 * @author Brian Bushnell, Shinobu
 * @date Dec 19, 2012
 *
 */
public final class FileFormat{
	
	/**
	 * Command-line utility for testing file format detection.
	 * Bare paths and in*=path arguments are examined; full=true delegates to TestFormat.
	 * The ordinary path reports metadata and may read prefixes and SAM/BAM headers.
	 * Disables FASTQ quality-change warnings and this class's warnings without restoring them.
	 * @param args Command-line arguments including file paths and options
	 */
	public static void main(String[] args){

		{//Preparse block for help, config files, and outstream
			PreParser pp=new PreParser(args, null /*new Object() { }.getClass().getEnclosingClass()*/, false);
			args=pp.args;
			//outstream=pp.outstream;
		}
		
		stream.FASTQ.warnQualityChange=false;
		PRINT_WARNING=false;
		boolean full=false;
		ArrayList<String> files=new ArrayList<String>();
		for(int i=0; i<args.length; i++){

			final String arg=args[i];
			String[] split=Parse.splitOnFirst(arg, '=');
			String a=split[0].toLowerCase();
			String b=split.length>1 ? split[1] : null;
			
			if(new File(arg).isFile()){
				files.add(arg);
			}else if(a.equals("verbose")){
				verbose=Parse.parseBoolean(b);
			}else if(a.equals("full")){
				full=Parse.parseBoolean(b);
			}else if(b!=null){
//				assert(a.startsWith("in")) : "Unknown parameter "+arg;
				if(a.startsWith("in")){files.add(b);}
			}else{
				files.add(arg);
			}
		}
		
		if(full){
			TestFormat.main(args);
		}else{
			final byte qin=stream.FASTQ.ASCII_OFFSET;
			final boolean detect=stream.FASTQ.DETECT_QUALITY;
			for(String fname : files){
				if(files.size()>1 && new File(fname).isDirectory()){
					System.err.println("Skipping directory: "+fname);
					continue;
				}
				stream.FASTQ.ASCII_OFFSET=qin;
				stream.FASTQ.DETECT_QUALITY=detect;
				if(files.size()>1){System.out.print(fname+"\t");}
				printFormat(fname);
			}
		}
		
	}
	
	/**
	 * Tests format detection on a single file with detailed output.
	 * Requests content detection for eligible files even with a known non-BAM extension.
	 * Reports any difference between the detected format and the filename-based format.
	 * Reports format, compression, quality encoding, interleaving, and read length.
	 * @param fname File path to analyze
	 */
	public static void printFormat(String fname){
		FileFormat ffName=testInput(fname, FASTQ, null, false, false, false);
		FileFormat ffContent=testInput(fname, ffName.format(), null, false, true, true);
		FileFormat ff=ffContent;
//		assert(false) : ffName+"\n"+ffContent;
		if(ff==null){
			System.out.println("null");
		}else{
			int q=33;
			int len=-1;
			boolean i=false;
			if(ff.fastq()){
				byte qold=stream.FASTQ.ASCII_OFFSET;
				stream.FASTQ.ASCII_OFFSET=33;
				int[] qi=testInterleavedAndQuality(fname, false);
				q=qi[0];
				i=(qi[1]==INTERLEAVED);
				len=qi[2];
				stream.FASTQ.ASCII_OFFSET=qold;
				//TODO: Check barcode status here
			}else if(ff.fasta()){
				i=stream.FASTQ.testInterleavedFasta(fname, false);
			}
			if(ff.isSequence()){
//				String qs=(q==33 ? "sanger" : q==64 ? "illumina" : ""+q);
				String qs=(q==33 ? "ASCII-33" : q==64 ? "ASCII-64" : ""+q);
				System.out.print(qs+"\t"+ff.formatString()+"\t");
				System.out.print(ff.compressionString());
				if(ff.samOrBam()){
					System.out.print("\t"+ff.sortOrder());
				}else{
					System.out.print("\t"+(i ? "interleaved" : "single-ended"));
				}
				if(len>0){System.out.print("\t"+len+"bp");}
			}else{
				System.out.print(ff.formatString()+"\t");
				System.out.print(ff.compressionString());
			}
			if(ffName.format()!=ff.format()){
				System.out.print("\t"+FORMAT_ARRAY[ffName.format()]+
					"\t(File extension differs from contents)");
			}
			System.out.println();
		}
	}
	
	/*--------------------------------------------------------------*/
	/*----------------        Initialization        ----------------*/
	/*--------------------------------------------------------------*/

	/**
	 * Creates input metadata with FASTQ fallback and permission for ordinary prefix probing.
	 * A recognized override supplies format and non-RAW compression after inference.
	 *
	 * @param fname Input file path
	 * @param overrideExtension Optional extension interpreted as a format/non-RAW compression override
	 * @param allowSubprocess Requested permission, stored but not used by the derived subprocess policy
	 * @return FileFormat object or null if fname is null
	 */
	public static FileFormat testInput(String fname, String overrideExtension, boolean allowSubprocess){
		if(verbose){System.err.println("testInputA("+fname+", "+overrideExtension+", "+allowSubprocess+")");}
		return testInput(fname, FASTQ, overrideExtension, allowSubprocess, true);
	}
	
	/**
	 * Creates FileFormat array for a list of input files.
	 * Preserves list order and applies the same parameters to each name; null names yield null entries.
	 *
	 * @param fname List of file paths to process
	 * @param defaultFormat Format to use if detection fails
	 * @param overrideExtension Extension override for all files
	 * @param allowSubprocess Requested permission; derived subprocess policy is computed separately
	 * @param allowFileRead Whether to read file contents for detection
	 * @return Array of FileFormat objects
	 */
	public static FileFormat[] testInputList(List<String> fname, int defaultFormat, String overrideExtension, boolean allowSubprocess, boolean allowFileRead){
		if(verbose){System.err.println("testInputList("+fname+", "+defaultFormat+", "+overrideExtension+", "+allowSubprocess+", "+allowFileRead+")");}
		FileFormat[] ffa=new FileFormat[fname.size()];
		for(int i=0; i<fname.size(); i++){
			ffa[i]=testInput(fname.get(i), defaultFormat, overrideExtension, allowSubprocess, allowFileRead, false);
		}
		return ffa;
	}
	
	/**
	 * Creates FileFormat array for multiple input files.
	 * Convenience method for array-based file processing.
	 *
	 * @param fnames Array of file paths
	 * @param defaultFormat Format to use if detection fails
	 * @param overrideExtension Extension override for all files
	 * @param allowSubprocess Requested permission; derived subprocess policy is computed separately
	 * @param allowFileRead Whether to read file contents for detection
	 * @return Array of FileFormat objects
	 */
	public static FileFormat[] testInput(String fnames[], int defaultFormat, String overrideExtension, boolean allowSubprocess, boolean allowFileRead){
		FileFormat[] array=new FileFormat[fnames.length];
		for(int i=0; i<fnames.length; i++){
			array[i]=testInput(fnames[i], defaultFormat, overrideExtension, allowSubprocess, allowFileRead);
		}
		return array;
	}
	
	/**
	 * Creates input metadata with ordinary optional probing and forceFileRead=false.
	 * This overload does not force a content read based on the stream name.
	 *
	 * @param fname Input file path
	 * @param defaultFormat Format to use if detection fails
	 * @param overrideExtension Extension override
	 * @param allowSubprocess Requested permission; derived subprocess policy is computed separately
	 * @param allowFileRead Whether to read file contents for detection
	 * @return FileFormat object or null if fname is null
	 */
	public static FileFormat testInput(String fname, int defaultFormat, String overrideExtension, boolean allowSubprocess, boolean allowFileRead){
		if(verbose){System.err.println("testInputB("+fname+", "+defaultFormat+", "+overrideExtension+", "+allowSubprocess+", "+allowFileRead+")");}
		return testInput(fname, defaultFormat, overrideExtension, allowSubprocess, allowFileRead, false/*allowFileRead && !isStdin(fname)*/);
	}
	
	/** Resolves an extension override, then constructs input metadata.
	 * RAW inferred from the override does not replace the name's compression.
	 * @param fname Input name, or null to return null
	 * @param defaultFormat Fallback when inference and override do not supply a format
	 * @param overrideExtension Optional format/non-RAW compression extension
	 * @param allowSubprocess Requested permission; derived policy is computed separately
	 * @param allowFileRead Permission to probe an existing non-directory file
	 * @param forceFileRead Requests probing despite a known non-BAM extension; requires allowFileRead
	 * @return Constructed metadata, or null for a null name */
	public static FileFormat testInput(String fname, int defaultFormat, String overrideExtension, boolean allowSubprocess, boolean allowFileRead, boolean forceFileRead){
		if(verbose){System.err.println("testInputC("+fname+", "+defaultFormat+", "+overrideExtension+", "+allowSubprocess+", "+allowFileRead+", "+forceFileRead+")");}
		if(fname==null){return null;}
		int overrideFormat=0;
		int overrideCompression=0;
		if(overrideExtension!=null && overrideExtension.length()>0){
			int[] a=testFormat(overrideExtension, false, false);
			if(a!=null){
				overrideFormat=a[0];
				if(a[1]!=RAW){overrideCompression=a[1];}
			}
		}
		return testInput(fname, defaultFormat, overrideFormat, overrideCompression, allowSubprocess, allowFileRead, forceFileRead);
	}
	
	/**
	 * Create an input FileFormat object for this filename.
	 * Overrides replace positive format/compression codes after inference; they do not prevent probing.
	 * @param fname Filename (path).
	 * @param defaultFormat Use this format if the name is unclear and the format is not autodetected.
	 * @param overrideFormat Positive replacement format code, or zero to retain inference/fallback
	 * @param overrideCompression Positive replacement compression code, or zero to retain inference
	 * @param allowSubprocess Requested permission, not honored by the separately derived subprocess policy
	 * @param allowFileRead Permission to read the file while constructing this FileFormat, for the purpose of format detection.
	 * @param forceFileRead Request probing despite a known non-BAM extension; requires allowFileRead
	 * @return A FileFormat, or null if the filename is null.
	 */
	public static FileFormat testInput(String fname, int defaultFormat, int overrideFormat,
			int overrideCompression, boolean allowSubprocess, boolean allowFileRead, boolean forceFileRead){
		if(verbose){System.err.println("testInputD("+fname+", "+defaultFormat+", "+overrideFormat+", "+overrideCompression+", "+allowSubprocess+", "+allowFileRead+", "+forceFileRead+")");}
		if(fname==null){return null;}
		return new FileFormat(fname, READ, defaultFormat, overrideFormat, overrideCompression, allowSubprocess, allowFileRead, forceFileRead, false, false, false, true);
	}
	
	/**
	 * Create an output FileFormat object for this filename.
	 * Does not read content or create output. A recognized override replaces format and
	 * non-RAW compression after filename inference; specifying append disables overwrite.
	 * @param fname Filename (path).
	 * @param defaultFormat Use this format if the name is unclear.
	 * @param overrideExtension Optional format/non-RAW compression override
	 * @param allowSubprocess Requested permission; derived subprocess policy is computed separately
	 * @param overwrite Permission to overwrite existing files.
	 * @param append Permission to append to existing files.
	 * @param ordered True if the input order should be maintained (for multithreaded read processing).
	 * @return A FileFormat, or null if the filename is null.
	 */
	public static FileFormat testOutput(String fname, int defaultFormat, String overrideExtension, boolean allowSubprocess, boolean overwrite, boolean append, boolean ordered){
		if(fname==null){return null;}
		int overrideFormat=0;
		int overrideCompression=0;
		if(overrideExtension!=null && overrideExtension.length()>0){
			int[] a=testFormat(overrideExtension, false, false);
			if(a!=null){
				overrideFormat=a[0];
				if(a[1]!=RAW){overrideCompression=a[1];}
			}
		}
		return testOutput(fname, defaultFormat, overrideFormat, overrideCompression, allowSubprocess, overwrite, append, ordered);
	}
	
	/**
	 * Creates output FileFormat with format and compression overrides.
	 * Does not open the output. Positive override codes replace filename inference;
	 * append takes precedence over overwrite. Call canWrite separately for its limited checks.
	 *
	 * @param fname Output filename or path
	 * @param defaultFormat Default format if detection fails
	 * @param overrideFormat Positive replacement format code, or zero for inference/fallback
	 * @param overrideCompression Positive replacement compression code, or zero for inference
	 * @param allowSubprocess Requested permission; derived subprocess policy is computed separately
	 * @param overwrite Permission to overwrite existing files
	 * @param append Permission to append to existing files
	 * @param ordered Whether to maintain input order
	 * @return FileFormat object or null if fname is null
	 */
	public static FileFormat testOutput(String fname, int defaultFormat, int overrideFormat, int overrideCompression, boolean allowSubprocess, boolean overwrite, boolean append, boolean ordered){
		if(fname==null){return null;}
		return new FileFormat(fname, WRITE, defaultFormat, overrideFormat, overrideCompression, allowSubprocess, false, false, overwrite, append, ordered, false);
	}
	
	/*--------------------------------------------------------------*/
	/*----------------          Constructor         ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Infers metadata, applies overrides, then captures effective settings.
	 * Trims the name and changes backslashes to slashes. Missing default format becomes
	 * FASTQ unless forceFileRead is set. Content probing is allowed only in READ mode;
	 * overrides are applied afterward, so inferred quality/barcode fields can describe
	 * the probe rather than the overridden format. Amino status still comes from the name.
	 * Assertions check basic construction invariants, not file validity or all code ranges.
	 *
	 * @param fname File name or path
	 * @param mode_ Read or write mode
	 * @param defaultFormat Default format if detection fails
	 * @param overrideFormat Force this format
	 * @param overrideCompression Force this compression
	 * @param allowSubprocess_ Requested permission, stored independently of derived subprocess policy
	 * @param allowFileRead Permission to read file contents
	 * @param forceFileRead Force reading file contents
	 * @param overwrite_ Permission to overwrite files
	 * @param append_ Permission to append to files
	 * @param ordered_ Maintain input ordering
	 * @param input_ Whether this is an input file
	 */
	private FileFormat(String fname, int mode_, int defaultFormat, int overrideFormat, int overrideCompression, boolean allowSubprocess_,
			boolean allowFileRead, boolean forceFileRead, boolean overwrite_, boolean append_, boolean ordered_, boolean input_){
//			, boolean interleaved_, long maxReads_){
		
		if(verbose){
//			new Exception().printStackTrace(System.err);
			System.err.println("FileFormat(fname="+fname+", mode="+mode_+", dFormat="+defaultFormat+", oFormat="+overrideFormat+", oCompression="+overrideCompression+
					", allowSub="+allowSubprocess_+", allowRead="+allowFileRead+", forceFileRead="+forceFileRead+
					", ow="+overwrite_+", append="+append_+", ordered="+ordered_+")");
		}
		assert(!forceFileRead || allowFileRead);
		
//		assert(!overwrite_ || !append_) : "Both overwrite and append may not be set to true.";
		if(overwrite_ && append_){overwrite_=false;}
		
		assert(fname!=null);
		fname=fname.trim().replace('\\', '/');
		assert(fname.trim().length()>0) : fname;
		
		if(defaultFormat<1 && !forceFileRead){defaultFormat=FQ;}
		allowFileRead&=(mode_==READ);
		int[] a=testFormat(fname, allowFileRead, forceFileRead);
		
		if(verbose){System.err.println(Arrays.toString(a));}
		
		if(a[0]==UNKNOWN && overrideFormat<1){
			a[0]=defaultFormat;
			if(defaultFormat!=TEXT && PRINT_WARNING && a[2]!=DEVNULL){
				System.err.println("Unspecified format for "+(mode_==READ ? "input" : "output")+
						" "+(fname==null ? "stream" : fname)+"; defaulting to "+FORMAT_ARRAY[a[0]]+".");
			}
		}
		if(PRINT_WARNING && mode_==READ && fname!=null && fname.startsWith("/dev/fd/") && !warnedDevFd){
			warnedDevFd=true;
			System.err.println("NOTE: Input "+fname+" appears to be a process substitution; "
					+"these may not work reliably. Consider piping through stdin instead.");
		}
		if(verbose){System.err.println(Arrays.toString(a));}

		if(overrideFormat>0){a[0]=overrideFormat;}
		if(overrideCompression>0){a[1]=overrideCompression;}
		
		if(verbose){System.err.println(Arrays.toString(a));}

		
//		{format, compression, type, interleaved, quality, length}
		name=fname;
		simpleName=new File(name).getName();
		format=a[0];
		compression=a[1];
		type=a[2];
		interleaving=a[3];
		asciiOffset=a[4];
		length=a[5];
		numBarcodes=a[6];
		barcodeDelimiter=a[7];
		barcodeLength1=a[8];
		barcodeLength2=a[9];
		mode=mode_;
		input=input_;
//		assert(!allowFileRead || barcodeDelimiter>=0) : barcodeDelimiter;
		
		overwrite=overwrite_;
		append=append_;
		allowSubprocess=allowSubprocess_;
		ordered=ordered_;
		amino=isAminoExt(rawExtension());
		subprocess=shouldUseSubprocess();
		
//		interleaved=interleaved_;
//		maxReads=write() ? -1 : maxReads_;

		assert(forceFileRead || !unknownFormat()) : "Unknown file format for "+fname+"\n"+
			mode_+", "+defaultFormat+", "+overrideFormat+", "+overrideCompression+", "+allowSubprocess_+", "+allowFileRead+", "+overwrite_;
		assert(!unknownCompression()) : "Unknown compression for "+fname+"\n"+
			mode_+", "+defaultFormat+", "+overrideFormat+", "+overrideCompression+", "+allowSubprocess_+", "+allowFileRead+", "+overwrite_;
		assert(!unknownType()) : "Unknown stream type for "+fname+"\n"+
			mode_+", "+defaultFormat+", "+overrideFormat+", "+overrideCompression+", "+allowSubprocess_+", "+allowFileRead+", "+overwrite_;
		assert(!unknownMode()) : "Unknown I/O mode for "+fname+"\n"+
			mode_+", "+defaultFormat+", "+overrideFormat+", "+overrideCompression+", "+allowSubprocess_+", "+allowFileRead+", "+overwrite_;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Methods           ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Describes stored fields without opening the file or querying its cached magic number. */
	@Override
	public String toString(){
		StringBuilder sb=new StringBuilder();
		sb.append(name).append(',');
		sb.append(format+"("+formatString()+")").append(',');
		sb.append(compression+"("+COMPRESSION_ARRAY[compression]+")").append(',');
		sb.append(type+"("+TYPE_ARRAY[type]+")").append(',');
		sb.append(interleaving+"("+INTERLEAVING_ARRAY[interleaving]+")").append(',');
//		sb.append("ascii"+asciiOffset).append(',');
		sb.append(mode+"("+MODE_ARRAY[mode]+")").append(',');
		sb.append("ow="+(overwrite ? "t" : "f")).append(',');
		sb.append("app="+(append ? "t" : "f")).append(',');
		sb.append("sub="+(subprocess ? "t" : "f")).append(',');
		sb.append("ordered="+(ordered ? "t" : "f"));
		return sb.toString();
	}
	
	/**
	 * Converts format detection vector to readable string.
	 * Used for debugging format detection results.
	 * @param vector Format detection array with format, compression, type, etc.
	 * @return Formatted string representation of the vector
	 */
	public static String toString(int[] vector){
		/* {format, compression, type, interleaved, 
		 * quality, length, numBarcodes, barcodeDelimiter} */
		
		int format=vector[0], compression=vector[1], type=vector[2], interleaving=vector[3];
		int quality=vector[4], length=vector[5], codes=vector[6], delimiter=vector[7];
		StringBuilder sb=new StringBuilder();
		sb.append(format+"("+FORMAT_ARRAY[format]+")").append(',');
		sb.append(compression+"("+COMPRESSION_ARRAY[compression]+")").append(',');
		sb.append(type+"("+TYPE_ARRAY[type]+")").append(',');
		sb.append(interleaving+"("+INTERLEAVING_ARRAY[interleaving]+")").append(',');

		sb.append("ASCII-"+quality).append(',');
		sb.append("length "+length).append(',');
		sb.append("barcodes "+codes).append(',');
		sb.append("delimiter "+(delimiter>0 ? Character.toString((char)delimiter) : Integer.toString(delimiter)));
		
		
		return sb.toString();
	}
	
	
	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Infers a ten-field metadata vector from name and an optional prefix probe.
	 * Fields are format, compression, stream type, interleaving, quality offset, length,
	 * barcode count, delimiter and two barcode lengths. Unknown format/interleaving use
	 * UNKNOWN; unavailable quality/length/barcode fields initially use -1. A null/empty
	 * name yields unknown STDIO metadata. Exact /dev/null and the devnull basename alias
	 * identify the null sink; stdin/stdout aliases are recognized from the lowercase basename.
	 * Probing requires allowFileRead and an existing non-directory FILE. It is considered
	 * for unknown formats, forced non-BAM detection and optional FASTA/FASTQ interleaving.
	 * Caught probe Exceptions are printed and inference continues; Errors are not caught.
	 * This is heuristic identification, not content validation or a guarantee that a read occurred.
	 * @param fname Name to inspect; content probing uses this original name
	 * @param allowFileRead Permission for the prefix probe
	 * @param forceFileRead Requests probing despite a known non-BAM format; does not override allowFileRead
	 * @return Newly allocated ten-field vector; defaults and explicit overrides are applied by factories */
	public static final int[] testFormat(String fname, boolean allowFileRead, boolean forceFileRead){
		if(verbose){System.err.println("testFormat("+fname+", "+allowFileRead+", "+forceFileRead+")");}
		final int[] r=new int[]{UNKNOWN, RAW, FILE, UNKNOWN, -1, -1, -1, -1, -1, -1};
		if(fname==null || fname.length()<1){
			r[2]=STDIO;
			return r;
		}
		String slc=fname.trim().toLowerCase();
		final boolean nullDevice="/dev/null".equals(slc);//FIO-041: retain the full path before stripping directories.
		if(slc.indexOf('/')>=0){slc=slc.substring(slc.lastIndexOf('/')+1);}
		String comp=ReadWrite.compressionType(slc);
		String ext=ReadWrite.rawExtension(slc);
		
		if(ext==null){}
		else if(ext.equals("fq") || ext.equals("fastq") || (comp!=null && comp.equals("fqz"))){r[0]=FASTQ;}
		else if(isFastaExt(ext)){r[0]=FASTA;}
		else if(ext.equals("bread")){r[0]=BREAD;}
		else if(ext.equals("sam")){r[0]=SAM;}
		else if(ext.equals("csfasta")){r[0]=CSFASTA;}
		else if(ext.equals("qual")){r[0]=QUAL;}
		else if(ext.equals("bam")){r[0]=BAM;}
		else if(ext.equals("sites") || ext.equals("sitesonly")){r[0]=SITES;}
		else if(ext.equals("info") || ext.equals("attachment")){r[0]=ATTACHMENT;}
		else if(ext.equals("scarf")){r[0]=SCARF;}
		else if(ext.equals("phylip")){r[0]=PHYLIP;}
		else if(ext.equals("header") || ext.equals("headers")){r[0]=HEADER;}
		else if(ext.equals("int1d")){r[0]=INT1D;}
		else if(ext.equals("long1d")){r[0]=LONG1D;}
		else if(ext.equals("bitset")){r[0]=BITSET;}
		else if(ext.equals("sketch")){r[0]=SKETCH;}
		else if(ext.equals("oneline") || ext.equals("flat")){r[0]=ONELINE;}
		else if(ext.equals("fastr") || ext.equals("fr")){r[0]=FASTR;}
		else if(ext.equals("vcf")){r[0]=VCF;}
		else if(ext.equals("var")){r[0]=VAR;}
		else if(ext.equals("gff") || ext.equals("gff3")){r[0]=GFF;}
		else if(ext.equals("bed")){r[0]=BED;}
		else if(ext.equals("pgm") || ext.equals("pkm")){r[0]=PGM;}
		else if(ext.equals("embl")){r[0]=EMBL;}
		else if(ext.equals("gbk")){r[0]=GBK;}
		else if(ext.equals("gbff")){r[0]=GBFF;}
		else if(ext.equals("alm")){r[0]=ALM;}
		else if(ext.equals("bbnet")){r[0]=BBNET;}
		else if(ext.equals("bbnets")){r[0]=BBNETS;}
		else if(ext.equals("bbvec") || ext.equals("vec")){r[0]=BBVEC;}
		else if(ext.equals("clade") || ext.equals("spectra")){r[0]=CLADE;}
		else if(ext.equals("png")){r[0]=PNG;}
		else if(ext.equals("bai")){r[0]=BAI;}
		else if(ext.equals("sai")){r[0]=SAI;}
		else if(ext.equals("gfa")){r[0]=GFA;}
		else if(ext.equals("fastg")){r[0]=FASTG;}
		
		if(comp!=null){
			r[1]=Tools.find(comp, COMPRESSION_ARRAY);
			assert(r[1]>0) : "Unhandled compression type: "+comp;
		}
		
//		if(r[1]==GZIP && allowFileRead){
//			//Check magic number, perhaps
//		}
		
		if(slc.length()>2 && slc.charAt(0)=='s' && slc.charAt(1)=='t'){
			if(slc.equals("stdin") || slc.startsWith("stdin.") || slc.equals("standardin")){r[2]=STDIO;}
			else if(slc.equals("stdout") || slc.startsWith("stdout.") || slc.equals("standardout")){r[2]=STDIO;}
		}else if(nullDevice || "devnull".equalsIgnoreCase(slc)){
			r[2]=DEVNULL;
		}

		if(verbose){System.err.println("Before reading: \t"+toString(r)+
				", "+forceFileRead+", "+(r[0]!=BAM));
			System.err.println((r[0]==UNKNOWN)+","+(r[0]!=BAM && forceFileRead)+","+ 
				(r[0]==FASTQ || r[0]==FASTA)+","+(r[3]==UNKNOWN)+","+allowFileRead+","
					+(!stream.FASTQ.FORCE_INTERLEAVED)
				+","+stream.FASTQ.TEST_INTERLEAVED);//false,false,true,true,true,true,false
		}
		if(r[0]==UNKNOWN || (r[0]!=BAM && forceFileRead) || 
				((r[0]==FASTQ || r[0]==FASTA) && r[3]==UNKNOWN && allowFileRead 
				&& !stream.FASTQ.FORCE_INTERLEAVED && stream.FASTQ.TEST_INTERLEAVED)){
			
			File f=(allowFileRead && r[2]==FILE ? new File(fname) : null);
			if(f!=null && f.exists() && !f.isDirectory()){
//				//a: {quality, interleaved, length, format}
//				//r: {format, compression, type, interleaved, quality, length}
				try{
					int[] a=testInterleavedAndQuality(fname, false);
					if(a!=null){
						final int aq=a[0], ai=a[1], al=a[2], af=a[3], abc=a[4], abd=a[5];
						if(af!=UNKNOWN){//Fixes overwriting known data
							if(aq>-1){r[4]=aq;}
							if(ai!=UNKNOWN){r[3]=ai;}
							if(r[0]==UNKNOWN || (af!=TEXT && af!=BREAD)){r[0]=af;}
							if(al>1 && r[5]==-1){r[5]=al;}
							r[6]=abc;
							r[7]=abd;
							r[8]=a[6];
							r[9]=a[7];
						}
					}
				}catch(Exception e){
					// TODO Auto-generated catch block
					e.printStackTrace();
				}
				
				if(verbose){System.err.println("After reading:   \t"+toString(r)+
						", "+forceFileRead+", "+(r[0]!=BAM));}
			}else if(r[0]==UNKNOWN){
				if(fname.equals("sequential")){r[0]=SEQUENTIAL;}
				else if(fname.equals("random")){r[0]=RANDOM;}
				else if(fname.equals("sitesonly")){r[0]=SITES;}
			}
		}
//		new Exception().printStackTrace();
		if(r[0]==FASTQ || r[0]==FASTA){
			if(r[3]==UNKNOWN){
				if(stream.FASTQ.FORCE_INTERLEAVED){r[3]=2;}
				else{r[3]=1;}
			}else if(r[0]==FASTQ && stream.FASTQ.FORCE_INTERLEAVED){
				r[3]=2;
			}else if(!stream.FASTQ.FORCE_INTERLEAVED && !stream.FASTQ.TEST_INTERLEAVED){
				r[3]=1;
			}
		}
//		assert(false) : Arrays.toString(r);
		
		if(r[2]==STDIO && allowFileRead){
			File f=new File(fname);
			if(f.exists() && !f.isDirectory()){r[2]=FILE;}
		}
		if(verbose){System.err.println("testFormat return:\t"+toString(r)+", "+forceFileRead+", "+(r[0]!=BAM)+", "+r[4]);}
		return r;
	}
	
	/** Tests no-read name inference for GFF, including gff3; null returns false. */
	public static boolean hasGffExtension(String fname){
		int[] r=testFormat(fname, false, false);
		return r[0]==GFF;
	}
	
	/** Tests no-read name inference for VCF; null returns false. */
	public static boolean hasVcfExtension(String fname){
		int[] r=testFormat(fname, false, false);
		return r[0]==VCF;
	}
	
	/** Tests no-read name inference for recognized FASTA extensions; null returns false. */
	public static boolean hasFastaExtension(String fname){
		int[] r=testFormat(fname, false, false);
		return r[0]==FA;
	}
	
	/** Tests no-read name inference for FASTQ, including fqz compression; null returns false. */
	public static boolean hasFastqExtension(String fname){
		int[] r=testFormat(fname, false, false);
		return r[0]==FQ;
	}
	
	/** Tests no-read name inference for FASTA or FASTQ; null returns false. */
	public static boolean hasFastaOrFastqExtension(String fname){
		int[] r=testFormat(fname, false, false);
		return r[0]==FQ || r[0]==FA;
	}
	
	/** Tests no-read name inference for GFA; null returns false. */
	public static boolean hasGfaExtension(String fname){
		int[] r=testFormat(fname, false, false);
		return r[0]==GFA;
	}
	
	/** Tests the extracted extension for txt, tsv or csv; differs from isTextExt. */
	public static boolean hasTextExtension(String fname){
		String ext=ReadWrite.rawExtension(fname);
		return ("txt".equals(ext) || "tsv".equals(ext) || "csv".equals(ext));
	}
	
	/** Tests no-read name inference for SAM/BAM; null returns false. */
	public static boolean hasSamOrBamExtension(String fname){
		if(fname==null){return false;}
		int[] r=testFormat(fname, false, false);
		return r[0]==SAM || r[0]==BAM;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------        Content Probing       ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Probes the bounded text prefix returned by getFirstOctet.
	 * @param fname File to read; null and recognized stdin names produce unknown metadata
	 * @param forceFastq Runs FASTQ quality/interleaving analysis even for a different inferred format
	 * @return {quality, interleaved, length, format, numBarcodes, barcodeDelimiter,
	 * bcLen1, bcLen2}
	 */
	public static int[] testInterleavedAndQuality(String fname, boolean forceFastq){
		final ArrayList<String> oct=getFirstOctet(fname);
		return testInterleavedAndQuality(oct, fname, forceFastq);
	}
	
	/**
	 * Returns up to eight decoded text lines for format analysis.
	 * Skips null, stdin and stdin.* names; other standard-stream spellings are not skipped here.
	 * Uses the default charset and chooses subprocess permission from a bzip2 suffix.
	 * Stops requesting lines after eight; the buffered reader/decoder may still read ahead.
	 * Caught read IOExceptions are
	 * printed; collected lines are returned after finishReading, whose error flag is ignored.
	 * Probe processes are closed and unregistered only for the current bzip2 policy and
	 * the literal FQZ dispatch path selected by ReadWrite.
	 * Stream construction and unchecked failures can propagate; this is not a strict validator.
	 * @param fname File path to read
	 * @return Collected prefix, possibly empty/partial, or null for a skipped name
	 */
	public static ArrayList<String> getFirstOctet(String fname){
		if(fname==null){return null;}
		if(fname.equalsIgnoreCase("stdin") || fname.toLowerCase().startsWith("stdin.")){return null;}
		
		ArrayList<String> oct=new ArrayList<String>(8);
		final boolean subprocess=isBz2File(fname);
		final boolean killProcess=contentProbeStartsRegisteredProcess(fname);
		{
			InputStream is=ReadWrite.getInputStream(fname, false, subprocess);
			BufferedReader br=new BufferedReader(new InputStreamReader(is));
			try{
				int cntr=0;
				//FIO-044: test the logical-line limit before requesting another line.
				for(String s=null; cntr<8 && (s=br.readLine())!=null; cntr++){
					oct.add(s);
				}
			}catch(IOException e){
				// TODO Auto-generated catch block
				e.printStackTrace();
			}
			ReadWrite.finishReading(is, fname, killProcess, br);
		}
		return oct;
	}

	/** Mirrors content-probe decoder registrations that finishReading must collect. */
	private static boolean contentProbeStartsRegisteredProcess(final String fname){
		return isBz2File(fname) || (!ReadWrite.RAWMODE && fname.endsWith(".fqz"));
	}
	
	/**
	 * Infers metadata from supplied lines without opening the named file.
	 * Recognizes selected header prefixes and a partial SAM-record heuristic. Null/empty
	 * lists return unknown metadata. FASTQ analysis temporarily changes DETECT_QUALITY
	 * and the input/output offsets, restoring them only on normal completion; serialize
	 * callers that use this shared state. forceFastq does not replace the inferred format.
	 * @param oct Prefix lines; present entries must be non-null
	 * @param fname Name passed to the interleaving heuristic, not opened here
	 * @param forceFastq Request FASTQ analysis even when the inferred format differs
	 * @return Eight fields: quality offset, interleaving, length, format, barcode count,
	 * delimiter, first barcode length and second barcode length
	 */
	public static int[] testInterleavedAndQuality(final ArrayList<String> oct, String fname, boolean forceFastq){
		int len=-1, format=UNKNOWN;
		byte q=-1, i=UNKNOWN;
		int numBarcodes=0, barcodeDelimiter=0, bcLen1=-1, bcLen2=-1;
		if(oct==null || oct.size()<1){
			return new int[]{q, i, len, format, numBarcodes, barcodeDelimiter, bcLen1, bcLen2};
		}
		{
			String s1=oct.size()>0 ? oct.get(0) : "";
			String s2=oct.size()>1 ? oct.get(1) : "";
			String s3=oct.size()>2 ? oct.get(2) : "";
			int b1=(s1.length()>0 ? s1.charAt(0) : -1);
			int b2=(s2.length()>0 ? s2.charAt(0) : -1);
			int b3=(s3.length()>0 ? s3.charAt(0) : -1);
			
			//FIO-042: non-comment prefixes must be checked outside the '#' branch.
			if(b1=='>'){format=FA;}
			else if(b1=='@'){
				if(b3=='+'){format=FQ;}
				else if(b2<0 || b2=='@'){format=SAM;}
				else{format=UNKNOWN;} //probably a truncated fastq file?
			}else if(s1.startsWith("LOCUS ")){
				format=GBFF;
			}else if(s1.startsWith("H\tVN:Z:")){
				format=GFA;
			}else if(b1=='#'){
				if(s1.startsWith("#SZ:") || s1.startsWith("#SIZE:")){
					format=SKETCH;
					int x1=s1.indexOf(':');
					int x2=s1.indexOf('\t');
					if(x2>x1){
						try{
							len=Integer.parseInt(s1.substring(x1+1, x2));
						}catch(NumberFormatException e){}
					}
				}else if(s1.startsWith("#FASTR") || s1.startsWith("#FR")){
					format=FASTR;
					if(s1.endsWith("\tINT")){i=INTERLEAVED;}
					else{i=SINGLE;}
				}else if(s1.startsWith("##fileformat=VCF")){
					format=VCF;
				}else if(s1.startsWith("#fileformat\tVar_")){
					format=VAR;
				}else if(s1.startsWith("##gff-version")){
					format=GFF;
				}else if(s1.startsWith("#id\tnumericID\t")){
					format=BREAD;
				}else{format=TEXT;}
			}
//			else{format=BREAD;} //or possibly scarf
			
			if(format==UNKNOWN && looksLikeSamLine(s1)){format=SAM;}

			if(format!=FQ){len=-1;}
		}
		
		if(format==FQ || forceFastq){
			boolean oldDQ=stream.FASTQ.DETECT_QUALITY;
			byte oldQin=stream.FASTQ.ASCII_OFFSET;
			byte oldQout=stream.FASTQ.ASCII_OFFSET_OUT;
			stream.FASTQ.DETECT_QUALITY=true;
			q=stream.FASTQ.testQuality(oct);
			i=(byte)(stream.FASTQ.testInterleaved(oct, fname, false) ? INTERLEAVED : SINGLE);
			//		stream.FASTQ.DETECT_QUALITY=old;
			{
				String h=oct.size()>0 ? oct.get(0) : null;
				String a=oct.size()>1 ? oct.get(1) : null;
				String b=oct.size()>5 ? oct.get(5) : null;
				if(a!=null){len=Tools.max(a.length(), len);}
				if(b!=null){len=Tools.max(b.length(), len);}
				if(len<2){len=-1;}
				if(h!=null){
					String barcode=Read.headerToBarcode(h, false, null);
					if(barcode!=null && barcode.length()>0){
						numBarcodes=1;
						if(barcode.length()>2){
							barcodeDelimiter=barcodeDelimiter(barcode);
							numBarcodes=(countLetters(barcode))>0 ? (barcodeDelimiter>0 ? 2 : 1) : 0;
						}
						if(numBarcodes==1){
							bcLen1=barcode.length();
							bcLen2=0;
						}else{
							bcLen1=barcode.indexOf(barcodeDelimiter);
							bcLen2=barcode.length()-bcLen1-1;
						}
					}
				}
			}
			stream.FASTQ.DETECT_QUALITY=oldDQ;
			stream.FASTQ.ASCII_OFFSET=oldQin;
			stream.FASTQ.ASCII_OFFSET_OUT=oldQout;
		}
		
		int[] r=new int[]{q, i, len, format, numBarcodes, barcodeDelimiter, bcLen1, bcLen2};
		if(verbose){System.err.println(Arrays.toString(r));}
		return r;
	}

	/** Applies a partial headerless-SAM heuristic, not a full SAM validation.
	 * Requires at least eleven tab-separated terms and checks FLAG, POS, MAPQ and the CIGAR pattern.
	 * Numeric token lengths are capped at four, nine and three characters respectively;
	 * remaining fields and cross-field consistency are not checked.
	 * @param line Candidate record, or null
	 * @return True if these limited checks pass */
	public static boolean looksLikeSamLine(String line){
		if(line==null || line.isEmpty()){return false;}

		LineParserS1 lp=new LineParserS1('\t');
		lp.set(line);

		if(lp.terms()<11){return false;}

		if(lp.length(1)>4 || !Tools.isNumeric(lp.parseString(1))){return false;}
		long flag=lp.parseLong(1);
		if(flag<0 || flag>4095){return false;}

		if(lp.length(3)>9 || !Tools.isNumeric(lp.parseString(3))){return false;}
		long pos=lp.parseLong(3);
		if(pos<0 || pos>Integer.MAX_VALUE){return false;}

		if(lp.length(4)>3 || !Tools.isNumeric(lp.parseString(4))){return false;}
		long mapq=lp.parseLong(4);
		if(mapq<0 || mapq>255){return false;}

		if(lp.length(5)<1){return false;}
		String cigar=lp.parseString(5);
		if(!cigar.equals("*") && !cigar.matches("^(\\d+[MIDNSHPX=])+$")){return false;}

		return true;
	}

	/**
	 * Detects delimiter character in dual-barcode sequences.
	 * Returns the byte-cast sole non-letter when more than one letter is present.
	 * Does not require the delimiter to be internal or validate barcode alphabets.
	 * @param barcode Barcode sequence to analyze
	 * @return Delimiter character or 0 if no single delimiter found
	 */
	public static byte barcodeDelimiter(String barcode){
		if(barcode==null || barcode.length()<3){return 0;}
		int letters=0, nonletters=0;
		byte delimiter=0;
		for(int i=0; i<barcode.length(); i++){
			char c=barcode.charAt(i);
			if(Tools.isLetter(c)){
				letters++;
			}else{
				if(nonletters==0){delimiter=(byte)c;}
				nonletters++;
			}
		}
		if(nonletters==1 && letters>1){
			return delimiter;
		}
		return 0;//No delimiter or multiple delimiters
	}
	
	/**
	 * Counts letter characters in a string.
	 * Used for barcode analysis and delimiter detection.
	 * @param s String to analyze
	 * @return Number of letter characters found
	 */
	private static int countLetters(String s){
		int letters=0;
		for(int i=0; s!=null && i<s.length(); i++){
			char c=s.charAt(i);
			if(Tools.isLetter(c)){
				letters++;
			}
		}
		return letters;
	}
	
	/** Tests the fixed lowercase FASTA extension aliases; null returns false. */
	public static boolean isFastaExt(String ext){
		if(ext==null){return false;}
		return (ext.equals("fa") || ext.equals("fasta") || ext.equals("fas") || ext.equals("fna") || ext.equals("ffn")
			|| ext.equals("frn") || ext.equals("seq") || ext.equals("fsa") || ext.equals("faa") || ext.equals("prot")
			|| ext.equals("foosta"));
	}
	
	/** Tests lowercase txt, text, cov or tsv; csv is not in this alias set. */
	public static boolean isTextExt(String ext){
		if(ext==null){return false;}
		return (ext.equals("txt") || ext.equals("text") || ext.equals("cov") || ext.equals("tsv"));
	}
	
	/** Applies isFastaExt to the extracted raw extension; null returns false. */
	public static boolean isFastaFile(String fname){
		if(fname==null){return false;}
		String ext=ReadWrite.rawExtension(fname);
		return isFastaExt(ext);
	}
	
	/** Applies isTextExt to the extracted raw extension without reading contents. */
	public static boolean isTextFile(String fname){
		if(fname==null){return false;}
		String ext=ReadWrite.rawExtension(fname);
		return isTextExt(ext);
	}
	
	/** Tests the name-derived raw extension code, without content probing or overrides. */
	public static boolean isSequence(String fname){
		if(fname==null){return false;}
		int code=rawExtensionCode(fname);
		return isSequence(code);
	}
	
	/** Tests the current sequence-code set; GBK is included but GBFF is not. */
	public static boolean isSequence(int code){
		return code==FASTA || code==FASTQ || code==FASTR || code==BREAD || code==SAM || code==BAM
			|| code==CSFASTA || code==SCARF || code==HEADER || code==ONELINE || code==GBK || code==EMBL
			|| code==GFA || code==FASTG;
	}
	
	/** Tests the extracted extension for a gene-model format; null returns false. */
	public static boolean isPgmFile(String fname){
		if(fname==null){return false;}
		String ext=ReadWrite.rawExtension(fname);
		return isPgmExt(ext);
	}
	
	/** Tests lowercase faa/prot; does not inspect sequence content. */
	public static boolean isAminoExt(String ext){
		if(ext==null){return false;}
		return ext.equals("faa") || ext.equals("prot"); //TODO: Investigate whether other extensions imply AA.
	}
	
	/** Tests stdin/standardin before the first dot, ignoring case; no trimming or filesystem lookup. */
	public static boolean isStdin(String s){
		if(s==null){return false;}
//		if(new File(s).exists()){return false;}
		int idx=s.indexOf('.');
		if(idx>=0){s=s.substring(0, idx);}
		return s.equalsIgnoreCase("stdin") || s.equalsIgnoreCase("standardin");
	}
	/** Tests stdout/standardout before the first dot, ignoring case; no filesystem lookup. */
	public static boolean isStdout(String s){
		if(s==null){return false;}
//		if(new File(s).exists()){return false;}
		int idx=s.indexOf('.');
		if(idx>=0){s=s.substring(0, idx);}
		return s.equalsIgnoreCase("stdout") || s.equalsIgnoreCase("standardout");
	}
	/** Tests stderr/standarderror before the first dot, ignoring case; no filesystem lookup. */
	public static boolean isStderr(String s){
		if(s==null){return false;}
//		if(new File(s).exists()){return false;}
		int idx=s.indexOf('.');
		if(idx>=0){s=s.substring(0, idx);}
		return s.equalsIgnoreCase("stderr") || s.equalsIgnoreCase("standarderror");
	}
	/** Tests standard input/output/error aliases before the first dot, ignoring case; null is false. */
	public static boolean isStdio(String s){
		if(s==null){return false;}
//		if(new File(s).exists()){return false;}
		int idx=s.indexOf('.');
		if(idx>=0){s=s.substring(0, idx);}
		return s.equalsIgnoreCase("stdin") || s.equalsIgnoreCase("standardin") ||
				s.equalsIgnoreCase("stdout") || s.equalsIgnoreCase("standardout") ||
				s.equalsIgnoreCase("stderr") || s.equalsIgnoreCase("standarderror");
	}
	
//	public static boolean isStdio(String s){
//		if(s==null){return false;}
//		if(new File(s).exists()){return false;}
//		if(s.contains(".")){s=s.substring(0, s.indexOf('.'));
//		}
//		return (s.equalsIgnoreCase("stdin") || s.equalsIgnoreCase("stdout") || s.equalsIgnoreCase("stderr"));
//	}
	
	/** Tests fq/fastq ignoring case; null returns false. */
	public static boolean isFastqExt(String ext){
		if(ext==null){return false;}
		return (ext.equalsIgnoreCase("fq") || ext.equalsIgnoreCase("fastq"));
	}
	
	/** Tests gfa ignoring case; null returns false. */
	public static boolean isGfaExt(String ext){
		if(ext==null){return false;}
		return (ext.equalsIgnoreCase("gfa"));
	}
	
	/** Tests pgm/pkm ignoring case; null returns false. */
	public static boolean isPgmExt(String ext){
		if(ext==null){return false;}
		return (ext.equalsIgnoreCase("pgm") || ext.equalsIgnoreCase("pkm"));
	}
	
	/** Tests the extracted raw extension for fq/fastq; null returns false. */
	public static boolean isFastqFile(String fname){
		if(fname==null){return false;}
		String ext=ReadWrite.rawExtension(fname);
		return isFastqExt(ext);
	}
	
	/** Tests sam/bam ignoring case; null returns false. */
	public static boolean isSamOrBamExt(String ext){
		if(ext==null){return false;}
		return (ext.equalsIgnoreCase("sam") || ext.equalsIgnoreCase("bam"));
	}
	
	/** Tests bai ignoring case; null returns false. */
	public static boolean isBaiExt(String ext){
		if(ext==null){return false;}
		return (ext.equalsIgnoreCase("bai"));
	}
	
	/** Tests gff ignoring case; unlike hasGffExtension, does not accept gff3. */
	public static boolean isGffExt(String ext){
		if(ext==null){return false;}
		return (ext.equalsIgnoreCase("gff"));
	}
	
	/** Tests the extracted raw extension for SAM/BAM; null returns false. */
	public static boolean isSamOrBamFile(String fname){
		if(fname==null){return false;}
		String ext=ReadWrite.rawExtension(fname);
		return isSamOrBamExt(ext);
	}
	
	/** Tests bam ignoring case; null returns false. */
	public static boolean isBamExt(String ext){
		if(ext==null){return false;}
		return ext.equalsIgnoreCase("bam");
	}
	
	/** Tests vcf ignoring case; null returns false. */
	public static boolean isVcfExt(String ext){
		if(ext==null){return false;}
		return ext.equalsIgnoreCase("vcf");
	}
	
	/** Tests bz2/bzip2 ignoring case; null returns false. */
	public static boolean isBz2Ext(String ext){
		if(ext==null){return false;}
		return ext.equalsIgnoreCase("bz2") || ext.equalsIgnoreCase("bzip2");
	}
	
	/** Tests the name for a bz2/bzip2 suffix, ignoring case; null returns false. */
	public static boolean isBz2File(String fname){
		if(fname==null){return false;}
		fname=fname.toLowerCase();
		return fname.endsWith(".bz2") || fname.endsWith(".bzip2");
	}
	
	/** Tests the extracted raw extension for BAM; null returns false. */
	public static boolean isBamFile(String fname){
		if(fname==null){return false;}
		String ext=ReadWrite.rawExtension(fname);
		return isBamExt(ext);
	}
	
	/** Tests the extracted raw extension for BAI; null returns false. */
	public static boolean isBaiFile(String fname){
		if(fname==null){return false;}
		String ext=ReadWrite.rawExtension(fname);
		return isBaiExt(ext);
	}
	
	/** Tests the extracted raw extension for VCF; null returns false. */
	public static boolean isVcfFile(String fname){
		if(fname==null){return false;}
		String ext=ReadWrite.rawExtension(fname);
		return isVcfExt(ext);
	}
	
	/** Tests the extracted raw extension for GFA; null returns false. */
	public static boolean isGfaFile(String fname){
		if(fname==null){return false;}
		String ext=ReadWrite.rawExtension(fname);
		return isGfaExt(ext);
	}
	
	/** Delegates name-based compression detection to ReadWrite; does not inspect contents. */
	public static boolean isCompressedFile(String fname){
		return ReadWrite.isCompressed(fname);
	}

	/** Attempts to delete an existing path; ignores File.delete's result and does not check stream type. */
	public void deleteIfPresent(){
		File f=new File(name);
		if(f.exists()){f.delete();}
	}

	/** Returns the detected delimiter, 0 for none, or -1 if metadata was not obtained. */
	public int barcodeDelimiter(){return barcodeDelimiter;}
	/** Returns the detected barcode count (0, 1 or 2), or -1 if not obtained. */
	public int barcodesPerRead(){return numBarcodes;}
	/**
	 * Returns length of specified barcode.
	 * @param barcodeNum Barcode number (1 or 2)
	 * @return Stored length, possibly -1 when unknown, or 0 for an invalid barcodeNum
	 */
	public int barcodeLength(int barcodeNum){
		return barcodeNum==1 ? barcodeLength1 : barcodeNum==2 ? barcodeLength2 : 0;
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Getters           ----------------*/
	/*--------------------------------------------------------------*/
	
	/**
	 * Tests if raw file extension matches specified extension.
	 * @param ext Extension to compare against
	 * @return true if extensions match, false otherwise
	 */
	public boolean extensionEquals(String ext){
		String s=ReadWrite.rawExtension(name);
		if(s==ext){return true;}
		if(s==null || ext==null){return false;}
		return ext.equals(s);
	}
	
	/** Returns the raw file extension without compression suffix */
	public String rawExtension(){
		return ReadWrite.rawExtension(name);
	}
	/** Returns the format code corresponding to the raw extension */
	public int rawExtensionCode(){
		return rawExtensionCode(name);
	}
	/** Delegates extraction of the raw extension to ReadWrite. */
	public static String rawExtension(String name){
		return ReadWrite.rawExtension(name);
	}
	/** Maps extracted extension/compression to a code; includes text aliases unlike testFormat. */
	public static int rawExtensionCode(String name){
		String ext=ReadWrite.rawExtension(name);
		String comp=ReadWrite.compressionType(name);
		return rawExtensionCode(ext, comp);
	}
	/**
	 * Converts extension and compression strings to format code.
	 * @param ext Raw file extension
	 * @param comp Compression type string
	 * @return Format constant corresponding to the extension
	 */
	private static int rawExtensionCode(String ext, String comp){
		if(ext==null){return UNKNOWN;}
		else if(ext.equals("fq") || ext.equals("fastq") || (comp!=null && comp.equals("fqz"))){return FASTQ;}
		else if(isFastaExt(ext)){return FASTA;}
		else if(ext.equals("bread")){return BREAD;}
		else if(ext.equals("sam")){return SAM;}
		else if(ext.equals("csfasta")){return CSFASTA;}
		else if(ext.equals("qual")){return QUAL;}
		else if(ext.equals("bam")){return BAM;}
		else if(ext.equals("sites") || ext.equals("sitesonly")){return SITES;}
		else if(ext.equals("info") || ext.equals("attachment")){return ATTACHMENT;}
		else if(ext.equals("scarf")){return SCARF;}
		else if(ext.equals("phylip")){return PHYLIP;}
		else if(ext.equals("header") || ext.equals("headers")){return HEADER;}
		else if(ext.equals("int1d")){return INT1D;}
		else if(ext.equals("long1d")){return LONG1D;}
		else if(ext.equals("bitset")){return BITSET;}
		else if(ext.equals("sketch")){return SKETCH;}
		else if(ext.equals("oneline") || ext.equals("flat")){return ONELINE;}
		else if(ext.equals("fastr") || ext.equals("fr")){return FASTR;}
		else if(ext.equals("vcf")){return VCF;}
		else if(ext.equals("var")){return VAR;}
		else if(ext.equals("gff") || ext.equals("gff3")){return GFF;}
		else if(ext.equals("bed")){return BED;}
		else if(ext.equals("pgm") || ext.equals("pkm")){return PGM;}
		else if(ext.equals("embl")){return EMBL;}
		else if(ext.equals("gbk")){return GBK;}
		else if(ext.equals("gbff")){return GBFF;}
		else if(ext.equals("alm")){return ALM;}//FIXED [fileIO/FileFormat#003]: twin of testFormat's ext map (L468) had 'alm' but this one didn't, so rawExtensionCode(".alm")=UNKNOWN diverged from testFormat=ALM, spuriously tripping Parser.validateStdio's "specify format" assert on stdout.alm/stdin.alm. The two maps must agree except the deliberate TXT case below.
		else if(ext.equals("bbnet")){return BBNET;}
		else if(ext.equals("bbnets")){return BBNETS;}
		else if(ext.equals("bbvec") || ext.equals("vec")){return BBVEC;}
		else if(ext.equals("clade") || ext.equals("spectra")){return CLADE;}
		else if(ext.equals("png")){return PNG;}
		else if(ext.equals("bai")){return BAI;}
		else if(ext.equals("sai")){return SAI;}
		else if(ext.equals("gfa")){return GFA;}
		else if(ext.equals("fastg")){return FASTG;}
		else if(ext.equals("txt") || ext.equals("text") || ext.equals("tsv") || ext.equals("csv")){return TXT;}
		return UNKNOWN;
	}

	/** Returns whether the effective format contains biological sequence data (FIO-043). */
	public boolean isSequence(){return isSequence(format);}
	/** Returns the trimmed name with backslashes normalized to slashes. */
	public final String name(){return name;}
	/** Returns the File.getName component captured at construction. */
	public final String simpleName(){return simpleName;}
	/** Returns the effective format after inference, fallback and overrides. */
	public final int format(){return format;}
	/** Returns the effective compression code; BAM may still have RAW here. */
	public final int compression(){return compression;}
	/** Returns the inferred FILE, STDIO or DEVNULL code. */
	public final int type(){return type;}
	/** Returns the construction-time READ or WRITE mode. */
	public final int mode(){return mode;}
	/** Returns the name-derived amino-extension flag, independently of format overrides. */
	public final boolean amino(){return amino;}
	/** Tests whether a name was stored; construction normally requires one. */
	public final boolean hasName(){return name!=null;}
	/** Returns the probed ASCII quality offset or -1 when unknown. */
	public final int asciiOffset(){return asciiOffset;}
	/** Returns the probed FASTQ length estimate or -1 when unknown. */
	public final int length(){return length;}
	
	/**
	 * Determines if file can be written based on permissions and flags.
	 * STDIO/null sinks return true. Otherwise an absent path returns true without checking
	 * parent permissions; an existing path needs canWrite plus overwrite or append.
	 * Does not reject directories or guarantee that opening the output will succeed.
	 * @return true if file can be written, false otherwise
	 */
	public final boolean canWrite(){
		assert(write());
		if(stdio() || devnull()){return true;}
		assert(hasName());
		File f=new File(name);
		if(!f.exists()){return true;}
		if(!f.canWrite()){return false;}
		return overwrite() || append();
	}
	
	/** Returns true for STDIO or delegates to File.canRead for the path.
	 * Does not reject directories or guarantee that a reader can be opened.
	 * @return Whether this limited readability check passes */
	public final boolean canRead(){
		assert(read());
		if(stdio()){return true;}
		assert(hasName());
		File f=new File(name);
		return f.canRead();
	}
	
	/** Checks format, compression, stream type and mode; ignores other unknown metadata. */
	public final boolean unknownField(){return unknownFormat() || unknownCompression() || unknownType() || unknownMode();}

	/** Tests for a nonpositive format code; does not check the upper enum bound. */
	public final boolean unknownFormat(){return format<=UNKNOWN;}
	public final boolean fasta(){return format==FASTA;}
	public final boolean fastq(){return format==FASTQ;}
	public final boolean fastr(){return format==FASTR;}
	public final boolean bread(){return format==BREAD;}
	public final boolean sam(){return format==SAM;}
	public final boolean samOrBam(){return format==SAM || format==BAM;}
	public final boolean samOrBamOrBai(){return format==SAM || format==BAM || format==BAI;}
	public final boolean csfasta(){return format==CSFASTA;}
	public final boolean qual(){return format==QUAL;}
	public final boolean sequential(){return format==SEQUENTIAL;}
	public final boolean random(){return format==RANDOM;}
	public final boolean sites(){return format==SITES;}
	public final boolean attachment(){return format==ATTACHMENT;}
	public final boolean header(){return format==HEADER;}
	public final boolean bam(){return format==BAM;}
	public final boolean scarf(){return format==SCARF;}
	public final boolean text(){return format==TEXT;}
	public final boolean int1d(){return format==INT1D;}
	public final boolean long1d(){return format==LONG1D;}
	public final boolean bitset(){return format==BITSET;}
	public final boolean sketch(){return format==SKETCH;}
	public final boolean oneline(){return format==ONELINE;}
	public final boolean var(){return format==VAR;}
	public final boolean vcf(){return format==VCF;}
	public final boolean gff(){return format==GFF;}
	public final boolean bed(){return format==BED;}
	public final boolean pgm(){return format==PGM;}
	public final boolean embl(){return format==EMBL;}
	public final boolean gbk(){return format==GBK;}
	public final boolean gbff(){return format==GBFF;}
	public final boolean alm(){return format==ALM;}
	public final boolean bbnet(){return format==BBNET;}
	public final boolean bbnets(){return format==BBNETS;}
	public final boolean bbvec(){return format==BBVEC;}
	public final boolean clade(){return format==CLADE;}
	public final boolean png(){return format==PNG;}
	public final boolean bai(){return format==BAI;}
	public final boolean gfa(){return format==GFA;}
	public final boolean fastg(){return format==FASTG;}
	
	/** Returns the caller-mutable shredded-input preference. */
	public final boolean preferShreds(){return preferShreds;}

	/** Tests for a nonpositive compression code; does not check the upper bound. */
	public final boolean unknownCompression(){return compression<=UNKNOWN;}
	public final boolean raw(){return compression==RAW;}
	public final boolean gzip(){return compression==GZIP;}
	public final boolean zstd(){return compression==ZSTD;}
	public final boolean zip(){return compression==ZIP;}
	public final boolean bz2(){return compression==BZ2;}
	public final boolean fqz(){return compression==FQZ;}
	public final boolean lz(){return compression==LZ;}
	public final boolean xz(){return compression==XZ;}
	public final boolean sevenz(){return compression==SEVENZ;}
	public final boolean dsrc(){return compression==DSRC;}
	/** Tests for non-RAW compression or BAM format, independently of contents. */
	public final boolean compressed(){return compression!=RAW || format==BAM;}

	/** Tests for a nonpositive stream-type code. */
	public final boolean unknownType(){return type<=UNKNOWN;}
	/** Tests whether the inferred stream type is FILE; no filesystem lookup. */
	public final boolean file(){return type==FILE;}
	/** Tests whether construction inferred STDIO. */
	public final boolean stdio(){return type==STDIO;}
	/** Tests for STDIO input rather than rechecking the name. */
	public final boolean stdin(){return type==STDIO && input;}
	/** Tests for STDIO output rather than rechecking the name. */
	public final boolean stdout(){return type==STDIO && !input;}
	/** Tests whether construction inferred the DEVNULL sink type. */
	public final boolean devnull(){return type==DEVNULL;}

	/** Tests for a nonpositive mode code. */
	public final boolean unknownMode(){return mode<=UNKNOWN;}
	/** Tests whether the construction mode is READ. */
	public final boolean read(){return mode==READ;}
	/** Tests whether the construction mode is WRITE. */
	public final boolean write(){return mode==WRITE;}

	/** Returns the stored overwrite flag; append=true clears it at construction. */
	public final boolean overwrite(){return overwrite;}
	/** Returns the stored append flag; format-specific support is not checked here. */
	public final boolean append(){return append;}
	/** Returns the derived subprocess policy, not the requested permission field. */
	public final boolean allowSubprocess(){return subprocess;}
	/** Returns the requested ordering flag; this metadata object does not enforce ordering. */
	public final boolean ordered(){return ordered;}

	/** Tests for stored INTERLEAVED status; UNKNOWN also returns false. */
	public boolean interleaved(){return interleaving==INTERLEAVED;}
	
	/**
	 * Applies a legacy size-based existence heuristic, not a readability check.
	 * Non-FILE metadata returns read(). FILE metadata requires length greater than ten;
	 * a missing gzip path bypasses the early absence check but still has zero length.
	 * Does not reject directories or inspect file contents.
	 * @return Result of the legacy stream/size heuristic
	 */
	public final boolean exists(){//TODO - check this for efficiency - .canRead, etc.
		if(!file()){return read();}
		File f=new File(name);
		if(!f.exists() && !gzip()){return false;}//TODO Why gzip special case?
		long size=f.length();
		return size>10;
	}
	
	/** Returns the format label, using unknown for out-of-range codes. */
	public String formatString(){
		int x=(format<0 || format>=FORMAT_ARRAY.length) ? UNKNOWN : format;//FIXED [fileIO/FileFormat#002]: was '>' (off-by-one; format==length would AIOOBE — unreachable today, defensive)
		return FORMAT_ARRAY[x];
	}
	
	/** Reports bgzip for BAM or a matching signature, otherwise the compression label; may open the named path. */
	public String compressionString(){
		if(bam() || bgzip()){return "bgzip";}
		int x=(compression<0 || compression>=COMPRESSION_ARRAY.length) ? UNKNOWN : compression;//FIXED [fileIO/FileFormat#002]: was '>' (off-by-one, defensive)
		return COMPRESSION_ARRAY[x];
	}
	
	/** Probes SAM/BAM headers through BamReader; returns null for other formats. May perform I/O. */
	public String sortOrder(){
		if(sam()){
			return BamReader.getSamSortOrder(name);
		}else if(bam()){
			return BamReader.getBamSortOrder(name);
		}
		return null;
	}
	
	/** Lazily reads/caches four raw bytes and compares with 529205252; not a full BGZF validation. */
	public boolean bgzip(){
		if(magicNumber==Long.MIN_VALUE){magicNumber=ReadWrite.getMagicNumber(name);}
		return magicNumber==529205252;
	}
	
	/** Derives policy from compression, direction and ReadWrite settings; ignores requested permission. */
	private boolean shouldUseSubprocess(){//Note:  allowSubprocess is not really used...
		if(!compressed()){return false;}
		else if(bz2()){return true;}
		
		final boolean bam=bam(), gzip=gzip();
		if(!bam && !gzip){return true;}//Some unknown format
		else if(mode==READ){
			if(gzip){return !ReadWrite.nativeBgzfIn();}
			else if(bam){return !ReadWrite.nativeBamIn();}
		}else{
			if(gzip){return !ReadWrite.nativeBgzfOut();
			}else if(bam){return !ReadWrite.nativeBamOut();}
		}
		throw new RuntimeException("Unexpected format: "+this);
	}
	
	/*--------------------------------------------------------------*/
	/*----------------            Fields            ----------------*/
	/*--------------------------------------------------------------*/

	/** Full file path or name */
	private final String name;
	/** File name without directory path */
	private final String simpleName;
	/** Format constant (FASTA, FASTQ, SAM, etc.) */
	private final int format;
	/**
	 * ASCII offset for FASTQ qualities, typically 33 for Sanger or 64 for legacy Illumina.
	 * A value of -1 means no offset was obtained.
	 */
	private final int asciiOffset;
	/** Compression type constant (RAW, GZIP, BZIP2, etc.) */
	private final int compression;
	/** Stream type constant (FILE, STDIO, DEVNULL) */
	private final int type;
	/** I/O mode constant (READ or WRITE) */
	private final int mode;
	/** Interleaving status (UNKNOWN, SINGLE or INTERLEAVED) */
	private final int interleaving;
	/** Probed FASTQ length estimate from up to two records, or -1 when unknown. */
	private final int length;
	/** True if this is an input file, false for output */
	private final boolean input;
	/** Whether the name has an amino extension, independently of format overrides. */
	private final boolean amino;
	/** Probed barcode count (0, 1 or 2), or -1 when not obtained. */
	private final int numBarcodes;
	/** Character separating dual barcodes */
	private final int barcodeDelimiter;
	/** Length of first barcode */
	private final int barcodeLength1;
	/** Length of second barcode */
	private final int barcodeLength2;

	/** Permission to overwrite existing files */
	private final boolean overwrite;
	/** Permission to append to existing files */
	private final boolean append;
	/** Requested subprocess permission; the current derived-policy method does not use it. */
	private final boolean allowSubprocess;
	/** Construction-time subprocess policy derived from format, direction and ReadWrite settings. */
	public final boolean subprocess;
	/** Whether to maintain input order in multithreaded processing */
	private final boolean ordered;
	
	/** Lazy four-byte signature cache; Long.MIN_VALUE means not yet probed. Not synchronized. */
	private long magicNumber=Long.MIN_VALUE;
//	private final int magicNumber;
	
	/** Preference for shredded input processing */
	public boolean preferShreds=false;
//	private final long maxReads;
	
	/*--------------------------------------------------------------*/
	/*----------------           Statics            ----------------*/
	/*--------------------------------------------------------------*/
	
	/** Enable verbose debug output for format detection */
	public static boolean verbose=false;
	/** Whether to print format detection warnings */
	public static boolean PRINT_WARNING=true;
	/** Shared, unsynchronized latch limiting the process-substitution warning. */
	private static boolean warnedDevFd=false;
	
	/*--------------------------------------------------------------*/
	/*----------------          Constants           ----------------*/
	/*--------------------------------------------------------------*/

	/** Constant for unknown/undetected values */
	public static final int UNKNOWN=0;
	
	/* Format */
	
	/** FASTA format constant */
	public static final int FA=1, FASTA=1;
	/** FASTQ format constant */
	public static final int FQ=2, FASTQ=2;
	public static final int BREAD=3;
	public static final int SAM=4;
	public static final int CSFASTA=5;
	public static final int QUAL=6;
	public static final int SEQUENTIAL=7;
	public static final int RANDOM=8;
	public static final int SITES=9;
	public static final int ATTACHMENT=10;
	public static final int BAM=11;
	public static final int SCARF=12;
	public static final int TEXT=13, TXT=13;
	public static final int PHYLIP=14;
	public static final int HEADER=15;
	public static final int INT1D=16;
	public static final int LONG1D=17;
	public static final int BITSET=18;
	public static final int SKETCH=19;
	public static final int ONELINE=20;
	public static final int FR=21, FASTR=21;
	public static final int VCF=22;
	public static final int VAR=23;
	public static final int GFF=24;
	public static final int BED=25;
	public static final int PGM=26, PKM=26;
	public static final int EMBL=27;
	public static final int GBK=28;
	public static final int GBFF=29;//TODO: this may be the same as GBK...
	//Alignment Model, from Consensus package
	public static final int ALM=30;
	public static final int BBNET=31;
	public static final int BBVEC=32;
	public static final int CLADE=33;
	public static final int PNG=34;
	public static final int BAI=35;
	public static final int SAI=36;
	public static final int GFA=37;
	public static final int FASTG=38;
	/** Multi-network container: #levels/#multioutput header followed by ##network/##bbnet blocks. */
	public static final int BBNETS=39;
	
	/** Array mapping format constants to string names.
	 * Indexed by the integer format code, so its order MUST match the format constants
	 * (UNKNOWN=0 .. BBNETS=39). Do not insert extension-aliases (e.g. "vec","spectra") as
	 * standalone slots — those are aliases of bbvec/clade, not codes, and would shift the
	 * alignment. [fileIO/FileFormat#001 FIXED 2026-06-15: removed the two stray aliases.] */
	public static final String[] FORMAT_ARRAY=new String[]{
		"unknown", "fasta", "fastq", "bread", "sam", "csfasta",
		"qual", "sequential", "random", "sites", "attachment",
		"bam", "scarf", "text", "phylip", "header", "int1d",
		"long1d", "bitset", "sketch", "oneline", "fastr",
		"vcf", "var", "gff", "bed", "pgm", "embl", "gbk", "gbff",
		"alm", "bbnet", "bbvec", "clade", "png",
		"bai", "sai", "gfa", "fastg", "bbnets"
	};
	
	/** List of recognized file extensions */
	public static final String[] EXTENSION_LIST=new String[]{
		"fq", "fastq", "fa", "fasta", "fas", "fna",
		"ffn", "frn", "seq", "fsa", "faa",
		"bread", "sam", "csfasta", "qual", "bam",
		"scarf", "phylip", "txt",
		"gz", "gzip", "bgzip", "bgz", "bz2", "zip", "xz", "dsrc", "header", "headers",
		"int1d", "long1d", "bitset", "sketch", "oneline", "flat", "fqz",
		"gff", "gff3", "var", "vcf", "bed", "pgm", "embl", "gbk", "gbff", "alm", 
		"bbnet", "bbnets", "bbvec", "vec", "clade", "spectra", "7z", "zst", "png",
		"bai", "sai", "gfa", "fastg", "foosta"
	};
	
	/* Compression */
	
	/** Uncompressed file constant */
	public static final int RAW=1;
	/** GZIP compression constant */
	public static final int GZ=2, GZIP=2;
	public static final int ZIP=3;
	public static final int BZ2=4;
	public static final int XZ=5;
	public static final int c4=6;
	public static final int SEVENZ=7;
	public static final int DSRC=8;
	public static final int FQZ=9;
	public static final int LZ=10;
	public static final int AC=11;
	public static final int ZSTD=12;
	
	/** Array mapping compression constants to string names */
	public static final String[] COMPRESSION_ARRAY=new String[]{
		"unknown", "raw", "gz", "zip", "bz2", "xz",
		"c4", "7z", "dsrc", "fqz", "lz", "ac", "zst"
	};
	
	/* Type */
	
	/** Regular file type constant */
	public static final int FILE=1;
	/** Standard I/O stream type constant */
	public static final int STDIO=2, STDIN=2, STDOUT=2;
	public static final int DEVNULL=3;
//	public static final int NULL=4;
	
	private static final String[] TYPE_ARRAY=new String[]{
		"unknown", "file", "stdio", "devnull"
	};
	
	/* Mode */
	
	/** Read mode constant */
	public static final int READ=1, WRITE=2;
	
	private static final String[] MODE_ARRAY=new String[]{
		"unknown", "read", "write"
	};
	
	/* Interleaving */
	
	/** Single-ended sequencing constant */
	public static final int SINGLE=1, INTERLEAVED=2;
	
	private static final String[] INTERLEAVING_ARRAY=new String[]{
		"unknown", "single-ended", "interleaved"
	};
	
}
