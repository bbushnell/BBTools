package test.jgi;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;

import barcode.BarcodeStats;
import fileIO.FileFormat;
import jgi.TestFormat;
import parse.Parse;

/**
 * Barcode-output cases for TestFormat directly or through FileFormat's full-file
 * entry point, plus BarcodeStats' public writer flag. Each case uses a fresh JVM.
 * @author Jean, Shinobu
 */
public final class TestFormatBarcodeOutputTest{

	/** Requires case and an empty cwd in dir; entry=testformat (default) or fileformat. */
	public static void main(final String[] args) throws Exception{
		String testCase=null, directory=null, entry="testformat";
		for(final String arg : args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			require(pair.length==2, "Expected flag=value: "+arg);
			if(pair[0].equals("case")){testCase=pair[1];}
			else if(pair[0].equals("dir")){directory=pair[1];}
			else if(pair[0].equals("entry")){entry=pair[1];}
			else{throw new IllegalArgumentException("Unknown TestFormat barcode-output option: "+arg);}
		}
		require("healthy".equals(testCase) || "blocked-parent".equals(testCase) ||
			"direct-sentinel".equals(testCase),
			"Set case=healthy|blocked-parent|direct-sentinel.");
		require(directory!=null && !directory.isEmpty(), "Set dir=<empty case directory>.");
		require("testformat".equals(entry) || "fileformat".equals(entry),
			"Set entry=testformat|fileformat.");
		final boolean viaFileFormat="fileformat".equals(entry);
		require(!viaFileFormat || !"direct-sentinel".equals(testCase),
			"The direct writer sentinel has no FileFormat entry point.");

		final Path dir=Paths.get(directory).toAbsolutePath().normalize();
		final Path cwd=Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize();
		require(dir.equals(cwd), "Run each case with dir equal to the JVM working directory.");
		require(Files.isDirectory(dir), "Missing case directory: "+dir);
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			require(!stream.iterator().hasNext(), "Case directory must be empty: "+dir);
		}

		final Result result;
		if("direct-sentinel".equals(testCase)){
			result=runDirectSentinel(dir);
		}else{
			result=runTestFormatCase(testCase, dir, viaFileFormat);
		}
		writeSummary(dir, result);
		checkCase(result);
		System.out.println("TESTFORMAT_BARCODE_OUTPUT case="+result.testCase+
			" returned="+result.returned+" barcodeError="+result.barcodeError+
			" barcodeBytes="+result.barcodeBytes.length+" thrown="+clean(result.thrown));
	}

	/** Exercises TestFormat.main directly or through FileFormat.main with owned outputs. */
	private static Result runTestFormatCase(final String testCase, final Path dir,
			final boolean viaFileFormat) throws IOException{
		final Path input=dir.resolve("barcode-one.fq");
		final Path out=dir.resolve("out");
		Files.createDirectory(out);
		Files.write(input, FASTQ, StandardOpenOption.CREATE_NEW);

		final Path barcodePath;
		if("healthy".equals(testCase)){
			final Path ok=out.resolve("ok");
			Files.createDirectory(ok);
			barcodePath=ok.resolve("barcodes.txt");
		}else if("blocked-parent".equals(testCase)){
			final Path blocked=out.resolve("blocked-parent");
			Files.write(blocked, new byte[0], StandardOpenOption.CREATE_NEW);
			barcodePath=blocked.resolve("barcodes.txt");
		}else{
			throw new AssertionError("Unhandled TestFormat case: "+testCase);
		}

		BarcodeStats.errorState=false;
		Throwable thrown=null;
		try{
			final String[] args=testFormatArgs(input, out, barcodePath);
			if(viaFileFormat){FileFormat.main(args);}
			else{TestFormat.main(args);}
		}catch(Throwable t){
			thrown=t;
		}
		return result(testCase, thrown, BarcodeStats.errorState, barcodePath);
	}

	/** Exercises BarcodeStats.printToFile directly as a public writer-failure sentinel. */
	private static Result runDirectSentinel(final Path dir) throws IOException{
		final Path blocked=dir.resolve("blocked-parent");
		Files.write(blocked, new byte[0], StandardOpenOption.CREATE_NEW);
		final Path barcodePath=blocked.resolve("direct.txt");

		BarcodeStats.errorState=false;
		Throwable thrown=null;
		try{
			final BarcodeStats stats=new BarcodeStats((char)0, 1, "Full");
			stats.increment("ACGT", 1);
			stats.printToFile(barcodePath.toString(), true);
		}catch(Throwable t){
			thrown=t;
		}
		return result("direct-sentinel", thrown, BarcodeStats.errorState, barcodePath);
	}

	/** Returns literal TestFormat CLI arguments for one fresh case directory. */
	private static String[] testFormatArgs(final Path input, final Path out, final Path barcodePath){
		final ArrayList<String> args=new ArrayList<String>();
		args.add("in="+input);
		args.add("qhist="+out.resolve("qhist.txt"));
		args.add("ihist="+out.resolve("ihist.txt"));
		args.add("khist="+out.resolve("khist.txt"));
		args.add("bhist="+out.resolve("bhist.txt"));
		args.add("lhist="+out.resolve("lhist.txt"));
		args.add("gchist="+out.resolve("gchist.txt"));
		args.add("zmwhist="+out.resolve("zmwhist.txt"));
		args.add("junk="+out.resolve("junk.txt"));
		args.add("barcodes="+barcodePath);
		args.add("full=t");
		args.add("sketch=f");
		args.add("t=1");
		return args.toArray(new String[args.size()]);
	}

	/** Captures the public static flag and any emitted barcode bytes for review. */
	private static Result result(final String testCase, final Throwable thrown,
			final boolean barcodeError, final Path barcodePath) throws IOException{
		final byte[] barcodeBytes=Files.isRegularFile(barcodePath) ?
			Files.readAllBytes(barcodePath) : new byte[0];
		return new Result(testCase, thrown==null, thrownText(thrown), barcodeError,
			Files.isRegularFile(barcodePath), barcodeBytes);
	}

	/** Checks the repaired behavior while keeping raw observations in summary.tsv. */
	private static void checkCase(final Result result){
		if("healthy".equals(result.testCase)){
			check(result.returned, "Healthy TestFormat should return normally: "+result.thrown);
			check(!result.barcodeError, "Healthy TestFormat set BarcodeStats.errorState.");
			check(result.barcodePathExists, "Healthy TestFormat did not emit a barcode file.");
			final String text=new String(result.barcodeBytes, StandardCharsets.US_ASCII);
			check(text.equals("#Barcodes\t1\n#Unique\t1\nACGT\t1\n"),
				"Healthy barcode file text mismatch: "+clean(text));
		}else if("blocked-parent".equals(result.testCase)){
			check(!result.returned, "Blocked-parent TestFormat must report its barcode-output failure.");
			check(result.thrown.equals("java.lang.RuntimeException: TestFormat encountered a validation or I/O error; results may be incomplete."),
				"Unexpected blocked-parent TestFormat failure: "+result.thrown);
			check(result.barcodeError, "Blocked-parent TestFormat did not set BarcodeStats.errorState.");
			check(!result.barcodePathExists, "Blocked-parent TestFormat unexpectedly emitted bytes.");
		}else if("direct-sentinel".equals(result.testCase)){
			check(result.returned, "Direct BarcodeStats sentinel should catch its writer error: "+
				result.thrown);
			check(result.barcodeError, "Direct BarcodeStats sentinel did not set errorState.");
			check(!result.barcodePathExists, "Direct BarcodeStats sentinel unexpectedly emitted bytes.");
		}else{
			throw new AssertionError("Unhandled result case: "+result.testCase);
		}
	}

	/** Writes the observed return, public flag and barcode bytes as a per-case TSV row. */
	private static void writeSummary(final Path dir, final Result result) throws IOException{
		final String header="case\treturned\tbarcodeError\tbarcodePathExists\tbarcodeBytes"+
			"\tescapedBarcodeBytes\tthrown\n";
		final String row=result.testCase+"\t"+result.returned+"\t"+result.barcodeError+
			"\t"+result.barcodePathExists+"\t"+result.barcodeBytes.length+"\t"+
			escape(result.barcodeBytes)+"\t"+clean(result.thrown)+"\n";
		Files.write(dir.resolve("summary.tsv"), (header+row).getBytes(StandardCharsets.UTF_8),
			StandardOpenOption.CREATE_NEW);
	}

	/** Escapes barcode payload bytes without interpreting platform text defaults. */
	private static String escape(final byte[] bytes){
		final StringBuilder sb=new StringBuilder(bytes.length);
		for(final byte b : bytes){
			final int c=b&0xFF;
			if(c=='\t'){sb.append("\\t");}
			else if(c=='\n'){sb.append("\\n");}
			else if(c=='\r'){sb.append("\\r");}
			else if(c>=32 && c<=126){
				if(c=='\\'){sb.append("\\\\");}
				else{sb.append((char)c);}
			}else{
				sb.append("\\x");
				final String hex=Integer.toHexString(c).toUpperCase();
				if(hex.length()<2){sb.append('0');}
				sb.append(hex);
			}
		}
		return sb.toString();
	}

	private static String thrownText(final Throwable thrown){
		if(thrown==null){return "";}
		final String message=thrown.getMessage();
		return thrown.getClass().getName()+(message==null ? "" : ": "+message);
	}

	private static String clean(final String s){
		return s.replace('\t', ' ').replace('\n', ' ').replace('\r', ' ');
	}

	private static void check(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	private static void require(final boolean condition, final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	private static final byte[] FASTQ=("@r:ACGT\nACGT\n+\nIIII\n").getBytes(StandardCharsets.US_ASCII);

	private static final class Result{
		Result(final String testCase_, final boolean returned_, final String thrown_,
				final boolean barcodeError_, final boolean barcodePathExists_,
				final byte[] barcodeBytes_){
			testCase=testCase_;
			returned=returned_;
			thrown=thrown_;
			barcodeError=barcodeError_;
			barcodePathExists=barcodePathExists_;
			barcodeBytes=barcodeBytes_;
		}
		final String testCase;
		final boolean returned;
		final String thrown;
		final boolean barcodeError;
		final boolean barcodePathExists;
		final byte[] barcodeBytes;
	}

}
