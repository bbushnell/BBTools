package test.jgi;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.io.UnsupportedEncodingException;
import java.lang.reflect.Field;
import java.nio.charset.StandardCharsets;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.Map;

import fileIO.FileFormat;
import jgi.MergeSam;
import parse.Parse;

/**
 * Constructor-only fixed checks for MergeSam input and output preflights.
 * Each case runs in a fresh JVM and never calls main(), process(), or opens writers.
 * @author Jean
 */
public final class MergeSamPreflightTest{

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Requires case and an empty cwd in dir. */
	public static void main(final String[] args) throws Exception{
		Case testCase=null;
		String directory=null;
		for(final String arg : args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			require(pair.length==2, "Expected flag=value: "+arg);
			if(pair[0].equals("case")){testCase=Case.forName(pair[1]);}
			else if(pair[0].equals("dir")){directory=pair[1];}
			else{throw new IllegalArgumentException("Unknown MergeSam preflight option: "+arg);}
		}
		require(testCase!=null, "Set case=<MergeSam preflight case>.");
		require(directory!=null && !directory.isEmpty(), "Set dir=<empty case directory>.");

		final Path dir=Paths.get(directory).toAbsolutePath().normalize();
		final Path cwd=Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize();
		require(dir.equals(cwd), "Run each case with dir equal to the JVM working directory.");
		require(Files.isDirectory(dir), "Missing case directory: "+dir);
		require(Files.isWritable(dir), "Case directory must be writable: "+dir);
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			require(!stream.iterator().hasNext(), "Case directory must be empty: "+dir);
		}

		final Result result=runCase(testCase, dir);
		writeSummary(dir, result);
		checkCase(result);
		System.out.println("MERGESAM_PREFLIGHT case="+testCase.name+
			" returned="+result.returned+" stdoutBytes="+result.stdoutBytes.length+
			" stderrBytes="+result.stderrBytes.length+" thrown="+clean(result.thrown));
	}

	/** Creates exact input files, constructs MergeSam once, and records only constructor state. */
	private static Result runCase(final Case testCase, final Path dir) throws Exception{
		for(final String name : testCase.filesToCreate){
			Files.write(dir.resolve(name), bytesFor(name), StandardOpenOption.CREATE_NEW);
		}

		final Snapshot before=Snapshot.make(dir);
		final ByteArrayOutputStream stdout=new ByteArrayOutputStream();
		final ByteArrayOutputStream stderr=new ByteArrayOutputStream();
		MergeSam mergeSam=null;
		Throwable thrown=null;
		boolean returned=false;
		final PrintStream oldOut=System.out;
		final PrintStream oldErr=System.err;
		final PrintStream captureOut=makePrintStream(stdout);
		final PrintStream captureErr=makePrintStream(stderr);
		try{
			System.setOut(captureOut);
			System.setErr(captureErr);
			mergeSam=new MergeSam(testCase.args);
			returned=true;
		}catch(final Throwable t){
			thrown=t;
		}finally{
			captureOut.flush();
			captureErr.flush();
			System.setOut(oldOut);
			System.setErr(oldErr);
		}

		final Observation observation=returned ? Observation.make(mergeSam) : Observation.EMPTY;
		final Result result=new Result(testCase, returned, thrown,
			stdout.toByteArray(), stderr.toByteArray(), before, Snapshot.make(dir), observation);
		Files.write(dir.resolve(STDOUT), result.stdoutBytes, StandardOpenOption.CREATE_NEW);
		Files.write(dir.resolve(STDERR), result.stderrBytes, StandardOpenOption.CREATE_NEW);
		return result;
	}

	/** Writes exact captured bytes and observations before any assertions about behavior. */
	private static void writeSummary(final Path dir, final Result result) throws IOException{
		final StringBuilder sb=new StringBuilder();
		sb.append("key\tvalue\n");
		append(sb, "case", result.testCase.name);
		append(sb, "returned", result.returned);
		append(sb, "thrownClass", result.thrownClass());
		append(sb, "thrownMessage", result.thrownMessage());
		append(sb, "thrown", clean(result.thrown));
		append(sb, "args", Arrays.toString(result.testCase.args));
		append(sb, "expectedInputs", result.testCase.expectedInputs);
		append(sb, "expectedOut", result.testCase.expectedOut);
		append(sb, "expectedInvalid", result.testCase.expectedInvalid);
		append(sb, "observedRawInputs", result.observation.rawInputs);
		append(sb, "observedRawOut", result.observation.rawOut);
		append(sb, "observedRawInvalid", result.observation.rawInvalid);
		append(sb, "observedFfin", result.observation.ffin);
		append(sb, "observedFfout", result.observation.ffout);
		append(sb, "observedFfoutInvalid", result.observation.ffoutInvalid);
		append(sb, "stdoutHex", hex(result.stdoutBytes));
		append(sb, "stderrHex", hex(result.stderrBytes));
		append(sb, "stdoutText", new String(result.stdoutBytes, StandardCharsets.UTF_8));
		append(sb, "stderrText", new String(result.stderrBytes, StandardCharsets.UTF_8));
		result.before.append(sb, "before");
		result.after.append(sb, "after");
		Files.write(dir.resolve(SUMMARY), sb.toString().getBytes(StandardCharsets.UTF_8),
			StandardOpenOption.CREATE_NEW);
	}

	private static void checkCase(final Result result) throws IOException{
		final Case testCase=result.testCase;
		require(result.returned==testCase.expectedReturned,
			testCase.name+" returned="+result.returned+" expected="+testCase.expectedReturned+
			" thrown="+clean(result.thrown));
		require(testCase.thrownClass.equals(result.thrownClass()),
			testCase.name+" threw "+result.thrownClass()+" instead of "+testCase.thrownClass);
		require(testCase.thrownMessage.equals(result.thrownMessage()),
			testCase.name+" message "+result.thrownMessage()+" instead of "+testCase.thrownMessage);
		require(testCase.expectedInputs.equals(result.observation.rawInputs),
			testCase.name+" observed raw inputs "+result.observation.rawInputs);
		require(testCase.expectedOut.equals(result.observation.rawOut),
			testCase.name+" observed raw out "+result.observation.rawOut);
		require(testCase.expectedInvalid.equals(result.observation.rawInvalid),
			testCase.name+" observed raw invalid "+result.observation.rawInvalid);
		require(testCase.expectedInputs.equals(result.observation.ffin),
			testCase.name+" observed ffin "+result.observation.ffin);
		require(testCase.expectedOut.equals(result.observation.ffout),
			testCase.name+" observed ffout "+result.observation.ffout);
		require(testCase.expectedInvalid.equals(result.observation.ffoutInvalid),
			testCase.name+" observed ffoutInvalid "+result.observation.ffoutInvalid);

		require(result.before.entries.equals(result.after.entries),
			testCase.name+" opened an output or changed the file set: before="+
			result.before.entries+" after="+result.after.entries);
		for(final Map.Entry<String, byte[]> entry : result.before.bytes.entrySet()){
			require(Arrays.equals(entry.getValue(), result.after.bytes(entry.getKey())),
				testCase.name+" changed existing file bytes for "+entry.getKey());
		}

		final ArrayList<String> expectedSummary=new ArrayList<String>(result.after.entries);
		expectedSummary.add("file:"+STDOUT);
		expectedSummary.add("file:"+STDERR);
		expectedSummary.add("file:"+SUMMARY);
		Collections.sort(expectedSummary);
		require(expectedSummary.equals(Snapshot.make(Paths.get(System.getProperty("user.dir"))).entries),
			"Unexpected post-summary files for "+testCase.name);
	}

	@SuppressWarnings("unchecked")
	private static ArrayList<String> rawInputs(final MergeSam mergeSam) throws Exception{
		return new ArrayList<String>((ArrayList<String>)field("in").get(mergeSam));
	}

	private static String rawOut(final MergeSam mergeSam) throws Exception{
		return (String)field("out").get(mergeSam);
	}

	private static String rawInvalid(final MergeSam mergeSam) throws Exception{
		return (String)field("outInvalid").get(mergeSam);
	}

	private static FileFormat[] ffin(final MergeSam mergeSam) throws Exception{
		return (FileFormat[])field("ffin").get(mergeSam);
	}

	private static FileFormat ffout(final MergeSam mergeSam) throws Exception{
		return (FileFormat)field("ffout").get(mergeSam);
	}

	private static FileFormat ffoutInvalid(final MergeSam mergeSam) throws Exception{
		return (FileFormat)field("ffoutInvalid").get(mergeSam);
	}

	private static Field field(final String name) throws Exception{
		final Field field=MergeSam.class.getDeclaredField(name);
		field.setAccessible(true);
		return field;
	}

	private static String names(final FileFormat[] formats){
		final ArrayList<String> names=new ArrayList<String>();
		for(final FileFormat format : formats){names.add(name(format));}
		return names.toString();
	}

	private static String singleton(final String value){
		return Arrays.asList(value).toString();
	}

	private static String repeated(final String value){
		return Arrays.asList(value, value).toString();
	}

	private static String name(final FileFormat format){
		return format==null ? "" : format.name();
	}

	private static String rawName(final String value){
		return value==null ? "" : value;
	}

	private static byte[] bytesFor(final String name){
		return ("@SQ\tSN:"+name+"\tLN:1\n").getBytes(StandardCharsets.UTF_8);
	}

	private static void append(final StringBuilder sb, final String key, final Object value){
		sb.append(key).append('\t').append(clean(value)).append('\n');
	}

	private static String hex(final byte[] bytes){
		final char[] chars=new char[bytes.length*2];
		for(int i=0; i<bytes.length; i++){
			final int b=bytes[i]&0xFF;
			chars[i*2]=HEX[b>>>4];
			chars[i*2+1]=HEX[b&15];
		}
		return new String(chars);
	}

	private static String clean(final Object value){
		if(value==null){return "";}
		return String.valueOf(value).replace("\\", "\\\\").replace("\t", "\\t").
			replace("\r", "\\r").replace("\n", "\\n");
	}

	private static PrintStream makePrintStream(final ByteArrayOutputStream baos)
			throws UnsupportedEncodingException{
		return new PrintStream(baos, true, "UTF-8");
	}

	private static void require(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	/*--------------------------------------------------------------*/
	/*----------------         Inner Classes        ----------------*/
	/*--------------------------------------------------------------*/

	private enum Case{
		NO_INPUT_FLAGS("no-input-flags",
			new String[]{"out=primary.sam", "invalid=reject.sam", "ow=f"},
			new String[]{},
			false, "java.lang.RuntimeException", "Error - at least one input file is required.",
			"", "", ""),
		PRIMARY_INPUT_OVERWRITE("primary-input-overwrite",
			new String[]{"in=left.sam", "out=left.sam", "invalid=reject.sam", "ow=t"},
			new String[]{"left.sam"},
			false, "java.lang.RuntimeException", "Primary output collides with input file: left.sam",
			"", "", ""),
		INVALID_INPUT_PROTECTED("invalid-input-protected",
			new String[]{"in=left.sam", "out=primary.sam", "invalid=left.sam", "ow=f"},
			new String[]{"left.sam"},
			false, "java.lang.RuntimeException", "Invalid output collides with input file: left.sam",
			"", "", ""),
		PRIMARY_INVALID("primary-invalid",
			new String[]{"in=left.sam", "out=same.sam", "invalid=same.sam", "ow=f"},
			new String[]{"left.sam"},
			false, "java.lang.RuntimeException", "Primary output collides with invalid output: same.sam",
			"", "", ""),
		ORDINARY_NONCOLLIDING("ordinary-noncolliding",
			new String[]{"in=left.sam", "out=primary.sam", "invalid=reject.sam", "ow=f"},
			new String[]{"left.sam"},
			true, "", "",
			singleton("left.sam"), "primary.sam", "reject.sam"),
		ORDINARY_REPEATED_INPUT("ordinary-repeated-input",
			new String[]{"in=left.sam", "in=left.sam", "out=primary.sam", "invalid=reject.sam", "ow=f"},
			new String[]{"left.sam"},
			true, "", "",
			repeated("left.sam"), "primary.sam", "reject.sam"),
		PRIMARY_INPUT_PROTECTED("primary-input-protected",
			new String[]{"in=left.sam", "out=left.sam", "invalid=reject.sam", "ow=f"},
			new String[]{"left.sam"},
			false, "java.lang.AssertionError", "File left.sam exists and overwrite=false",
			"", "", "");

		final String name;
		final String[] args;
		final String[] filesToCreate;
		final boolean expectedReturned;
		final String thrownClass;
		final String thrownMessage;
		final String expectedInputs;
		final String expectedOut;
		final String expectedInvalid;

		Case(final String name_, final String[] args_, final String[] filesToCreate_,
				final boolean expectedReturned_, final String thrownClass_, final String thrownMessage_,
				final String expectedInputs_, final String expectedOut_, final String expectedInvalid_){
			name=name_;
			args=args_;
			filesToCreate=filesToCreate_;
			expectedReturned=expectedReturned_;
			thrownClass=thrownClass_;
			thrownMessage=thrownMessage_;
			expectedInputs=expectedInputs_;
			expectedOut=expectedOut_;
			expectedInvalid=expectedInvalid_;
		}

		static Case forName(final String name){
			for(final Case testCase : values()){
				if(testCase.name.equals(name)){return testCase;}
			}
			throw new IllegalArgumentException("Unknown MergeSam preflight case: "+name);
		}
	}

	private static final class Result{
		Result(final Case testCase_, final boolean returned_, final Throwable thrown_,
				final byte[] stdoutBytes_, final byte[] stderrBytes_,
				final Snapshot before_, final Snapshot after_, final Observation observation_){
			testCase=testCase_;
			returned=returned_;
			thrown=thrown_;
			stdoutBytes=stdoutBytes_;
			stderrBytes=stderrBytes_;
			before=before_;
			after=after_;
			observation=observation_;
		}

		String thrownClass(){
			return thrown==null ? "" : thrown.getClass().getName();
		}

		String thrownMessage(){
			return thrown==null || thrown.getMessage()==null ? "" : thrown.getMessage();
		}

		final Case testCase;
		final boolean returned;
		final Throwable thrown;
		final byte[] stdoutBytes;
		final byte[] stderrBytes;
		final Snapshot before;
		final Snapshot after;
		final Observation observation;
	}

	private static final class Observation{
		Observation(final String rawInputs_, final String rawOut_, final String rawInvalid_,
				final String ffin_, final String ffout_, final String ffoutInvalid_){
			rawInputs=rawInputs_;
			rawOut=rawOut_;
			rawInvalid=rawInvalid_;
			ffin=ffin_;
			ffout=ffout_;
			ffoutInvalid=ffoutInvalid_;
		}

		static Observation make(final MergeSam mergeSam) throws Exception{
			return new Observation(rawInputs(mergeSam).toString(), rawName(rawOut(mergeSam)),
				rawName(rawInvalid(mergeSam)), names(ffin(mergeSam)), name(ffout(mergeSam)),
				name(ffoutInvalid(mergeSam)));
		}

		static final Observation EMPTY=new Observation("", "", "", "", "", "");

		final String rawInputs;
		final String rawOut;
		final String rawInvalid;
		final String ffin;
		final String ffout;
		final String ffoutInvalid;
	}

	private static final class Snapshot{
		private Snapshot(final ArrayList<String> entries_, final LinkedHashMap<String, byte[]> bytes_){
			entries=entries_;
			bytes=bytes_;
		}

		static Snapshot make(final Path dir) throws IOException{
			final ArrayList<String> entries=new ArrayList<String>();
			final LinkedHashMap<String, byte[]> bytes=new LinkedHashMap<String, byte[]>();
			try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
				for(final Path path : stream){
					final String name=path.getFileName().toString();
					if(Files.isDirectory(path)){
						entries.add("dir:"+name);
					}else{
						entries.add("file:"+name);
						bytes.put(name, Files.readAllBytes(path));
					}
				}
			}
			Collections.sort(entries);
			return new Snapshot(entries, bytes);
		}

		byte[] bytes(final String name){
			return bytes.get(name);
		}

		void append(final StringBuilder sb, final String prefix){
			MergeSamPreflightTest.append(sb, prefix+"Files", entries);
			final ArrayList<String> names=new ArrayList<String>(bytes.keySet());
			Collections.sort(names);
			final StringBuilder out=new StringBuilder();
			for(final String name : names){
				if(out.length()>0){out.append(',');}
				out.append(name).append('=').append(hex(bytes.get(name)));
			}
			MergeSamPreflightTest.append(sb, prefix+"Bytes", out.toString());
		}

		final ArrayList<String> entries;
		final LinkedHashMap<String, byte[]> bytes;
	}

	/*--------------------------------------------------------------*/
	/*----------------          Constants           ----------------*/
	/*--------------------------------------------------------------*/

	private static final String STDOUT="report.stdout";
	private static final String STDERR="report.stderr";
	private static final String SUMMARY="summary.tsv";
	private static final char[] HEX="0123456789abcdef".toCharArray();

}
