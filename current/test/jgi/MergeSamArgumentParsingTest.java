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

import fileIO.FileFormat;
import jgi.MergeSam;
import parse.Parse;

/**
 * Fixed and baseline observations for MergeSam filenames containing equals signs.
 * Each case runs the constructor only, in a fresh JVM and empty working directory.
 * @author Jean
 */
public final class MergeSamArgumentParsingTest{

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
			else{throw new IllegalArgumentException("Unknown MergeSam argument parsing option: "+arg);}
		}
		require(testCase!=null, "Set case=<MergeSam argument parsing case>.");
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
		System.out.println("MERGESAM_ARGUMENT_PARSING case="+testCase.name+
			" returned="+result.returned+" stdoutBytes="+result.stdoutBytes.length+
			" stderrBytes="+result.stderrBytes.length+" thrown="+clean(result.thrown));
	}

	/** Creates exact input files, constructs MergeSam, and captures streams plus case-directory names and bytes. */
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

		final Observation observation=returned ? Observation.make(mergeSam) : null;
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
		append(sb, "thrown", clean(result.thrown));
		append(sb, "args", Arrays.toString(result.testCase.args));
		append(sb, "baselineInputs", result.testCase.baselineInputs);
		append(sb, "fixedInputs", result.testCase.fixedInputs);
		append(sb, "baselineOut", result.testCase.baselineOut);
		append(sb, "fixedOut", result.testCase.fixedOut);
		append(sb, "baselineInvalid", result.testCase.baselineInvalid);
		append(sb, "fixedInvalid", result.testCase.fixedInvalid);
		append(sb, "observedRawInputs", result.observedInputs());
		append(sb, "observedRawOut", result.observedOut());
		append(sb, "observedRawInvalid", result.observedInvalid());
		append(sb, "observedFfin", result.observedFfin());
		append(sb, "observedFfout", result.observedFfout());
		append(sb, "observedFfoutInvalid", result.observedFfoutInvalid());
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
		require(result.returned, testCase.name+" threw "+clean(result.thrown));
		require(result.thrown==null, testCase.name+" had unexpected throwable "+clean(result.thrown));
		require(testCase.fixedInputs.equals(result.observedInputs()),
			testCase.name+" observed raw inputs "+result.observedInputs()+
			" instead of fixed "+testCase.fixedInputs);
		require(testCase.fixedOut.equals(result.observedOut()),
			testCase.name+" observed raw out "+result.observedOut()+
			" instead of fixed "+testCase.fixedOut);
		require(testCase.fixedInvalid.equals(result.observedInvalid()),
			testCase.name+" observed raw invalid "+result.observedInvalid()+
			" instead of fixed "+testCase.fixedInvalid);
		require(testCase.fixedInputs.equals(result.observedFfin()),
			testCase.name+" observed ffin "+result.observedFfin()+
			" instead of fixed "+testCase.fixedInputs);
		require(testCase.fixedOut.equals(result.observedFfout()),
			testCase.name+" observed ffout "+result.observedFfout()+
			" instead of fixed "+testCase.fixedOut);
		require(testCase.fixedInvalid.equals(result.observedFfoutInvalid()),
			testCase.name+" observed ffoutInvalid "+result.observedFfoutInvalid()+
			" instead of fixed "+testCase.fixedInvalid);
		for(final String name : testCase.filesToCreate){
			require(result.after.contains("file:"+name), testCase.name+" lost input "+name);
			require(Arrays.equals(bytesFor(name), result.after.bytes(name)),
				testCase.name+" changed input bytes for "+name);
		}
		require(result.before.entries.equals(result.after.entries),
			testCase.name+" opened an output or changed the file set: before="+
			result.before.entries+" after="+result.after.entries);
		require(!result.after.contains("file:"+testCase.fixedOut),
			testCase.name+" unexpectedly opened fixed primary output "+testCase.fixedOut);
		require(!result.after.contains("file:"+testCase.baselineOut),
			testCase.name+" unexpectedly opened baseline primary output "+testCase.baselineOut);
		require(!result.after.contains("file:"+testCase.fixedInvalid),
			testCase.name+" unexpectedly opened fixed invalid output "+testCase.fixedInvalid);
		require(!result.after.contains("file:"+testCase.baselineInvalid),
			testCase.name+" unexpectedly opened baseline invalid output "+testCase.baselineInvalid);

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

	private static ArrayList<String> names(final FileFormat[] formats){
		final ArrayList<String> names=new ArrayList<String>();
		for(final FileFormat format : formats){names.add(name(format));}
		return names;
	}

	private static ArrayList<String> singleton(final String value){
		return new ArrayList<String>(Arrays.asList(value));
	}

	private static String name(final FileFormat format){
		return format==null ? "" : format.name();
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

	/** Exact file names and bytes in a case directory. */
	private static final class Snapshot{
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

		private Snapshot(final ArrayList<String> entries_,
				final LinkedHashMap<String, byte[]> bytes_){
			entries=entries_;
			bytes=bytes_;
		}

		boolean contains(final String entry){return entries.contains(entry);}
		byte[] bytes(final String name){return bytes.get(name);}

		void append(final StringBuilder sb, final String prefix){
			MergeSamArgumentParsingTest.append(sb, prefix+"Files", entries.toString());
			MergeSamArgumentParsingTest.append(sb, prefix+"Bytes", bytesHex());
		}

		private String bytesHex(){
			final ArrayList<String> names=new ArrayList<String>(bytes.keySet());
			Collections.sort(names);
			final StringBuilder sb=new StringBuilder();
			for(final String name : names){
				if(sb.length()>0){sb.append(',');}
				sb.append(name).append('=').append(hex(bytes.get(name)));
			}
			return sb.toString();
		}

		final ArrayList<String> entries;
		final LinkedHashMap<String, byte[]> bytes;
	}

	private static final class Observation{
		static Observation make(final MergeSam mergeSam) throws Exception{
			return new Observation(rawInputs(mergeSam), rawOut(mergeSam), rawInvalid(mergeSam),
				names(ffin(mergeSam)), name(ffout(mergeSam)), name(ffoutInvalid(mergeSam)));
		}

		Observation(final ArrayList<String> rawInputs_, final String rawOut_,
				final String rawInvalid_, final ArrayList<String> ffin_,
				final String ffout_, final String ffoutInvalid_){
			rawInputs=rawInputs_;
			rawOut=rawOut_;
			rawInvalid=rawInvalid_;
			ffin=ffin_;
			ffout=ffout_;
			ffoutInvalid=ffoutInvalid_;
		}

		final ArrayList<String> rawInputs;
		final String rawOut;
		final String rawInvalid;
		final ArrayList<String> ffin;
		final String ffout;
		final String ffoutInvalid;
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

		ArrayList<String> observedInputs(){
			return observation==null ? null : observation.rawInputs;
		}

		String observedOut(){
			return observation==null ? null : observation.rawOut;
		}

		String observedInvalid(){
			return observation==null ? null : observation.rawInvalid;
		}

		ArrayList<String> observedFfin(){
			return observation==null ? null : observation.ffin;
		}

		String observedFfout(){
			return observation==null ? null : observation.ffout;
		}

		String observedFfoutInvalid(){
			return observation==null ? null : observation.ffoutInvalid;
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

	private enum Case{
		IN_ONE_EXTRA_EQUALS("in-one-extra-equals",
			new String[]{TRUNCATED_IN, INTENDED_IN_ONE},
			new String[]{"in="+INTENDED_IN_ONE, "out="+PRIMARY, "invalid="+INVALID, "ow=f"},
			singleton(TRUNCATED_IN), singleton(INTENDED_IN_ONE), PRIMARY, PRIMARY,
			INVALID, INVALID),
		IN_TWO_EXTRA_EQUALS("in-two-extra-equals",
			new String[]{TRUNCATED_IN, INTENDED_IN_TWO},
			new String[]{"in="+INTENDED_IN_TWO, "out="+PRIMARY, "invalid="+INVALID, "ow=f"},
			singleton(TRUNCATED_IN), singleton(INTENDED_IN_TWO), PRIMARY, PRIMARY,
			INVALID, INVALID),
		INVALID_ONE_EXTRA_EQUALS("invalid-one-extra-equals",
			new String[]{LEFT},
			new String[]{"in="+LEFT, "out="+PRIMARY, "invalid="+INTENDED_INVALID_ONE, "ow=f"},
			singleton(LEFT), singleton(LEFT), PRIMARY, PRIMARY,
			TRUNCATED_INVALID, INTENDED_INVALID_ONE),
		INVALID_TWO_EXTRA_EQUALS("invalid-two-extra-equals",
			new String[]{LEFT},
			new String[]{"in="+LEFT, "out="+PRIMARY, "invalid="+INTENDED_INVALID_TWO, "ow=f"},
			singleton(LEFT), singleton(LEFT), PRIMARY, PRIMARY,
			TRUNCATED_INVALID, INTENDED_INVALID_TWO),
		ORDINARY_NAMED_FILENAMES("ordinary-named-filenames",
			new String[]{LEFT},
			new String[]{"in="+LEFT, "out="+PRIMARY, "invalid="+INVALID, "ow=f"},
			singleton(LEFT), singleton(LEFT), PRIMARY, PRIMARY,
			INVALID, INVALID),
		REPEATED_ORDINARY_IN("repeated-ordinary-in",
			new String[]{LEFT, RIGHT},
			new String[]{"in="+LEFT, "in="+RIGHT, "out="+PRIMARY, "invalid="+INVALID, "ow=f"},
			new ArrayList<String>(Arrays.asList(LEFT, RIGHT)),
			new ArrayList<String>(Arrays.asList(LEFT, RIGHT)),
			PRIMARY, PRIMARY, INVALID, INVALID);

		static Case forName(final String name){
			for(final Case testCase : values()){
				if(testCase.name.equals(name)){return testCase;}
			}
			throw new IllegalArgumentException("Unknown case: "+name);
		}

		Case(final String name_, final String[] filesToCreate_, final String[] args_,
				final ArrayList<String> baselineInputs_,
				final ArrayList<String> fixedInputs_,
				final String baselineOut_, final String fixedOut_,
				final String baselineInvalid_, final String fixedInvalid_){
			name=name_;
			filesToCreate=filesToCreate_;
			args=args_;
			baselineInputs=baselineInputs_;
			fixedInputs=fixedInputs_;
			baselineOut=baselineOut_;
			fixedOut=fixedOut_;
			baselineInvalid=baselineInvalid_;
			fixedInvalid=fixedInvalid_;
		}

		final String name;
		final String[] filesToCreate;
		final String[] args;
		final ArrayList<String> baselineInputs;
		final ArrayList<String> fixedInputs;
		final String baselineOut;
		final String fixedOut;
		final String baselineInvalid;
		final String fixedInvalid;
	}

	/*--------------------------------------------------------------*/
	/*----------------           Constants          ----------------*/
	/*--------------------------------------------------------------*/

	private static final String LEFT="left.sam";
	private static final String RIGHT="right.sam";
	private static final String TRUNCATED_IN="left.sam";
	private static final String INTENDED_IN_ONE="left.sam=extra.sam";
	private static final String INTENDED_IN_TWO="left.sam=part=tail.sam";
	private static final String PRIMARY="primary.sam";
	private static final String INVALID="reject.sam";
	private static final String TRUNCATED_INVALID="reject.sam";
	private static final String INTENDED_INVALID_ONE="reject.sam=extra.sam";
	private static final String INTENDED_INVALID_TWO="reject.sam=part=tail.sam";
	private static final String SUMMARY="summary.tsv";
	private static final String STDOUT="report.stdout";
	private static final String STDERR="report.stderr";
	private static final char[] HEX="0123456789abcdef".toCharArray();
}
