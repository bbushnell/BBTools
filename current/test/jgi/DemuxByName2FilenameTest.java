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
import java.util.Locale;
import java.util.Map;

import fileIO.ReadWrite;
import jgi.DemuxByName2;
import parse.Parse;
import shared.Shared;
import stream.FASTQ;

/**
 * Constructor-only filename parsing checks for DemuxByName2.
 * Each case runs in a fresh JVM and never calls product main(),
 * process(), or output-writer factories.
 * @author Jean
 * @date Dec 7, 2026
 */
public final class DemuxByName2FilenameTest{

	/*--------------------------------------------------------------*/
	/*----------------        Static Methods        ----------------*/
	/*--------------------------------------------------------------*/

	/** Requires one named case and an empty cwd in {@code dir}. */
	public static void main(final String[] args) throws Exception{
		Case testCase=null;
		Phase phase=Phase.BASELINE;
		String directory=null;
		for(final String arg : args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			require(pair.length==2, "Expected flag=value: "+arg);
			final String key=pair[0].toLowerCase(Locale.ROOT);
			if(key.equals("case")){testCase=Case.forName(pair[1]);
			}else if(key.equals("phase")){phase=Phase.forName(pair[1]);
			}else if(key.equals("dir")){directory=pair[1];
			}else{throw new IllegalArgumentException("Unknown DemuxByName2 filename option: "+arg);}
		}
		require(testCase!=null, "Set case=<DemuxByName2 filename case>.");
		require(directory!=null && !directory.isEmpty(), "Set dir=<empty case directory>.");

		final Path dir=Paths.get(directory).toAbsolutePath().normalize();
		final Path cwd=Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize();
		require(dir.equals(cwd), "Run each case with dir equal to the JVM working directory.");
		require(Files.isDirectory(dir), "Missing case directory: "+dir);
		require(Files.isWritable(dir), "Case directory must be writable: "+dir);
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			require(!stream.iterator().hasNext(), "Case directory must be empty: "+dir);
		}
		require(DemuxByName2.class.desiredAssertionStatus(),
			"Run the fixture with assertions enabled for jgi.DemuxByName2.");

		Shared.setThreads(1);
		ReadWrite.setZipThreads(1);
		ReadWrite.FORCE_PIGZ=false;
		ReadWrite.FORCE_BGZIP=false;
		ReadWrite.USE_BGZIP=false;
		ReadWrite.USE_BGZF=false;
		ReadWrite.USE_PIGZ=false;
		ReadWrite.USE_UNPIGZ=false;
		FASTQ.FORCE_INTERLEAVED=false;
		FASTQ.TEST_INTERLEAVED=true;

		final Result result=runCase(testCase, phase, dir);
		writeSummary(dir, result);
		checkCase(result);
		System.out.println("DEMUXBYNAME2_FILENAME phase="+phase.name+
			" case="+testCase.name+" returned="+result.returned+
			" stdoutBytes="+result.stdoutBytes.length+
			" stderrBytes="+result.stderrBytes.length+" thrown="+clean(result.thrown));
	}

	/** Creates one literal FASTQ, constructs DemuxByName2 once, and records constructor state. */
	private static Result runCase(final Case testCase, final Phase phase, final Path dir)
			throws Exception{
		Files.write(dir.resolve(READS), FASTQ_BYTES, StandardOpenOption.CREATE_NEW);
		final String[] productArgs=testCase.arguments(dir);

		final Snapshot before=Snapshot.make(dir);
		final ByteArrayOutputStream stdout=new ByteArrayOutputStream();
		final ByteArrayOutputStream stderr=new ByteArrayOutputStream();
		DemuxByName2 tool=null;
		Throwable thrown=null;
		boolean returned=false;
		final PrintStream oldOut=System.out;
		final PrintStream oldErr=System.err;
		final PrintStream captureOut=makePrintStream(stdout);
		final PrintStream captureErr=makePrintStream(stderr);
		try{
			System.setOut(captureOut);
			System.setErr(captureErr);
			tool=new DemuxByName2(productArgs);
			returned=true;
		}catch(final Throwable t){
			thrown=t;
		}finally{
			captureOut.flush();
			captureErr.flush();
			System.setOut(oldOut);
			System.setErr(oldErr);
		}

		final Observation observation=returned ? Observation.make(tool) : Observation.EMPTY;
		final Result result=new Result(testCase, phase, productArgs, returned, thrown,
			stdout.toByteArray(), stderr.toByteArray(), before, Snapshot.make(dir), observation);
		Files.write(dir.resolve(STDOUT), result.stdoutBytes, StandardOpenOption.CREATE_NEW);
		Files.write(dir.resolve(STDERR), result.stderrBytes, StandardOpenOption.CREATE_NEW);
		return result;
	}

	/** Writes exact requested and observed constructor fields before asserting behavior. */
	private static void writeSummary(final Path dir, final Result result) throws IOException{
		final Path cwd=Paths.get(System.getProperty("user.dir"));
		final StringBuilder sb=new StringBuilder();
		sb.append("key\tvalue\n");
		append(sb, "phase", result.phase.name);
		append(sb, "case", result.testCase.name);
		append(sb, "returned", result.returned);
		append(sb, "thrownClass", result.thrownClass());
		append(sb, "thrownMessage", result.thrownMessage());
		append(sb, "thrownTopFrame", result.thrownTopFrame());
		append(sb, "thrown", clean(result.thrown));
		append(sb, "args", Arrays.toString(result.args));
		append(sb, "requestedIn1", cwd.resolve(READS));
		append(sb, "observedIn1", result.observation.in1);
		append(sb, "requestedOut1", result.testCase.requestedOut1(cwd));
		append(sb, "expectedOut1", result.testCase.expectedOut1(result.phase, cwd));
		append(sb, "observedOut1", result.observation.out1);
		append(sb, "requestedOutu1", result.testCase.requestedOutu1(cwd));
		append(sb, "expectedOutu1", result.testCase.expectedOutu1(result.phase, cwd));
		append(sb, "observedOutu1", result.observation.outu1);
		append(sb, "requestedOutu2", result.testCase.requestedOutu2(cwd));
		append(sb, "expectedOutu2", result.testCase.expectedOutu2(result.phase, cwd));
		append(sb, "observedOutu2", result.observation.outu2);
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
		require(result.returned==testCase.expectedReturned(result.phase),
			testCase.name+" returned="+result.returned+" expected="+
			testCase.expectedReturned(result.phase)+" thrown="+clean(result.thrown));
		require(testCase.thrownClass(result.phase).equals(result.thrownClass()),
			testCase.name+" threw "+result.thrownClass()+" instead of "+
			testCase.thrownClass(result.phase));
		require(testCase.thrownMessage(result.phase).equals(result.thrownMessage()),
			testCase.name+" message "+result.thrownMessage());
		require(testCase.expectedTopFrame(result.phase).equals(result.thrownTopFrame()),
			testCase.name+" top frame "+result.thrownTopFrame());

		final Path cwd=Paths.get(System.getProperty("user.dir"));
		require(testCase.expectedIn1(result.phase, cwd).equals(result.observation.in1),
			testCase.name+" observed in1 "+result.observation.in1);
		require(testCase.expectedOut1(result.phase, cwd).equals(result.observation.out1),
			testCase.name+" observed out1 "+result.observation.out1);
		require(testCase.expectedOutu1(result.phase, cwd).equals(result.observation.outu1),
			testCase.name+" observed outu1 "+result.observation.outu1);
		require(testCase.expectedOutu2(result.phase, cwd).equals(result.observation.outu2),
			testCase.name+" observed outu2 "+result.observation.outu2);
		require(result.stdoutBytes.length==0, testCase.name+" wrote stdout");
		require(Arrays.equals(expectedStderr(result), result.stderrBytes),
			testCase.name+" wrote unexpected stderr: "+
			new String(result.stderrBytes, StandardCharsets.UTF_8));

		require(result.before.entries.equals(result.after.entries),
			testCase.name+" opened an output or changed the file set: before="+
			result.before.entries+" after="+result.after.entries);
		for(final Map.Entry<String, byte[]> entry : result.before.bytes.entrySet()){
			require(Arrays.equals(entry.getValue(), result.after.bytes(entry.getKey())),
				testCase.name+" changed input bytes for "+entry.getKey());
		}

		final ArrayList<String> expectedSummary=new ArrayList<String>(result.after.entries);
		expectedSummary.add("file:"+STDOUT);
		expectedSummary.add("file:"+STDERR);
		expectedSummary.add("file:"+SUMMARY);
		Collections.sort(expectedSummary);
		require(expectedSummary.equals(Snapshot.make(Paths.get(System.getProperty("user.dir"))).entries),
			"Unexpected post-summary files for "+testCase.name);
	}

	private static Field field(final String name) throws Exception{
		final Field field=DemuxByName2.class.getDeclaredField(name);
		field.setAccessible(true);
		return field;
	}

	private static String scalar(final Object value){
		return value==null ? "" : String.valueOf(value);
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

	private static byte[] expectedStderr(final Result result){
		return ("Executing jgi.DemuxByName2 "+Arrays.toString(result.args)+"\n\n").
			getBytes(StandardCharsets.UTF_8);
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
		OUTU1_ORDINARY("outu1-ordinary", "outu1", "unmatched1.fq",
			"out_%.fq", "out_%.fq", "unmatched1.fq", "unmatched1.fq", "", "", true),
		OUTU1_EQUALS("outu1-equals", "outu1", "unmatched1=name.fq",
			"out_%.fq", "out_%.fq", "unmatched1", "unmatched1=name.fq", "", "", true),
		OUTU1_BARE("outu1-bare", "outu1", null,
			"out_%.fq", "out_%.fq", "", "", "", "", true),
		OUTU1_EMPTY("outu1-empty", "outu1", "",
			"out_%.fq", "out_%.fq", "", "", "", "", true),
		OUTU2_ORDINARY("outu2-ordinary", "outu2", "unmatched2.fq",
			"out_%.fq", "out_%.fq", "unmatched1.fq", "unmatched1.fq",
			"unmatched2.fq", "unmatched2.fq", true),
		OUTU2_EQUALS("outu2-equals", "outu2", "unmatched2=name.fq",
			"out_%.fq", "out_%.fq", "unmatched1.fq", "unmatched1.fq",
			"unmatched2", "unmatched2=name.fq", true),
		OUTU2_BARE("outu2-bare", "outu2", null,
			"out_%.fq", "out_%.fq", "unmatched1.fq", "unmatched1.fq", "", "", true),
		OUTU2_EMPTY("outu2-empty", "outu2", "",
			"out_%.fq", "out_%.fq", "unmatched1.fq", "unmatched1.fq", "", "", true),
		PATTERN_ORDINARY("pattern-ordinary", "pattern", "pattern_%.fq",
			"pattern_%.fq", "pattern_%.fq", "", "", "", "", true),
		PATTERN_EQUALS("pattern-equals", "pattern", "pattern_%=tail.fq",
			"pattern_%", "pattern_%=tail.fq", "", "", "", "", true),
		PATTERN_BARE("pattern-bare", "pattern", null,
			"", "", "", "", "", "", true),
		PATTERN_EMPTY("pattern-empty", "pattern", "",
			"", "", "", "", "", "", true),
		PATTERN_PERCENT_AFTER_EQUALS("pattern-percent-after-equals", "pattern", "pattern=name_%.fq",
			"", "pattern=name_%.fq", "", "", "", "", false);

		Case(final String name_, final String option_, final String value_,
				final String baselineOut1_, final String fixedOut1_,
				final String baselineOutu1_, final String fixedOutu1_,
				final String baselineOutu2_, final String fixedOutu2_,
				final boolean baselineReturned_){
			name=name_;
			option=option_;
			value=value_;
			baselineOut1=baselineOut1_;
			fixedOut1=fixedOut1_;
			baselineOutu1=baselineOutu1_;
			fixedOutu1=fixedOutu1_;
			baselineOutu2=baselineOutu2_;
			fixedOutu2=fixedOutu2_;
			baselineReturned=baselineReturned_;
		}

		String[] arguments(final Path dir){
			final ArrayList<String> args=new ArrayList<String>();
			args.add("in="+dir.resolve(READS));
			args.add("names=alpha");
			args.add("out="+dir.resolve("out_%.fq"));
			if(option.equals("outu2")){args.add("outu1="+dir.resolve("unmatched1.fq"));}
			if(value==null){args.add(option);
			}else if(value.isEmpty()){args.add(option+"=");
			}else{args.add(option+"="+dir.resolve(value));}
			args.add("ow=f");
			return args.toArray(new String[args.size()]);
		}

		boolean expectedReturned(final Phase phase){
			return phase==Phase.FIXED ? true : baselineReturned;
		}

		String thrownClass(final Phase phase){
			return expectedReturned(phase) ? "" : AssertionError.class.getName();
		}

		String thrownMessage(final Phase phase){
			return expectedReturned(phase) ? "" :
				"Output filename must contain '%' symbol, which will be replaced by affix.";
		}

		String expectedTopFrame(final Phase phase){
			return expectedReturned(phase) ? "" : "jgi.DemuxByName2.validate";
		}

		String expectedIn1(final Phase phase, final Path dir){
			return expectedPath(phase, dir, READS);
		}

		String expectedOut1(final Phase phase, final Path dir){
			return expectedPath(phase, dir, phase==Phase.FIXED ? fixedOut1 : baselineOut1);
		}

		String expectedOutu1(final Phase phase, final Path dir){
			return expectedPath(phase, dir, phase==Phase.FIXED ? fixedOutu1 : baselineOutu1);
		}

		String expectedOutu2(final Phase phase, final Path dir){
			return expectedPath(phase, dir, phase==Phase.FIXED ? fixedOutu2 : baselineOutu2);
		}

		String requestedOut1(final Path dir){
			return option.equals("pattern") ? requestedValue(dir) : dir.resolve("out_%.fq").toString();
		}

		String requestedOutu1(final Path dir){
			return option.equals("outu1") ? requestedValue(dir) :
				(option.equals("outu2") ? dir.resolve("unmatched1.fq").toString() : "");
		}

		String requestedOutu2(final Path dir){
			return option.equals("outu2") ? requestedValue(dir) : "";
		}

		String requestedValue(final Path dir){
			return value==null || value.isEmpty() ? "" : dir.resolve(value).toString();
		}

		String expectedPath(final Phase phase, final Path dir, final String name){
			return expectedReturned(phase) && !name.isEmpty() ? dir.resolve(name).toString() : "";
		}

		static Case forName(final String name){
			for(final Case testCase : values()){
				if(testCase.name.equals(name)){return testCase;}
			}
			throw new IllegalArgumentException("Unknown DemuxByName2 filename case: "+name);
		}

		final String name;
		final String option;
		final String value;
		final String baselineOut1;
		final String fixedOut1;
		final String baselineOutu1;
		final String fixedOutu1;
		final String baselineOutu2;
		final String fixedOutu2;
		final boolean baselineReturned;
	}

	private enum Phase{
		BASELINE("baseline"),
		FIXED("fixed");

		Phase(final String name_){
			name=name_;
		}

		static Phase forName(final String name){
			for(final Phase phase : values()){
				if(phase.name.equals(name)){return phase;}
			}
			throw new IllegalArgumentException("Unknown DemuxByName2 filename phase: "+name);
		}

		final String name;
	}

	private static final class Result{
		Result(final Case testCase_, final Phase phase_, final String[] args_,
				final boolean returned_, final Throwable thrown_, final byte[] stdoutBytes_,
				final byte[] stderrBytes_, final Snapshot before_, final Snapshot after_,
				final Observation observation_){
			testCase=testCase_;
			phase=phase_;
			args=args_;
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

		String thrownTopFrame(){
			if(thrown==null || thrown.getStackTrace().length<1){return "";}
			final StackTraceElement ste=thrown.getStackTrace()[0];
			return ste.getClassName()+"."+ste.getMethodName();
		}

		final Case testCase;
		final Phase phase;
		final String[] args;
		final boolean returned;
		final Throwable thrown;
		final byte[] stdoutBytes;
		final byte[] stderrBytes;
		final Snapshot before;
		final Snapshot after;
		final Observation observation;
	}

	private static final class Observation{
		Observation(final String in1_, final String out1_, final String outu1_,
				final String outu2_){
			in1=in1_;
			out1=out1_;
			outu1=outu1_;
			outu2=outu2_;
		}

		static Observation make(final DemuxByName2 tool) throws Exception{
			return new Observation(scalar(IN1.get(tool)), scalar(OUT1.get(tool)),
				scalar(OUTU1.get(tool)), scalar(OUTU2.get(tool)));
		}

		static final Observation EMPTY=new Observation("", "", "", "");

		final String in1;
		final String out1;
		final String outu1;
		final String outu2;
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
			DemuxByName2FilenameTest.append(sb, prefix+"Files", entries);
			final ArrayList<String> names=new ArrayList<String>(bytes.keySet());
			Collections.sort(names);
			final StringBuilder out=new StringBuilder();
			for(final String name : names){
				if(out.length()>0){out.append(',');}
				out.append(name).append('=').append(hex(bytes.get(name)));
			}
			DemuxByName2FilenameTest.append(sb, prefix+"Bytes", out.toString());
		}

		final ArrayList<String> entries;
		final LinkedHashMap<String, byte[]> bytes;
	}

	/*--------------------------------------------------------------*/
	/*----------------          Constants           ----------------*/
	/*--------------------------------------------------------------*/

	private static final String READS="reads.fq";
	private static final String STDOUT="report.stdout";
	private static final String STDERR="report.stderr";
	private static final String SUMMARY="summary.tsv";
	private static final byte[] FASTQ_BYTES="@r\nACGT\n+\nIIII\n".getBytes(StandardCharsets.US_ASCII);
	private static final char[] HEX="0123456789abcdef".toCharArray();
	private static final Field IN1;
	private static final Field OUT1;
	private static final Field OUTU1;
	private static final Field OUTU2;

	static{
		try{
			IN1=field("in1");
			OUT1=field("out1");
			OUTU1=field("outu1");
			OUTU2=field("outu2");
		}catch(final Exception e){
			throw new RuntimeException(e);
		}
	}

}
