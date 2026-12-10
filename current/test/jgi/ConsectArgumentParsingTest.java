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

import jgi.Consect;
import parse.Parse;

/**
 * Baseline observations for Consect filenames containing equals signs.
 * Each case runs in a fresh JVM.
 * @author Jean
 */
public final class ConsectArgumentParsingTest{

	/** Requires case and an empty cwd in dir. */
	public static void main(final String[] args) throws Exception{
		Case testCase=null;
		Mode mode=null;
		String directory=null;
		for(final String arg : args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			require(pair.length==2, "Expected flag=value: "+arg);
			if(pair[0].equals("case")){testCase=Case.forName(pair[1]);}
			else if(pair[0].equals("mode")){mode=Mode.forName(pair[1]);}
			else if(pair[0].equals("dir")){directory=pair[1];}
			else{throw new IllegalArgumentException("Unknown Consect argument parsing option: "+arg);}
		}
		require(testCase!=null, "Set case=<Consect argument parsing case>.");
		require(mode!=null, "Set mode=baseline|fixed.");
		require(directory!=null && !directory.isEmpty(), "Set dir=<empty case directory>.");

		final Path dir=Paths.get(directory).toAbsolutePath().normalize();
		final Path cwd=Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize();
		require(dir.equals(cwd), "Run each case with dir equal to the JVM working directory.");
		require(Files.isDirectory(dir), "Missing case directory: "+dir);
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			require(!stream.iterator().hasNext(), "Case directory must be empty: "+dir);
		}

		final Result result=runCase(testCase, mode, dir);
		writeSummary(dir, result);
		checkCase(result);
		System.out.println("CONSECT_ARGUMENT_PARSING case="+testCase.name+" mode="+mode.name+
			" returned="+result.returned+" stdoutBytes="+result.stdoutBytes.length+
			" stderrBytes="+result.stderrBytes.length+" thrown="+clean(result.thrown));
	}

	/** Runs one constructor-only or main observation. */
	private static Result runCase(final Case testCase, final Mode mode, final Path dir) throws Exception{
		for(final String name : testCase.filesToCreate){
			Files.write(dir.resolve(name), bytesFor(name), StandardOpenOption.CREATE_NEW);
		}

		final Snapshot before=Snapshot.make(dir);
		final ByteArrayOutputStream stdout=new ByteArrayOutputStream();
		final ByteArrayOutputStream stderr=new ByteArrayOutputStream();
		Consect consect=null;
		Throwable thrown=null;
		boolean returned=false;
		final PrintStream oldOut=System.out;
		final PrintStream oldErr=System.err;
		final PrintStream captureOut=makePrintStream(stdout);
		final PrintStream captureErr=makePrintStream(stderr);
		try{
			System.setOut(captureOut);
			System.setErr(captureErr);
			if(testCase.callMain){Consect.main(testCase.args);}
			else{consect=new Consect(testCase.args);}
			returned=true;
		}catch(final Throwable t){thrown=t;
		}finally{
			captureOut.flush();
			captureErr.flush();
			System.setOut(oldOut);
			System.setErr(oldErr);
		}

		final byte[] stdoutBytes=stdout.toByteArray();
		final byte[] stderrBytes=stderr.toByteArray();
		Files.write(dir.resolve(STDOUT), stdoutBytes, StandardOpenOption.CREATE_NEW);
		Files.write(dir.resolve(STDERR), stderrBytes, StandardOpenOption.CREATE_NEW);

		final ArrayList<String> observedInputs=returned && !testCase.callMain ?
			new ArrayList<String>(inputs(consect)) : null;
		final String observedOut=returned && !testCase.callMain ? output(consect) : null;
		return new Result(testCase, mode, returned, thrown, stdoutBytes, stderrBytes,
			before, Snapshot.make(dir), observedInputs, observedOut);
	}

	/** Writes exact captured bytes and file sets before any assertions about behavior. */
	private static void writeSummary(final Path dir, final Result result) throws IOException{
		final StringBuilder sb=new StringBuilder();
		sb.append("key\tvalue\n");
		append(sb, "case", result.testCase.name);
		append(sb, "mode", result.mode.name);
		append(sb, "returned", result.returned);
		append(sb, "thrown", clean(result.thrown));
		append(sb, "inputArg", result.testCase.inputArg());
		append(sb, "baselineInputValue", result.testCase.baselineInputValue());
		append(sb, "observedInputs", result.observedInputs);
		append(sb, "expectedInputs", result.testCase.expectedInputs(result.mode));
		append(sb, "observedOut", result.observedOut);
		append(sb, "expectedOut", result.testCase.expectedOut(result.mode));
		append(sb, "expectedFailure", result.testCase.expectedFailure(result.mode));
		append(sb, "expectedOutput", result.testCase.output(result.mode));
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
		final Mode mode=result.mode;
		require(result.returned==testCase.shouldReturn(mode),
			testCase.name+" return mismatch; thrown="+clean(result.thrown));
		if(testCase.shouldReturn(mode)){
			require(result.thrown==null, testCase.name+" had unexpected throwable "+clean(result.thrown));
		}else{
			final String expectedFailure=testCase.expectedFailure(mode);
			require(result.thrown!=null, testCase.name+" returned without a throwable.");
			require(expectedFailure!=null, testCase.name+" is missing an expected failure.");
			require(clean(result.thrown).indexOf(expectedFailure)>=0,
				testCase.name+" failed for the wrong reason: "+clean(result.thrown));
		}
		final ArrayList<String> expectedInputs=testCase.expectedInputs(mode);
		if(expectedInputs!=null){
			require(expectedInputs.equals(result.observedInputs),
				testCase.name+" observed inputs "+result.observedInputs+
				" instead of "+expectedInputs);
		}
		final String expectedOut=testCase.expectedOut(mode);
		if(expectedOut!=UNSET){
			require(equals(expectedOut, result.observedOut),
				testCase.name+" observed out="+result.observedOut+
				" instead of "+expectedOut);
		}
		final String output=testCase.output(mode);
		final String otherOutput=testCase.otherOutput(mode);
		if(output!=null){
			require(result.after.contains("file:"+output),
				testCase.name+" did not create expected output "+output);
		}
		if(otherOutput!=null){
			require(!result.after.contains("file:"+otherOutput),
				testCase.name+" unexpectedly created output "+otherOutput);
		}
		for(final String name : testCase.filesToCreate){
			require(result.after.contains("file:"+name), testCase.name+" lost input "+name);
			require(Arrays.equals(bytesFor(name), result.after.bytes(name)),
				testCase.name+" changed input bytes for "+name);
		}
		final ArrayList<String> expected=new ArrayList<String>(result.before.entries);
		expected.add("file:"+STDOUT);
		expected.add("file:"+STDERR);
		if(output!=null){expected.add("file:"+output);}
		Collections.sort(expected);
		require(expected.equals(result.after.entries),
			"Unexpected post-run files for "+testCase.name+": expected "+expected+
			" but found "+result.after.entries);
		final ArrayList<String> expectedSummary=new ArrayList<String>(expected);
		expectedSummary.add("file:"+SUMMARY);
		Collections.sort(expectedSummary);
		require(expectedSummary.equals(Snapshot.make(Paths.get(System.getProperty("user.dir"))).entries),
			"Unexpected post-summary files for "+testCase.name);
	}

	@SuppressWarnings("unchecked")
	private static ArrayList<String> inputs(final Consect consect) throws Exception{
		final Field field=Consect.class.getDeclaredField("in");
		field.setAccessible(true);
		return (ArrayList<String>)field.get(consect);
	}

	private static String output(final Consect consect) throws Exception{
		final Field field=Consect.class.getDeclaredField("out");
		field.setAccessible(true);
		return (String)field.get(consect);
	}

	private static byte[] bytesFor(final String name){
		if(name.equals(ORIGINAL) || name.startsWith("original")){
			return ORIGINAL_BYTES;
		}
		if(name.equals(CORRECTED1) || name.startsWith("corrected1")){
			return CORRECTED_Q20_BYTES;
		}
		return CORRECTED_Q30_BYTES;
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

	private static boolean equals(final Object a, final Object b){
		return a==null ? b==null : a.equals(b);
	}

	private static String clean(final Object value){
		if(value==null){return "";}
		return String.valueOf(value).replace("\\", "\\\\").replace("\t", "\\t").replace("\r", "\\r").replace("\n", "\\n");
	}

	private static PrintStream makePrintStream(final ByteArrayOutputStream baos) throws UnsupportedEncodingException{
		return new PrintStream(baos, true, "UTF-8");
	}

	private static void require(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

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

		private Snapshot(final ArrayList<String> entries_, final LinkedHashMap<String, byte[]> bytes_){
			entries=entries_;
			bytes=bytes_;
		}

		boolean contains(final String entry){return entries.contains(entry);}
		byte[] bytes(final String name){return bytes.get(name);}

		void append(final StringBuilder sb, final String prefix){
			ConsectArgumentParsingTest.append(sb, prefix+"Files", entries.toString());
			ConsectArgumentParsingTest.append(sb, prefix+"Bytes", bytesHex());
		}

		private String bytesHex(){
			final StringBuilder sb=new StringBuilder();
			for(final String name : bytes.keySet()){
				if(sb.length()>0){sb.append(',');}
				sb.append(name).append('=').append(hex(bytes.get(name)));
			}
			return sb.toString();
		}

		final ArrayList<String> entries;
		final LinkedHashMap<String, byte[]> bytes;
	}

	private static final class Result{
		Result(final Case testCase_, final Mode mode_,
				final boolean returned_, final Throwable thrown_,
				final byte[] stdoutBytes_, final byte[] stderrBytes_,
				final Snapshot before_, final Snapshot after_,
				final ArrayList<String> observedInputs_, final String observedOut_){
			testCase=testCase_;
			mode=mode_;
			returned=returned_;
			thrown=thrown_;
			stdoutBytes=stdoutBytes_;
			stderrBytes=stderrBytes_;
			before=before_;
			after=after_;
			observedInputs=observedInputs_;
			observedOut=observedOut_;
		}

		final Case testCase;
		final Mode mode;
		final boolean returned;
		final Throwable thrown;
		final byte[] stdoutBytes;
		final byte[] stderrBytes;
		final Snapshot before;
		final Snapshot after;
		final ArrayList<String> observedInputs;
		final String observedOut;
	}

	private enum Mode{
		BASELINE("baseline"),
		FIXED("fixed");

		static Mode forName(final String name){
			for(final Mode mode : values()){
				if(mode.name.equals(name)){return mode;}
			}
			throw new IllegalArgumentException("Unknown mode: "+name);
		}

		Mode(final String name_){
			name=name_;
		}

		final String name;
	}

	private enum Case{
		PLAIN("plain-control", false,
			new String[]{ORIGINAL, CORRECTED1, CORRECTED2},
			new String[]{"in="+ORIGINAL+","+CORRECTED1+","+CORRECTED2, "out="+OUT},
			list(ORIGINAL, CORRECTED1, CORRECTED2), list(ORIGINAL, CORRECTED1, CORRECTED2),
			OUT, OUT, true, true, null, null, null, null),
		IN_FIRST_EQUALS("in-first-equals", false,
			new String[]{"original=first.fq", CORRECTED1, CORRECTED2},
			new String[]{"in=original=first.fq,"+CORRECTED1+","+CORRECTED2, "out="+OUT},
			null, list("original=first.fq", CORRECTED1, CORRECTED2),
			UNSET, OUT, false, true, "at least three input files", null, null, null),
		IN_SECOND_EQUALS("in-second-equals", false,
			new String[]{ORIGINAL, "corrected=second.fq", CORRECTED2},
			new String[]{"in="+ORIGINAL+",corrected=second.fq,"+CORRECTED2, "out="+OUT},
			null, list(ORIGINAL, "corrected=second.fq", CORRECTED2),
			UNSET, OUT, false, true, "at least three input files", null, null, null),
		IN_THIRD_EQUALS("in-third-equals", false,
			new String[]{ORIGINAL, CORRECTED1, "corrected=third.fq", "corrected"},
			new String[]{"in="+ORIGINAL+","+CORRECTED1+",corrected=third.fq", "out="+OUT},
			list(ORIGINAL, CORRECTED1, "corrected"), list(ORIGINAL, CORRECTED1, "corrected=third.fq"),
			OUT, OUT, true, true, null, null, null, null),
		OUT_EQUALS_MAIN("out-equals-main", true,
			new String[]{ORIGINAL, CORRECTED1, CORRECTED2},
			new String[]{"in="+ORIGINAL+","+CORRECTED1+","+CORRECTED2, "out=truncated=intended.fq"},
			null, null, UNSET, UNSET, true, true, null, null,
			"truncated", "truncated=intended.fq"),
		EQUALS_OUTPUT_ALIAS("equals-output-alias", false,
			new String[]{"original=first.fq", CORRECTED1, CORRECTED2},
			new String[]{"in=original=first.fq,"+CORRECTED1+","+CORRECTED2,
				"out=original=first.fq"},
			null, null, UNSET, UNSET, false, false,
			"at least three input files", "aliases input file", null, null),
		EMPTY_OUT("empty-out", false,
			new String[]{ORIGINAL, CORRECTED1, CORRECTED2},
			new String[]{"in="+ORIGINAL+","+CORRECTED1+","+CORRECTED2, "out="},
			list(ORIGINAL, CORRECTED1, CORRECTED2), list(ORIGINAL, CORRECTED1, CORRECTED2),
			null, null, true, true, null, null, null, null),
		POSITIONAL_EQUALS("positional-equals", false,
			new String[]{ORIGINAL, CORRECTED1, "positional=third.fq"},
			new String[]{"in="+ORIGINAL+","+CORRECTED1, "positional=third.fq", "out="+OUT},
			list(ORIGINAL, CORRECTED1, "positional=third.fq"),
			list(ORIGINAL, CORRECTED1, "positional=third.fq"),
			OUT, OUT, true, true, null, null, null, null);

		static Case forName(final String name){
			for(final Case testCase : values()){
				if(testCase.name.equals(name)){return testCase;}
			}
			throw new IllegalArgumentException("Unknown case: "+name);
		}

		Case(final String name_, final boolean callMain_, final String[] filesToCreate_,
				final String[] caseArgs_,
				final ArrayList<String> baselineExpectedInputs_,
				final ArrayList<String> fixedExpectedInputs_,
				final String baselineExpectedOut_, final String fixedExpectedOut_,
				final boolean baselineShouldReturn_, final boolean fixedShouldReturn_,
				final String baselineExpectedFailure_, final String fixedExpectedFailure_,
				final String baselineOutput_, final String fixedOutput_){
			name=name_;
			callMain=callMain_;
			filesToCreate=filesToCreate_;
			baselineExpectedInputs=baselineExpectedInputs_;
			fixedExpectedInputs=fixedExpectedInputs_;
			baselineExpectedOut=baselineExpectedOut_;
			fixedExpectedOut=fixedExpectedOut_;
			baselineShouldReturn=baselineShouldReturn_;
			fixedShouldReturn=fixedShouldReturn_;
			baselineExpectedFailure=baselineExpectedFailure_;
			fixedExpectedFailure=fixedExpectedFailure_;
			baselineOutput=baselineOutput_;
			fixedOutput=fixedOutput_;
			final ArrayList<String> argList=new ArrayList<String>();
			argList.addAll(Arrays.asList(caseArgs_));
			argList.add("qin=33");
			argList.add("qout=33");
			argList.add("t=1");
			argList.add("ow=t");
			args=argList.toArray(new String[argList.size()]);
		}

		String inputArg(){
			for(final String arg : args){
				if(arg.startsWith("in=")){return arg;}
			}
			return "";
		}

		String baselineInputValue(){
			final String inputArg=inputArg();
			if(inputArg.length()<1){return "";}
			final String[] split=inputArg.split("=");
			return split.length>1 ? split[1] : null;
		}

		ArrayList<String> expectedInputs(final Mode mode){
			return mode==Mode.BASELINE ? baselineExpectedInputs : fixedExpectedInputs;
		}

		String expectedOut(final Mode mode){
			return mode==Mode.BASELINE ? baselineExpectedOut : fixedExpectedOut;
		}

		String expectedFailure(final Mode mode){
			return mode==Mode.BASELINE ? baselineExpectedFailure : fixedExpectedFailure;
		}

		boolean shouldReturn(final Mode mode){
			return mode==Mode.BASELINE ? baselineShouldReturn : fixedShouldReturn;
		}

		String output(final Mode mode){
			return mode==Mode.BASELINE ? baselineOutput : fixedOutput;
		}

		String otherOutput(final Mode mode){
			return mode==Mode.BASELINE ? fixedOutput : baselineOutput;
		}

		final String name;
		final boolean callMain;
		final String[] filesToCreate;
		final String[] args;
		final ArrayList<String> baselineExpectedInputs;
		final ArrayList<String> fixedExpectedInputs;
		final String baselineExpectedOut;
		final String fixedExpectedOut;
		final boolean baselineShouldReturn;
		final boolean fixedShouldReturn;
		final String baselineExpectedFailure;
		final String fixedExpectedFailure;
		final String baselineOutput;
		final String fixedOutput;
	}

	private static ArrayList<String> list(final String...names){
		return new ArrayList<String>(Arrays.asList(names));
	}

	private static final String ORIGINAL="original.fq";
	private static final String CORRECTED1="corrected1.fq";
	private static final String CORRECTED2="corrected2.fq";
	private static final String OUT="out.fq";
	private static final String SUMMARY="summary.tsv";
	private static final String STDOUT="report.stdout";
	private static final String STDERR="report.stderr";
	private static final String UNSET="__unset__";

	private static final byte[] ORIGINAL_BYTES=("@read0\nAAAA\n+\n++++\n").getBytes(StandardCharsets.UTF_8);
	private static final byte[] CORRECTED_Q20_BYTES=("@read0\nAAAA\n+\n5555\n").getBytes(StandardCharsets.UTF_8);
	private static final byte[] CORRECTED_Q30_BYTES=("@read0\nAAAA\n+\n????\n").getBytes(StandardCharsets.UTF_8);
	private static final char[] HEX="0123456789abcdef".toCharArray();
}
