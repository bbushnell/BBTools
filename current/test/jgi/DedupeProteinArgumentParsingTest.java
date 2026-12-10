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
import java.util.Objects;

import fileIO.ByteStreamWriter;
import jgi.DedupeProtein;
import parse.Parse;
import shared.Shared;

/**
 * Constructor-only observations for DedupeProtein filenames containing equals signs.
 * Each case runs the constructor only, in a fresh JVM and empty working directory.
 * @author Jean
 */
public final class DedupeProteinArgumentParsingTest{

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
			else{throw new IllegalArgumentException("Unknown DedupeProtein argument parsing option: "+arg);}
		}
		require(testCase!=null, "Set case=<DedupeProtein argument parsing case>.");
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
		System.out.println("DEDUPEPROTEIN_ARGUMENT_PARSING case="+testCase.name+
			" returned="+result.returned+" stdoutBytes="+result.stdoutBytes.length+
			" stderrBytes="+result.stderrBytes.length+" thrown="+clean(result.thrown));
	}

	/** Creates exact input files, constructs DedupeProtein, and captures streams plus case-directory names and bytes. */
	private static Result runCase(final Case testCase, final Path dir) throws Exception{
		for(final String name : testCase.filesToCreate){
			Files.write(dir.resolve(name), bytesFor(name), StandardOpenOption.CREATE_NEW);
		}

		final Snapshot before=Snapshot.make(dir);
		final ByteArrayOutputStream stdout=new ByteArrayOutputStream();
		final ByteArrayOutputStream stderr=new ByteArrayOutputStream();
		Throwable thrown=null;
		boolean returned=false;
		DedupeProtein dedupeProtein=null;
		Observation observation=null;
		Cleanup cleanup=Cleanup.NO_WRITER;
		Snapshot afterConstruction=null;
		Snapshot afterCleanup=null;
		final PrintStream oldOut=System.out;
		final PrintStream oldErr=System.err;
		final PrintStream captureOut=makePrintStream(stdout);
		final PrintStream captureErr=makePrintStream(stderr);
		try{
			System.setOut(captureOut);
			System.setErr(captureErr);
			dedupeProtein=new DedupeProtein(testCase.args);
			returned=true;
		}catch(final Throwable t){
			thrown=t;
		}finally{
			captureOut.flush();
			captureErr.flush();
			System.setOut(oldOut);
			System.setErr(oldErr);
		}
		try{
			if(dedupeProtein!=null){observation=Observation.make(dedupeProtein);}
			afterConstruction=Snapshot.make(dir);
		}finally{
			try{
				cleanup=cleanupDuplicateWriter(dedupeProtein);
			}finally{
				try{
					if(dedupeProtein!=null){
						Shared.closeStream((PrintStream)field("outstream").get(dedupeProtein));
					}
				}finally{
					afterCleanup=Snapshot.make(dir);
				}
			}
		}

		final Result result=new Result(testCase, returned, thrown,
			stdout.toByteArray(), stderr.toByteArray(), before, afterConstruction, afterCleanup,
			observation, cleanup);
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
		append(sb, "baselineIn1", result.testCase.baselineIn1);
		append(sb, "fixedIn1", result.testCase.fixedIn1);
		append(sb, "baselineIn2", result.testCase.baselineIn2);
		append(sb, "fixedIn2", result.testCase.fixedIn2);
		append(sb, "baselineOut", result.testCase.baselineOut);
		append(sb, "fixedOut", result.testCase.fixedOut);
		append(sb, "baselineClusterFilePattern", result.testCase.baselineClusterFilePattern);
		append(sb, "fixedClusterFilePattern", result.testCase.fixedClusterFilePattern);
		append(sb, "baselineOutbest", result.testCase.baselineOutbest);
		append(sb, "fixedOutbest", result.testCase.fixedOutbest);
		append(sb, "baselineOutcsf", result.testCase.baselineOutcsf);
		append(sb, "fixedOutcsf", result.testCase.fixedOutcsf);
		append(sb, "baselineOutgraph", result.testCase.baselineOutgraph);
		append(sb, "fixedOutgraph", result.testCase.fixedOutgraph);
		append(sb, "baselineOutdupe", result.testCase.baselineOutdupe);
		append(sb, "fixedOutdupe", result.testCase.fixedOutdupe);
		append(sb, "observedRawIn1", result.observedIn1());
		append(sb, "observedRawIn2", result.observedIn2());
		append(sb, "observedRawOut", result.observedOut());
		append(sb, "observedRawClusterFilePattern", result.observedClusterFilePattern());
		append(sb, "observedRawOutbest", result.observedOutbest());
		append(sb, "observedRawOutcsf", result.observedOutcsf());
		append(sb, "observedRawOutgraph", result.observedOutgraph());
		append(sb, "observedRawOutdupe", result.observedOutdupe());
		append(sb, "observedDupeWriterPresent", result.observedDupeWriterPresent());
		append(sb, "observedDupeWriterState", result.observedDupeWriterState());
		append(sb, "cleanupDupeCloseError", result.cleanup.dupeCloseError);
		append(sb, "cleanupDupeWriterState", result.cleanup.dupeWriterState);
		append(sb, "cleanupThrown", clean(result.cleanup.thrown));
		append(sb, "stdoutHex", hex(result.stdoutBytes));
		append(sb, "stderrHex", hex(result.stderrBytes));
		append(sb, "stdoutText", new String(result.stdoutBytes, StandardCharsets.UTF_8));
		append(sb, "stderrText", new String(result.stderrBytes, StandardCharsets.UTF_8));
		result.before.append(sb, "before");
		result.afterConstruction.append(sb, "afterConstruction");
		result.afterCleanup.append(sb, "afterCleanup");
		Files.write(dir.resolve(SUMMARY), sb.toString().getBytes(StandardCharsets.UTF_8),
			StandardOpenOption.CREATE_NEW);
	}

	private static void checkCase(final Result result) throws IOException{
		final Case testCase=result.testCase;
		final String expectedThrown=testCase.expectedThrown();
		final String expectedOutdupe=testCase.expectedOutdupe();
		if(expectedThrown==null){
			require(result.returned, testCase.name+" threw "+clean(result.thrown));
			require(result.thrown==null, testCase.name+
				" had unexpected throwable "+clean(result.thrown));
			require(Objects.equals(testCase.expectedIn1(), result.observedIn1()),
				testCase.name+" observed raw in1 "+result.observedIn1()+
				" instead of expected "+testCase.expectedIn1());
			require(Objects.equals(testCase.expectedIn2(), result.observedIn2()),
				testCase.name+" observed raw in2 "+result.observedIn2()+
				" instead of expected "+testCase.expectedIn2());
			require(Objects.equals(testCase.expectedOut(), result.observedOut()),
				testCase.name+" observed raw out "+result.observedOut()+
				" instead of expected "+testCase.expectedOut());
			require(Objects.equals(testCase.expectedClusterFilePattern(),
					result.observedClusterFilePattern()),
				testCase.name+" observed raw clusterFilePattern "+
				result.observedClusterFilePattern()+" instead of expected "+
				testCase.expectedClusterFilePattern());
			require(Objects.equals(testCase.expectedOutbest(), result.observedOutbest()),
				testCase.name+" observed raw outbest "+result.observedOutbest()+
				" instead of expected "+testCase.expectedOutbest());
			require(Objects.equals(testCase.expectedOutcsf(), result.observedOutcsf()),
				testCase.name+" observed raw outcsf "+result.observedOutcsf()+
				" instead of expected "+testCase.expectedOutcsf());
			require(Objects.equals(testCase.expectedOutgraph(), result.observedOutgraph()),
				testCase.name+" observed raw outgraph "+result.observedOutgraph()+
				" instead of expected "+testCase.expectedOutgraph());
		}else{
			require(!result.returned, testCase.name+" unexpectedly returned");
			require(expectedThrown.equals(clean(result.thrown)),
				testCase.name+" threw "+clean(result.thrown)+" instead of "+expectedThrown);
			require(result.observation==null,
				testCase.name+" unexpectedly claimed raw fields after constructor failure");
		}
		require(Objects.equals(expectedOutdupe, result.observedOutdupe()),
			testCase.name+" observed raw outdupe "+result.observedOutdupe()+
			" instead of expected "+expectedOutdupe);
		require(result.observedDupeWriterPresent()==(expectedOutdupe!=null),
			testCase.name+" observed duplicate writer presence "+
			result.observedDupeWriterPresent()+" instead of "+(expectedOutdupe!=null));
		if(expectedOutdupe==null){
			require(result.observedDupeWriterState()==null,
				testCase.name+" unexpectedly observed duplicate writer state "+
				result.observedDupeWriterState());
			require(result.cleanup.dupeCloseError==null,
				testCase.name+" unexpectedly closed a duplicate writer with result "+
				result.cleanup.dupeCloseError);
			require(result.cleanup.dupeWriterState==null,
				testCase.name+" unexpectedly observed cleanup duplicate writer state "+
				result.cleanup.dupeWriterState);
		}else{
			require(result.observedDupeWriterState()==Thread.State.NEW,
				testCase.name+" observed duplicate writer state "+
				result.observedDupeWriterState()+" instead of "+Thread.State.NEW);
			require(Boolean.FALSE.equals(result.cleanup.dupeCloseError),
				testCase.name+" duplicate closeBeforeStart returned "+
				result.cleanup.dupeCloseError);
			require(result.cleanup.dupeWriterState==Thread.State.NEW,
				testCase.name+" duplicate writer state after cleanup was "+
				result.cleanup.dupeWriterState+" instead of "+Thread.State.NEW);
		}
		require(result.cleanup.thrown==null,
			testCase.name+" duplicate writer cleanup threw "+clean(result.cleanup.thrown));
		for(final String name : testCase.filesToCreate){
			require(result.afterConstruction.contains("file:"+name),
				testCase.name+" lost input after construction "+name);
			require(result.afterCleanup.contains("file:"+name),
				testCase.name+" lost input after cleanup "+name);
			require(Arrays.equals(bytesFor(name), result.afterConstruction.bytes(name)),
				testCase.name+" changed input bytes during construction for "+name);
			require(Arrays.equals(bytesFor(name), result.afterCleanup.bytes(name)),
				testCase.name+" changed input bytes during cleanup for "+name);
		}
		final ArrayList<String> expectedBefore=expectedEntries(testCase.filesToCreate);
		require(result.before.entries.equals(expectedBefore),
			testCase.name+" unexpected starting files: expected="+expectedBefore+
			" observed="+result.before.entries);
		final ArrayList<String> expectedAfter=expectedEntries(testCase.filesToCreate);
		if(expectedOutdupe!=null){addIfPresent(expectedAfter, "file:"+expectedOutdupe);}
		Collections.sort(expectedAfter);
		require(result.afterConstruction.entries.equals(expectedAfter),
			testCase.name+" unexpected files after construction: expected="+expectedAfter+
			" observed="+result.afterConstruction.entries);
		require(result.afterCleanup.entries.equals(expectedAfter),
			testCase.name+" unexpected files after cleanup: expected="+expectedAfter+
			" observed="+result.afterCleanup.entries);
		if(expectedOutdupe!=null){
			require(result.afterConstruction.bytes(expectedOutdupe).length==0,
				testCase.name+" duplicate output after construction was not zero bytes");
			require(result.afterCleanup.bytes(expectedOutdupe).length==0,
				testCase.name+" duplicate output after cleanup was not zero bytes");
		}
		for(final String name : testCase.outputsThatMustStayAbsent(expectedOutdupe)){
			require(!result.afterConstruction.contains("file:"+name),
				testCase.name+" unexpectedly opened output during construction "+name);
			require(!result.afterCleanup.contains("file:"+name),
				testCase.name+" unexpectedly retained output after cleanup "+name);
		}

		final ArrayList<String> expectedSummary=new ArrayList<String>(result.afterCleanup.entries);
		expectedSummary.add("file:"+STDOUT);
		expectedSummary.add("file:"+STDERR);
		expectedSummary.add("file:"+SUMMARY);
		Collections.sort(expectedSummary);
		require(expectedSummary.equals(Snapshot.make(Paths.get(System.getProperty("user.dir"))).entries),
			"Unexpected post-summary files for "+testCase.name);
	}

	private static String[] rawArray(final DedupeProtein dedupeProtein, final String name) throws Exception{
		final String[] values=(String[])field(name).get(dedupeProtein);
		return values==null ? null : values.clone();
	}

	private static String rawString(final DedupeProtein dedupeProtein, final String name) throws Exception{
		return (String)field(name).get(dedupeProtein);
	}

	private static Field field(final String name) throws Exception{
		final Field field=DedupeProtein.class.getDeclaredField(name);
		field.setAccessible(true);
		return field;
	}

	private static ByteStreamWriter rawDupeWriter(final DedupeProtein dedupeProtein) throws Exception{
		return (ByteStreamWriter)field("dupeWriter").get(dedupeProtein);
	}

	private static Cleanup cleanupDuplicateWriter(final DedupeProtein dedupeProtein)
			throws Exception{
		if(dedupeProtein==null){return Cleanup.NO_WRITER;}
		final ByteStreamWriter dupeWriter=rawDupeWriter(dedupeProtein);
		if(dupeWriter==null){return Cleanup.NO_WRITER;}
		try{
			return new Cleanup(Boolean.valueOf(dupeWriter.closeBeforeStart()),
				dupeWriter.getState(), null);
		}catch(final Throwable t){
			return new Cleanup(null, dupeWriter.getState(), t);
		}
	}

	private static ArrayList<String> list(final String... values){
		return values==null ? null : new ArrayList<String>(Arrays.asList(values));
	}

	private static void addIfPresent(final ArrayList<String> names, final String name){
		if(name!=null && !names.contains(name)){names.add(name);}
	}

	private static ArrayList<String> expectedEntries(final String[] names){
		final ArrayList<String> entries=new ArrayList<String>();
		for(final String name : names){entries.add("file:"+name);}
		Collections.sort(entries);
		return entries;
	}

	private static byte[] bytesFor(final String name){
		return (">"+name+"\nACDEFGHIKLMNPQRSTVWY\n").getBytes(StandardCharsets.UTF_8);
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
			DedupeProteinArgumentParsingTest.append(sb, prefix+"Files", entries.toString());
			DedupeProteinArgumentParsingTest.append(sb, prefix+"Bytes", bytesHex());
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
		static Observation make(final DedupeProtein dedupeProtein) throws Exception{
			final ByteStreamWriter dupeWriter=rawDupeWriter(dedupeProtein);
			return new Observation(rawArray(dedupeProtein, "in1"), rawArray(dedupeProtein, "in2"),
				rawString(dedupeProtein, "out"), rawString(dedupeProtein, "clusterFilePattern"),
				rawString(dedupeProtein, "outbest"), rawString(dedupeProtein, "outcsf"),
				rawString(dedupeProtein, "outgraph"), rawString(dedupeProtein, "outdupe"),
				dupeWriter!=null, dupeWriter==null ? null : dupeWriter.getState());
		}

		Observation(final String[] in1_, final String[] in2_, final String out_,
				final String clusterFilePattern_, final String outbest_, final String outcsf_,
				final String outgraph_, final String outdupe_, final boolean dupeWriterPresent_,
				final Thread.State dupeWriterState_){
			in1=in1_;
			in2=in2_;
			out=out_;
			clusterFilePattern=clusterFilePattern_;
			outbest=outbest_;
			outcsf=outcsf_;
			outgraph=outgraph_;
			outdupe=outdupe_;
			dupeWriterPresent=dupeWriterPresent_;
			dupeWriterState=dupeWriterState_;
		}

		final String[] in1;
		final String[] in2;
		final String out;
		final String clusterFilePattern;
		final String outbest;
		final String outcsf;
		final String outgraph;
		final String outdupe;
		final boolean dupeWriterPresent;
		final Thread.State dupeWriterState;
	}

	private static final class Cleanup{
		Cleanup(final Boolean dupeCloseError_, final Thread.State dupeWriterState_,
				final Throwable thrown_){
			dupeCloseError=dupeCloseError_;
			dupeWriterState=dupeWriterState_;
			thrown=thrown_;
		}

		final Boolean dupeCloseError;
		final Thread.State dupeWriterState;
		final Throwable thrown;

		static final Cleanup NO_WRITER=new Cleanup(null, null, null);
	}

	private static final class Result{
		Result(final Case testCase_, final boolean returned_, final Throwable thrown_,
				final byte[] stdoutBytes_, final byte[] stderrBytes_,
				final Snapshot before_, final Snapshot afterConstruction_,
				final Snapshot afterCleanup_, final Observation observation_,
				final Cleanup cleanup_){
			testCase=testCase_;
			returned=returned_;
			thrown=thrown_;
			stdoutBytes=stdoutBytes_;
			stderrBytes=stderrBytes_;
			before=before_;
			afterConstruction=afterConstruction_;
			afterCleanup=afterCleanup_;
			observation=observation_;
			cleanup=cleanup_;
		}

		ArrayList<String> observedIn1(){
			return observation==null ? null : list(observation.in1);
		}

		ArrayList<String> observedIn2(){
			return observation==null ? null : list(observation.in2);
		}

		String observedOut(){
			return observation==null ? null : observation.out;
		}

		String observedClusterFilePattern(){
			return observation==null ? null : observation.clusterFilePattern;
		}

		String observedOutbest(){
			return observation==null ? null : observation.outbest;
		}

		String observedOutcsf(){
			return observation==null ? null : observation.outcsf;
		}

		String observedOutgraph(){
			return observation==null ? null : observation.outgraph;
		}

		String observedOutdupe(){
			return observation==null ? null : observation.outdupe;
		}

		boolean observedDupeWriterPresent(){
			return observation!=null && observation.dupeWriterPresent;
		}

		Thread.State observedDupeWriterState(){
			return observation==null ? null : observation.dupeWriterState;
		}

		final Case testCase;
		final boolean returned;
		final Throwable thrown;
		final byte[] stdoutBytes;
		final byte[] stderrBytes;
		final Snapshot before;
		final Snapshot afterConstruction;
		final Snapshot afterCleanup;
		final Observation observation;
		final Cleanup cleanup;
	}

	private enum Case{
		IN_EXTRA_EQUALS("in-extra-equals",
			new String[]{LEFT_EQUALS},
			new String[]{"in="+LEFT_EQUALS, "out="+MERGED_FA},
			list(LEFT), list(LEFT_EQUALS), null, null, MERGED_FA, MERGED_FA),
		IN1_ALIAS_EXTRA_EQUALS("in1-alias-extra-equals",
			new String[]{LEFT_EQUALS},
			new String[]{"in1="+LEFT_EQUALS, "out="+MERGED_FA},
			list(LEFT), list(LEFT_EQUALS), null, null, MERGED_FA, MERGED_FA),
		IN2_EXTRA_EQUALS("in2-extra-equals",
			new String[]{LEFT_FA, RIGHT_EQUALS},
			new String[]{"in="+LEFT_FA, "in2="+RIGHT_EQUALS, "out="+MERGED_FA},
			list(LEFT_FA), list(LEFT_FA), list(RIGHT), list(RIGHT_EQUALS), MERGED_FA, MERGED_FA),
		OUT_EXTRA_EQUALS("out-extra-equals",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_EQUALS},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED, MERGED_EQUALS),
		COMBINED_EXTRA_EQUALS("combined-extra-equals",
			new String[]{LEFT_EQUALS, RIGHT_EQUALS},
			new String[]{"in="+LEFT_EQUALS, "in2="+RIGHT_EQUALS, "out="+MERGED_EQUALS},
			list(LEFT), list(LEFT_EQUALS), list(RIGHT), list(RIGHT_EQUALS), MERGED, MERGED_EQUALS),
		ORDINARY_FILENAMES("ordinary-filenames",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA),
		PATTERN_EXTRA_EQUALS("pattern-extra-equals",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "pattern="+CLUSTER_PATTERN_EQUALS},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA,
			CLUSTER_PATTERN_BASELINE, CLUSTER_PATTERN_EQUALS, null, null, null, null, null, null),
		OUTBEST_EXTRA_EQUALS("outbest-extra-equals",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "outbest="+OUTBEST_EQUALS},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA,
			null, null, OUTBEST_BASELINE, OUTBEST_EQUALS, null, null, null, null),
		CSF_EXTRA_EQUALS("csf-extra-equals",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "csf="+CLUSTER_STATS_EQUALS},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA,
			null, null, null, null, CLUSTER_STATS_BASELINE, CLUSTER_STATS_EQUALS, null, null),
		OUTGRAPH_EXTRA_EQUALS("outgraph-extra-equals",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "outgraph="+OUTGRAPH_EQUALS},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA,
			null, null, null, null, null, null, OUTGRAPH_BASELINE, OUTGRAPH_EQUALS),
		ORDINARY_OUTPUT_OPTIONS("ordinary-output-options",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "pattern="+CLUSTER_PATTERN,
				"outbest="+OUTBEST, "csf="+CLUSTER_STATS, "outgraph="+OUTGRAPH},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA,
			CLUSTER_PATTERN, CLUSTER_PATTERN, OUTBEST, OUTBEST, CLUSTER_STATS, CLUSTER_STATS,
			OUTGRAPH, OUTGRAPH),
		IN_ALL_EQUALS("in-all-equals",
			new String[]{ALL_EQUALS},
			new String[]{"in===", "out="+MERGED_FA},
			null, list(ALL_EQUALS), null, null, null, MERGED_FA,
			null, null, null, null, null, null, null, null, null, null,
			Expectation.FIXED, BAD_PARAMETER+"in===", null),
		IN1_ALL_EQUALS("in1-all-equals",
			new String[]{ALL_EQUALS},
			new String[]{"in1===", "out="+MERGED_FA},
			null, list(ALL_EQUALS), null, null, null, MERGED_FA,
			null, null, null, null, null, null, null, null, null, null,
			Expectation.FIXED, BAD_PARAMETER+"in1===", null),
		IN2_ALL_EQUALS("in2-all-equals",
			new String[]{LEFT_FA, ALL_EQUALS},
			new String[]{"in="+LEFT_FA, "in2===", "out="+MERGED_FA},
			list(LEFT_FA), list(LEFT_FA), null, list(ALL_EQUALS), null, MERGED_FA,
			null, null, null, null, null, null, null, null, null, null,
			Expectation.FIXED, BAD_PARAMETER+"in2===", null),
		OUT_ALL_EQUALS("out-all-equals",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out==="},
			list(LEFT_FA), list(LEFT_FA), null, null, null, ALL_EQUALS,
			null, null, null, null, null, null, null, null, null, null,
			Expectation.FIXED, null, null),
		PATTERN_ALL_EQUALS_REJECTED("pattern-all-equals-rejected",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "pattern==="},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA,
			null, ALL_EQUALS, null, null, null, null, null, null, null, null,
			Expectation.FIXED, null, PATTERN_MISSING_PERCENT),
		OUTBEST_ALL_EQUALS("outbest-all-equals",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "outbest==="},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA,
			null, null, null, ALL_EQUALS, null, null, null, null, null, null,
			Expectation.FIXED, null, null),
		CSF_ALL_EQUALS("csf-all-equals",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "csf==="},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA,
			null, null, null, null, null, ALL_EQUALS, null, null, null, null,
			Expectation.FIXED, null, null),
		OUTGRAPH_ALL_EQUALS("outgraph-all-equals",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "outgraph==="},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA,
			null, null, null, null, null, null, null, ALL_EQUALS, null, null,
			Expectation.FIXED, null, null),
		OUTPUT_EMPTY_CONTROLS("output-empty-controls",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out=", "pattern=", "outbest=", "csf=", "outgraph="},
			list(LEFT_FA), list(LEFT_FA), null, null, null, null,
			null, null, null, null, null, null, null, null, null, null,
			Expectation.FIXED, null, null),
		OUTPUT_BARE_CONTROLS("output-bare-controls",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out", "pattern", "outbest", "csf", "outgraph"},
			list(LEFT_FA), list(LEFT_FA), null, null, null, null,
			null, null, null, null, null, null, null, null, null, null,
			Expectation.FIXED, null, null),
		IN_EMPTY("in-empty",
			new String[]{},
			new String[]{"in=", "out="+MERGED_FA},
			null, null, null, null, null, null,
			null, null, null, null, null, null, null, null, null, null,
			Expectation.FIXED, BAD_PARAMETER+"in=", BAD_PARAMETER+"in="),
		IN_BARE("in-bare",
			new String[]{},
			new String[]{"in", "out="+MERGED_FA},
			null, null, null, null, null, null,
			null, null, null, null, null, null, null, null, null, null,
			Expectation.FIXED, BAD_PARAMETER+"in", BAD_PARAMETER+"in"),
		IN2_EMPTY("in2-empty",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "in2=", "out="+MERGED_FA},
			list(LEFT_FA), list(LEFT_FA), null, null, null, null,
			null, null, null, null, null, null, null, null, null, null,
			Expectation.FIXED, BAD_PARAMETER+"in2=", BAD_PARAMETER+"in2="),
		IN2_BARE("in2-bare",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "in2", "out="+MERGED_FA},
			list(LEFT_FA), list(LEFT_FA), null, null, null, null,
			null, null, null, null, null, null, null, null, null, null,
			Expectation.FIXED, BAD_PARAMETER+"in2", BAD_PARAMETER+"in2"),
		OUTDUPLICATE_EXTRA_EQUALS("outduplicate-extra-equals",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "outduplicate="+OUTDUPE_EQUALS},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA,
			null, null, null, null, null, null, null, null, OUTDUPE_BASELINE, OUTDUPE_EQUALS),
		OUTD_ALL_EQUALS("outd-all-equals",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "outd==="},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA,
			null, null, null, null, null, null, null, null, null, OUTDUPE_ALL_EQUALS),
		OUTD_EMPTY("outd-empty",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "outd="},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA),
		OUTD_BARE("outd-bare",
			new String[]{LEFT_FA},
			new String[]{"in="+LEFT_FA, "out="+MERGED_FA, "outd"},
			list(LEFT_FA), list(LEFT_FA), null, null, MERGED_FA, MERGED_FA);

		static Case forName(final String name){
			for(final Case testCase : values()){
				if(testCase.name.equals(name)){return testCase;}
			}
			throw new IllegalArgumentException("Unknown case: "+name);
		}

		Case(final String name_, final String[] filesToCreate_, final String[] args_,
				final ArrayList<String> baselineIn1_, final ArrayList<String> fixedIn1_,
				final ArrayList<String> baselineIn2_, final ArrayList<String> fixedIn2_,
				final String baselineOut_, final String fixedOut_){
			this(name_, filesToCreate_, args_, baselineIn1_, fixedIn1_, baselineIn2_, fixedIn2_,
				baselineOut_, fixedOut_, null, null, null, null, null, null, null, null,
				null, null);
		}

		Case(final String name_, final String[] filesToCreate_, final String[] args_,
				final ArrayList<String> baselineIn1_, final ArrayList<String> fixedIn1_,
				final ArrayList<String> baselineIn2_, final ArrayList<String> fixedIn2_,
				final String baselineOut_, final String fixedOut_,
				final String baselineClusterFilePattern_, final String fixedClusterFilePattern_,
				final String baselineOutbest_, final String fixedOutbest_,
				final String baselineOutcsf_, final String fixedOutcsf_,
				final String baselineOutgraph_, final String fixedOutgraph_){
			this(name_, filesToCreate_, args_, baselineIn1_, fixedIn1_, baselineIn2_, fixedIn2_,
				baselineOut_, fixedOut_, baselineClusterFilePattern_, fixedClusterFilePattern_,
				baselineOutbest_, fixedOutbest_, baselineOutcsf_, fixedOutcsf_,
				baselineOutgraph_, fixedOutgraph_, null, null);
		}

		Case(final String name_, final String[] filesToCreate_, final String[] args_,
				final ArrayList<String> baselineIn1_, final ArrayList<String> fixedIn1_,
				final ArrayList<String> baselineIn2_, final ArrayList<String> fixedIn2_,
				final String baselineOut_, final String fixedOut_,
				final String baselineClusterFilePattern_, final String fixedClusterFilePattern_,
				final String baselineOutbest_, final String fixedOutbest_,
				final String baselineOutcsf_, final String fixedOutcsf_,
				final String baselineOutgraph_, final String fixedOutgraph_,
				final String baselineOutdupe_, final String fixedOutdupe_){
			this(name_, filesToCreate_, args_, baselineIn1_, fixedIn1_, baselineIn2_, fixedIn2_,
				baselineOut_, fixedOut_, baselineClusterFilePattern_, fixedClusterFilePattern_,
				baselineOutbest_, fixedOutbest_, baselineOutcsf_, fixedOutcsf_,
				baselineOutgraph_, fixedOutgraph_, baselineOutdupe_, fixedOutdupe_,
				Expectation.FIXED, null, null);
		}

		Case(final String name_, final String[] filesToCreate_, final String[] args_,
				final ArrayList<String> baselineIn1_, final ArrayList<String> fixedIn1_,
				final ArrayList<String> baselineIn2_, final ArrayList<String> fixedIn2_,
				final String baselineOut_, final String fixedOut_,
				final String baselineClusterFilePattern_, final String fixedClusterFilePattern_,
				final String baselineOutbest_, final String fixedOutbest_,
				final String baselineOutcsf_, final String fixedOutcsf_,
				final String baselineOutgraph_, final String fixedOutgraph_,
				final String baselineOutdupe_, final String fixedOutdupe_,
				final Expectation expectation_, final String baselineThrown_,
				final String fixedThrown_){
			name=name_;
			filesToCreate=filesToCreate_;
			args=appendCommon(args_);
			baselineIn1=baselineIn1_;
			fixedIn1=fixedIn1_;
			baselineIn2=baselineIn2_;
			fixedIn2=fixedIn2_;
			baselineOut=baselineOut_;
			fixedOut=fixedOut_;
			baselineClusterFilePattern=baselineClusterFilePattern_;
			fixedClusterFilePattern=fixedClusterFilePattern_;
			baselineOutbest=baselineOutbest_;
			fixedOutbest=fixedOutbest_;
			baselineOutcsf=baselineOutcsf_;
			fixedOutcsf=fixedOutcsf_;
			baselineOutgraph=baselineOutgraph_;
			fixedOutgraph=fixedOutgraph_;
			baselineOutdupe=baselineOutdupe_;
			fixedOutdupe=fixedOutdupe_;
			expectation=expectation_;
			baselineThrown=baselineThrown_;
			fixedThrown=fixedThrown_;
		}

		ArrayList<String> expectedIn1(){
			return expectation==Expectation.BASELINE ? baselineIn1 : fixedIn1;
		}

		ArrayList<String> expectedIn2(){
			return expectation==Expectation.BASELINE ? baselineIn2 : fixedIn2;
		}

		String expectedOut(){
			return expectation==Expectation.BASELINE ? baselineOut : fixedOut;
		}

		String expectedClusterFilePattern(){
			return expectation==Expectation.BASELINE ? baselineClusterFilePattern :
				fixedClusterFilePattern;
		}

		String expectedOutbest(){
			return expectation==Expectation.BASELINE ? baselineOutbest : fixedOutbest;
		}

		String expectedOutcsf(){
			return expectation==Expectation.BASELINE ? baselineOutcsf : fixedOutcsf;
		}

		String expectedOutgraph(){
			return expectation==Expectation.BASELINE ? baselineOutgraph : fixedOutgraph;
		}

		String expectedOutdupe(){
			return expectation==Expectation.BASELINE ? baselineOutdupe : fixedOutdupe;
		}

		String expectedThrown(){
			return expectation==Expectation.BASELINE ? baselineThrown : fixedThrown;
		}

		ArrayList<String> outputsThatMustStayAbsent(final String expectedOutdupe){
			final ArrayList<String> names=new ArrayList<String>();
			addIfPresent(names, baselineOut);
			addIfPresent(names, fixedOut);
			addIfPresent(names, baselineClusterFilePattern);
			addIfPresent(names, fixedClusterFilePattern);
			addIfPresent(names, baselineOutbest);
			addIfPresent(names, fixedOutbest);
			addIfPresent(names, baselineOutcsf);
			addIfPresent(names, fixedOutcsf);
			addIfPresent(names, baselineOutgraph);
			addIfPresent(names, fixedOutgraph);
			addIfPresent(names, baselineOutdupe);
			addIfPresent(names, fixedOutdupe);
			names.remove(expectedOutdupe);
			return names;
		}

		final String name;
		final String[] filesToCreate;
		final String[] args;
		final ArrayList<String> baselineIn1;
		final ArrayList<String> fixedIn1;
		final ArrayList<String> baselineIn2;
		final ArrayList<String> fixedIn2;
		final String baselineOut;
		final String fixedOut;
		final String baselineClusterFilePattern;
		final String fixedClusterFilePattern;
		final String baselineOutbest;
		final String fixedOutbest;
		final String baselineOutcsf;
		final String fixedOutcsf;
		final String baselineOutgraph;
		final String fixedOutgraph;
		final String baselineOutdupe;
		final String fixedOutdupe;
		final Expectation expectation;
		final String baselineThrown;
		final String fixedThrown;
	}

	private enum Expectation{
		BASELINE,
		FIXED
	}

	private static String[] appendCommon(final String[] args){
		final ArrayList<String> list=new ArrayList<String>(Arrays.asList(args));
		list.add("k=5");
		list.add("nam=1");
		list.add("t=1");
		list.add("am=f");
		list.add("ac=f");
		list.add("fo=f");
		list.add("cluster=f");
		list.add("pc=f");
		list.add("ow=f");
		return list.toArray(new String[list.size()]);
	}

	/*--------------------------------------------------------------*/
	/*----------------          Constants           ----------------*/
	/*--------------------------------------------------------------*/

	private static final String LEFT="left";
	private static final String RIGHT="right";
	private static final String MERGED="merged";
	private static final String LEFT_FA="left.fa";
	private static final String MERGED_FA="merged.fa";
	private static final String LEFT_EQUALS="left=part.fa";
	private static final String RIGHT_EQUALS="right=part.fa";
	private static final String MERGED_EQUALS="merged=part.fa";
	private static final String CLUSTER_PATTERN="cluster%.fa";
	private static final String CLUSTER_PATTERN_BASELINE="cluster%";
	private static final String CLUSTER_PATTERN_EQUALS="cluster%=part.fa";
	private static final String OUTBEST="best.fa";
	private static final String OUTBEST_BASELINE="best";
	private static final String OUTBEST_EQUALS="best=part.fa";
	private static final String CLUSTER_STATS="clusters.tsv";
	private static final String CLUSTER_STATS_BASELINE="clusters";
	private static final String CLUSTER_STATS_EQUALS="clusters=stats.tsv";
	private static final String OUTGRAPH="graph.dot";
	private static final String OUTGRAPH_BASELINE="graph";
	private static final String OUTGRAPH_EQUALS="graph=part.dot";
	private static final String ALL_EQUALS="==";
	private static final String OUTDUPE_BASELINE="dupes";
	private static final String OUTDUPE_EQUALS="dupes=part.fa";
	private static final String OUTDUPE_ALL_EQUALS="==";
	private static final String BAD_PARAMETER="java.lang.AssertionError: Bad parameter: ";
	private static final String PATTERN_MISSING_PERCENT=
		"java.lang.AssertionError: pattern must contain the % symbol.";
	private static final String SUMMARY="summary.tsv";
	private static final String STDOUT="report.stdout";
	private static final String STDERR="report.stderr";
	private static final char[] HEX="0123456789abcdef".toCharArray();
}
