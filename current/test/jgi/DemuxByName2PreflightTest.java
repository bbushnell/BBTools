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
 * Constructor-only baselines for DemuxByName2 preflight validation.
 * Each case runs in a fresh JVM and never calls product main(), process(),
 * or opens product output writers.
 * @author Jean
 * @date Dec 7, 2026
 */
public final class DemuxByName2PreflightTest{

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
			}else{throw new IllegalArgumentException("Unknown DemuxByName2 preflight option: "+arg);}
		}
		require(testCase!=null, "Set case=<DemuxByName2 preflight case>.");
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
		System.out.println("DEMUXBYNAME2_PREFLIGHT phase="+phase.name+
			" case="+testCase.name+" returned="+result.returned+
			" stdoutBytes="+result.stdoutBytes.length+
			" stderrBytes="+result.stderrBytes.length+" thrown="+clean(result.thrown));
	}

	/** Creates literal FASTQs, constructs DemuxByName2 once, and records only constructor state. */
	private static Result runCase(final Case testCase, final Phase phase, final Path dir)
			throws Exception{
		final String[] productArgs=testCase.arguments(dir);
		for(final String name : testCase.inputs){
			Files.write(dir.resolve(name), FASTQ_BYTES, StandardOpenOption.CREATE_NEW);
		}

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

	/** Writes exact captured bytes and parsed field observations before asserting behavior. */
	private static void writeSummary(final Path dir, final Result result) throws IOException{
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
		append(sb, "expectedIn1", result.testCase.expectedIn1(result.phase,
			Paths.get(System.getProperty("user.dir"))));
		append(sb, "expectedIn2", result.testCase.expectedIn2(result.phase,
			Paths.get(System.getProperty("user.dir"))));
		append(sb, "expectedOut1", result.testCase.expectedOut1(result.phase,
			Paths.get(System.getProperty("user.dir"))));
		append(sb, "observedIn1", result.observation.in1);
		append(sb, "observedIn2", result.observation.in2);
		append(sb, "observedOut1", result.observation.out1);
		append(sb, "expectedStats", result.testCase.expectedStats(result.phase,
			Paths.get(System.getProperty("user.dir"))));
		append(sb, "observedStats", result.observation.stats);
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
		final String expectedMessage=testCase.thrownMessage(result.phase);
		require(expectedMessage.isEmpty() || expectedMessage.equals(result.thrownMessage()),
			testCase.name+" message "+result.thrownMessage());
		require(testCase.expectedTopFrame(result.phase).equals(result.thrownTopFrame()),
			testCase.name+" top frame "+result.thrownTopFrame());
		final Path cwd=Paths.get(System.getProperty("user.dir"));
		require(testCase.expectedIn1(result.phase, cwd).equals(result.observation.in1),
			testCase.name+" observed in1 "+result.observation.in1);
		require(testCase.expectedIn2(result.phase, cwd).equals(result.observation.in2),
			testCase.name+" observed in2 "+result.observation.in2);
		require(testCase.expectedOut1(result.phase, cwd).equals(result.observation.out1),
			testCase.name+" observed out1 "+result.observation.out1);
		require(testCase.expectedStats(result.phase, cwd).equals(result.observation.stats),
			testCase.name+" observed stats "+result.observation.stats);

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
		OUT1_IN2_SAFE("out1-in2-safe",
			new String[]{"left.fq", "mate%.fq"}, true, "", "", "", ""),
		OUT1_IN2_COLLISION("out1-in2-collision",
			new String[]{"left.fq", "mate%.fq"}, true, "", "", "", ""),
		HDIST_NAMED("hdist-named",
			new String[]{"reads.fq"}, true, "", "", "", ""),
		HDIST_EMPTY("hdist-empty",
			new String[]{"reads.fq"}, false, NullPointerException.class.getName(), "",
			"jgi.DemuxByName2.handleModeAndNames", ""),
		STATS_ORDINARY("stats-ordinary",
			new String[]{"reads.fq"}, true, "", "", "", "stats.tsv"),
		STATS_EQUALS("stats-equals",
			new String[]{"reads.fq"}, true, "", "", "", "stats"),
		STATS_BARE("stats-bare",
			new String[]{"reads.fq"}, true, "", "", "", ""),
		STATS_EMPTY("stats-empty",
			new String[]{"reads.fq"}, true, "", "", "", "");

		final String name;
		final String[] inputs;
		final boolean baselineReturned;
		final String baselineThrownClass;
		final String baselineThrownMessage;
		final String baselineTopFrame;
		final String baselineStats;

		Case(final String name_, final String[] inputs_, final boolean baselineReturned_,
				final String baselineThrownClass_, final String baselineThrownMessage_,
				final String baselineTopFrame_, final String baselineStats_){
			name=name_;
			inputs=inputs_;
			baselineReturned=baselineReturned_;
			baselineThrownClass=baselineThrownClass_;
			baselineThrownMessage=baselineThrownMessage_;
			baselineTopFrame=baselineTopFrame_;
			baselineStats=baselineStats_;
		}

		String[] arguments(final Path dir){
			final ArrayList<String> args=new ArrayList<String>();
			if(this==OUT1_IN2_SAFE || this==OUT1_IN2_COLLISION){
				args.add("in="+dir.resolve(inputs[0]));
				args.add("in2="+dir.resolve(inputs[1]));
				args.add("out="+dir.resolve(this==OUT1_IN2_COLLISION ? inputs[1] : "out_%.fq"));
				args.add("names=alpha");
			}else{
				args.add("in="+dir.resolve(inputs[0]));
				args.add("out="+dir.resolve("out_%.fq"));
				if(this==HDIST_NAMED){
					args.add("names=ACGT");
					args.add("hdist=1");
				}else if(this==HDIST_EMPTY){
					args.add("hdist=1");
				}else if(this==STATS_ORDINARY){
					args.add("stats="+dir.resolve(baselineStats));
				}else if(this==STATS_EQUALS){
					args.add("stats="+dir.resolve("stats=name=tail.tsv"));
				}else if(this==STATS_BARE){
					args.add("stats");
				}else if(this==STATS_EMPTY){
					args.add("stats=");
				}else{
					throw new IllegalStateException(name);
				}
			}
			args.add("ow=t");
			return args.toArray(new String[args.size()]);
		}

		boolean expectedReturned(final Phase phase){
			return phase==Phase.FIXED && (this==OUT1_IN2_COLLISION || this==HDIST_EMPTY) ?
				false : baselineReturned;
		}

		String thrownClass(final Phase phase){
			if(phase==Phase.FIXED){
				if(this==OUT1_IN2_COLLISION){return AssertionError.class.getName();}
				if(this==HDIST_EMPTY){return RuntimeException.class.getName();}
			}
			return baselineThrownClass;
		}

		String thrownMessage(final Phase phase){
			if(phase==Phase.FIXED){
				if(this==OUT1_IN2_COLLISION){return "Input file and output file have same name.";}
				if(this==HDIST_EMPTY){return "hdist=1 requires names= or mapin=.";}
			}
			return baselineThrownMessage;
		}

		String expectedTopFrame(final Phase phase){
			if(phase==Phase.FIXED){
				if(this==OUT1_IN2_COLLISION){return "jgi.DemuxByName2.validate";}
				if(this==HDIST_EMPTY){return "jgi.DemuxByName2.handleModeAndNames";}
			}
			return baselineTopFrame;
		}

		String expectedStats(final Phase phase, final Path dir){
			final String expected=phase==Phase.FIXED && this==STATS_EQUALS ?
				"stats=name=tail.tsv" : baselineStats;
			return expected.isEmpty() ? "" : dir.resolve(expected).toString();
		}

		String expectedIn1(final Phase phase, final Path dir){
			return expectedPath(phase, dir, inputs[0]);
		}

		String expectedIn2(final Phase phase, final Path dir){
			return inputs.length>1 ? expectedPath(phase, dir, inputs[1]) : "";
		}

		String expectedOut1(final Phase phase, final Path dir){
			return this==OUT1_IN2_COLLISION ? expectedPath(phase, dir, inputs[1]) :
				expectedPath(phase, dir, "out_%.fq");
		}

		String expectedPath(final Phase phase, final Path dir, final String name){
			return expectedReturned(phase) ? dir.resolve(name).toString() : "";
		}

		static Case forName(final String name){
			for(final Case testCase : values()){
				if(testCase.name.equals(name)){return testCase;}
			}
			throw new IllegalArgumentException("Unknown DemuxByName2 preflight case: "+name);
		}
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
			throw new IllegalArgumentException("Unknown DemuxByName2 preflight phase: "+name);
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
		Observation(final String in1_, final String in2_, final String out1_, final String stats_){
			in1=in1_;
			in2=in2_;
			out1=out1_;
			stats=stats_;
		}

		static Observation make(final DemuxByName2 tool) throws Exception{
			return new Observation(scalar(IN1.get(tool)), scalar(IN2.get(tool)),
				scalar(OUT1.get(tool)), scalar(STATS.get(tool)));
		}

		static final Observation EMPTY=new Observation("", "", "", "");

		final String in1;
		final String in2;
		final String out1;
		final String stats;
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
			DemuxByName2PreflightTest.append(sb, prefix+"Files", entries);
			final ArrayList<String> names=new ArrayList<String>(bytes.keySet());
			Collections.sort(names);
			final StringBuilder out=new StringBuilder();
			for(final String name : names){
				if(out.length()>0){out.append(',');}
				out.append(name).append('=').append(hex(bytes.get(name)));
			}
			DemuxByName2PreflightTest.append(sb, prefix+"Bytes", out.toString());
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
	private static final byte[] FASTQ_BYTES="@r\nACGT\n+\nIIII\n".getBytes(StandardCharsets.US_ASCII);
	private static final char[] HEX="0123456789abcdef".toCharArray();
	private static final Field IN1;
	private static final Field IN2;
	private static final Field OUT1;
	private static final Field STATS;

	static{
		try{
			IN1=field("in1");
			IN2=field("in2");
			OUT1=field("out1");
			STATS=field("stats");
		}catch(final Exception e){
			throw new RuntimeException(e);
		}
	}

}
