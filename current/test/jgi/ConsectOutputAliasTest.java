package test.jgi;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.io.UnsupportedEncodingException;
import java.nio.charset.StandardCharsets;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.nio.file.Paths;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;

import jgi.Consect;
import parse.Parse;

/**
 * Consect baseline and fixed cases for output aliases to original or corrected inputs.
 * Each case uses a fresh JVM.
 * @author Jean
 */
public final class ConsectOutputAliasTest{

	/** Requires mode, case and an empty cwd in dir. */
	public static void main(final String[] args) throws Exception{
		Mode mode=null;
		Case testCase=null;
		String directory=null;
		for(final String arg : args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			require(pair.length==2, "Expected flag=value: "+arg);
			if(pair[0].equals("mode")){mode=Mode.forName(pair[1]);}
			else if(pair[0].equals("case")){testCase=Case.forName(pair[1]);}
			else if(pair[0].equals("dir")){directory=pair[1];}
			else{throw new IllegalArgumentException("Unknown Consect alias option: "+arg);}
		}
		require(mode!=null, "Set mode=<baseline|fixed>.");
		require(testCase!=null, "Set case=<Consect alias case>.");
		require(directory!=null && !directory.isEmpty(), "Set dir=<empty case directory>.");

		final Path dir=Paths.get(directory).toAbsolutePath().normalize();
		final Path cwd=Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize();
		require(dir.equals(cwd), "Run each case with dir equal to the JVM working directory.");
		require(Files.isDirectory(dir), "Missing case directory: "+dir);
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			require(!stream.iterator().hasNext(), "Case directory must be empty: "+dir);
		}

		final Result result=runCase(testCase, dir);
		writeSummary(dir, mode, result);
		checkCase(mode, result, dir);
		System.out.println("CONSECT_OUTPUT_ALIAS mode="+mode.name+" case="+testCase.name+
			" returned="+result.returned+" stdoutBytes="+result.stdoutBytes.length+
			" stderrBytes="+result.stderrBytes.length+" thrown="+clean(result.thrown));
	}

	/** Runs either the constructor-only guard or Consect.main in an owned directory. */
	private static Result runCase(final Case testCase, final Path dir) throws IOException{
		final PathsForCase paths=PathsForCase.make(testCase, dir);
		if(testCase.absentStdin){
			requireAbsent(paths.original);
		}else{
			Files.write(paths.original, ORIGINAL_BYTES, StandardOpenOption.CREATE_NEW);
		}
		Files.write(paths.corrected1, CORRECTED_Q20_BYTES, StandardOpenOption.CREATE_NEW);
		Files.write(paths.corrected2, CORRECTED_Q30_BYTES, StandardOpenOption.CREATE_NEW);
		if(testCase.outputKind==OutputKind.RELATIVE_ORIGINAL){Files.createDirectory(paths.relativeDir);}
		else if(testCase.outputKind==OutputKind.SYMLINK_ORIGINAL){Files.createSymbolicLink(paths.outputPath, paths.original.getFileName());}
		else if(testCase.outputKind==OutputKind.HARDLINK_ORIGINAL){Files.createLink(paths.outputPath, paths.original);}
		else if(testCase.linkTarget!=null){Files.createLink(dir.resolve(testCase.linkTarget), paths.original);}

		final ArrayList<String> before=listEntries(dir);
		final byte[] originalBefore=testCase.absentStdin ? null : Files.readAllBytes(paths.original);
		final byte[] corrected1Before=Files.readAllBytes(paths.corrected1);
		final byte[] corrected2Before=Files.readAllBytes(paths.corrected2);
		final boolean linkSameFile=testCase.isLinked() && Files.isSameFile(paths.original, paths.outputPath);

		final ByteArrayOutputStream stdout=new ByteArrayOutputStream();
		final ByteArrayOutputStream stderr=new ByteArrayOutputStream();
		Throwable thrown=null;
		boolean returned=false;
		final PrintStream oldOut=System.out;
		final PrintStream oldErr=System.err;
		final PrintStream captureOut=makePrintStream(stdout);
		final PrintStream captureErr=makePrintStream(stderr);
		try{
			System.setOut(captureOut);
			System.setErr(captureErr);
			if(testCase.callMain){Consect.main(paths.args);}
			else{new Consect(paths.args);}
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

		return new Result(testCase, paths, returned, thrown, stdoutBytes,
			stderrBytes, before, listEntries(dir), originalBefore,
			corrected1Before, corrected2Before, linkSameFile);
	}

	private static void writeSummary(final Path dir, final Mode mode, final Result result) throws IOException{
		final StringBuilder sb=new StringBuilder();
		sb.append("key\tvalue\n");
		append(sb, "mode", mode.name);
		append(sb, "case", result.testCase.name);
		append(sb, "returned", result.returned);
		append(sb, "thrown", clean(result.thrown));
		append(sb, "outputArg", result.paths.outputArg);
		append(sb, "stdout", new String(result.stdoutBytes, StandardCharsets.UTF_8));
		append(sb, "stderr", new String(result.stderrBytes, StandardCharsets.UTF_8));
		append(sb, "filesBefore", result.filesBefore.toString());
		append(sb, "filesAfter", result.filesAfter.toString());
		append(sb, "originalBytes", result.originalBefore==null ? 0 : result.originalBefore.length);
		append(sb, "corrected1Bytes", result.corrected1Before.length);
		append(sb, "corrected2Bytes", result.corrected2Before.length);
		Files.write(dir.resolve(SUMMARY), sb.toString().getBytes(StandardCharsets.UTF_8),
			StandardOpenOption.CREATE_NEW);
	}

	private static void checkCase(final Mode mode, final Result result, final Path dir) throws IOException{
		final boolean shouldReturn=result.testCase.shouldReturn(mode);
		if(shouldReturn){
			require(result.returned, result.testCase.name+" should return but threw "+clean(result.thrown));
			require(result.thrown==null, result.testCase.name+" had unexpected throwable "+clean(result.thrown));
		}else{
			require(!result.returned, result.testCase.name+" should reject an output/input alias.");
			require(result.thrown!=null, result.testCase.name+" returned without a throwable.");
			require(clean(result.thrown).indexOf("aliases input file")>=0,
				result.testCase.name+" rejected for the wrong reason: "+clean(result.thrown));
		}
		if(result.testCase.absentStdin){
			requireAbsent(result.paths.original);
		}else{
			require(Arrays.equals(result.originalBefore, Files.readAllBytes(result.paths.original)),
				"Original input changed.");
		}
		require(Arrays.equals(result.corrected1Before, Files.readAllBytes(result.paths.corrected1)),
			"First corrected input changed.");
		require(Arrays.equals(result.corrected2Before, Files.readAllBytes(result.paths.corrected2)),
			"Second corrected input changed.");
		if(result.testCase.isLinked()){
			require(result.linkSameFile, "Pre-existing link did not alias the original input.");
			require(Files.isSameFile(result.paths.original, result.paths.outputPath), "Output link identity changed.");
		}
		if(result.testCase.callMain){
			require(Files.exists(result.paths.outputPath), "Consect.main did not write "+result.paths.outputPath);
			require(Arrays.equals(OUT_BYTES, Files.readAllBytes(result.paths.outputPath)),
				"Unexpected consensus output.");
		}else if(result.paths.distinctOutput!=null){
			require(!Files.exists(result.paths.distinctOutput),
				"Constructor-only case created the distinct output.");
		}
		final ArrayList<String> expectedPreSummary=new ArrayList<String>(result.filesBefore);
		expectedPreSummary.add("file:"+STDOUT);
		expectedPreSummary.add("file:"+STDERR);
		if(result.testCase.callMain){expectedPreSummary.add("file:"+OUT);}
		Collections.sort(expectedPreSummary);
		require(expectedPreSummary.equals(result.filesAfter),
			"Unexpected pre-summary file set: expected "+
			expectedPreSummary+" but found "+result.filesAfter);
		final ArrayList<String> expectedPostSummary=new ArrayList<String>(expectedPreSummary);
		expectedPostSummary.add("file:"+SUMMARY);
		Collections.sort(expectedPostSummary);
		require(expectedPostSummary.equals(listEntries(dir)),
			"Unexpected post-summary file set: expected "+
			expectedPostSummary+" but found "+listEntries(dir));
	}

	private static ArrayList<String> listEntries(final Path dir) throws IOException{
		final ArrayList<String> list=new ArrayList<String>();
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			for(final Path path : stream){
				final String prefix=Files.isSymbolicLink(path) ? "symlink:" :
					(Files.isDirectory(path) ? "dir:" : "file:");
				list.add(prefix+path.getFileName());
			}
		}
		Collections.sort(list);
		return list;
	}

	private static void append(final StringBuilder sb, final String key, final Object value){
		sb.append(key).append('\t').append(clean(value)).append('\n');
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

	private static void requireAbsent(final Path path) throws IOException{
		try{
			Files.readAttributes(path, BasicFileAttributes.class);
		}catch(final NoSuchFileException nsfe){
			return;
		}
		throw new AssertionError("Unexpected existing path: "+path);
	}


	private static final class PathsForCase{
		static PathsForCase make(final Case testCase, final Path dir){
			final String originalName=testCase.absentStdin ? STDIN_SAM : ORIGINAL;
			final Path original=dir.resolve(originalName);
			final Path corrected1=dir.resolve(CORRECTED1);
			final Path corrected2=dir.resolve(CORRECTED2);
			final Path relativeDir=dir.resolve(RELATIVE_DIR);
			Path outputPath=dir.resolve(OUT);
			Path distinctOutput=dir.resolve(OUT);
			String outputArg=testCase.outputArg==null ? OUT : testCase.outputArg;
			if(testCase.outputKind==OutputKind.EXACT_ORIGINAL){outputPath=original; outputArg=ORIGINAL;}
			else if(testCase.outputKind==OutputKind.EXACT_CORRECTED1){outputPath=corrected1; outputArg=CORRECTED1;}
			else if(testCase.outputKind==OutputKind.EXACT_CORRECTED2){outputPath=corrected2; outputArg=CORRECTED2;}
			else if(testCase.outputKind==OutputKind.RELATIVE_ORIGINAL){outputPath=relativeDir.resolve("..").resolve(ORIGINAL); outputArg=RELATIVE_DIR+"/../"+ORIGINAL;}
			else if(testCase.outputKind==OutputKind.SYMLINK_ORIGINAL){outputPath=dir.resolve(SYMLINK); outputArg=SYMLINK;}
			else if(testCase.outputKind==OutputKind.HARDLINK_ORIGINAL){outputPath=dir.resolve(HARDLINK); outputArg=HARDLINK;}
			else if(testCase.linkTarget!=null){outputPath=dir.resolve(testCase.linkTarget); distinctOutput=null;}
			else if(testCase.outputKind==OutputKind.STREAM){outputPath=null; distinctOutput=null;}
			return new PathsForCase(original, corrected1, corrected2, outputPath,
				distinctOutput, relativeDir, originalName, outputArg,
				testCase.threads, testCase.extraArgs);
		}

		private PathsForCase(final Path original_, final Path corrected1_,
				final Path corrected2_, final Path outputPath_, final Path distinctOutput_,
				final Path relativeDir_, final String originalName_,
				final String outputArg_, final int threads_, final String[] extraArgs_){
			original=original_;
			corrected1=corrected1_;
			corrected2=corrected2_;
			outputPath=outputPath_;
			distinctOutput=distinctOutput_;
			relativeDir=relativeDir_;
			outputArg=outputArg_;
			final ArrayList<String> argList=new ArrayList<String>();
			argList.add("in="+originalName_+","+CORRECTED1+","+CORRECTED2);
			argList.add("out="+outputArg);
			argList.add("qin=33");
			argList.add("qout=33");
			argList.add("t="+threads_);
			argList.add("ow=t");
			if(extraArgs_!=null){argList.addAll(Arrays.asList(extraArgs_));}
			args=argList.toArray(new String[argList.size()]);
		}

		final Path original;
		final Path corrected1;
		final Path corrected2;
		final Path outputPath;
		final Path distinctOutput;
		final Path relativeDir;
		final String outputArg;
		final String[] args;
	}

	private static final class Result{
		Result(final Case testCase_, final PathsForCase paths_, final boolean returned_,
				final Throwable thrown_, final byte[] stdoutBytes_, final byte[] stderrBytes_,
				final ArrayList<String> filesBefore_, final ArrayList<String> filesAfter_,
				final byte[] originalBefore_, final byte[] corrected1Before_,
				final byte[] corrected2Before_, final boolean linkSameFile_){
			testCase=testCase_;
			paths=paths_;
			returned=returned_;
			thrown=thrown_;
			stdoutBytes=stdoutBytes_;
			stderrBytes=stderrBytes_;
			filesBefore=filesBefore_;
			filesAfter=filesAfter_;
			originalBefore=originalBefore_;
			corrected1Before=corrected1Before_;
			corrected2Before=corrected2Before_;
			linkSameFile=linkSameFile_;
		}

		final Case testCase;
		final PathsForCase paths;
		final boolean returned;
		final Throwable thrown;
		final byte[] stdoutBytes;
		final byte[] stderrBytes;
		final ArrayList<String> filesBefore;
		final ArrayList<String> filesAfter;
		final byte[] originalBefore;
		final byte[] corrected1Before;
		final byte[] corrected2Before;
		final boolean linkSameFile;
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

		Mode(final String name_){name=name_;}

		final String name;
	}

	private enum Case{
		CONSTRUCTOR_DISTINCT("constructor-distinct", OutputKind.DISTINCT, false, true, true),
		EXACT_ORIGINAL("exact-original", OutputKind.EXACT_ORIGINAL, false, true, false),
		EXACT_CORRECTED1("exact-corrected1", OutputKind.EXACT_CORRECTED1, false, true, false),
		EXACT_CORRECTED2("exact-corrected2", OutputKind.EXACT_CORRECTED2, false, true, false),
		RELATIVE_ORIGINAL("relative-original", OutputKind.RELATIVE_ORIGINAL, false, true, false),
		SYMLINK_ORIGINAL("symlink-original", OutputKind.SYMLINK_ORIGINAL, false, true, false),
		HARDLINK_ORIGINAL("hardlink-original", OutputKind.HARDLINK_ORIGINAL, false, true, false),
		RAW_PIPE_ORIGINAL("raw-pipe-original", OutputKind.LINKED_OUTPUT, false, true, false,
			"original|fq", RAW_PIPE_OPENED, 1),
		ZIP_PIPE_ORIGINAL("zip-pipe-original", OutputKind.LINKED_OUTPUT, false, true, false,
			"original|fq.zip", ZIP_PIPE_OPENED, 1),
		DEVNULL_BASENAME("devnull-basename", OutputKind.LINKED_OUTPUT, false, true, false,
			DEVNULL, DEVNULL, 1),
		GZIP_STDERR_LITERAL("gzip-stderr-literal", OutputKind.LINKED_OUTPUT, false, true, false,
			GZIP_STDERR, GZIP_STDERR, 2, new String[]{"nativebgzip=f"}),
		RAW_STDOUT_STREAM("raw-stdout-stream", OutputKind.STREAM, false, true, true, RAW_STDOUT, RAW_STDOUT, 1),
		RAW_STDERR_STREAM("raw-stderr-stream", OutputKind.STREAM, false, true, true, RAW_STDERR, RAW_STDERR, 1),
		GZIP_STDOUT_STREAM("gzip-stdout-stream", OutputKind.STREAM, false, true, true,
			GZIP_STDOUT, GZIP_STDOUT, 2, new String[]{"nativebgzip=f"}),
		UNUSED_ALAPY_RAW("unused-alapy-raw", OutputKind.LINKED_OUTPUT, false, true, true,
			UNUSED_ALAPY_OUTPUT, UNUSED_ALAPY_RAW_OPENED, 1),
		UNUSED_LITERAL_ZIP_RAW("unused-literal-zip-raw", OutputKind.LINKED_OUTPUT, false, true, true,
			UNUSED_LITERAL_ZIP, UNUSED_LITERAL_ZIP, 1),
		BAM_NATIVE_LITERAL("bam-native-literal", OutputKind.LINKED_OUTPUT, false, true, false,
			NATIVE_BAM_LITERAL, NATIVE_BAM_LITERAL, 1, new String[]{"userssw=f", "nativebamout=t"}),
		BAM_NATIVE_STDOUT("bam-native-stdout", OutputKind.LINKED_OUTPUT, false, true, true,
			NATIVE_BAM_STDOUT, NATIVE_BAM_STDOUT, 1, new String[]{"userssw=f", "nativebamout=t"}),
		BAM_DELEGATED_EXTERNAL_LITERAL("bam-delegated-external-literal", OutputKind.LINKED_OUTPUT, false, true, false,
			BAM_EXTERNAL_LITERAL, BAM_EXTERNAL_LITERAL, 1, new String[]{"nativebamout=f"}),
		BAM_DELEGATED_EXTERNAL_REWRITE("bam-delegated-external-rewrite", OutputKind.LINKED_OUTPUT, false, true, true,
			BAM_EXTERNAL_LITERAL, BAM_EXTERNAL_REWRITTEN, 1, new String[]{"nativebamout=f"}),
		BAM_DELEGATED_NATIVE_STDERR("bam-delegated-native-stderr", OutputKind.LINKED_OUTPUT, false, true, true,
			NATIVE_BAM_STDERR, NATIVE_BAM_STDERR, 1,
			new String[]{"nativebamout=t", "nativebgzipout=t", "zl=2"}),
		BGZIP_NATIVE_STDERR("bgzip-native-stderr", OutputKind.LINKED_OUTPUT, false, true, true,
			GZIP_STDERR, GZIP_STDERR, 2, new String[]{"nativebgzipout=t", "zl=2"}),
		ABSENT_STDIN_SAM("absent-stdin-sam", OutputKind.DISTINCT, false, true, true,
			STDIN_SAM, null, 1, new String[]{"userssw=t"}, true),
		HEALTHY_MAIN("healthy-main", OutputKind.DISTINCT, true, true, true);

		static Case forName(final String name){
			for(final Case testCase : values()){
				if(testCase.name.equals(name)){return testCase;}
			}
			throw new IllegalArgumentException("Unknown case: "+name);
		}

		boolean isLinked(){return outputKind==OutputKind.SYMLINK_ORIGINAL ||
			outputKind==OutputKind.HARDLINK_ORIGINAL || linkTarget!=null;}
		boolean shouldReturn(final Mode mode){return mode==Mode.BASELINE ? returnsBaseline : returnsFixed;}

		Case(final String name_, final OutputKind outputKind_, final boolean callMain_,
				final boolean returnsBaseline_, final boolean returnsFixed_){
			this(name_, outputKind_, callMain_, returnsBaseline_, returnsFixed_, null, null, 1);
		}

		Case(final String name_, final OutputKind outputKind_, final boolean callMain_,
				final boolean returnsBaseline_, final boolean returnsFixed_,
				final String outputArg_, final String linkTarget_, final int threads_){
			this(name_, outputKind_, callMain_, returnsBaseline_, returnsFixed_,
				outputArg_, linkTarget_, threads_, null);
		}

		Case(final String name_, final OutputKind outputKind_, final boolean callMain_,
				final boolean returnsBaseline_, final boolean returnsFixed_,
				final String outputArg_, final String linkTarget_, final int threads_,
				final String[] extraArgs_){
			this(name_, outputKind_, callMain_, returnsBaseline_, returnsFixed_,
				outputArg_, linkTarget_, threads_, extraArgs_, false);
		}

		Case(final String name_, final OutputKind outputKind_, final boolean callMain_,
				final boolean returnsBaseline_, final boolean returnsFixed_,
				final String outputArg_, final String linkTarget_, final int threads_,
				final String[] extraArgs_, final boolean absentStdin_){
			name=name_;
			outputKind=outputKind_;
			callMain=callMain_;
			returnsBaseline=returnsBaseline_;
			returnsFixed=returnsFixed_;
			outputArg=outputArg_;
			linkTarget=linkTarget_;
			threads=threads_;
			extraArgs=extraArgs_;
			absentStdin=absentStdin_;
		}

		final String name;
		final OutputKind outputKind;
		final boolean callMain;
		final boolean returnsBaseline;
		final boolean returnsFixed;
		final String outputArg;
		final String linkTarget;
		final int threads;
		final String[] extraArgs;
		final boolean absentStdin;
	}

	private enum OutputKind{
		DISTINCT, EXACT_ORIGINAL, EXACT_CORRECTED1, EXACT_CORRECTED2,
		RELATIVE_ORIGINAL, SYMLINK_ORIGINAL, HARDLINK_ORIGINAL, LINKED_OUTPUT, STREAM
	}

	private static final String ORIGINAL="original.fq";
	private static final String STDIN_SAM="stdin.sam";
	private static final String CORRECTED1="corrected1.fq";
	private static final String CORRECTED2="corrected2.fq";
	private static final String OUT="consensus.fq";
	private static final String SYMLINK="original.symlink.fq";
	private static final String HARDLINK="original.hardlink.fq";
	private static final String RELATIVE_DIR="relative";
	private static final String RAW_PIPE_OPENED="original_fq";
	private static final String ZIP_PIPE_OPENED="original_fq.zip";
	private static final String DEVNULL="devnull";
	private static final String GZIP_STDERR="stderr.gz";
	private static final String RAW_STDOUT="stdout";
	private static final String RAW_STDERR="stderr";
	private static final String GZIP_STDOUT="stdout.fq.gz";
	private static final String UNUSED_ALAPY_OUTPUT="unused|raw.ac";
	private static final String UNUSED_ALAPY_RAW_OPENED="unused_raw.ac";
	private static final String UNUSED_LITERAL_ZIP="unused|literal.zip";
	private static final String NATIVE_BAM_LITERAL="native|bam.bam";
	private static final String NATIVE_BAM_STDOUT="stdout.bam";
	private static final String NATIVE_BAM_STDERR="stderr.bam";
	private static final String BAM_EXTERNAL_LITERAL="external|bam.bam";
	private static final String BAM_EXTERNAL_REWRITTEN="external_bam.bam";
	private static final String SUMMARY="summary.tsv";
	private static final String STDOUT="report.stdout";
	private static final String STDERR="report.stderr";

	private static final byte[] ORIGINAL_BYTES=("@read0\nAAAA\n+\n++++\n").getBytes(StandardCharsets.UTF_8);
	private static final byte[] CORRECTED_Q20_BYTES=("@read0\nAAAA\n+\n5555\n").getBytes(StandardCharsets.UTF_8);
	private static final byte[] CORRECTED_Q30_BYTES=("@read0\nAAAA\n+\n????\n").getBytes(StandardCharsets.UTF_8);
	private static final byte[] OUT_BYTES=("@read0\nAAAA\n+\n????\n").getBytes(StandardCharsets.UTF_8);
}
