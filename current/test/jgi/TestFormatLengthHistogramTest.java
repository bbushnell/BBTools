package test.jgi;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Collections;

import jgi.TestFormat;
import parse.Parse;

/**
 * TestFormat length-histogram output cases for local and Parser histogram aliases.
 * Each case uses a fresh JVM.
 * @author Jean, Shinobu
 */
public final class TestFormatLengthHistogramTest{

	/** Requires mode, case, alias, and an empty cwd in dir. */
	public static void main(final String[] args) throws Exception{
		Mode mode=null;
		Case testCase=null;
		Alias alias=null;
		String directory=null;
		for(final String arg : args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			require(pair.length==2, "Expected flag=value: "+arg);
			if(pair[0].equals("mode")){mode=Mode.forName(pair[1]);}
			else if(pair[0].equals("case")){testCase=Case.forName(pair[1]);}
			else if(pair[0].equals("alias")){alias=Alias.forName(pair[1]);}
			else if(pair[0].equals("dir")){directory=pair[1];}
			else{throw new IllegalArgumentException("Unknown TestFormat length-histogram option: "+arg);}
		}
		require(mode!=null, "Set mode=baseline|fixed.");
		require(testCase!=null, "Set case=unpaired|paired|long|disabled|null|none|"+
			"brief|default|blocked-parent|collision-exact|collision-relative|"+
			"collision-symlink|collision-hardlink|guard-literal-pipe-zstd|"+
			"guard-rewritten-pipe|guard-process-stderr|guard-bam-stderr|"+
			"guard-gzip-stderr|guard-raw-stderr.");
		require(alias!=null, "Set alias=lhist|lhistfile|lengthhistogram.");
		require(directory!=null && !directory.isEmpty(), "Set dir=<empty case directory>.");
		testCase.checkAlias(alias);

		final Path dir=Paths.get(directory).toAbsolutePath().normalize();
		final Path cwd=Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize();
		require(dir.equals(cwd), "Run each case with dir equal to the JVM working directory.");
		require(Files.isDirectory(dir), "Missing case directory: "+dir);
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			require(!stream.iterator().hasNext(), "Case directory must be empty: "+dir);
		}

		final Result result=runCase(mode, testCase, alias, dir);
		writeSummary(dir, result);
		checkCase(result, dir);
		System.out.println("TESTFORMAT_LENGTH_HISTOGRAM mode="+mode.name+
			" case="+testCase.name+" alias="+alias.name+" returned="+
			result.returned+" histBytes="+result.histBytes.length+" thrown="+
			clean(result.thrown));
	}

	/** Runs a constructor-only guard or TestFormat.main in an owned directory and captures its stdout. */
	private static Result runCase(final Mode mode, final Case testCase,
			final Alias alias, final Path dir) throws IOException{
		final Path input=dir.resolve(INPUT);
		final byte[] inputBytes=testCase.inputBytes();
		Files.write(input, inputBytes, StandardOpenOption.CREATE_NEW);

		if(testCase==Case.NULL){
			Files.write(dir.resolve("null"), SENTINEL, StandardOpenOption.CREATE_NEW);
		}else if(testCase==Case.BLOCKED_PARENT){
			Files.write(dir.resolve(BLOCKED_PARENT_PATH), new byte[0],
				StandardOpenOption.CREATE_NEW);
		}else if(testCase==Case.COLLISION_SYMLINK){
			Files.createSymbolicLink(dir.resolve("reads-link.fq"), Paths.get(INPUT));
		}else if(testCase==Case.COLLISION_HARDLINK){
			Files.createLink(dir.resolve("reads-hardlink.fq"), input);
		}else if(testCase.isConstructorGuard()){
			Files.createLink(dir.resolve(testCase.guardLinkName()), input);
		}

		Throwable thrown=null;
		final PrintStream oldOut=System.out;
		try(final PrintStream report=new PrintStream(Files.newOutputStream(
				dir.resolve("report.stdout"), StandardOpenOption.CREATE_NEW),
				true, "UTF-8")){
			System.setOut(report);
			try{
				final String[] args=testFormatArgs(testCase, alias);
				if(testCase.isConstructorGuard()){new TestFormat(args);}
				else{TestFormat.main(args);}
			}catch(final Throwable t){
				thrown=t;
			}
		}finally{
			System.setOut(oldOut);
		}

		final boolean inputUnchanged=equals(inputBytes, Files.readAllBytes(input));
		final Path histPath=testCase.histogramPath(dir, alias);
		final byte[] histBytes=Files.isRegularFile(histPath) ?
			Files.readAllBytes(histPath) : new byte[0];
		final boolean guardLinkSameFile=!testCase.isConstructorGuard() ||
			(Files.isRegularFile(histPath) && Files.isSameFile(input, histPath));
		final Path nullPath=dir.resolve("null");
		final byte[] nullBytes=Files.isRegularFile(nullPath) ?
			Files.readAllBytes(nullPath) : new byte[0];
		final byte[] stdoutBytes=Files.readAllBytes(dir.resolve("report.stdout"));
		final String filesBeforeSummary=fileSet(dir);

		return new Result(mode, testCase, alias, thrown==null, thrownText(thrown),
			Files.isRegularFile(histPath), hasIoCause(thrown), histBytes,
			inputUnchanged, guardLinkSameFile, nullBytes, stdoutBytes,
			filesBeforeSummary);
	}

	/** Returns literal relative-path TestFormat arguments for one fresh cwd. */
	private static String[] testFormatArgs(final Case testCase, final Alias alias){
		final ArrayList<String> args=new ArrayList<String>();
		args.add("in="+INPUT);
		args.add("sketch=f");
		args.add("merge=f");
		args.add("trim=f");
		args.add("dimers=f");
		args.add("parsezmw=f");
		args.add("t=1");
		args.add(testCase==Case.BRIEF ? "full=f" : "full=t");
		if(testCase==Case.DEFAULT){
			suppressNonLengthHistograms(args);
		}else if(testCase==Case.DISABLED){
			args.add(alias.option+"="+alias.outputName);
			args.add("hist=f");
		}else{
			args.add("hist=f");
			args.add(alias.option+"="+testCase.optionValue(alias));
		}
		if(testCase==Case.PAIRED){
			args.add("interleaved=t");
		}
		return args.toArray(new String[args.size()]);
	}

	/** Suppresses default non-length histograms without clearing the default lhist. */
	private static void suppressNonLengthHistograms(final ArrayList<String> args){
		args.add("qhist=");
		args.add("ihist=");
		args.add("khist=");
		args.add("bhist=");
		args.add("gchist=");
		args.add("zmwhist=");
	}

	/** Checks the selected baseline or repaired behavior after saving observations. */
	private static void checkCase(final Result result, final Path dir) throws IOException{
		check(result.inputUnchanged, "TestFormat changed the input FASTQ.");
		check(fileSet(dir).equals(result.expectedFileSet()),
			"Post-case file set mismatch: expected "+result.expectedFileSet()+
			", observed "+fileSet(dir));
		if(result.testCase==Case.NULL){
			check(equals(SENTINEL, result.nullBytes),
				"Literal null output did not preserve the sentinel file: "+
				escape(result.nullBytes));
		}

		if(result.mode==Mode.BASELINE){
			checkBaseline(result);
		}else if(result.mode==Mode.FIXED){
			checkFixed(result);
		}else{
			throw new AssertionError("Unhandled mode: "+result.mode);
		}
	}

	/** Checks known current behavior before the length-histogram repair. */
	private static void checkBaseline(final Result result){
		check(result.returned, "Baseline should return normally: "+result.thrown);
		if(result.testCase.isConstructorGuard()){
			checkConstructorGuard(result);
		}else if(result.testCase.isCollision()){
			/* Current local lhist wiring is inactive before the input/output collision fix. */
		}else if(result.testCase.expectsHistogram(result.mode, result.alias)){
			check(result.histExists, "Generic baseline lengthhistogram did not emit a file.");
			check(equals(HEADER, result.histBytes),
				"Generic baseline lengthhistogram bytes mismatch: "+
				escape(result.histBytes));
		}else{
			check(!result.histExists, "Baseline unexpectedly emitted length bytes: "+
				escape(result.histBytes));
		}
	}

	/** Checks repaired length-histogram behavior. */
	private static void checkFixed(final Result result){
		if(result.testCase.isConstructorGuard()){
			checkFixedConstructorGuard(result);
		}else if(result.testCase==Case.BLOCKED_PARENT){
			check(!result.returned,
				"Blocked-parent fixed case should report output failure.");
			check(result.isExpectedBlockedFailure(),
				"Unexpected blocked-parent failure: "+result.thrown);
			check(!result.histExists,
				"Blocked-parent unexpectedly emitted length bytes: "+
				escape(result.histBytes));
		}else if(result.testCase.isCollision()){
			check(!result.returned,
				"Collision fixed case should reject before processing.");
			check(result.thrown.startsWith("java.lang.IllegalArgumentException: "+
				"Length histogram output must not overwrite an input file: "),
				"Unexpected collision preflight failure: "+result.thrown);
			check(result.stdoutBytes.length==0,
				"Collision preflight should reject before stdout bytes: "+
				escape(result.stdoutBytes));
		}else{
			check(result.returned, "Fixed case should return normally: "+result.thrown);
			if(result.testCase.expectsHistogram(result.mode, result.alias)){
				check(result.histExists, "Fixed case did not emit a length histogram.");
				check(equals(result.testCase.oracle, result.histBytes),
					"Fixed length histogram bytes mismatch: expected "+
					escape(result.testCase.oracle)+", observed "+
					escape(result.histBytes));
			}else{
				check(!result.histExists, "Fixed case unexpectedly emitted length bytes: "+
					escape(result.histBytes));
			}
		}
	}

	/** Checks constructor-only guards without invoking processing or codecs. */
	private static void checkConstructorGuard(final Result result){
		check(result.stdoutBytes.length==0,
			"Constructor-only guard wrote stdout: "+escape(result.stdoutBytes));
		check(result.histExists, "Constructor-only guard link is missing.");
		check(result.guardLinkSameFile,
			"Constructor-only guard link no longer points at the input.");
		check(equals(result.testCase.inputBytes(), result.histBytes),
			"Constructor-only guard link bytes changed: "+escape(result.histBytes));
	}

	/** Checks repaired output preflight for constructor-only guards. */
	private static void checkFixedConstructorGuard(final Result result){
		checkConstructorGuard(result);
		if(result.testCase==Case.GUARD_RAW_STDERR){
			check(result.returned,
				"Fixed raw-stderr guard should return normally: "+result.thrown);
		}else{
			check(!result.returned,
				"Fixed constructor guard should reject before processing.");
			check(result.thrown.startsWith("java.lang.IllegalArgumentException: "+
				"Length histogram output must not overwrite an input file: "),
				"Unexpected constructor-guard preflight failure: "+result.thrown);
		}
	}

	/** Writes all raw observations before enforcing case-specific expectations. */
	private static void writeSummary(final Path dir, final Result result) throws IOException{
		final String header="mode\tcase\talias\treturned\thistExists\thistBytes"+
			"\tescapedHistBytes\tinputUnchanged\tnullBytes\tescapedNullBytes"+
			"\tstdoutBytes\tescapedStdout\tfilesBeforeSummary\tthrown\n";
		final String row=result.mode.name+"\t"+result.testCase.name+"\t"+
			result.alias.name+"\t"+result.returned+"\t"+result.histExists+
			"\t"+result.histBytes.length+"\t"+escape(result.histBytes)+"\t"+
			result.inputUnchanged+"\t"+result.nullBytes.length+"\t"+
			escape(result.nullBytes)+"\t"+result.stdoutBytes.length+"\t"+
			escape(result.stdoutBytes)+"\t"+result.filesBeforeSummary+"\t"+
			clean(result.thrown)+"\n";
		Files.write(dir.resolve("summary.tsv"),
			(header+row).getBytes(StandardCharsets.UTF_8),
			StandardOpenOption.CREATE_NEW);
	}

	/** FASTQ for reads with the specified lengths and deterministic qualities. */
	private static byte[] fastq(final int...lengths){
		final StringBuilder sb=new StringBuilder();
		for(int i=0; i<lengths.length; i++){
			final int len=lengths[i];
			sb.append("@r").append(i).append('\n');
			for(int j=0; j<len; j++){sb.append(BASES.charAt(j&3));}
			sb.append("\n+\n");
			for(int j=0; j<len; j++){sb.append('I');}
			sb.append('\n');
		}
		return sb.toString().getBytes(StandardCharsets.US_ASCII);
	}

	/** Interleaved FASTQ with pair IDs that allow FASTQ to link mates both ways. */
	private static byte[] pairedFastq(){
		final StringBuilder sb=new StringBuilder();
		appendRead(sb, "@p0/1", 2);
		appendRead(sb, "@p0/2", 3);
		appendRead(sb, "@p1/1", 3);
		appendRead(sb, "@p1/2", 3);
		return sb.toString().getBytes(StandardCharsets.US_ASCII);
	}

	private static void appendRead(final StringBuilder sb, final String name,
			final int len){
		sb.append(name).append('\n');
		for(int i=0; i<len; i++){sb.append(BASES.charAt(i&3));}
		sb.append("\n+\n");
		for(int i=0; i<len; i++){sb.append('I');}
		sb.append('\n');
	}

	/** Escapes output payload bytes without interpreting platform text defaults. */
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

	private static boolean hasIoCause(final Throwable thrown){
		Throwable current=thrown;
		while(current!=null){
			if(current instanceof IOException){return true;}
			current=current.getCause();
		}
		return false;
	}

	private static String clean(final String s){
		return s.replace('\t', ' ').replace('\n', ' ').replace('\r', ' ');
	}

	private static boolean equals(final byte[] a, final byte[] b){
		if(a.length!=b.length){return false;}
		for(int i=0; i<a.length; i++){
			if(a[i]!=b[i]){return false;}
		}
		return true;
	}

	private static String fileSet(final Path dir) throws IOException{
		final ArrayList<String> names=new ArrayList<String>();
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			for(final Path path : stream){
				names.add(path.getFileName().toString());
			}
		}
		Collections.sort(names);
		final StringBuilder sb=new StringBuilder();
		for(int i=0; i<names.size(); i++){
			if(i>0){sb.append(',');}
			sb.append(names.get(i));
		}
		return sb.toString();
	}

	private static void check(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	private static void require(final boolean condition, final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	private static final String INPUT="reads.fq";
	private static final String BASES="ACGT";
	private static final String BLOCKED_PARENT_PATH="blocked-parent";
	private static final byte[] HEADER="#Length\tCount\n".getBytes(StandardCharsets.US_ASCII);
	private static final byte[] UNPAIRED_ORACLE=("#Length\tCount\n1\t1\n"+
		"2\t2\n").getBytes(StandardCharsets.US_ASCII);
	private static final byte[] PAIRED_ORACLE=("#Length\tCount\n2\t1\n"+
		"3\t3\n").getBytes(StandardCharsets.US_ASCII);
	private static final byte[] LONG_ORACLE=("#Length\tCount\n4\t1\n"+
		"100000\t1\n100001\t1\n").getBytes(StandardCharsets.US_ASCII);
	private static final byte[] SENTINEL="sentinel\n".getBytes(StandardCharsets.US_ASCII);

	private enum Case{
		UNPAIRED("unpaired", UNPAIRED_ORACLE),
		PAIRED("paired", PAIRED_ORACLE),
		LONG("long", LONG_ORACLE),
		DISABLED("disabled", null),
		NULL("null", null),
		NONE("none", UNPAIRED_ORACLE),
		BRIEF("brief", null),
		DEFAULT("default", UNPAIRED_ORACLE),
		BLOCKED_PARENT("blocked-parent", null),
		COLLISION_EXACT("collision-exact", null),
		COLLISION_RELATIVE("collision-relative", null),
		COLLISION_SYMLINK("collision-symlink", null),
		COLLISION_HARDLINK("collision-hardlink", null),
		GUARD_LITERAL_PIPE_ZSTD("guard-literal-pipe-zstd", null),
		GUARD_REWRITTEN_PIPE("guard-rewritten-pipe", null),
		GUARD_PROCESS_STDERR("guard-process-stderr", null),
		GUARD_GZIP_STDERR("guard-gzip-stderr", null),
		GUARD_BAM_STDERR("guard-bam-stderr", null),
		GUARD_RAW_STDERR("guard-raw-stderr", null);

		Case(final String name_, final byte[] oracle_){
			name=name_;
			oracle=oracle_;
		}

		static Case forName(final String name){
			for(final Case c : values()){
				if(c.name.equals(name)){return c;}
			}
			throw new IllegalArgumentException("Unknown TestFormat length-histogram case: "+
				name);
		}

		void checkAlias(final Alias alias){
			if(this==BLOCKED_PARENT){
				require(alias.isLocal(), "case=blocked-parent supports only lhist|lhistfile.");
			}else if(this==DEFAULT){
				require(alias==Alias.LHIST,
					"case=default uses TestFormat's default lhist.txt path.");
			}else if(isCollision()){
				require(alias==Alias.LHIST,
					"case="+name+" supports only local alias lhist.");
			}else if(isConstructorGuard()){
				require(alias==Alias.LHIST,
					"case="+name+" supports only local alias lhist.");
			}
		}

		byte[] inputBytes(){
			if(this==PAIRED){return pairedFastq();}
			if(this==LONG){return fastq(4, 100000, 100001);}
			return fastq(1, 2, 2);
		}

		String optionValue(final Alias alias){
			if(this==NULL){return "null";}
			if(this==NONE){return "none";}
			if(this==BLOCKED_PARENT){return BLOCKED_PARENT_PATH+"/"+alias.outputName;}
			if(this==COLLISION_EXACT){return INPUT;}
			if(this==COLLISION_RELATIVE){return "./"+INPUT;}
			if(this==COLLISION_SYMLINK){return "reads-link.fq";}
			if(this==COLLISION_HARDLINK){return "reads-hardlink.fq";}
			if(isConstructorGuard()){return guardRequestName();}
			return alias.outputName;
		}

		Path histogramPath(final Path dir, final Alias alias){
			if(this==NULL){return dir.resolve(alias.outputName);}
			if(this==BLOCKED_PARENT){
				return dir.resolve(BLOCKED_PARENT_PATH).resolve(alias.outputName);
			}
			if(isConstructorGuard()){return dir.resolve(guardLinkName());}
			if(isCollision()){return dir.resolve(optionValue(alias)).normalize();}
			return dir.resolve(histogramName(alias));
		}

		String histogramName(final Alias alias){
			if(this==DEFAULT){return Alias.LHIST.outputName;}
			if(this==NONE){return "none";}
			return alias.outputName;
		}

		boolean isHealthy(){
			return this==UNPAIRED || this==PAIRED || this==LONG;
		}

		boolean expectsHistogram(final Mode mode, final Alias alias){
			if(mode==Mode.BASELINE){
				return alias==Alias.LENGTHHISTOGRAM &&
					(isHealthy() || this==DISABLED);
			}
			return isHealthy() || this==DEFAULT || (this==NONE && alias.isLocal());
		}

		boolean isCollision(){
			return this==COLLISION_EXACT || this==COLLISION_RELATIVE ||
				this==COLLISION_SYMLINK || this==COLLISION_HARDLINK;
		}

		boolean isConstructorGuard(){
			return this==GUARD_LITERAL_PIPE_ZSTD || this==GUARD_REWRITTEN_PIPE ||
				this==GUARD_PROCESS_STDERR || this==GUARD_GZIP_STDERR ||
				this==GUARD_BAM_STDERR || this==GUARD_RAW_STDERR;
		}

		String guardLinkName(){
			if(this==GUARD_LITERAL_PIPE_ZSTD){return "length|file.zst";}
			if(this==GUARD_REWRITTEN_PIPE){return "length_file.txt";}
			if(this==GUARD_PROCESS_STDERR){return "stderr.zst";}
			if(this==GUARD_GZIP_STDERR){return "stderr.gz";}
			if(this==GUARD_BAM_STDERR){return "stderr.bam";}
			if(this==GUARD_RAW_STDERR){return "stderr.txt";}
			throw new AssertionError("Not a constructor guard: "+name);
		}

		String guardRequestName(){
			if(this==GUARD_LITERAL_PIPE_ZSTD){return "length|file.zst";}
			if(this==GUARD_REWRITTEN_PIPE){return "length|file.txt";}
			return guardLinkName();
		}

		final String name;
		final byte[] oracle;
	}

	private enum Alias{
		LHIST("lhist", "lhist", "lhist.txt"),
		LHISTFILE("lhistfile", "lhistfile", "lhistfile.txt"),
		LENGTHHISTOGRAM("lengthhistogram", "lengthhistogram",
			"lengthhistogram.txt");

		Alias(final String name_, final String option_, final String outputName_){
			name=name_;
			option=option_;
			outputName=outputName_;
		}

		static Alias forName(final String name){
			for(final Alias a : values()){
				if(a.name.equals(name)){return a;}
			}
			throw new IllegalArgumentException("Unknown TestFormat length-histogram alias: "+
				name);
		}

		boolean isLocal(){
			return this==LHIST || this==LHISTFILE;
		}

		final String name;
		final String option;
		final String outputName;
	}

	private enum Mode{
		BASELINE("baseline"),
		FIXED("fixed");

		Mode(final String name_){
			name=name_;
		}

		static Mode forName(final String name){
			if(BASELINE.name.equals(name)){return BASELINE;}
			if(FIXED.name.equals(name)){return FIXED;}
			throw new IllegalArgumentException("Unknown TestFormat length-histogram mode: "+
				name);
		}

		final String name;
	}

	private static final class Result{
		Result(final Mode mode_, final Case testCase_, final Alias alias_,
				final boolean returned_, final String thrown_, final boolean histExists_,
				final boolean hasIoCause_, final byte[] histBytes_,
				final boolean inputUnchanged_, final boolean guardLinkSameFile_,
				final byte[] nullBytes_, final byte[] stdoutBytes_,
				final String filesBeforeSummary_){
			mode=mode_;
			testCase=testCase_;
			alias=alias_;
			returned=returned_;
			thrown=thrown_;
			histExists=histExists_;
			hasIoCause=hasIoCause_;
			histBytes=histBytes_;
			inputUnchanged=inputUnchanged_;
			guardLinkSameFile=guardLinkSameFile_;
			nullBytes=nullBytes_;
			stdoutBytes=stdoutBytes_;
			filesBeforeSummary=filesBeforeSummary_;
		}

		String expectedFileSet(){
			final ArrayList<String> names=new ArrayList<String>();
			names.add(INPUT);
			names.add("report.stdout");
			names.add("summary.tsv");
			if(testCase==Case.NULL){
				names.add("null");
			}else if(testCase==Case.BLOCKED_PARENT){
				names.add(BLOCKED_PARENT_PATH);
			}else if(testCase==Case.COLLISION_SYMLINK){
				names.add("reads-link.fq");
			}else if(testCase==Case.COLLISION_HARDLINK){
				names.add("reads-hardlink.fq");
			}else if(testCase.isConstructorGuard()){
				names.add(testCase.guardLinkName());
			}
			if(testCase.expectsHistogram(mode, alias)){
				names.add(testCase.histogramName(alias));
			}
			Collections.sort(names);
			final StringBuilder sb=new StringBuilder();
			for(int i=0; i<names.size(); i++){
				if(i>0){sb.append(',');}
				sb.append(names.get(i));
			}
			return sb.toString();
		}

		boolean isExpectedBlockedFailure(){
			return (hasIoCause && thrown.replace('\\', '/').contains(
				BLOCKED_PARENT_PATH+"/"+alias.outputName)) ||
				thrown.equals("java.lang.RuntimeException: TestFormat encountered a "+
				"validation or I/O error; results may be incomplete.");
		}

		final Mode mode;
		final Case testCase;
		final Alias alias;
		final boolean returned;
		final String thrown;
		final boolean histExists;
		final boolean hasIoCause;
		final byte[] histBytes;
		final boolean inputUnchanged;
		final boolean guardLinkSameFile;
		final byte[] nullBytes;
		final byte[] stdoutBytes;
		final String filesBeforeSummary;
	}

}
