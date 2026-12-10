package test.jgi;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.io.UnsupportedEncodingException;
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

import jgi.DedupeProtein;
import parse.Parse;
import shared.Shared;
import tax.TaxTree;

/**
 * Constructor-only observations for DedupeProtein shared path flags.
 * Each case runs the constructor only, in a fresh JVM and empty working directory.
 * The fixture pins Shared.threads() to 1 before construction; its controller also
 * pins ActiveProcessorCount=1 so t=1 is silent and deterministic.
 * @author Jean
 */
public final class DedupeProteinSharedPathTest{

	/** Requires case, expectation and an empty cwd in dir. */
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
			else{throw new IllegalArgumentException(
				"Unknown DedupeProtein shared path option: "+arg);}
		}
		require(testCase!=null, "Set case=<DedupeProtein shared path case>.");
		require(mode!=null, "Set mode=baseline|fixed.");
		require(directory!=null && !directory.isEmpty(), "Set dir=<empty case directory>.");

		final Path dir=Paths.get(directory).toAbsolutePath().normalize();
		final Path cwd=Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize();
		require(dir.equals(cwd), "Run each case with dir equal to the JVM working directory.");
		require(Files.isDirectory(dir), "Missing case directory: "+dir);
		require(Files.isWritable(dir), "Case directory must be writable: "+dir);
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			require(!stream.iterator().hasNext(), "Case directory must be empty: "+dir);
		}

		final Result result=runCase(testCase, mode, dir);
		writeSummary(dir, result);
		checkCase(result);
		System.out.println("DEDUPEPROTEIN_SHARED_PATH case="+testCase.name+
			" mode="+mode.name()+" returned="+result.returned+
			" stdoutBytes="+result.stdoutBytes.length+
			" stderrBytes="+result.stderrBytes.length+
			" thrown="+clean(result.thrown));
	}

	/** Seeds globals, runs one constructor-only observation, and restores globals. */
	private static Result runCase(final Case testCase, final Mode mode, final Path dir)
			throws Exception{
		Files.write(dir.resolve(INPUT), bytesFor(INPUT), StandardOpenOption.CREATE_NEW);

		final Globals original=Globals.make();
		final int originalThreads=Shared.threads();
		final String hostDefaultTaxPath=TaxTree.defaultTaxPath();
		final String hostDefaultFakeTreeFile=TaxTree.defaultFakeTreeFile;
		try{
			testCase.seedGlobals().restore();
			Shared.setThreads(1);
			final Globals beforeGlobals=Globals.make();
			final Snapshot beforeFiles=Snapshot.make(dir);
			final ByteArrayOutputStream stdout=new ByteArrayOutputStream();
			final ByteArrayOutputStream stderr=new ByteArrayOutputStream();
			DedupeProtein dedupeProtein=null;
			Throwable thrown=null;
			boolean returned=false;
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
			final Globals afterGlobals=Globals.make();
			final Snapshot afterFiles=Snapshot.make(dir);
			final Result result=new Result(testCase, mode, returned, thrown,
				dedupeProtein!=null, beforeGlobals, afterGlobals, beforeFiles, afterFiles,
				stdout.toByteArray(), stderr.toByteArray(), hostDefaultTaxPath,
				hostDefaultFakeTreeFile);
			Files.write(dir.resolve(STDOUT), result.stdoutBytes, StandardOpenOption.CREATE_NEW);
			Files.write(dir.resolve(STDERR), result.stderrBytes, StandardOpenOption.CREATE_NEW);
			return result;
		}finally{
			original.restore();
			Shared.setThreads(originalThreads);
		}
	}

	/** Writes exact captured bytes, file sets and globals before any assertions. */
	private static void writeSummary(final Path dir, final Result result)
			throws IOException{
		final StringBuilder sb=new StringBuilder();
		sb.append("key\tvalue\n");
		append(sb, "case", result.testCase.name);
		append(sb, "mode", result.mode.name());
		append(sb, "args", Arrays.toString(result.testCase.args));
		append(sb, "returned", result.returned);
		append(sb, "returnedObjectObserved", result.returnedObjectObserved);
		append(sb, "thrown", clean(result.thrown));
		append(sb, "thrownClass", result.thrownClass());
		append(sb, "thrownMessage", result.thrownMessage());
		append(sb, "thrownTopClass", result.thrownTopClass());
		append(sb, "thrownTopMethod", result.thrownTopMethod());
		append(sb, "hostDefaultTaxPath", result.hostDefaultTaxPath);
		append(sb, "hostDefaultFakeTreeFile", result.hostDefaultFakeTreeFile);
		append(sb, "expectedReturn", result.expected().shouldReturn);
		append(sb, "expectedTaxPath", result.expectedTaxPath());
		append(sb, "expectedTmpdir", result.expectedTmpdir());
		append(sb, "expectedTreeFile", result.expectedTreeFile());
		append(sb, "expectedFakeTreeFile", result.expectedFakeTreeFile());
		append(sb, "expectedLoadFakeTree", result.expected().loadFakeTree);
		append(sb, "expectedStderrHex", hex(result.expectedStderrBytes()));
		append(sb, "expectedStderrText", result.expectedStderr());
		result.beforeGlobals.append(sb, "before");
		result.afterGlobals.append(sb, "after");
		result.beforeFiles.append(sb, "before");
		result.afterFiles.append(sb, "after");
		append(sb, "stdoutHex", hex(result.stdoutBytes));
		append(sb, "stderrHex", hex(result.stderrBytes));
		append(sb, "stdoutText", new String(result.stdoutBytes, StandardCharsets.UTF_8));
		append(sb, "stderrText", new String(result.stderrBytes, StandardCharsets.UTF_8));
		Files.write(dir.resolve(SUMMARY), sb.toString().getBytes(StandardCharsets.UTF_8),
			StandardOpenOption.CREATE_NEW);
	}

	private static void checkCase(final Result result) throws IOException{
		final Case testCase=result.testCase;
		final Expectation expected=result.expected();
		require(testCase.seedGlobals().equals(result.beforeGlobals),
			testCase.name+" did not start from the seeded globals: "+result.beforeGlobals);
		require(result.returned==expected.shouldReturn,
			testCase.name+" return mismatch; thrown="+clean(result.thrown));
		if(expected.shouldReturn){
			require(result.thrown==null,
				testCase.name+" had unexpected throwable "+clean(result.thrown));
			require(result.returnedObjectObserved,
				testCase.name+" returned without an observed constructed object");
		}else{
			require(!result.returnedObjectObserved,
				testCase.name+" unexpectedly observed a returned object after failure");
			require(NullPointerException.class.getName().equals(result.thrownClass()),
				testCase.name+" threw "+result.thrownClass()+" instead of "+
				NullPointerException.class.getName());
			require("parse.Parser".equals(result.thrownTopClass()),
				testCase.name+" top stack class was "+result.thrownTopClass());
			require("parseCommonStatic".equals(result.thrownTopMethod()),
				testCase.name+" top stack method was "+result.thrownTopMethod());
		}
		require(Objects.equals(result.expectedTaxPath(), result.afterGlobals.taxPath),
			testCase.name+" TAX_PATH was "+result.afterGlobals.taxPath+
			" instead of "+result.expectedTaxPath());
		require(Objects.equals(result.expectedTmpdir(), result.afterGlobals.tmpdir),
			testCase.name+" tmpdir was "+result.afterGlobals.tmpdir+
			" instead of "+result.expectedTmpdir());
		require(Objects.equals(result.expectedTreeFile(), result.afterGlobals.treeFile),
			testCase.name+" treeFile was "+result.afterGlobals.treeFile+
			" instead of "+result.expectedTreeFile());
		require(Objects.equals(result.expectedFakeTreeFile(), result.afterGlobals.fakeTreeFile),
			testCase.name+" fakeTreeFile was "+result.afterGlobals.fakeTreeFile+
			" instead of "+result.expectedFakeTreeFile());
		require(result.afterGlobals.loadFakeTree==expected.loadFakeTree,
			testCase.name+" LOAD_FAKE_TREE was "+result.afterGlobals.loadFakeTree+
			" instead of "+expected.loadFakeTree);
		require(result.stdoutBytes.length==0,
			testCase.name+" wrote unexpected stdout: "+
			new String(result.stdoutBytes, StandardCharsets.UTF_8));
		require(Arrays.equals(result.expectedStderrBytes(), result.stderrBytes),
			testCase.name+" wrote stderr "+
			new String(result.stderrBytes, StandardCharsets.UTF_8)+
			" instead of "+result.expectedStderr());
		require(Arrays.equals(bytesFor(INPUT), result.beforeFiles.bytes(INPUT)),
			testCase.name+" started with unexpected input bytes");
		require(Arrays.equals(bytesFor(INPUT), result.afterFiles.bytes(INPUT)),
			testCase.name+" changed input bytes");
		require(!result.afterFiles.contains("file:"+OUTPUT),
			testCase.name+" unexpectedly opened output during construction");
		require(result.beforeFiles.entries.equals(expectedEntries(INPUT)),
			testCase.name+" unexpected starting files "+result.beforeFiles.entries);
		require(result.afterFiles.entries.equals(expectedEntries(INPUT)),
			testCase.name+" unexpected after-construction files "+
			result.afterFiles.entries);
		final ArrayList<String> expectedSummary=expectedEntries(INPUT);
		expectedSummary.add("file:"+STDOUT);
		expectedSummary.add("file:"+STDERR);
		expectedSummary.add("file:"+SUMMARY);
		Collections.sort(expectedSummary);
		require(Snapshot.make(Paths.get(System.getProperty("user.dir"))).entries.
			equals(expectedSummary),
			"Unexpected post-summary files for "+testCase.name);
	}

	private static ArrayList<String> expectedEntries(final String... names){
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
			DedupeProteinSharedPathTest.append(sb, prefix+"Files", entries.toString());
			DedupeProteinSharedPathTest.append(sb, prefix+"Bytes", bytesHex());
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

	/** Process-wide globals touched by DedupeProtein's parseCommonStatic path flags. */
	private static final class Globals{
		static Globals make(){
			return new Globals(TaxTree.TAX_PATH, Shared.tmpdir(), TaxTree.treeFile,
				TaxTree.fakeTreeFile, TaxTree.LOAD_FAKE_TREE);
		}

		static Globals seed(final boolean loadFakeTree){
			return new Globals(SEED_TAX_PATH, SEED_TMPDIR, SEED_TREE_FILE,
				SEED_FAKE_TREE_FILE, loadFakeTree);
		}

		Globals(final String taxPath_, final String tmpdir_, final String treeFile_,
				final String fakeTreeFile_, final boolean loadFakeTree_){
			taxPath=taxPath_;
			tmpdir=tmpdir_;
			treeFile=treeFile_;
			fakeTreeFile=fakeTreeFile_;
			loadFakeTree=loadFakeTree_;
		}

		void restore(){
			TaxTree.TAX_PATH=taxPath;
			Shared.setTmpdir(tmpdir);
			TaxTree.treeFile=treeFile;
			TaxTree.fakeTreeFile=fakeTreeFile;
			TaxTree.LOAD_FAKE_TREE=loadFakeTree;
		}

		void append(final StringBuilder sb, final String prefix){
			DedupeProteinSharedPathTest.append(sb, prefix+"TaxPath", taxPath);
			DedupeProteinSharedPathTest.append(sb, prefix+"Tmpdir", tmpdir);
			DedupeProteinSharedPathTest.append(sb, prefix+"TreeFile", treeFile);
			DedupeProteinSharedPathTest.append(sb, prefix+"FakeTreeFile", fakeTreeFile);
			DedupeProteinSharedPathTest.append(sb, prefix+"LoadFakeTree", loadFakeTree);
		}

		@Override
		public boolean equals(final Object other){
			if(this==other){return true;}
			if(!(other instanceof Globals)){return false;}
			final Globals g=(Globals)other;
			return loadFakeTree==g.loadFakeTree && Objects.equals(taxPath, g.taxPath) &&
				Objects.equals(tmpdir, g.tmpdir) && Objects.equals(treeFile, g.treeFile) &&
				Objects.equals(fakeTreeFile, g.fakeTreeFile);
		}

		@Override
		public int hashCode(){
			return Objects.hash(taxPath, tmpdir, treeFile, fakeTreeFile,
				Boolean.valueOf(loadFakeTree));
		}

		@Override
		public String toString(){
			return "Globals(TAX_PATH="+taxPath+", tmpdir="+tmpdir+
				", treeFile="+treeFile+", fakeTreeFile="+fakeTreeFile+
				", LOAD_FAKE_TREE="+loadFakeTree+")";
		}

		final String taxPath;
		final String tmpdir;
		final String treeFile;
		final String fakeTreeFile;
		final boolean loadFakeTree;

	}

	private static final class Result{
		Result(final Case testCase_, final Mode mode_, final boolean returned_,
				final Throwable thrown_, final boolean returnedObjectObserved_,
				final Globals beforeGlobals_, final Globals afterGlobals_,
				final Snapshot beforeFiles_, final Snapshot afterFiles_,
				final byte[] stdoutBytes_, final byte[] stderrBytes_,
				final String hostDefaultTaxPath_, final String hostDefaultFakeTreeFile_){
			testCase=testCase_;
			mode=mode_;
			returned=returned_;
			thrown=thrown_;
			returnedObjectObserved=returnedObjectObserved_;
			beforeGlobals=beforeGlobals_;
			afterGlobals=afterGlobals_;
			beforeFiles=beforeFiles_;
			afterFiles=afterFiles_;
			stdoutBytes=stdoutBytes_;
			stderrBytes=stderrBytes_;
			hostDefaultTaxPath=hostDefaultTaxPath_;
			hostDefaultFakeTreeFile=hostDefaultFakeTreeFile_;
		}

		Expectation expected(){return testCase.expected(mode);}

		String expectedTaxPath(){
			return expected().taxPath==HOST_DEFAULT ? hostDefaultTaxPath : expected().taxPath;
		}

		String expectedTmpdir(){return expected().tmpdir;}
		String expectedTreeFile(){return expected().treeFile;}

		String expectedFakeTreeFile(){
			return expected().fakeTreeFile==HOST_DEFAULT ? hostDefaultFakeTreeFile :
				expected().fakeTreeFile;
		}

		String thrownClass(){return thrown==null ? null : thrown.getClass().getName();}
		String thrownMessage(){return thrown==null ? null : thrown.getMessage();}

		String thrownTopClass(){
			return thrown==null || thrown.getStackTrace().length<1 ? null :
				thrown.getStackTrace()[0].getClassName();
		}

		String thrownTopMethod(){
			return thrown==null || thrown.getStackTrace().length<1 ? null :
				thrown.getStackTrace()[0].getMethodName();
		}

		String expectedStderr(){
			final String nl=System.lineSeparator();
			return "Executing jgi.DedupeProtein "+Arrays.toString(testCase.args)+
				nl+"Version "+Shared.BBTOOLS_VERSION_STRING+nl+nl;
		}

		byte[] expectedStderrBytes(){
			return expectedStderr().getBytes(StandardCharsets.UTF_8);
		}

		final Case testCase;
		final Mode mode;
		final boolean returned;
		final Throwable thrown;
		final boolean returnedObjectObserved;
		final Globals beforeGlobals;
		final Globals afterGlobals;
		final Snapshot beforeFiles;
		final Snapshot afterFiles;
		final byte[] stdoutBytes;
		final byte[] stderrBytes;
		final String hostDefaultTaxPath;
		final String hostDefaultFakeTreeFile;
	}

	private enum Mode{
		BASELINE,
		FIXED;

		static Mode forName(final String name){
			for(final Mode mode : values()){
				if(mode.name().equalsIgnoreCase(name)){return mode;}
			}
			throw new IllegalArgumentException("Unknown DedupeProteinSharedPathTest mode: "+
				name);
		}
	}

	private enum Case{
		INTERIOR_EQUALS("shared-paths-extra-equals",
			new String[]{"in="+INPUT, "out="+OUTPUT, "taxpath=tax=path",
				"tmpdir=tmp=dir", "treefile=tree=file", "faketree=fake=file"},
			new Expectation(true, "tax", "tmp/", "tree", "fake", true),
			new Expectation(true, "tax=path", "tmp=dir/", "tree=file", "fake=file", true)),

		ALL_EQUALS("shared-paths-all-equals",
			new String[]{"in="+INPUT, "out="+OUTPUT, "tmpdir===", "treefile===",
				"faketree==="},
			new Expectation(true, SEED_TAX_PATH, null, null, HOST_DEFAULT, true),
			new Expectation(true, SEED_TAX_PATH, "==/", "==", "==", true)),

		TAXPATH_ALL_EQUALS("taxpath-all-equals-throws",
			new String[]{"in="+INPUT, "out="+OUTPUT, "taxpath==="},
			Expectation.seededFailure(),
			new Expectation(true, "==", SEED_TMPDIR, SEED_TREE_FILE,
				SEED_FAKE_TREE_FILE, false)),

		SPECIAL_VALUES("shared-special-values",
			new String[]{"in="+INPUT, "out="+OUTPUT, "taxpath=auto", "treefile=none",
				"tmpdir=", "faketree"},
			new Expectation(true, HOST_DEFAULT, null, null, HOST_DEFAULT, true)),

		FAKETREE_FALSE("faketree-false-retains-path",
			new String[]{"in="+INPUT, "out="+OUTPUT, "faketree=false"},
			new Expectation(true, SEED_TAX_PATH, SEED_TMPDIR, SEED_TREE_FILE,
				SEED_FAKE_TREE_FILE, false), true),

		TRUE_NULL_BARE("faketree-true-tree-null-tmpdir-bare",
			new String[]{"in="+INPUT, "out="+OUTPUT, "faketree=true", "treefile=null",
				"tmpdir"},
			new Expectation(true, SEED_TAX_PATH, null, null, HOST_DEFAULT, true)),

		TAXPATH_EMPTY("taxpath-empty-throws",
			new String[]{"in="+INPUT, "out="+OUTPUT, "taxpath="},
			Expectation.seededFailure()),

		TAXPATH_BARE("taxpath-bare-throws",
			new String[]{"in="+INPUT, "out="+OUTPUT, "taxpath"},
			Expectation.seededFailure());

		Case(final String name_, final String[] args_, final Expectation both_){
			this(name_, args_, both_, both_, false);
		}

		Case(final String name_, final String[] args_, final Expectation both_,
				final boolean seedLoadFakeTree_){
			this(name_, args_, both_, both_, seedLoadFakeTree_);
		}

		Case(final String name_, final String[] args_, final Expectation baseline_,
				final Expectation fixed_){
			this(name_, args_, baseline_, fixed_, false);
		}

		Case(final String name_, final String[] args_, final Expectation baseline_,
				final Expectation fixed_, final boolean seedLoadFakeTree_){
			name=name_;
			args=appendCommon(args_);
			baseline=baseline_;
			fixed=fixed_;
			seedLoadFakeTree=seedLoadFakeTree_;
		}

		Expectation expected(final Mode mode){
			return mode==Mode.BASELINE ? baseline : fixed;
		}

		Globals seedGlobals(){return Globals.seed(seedLoadFakeTree);}

		static Case forName(final String name){
			for(final Case testCase : values()){
				if(testCase.name.equals(name)){return testCase;}
			}
			throw new IllegalArgumentException(
				"Unknown DedupeProtein shared path case: "+name);
		}

		final String name;
		final String[] args;
		final Expectation baseline;
		final Expectation fixed;
		final boolean seedLoadFakeTree;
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

	private static final class Expectation{
		Expectation(final boolean shouldReturn_, final String taxPath_, final String tmpdir_,
				final String treeFile_, final String fakeTreeFile_,
				final boolean loadFakeTree_){
			shouldReturn=shouldReturn_;
			taxPath=taxPath_;
			tmpdir=tmpdir_;
			treeFile=treeFile_;
			fakeTreeFile=fakeTreeFile_;
			loadFakeTree=loadFakeTree_;
		}

		static Expectation seededFailure(){
			return new Expectation(false, SEED_TAX_PATH, SEED_TMPDIR, SEED_TREE_FILE,
				SEED_FAKE_TREE_FILE, false);
		}

		final boolean shouldReturn;
		final String taxPath;
		final String tmpdir;
		final String treeFile;
		final String fakeTreeFile;
		final boolean loadFakeTree;
	}

	private static final String INPUT="left.fa";
	private static final String OUTPUT="merged.fa";
	private static final String SUMMARY="summary.tsv";
	private static final String STDOUT="stdout.txt";
	private static final String STDERR="stderr.txt";
	private static final String SEED_TAX_PATH="seed/tax=path";
	private static final String SEED_TMPDIR="seed/tmp=dir/";
	private static final String SEED_TREE_FILE="seed/tree=file.taxtree.gz";
	private static final String SEED_FAKE_TREE_FILE="seed/fake=tree.tsv.gz";
	private static final String HOST_DEFAULT=new String("HOST_DEFAULT");
	private static final char[] HEX="0123456789abcdef".toCharArray();

}
