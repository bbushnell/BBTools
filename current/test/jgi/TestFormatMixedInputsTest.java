package test.jgi;

import java.io.ByteArrayOutputStream;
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
 * TestFormat regression cases for finite sequence, VAR, and mixed sequence+VAR inputs.
 * Each case uses a fresh JVM.
 * @author Jean
 */
public final class TestFormatMixedInputsTest{

	/** Requires case and an empty cwd in dir. */
	public static void main(final String[] args) throws Exception{
		Case testCase=null;
		String directory=null;
		for(final String arg : args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			require(pair.length==2, "Expected flag=value: "+arg);
			if(pair[0].equals("case")){testCase=Case.forName(pair[1]);}
			else if(pair[0].equals("dir")){directory=pair[1];}
			else{throw new IllegalArgumentException("Unknown TestFormat mixed-input option: "+arg);}
		}
		require(testCase!=null, "Set case=sequence-only|var-only|fastq-var|var-fastq.");
		require(directory!=null && !directory.isEmpty(), "Set dir=<empty case directory>.");

		final Path dir=Paths.get(directory).toAbsolutePath().normalize();
		final Path cwd=Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize();
		require(dir.equals(cwd), "Run each case with dir equal to the JVM working directory.");
		require(Files.isDirectory(dir), "Missing case directory: "+dir);
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			require(!stream.iterator().hasNext(), "Case directory must be empty: "+dir);
		}

		final Result result=runCase(testCase, dir);
		writeSummary(dir, result);
		checkCase(result, dir);
		System.out.println("TESTFORMAT_MIXED_INPUTS case="+testCase.name+
			" returned="+result.returned+" stdoutBytes="+
			result.stdoutBytes.length+" thrown="+clean(result.thrown));
	}

	/** Runs one TestFormat.main call in an owned directory and captures its stdout. */
	private static Result runCase(final Case testCase, final Path dir) throws IOException{
		if(testCase.hasReads){Files.write(dir.resolve(READS), READ_BYTES, StandardOpenOption.CREATE_NEW);}
		if(testCase.hasVars){Files.write(dir.resolve(VARS), VAR_BYTES, StandardOpenOption.CREATE_NEW);}

		final ByteArrayOutputStream baos=new ByteArrayOutputStream();
		final PrintStream oldOut=System.out;
		Throwable thrown=null;
		try(PrintStream out=new PrintStream(baos, true, "UTF-8")){
			System.setOut(out);
			try{
				TestFormat.main(testCase.testFormatArgs());
			}catch(final Throwable t){
				thrown=t;
			}finally{
				out.flush();
				System.setOut(oldOut);
			}
		}

		final byte[] stdoutBytes=baos.toByteArray();
		Files.write(dir.resolve("report.stdout"), stdoutBytes,
			StandardOpenOption.CREATE_NEW);
		final boolean readsUnchanged=!testCase.hasReads || same(dir.resolve(READS), READ_BYTES);
		final boolean varsUnchanged=!testCase.hasVars || same(dir.resolve(VARS), VAR_BYTES);
		return new Result(testCase, thrown==null, clean(thrown), readsUnchanged,
			varsUnchanged, stdoutBytes, files(dir));
	}

	/** Checks single-input values and the boundaries and order of mixed reports. */
	private static void checkCase(final Result result, final Path dir) throws IOException{
		check(result.returned, "TestFormat should return normally: "+result.thrown);
		check(result.readsUnchanged, "TestFormat changed FASTQ input bytes.");
		check(result.varsUnchanged, "TestFormat changed VAR input bytes.");
		final String text=new String(result.stdoutBytes, StandardCharsets.US_ASCII);
		if(result.testCase==Case.SEQUENCE_ONLY){
			checkContains(text, "Format\t\tfastq\n");
			checkContains(text, "Compression\traw\n");
			checkContains(text, "Reads\t\t1\n");
			checkContains(text, "Bases\t\t4\n");
			checkOmitsVariantAggregate(text);
		}else if(result.testCase==Case.VAR_ONLY){
			checkContains(text, "Format\t\tvar\n");
			checkContains(text, "Compression\traw\n");
			checkContains(text, "HeaderLines\t3\n");
			checkContains(text, "Variants\t1\n");
			checkContains(text, "Ploidy\t\t2\n");
			checkContains(text, "PairingRate\t0.7500\n");
			check(!text.contains("Reads\t\t1\n"), "VAR-only output reported sequence reads: "+clean(text));
		}else{
			int reads=text.indexOf("File\t\t"+READS+"\nFormat\t\tfastq\n");
			int vars=text.indexOf("File\t\t"+VARS+"\nFormat\t\tvar\n");
			check(reads>=0 && vars>=0 && (vars<reads)==result.testCase.varFirst,
				"Missing or out-of-order per-file report: "+clean(text));
			String seq=text.substring(reads, reads<vars ? vars : text.length());
			String var=text.substring(vars, vars<reads ? reads : text.length());
			checkContains(seq, "Reads\t\t1\n");
			checkContains(seq, "Bases\t\t4\n");
			checkOmitsVariantAggregate(seq);
			checkContains(var, "Variants\t1\n");
			checkContains(var, "Ploidy\t\t2\n");
			check(!var.contains("Reads\t\t"), "Sequence counts in VAR report: "+clean(var));
		}
		check(files(dir).equals(result.expectedFileSet()),
			"Unexpected file set: "+files(dir)+" != "+result.expectedFileSet());
	}

	/** Writes complete stdout and preservation observations before enforcing the oracle. */
	private static void writeSummary(final Path dir, final Result result) throws IOException{
		final String header="case\treturned\treadsUnchanged\tvarsUnchanged"+
			"\tstdoutBytes\tescapedStdout\tfilesBeforeSummary\tthrown\n";
		final String row=result.testCase.name+"\t"+result.returned+"\t"+
			result.readsUnchanged+"\t"+result.varsUnchanged+"\t"+
			result.stdoutBytes.length+"\t"+escape(result.stdoutBytes)+"\t"+
			result.filesBeforeSummary+"\t"+result.thrown+"\n";
		Files.write(dir.resolve("summary.tsv"),
			(header+row).getBytes(StandardCharsets.UTF_8),
			StandardOpenOption.CREATE_NEW);
	}

	/** Escapes stdout payload bytes without interpreting platform text defaults. */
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

	/** Returns sorted regular entry names in dir. */
	private static String files(final Path dir) throws IOException{
		final ArrayList<String> names=new ArrayList<String>();
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			for(final Path path : stream){names.add(path.getFileName().toString());}
		}
		Collections.sort(names);
		final StringBuilder sb=new StringBuilder();
		for(int i=0; i<names.size(); i++){
			if(i>0){sb.append(',');}
			sb.append(names.get(i));
		}
		return sb.toString();
	}

	/** Returns whether path still contains the exact expected bytes. */
	private static boolean same(final Path path, final byte[] expected) throws IOException{
		final byte[] observed=Files.readAllBytes(path);
		if(observed.length!=expected.length){return false;}
		for(int i=0; i<expected.length; i++){
			if(observed[i]!=expected[i]){return false;}
		}
		return true;
	}

	private static void checkContains(final String text, final String target){
		check(text.contains(target), "Expected stdout to contain "+clean(target)+": "+clean(text));
	}

	private static void checkOmitsVariantAggregate(final String text){
		check(!text.contains("HeaderLines\t"), "Mixed sequence output reported HeaderLines: "+clean(text));
		check(!text.contains("Variants\t"), "Mixed sequence output reported Variants: "+clean(text));
		check(!text.contains("Ploidy\t"), "Mixed sequence output reported Ploidy: "+clean(text));
		check(!text.contains("PairingRate\t"), "Mixed sequence output reported PairingRate: "+clean(text));
	}

	private static void require(final boolean condition, final String message){
		if(!condition){throw new IllegalArgumentException(message);}
	}

	private static void check(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	private static String clean(final Throwable t){return t==null ? "" : clean(t.toString());}

	private static String clean(final String s){return s.replace('\t', ' ').replace('\n', ' ');}

	private TestFormatMixedInputsTest(){throw new AssertionError();}

	/** One fresh-JVM regression case and its input ordering. */
	enum Case{
		SEQUENCE_ONLY("sequence-only", true, false, false),
		VAR_ONLY("var-only", false, true, true),
		FASTQ_VAR("fastq-var", true, true, false),
		VAR_FASTQ("var-fastq", true, true, true);

		static Case forName(final String name){
			for(final Case c : values()){
				if(c.name.equals(name)){return c;}
			}
			throw new IllegalArgumentException("Unknown case: "+name);
		}

		String[] testFormatArgs(){
			final ArrayList<String> args=new ArrayList<String>();
			args.add("sketch=f");
			args.add("hist=f");
			args.add("full=t");
			args.add("t=1");
			args.add("merge=f");
			args.add("trim=f");
			args.add("dimers=f");
			args.add("parsezmw=f");
			if(varFirst && hasVars){args.add("in="+VARS);}
			if(hasReads){args.add("in="+READS);}
			if(!varFirst && hasVars){args.add("in="+VARS);}
			return args.toArray(new String[args.size()]);
		}

		Case(final String name_, final boolean hasReads_, final boolean hasVars_,
				final boolean varFirst_){
			name=name_;
			hasReads=hasReads_;
			hasVars=hasVars_;
			varFirst=varFirst_;
		}

		final String name;
		final boolean hasReads;
		final boolean hasVars;
		final boolean varFirst;
	}

	/** Captured observations from one TestFormat call. */
	static final class Result{

		Result(final Case testCase_, final boolean returned_, final String thrown_,
				final boolean readsUnchanged_, final boolean varsUnchanged_,
				final byte[] stdoutBytes_, final String filesBeforeSummary_){
			testCase=testCase_;
			returned=returned_;
			thrown=thrown_;
			readsUnchanged=readsUnchanged_;
			varsUnchanged=varsUnchanged_;
			stdoutBytes=stdoutBytes_;
			filesBeforeSummary=filesBeforeSummary_;
		}

		String expectedFileSet(){
			final ArrayList<String> names=new ArrayList<String>();
			if(testCase.hasReads){names.add(READS);}
			if(testCase.hasVars){names.add(VARS);}
			names.add("report.stdout");
			names.add("summary.tsv");
			Collections.sort(names);
			final StringBuilder sb=new StringBuilder();
			for(int i=0; i<names.size(); i++){
				if(i>0){sb.append(',');}
				sb.append(names.get(i));
			}
			return sb.toString();
		}

		final Case testCase;
		final boolean returned;
		final String thrown;
		final boolean readsUnchanged;
		final boolean varsUnchanged;
		final byte[] stdoutBytes;
		final String filesBeforeSummary;
	}

	private static final String READS="reads.fq";
	private static final String VARS="calls.var";
	private static final byte[] READ_BYTES=("@r0\nACGT\n+\nIIII\n").getBytes(StandardCharsets.US_ASCII);
	private static final byte[] VAR_BYTES=(
		"#ploidy\t2\n"+
		"#pairingRate\t0.75\n"+
		"#scaf\tstart\tstop\ttype\tcall\tr1p\tr1m\tr2p\tr2m\tpaired\t"+
		"lengthSum\tmapq\tmapqMax\tbaseq\tbaseqMax\tedist\tedistMax\t"+
		"id\tidMax\tcov\tminusCov\tnearbyVarCount\tflagged\t"+
		"contigEndDist\tphredScore\n"+
		"0\t1\t2\tSUB\tA\t1\t0\t0\t0\t0\t4\t30\t30\t40\t40\t"+
		"1\t1\t400\t400\t1\t0\t0\t0\t1\t20\n").getBytes(StandardCharsets.US_ASCII);
}
