package test.jgi;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.lang.reflect.Constructor;
import java.lang.reflect.Field;
import java.lang.reflect.InvocationTargetException;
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
import java.util.List;
import java.util.Locale;
import java.util.Map;

import fileIO.ReadWrite;
import jgi.BBQC;
import parse.Parse;
import parse.PreParser;
import shared.Shared;

/**
 * Finite constructor-only argument observations for BBQC.
 * Run one case per fresh JVM and empty working directory. Never invokes product
 * main, process, downstream tools or deletion helpers. Expected values are literal
 * tables; fixed-phase expectations do not imply that a repair has been executed.
 * @author Shinobu
 * @date Dec 7, 2026
 */
public final class BBQCConstructorTest{

	/** Requires case, phase=baseline|fixed, and dir equal to an empty JVM cwd. */
	public static void main(final String[] args) throws Exception{
		String caseName=null, phase=null, directory=null;
		for(final String arg : args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			require(pair.length==2, "Expected fixture flag=value: "+arg);
			final String key=pair[0].toLowerCase(Locale.ROOT);
			if(key.equals("case")){caseName=pair[1];
			}else if(key.equals("phase")){phase=pair[1];
			}else if(key.equals("dir")){directory=pair[1];
			}else{throw new IllegalArgumentException("Unknown fixture option: "+arg);}
		}
		require(caseName!=null && directory!=null, "Set case and dir for one constructor observation.");
		require("baseline".equals(phase) || "fixed".equals(phase), "Set phase=baseline or phase=fixed.");
		final Path dir=Paths.get(directory).toAbsolutePath().normalize();
		require(dir.equals(Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize()),
			"Fixture dir must be the JVM working directory so all test files stay together.");
		require(Files.isDirectory(dir) && names(dir).isEmpty(), "Use a fresh empty case directory: "+dir);
		require(BBQC.class.desiredAssertionStatus(), "BBQC constructor cases require assertions enabled.");
		final Spec spec=specification(caseName);
		final Map<String, String> expected="fixed".equals(phase) ? spec.fixed : spec.baseline;

		Shared.setThreads(1);
		ReadWrite.setZipThreads(1);
		ReadWrite.USE_PIGZ=ReadWrite.USE_UNPIGZ=false;
		PreParser.silent=true;
		PreParser.printExecuting=false;
		for(final String input : INPUTS){Files.write(dir.resolve(input), FASTQ, StandardOpenOption.CREATE_NEW);}
		final List<String> before=names(dir);
		final String[] requested=spec.args.clone(), passed=spec.args.clone();
		final ByteArrayOutputStream stdout=new ByteArrayOutputStream(), stderr=new ByteArrayOutputStream();
		final PrintStream oldOut=System.out, oldErr=System.err;
		final PrintStream captureOut=new PrintStream(stdout, true, "UTF-8");
		final PrintStream captureErr=new PrintStream(stderr, true, "UTF-8");
		BBQC product=null;
		Throwable thrown=null;
		try{
			System.setOut(captureOut);
			System.setErr(captureErr);
			final Constructor<BBQC> constructor=BBQC.class.getDeclaredConstructor(String[].class);
			constructor.setAccessible(true);
			product=constructor.newInstance((Object)passed);
		}catch(final Throwable t){
			thrown=(t instanceof InvocationTargetException && t.getCause()!=null ? t.getCause() : t);
		}finally{
			captureOut.flush();
			captureErr.flush();
			System.setOut(oldOut);
			System.setErr(oldErr);
		}
		final List<String> after=names(dir);
		final Map<String, String> observed=new LinkedHashMap<String, String>();
		if(product!=null){
			for(final String key : expected.keySet()){observed.put(key, observe(product, key));}
		}
		boolean inputsUnchanged=true;
		for(final String input : INPUTS){
			final Path path=dir.resolve(input);
			inputsUnchanged&=Files.isRegularFile(path) && Arrays.equals(FASTQ, Files.readAllBytes(path));
		}
		final StringBuilder summary=new StringBuilder("key\tvalue\n");
		row(summary, "case", caseName);
		row(summary, "phase", phase);
		row(summary, "requestedArgs", Arrays.toString(requested));
		row(summary, "passedArgsAfter", Arrays.toString(passed));
		row(summary, "returned", product!=null);
		row(summary, "thrownClass", thrown==null ? "" : thrown.getClass().getName());
		row(summary, "thrownMessage", thrown==null ? "" : thrown.getMessage());
		row(summary, "beforeFiles", before);
		row(summary, "afterFiles", after);
		row(summary, "inputsUnchanged", inputsUnchanged);
		row(summary, "stdoutBytes", stdout.size());
		row(summary, "stderrBytes", stderr.size());
		for(final String key : expected.keySet()){
			row(summary, "baseline."+key, spec.baseline.get(key));
			row(summary, "wanted."+key, spec.fixed.get(key));
			row(summary, "expected."+key, expected.get(key));
			row(summary, "observed."+key, observed.get(key));
		}
		Files.write(dir.resolve("constructor.stdout"), stdout.toByteArray(), StandardOpenOption.CREATE_NEW);
		Files.write(dir.resolve("constructor.stderr"), stderr.toByteArray(), StandardOpenOption.CREATE_NEW);
		Files.write(dir.resolve("observations.tsv"), summary.toString().getBytes(StandardCharsets.UTF_8), StandardOpenOption.CREATE_NEW);
		require(product!=null && thrown==null, "Constructor must return for "+caseName+": "+thrown);
		require(stdout.size()==0 && stderr.size()==0, "Silent constructor wrote diagnostics; see captured streams.");
		require(before.equals(after) && inputsUnchanged, "Constructor-only case changed files: "+caseName);
		for(final String key : expected.keySet()){
			require(expected.get(key).equals(observed.get(key)), caseName+" field "+key+
				" expected="+expected.get(key)+" observed="+observed.get(key));
		}
		final List<String> finalNames=new ArrayList<String>(before);
		finalNames.addAll(Arrays.asList("constructor.stdout", "constructor.stderr", "observations.tsv"));
		Collections.sort(finalNames);
		require(finalNames.equals(names(dir)), "Fixture produced unexpected files for "+caseName);
		System.out.println("BBQC_CONSTRUCTOR phase="+phase+" case="+caseName+" fields="+expected.size()+" returned=true");
	}

	/** Supplies literal requested arguments and independent baseline/wanted field tables. */
	private static Spec specification(final String name){
		if(name.equals("ordinary")){
			final Map<String, String> values=values("in1", "reads.fq", "out1", "result.fq",
				"qfin1", "reads.qual", "qfout1", "result.qual", "filterrefs", "1:[ref.fa]",
				"mainArtifactFile", "artifact.fa", "outDir", "folder/", "logName", "folder/status.log.tmp",
				"fileListName", "folder/outputs.txt", "mapRef", "human.fa", "symbols", "qc",
				"primaryArgList", "1:[ow=true]");
			return new Spec(base("qfin=reads.qual", "qfout=result.qual", "ref=ref.fa", "artifactdb=artifact.fa",
				"outdir=folder", "log=status.log", "filelist=outputs.txt", "mapref=human.fa"), values, values);
		}else if(name.equals("local_equals")){
			return new Spec(base("in=reads=one.fq", "out=result=one.fq", "qfin=reads=one.qual",
				"qfout=result=one.qual", "ref=ref=one.fa", "artifactdb=artifact=one.fa", "outdir=folder=one",
				"log=status=one.log", "filelist=outputs=one.txt", "mapref=human=one.fa", "symbols=qc=one"),
				values("in1", "reads", "out1", "result", "qfin1", "reads", "qfout1", "result",
					"filterrefs", "1:[ref]", "mainArtifactFile", "artifact", "outDir", "folder/",
					"logName", "folder/status.tmp", "fileListName", "folder/outputs", "mapRef", "human",
					"symbols", "qc", "primaryArgList", "1:[ow=true]"),
				values("in1", "reads=one.fq", "out1", "result=one.fq", "qfin1", "reads=one.qual", "qfout1", "result=one.qual",
					"filterrefs", "1:[ref=one.fa]", "mainArtifactFile", "artifact=one.fa", "outDir", "folder=one/",
					"logName", "folder=one/status=one.log.tmp", "fileListName", "folder=one/outputs=one.txt",
					"mapRef", "human=one.fa", "symbols", "qc=one", "primaryArgList", "1:[ow=true]"));
		}else if(name.equals("aliases")){
			return new Spec(base("input1=reads=one.fq", "OuTpUt1=result=one.fq", "qfin1=reads=one.qual",
				"qfout1=result=one.qual", "path=folder=one", "overallstats=overall=one.txt",
				"kmerstats=kmers=one.txt", "scafstats=scaffolds=one.txt", "mappath=index=one"),
				values("in1", "reads", "out1", "result", "qfin1", "reads", "qfout1", "result", "outDir", "folder/",
					"rqcStatsName", "folder/overall", "kmerStatsName", "folder/kmers",
					"scaffoldStatsName", "folder/scaffolds", "indexPath", "index"),
				values("in1", "reads=one.fq", "out1", "result=one.fq", "qfin1", "reads=one.qual",
					"qfout1", "result=one.qual", "outDir", "folder=one/", "rqcStatsName", "folder=one/overall=one.txt",
					"kmerStatsName", "folder=one/kmers=one.txt", "scaffoldStatsName", "folder=one/scaffolds=one.txt",
					"indexPath", "index=one"));
		}else if(name.equals("empty_values") || name.equals("null_values")){
			final String value=name.equals("null_values") ? "null" : "";
			final Map<String, String> values=values("in1", "reads.fq", "out1", "result.fq", "qfin1", "<null>",
				"qfout1", "<null>", "mainArtifactFile", "<null>", "logName", "<null>", "fileListName", "<null>",
				"mapRef", "<null>", "outDir", "", "filterrefs", "0:[]", "primaryArgList", "1:[ow=true]");
			return new Spec(base("qfin="+value, "qfout="+value, "artifactdb="+value, "log="+value,
				"filelist="+value, "mapref="+value, "path="+value, "ref="+value), values, values);
		}else if(name.equals("passthrough")){
			final Map<String, String> values=values("in1", "reads.fq", "out1", "result.fq",
				"primaryArgList", "2:[Downstream_Option=left=right, ow=true]");
			return new Spec(base("Downstream_Option=left=right"), values, values);
		}else if(name.equals("positional")){
			final Map<String, String> values=values("in1", "reads.fq", "out1", "result.fq", "primaryArgList", "1:[ow=true]");
			return new Spec(new String[]{"reads.fq", "out=result.fq", "symbols=qc"}, values, values);
		}else if(name.equals("leading_equals")){
			return new Spec(base("qfin==reads.qual", "artifactdb==ref.fa", "ref==ref.fa"),
				values("in1", "reads.fq", "out1", "result.fq", "qfin1", "", "mainArtifactFile", "", "filterrefs", "1:[]"),
				values("in1", "reads.fq", "out1", "result.fq", "qfin1", "=reads.qual", "mainArtifactFile", "=ref.fa", "filterrefs", "1:[=ref.fa]"));
		}
		throw new IllegalArgumentException("Unknown BBQC constructor case: "+name);
	}

	/** Gives every non-positional case an explicit input/output and stable symbol string. */
	private static String[] base(final String...extra){
		final ArrayList<String> args=new ArrayList<String>(Arrays.asList("in=reads.fq", "out=result.fq", "symbols=qc"));
		args.addAll(Arrays.asList(extra));
		return args.toArray(new String[0]);
	}

	/** Builds a literal field table, rejecting duplicate or incomplete expectations. */
	private static Map<String, String> values(final String...pairs){
		require((pairs.length&1)==0, "Literal field expectations require name/value pairs.");
		final Map<String, String> map=new LinkedHashMap<String, String>();
		for(int i=0; i<pairs.length; i+=2){
			require(map.put(pairs[i], pairs[i+1])==null, "Duplicate expected field: "+pairs[i]);
		}
		return map;
	}

	/** Observes a declared field; list size distinguishes an empty list from one empty element. */
	private static String observe(final BBQC product, final String name) throws Exception{
		final Field field=BBQC.class.getDeclaredField(name);
		field.setAccessible(true);
		final Object value=field.get(product);
		if(value==null){return "<null>";}
		if(value instanceof List<?>){return ((List<?>)value).size()+":"+value;}
		return value.toString();
	}

	/** Lists direct children only; construction must not add output files or directories. */
	private static List<String> names(final Path dir) throws Exception{
		final List<String> names=new ArrayList<String>();
		try(DirectoryStream<Path> entries=Files.newDirectoryStream(dir)){
			for(final Path path : entries){names.add(path.getFileName().toString());}
		}
		Collections.sort(names);
		return names;
	}

	/** Escapes observation cells without losing literal null, tab or newline distinctions. */
	private static void row(final StringBuilder out, final String key, final Object value){
		final String text=value==null ? "<null>" : value.toString();
		out.append(key).append('\t').append(text.replace("\\", "\\\\").replace("\t", "\\t")
			.replace("\r", "\\r").replace("\n", "\\n")).append('\n');
	}

	/** Fixture failures must remain loud even if Java assertions are accidentally disabled. */
	private static void require(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	/** Case inputs and literal expected fields for the two source phases. */
	private static final class Spec{
		Spec(final String[] args_, final Map<String, String> baseline_, final Map<String, String> fixed_){
			require(baseline_.keySet().equals(fixed_.keySet()), "Baseline and fixed tables must observe identical fields.");
			args=args_;
			baseline=baseline_;
			fixed=fixed_;
		}
		final String[] args;
		final Map<String, String> baseline, fixed;
	}

	private static final String[] INPUTS={"reads.fq", "reads=one.fq"};
	private static final byte[] FASTQ="@r1\nACGT\n+\nIIII\n".getBytes(StandardCharsets.UTF_8);
}
