package test.jgi;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.lang.reflect.Constructor;
import java.lang.reflect.Field;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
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

import tracker.EntropyTracker;

/**
 * Constructor and argument-capture fixture for RQCFilter3 entropy settings.
 * It never invokes process or opens input reads; it calls filter1 only far
 * enough to capture the BBDukS command written by the dry-run reproducer.
 * @author Jean
 */
public final class RQCFilter3EntropyForwardingTest{

	/** Runs phase=baseline|fixed in a fresh empty dir that is also the JVM cwd. */
	public static void main(final String[] args) throws Exception{
		String phase=null, directory=null;
		for(final String arg : args){
			final int equals=arg.indexOf('=');
			require(equals>0, "Expected fixture flag=value: "+arg);
			final String key=arg.substring(0, equals).toLowerCase(Locale.ROOT);
			final String value=arg.substring(equals+1);
			if(key.equals("phase")){phase=value;}
			else if(key.equals("dir")){directory=value;}
			else{throw new IllegalArgumentException("Unknown fixture option: "+arg);}
		}
		require("baseline".equals(phase) || "fixed".equals(phase),
			"Set phase=baseline or phase=fixed.");
		require(directory!=null, "Set dir to a fresh scratch working directory.");
		final Path root=Paths.get(directory).toAbsolutePath().normalize();
		require(root.equals(Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize()),
			"Run from dir so accidental constructor output stays under scratch.");
		require(Files.isDirectory(root) && names(root).isEmpty(),
			"Use a fresh empty scratch directory: "+root);

		final Class<?> productClass=Class.forName("jgi.RQCFilter3");
		require(productClass.desiredAssertionStatus(),
			"RQCFilter3EntropyForwardingTest requires -ea for RQCFilter3 fixPath assertions.");

		final Path data=root.resolve("RQCFilterData");
		createRqcFilterData(data);
		try{
			final RQCFilter3EntropyForwardingTest test=new RQCFilter3EntropyForwardingTest(
				root, data, productClass, "fixed".equals(phase));
			test.run();
			if(test.failures>0){
				throw new AssertionError("RQCFilter3 entropy forwarding failures="+
					test.failures+"; inspect "+root.resolve("observations.tsv"));
			}
			System.out.println("RQCFILTER3_ENTROPY_FORWARDING phase="+phase+
				" cases="+test.cases+" checks="+test.checks);
		}finally{
			resetEntropyDefaults();
		}
	}

	/** Binds the constructor, filter1, and the local entropy fields. */
	private RQCFilter3EntropyForwardingTest(final Path root_, final Path data_,
			final Class<?> productClass_, final boolean fixed_) throws Exception{
		root=root_;
		data=data_;
		productClass=productClass_;
		fixed=fixed_;
		constructor=productClass.getDeclaredConstructor(String[].class);
		constructor.setAccessible(true);
		filter1=productClass.getDeclaredMethod("filter1", String.class, String.class,
			String.class, String.class, String.class, String.class, String.class);
		filter1.setAccessible(true);
		minEntropy=field("minEntropy");
		entropyk=field("entropyk");
		entropywindow=field("entropywindow");
	}

	/** Runs the default control and the two-override regression case. */
	private void run() throws Exception{
		final StringBuilder out=new StringBuilder("case\tsharedSetK\tsharedK"+
			"\tsharedSetWindow\tsharedWindow\trqcMinEntropy\trqcEntropyK"+
			"\trqcEntropyWindow\tforwardedMinEntropy\tforwardedEntropyK"+
			"\tforwardedEntropyWindow\texpectedEntropyK"+
			"\texpectedEntropyWindow\tstdoutBytes\tstderrBytes\tpass\n");
		checkCase(out, "default_control", false);
		checkCase(out, "override_ignored", true);
		Files.write(root.resolve("observations.tsv"),
			out.toString().getBytes(StandardCharsets.UTF_8), StandardOpenOption.CREATE_NEW);
	}

	/** Observes one constructor and filter1 dry-run case without processing reads. */
	private void checkCase(final StringBuilder out, final String name,
			final boolean requestOverride) throws Exception{
		cases++;
		resetEntropyDefaults();
		final Path caseDir=root.resolve(name);
		Files.createDirectories(caseDir);
		final Path reproduce=caseDir.resolve("out").resolve("reproduce.sh");
		final ArrayList<String> args=new ArrayList<String>();
		Collections.addAll(args, "in=reads.fq", "out=out.fq",
			"path="+caseDir.resolve("out"), "rqcfilterdata="+data,
			"phixref=", "reproducename=reproduce.sh", "dryrun=t",
			"entropy=0.37");
		if(requestOverride){
			args.add("entropyk="+REQUESTED_K);
			args.add("entropywindow="+REQUESTED_WINDOW);
		}

		final ByteArrayOutputStream stdout=new ByteArrayOutputStream();
		final ByteArrayOutputStream stderr=new ByteArrayOutputStream();
		final PrintStream oldOut=System.out, oldErr=System.err;
		final Object product;
		try{
			System.setOut(new PrintStream(stdout, true, "UTF-8"));
			System.setErr(new PrintStream(stderr, true, "UTF-8"));
			product=constructor.newInstance((Object)args.toArray(new String[0]));
			filter1.invoke(product, "reads.fq", null, "out.fq", null, null, null, null);
		}catch(final InvocationTargetException e){
			final Throwable cause=e.getCause();
			if(cause instanceof RuntimeException){throw (RuntimeException)cause;}
			if(cause instanceof Error){throw (Error)cause;}
			throw e;
		}finally{
			System.setOut(oldOut);
			System.setErr(oldErr);
		}

		final Map<String, String> forwarded=readBbdukArgs(reproduce);
		final double observedMinEntropy=((Double)minEntropy.get(product)).doubleValue();
		final int observedK=((Integer)entropyk.get(product)).intValue();
		final int observedWindow=((Integer)entropywindow.get(product)).intValue();
		final int expectedK=(requestOverride && fixed ? REQUESTED_K : DEFAULT_RQC_K);
		final int expectedWindow=(requestOverride && fixed ? REQUESTED_WINDOW : DEFAULT_RQC_WINDOW);
		final boolean sharedMatches=(requestOverride ?
			(EntropyTracker.setDefaultK && EntropyTracker.defaultK==REQUESTED_K &&
				EntropyTracker.setDefaultWindow && EntropyTracker.defaultWindowBases==REQUESTED_WINDOW) :
			(!EntropyTracker.setDefaultK && EntropyTracker.defaultK==SHARED_DEFAULT_K &&
				!EntropyTracker.setDefaultWindow &&
				EntropyTracker.defaultWindowBases==SHARED_DEFAULT_WINDOW));
		final boolean pass=sharedMatches && observedMinEntropy==0.37d &&
			observedK==expectedK && observedWindow==expectedWindow &&
			"0.37".equals(forwarded.get("minentropy")) &&
			String.valueOf(expectedK).equals(forwarded.get("entropyk")) &&
			String.valueOf(expectedWindow).equals(forwarded.get("entropywindow"));
		checks+=7;
		if(!pass){failures++;}
		out.append(name).append('\t').append(EntropyTracker.setDefaultK).append('\t')
			.append(EntropyTracker.defaultK).append('\t')
			.append(EntropyTracker.setDefaultWindow).append('\t')
			.append(EntropyTracker.defaultWindowBases).append('\t')
			.append(observedMinEntropy).append('\t').append(observedK).append('\t')
			.append(observedWindow).append('\t').append(forwarded.get("minentropy"))
			.append('\t').append(forwarded.get("entropyk")).append('\t')
			.append(forwarded.get("entropywindow")).append('\t').append(expectedK)
			.append('\t').append(expectedWindow).append('\t').append(stdout.size())
			.append('\t').append(stderr.size()).append('\t').append(pass).append('\n');
	}

	/** Reads the single BBDukS command that filter1 appends to reproduce.sh. */
	private static Map<String, String> readBbdukArgs(final Path reproduce) throws Exception{
		String line=null;
		for(final String s : Files.readAllLines(reproduce, StandardCharsets.UTF_8)){
			if(s.startsWith("bbduk.sh ")){
				require(line==null, "Multiple bbduk.sh lines in "+reproduce);
				line=s;
			}
		}
		require(line!=null, "No bbduk.sh line in "+reproduce);
		final LinkedHashMap<String, String> map=new LinkedHashMap<String, String>();
		final String[] split=line.split(" ");
		for(int i=1; i<split.length; i++){
			final int equals=split[i].indexOf('=');
			if(equals>0){map.put(split[i].substring(0, equals), split[i].substring(equals+1));}
			else{map.put(split[i], "");}
		}
		return map;
	}

	/** Resets shared entropy defaults so cases do not inherit each other. */
	private static void resetEntropyDefaults(){
		EntropyTracker.defaultK=SHARED_DEFAULT_K;
		EntropyTracker.defaultWindowBases=SHARED_DEFAULT_WINDOW;
		EntropyTracker.setDefaultK=false;
		EntropyTracker.setDefaultWindow=false;
	}

	/** Fetches one private field by exact name. */
	private Field field(final String name) throws Exception{
		final Field field=productClass.getDeclaredField(name);
		field.setAccessible(true);
		return field;
	}

	/** Creates the files and directories RQCFilter3 validates in fixReferencePaths(). */
	private static void createRqcFilterData(final Path root) throws Exception{
		final String[] files={
			"short.fa.gz", "Illumina.artifacts.fa.gz", "polyA.fa.gz",
			"nextera_LMP_linker.fa.gz", "lambda.fa.gz", "lfpe.linker.fa.gz",
			"crelox.fa.gz", "pJET1.2.fa.gz", "riboKmers20fused.fa.gz",
			"adapters2.fa.gz", "truseq_rna.fa.gz", "mtst.fa.gz",
			"kapatags.L40.fa.gz", "plastid.fa.gz", "mitochondrion.fa.gz",
			"chloro_mito.fa.gz", "chloro_mito_ribo.fa.gz",
			"mito_ribo.fa.gz", "chloro_ribo.fa.gz", "SSU_LSU_sorted.fa.gz",
			"commonMicrobes/fusedERPBBmasked2.fa.gz",
			"otherMicrobes/fusedEmasked.fa.gz", "tree.taxtree.gz"
		};
		final String[] dirs={
			"human_genome", "cat_genome", "dog_genome", "mouse_genome",
			"mousecatdoghuman", "commonMicrobes", "otherMicrobes"
		};
		for(final String dir : dirs){Files.createDirectories(root.resolve(dir));}
		for(final String file : files){
			final Path path=root.resolve(file);
			Files.createDirectories(path.getParent());
			Files.write(path, Arrays.asList(">fixture", "A"),
				StandardOpenOption.CREATE_NEW);
		}
	}

	/** Lists direct children only so the caller can require a fresh directory. */
	private static List<String> names(final Path dir) throws Exception{
		final ArrayList<String> names=new ArrayList<String>();
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir)){
			for(final Path path : stream){names.add(path.getFileName().toString());}
		}
		Collections.sort(names);
		return names;
	}

	/** Fixture misuse and regressions should fail loudly even if -ea is absent. */
	private static void require(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	private static final int SHARED_DEFAULT_K=5;
	private static final int SHARED_DEFAULT_WINDOW=50;
	private static final int DEFAULT_RQC_K=2;
	private static final int DEFAULT_RQC_WINDOW=40;
	private static final int REQUESTED_K=7;
	private static final int REQUESTED_WINDOW=80;

	private final Path root, data;
	private final Class<?> productClass;
	private final boolean fixed;
	private final Constructor<?> constructor;
	private final Method filter1;
	private final Field minEntropy, entropyk, entropywindow;
	private int cases, checks, failures;
}
