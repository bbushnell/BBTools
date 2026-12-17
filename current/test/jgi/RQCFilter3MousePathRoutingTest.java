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
import java.util.List;
import java.util.Locale;

/**
 * Constructor-only routing fixture for RQCFilter3 vertebrate path arguments.
 * Never invokes main, process, mapping, or reference loading; all constructor
 * side effects are confined to a fresh scratch working directory.
 * @author Jean
 */
public final class RQCFilter3MousePathRoutingTest{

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
			"Run from dir so any accidental constructor output stays under scratch.");
		require(Files.isDirectory(root) && names(root).isEmpty(),
			"Use a fresh empty scratch directory: "+root);

		final Class<?> productClass=Class.forName("jgi.RQCFilter3");
		require(productClass.desiredAssertionStatus(),
			"RQCFilter3MousePathRoutingTest requires -ea for RQCFilter3 fixPath assertions.");

		final Path data=root.resolve("RQCFilterData");
		createRqcFilterData(data);
		final RQCFilter3MousePathRoutingTest test=new RQCFilter3MousePathRoutingTest(
			root, data, productClass, "fixed".equals(phase));
		test.run();
		if(test.failures>0){
			throw new AssertionError("RQCFilter3 mousepath routing failures="+
				test.failures+"; inspect "+root.resolve("observations.tsv"));
		}
		System.out.println("RQC_FILTER3_MOUSEPATH_ROUTING phase="+phase+
			" cases="+test.cases+" checks="+test.checks);
	}

	/** Binds the package-private constructor and the routed path state. */
	private RQCFilter3MousePathRoutingTest(final Path root_, final Path data_,
			final Class<?> productClass_, final boolean fixed_) throws Exception{
		root=root_;
		data=data_;
		productClass=productClass_;
		fixed=fixed_;
		constructor=productClass.getDeclaredConstructor(String[].class);
		constructor.setAccessible(true);
		dogPath=field("dogPath");
		mousePath=field("mousePath");
		mappingRefs=field("mappingRefs");
	}

	/** Runs both option orders plus the dog-only control against literal oracles. */
	private void run() throws Exception{
		final StringBuilder out=new StringBuilder(
			"case\tdogPath\tmousePath\tmappingRefs\texpectedDogPath"+
			"\texpectedMousePath\texpectedMappingRefs\tstdoutBytes\tstderrBytes\tpass\n");
		checkCase(out, "dog_then_mouse", true, true);
		checkCase(out, "mouse_then_dog", false, true);
		checkCase(out, "dog_only", true, false);
		Files.write(root.resolve("observations.tsv"),
			out.toString().getBytes(StandardCharsets.UTF_8), StandardOpenOption.CREATE_NEW);
	}

	/** Observes one constructor case without calling process().
	 * @param out Destination table for retained case observations
	 * @param name Case name and subdirectory
	 * @param dogFirst True when dogpath precedes mousepath
	 * @param includeMouse True to include removemouse and mousepath
	 */
	private void checkCase(final StringBuilder out, final String name,
			final boolean dogFirst, final boolean includeMouse) throws Exception{
		cases++;
		final Path caseDir=root.resolve(name);
		final Path dog=caseDir.resolve("dog");
		final Path mouse=caseDir.resolve("mouse");
		Files.createDirectories(dog);
		Files.createDirectories(mouse);
		final List<String> args=new ArrayList<String>();
		Collections.addAll(args, "in=reads.fq", "out=out.fq",
			"path="+caseDir.resolve("out"), "rqcfilterdata="+data,
			"phixref=", "reproducename=null", "removedog=t");
		if(dogFirst){addDogMouse(args, dog, mouse, includeMouse);}
		else{addMouseDog(args, dog, mouse, includeMouse);}
		final String[] passed=args.toArray(new String[0]);

		final List<String> before=names(caseDir);
		final ByteArrayOutputStream stdout=new ByteArrayOutputStream();
		final ByteArrayOutputStream stderr=new ByteArrayOutputStream();
		final PrintStream oldOut=System.out, oldErr=System.err;
		final Object product;
		try{
			System.setOut(new PrintStream(stdout, true, "UTF-8"));
			System.setErr(new PrintStream(stderr, true, "UTF-8"));
			product=constructor.newInstance((Object)passed);
		}catch(final InvocationTargetException e){
			final Throwable cause=e.getCause();
			if(cause instanceof RuntimeException){throw (RuntimeException)cause;}
			if(cause instanceof Error){throw (Error)cause;}
			throw e;
		}finally{
			System.setOut(oldOut);
			System.setErr(oldErr);
		}
		final List<String> after=names(caseDir);

		final String observedDog=(String)dogPath.get(product);
		final String observedMouse=(String)mousePath.get(product);
		final String observedRefs=String.valueOf(mappingRefs.get(product));
		final String expectedDog=expectedDogPath(dog, mouse, dogFirst, includeMouse);
		final String expectedMouse=expectedMousePath(mouse, includeMouse);
		final String expectedRefs=expectedMappingRefs(dog, mouse, dogFirst, includeMouse);
		final boolean pass=expectedDog.equals(observedDog) &&
			expectedMouse.equals(observedMouse) && expectedRefs.equals(observedRefs) &&
			before.equals(after);
		checks+=4;
		if(!pass){failures++;}
		Files.write(caseDir.resolve("constructor.stdout"), stdout.toByteArray(),
			StandardOpenOption.CREATE_NEW);
		Files.write(caseDir.resolve("constructor.stderr"), stderr.toByteArray(),
			StandardOpenOption.CREATE_NEW);
		out.append(name).append('\t').append(observedDog).append('\t').
			append(observedMouse).append('\t').append(observedRefs).append('\t').
			append(expectedDog).append('\t').append(expectedMouse).append('\t').
			append(expectedRefs).append('\t').append(stdout.size()).append('\t').
			append(stderr.size()).append('\t').append(pass).append('\n');
		require(before.equals(after),
			"RQCFilter3 constructor changed files in "+caseDir+": before="+
			before+" after="+after);
	}

	/** Adds the order that exposed mousepath overwriting dogPath in the baseline (RQCFilter3 lines 401-402 at 15b864771). */
	private static void addDogMouse(final List<String> args, final Path dog,
			final Path mouse, final boolean includeMouse){
		args.add("dogpath="+dog);
		if(includeMouse){
			args.add("removemouse=t");
			args.add("mousepath="+mouse);
		}
	}

	/** Adds the reverse order, which preserved the dog path but left the mouse path at its default in the baseline. */
	private static void addMouseDog(final List<String> args, final Path dog,
			final Path mouse, final boolean includeMouse){
		if(includeMouse){
			args.add("removemouse=t");
			args.add("mousepath="+mouse);
		}
		args.add("dogpath="+dog);
	}

	/** Returns the literal dogPath oracle for the baseline or fixed parser. */
	private String expectedDogPath(final Path dog, final Path mouse,
			final boolean dogFirst, final boolean includeMouse){
		return (!fixed && includeMouse && dogFirst ? mouse : dog).toString();
	}

	/** Returns the literal mousePath oracle for the baseline or fixed parser. */
	private String expectedMousePath(final Path mouse, final boolean includeMouse){
		return fixed && includeMouse ? mouse.toString() : data+"/mouse_genome/";
	}

	/** Returns the individual mappingRefs list that drives decontamByMapping. */
	private String expectedMappingRefs(final Path dog, final Path mouse,
			final boolean dogFirst, final boolean includeMouse){
		final String dogPath=expectedDogPath(dog, mouse, dogFirst, includeMouse);
		final String mousePath=expectedMousePath(mouse, includeMouse);
		return includeMouse ? "[path="+dogPath+", path="+mousePath+"]" :
			"[path="+dogPath+"]";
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

	/** Lists direct children only so constructor-only cases stay side-effect-free. */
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

	private final Path root, data;
	private final Class<?> productClass;
	private final boolean fixed;
	private final Constructor<?> constructor;
	private final Field dogPath, mousePath, mappingRefs;
	private int cases, checks, failures;
}
