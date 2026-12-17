package test.jgi;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.lang.reflect.Constructor;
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
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/**
 * Dry-run fixture for planned khist/peaks entries versus emitted commands.
 * It keeps insert-size histogram generation disabled in ordinary and Nextera modes.
 * @author Jean
 */
public final class RQCFilter3KhistFileListTest{

	/** Runs in a fresh empty dir that is also the JVM cwd. */
	public static void main(final String[] args) throws Exception{
		String directory=null;
		boolean fixed=false;
		for(final String arg : args){
			final int equals=arg.indexOf('=');
			require(equals>0, "Expected fixture flag=value: "+arg);
			final String key=arg.substring(0, equals).toLowerCase(Locale.ROOT);
			final String value=arg.substring(equals+1);
			if(key.equals("dir")){directory=value;}
			else if(key.equals("phase")){fixed=parsePhase(value);}
			else{throw new IllegalArgumentException("Unknown fixture option: "+arg);}
		}
		require(directory!=null, "Set dir to a fresh scratch working directory.");
		final Path root=Paths.get(directory).toAbsolutePath().normalize();
		require(root.equals(Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize()),
			"Run from dir so dry-run output stays under scratch.");
		require(Files.isDirectory(root) && names(root).isEmpty(),
			"Use a fresh empty scratch directory: "+root);

		final Class<?> productClass=Class.forName("jgi.RQCFilter3");
		require(productClass.desiredAssertionStatus(),
			"RQCFilter3KhistFileListTest requires -ea for RQCFilter3 fixPath assertions.");

		final Path data=root.resolve("RQCFilterData");
		createRqcFilterData(data);
		final RQCFilter3KhistFileListTest test=
			new RQCFilter3KhistFileListTest(root, data, productClass, fixed);
		test.run();
		if(test.failures>0){
			throw new AssertionError("RQCFilter3 khist file-list failures="+
				test.failures+"; inspect "+root.resolve("observations.tsv"));
		}
		System.out.println("RQCFILTER3_KHIST_FILELIST cases="+test.cases+
			" checks="+test.checks);
	}

	/** Binds the package-private constructor and public process method. */
	private RQCFilter3KhistFileListTest(final Path root_, final Path data_,
			final Class<?> productClass_, final boolean fixed_) throws Exception{
		root=root_;
		data=data_;
		fixed=fixed_;
		constructor=productClass_.getDeclaredConstructor(String[].class);
		constructor.setAccessible(true);
		process=productClass_.getDeclaredMethod("process");
		process.setAccessible(true);
	}

	/** Runs ordinary and Nextera modes against the selected baseline or fixed expectations. */
	private void run() throws Exception{
		final StringBuilder out=new StringBuilder("case\tnextera\tlistKhist"+
			"\tlistPeaks\tloglogCommands\tcommandKhist\tcommandPeaks"+
			"\tsplitNexteraCommands\tbbmergeCommands\texpectedListKhist"+
			"\texpectedListPeaks\texpectedLoglogCommands\texpectedCommandKhist"+
			"\texpectedCommandPeaks\texpectedSplitNexteraCommands"+
			"\texpectedBbmergeCommands\tstdoutBytes\tstderrBytes\tpass\n");
		checkCase(out, "ordinary", false);
		checkCase(out, "nextera_lmp", true);
		Files.write(root.resolve("observations.tsv"),
			out.toString().getBytes(StandardCharsets.UTF_8), StandardOpenOption.CREATE_NEW);
	}

	/** Observes one dry-run process() case. */
	private void checkCase(final StringBuilder out, final String name,
			final boolean nextera) throws Exception{
		cases++;
		final Path caseDir=root.resolve(name);
		final Path outDir=caseDir.resolve("out");
		Files.createDirectories(caseDir);
		final ArrayList<String> args=new ArrayList<String>();
		args.add("in=reads.fq");
		args.add("out=filtered.fq");
		args.add("path="+outDir);
		args.add("rqcfilterdata="+data);
		args.add("dryrun=t");
		args.add("reproducename=reproduce.sh");
		args.add("filelist=files.txt");
		args.add("log=null");
		args.add("donefile=null");
		args.add("stats=null");
		args.add("stats2=null");
		args.add("refstats=null");
		args.add("merge=f");
		args.add("khist=t");
		args.add("kapa=f");
		args.add("clump=f");
		args.add("fbt=f");
		args.add("sketch=f");
		args.add("discoveradapters=f");
		args.add("trimfragadapter=f");
		args.add("trimrnaadapter=f");
		args.add("polyfilter=null");
		args.add("skipfilter=t");
		args.add("nextera="+nextera);

		final ByteArrayOutputStream stdout=new ByteArrayOutputStream();
		final ByteArrayOutputStream stderr=new ByteArrayOutputStream();
		final PrintStream oldOut=System.out, oldErr=System.err;
		try{
			System.setOut(new PrintStream(stdout, true, "UTF-8"));
			System.setErr(new PrintStream(stderr, true, "UTF-8"));
			final Object product=constructor.newInstance((Object)args.toArray(new String[0]));
			process.invoke(product);
		}catch(final InvocationTargetException e){
			final Throwable cause=e.getCause();
			if(cause instanceof RuntimeException){throw (RuntimeException)cause;}
			if(cause instanceof Error){throw (Error)cause;}
			throw e;
		}finally{
			System.setOut(oldOut);
			System.setErr(oldErr);
		}

		final Map<String, String> listed=readKeyValues(outDir.resolve("files.txt"));
		final List<Map<String, String> > loglog=readCommands(outDir.resolve("reproduce.sh"), "loglog.sh ");
		final int splitNexteraCommands=countCommands(outDir.resolve("reproduce.sh"),
			"splitnextera.sh ");
		final int bbmergeCommands=countCommands(outDir.resolve("reproduce.sh"),
			"bbmerge.sh ");
		final boolean listKhist="khist.txt".equals(listed.get("khist"));
		final boolean listPeaks="peaks.txt".equals(listed.get("peaks"));
		final boolean commandKhist=containsArg(loglog, "khist", outDir.resolve("khist.txt"));
		final boolean commandPeaks=containsArg(loglog, "peaks", outDir.resolve("peaks.txt"));
		final int expectedLoglogCommands=(nextera ? 0 : 1);
		final boolean expectedCommandKhist=!nextera;
		final boolean expectedCommandPeaks=!nextera;
		final int expectedSplitNexteraCommands=(nextera ? 1 : 0);
		final boolean expectListKhist=!nextera || !fixed;
		final boolean expectListPeaks=!nextera || !fixed;
		final boolean pass=listKhist==expectListKhist && listPeaks==expectListPeaks &&
			loglog.size()==expectedLoglogCommands &&
			commandKhist==expectedCommandKhist &&
			commandPeaks==expectedCommandPeaks &&
			splitNexteraCommands==expectedSplitNexteraCommands &&
			bbmergeCommands==0;
		checks+=7;
		if(!pass){failures++;}

		out.append(name).append('\t').append(nextera).append('\t')
			.append(listKhist).append('\t').append(listPeaks).append('\t')
			.append(loglog.size()).append('\t').append(commandKhist).append('\t')
			.append(commandPeaks).append('\t').append(splitNexteraCommands).append('\t')
			.append(bbmergeCommands).append('\t').append(expectListKhist).append('\t')
			.append(expectListPeaks).append('\t').append(expectedLoglogCommands).append('\t')
			.append(expectedCommandKhist).append('\t').append(expectedCommandPeaks)
			.append('\t').append(expectedSplitNexteraCommands).append('\t')
			.append(0).append('\t').append(stdout.size()).append('\t')
			.append(stderr.size()).append('\t').append(pass).append('\n');
	}

	/** Parses the expected oracle phase. */
	private static boolean parsePhase(final String value){
		if("fixed".equalsIgnoreCase(value)){return true;}
		if("baseline".equalsIgnoreCase(value)){return false;}
		throw new IllegalArgumentException("phase must be baseline or fixed: "+value);
	}

	/** Reads newline-delimited key=value rows. */
	private static Map<String, String> readKeyValues(final Path path) throws Exception{
		final LinkedHashMap<String, String> map=new LinkedHashMap<String, String>();
		for(final String line : Files.readAllLines(path, StandardCharsets.UTF_8)){
			final int equals=line.indexOf('=');
			if(equals>0){map.put(line.substring(0, equals), line.substring(equals+1));}
		}
		return map;
	}

	/** Reads dry-run commands with a specific script prefix from reproduce.sh. */
	private static List<Map<String, String> > readCommands(final Path reproduce,
			final String prefix) throws Exception{
		final ArrayList<Map<String, String> > list=new ArrayList<Map<String, String> >();
		for(final String line : Files.readAllLines(reproduce, StandardCharsets.UTF_8)){
			if(line.startsWith(prefix)){list.add(readCommand(line));}
		}
		return list;
	}

	/** Counts dry-run commands with a specific script prefix from reproduce.sh. */
	private static int countCommands(final Path reproduce, final String prefix) throws Exception{
		int count=0;
		for(final String line : Files.readAllLines(reproduce, StandardCharsets.UTF_8)){
			if(line.startsWith(prefix)){count++;}
		}
		return count;
	}

	/** Splits one simple dry-run command into arguments. */
	private static Map<String, String> readCommand(final String line){
		final LinkedHashMap<String, String> map=new LinkedHashMap<String, String>();
		final String[] split=line.split(" ");
		for(int i=1; i<split.length; i++){
			final int equals=split[i].indexOf('=');
			if(equals>0){map.put(split[i].substring(0, equals), split[i].substring(equals+1));}
			else{map.put(split[i], "");}
		}
		return map;
	}

	/** Returns true if any emitted command contains a key pointing at path. */
	private static boolean containsArg(final List<Map<String, String> > commands,
			final String key, final Path path){
		for(final Map<String, String> command : commands){
			if(path.toString().equals(command.get(key))){return true;}
		}
		return false;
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
		return names;
	}

	/** Throws AssertionError when condition is false. */
	private static void require(final boolean condition, final String message){
		if(!condition){throw new AssertionError(message);}
	}

	private final Path root;
	private final Path data;
	private final Constructor<?> constructor;
	private final Method process;
	private final boolean fixed;

	private int cases;
	private int checks;
	private int failures;
}
