package test.jgi;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.PrintStream;
import java.lang.reflect.Constructor;
import java.lang.reflect.Field;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.io.InputStream;
import java.util.zip.GZIPInputStream;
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

import clump.KmerSort;

/**
 * Fixture for primary output path selection when a counted tile step is skipped.
 * @author Jean
 */
public final class RQCFilter3PrimaryOutputPathTest{

	/** Runs in a fresh empty dir that is also the JVM cwd. */
	public static void main(final String[] args) throws Exception{
		String directory=null;
		for(final String arg : args){
			final int equals=arg.indexOf('=');
			require(equals>0, "Expected fixture flag=value: "+arg);
			final String key=arg.substring(0, equals).toLowerCase(Locale.ROOT);
			final String value=arg.substring(equals+1);
			if(key.equals("dir")){directory=value;}
			else{throw new IllegalArgumentException("Unknown fixture option: "+arg);}
		}
		require(directory!=null, "Set dir to a fresh scratch working directory.");
		final Path root=Paths.get(directory).toAbsolutePath().normalize();
		require(root.equals(Paths.get(System.getProperty("user.dir")).toAbsolutePath().normalize()),
			"Run from dir so RQCFilter3 output stays under scratch.");
		require(Files.isDirectory(root) && names(root).isEmpty(),
			"Use a fresh empty scratch directory: "+root);

		final Class<?> productClass=Class.forName("jgi.RQCFilter3");
		require(productClass.desiredAssertionStatus(),
			"RQCFilter3PrimaryOutputPathTest requires -ea for RQCFilter3 fixPath assertions.");

		final Path data=root.resolve("RQCFilterData");
		createRqcFilterData(data);
		final RQCFilter3PrimaryOutputPathTest test=
			new RQCFilter3PrimaryOutputPathTest(root, data, productClass);
		test.run();
		if(test.failures>0){
			throw new AssertionError("RQCFilter3 primary output path failures="+
				test.failures+"; inspect "+root.resolve("observations.tsv"));
		}
		System.out.println("RQCFILTER3_PRIMARY_OUTPUT_PATH cases="+test.cases+
			" checks="+test.checks);
	}

	/** Binds the package-private constructor and public process method. */
	private RQCFilter3PrimaryOutputPathTest(final Path root_, final Path data_,
			final Class<?> productClass_) throws Exception{
		root=root_;
		data=data_;
		constructor=productClass_.getDeclaredConstructor(String[].class);
		constructor.setAccessible(true);
		process=productClass_.getDeclaredMethod("process");
		process.setAccessible(true);
		finalizeIntermediate=productClass_.getDeclaredMethod("finalizeIntermediate",
			String.class, String[].class);
		finalizeIntermediate.setAccessible(true);
		outDirField=productClass_.getDeclaredField("outDir");
		outDirField.setAccessible(true);
		tmpDirField=productClass_.getDeclaredField("tmpDir");
		tmpDirField.setAccessible(true);
		overwriteField=productClass_.getDeclaredField("overwrite");
		overwriteField.setAccessible(true);
		deleteTempField=productClass_.getDeclaredField("deleteTemp");
		deleteTempField.setAccessible(true);
		reproduceNameField=productClass_.getDeclaredField("reproduceName");
		reproduceNameField.setAccessible(true);
	}

	/** Runs matched skipped-tile, tile-disabled, paired, and later-stage cases. */
	private void run() throws Exception{
		final StringBuilder out=new StringBuilder("case\tpaired\ttileEnabled\tadapterTrim"+
			"\tcompressed\tinterleaved\ttmpDir\tnested\tdeleteTemp\tblockedMate2"+
			"\tfinal1\tfinal2\ttemp1\ttemp2"+
			"\tinputMatchesFinal\tinputMatchesTemp\tclumpCommands\tfilterByTileCommands"+
			"\tadapterCommands\trmCommands\tmvCommands\tcpCommands"+
			"\tclumpOut1Temp\tclumpOut2Temp\tadapterIn1Temp\tadapterOut1Final"+
			"\tstdoutBytes\tstderrBytes\tpass\n");
		checkCase(out, "single_tile_skipped",
			false, true, false, false, false, false, false, true, false);
		checkCase(out, "single_tile_disabled",
			false, false, false, false, false, false, false, true, false);
		checkCase(out, "paired_tile_skipped",
			true, true, false, false, false, false, false, true, false);
		checkCase(out, "single_tile_later_adapter",
			false, true, true, false, false, false, false, true, false);
		checkCase(out, "paired_interleaved_gz_tile_skipped",
			true, true, false, true, true, true, false, true, false);
		checkCase(out, "paired_nested_tile_skipped",
			true, true, false, false, false, false, true, true, false);
		checkCase(out, "paired_delete_temp_false",
			true, true, false, false, false, false, false, false, false);
		checkCase(out, "paired_overwrite_mate2_false",
			true, true, false, false, false, false, false, true, true);
		Files.write(root.resolve("observations.tsv"),
			out.toString().getBytes(StandardCharsets.UTF_8), StandardOpenOption.CREATE_NEW);
		checkLateDestinationAfterPreflight();
	}

	/** Ensures overwrite=false does not replace a final path created after preflight. */
	private void checkLateDestinationAfterPreflight() throws Exception{
		cases++;
		final Path caseDir=root.resolve("late_destination_after_preflight");
		final Path outDir=caseDir.resolve("out");
		Files.createDirectories(outDir);
		writeReads(caseDir, false);
		final byte[] mate1="one\n".getBytes(StandardCharsets.UTF_8);
		final byte[] mate2="two\n".getBytes(StandardCharsets.UTF_8);
		final Path source1=outDir.resolve("TEMP_DIRECT_one.fq");
		final Path source2=outDir.resolve("TEMP_DIRECT_two.fq");
		final Path final1=outDir.resolve("one.fq");
		final Path final2=outDir.resolve("two.fq");
		Files.write(source1, mate1, StandardOpenOption.CREATE_NEW);
		Files.write(source2, mate2, StandardOpenOption.CREATE_NEW);
		Files.createSymbolicLink(final2, Paths.get("one.fq"));

		final ArrayList<String> args=new ArrayList<String>();
		args.add("in1="+caseDir.resolve("reads.fq"));
		args.add("out=ignored.fq");
		args.add("path="+outDir);
		args.add("usetmpdir=f");
		args.add("rqcfilterdata="+data);
		args.add("dryrun=f");
		args.add("filelist=null");
		args.add("log=null");
		args.add("donefile=null");
		args.add("stats=null");
		args.add("stats2=null");
		args.add("refstats=null");
		args.add("merge=f");
		args.add("khist=f");
		args.add("kapa=f");
		args.add("clump=t");
		args.add("recalibrate=f");
		args.add("sketch=f");
		args.add("discoveradapters=f");
		args.add("trimfragadapter=f");
		args.add("trimrnaadapter=f");
		args.add("polyfilter=null");
		args.add("skipfilter=t");
		args.add("minlength=1");
		args.add("fbt=t");
		args.add("fbtout=tile.fq.gz");
		args.add("ow=f");

		final Object product=constructor.newInstance((Object)args.toArray(new String[0]));
		outDirField.set(product, outDir.toString()+File.separator);
		tmpDirField.set(product, null);
		overwriteField.setBoolean(product, false);
		deleteTempField.setBoolean(product, true);
		reproduceNameField.set(product, null);
		Throwable failure=null;
		try{
			finalizeIntermediate.invoke(product, "TEMP_DIRECT_",
				new String[] {"one.fq", "two.fq"});
		}catch(final InvocationTargetException e){
			failure=e.getCause();
		}

		final boolean pass=failure instanceof RuntimeException &&
			failure.getCause() instanceof java.nio.file.FileAlreadyExistsException &&
			Files.exists(source1) && Files.exists(source2) &&
			Arrays.equals(mate1, Files.readAllBytes(final1)) &&
			Arrays.equals(mate1, Files.readAllBytes(final2));
		checks+=5;
		if(!pass){failures++;}
		final StringBuilder out=new StringBuilder("case\tlateFinal\tmate1Temp\tmate2Temp"+
			"\tfinalContents\tfailure\tpass\n");
		out.append("late_destination_after_preflight\t")
			.append(Files.exists(final1)).append('\t').append(Files.exists(source1))
			.append('\t').append(Files.exists(source2)).append('\t')
			.append(new String(Files.readAllBytes(final1), StandardCharsets.UTF_8).trim())
			.append('\t').append(failure==null ? "" : failure.getClass().getName())
			.append('\t').append(pass).append('\n');
		Files.write(root.resolve("late_destination.tsv"),
			out.toString().getBytes(StandardCharsets.UTF_8), StandardOpenOption.CREATE_NEW);
	}

	/** Observes one real process() case. */
	private void checkCase(final StringBuilder out, final String name, final boolean paired,
			final boolean tileEnabled, final boolean adapterTrim, final boolean compressed,
			final boolean interleaved, final boolean useTmpDir, final boolean nested,
			final boolean deleteTemp, final boolean blockedMate2) throws Exception{
		cases++;
		KmerSort.lastReadsOut=-1;

		final Path caseDir=root.resolve(name);
		final Path outDir=caseDir.resolve("out");
		Files.createDirectories(caseDir);
		if(useTmpDir){Files.createDirectories(caseDir.resolve("tmp"));}
		writeReads(caseDir, paired);
		final String suffix=".fq"+(compressed ? ".gz" : "");
		final String out1Name=(nested ? "nested/filtered" : "filtered")+suffix;
		final String out2Name=(nested ? "nested/mate/filtered_2" : "filtered_2")+suffix;
		final byte[] blocker="mate2-blocker\n".getBytes(StandardCharsets.UTF_8);
		if(blockedMate2){
			final Path mate2=outDir.resolve(out2Name);
			Files.createDirectories(mate2.getParent());
			Files.write(mate2, blocker, StandardOpenOption.CREATE_NEW);
		}

		final ArrayList<String> args=new ArrayList<String>();
		args.add("in1="+caseDir.resolve(paired ? "reads_1.fq" : "reads.fq"));
		if(paired){args.add("in2="+caseDir.resolve("reads_2.fq"));}
		args.add("out="+out1Name);
		if(paired && !interleaved){args.add("out2="+out2Name);}
		args.add("path="+outDir);
		if(useTmpDir){args.add("tmpdir="+caseDir.resolve("tmp"));}
		else{args.add("usetmpdir=f");}
		args.add("rqcfilterdata="+data);
		args.add("dryrun=f");
		args.add("reproducename=reproduce.sh");
		args.add("filelist=files.txt");
		args.add("log=null");
		args.add("donefile=null");
		args.add("stats=null");
		args.add("stats2=null");
		args.add("refstats=null");
		args.add("merge=f");
		args.add("khist=f");
		args.add("kapa=f");
		args.add("clump=t");
		args.add("recalibrate=f");
		args.add("sketch=f");
		args.add("discoveradapters=f");
		args.add("trimfragadapter="+adapterTrim);
		args.add("trimrnaadapter=f");
		args.add("polyfilter=null");
		args.add("skipfilter=t");
		args.add("minlength=1");
		args.add("fbt="+tileEnabled);
		args.add("fbtout=tile.fq.gz");
		args.add("deleteTemp="+deleteTemp);
		if(blockedMate2){args.add("ow=f");}

		final ByteArrayOutputStream stdout=new ByteArrayOutputStream();
		final ByteArrayOutputStream stderr=new ByteArrayOutputStream();
		final PrintStream oldOut=System.out, oldErr=System.err;
		Throwable failure=null;
		try{
			System.setOut(new PrintStream(stdout, true, "UTF-8"));
			System.setErr(new PrintStream(stderr, true, "UTF-8"));
			final Object product=constructor.newInstance((Object)args.toArray(new String[0]));
			process.invoke(product);
		}catch(final InvocationTargetException e){
			final Throwable cause=e.getCause();
			if(blockedMate2){failure=cause;}
			else
			if(cause instanceof RuntimeException){throw (RuntimeException)cause;}
			else
			if(cause instanceof Error){throw (Error)cause;}
			else
			throw e;
		}finally{
			System.setOut(oldOut);
			System.setErr(oldErr);
		}

		final Map<String, String> listed=readKeyValues(outDir.resolve("files.txt"));
		final List<Map<String, String> > clump=readCommands(outDir.resolve("reproduce.sh"),
			"clumpify.sh ");
		final List<Map<String, String> > tile=readCommands(outDir.resolve("reproduce.sh"),
			"filterbytile.sh ");
		final List<Map<String, String> > adapter=readCommands(outDir.resolve("reproduce.sh"),
			"bbduk.sh ");
		final int rmCommands=countCommands(outDir.resolve("reproduce.sh"), "rm ");
		final int mvCommands=countCommands(outDir.resolve("reproduce.sh"), "mv ");
		final int cpCommands=countCommands(outDir.resolve("reproduce.sh"), "cp ");

		final Path final1Actual=outDir.resolve(out1Name);
		final Path final2=outDir.resolve(out2Name);
		final Path tempRoot=useTmpDir ? caseDir.resolve("tmp") : outDir;
		final Path temp1=findTemp(tempRoot, Paths.get(out1Name).getFileName().toString());
		final Path temp2=findTemp(tempRoot, Paths.get(out2Name).getFileName().toString());
		final boolean final1Exists=Files.exists(final1Actual);
		final boolean final2Exists=Files.exists(final2);
		final boolean temp1Exists=temp1!=null;
		final boolean temp2Exists=temp2!=null;
		final boolean inputMatchesFinal=recordsMatch(caseDir.resolve(paired ? "reads_1.fq" :
			"reads.fq"), paired ? caseDir.resolve("reads_2.fq") : null,
			final1Actual, interleaved) &&
			(!paired || interleaved || recordsMatch(caseDir.resolve("reads_2.fq"), null, final2, false));
		final boolean inputMatchesTemp=recordsMatch(caseDir.resolve(paired ? "reads_1.fq" :
			"reads.fq"), paired ? caseDir.resolve("reads_2.fq") : null,
			temp1, interleaved) &&
			(!paired || interleaved || recordsMatch(caseDir.resolve("reads_2.fq"), null, temp2, false));
		final String clumpOut1=clump.isEmpty() ? "" : clump.get(0).get("out1");
		final String clumpOut2=clump.isEmpty() ? "" : clump.get(0).get("out2");
		final String adapterIn1=adapter.isEmpty() ? "" : adapter.get(0).get("in1");
		final String adapterOut1=adapter.isEmpty() ? "" : adapter.get(0).get("out1");
		final boolean clumpOut1Temp=clumpOut1!=null && clumpOut1.contains("TEMP_CLUMP_");
		final boolean clumpOut2Temp=clumpOut2!=null && clumpOut2.contains("TEMP_CLUMP_");
		final boolean adapterIn1Temp=adapterIn1!=null && adapterIn1.contains("TEMP_CLUMP_");
		final boolean adapterOut1Final=final1Actual.toString().equals(adapterOut1);
		final boolean blockerPreserved=blockedMate2 &&
			Arrays.equals(blocker, Files.readAllBytes(final2));

		final boolean expectFailure=blockedMate2;
		final boolean expectFinal=!blockedMate2;
		final boolean expectTemp=blockedMate2 || (tileEnabled && !adapterTrim && !deleteTemp);
		final int expectedAdapter=adapterTrim ? 1 : 0;
		final int expectedRm=adapterTrim ? (paired ? 2 : 1) : 0;
		final int expectedFinalize=tileEnabled && !adapterTrim && !blockedMate2 ?
			(paired && !interleaved ? 2 : 1) : 0;
		final int expectedMv=deleteTemp ? expectedFinalize : 0;
		final int expectedCp=deleteTemp ? 0 : expectedFinalize;
		final boolean contentsOk=adapterTrim ? final1Exists :
			(expectFinal ? inputMatchesFinal : inputMatchesTemp);
		final boolean pass=out1Name.equals(listed.get("filtered_fastq")) &&
			(!paired || interleaved || out2Name.equals(listed.get("filtered_fastq_2"))) &&
			clump.size()==1 && tile.isEmpty() && adapter.size()==expectedAdapter &&
			rmCommands==expectedRm && mvCommands==expectedMv && cpCommands==expectedCp &&
			final1Exists==expectFinal &&
			final2Exists==(paired && !interleaved && (expectFinal || blockedMate2)) && temp1Exists==expectTemp &&
			temp2Exists==(paired && !interleaved && expectTemp) && contentsOk &&
			(failure!=null)==expectFailure && (!blockedMate2 || blockerPreserved) &&
			clumpOut1Temp==tileEnabled && clumpOut2Temp==(paired && !interleaved && tileEnabled) &&
			(!adapterTrim || (adapterIn1Temp && adapterOut1Final));
		checks+=14;
		if(!pass){failures++;}

		out.append(name).append('\t').append(paired).append('\t').append(tileEnabled)
			.append('\t').append(adapterTrim).append('\t').append(compressed).append('\t')
			.append(interleaved).append('\t').append(useTmpDir).append('\t')
			.append(nested).append('\t').append(deleteTemp).append('\t')
			.append(blockedMate2).append('\t')
			.append(final1Exists).append('\t').append(final2Exists).append('\t')
			.append(temp1Exists).append('\t').append(temp2Exists).append('\t')
			.append(inputMatchesFinal).append('\t')
			.append(inputMatchesTemp).append('\t').append(clump.size()).append('\t')
			.append(tile.size()).append('\t').append(adapter.size()).append('\t')
			.append(rmCommands).append('\t').append(mvCommands).append('\t')
			.append(cpCommands).append('\t').append(clumpOut1Temp).append('\t')
			.append(clumpOut2Temp).append('\t').append(adapterIn1Temp).append('\t')
			.append(adapterOut1Final).append('\t').append(stdout.size()).append('\t')
			.append(stderr.size()).append('\t').append(pass).append('\n');
	}

	/** Writes one or two FASTQ files with two records each. */
	private static void writeReads(final Path dir, final boolean paired) throws Exception{
		Files.write(dir.resolve(paired ? "reads_1.fq" : "reads.fq"), Arrays.asList(
			"@A:1:FC:1:1101:1000:1000 1:N:0:ACGT", "ACGTACGTACGTACGT", "+",
			"IIIIIIIIIIIIIIII",
			"@A:1:FC:1:1101:1001:1000 1:N:0:ACGT", "TGCATGCATGCATGCA", "+",
			"IIIIIIIIIIIIIIII"), StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
		if(paired){
			Files.write(dir.resolve("reads_2.fq"), Arrays.asList(
				"@A:1:FC:1:1101:1000:1000 2:N:0:ACGT", "TGCATGCATGCATGCA", "+",
				"IIIIIIIIIIIIIIII",
				"@A:1:FC:1:1101:1001:1000 2:N:0:ACGT", "ACGTACGTACGTACGT", "+",
				"IIIIIIIIIIIIIIII"), StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
		}
	}

	/** Returns the surviving Clumpify temporary for one logical output name. */
	private static Path findTemp(final Path dir, final String suffix) throws Exception{
		try(DirectoryStream<Path> stream=Files.newDirectoryStream(dir,
				"TEMP_CLUMP_*_"+suffix)){
			Path found=null;
			for(final Path path : stream){
				require(found==null, "Expected one TEMP_CLUMP path ending in "+suffix);
				found=path;
			}
			return found;
		}
	}

	/** Returns true when two FASTQ files have equal four-line records in any order. */
	private static boolean recordsMatch(final Path a, final Path mate, final Path b,
			final boolean interleaved) throws Exception{
		if(a==null || b==null || !Files.exists(a) || !Files.exists(b)){return false;}
		final List<String> left=readRecords(a), right=readRecords(b);
		if(interleaved){
			require(mate!=null, "Interleaved comparison needs a mate input.");
			left.addAll(readRecords(mate));
			Collections.sort(left);
		}
		return left.equals(right);
	}

	/** Reads four-line FASTQ records and sorts them for reorder-insensitive comparison. */
	private static List<String> readRecords(final Path path) throws Exception{
		final List<String> lines;
		if(path.toString().endsWith(".gz")){
			try(InputStream is=new GZIPInputStream(Files.newInputStream(path))){
				final byte[] bytes=readAll(is);
				lines=Arrays.asList(new String(bytes, StandardCharsets.UTF_8).split("\\n"));
			}
		}else{
			lines=Files.readAllLines(path, StandardCharsets.UTF_8);
		}
		require(lines.size()%4==0, "FASTQ line count must be a multiple of 4: "+path);
		final ArrayList<String> records=new ArrayList<String>();
		for(int i=0; i<lines.size(); i+=4){
			records.add(lines.get(i)+"\n"+lines.get(i+1)+"\n"+lines.get(i+2)+"\n"+lines.get(i+3));
		}
		Collections.sort(records);
		return records;
	}

	/** Reads a stream fully. */
	private static byte[] readAll(final InputStream is) throws Exception{
		final ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		final byte[] buffer=new byte[16384];
		for(int len=is.read(buffer); len>=0; len=is.read(buffer)){
			if(len>0){bytes.write(buffer, 0, len);}
		}
		return bytes.toByteArray();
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

	/** Counts commands with a specific prefix from reproduce.sh. */
	private static int countCommands(final Path reproduce, final String prefix) throws Exception{
		int count=0;
		for(final String line : Files.readAllLines(reproduce, StandardCharsets.UTF_8)){
			if(line.startsWith(prefix)){count++;}
		}
		return count;
	}

	/** Splits one simple reproduce command into arguments. */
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
			Files.write(path, Arrays.asList(">fixture", "A"), StandardOpenOption.CREATE_NEW);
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
	private final Method finalizeIntermediate;
	private final Field outDirField;
	private final Field tmpDirField;
	private final Field overwriteField;
	private final Field deleteTempField;
	private final Field reproduceNameField;

	private int cases;
	private int checks;
	private int failures;
}
