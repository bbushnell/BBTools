package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Locale;

import ddl.DDLBenchmark;

/** Finite parameter and reporting controls for the remaining benchmark modes. */
public final class DDLBenchmarkRemainingModesTest {

	public static void main(String[] args) throws Exception{
		String mode=(args.length==0 ? "all" : args[0]);
		final Locale saved=Locale.getDefault(Locale.Category.FORMAT);
		try{
			Locale.setDefault(Locale.Category.FORMAT, Locale.ROOT);
			switch(mode){
				case "all": checkPairwise(true); checkAni(); checkSpeed(); break;
				case "pairwise": checkPairwise(false); break;
				case "ani": checkAni(); break;
				case "speed": checkSpeed(); break;
				default: throw new IllegalArgumentException(mode);
			}
		}finally{Locale.setDefault(Locale.Category.FORMAT, saved);}
		System.out.println("DDL_BENCHMARK_REMAINING_MODES_TEST_PASS "+mode);
	}

	private static void checkPairwise(boolean extra) throws Exception{
		Path dir=Files.createTempDirectory("ddl-benchmark-pairwise-");
		Path first=dir.resolve("first.fa"), second=dir.resolve("second.fa");
		Path equals=dir.resolve("path=with-equals.fa"), empty=dir.resolve("empty.fa");
		try{
			String bases=String.join("", java.util.Collections.nCopies(16, "ACGT"));
			byte[] synthetic=(">synthetic\n"+bases+"\n").getBytes(StandardCharsets.US_ASCII);
			Files.write(first, synthetic);
			Files.write(second, synthetic);
			Files.createFile(empty);
			String[] report=pair(first, second);
			int lower=field(report[0], "Lower"), equal=field(report[0], "Equal");
			int higher=field(report[0], "Higher"), bothEmpty=field(report[0], "BothEmpty");
			check(field(report[0], "Buckets")==4 && lower+equal+higher+bothEmpty==4,
				"Pairwise report must use the actual register width.");
			check(equal>0 && lower==0 && higher==0 && report[1].contains("("+equal+"/"+equal+" buckets match)"),
				"Identical synthetic inputs must show only equal occupied registers.");
			if(extra){
				Files.copy(second, equals);
				String[] withEquals=pair(first, equals);
				check(withEquals[0].contains("File2:\t"+equals+"\n"), "Equals signs in paths must be preserved.");
				String[] noRegisters=pair(empty, empty);
				check(field(noRegisters[0], "Equal")==0 && field(noRegisters[0], "BothEmpty")==4,
					"Two empty inputs have four empty register pairs.");
				reject(() -> run("mode=pairwise", "in1="+first));
			}
		}finally{
			for(Path file : Arrays.asList(first, second, equals, empty, dir)){Files.deleteIfExists(file);}
		}
	}

	private static void checkAni(){
		String[] zero=run("mode=ani", "size=3", "buckets=3", "k=13", "trials=1",
			"minrate=0", "maxrate=0", "ratestep=0.1");
		String[] single=zero[0].split("\n");
		check(single.length==2 && single[1].startsWith("0.000\t1.000\t0\t"),
			"A zero-only rate range must produce exactly one trial.");
		String[] range=run("mode=ani", "size=3", "buckets=3", "k=13", "trials=1",
			"minrate=0", "maxrate=0.26", "ratestep=0.1")[0].split("\n");
		check(range.length==4 && range[3].startsWith("0.200\t0.800\t0\t"),
			"A rate range must stop before a step beyond its maximum.");
		String[] endpoint=run("mode=ani", "size=3", "buckets=3", "k=13", "trials=1",
			"minrate=0.1", "maxrate=0.3", "ratestep=0.1")[0].split("\n");
		check(endpoint.length==4 && endpoint[3].startsWith("0.300\t0.700\t0\t"),
			"An exact decimal endpoint must be included.");
		String[] nearbyEndpoint=run("mode=ani", "size=3", "buckets=3", "k=13", "trials=1",
			"minrate=0.4", "maxrate=0.41", "ratestep=0.01")[0].split("\n");
		check(nearbyEndpoint.length==3 && nearbyEndpoint[2].startsWith("0.410\t0.590\t0\t"),
			"Decimal subtraction must retain an endpoint one step away.");
		String[] defaults=run("mode=ani", "size=0", "buckets=3", "trials=0");
		check(defaults[0].split("\n").length==1 && defaults[1].contains("rates=13 (0.0010 to 0.5000)"),
			"The default rate series or zero-trial output changed.");
		reject(() -> run("mode=ani", "size=0", "trials=0", "minrate=0"));
		reject(() -> run("mode=ani", "size=0", "trials=0", "minrate=0.7", "maxrate=0.2", "ratestep=0.1"));
		reject(() -> run("mode=ani", "size=0", "trials=0", "minrate=0", "maxrate=1", "ratestep=0"));
	}

	private static void checkSpeed(){
		String[] none=run("mode=speed", "size=0", "buckets=3", "reps=0");
		check(none[0].split("\n").length==1 && none[1].contains("No timed repetitions;"),
			"Zero repetitions must have a header and no timing row.");
		String[] rows=run("mode=speed", "size=8", "buckets=3", "k=13", "reps=2")[0].split("\n");
		check(rows.length==2 && rows[1].startsWith("ddl\t8\t4\t2\t"),
			"The speed row must identify the actual register and repetition counts.");
		String[] cells=rows[1].split("\t");
		check(Double.parseDouble(cells[4])>=0 && Double.parseDouble(cells[5])>=0
			&& Double.parseDouble(cells[6])>0, "A timed positive workload must report a positive rate.");
		reject(() -> run("mode=speed", "size=0", "reps=-1"));
		reject(() -> run("mode=unknown"));
	}

	private static String[] pair(Path first, Path second){
		return run("mode=pairwise", "in1="+first, "in2="+second, "k=13", "buckets=3", "t=1");
	}

	private static int field(String table, String label){
		final String prefix=label+":\t";
		for(String row : table.split("\n")){
			if(row.startsWith(prefix)){return Integer.parseInt(row.substring(prefix.length()));}
		}
		throw new AssertionError("Missing pairwise field: "+label);
	}

	private static String[] run(String... args){
		PrintStream previousOut=System.out, previousErr=System.err;
		ByteArrayOutputStream stdout=new ByteArrayOutputStream(), stderr=new ByteArrayOutputStream();
		try(PrintStream out=new PrintStream(stdout); PrintStream err=new PrintStream(stderr)){
			System.setOut(out);
			System.setErr(err);
			DDLBenchmark.main(args);
		}finally{
			System.setOut(previousOut);
			System.setErr(previousErr);
		}
		return new String[]{new String(stdout.toByteArray(), StandardCharsets.UTF_8),
			new String(stderr.toByteArray(), StandardCharsets.UTF_8)};
	}

	private static void reject(Runnable action){
		try{
			action.run();
			throw new AssertionError("Invalid benchmark parameters were accepted.");
		}catch(IllegalArgumentException expected){}
	}

	private static void check(boolean good, String message){
		if(!good){throw new AssertionError(message);}
	}
}
