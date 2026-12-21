package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.util.Locale;

import cardinality.DynamicDemiLog;
import ddl.DDLBenchmark;
import rand.FastRandomXoshiro;

/** CDF report controls with small, seeded register inputs. */
public final class DDLBenchmarkCdfReportTest {

	public static void main(String[] args){
		String mode=(args.length==0 ? "all" : args[0]);
		final Locale saved=Locale.getDefault(Locale.Category.FORMAT);
		try{
			Locale.setDefault(Locale.Category.FORMAT, Locale.ROOT);
			switch(mode){
				case "all": checkCdf(); checkEmptyCdf(); checkEstimateTable(); checkEmptyEstimate(); checkRoundedWidths(); break;
				case "cdf": checkCdf(); break;
				case "emptyCdf": checkEmptyCdf(); break;
				case "table": checkEstimateTable(); break;
				case "emptyEstimate": checkEmptyEstimate(); break;
				case "width": checkRoundedWidths(); break;
				default: throw new IllegalArgumentException(mode);
			}
		}finally{Locale.setDefault(Locale.Category.FORMAT, saved);}
		System.out.println("DDL_BENCHMARK_CDF_REPORT_TEST_PASS "+mode);
	}

	private static void checkCdf(){
		String[] output=run("mode=cdf", "n=2", "sizes=1", "buckets=3", "k=13", "seed=12345", "exponent=6");
		String[] rows=output[0].split("\n");
		check(rows.length==2 && rows[0].equals("Cardinality\tRank\tAvgScore\tStdScore\tAvgFractNLZ\tAvgLogRestored"),
			"The occupied rank must appear after rounding three buckets to four.");
		int[] scores=new int[2];
		for(int i=0; i<scores.length; i++){
			long seed=12345+i*99991L+7919;
			DynamicDemiLog sketch=DynamicDemiLog.create(4, 13, seed, 0, false);
			sketch.hashAndStore(new FastRandomXoshiro(seed).nextLong());
			check(sketch.filledBuckets()==1, "Each reference control must occupy one register.");
			for(char value : sketch.maxArray()){scores[i]=Math.max(scores[i], value);}
		}
		double mean=(scores[0]+scores[1])/2.0, std=Math.abs(scores[0]-scores[1])/2.0;
		int scale=1<<(16-DynamicDemiLog.exponentBits());
		String expected=String.format("1\t0\t%.3f\t%.3f\t%.5f\t", mean, std, mean/scale);
		check(rows[1].startsWith(expected) && output[1].contains("ranks with samples=1/4"),
			"The CDF row must match the two known register scores.");
		// Scores 18 and 553 restore to unsigned 2029*2^53 and 1494*2^53.
		check(rows[1].endsWith("\t44.1991"), "The log mean must include occupied values with the high bit set.");
	}

	private static void checkEmptyCdf(){
		String[] empty=run("mode=cdf", "n=0", "sizes=1", "buckets=3");
		check(empty[0].split("\n").length==1 && empty[1].contains("No CDF sketches;"),
			"Zero sketches should produce a header and unavailable summary.");
		String[] zero=run("mode=cdf", "n=1", "sizes=0", "buckets=3");
		check(zero[0].split("\n").length==1 && zero[1].contains("ranks with samples=0/4"),
			"An all-empty sketch should produce no CDF row.");
	}

	private static void checkEstimateTable(){
		String[] output=run("mode=cdftest", "n=1", "refn=2", "refsize=32", "sizes=0,8", "buckets=4", "k=13");
		String[] rows=output[0].split("\n");
		String[] header={"TrueCard", "Fnlz_IV", "MLE_U", "MLE_IV", "MLE_Hn", "MLE_Tr", "MeanM"};
		check(rows.length==3 && rows[0].equals(String.join("\t", header)), "Expected both cardinals in the TSV.");
		check(rows[1].equals("0\tN/A\tN/A\tN/A\tN/A\tN/A\tN/A"), "Relative error at zero cardinality is unavailable.");
		String[] positive=rows[2].split("\t");
		check(positive.length==header.length && positive[0].equals("8"), "Wrong positive-cardinality row.");
		for(int i=1; i<header.length; i++){
			double value=Double.parseDouble(positive[i]);
			check(Double.isFinite(value) && value>=0
				&& output[1].contains(header[i]+"="+positive[i]+"%"),
				"TSV and stderr should report the same absolute error for "+header[i]);
		}
	}

	private static void checkEmptyEstimate(){
		for(String[] dimensions : new String[][]{{"n=0", "refn=2"}, {"n=1", "refn=0"}, {"n=1", "refn=1"}}){
			String[] output=run("mode=cdftest", dimensions[0], dimensions[1], "refsize=32", "sizes=8", "buckets=4");
			check(output[0].split("\n").length==1 && output[1].contains("CDF error summaries require"),
				"Missing trials or template variance should produce no estimate rows.");
		}
	}

	private static void checkRoundedWidths(){
		compareWidths(3, 4);
		compareWidths(9, 16);
	}

	private static void compareWidths(int requested, int actual){
		String[] rounded=run("mode=cdftest", "n=1", "refn=2", "refsize=32", "sizes=0,8",
			"buckets="+requested, "k=13");
		String[] exact=run("mode=cdftest", "n=1", "refn=2", "refsize=32", "sizes=0,8",
			"buckets="+actual, "k=13");
		check(exact[0].split("\n").length==3 && rounded[0].equals(exact[0]),
			"Equal register counts must yield equal estimates for "+requested+" and "+actual);
		check(rounded[1].contains("Registers per sketch: "+actual), "Rounded register width was not reported.");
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
		return new String[]{new String(stdout.toByteArray(), StandardCharsets.US_ASCII),
			new String(stderr.toByteArray(), StandardCharsets.US_ASCII)};
	}

	private static void check(boolean good, String message){
		if(!good){throw new AssertionError(message);}
	}
}
