package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.util.Locale;

import ddl.DDLBenchmark;

/** Checks report accounting on small deterministic synthetic sketches. */
public final class DDLBenchmarkReportTest {

	public static void main(String[] args){
		final String scope=(args.length==0 ? "all" : args[0]);
		final Locale saved=Locale.getDefault(Locale.Category.FORMAT);
		try{
			Locale.setDefault(Locale.Category.FORMAT, Locale.ROOT);
			switch(scope){
				case "all": collisionRate(); emptyPairs(); scalingZero(); scalingCounts(); break;
				case "collision": collisionRate(); break;
				case "emptyPairs": emptyPairs(); break;
				case "scalingZero": scalingZero(); break;
				default: throw new IllegalArgumentException(scope);
			}
		}finally{Locale.setDefault(Locale.Category.FORMAT, saved);}
		System.out.println("DDL_BENCHMARK_REPORT_TEST_PASS "+scope);
	}

	private static void collisionRate(){
		String[] output=run("mode=collision", "type=ll6", "n=6", "size=16", "buckets=3", "k=13", "seed=12345");
		String[] rows=output[0].split("\n");
		check(rows[0].equals("IdxA\tIdxB\tEqual\tLower\tHigher\tBothEmpty\tWKID\tANI"), "Wrong collision header.");
		int matches=0, max=0;
		for(int i=1; i<rows.length; i++){
			String[] cells=rows[i].split("\t");
			int equal=Integer.parseInt(cells[2]);
			int total=equal;
			for(int col=3; col<=5; col++){total+=Integer.parseInt(cells[col]);}
			check(total==4, "A request for three buckets compares a four-register sketch.");
			matches+=equal;
			max=Math.max(max, equal);
		}
		check(matches>0, "The rate control must include at least one match.");
		check(output[1].contains("Pairs: 15") && output[1].contains("Total false matches: "+matches)
			&& output[1].contains("Max false matches in any pair: "+max)
			&& output[1].contains(String.format("Avg false matches/pair: %.4f", matches/15.0))
			&& output[1].contains(String.format("Avg collision rate/bucket: %.6f", matches/60.0)),
			"Collision totals and the pair table disagree:\n"+output[1]);
		check(output[1].contains("Registers per sketch: 4"), "The actual register width should be reported.");
	}

	private static void emptyPairs(){
		for(int n : new int[]{0, 1}){
			String[] output=run("mode=collision", "n="+n, "size=0", "buckets=3");
			check(output[0].split("\n").length==1 && output[1].contains("Pairs: 0")
				&& output[1].contains("Total false matches: 0") && output[1].contains("No pairs;")
				&& !output[1].contains("NaN"), "Pair-free collision output is incorrect.");
		}
		String[] output=run("mode=collision", "n=2", "size=0", "buckets=3");
		check(output[1].contains("Pairs: 1") && output[1].contains("Total false matches: 0")
			&& output[1].contains("Avg collision rate/bucket: 0.000000"), "One pair of empty sketches has zero matches.");
	}

	private static void scalingZero(){
		String[] output=run("mode=scaling", "refsize=0", "buckets=3", "trials=0", "sizes=0,1");
		check(output[0].split("\n").length==1 && output[1].contains("samples=0")
			&& output[1].contains("No scaling samples;"), "Zero trials should write a header and no fictitious samples.");
	}

	private static void scalingCounts(){
		String[] output=run("mode=scaling", "refsize=0", "buckets=3", "k=13", "trials=1", "sizes=0,1");
		String[] rows=output[0].split("\n");
		check(rows.length==5 && rows[0].equals("Size\tMode\tEqual\tLower\tHigher\tBothEmpty\tWKID\tANI\tGeoWKID"),
			"Scaling must emit both series for each selected size.");
		check(rows[1].equals("0\trandom\t0.0\t0.0\t0.0\t4.0\t0.000000\t0.000000\t0.000000")
			&& rows[2].equals("0\tsubset\t0.0\t0.0\t0.0\t4.0\t0.000000\t0.000000\t0.000000"),
			"Wrong counts for empty sketches.");
		check(rows[3].equals("1\trandom\t0.0\t1.0\t0.0\t3.0\t0.000000\t0.000000\t0.000000")
			&& rows[4].equals("1\tsubset\t0.0\t1.0\t0.0\t3.0\t0.000000\t0.000000\t0.000000")
			&& output[1].contains("samples=1") && output[1].contains("Scaling sample sizes: [0, 1]"),
			"One inserted element must occupy one register.");
		output=run("mode=scaling", "refsize=1", "buckets=3", "k=13", "trials=2", "sizes=1");
		check(output[0].split("\n").length==3
			&& output[0].contains("1\tsubset\t1.0\t0.0\t0.0\t3.0\t")
			&& output[1].contains("samples=2"), "Two exact shared samples must average one match.");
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

	private static void check(boolean condition, String message){
		if(!condition){throw new AssertionError(message);}
	}
}
