package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.util.Locale;

import ddl.CollisionBenchmark;
import ddl.SetRecallTest;
import ddl.SetSketchCollisionTest;

/** Finite controls for diagnostic accounting with no external inputs. */
public final class DDLDiagnosticCountsTest {

	public static void main(String[] args) throws Exception{
		String scope=(args.length==0 ? "all" : args[0]);
		switch(scope){
			case "all": testRecall(); testSetSketch(); testBenchmark(); break;
			case "recall": testRecall(); break;
			case "set": testSetSketch(); break;
			case "benchmark": testBenchmark(); break;
			default: throw new IllegalArgumentException(scope);
		}
		System.out.println("DDL_DIAGNOSTIC_COUNTS_TEST_PASS "+scope);
	}

	private static void testRecall() throws Exception{
		String output=capture(() -> SetRecallTest.main(new String[]{"8", "4"}))[1];
		check(output.contains("fresh  set: missing values=0  wrong size=0")
			&& output.contains("reused set: missing values=0  wrong size=0")
			&& output.contains("VERDICT: CLEAN"), "Fresh and reused counts must agree.");
		reject(() -> SetRecallTest.main(new String[]{"0", "0"}));
		Method distinct=SetRecallTest.class.getDeclaredMethod("countDistinct", int[].class, int.class);
		distinct.setAccessible(true);
		int[] values={7, -4, 7, 0, -4, 101};
		check((int)distinct.invoke(null, values, 5)==3 && values[5]==101, "Wrong distinct count or prefix.");
		check((int)distinct.invoke(null, values, 0)==0, "Empty prefix must have no distinct elements.");
		check(capture(() -> SetRecallTest.main(new String[]{"0"}))[1].contains("(sets up to 6000)"),
			"Default recall limit changed.");
		check(capture(() -> SetRecallTest.main(new String[]{"1", Integer.toString(Integer.MAX_VALUE)}))[1]
			.contains("VERDICT: CLEAN"), "The value buffer should follow the actual set size.");
	}

	private static void testSetSketch() throws Exception{
		Method count=SetSketchCollisionTest.class.getDeclaredMethod("countMatches", char[].class, char[].class);
		count.setAccessible(true);
		char[] a={0, 1, 0, 65534, 3}, b={0, 1, 8, 65534, 4};
		check((int)count.invoke(null, a, b)==2, "An empty/empty register pair counted as a match.");

		String output=capture(() -> SetSketchCollisionTest.main(new String[]{"size=0"}))[0];
		check(output.contains("Sketches: 30, Elements: 0, Buckets: 2048")
			&& output.contains("SetSketch base b=1.001") && output.contains("Comparing 435 pairs"),
			"Default SetSketch settings or pair count changed.");
		check(output.contains("DDL: 0 distinct nonempty register values used")
			&& output.contains("SetSketch: 0 distinct nonempty register values used")
			&& output.contains("DDL:       avg 0.00 false matches/pair, max 0")
			&& output.contains("SetSketch: avg 0.00 false matches/pair, max 0")
			&& output.contains("Ratio (SS/DDL): N/A"), "Empty-set summaries are incorrect.");
		check(capture(() -> SetSketchCollisionTest.main(new String[]{"n=1", "size=0"}))[0]
			.contains("No pairs;"), "An undefined pair average needs a diagnostic.");
		reject(() -> SetSketchCollisionTest.main(new String[]{"n=2", "size=0", "b=1"}));
	}

	private static void testBenchmark(){
		String[] output=capture(() -> CollisionBenchmark.main(
			new String[]{"n=3", "len=32", "k=3", "buckets=3", "seed=42"}));
		String[] rows=output[0].split("\n");
		int[] totals=new int[2], maxima=new int[2];
		check(rows[0].equals("IdxA\tIdxB\tDDL_equal\tLL6_equal"), "Pair table header changed.");
		for(int i=1; i<rows.length; i++){
			String[] cells=rows[i].split("\t");
			for(int metric=0; metric<totals.length; metric++){
				int count=Integer.parseInt(cells[metric+2]);
				totals[metric]+=count;
				maxima[metric]=Math.max(maxima[metric], count);
			}
		}
		check(totals[0]+totals[1]>0 && output[1].contains("Pairs: 3"), "Expected measured positive matches.");
		for(int metric=0; metric<totals.length; metric++){
			String label=(metric==0 ? "DDL" : "LL6");
			check(output[1].contains(label+" avg false matches/pair: "+format("%.4f",totals[metric]/3.0))
				&& output[1].contains(label+" max false matches: "+maxima[metric])
				&& output[1].contains(label+" per-register rate: "+format("%.6f",totals[metric]/12.0)),
				"Pair table and "+label+" summaries disagree.");
		}
		check(output[1].contains("Registers per sketch: DDL=4 LL6=4")
			&& output[1].contains("K-mer windows per generated input: 30"), "Wrong sketch geometry or window count.");
		String[] single=capture(() -> CollisionBenchmark.main(new String[]{"n=1", "len=5"}));
		check(single[1].contains("k=31 buckets=2048") && single[1].contains("Pairs: 0")
			&& single[1].contains("K-mer windows per generated input: 0") && single[1].contains("No pairs;"),
			"Default benchmark settings or zero-pair handling changed.");
	}

	private static String format(String pattern, double value){
		return String.format(Locale.getDefault(Locale.Category.FORMAT), pattern, value);
	}

	private static String[] capture(Runnable action){
		PrintStream previousOut=System.out, previousErr=System.err;
		ByteArrayOutputStream stdout=new ByteArrayOutputStream(), stderr=new ByteArrayOutputStream();
		try(PrintStream out=new PrintStream(stdout); PrintStream err=new PrintStream(stderr)){
			System.setOut(out);
			System.setErr(err);
			action.run();
		}finally{
			System.setOut(previousOut);
			System.setErr(previousErr);
		}
		return new String[]{new String(stdout.toByteArray(), StandardCharsets.UTF_8),
			new String(stderr.toByteArray(), StandardCharsets.UTF_8)};
	}

	private static void reject(Runnable action){
		try{
			capture(action);
			throw new AssertionError("Invalid diagnostic input was accepted.");
		}catch(IllegalArgumentException expected){}
	}

	private static void check(boolean condition, String message){
		if(!condition){throw new AssertionError(message);}
	}
}
