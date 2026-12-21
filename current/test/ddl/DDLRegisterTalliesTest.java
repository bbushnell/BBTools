package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Locale;

import ddl.DDLBitFrequency;
import ddl.DDLKeyHistogram;
import structures.ByteBuilder;

/** Hand-counted DDL register tallies on synthetic TSV rows. */
public final class DDLRegisterTalliesTest {

	public static void main(String[] args) throws Exception{
		String mode=(args.length==0 ? "all" : args[0]);
		Path dir=Files.createTempDirectory("ddl-register-tallies-");
		Path mixed=dir.resolve("mixed.tsv"), zeros=dir.resolve("zeros.tsv");
		Path headerOnly=dir.resolve("header.tsv"), blank=dir.resolve("blank.tsv");
		Locale savedLocale=Locale.getDefault(Locale.Category.FORMAT);
		try{
			Locale.setDefault(Locale.Category.FORMAT, Locale.ROOT);
			write(mixed, new int[]{0,1,32,512}, new int[]{0,1024,2048,32768,65535,0,0,0});
			write(zeros, new int[]{0,0,0,0});
			write(headerOnly);
			Files.createFile(blank);
			switch(mode){
				case "all": checkBits(mixed); checkHistogram(mixed); checkEmpty(zeros, headerOnly, blank); break;
				case "bits": checkBits(mixed); break;
				case "histogram": checkHistogram(mixed); break;
				case "empty": checkEmpty(zeros, headerOnly, blank); break;
				default: throw new IllegalArgumentException(mode);
			}
			System.out.println("DDL_REGISTER_TALLIES_TEST_PASS "+mode);
		}finally{
			Locale.setDefault(Locale.Category.FORMAT, savedLocale);
			for(Path path : Arrays.asList(mixed, zeros, headerOnly, blank, dir)){Files.deleteIfExists(path);}
		}
	}

	private static void checkBits(Path input){
		String[] output=bits(input, 1);
		check(output[1].contains("Total non-empty registers: 7") && output[1].contains("Empty registers: 5"),
			"Wrong register totals.");
		String[] rows=output[0].split("\n");
		check(rows.length==17 && rows[0].equals("Bit\tSection\tSubBit\tOnes\tTotal\tFrequency"), "Wrong bit table.");
		int[] ones={2,1,1,1,1,2,1,1,1,2,2,2,1,1,1,2};
		for(int bit=15; bit>=0; bit--){
			String section=(bit<11 ? "Mantissa" : "NLZ");
			int subBit=(bit<11 ? bit : bit-11);
			String frequency=(ones[bit]==2 ? "0.285714" : "0.142857");
			String expected=bit+"\t"+section+"\t"+subBit+"\t"+ones[bit]+"\t7\t"+frequency;
			check(rows[16-bit].equals(expected), "Wrong bit tally: "+rows[16-bit]+", expected "+expected);
		}
		check(bits(input, 3)[0].equals(output[0]), "Loaded bit counts depend on thread count.");
	}

	private static void checkHistogram(Path input){
		String expected="Bin\tRangeLow\tRangeHigh\tCount\tFraction\tCumulative\n"
			+"0\t0\t16383\t5\t0.714286\t0.714286\n"
			+"1\t16384\t32767\t0\t0.000000\t0.714286\n"
			+"2\t32768\t49151\t1\t0.142857\t0.857143\n"
			+"3\t49152\t65535\t1\t0.142857\t1.000000\n";
		for(int threads : new int[]{1, 3}){
			String[] output=histogram(input, threads, 2);
			check(output[0].equals(expected), "Mixed-width histogram differs from hand counts:\n"+output[0]);
			check(output[1].contains("Buckets per record:  mixed")
				&& output[1].contains("Total non-zero cells: 7"), "Wrong histogram metadata.");
		}
		reject(() -> histogram(input, 0, 2));
		reject(() -> histogram(input, 1, 17));
	}

	private static void checkEmpty(Path zeros, Path headerOnly, Path blank){
		String expected="Bin\tRangeLow\tRangeHigh\tCount\tFraction\tCumulative\n"
			+"0\t0\t16383\t0\t0.000000\t0.000000\n"
			+"1\t16384\t32767\t0\t0.000000\t0.000000\n"
			+"2\t32768\t49151\t0\t0.000000\t0.000000\n"
			+"3\t49152\t65535\t0\t0.000000\t0.000000\n";
		for(Path input : new Path[]{zeros, headerOnly, blank}){
			String[] output=bits(input, 1);
			check(output[1].contains("Total non-empty registers: 0")
				&& output[1].contains("Empty registers: "+(input.equals(zeros) ? 4 : 0)), "Wrong empty bit totals.");
			String[] rows=output[0].split("\n");
			check(rows.length==17, "Empty bit table has the wrong row count.");
			for(int i=1; i<rows.length; i++){
				check(rows[i].endsWith("\t0\t0\t0.000000"), "Wrong empty bit row: "+rows[i]);
			}
			String[] hist=histogram(input, 3, 2);
			check(hist[0].equals(expected) && hist[1].contains("Total non-zero cells: 0"),
				"Empty input should report zero histogram counts.");
		}
	}

	private static void write(Path file, int[]... rows) throws Exception{
		ByteBuilder bytes=new ByteBuilder();
		bytes.append("#k\t25\n#exponent\t5\n");
		for(int[] row : rows){
			bytes.append("#len").tab().append(row.length).nl();
			for(int pos=0; pos<row.length; pos++){
				if(pos>0){bytes.tab();}
				bytes.appendA48(row[pos]);
			}
			bytes.nl();
		}
		Files.write(file, bytes.toBytes());
	}

	private static String[] bits(Path input, int threads){
		return capture(() -> DDLBitFrequency.main(new String[]{input.toString(), "k=25", "t="+threads}));
	}

	private static String[] histogram(Path input, int threads, int bits){
		return capture(() -> DDLKeyHistogram.main(new String[]{input.toString(), "k=25", "t="+threads, "bits="+bits}));
	}

	private static String[] capture(Runnable action){
		PrintStream savedOut=System.out, savedErr=System.err;
		ByteArrayOutputStream stdout=new ByteArrayOutputStream(), stderr=new ByteArrayOutputStream();
		try(PrintStream out=new PrintStream(stdout); PrintStream err=new PrintStream(stderr)){
			System.setOut(out);
			System.setErr(err);
			action.run();
		}finally{
			System.setOut(savedOut);
			System.setErr(savedErr);
		}
		return new String[]{new String(stdout.toByteArray(), StandardCharsets.US_ASCII),
			new String(stderr.toByteArray(), StandardCharsets.US_ASCII)};
	}

	private static void reject(Runnable action){
		try{
			action.run();
			throw new AssertionError("Invalid histogram dimensions were accepted.");
		}catch(IllegalArgumentException expected){}
	}

	private static void check(boolean condition, String message){
		if(!condition){throw new AssertionError(message);}
	}
}
