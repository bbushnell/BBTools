package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import java.util.Random;

import ddl.SketchCompare;
import ukmer.Kmer;

/** Checks the reported dimensions and ANI against a four-register self-comparison. */
public final class SketchCompareGeometryTest {

	public static void main(String[] args) throws Exception{
		final String test=(args.length==0 ? "all" : args[0]);
		if(!test.equals("all") && !test.equals("buckets") && !test.equals("length")){
			throw new IllegalArgumentException(test);
		}
		final Path input=Files.createTempFile("sketch-compare-geometry-", ".fa");
		final boolean savedPacked=Kmer.PACKED;
		final Locale savedLocale=Locale.getDefault();
		try{
			Locale.setDefault(Locale.ROOT);
			final Random random=new Random(41L);
			final StringBuilder fasta=new StringBuilder(">synthetic\n");
			for(int i=0; i<180; i++){fasta.append("ACGT".charAt(random.nextInt(4)));}
			fasta.append('\n');
			Files.write(input, fasta.toString().getBytes(StandardCharsets.US_ASCII));

			for(String type : new String[]{"ddl", "ll6"}){
				if(test.equals("all") || test.equals("buckets")){
					Kmer.PACKED=true;
					checkReport(input, type, 4, 13, 13);
					checkReport(input, type, 3, 13, 13);
				}
				if(test.equals("all") || test.equals("length")){
					Kmer.PACKED=true;
					checkReport(input, type, 4, 51, 51);
					Kmer.PACKED=false;
					checkReport(input, type, 4, 51, 50);
				}
			}
		}finally{
			Kmer.PACKED=savedPacked;
			Locale.setDefault(savedLocale);
			Files.deleteIfExists(input);
		}
		System.out.println("SKETCH_COMPARE_GEOMETRY_TEST_PASS "+test);
	}

	private static void checkReport(Path input, String type, int buckets, int requestedK, int expectedK)
			throws Exception{
		final ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		final PrintStream original=System.out;
		try(PrintStream capture=new PrintStream(bytes, true, "UTF-8")){
			System.setOut(capture);
			SketchCompare.main(new String[]{"buckets="+buckets, input.toString(), "k="+requestedK,
					input.toString(), "type="+type});
		}finally{
			System.setOut(original);
		}
		final String report=new String(bytes.toByteArray(), StandardCharsets.UTF_8);
		final float wkid=4f/6f;
		final float ani=(float)Math.pow(wkid, 1.0/expectedK);
		requireLine(report, "Equal:\t4");
		requireLine(report, "BothEmpty:\t0");
		requireLine(report, "WKID:\t0.666667");
		requireLine(report, "Buckets:\t4");
		requireLine(report, "K:\t"+expectedK);
		requireLine(report, "ANI:\t"+String.format("%.6f", ani));
	}

	private static void requireLine(String report, String expected){
		for(String line : report.split("\\R")){
			if(line.equals(expected)){return;}
		}
		throw new AssertionError("Missing "+expected+" in comparison:\n"+report);
	}
}
