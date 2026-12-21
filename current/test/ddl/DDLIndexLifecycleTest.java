package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;

import cardinality.DynamicDemiLog;
import ddl.CSRIndex2;
import ddl.DDLIndex;
import ddl.DDLIndexBase;
import ddl.DDLIndexCSR;
import ddl.DDLIndexMem;
import ddl.DDLIndexStats;
import ddl.DDLRecord;

/** Checks result limits, rebuilding, and diagnostics on synthetic register data. */
public final class DDLIndexLifecycleTest {

	public static void main(String[] args) throws Exception{
		String mode=(args.length==0 ? "all" : args[0]);
		switch(mode){
			case "all": checkZero(); checkRebuild(); checkDiagnostics("all"); break;
			case "zero": checkZero(); break;
			case "rebuild": checkRebuild(); break;
			case "statsThreads":
			case "statsWidth":
			case "empty": checkDiagnostics(mode); break;
			default: throw new IllegalArgumentException("Unknown test mode: "+mode);
		}
		System.out.println("DDL_INDEX_LIFECYCLE_TEST_PASS "+mode);
	}

	private static void checkZero(){
		DynamicDemiLog query=record(new char[]{11, 12, 0, 8}).ddl;
		for(DDLIndexBase index : indexes()){
			ArrayList<DDLRecord> references=new ArrayList<>();
			references.add(new DDLRecord(query));
			index.addAll(references, 2);
			check(index.topHits(query, 0).length==0, "Zero requested hits should return no rows.");
			check(index.topHits(query, 0, id -> {throw new AssertionError("Unexpected filter call");}).length==0,
				"Zero requested filtered hits should return no rows.");
			check(Arrays.deepEquals(index.topHits(query, 1), new int[][]{{0, 3}}),
				"A positive result limit should still report the matching row.");
		}
	}

	private static void checkRebuild(){
		char[] old={11, 12, 0, 8};
		char[] fresh={9, 10, 0, 0};
		ArrayList<DDLRecord> first=new ArrayList<>(), second=new ArrayList<>();
		first.add(record(old));
		first.add(record(new char[]{11, 0, 7, 8}));
		second.add(record(fresh));
		for(DDLIndexBase index : indexes()){
			index.addAll(first, 3);
			check(Arrays.equals(index.query(old), new int[]{3, 2}), "Wrong original postings.");
			index.addAll(second, 3);
			check(index.populatedCells()==2, "Rebuilding retained stale cells in "+index.getClass().getSimpleName());
			check(Arrays.equals(index.query(old), new int[]{0}), "Rebuilding retained stale record IDs.");
			check(Arrays.equals(index.query(fresh), new int[]{2}), "Rebuilding lost new postings.");
		}
	}

	private static void checkDiagnostics(String mode) throws Exception{
		Path dir=Files.createTempDirectory("ddl-index-check-");
		Path ordinary=dir.resolve("ordinary.tsv"), mixed=dir.resolve("mixed.tsv"), empty=dir.resolve("empty.tsv");
		try{
			String header="#k\t25\n#exponent\t6\n";
			String first="#name\ta\n#len\t4\n1\t2\t3\t4\n";
			write(ordinary, header+first+"#name\tb\n#len\t4\n1\t2\t3\t0\n#name\tc\n#len\t4\n0\t0\t0\t7\n");
			write(mixed, header+first+"#name\twide\n#len\t8\n1\t2\t3\t4\t5\t6\t7\t8\n");
			write(empty, header);
			if(mode.equals("all") || mode.equals("statsThreads")){
				reject(() -> DDLIndexStats.main(new String[]{ordinary.toString(), "t=0"}), "Threads must be positive");
				reject(() -> DDLIndexMem.main(new String[]{ordinary.toString(), "t=0"}), "Threads must be positive");
			}
			if(mode.equals("all") || mode.equals("statsWidth")){
				reject(() -> DDLIndexStats.main(new String[]{mixed.toString(), "t=1"}), "expected 4");
			}
			if(mode.equals("all") || mode.equals("empty")){
				reject(() -> DDLIndexStats.main(new String[]{empty.toString(), "t=1"}), "No DDL records");
				reject(() -> DDLIndexMem.main(new String[]{empty.toString(), "t=1"}), "No DDL records");
			}
			if(mode.equals("all")){
				String headerLine="NumRefs\tH>=3\tH>=5\tH>=7\tH>=8\tH>=10\tH>=15\tH>=20\n";
				String expected=headerLine+"0\t1\t3\t3\t3\t3\t3\t3\n1\t2\t0\t0\t0\t0\t0\t0\n";
				for(int bin=2; bin<=5; bin++){
					expected+=bin+(bin==5 ? "+" : "")+"\t0\t0\t0\t0\t0\t0\t0\n";
				}
				check(expected.equals(stats(ordinary, 1)) && expected.equals(stats(ordinary, 4)),
					"The histogram should exclude self and include every query exactly once.");
			}
		}finally{
			for(Path path : Arrays.asList(ordinary, mixed, empty, dir)){Files.deleteIfExists(path);}
		}
	}

	private static String stats(Path file, int threads){
		PrintStream previous=System.out;
		ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		try(PrintStream output=new PrintStream(bytes)){
			System.setOut(output);
			DDLIndexStats.main(new String[]{file.toString(), "t="+threads});
		}finally{System.setOut(previous);}
		return new String(bytes.toByteArray(), StandardCharsets.US_ASCII);
	}

	private static void reject(Runnable action, String diagnostic){
		PrintStream previous=System.out;
		ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		try(PrintStream output=new PrintStream(bytes)){
			System.setOut(output);
			action.run();
			throw new AssertionError("Expected failure: "+diagnostic);
		}catch(IllegalArgumentException failure){
			check(failure.getMessage().contains(diagnostic), "Wrong diagnostic: "+failure);
			check(bytes.size()==0, "Failed diagnostics wrote a partial histogram.");
		}finally{System.setOut(previous);}
	}

	private static void write(Path file, String text) throws Exception{
		Files.write(file, text.getBytes(StandardCharsets.US_ASCII));
	}

	private static DDLIndexBase[] indexes(){
		return new DDLIndexBase[]{new DDLIndex(4, 32), new DDLIndexCSR(4, 32), new CSRIndex2(4, 32)};
	}

	private static DDLRecord record(char[] values){
		return new DDLRecord(DynamicDemiLog.fromArray(values, -1, null, 25));
	}

	private static void check(boolean condition, String message){
		if(!condition){throw new AssertionError(message);}
	}
}
