package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;

import cardinality.DynamicDemiLog;
import ddl.DDLCompare;
import ddl.DDLComparison;
import ddl.DDLComparisonHeap;
import ddl.DDLFormatter;
import ddl.DDLLoader;
import ddl.DDLRecord;
import json.JsonObject;
import json.JsonParser;
import structures.ByteBuilder;

/** Exercises comparison output with synthetic DDL registers and no external resources. */
public class DDLComparisonOutputTest {

	public static void main(String[] args) throws Exception{
		DynamicDemiLog.setExponent(5);
		String scope=(args.length==0 ? "all" : args[0]);
		switch(scope){
			case "all": testComparisonReuse(); testFormatter(); testCli(); break;
			case "reuse": testComparisonReuse(); break;
			case "formatter": testFormatter(); break;
			case "cli": testCli(); break;
			default: throw new IllegalArgumentException("Unknown test scope: "+scope);
		}
		System.out.println("DDL comparison output checks passed.");
	}

	private static void testComparisonReuse(){
		DDLRecord record=record(registers(64, 100), 1, "registers");
		DDLComparison working=new DDLComparison();
		working.set(new int[]{0, 9, 55, 0}, record, record, K);
		working.rank=4;
		working.ssuIdentity=0.875f;
		DDLComparisonHeap heap=new DDLComparisonHeap(1);
		heap.offer(working);

		working.setFromIndex(10, record, record, 64, 64, K);
		check(working.rank==0 && working.ssuIdentity==-1 && !working.hasFullMetrics(),
			"Index-only comparison retained fields from the previous comparison.");

		DDLComparison saved=heap.toList().get(0);
		check(saved.rank==4 && saved.ssuIdentity==0.875f && saved.equal==9 && saved.refRecord==record,
			"Heap did not retain the offered comparison.");
		saved.set(new int[]{0, 8, 56, 0}, record, record, K);
		check(saved.rank==0 && saved.ssuIdentity==-1, "Full comparison retained previous output fields.");
		saved.rank=5;
		saved.clear();
		check(saved.rank==0 && saved.refRecord==null, "Clear retained previous output fields.");
	}

	private static void testFormatter(){
		String name="a\"\\\n\r\t\b\f"+(char)1+"\u03A9\uD83D\uDE00";
		DDLRecord record=record(registers(64, 100), 1, name);
		record.ssuStrand=(byte)'"';
		DDLComparison row=new DDLComparison().compare(record, record, K);
		row.ssuIdentity=0.875f;
		row.rank=3;
		DDLFormatter formatter=new DDLFormatter();
		formatter.useAlignmentANI=true;
		formatter.printRank=true;
		formatter.printStrand=true;
		formatter.format=DDLFormatter.FORMAT_JSON;

		String rendered=formatJson(formatter, row);
		JsonParser parser=new JsonParser();
		Object[] rows=parser.parseJsonArray(rendered);
		check(!parser.errorState() && rows.length==1, "Formatter emitted invalid JSON.");
		JsonObject object=(JsonObject)rows[0];
		check(name.equals(object.getString("Name")) && "\"".equals(object.getString("Strand")),
			"JSON did not preserve escaped text.");
		check(((Number)object.omap.get("ANI")).doubleValue()==0.875
			&& ((Number)object.omap.get("Rank")).intValue()==3, "Incorrect JSON ANI or rank.");
		check(object.getString("Lineage")==null,"Lineage appeared when disabled.");
		formatter.printLineage=true;
		record.lineage=name;
		object=(JsonObject)parser.parseJsonArray(formatJson(formatter,row))[0];
		check(name.equals(object.getString("Lineage")),"JSON lost or failed to escape the lineage.");
		record.lineage=null;
		object=(JsonObject)parser.parseJsonArray(formatJson(formatter,row))[0];
		check("-".equals(object.getString("Lineage")),"Missing JSON lineage differed from TSV.");
		formatter.printLineage=false;

		row.ssuIdentity=Float.POSITIVE_INFINITY;
		check(formatJson(formatter, row).contains("\"ANI\":null"), "Nonfinite ANI must be JSON null.");
		row.ssuIdentity=0.875f;
		formatter.format=DDLFormatter.FORMAT_TAB;
		ByteBuilder text=new ByteBuilder();
		formatter.format(row, text);
		check(text.toString().startsWith("0.8750\t"), "Tabular ANI ignored the alignment value.");
		formatter.format=DDLFormatter.FORMAT_QUERY_REF_ANI;
		record.name="registers";
		text.clear();
		formatter.format(row, text);
		check(text.toString().startsWith("registers\tregisters\t0.8750\t"),
			"Query/ref/ANI format ignored the alignment value.");
	}

	private static void testCli() throws IOException{
		Path dir=Files.createTempDirectory("ddl-comparison-output-");
		Path queries=dir.resolve("queries.tsv");
		Path equalSign=dir.resolve("queries=rank.tsv");
		Path refs=dir.resolve("references.tsv");
		Path empty=dir.resolve("empty.tsv");
		Path wider=dir.resolve("wider.tsv");

		try{
			ArrayList<DDLRecord> queryRecords=new ArrayList<>();
			queryRecords.add(record(registers(64, 100), 1, "query-one"));
			queryRecords.add(record(registers(64, 100), 2, "query-two"));
			write(queries, queryRecords);
			Files.copy(queries, equalSign);

			char[] ineligible=registers(64, 99);
			Arrays.fill(ineligible, 0, 9, (char)100);
			char[] eligible=registers(64, 101);
			Arrays.fill(eligible, 0, 10, (char)100);
			Arrays.fill(eligible, 10, 37, (char)99);
			ArrayList<DDLRecord> refRecords=new ArrayList<>();
			for(int id=1; id<=24; id++){
				refRecords.add(record(ineligible, id, "low-match-"+id));
			}
			refRecords.add(record(eligible, 25, "eligible"));
			write(refs, refRecords);

			String expected=runCli(queries, refs, "index=f", "rank=t");
			assertRankedRows(expected);
			check(expected.equals(runCli(queries, refs, "index=t", "rank=t")), "Indexed results differed.");
			check(expected.equals(runCli(equalSign, refs, "index=f", "rank=t")), "Query path lost its equals sign.");
			String header=expected.substring(0, expected.indexOf('\n')+1);
			check(header.equals(runCli(queries, refs, "rank=t", "records=0")), "Zero records should emit only the header.");

			refRecords.clear();
			write(empty, refRecords);
			check(header.equals(runCli(queries, empty, "index=t", "rank=t")), "An empty indexed database should emit only the header.");
			check(header.equals(runCli(empty, refs, "index=t", "rank=t")), "An empty query file should emit only the header.");

			queryRecords.add(record(registers(128, 100), 3, "wide-query"));
			write(wider, queryRecords);
			ByteArrayOutputStream captured=new ByteArrayOutputStream();
			try(PrintStream output=new PrintStream(captured)){
				try{
					runCli(wider, refs, output, "index=f");
					throw new AssertionError("A failed worker returned partial results.");
				}catch(IllegalStateException e){
					check(e.getCause() instanceof IllegalArgumentException
						&& e.getCause().getMessage().contains("equal bucket counts"),
						"Worker cause was lost: "+e);
					check(captured.size()==0, "A failed worker emitted partial results.");
				}
			}

			try(PrintStream output=new PrintStream(new OutputStream(){
				@Override
				public void write(int b) throws IOException{throw new IOException("Unwritable output");}
			})){
				try{
					runCli(queries, refs, output, "index=f");
					throw new AssertionError("An output failure returned success.");
				}catch(IllegalStateException e){
					check(e.getMessage().contains("stdout"), "Wrong output failure: "+e);
				}
			}
		}finally{
			for(Path file : Arrays.asList(queries, equalSign, refs, empty, wider, dir)){
				Files.deleteIfExists(file);
			}
		}
	}

	private static void assertRankedRows(String output){
		String[] lines=output.split("\n");
		check(lines.length==3, "Expected one eligible hit per query, got: "+output);
		ArrayList<String> columns=new ArrayList<>(Arrays.asList(lines[0].split("\t")));
		int rank=columns.indexOf("Rank"), hit=columns.indexOf("Name"), query=columns.indexOf("Query");
		check(rank>=0 && hit>=0 && query>=0, "Missing output columns: "+lines[0]);
		for(int i=1; i<lines.length; i++){
			String[] row=lines[i].split("\t");
			check(row[rank].equals("1") && row[hit].equals("eligible"),
				"Expected the first eligible hit, got: "+lines[i]);
			check(row[query].equals(i==1 ? "query-one" : "query-two"), "Query order changed.");
		}
	}

	private static String formatJson(DDLFormatter formatter, DDLComparison row){
		ByteBuilder output=new ByteBuilder();
		formatter.jsonStart(output);
		formatter.format(row, output);
		formatter.jsonEnd(output);
		return output.toString();
	}

	private static String runCli(Path queries, Path refs, String... extra){
		ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		try(PrintStream output=new PrintStream(bytes)){
			runCli(queries, refs, output, extra);
		}
		return new String(bytes.toByteArray(), StandardCharsets.UTF_8);
	}

	private static void runCli(Path queries, Path refs, PrintStream output, String... extra){
		ArrayList<String> args=new ArrayList<>(Arrays.asList("qf="+queries, "ref="+refs,
			"blacklist=null", "outstream=null", "ssu=f", "t=2", "records=1", "minhits=10"));
		args.addAll(Arrays.asList(extra));
		PrintStream previous=System.out;
		try{
			System.setOut(output);
			DDLCompare.main(args.toArray(new String[args.size()]));
		}finally{
			System.setOut(previous);
		}
	}

	private static void write(Path file, ArrayList<DDLRecord> records){
		DDLLoader.writeFile(records, file.toString(), true, K, 0);
	}

	private static DDLRecord record(char[] values, int id, String name){
		return new DDLRecord(DynamicDemiLog.fromArray(values, id, name, K), id, -1, name);
	}

	private static char[] registers(int size, int value){
		char[] registers=new char[size];
		Arrays.fill(registers, (char)value);
		return registers;
	}

	private static void check(boolean condition, String message){
		if(!condition){throw new AssertionError(message);}
	}

	private static final int K=25;
}
