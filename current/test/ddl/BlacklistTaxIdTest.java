package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import cardinality.DynamicDemiLog;
import ddl.DDLBlacklistMaker;
import ddl.DDLLoader;
import ddl.DDLRecord;
import structures.IntHashMap;
import tax.TaxNode;
import tax.TaxTree;

/** Checks that auxiliary TaxIDs and native aliases count under their resolved genus. */
public class BlacklistTaxIdTest {
	public static void main(String[] args) throws Exception {
		Path dir=Files.createTempDirectory("ddl-taxids-");
		Path base=dir.resolve("base.tree"), aux=dir.resolve("aux.tsv");
		Path input=dir.resolve("refs.tsv"), out=dir.resolve("counts.fa");
		try {
			TaxNode[] nodes=new TaxNode[10];
			nodes[1]=new TaxNode(1,1,TaxTree.LIFE,TaxTree.LIFE_E,"Life");
			nodes[2]=new TaxNode(2,1,TaxTree.DOMAIN,TaxTree.DOMAIN_E,"Bacteria");
			nodes[7]=new TaxNode(7,2,TaxTree.GENUS,TaxTree.GENUS_E,"NativeGenus");
			nodes[1].numChildren=1;
			nodes[2].numChildren=1;
			IntHashMap merged=new IntHashMap();
			merged.put(8,7);
			TaxTree.writeTaxTree(new TaxTree(nodes,merged,0,false,false,false,0),base.toString(),false);
			Files.write(aux,Arrays.asList("fake_taxid\tparent_taxid\trank\tname",
				"2000000000\t2\tgenus\tAuxGenus","2000000001\t2000000000\tspecies\tAuxOne",
				"2000000002\t2000000000\tspecies\tAuxTwo"));
			TaxTree tree=TaxTree.loadTaxTree(base+","+aux,System.err,false,false);
			if(tree.getNode(8).id!=7 || tree.getNodeAtLevel(2000000002,TaxTree.GENUS).id!=2000000000){
				throw new AssertionError("Unexpected fixture ancestry");
			}
			DynamicDemiLog.setExponent(5);
			ArrayList<DDLRecord> records=new ArrayList<>();
			for(int tid : new int[]{7,8,2000000001,2000000002,4,5,10,11,3000}){
				boolean usable=(tid==7 || tid==8 || tid==2000000001 || tid==2000000002);
				long[] keys=usable ? new long[]{1,0,0,0} : new long[]{0,2,0,0};
				char[] values=usable ? new char[]{100,0,0,0} : new char[]{0,100,0,0};
				records.add(new DDLRecord(DynamicDemiLog.fromArray(values,tid,"sample",19,-1,keys),tid,tid,"sample"));
			}
			DDLLoader.writeFile(records,input.toString(),true,19,0);
			ByteArrayOutputStream diagnostics=new ByteArrayOutputStream();
			PrintStream previous=System.err;
			String log;
			try(PrintStream capture=new PrintStream(diagnostics,true,"UTF-8")){
				System.setErr(capture);
				DDLBlacklistMaker.main(new String[]{"in="+input,"out="+out,"k=19","t=2","mincount=2","validate=t","samples=1000"});
				log=diagnostics.toString("UTF-8");
				checkSmallInputs(input,records.get(0),diagnostics);
				checkValidationWidths(input);
				checkMaskedFold(input,diagnostics);
			}finally{System.setErr(previous);}
			List<String> fasta=Files.readAllLines(out);
			if(fasta.size()!=2 || !fasta.get(0).startsWith(">kmer_1 raw=2 g=2 ")){
				throw new AssertionError("Expected only the marker shared by the native and auxiliary genera: "+fasta);
			}
			if(!log.contains("\ngenus\t") || !log.contains("Skipped 5 records")){
				throw new AssertionError("Auxiliary species pairs or skipped records were missing from the report: "+log);
			}
		} finally {
			for(Path path : Arrays.asList(out,input,aux,base,dir)){Files.deleteIfExists(path);}
		}
	}

	/** Compares the masked fold with a control containing the expected winning scores. */
	private static void checkMaskedFold(Path input, ByteArrayOutputStream diagnostics) throws Exception{
		Path mask=input.resolveSibling("mask.fa");
		String sequence="AAAAAAAAAAAAAAAAAAA";
		long masked=DynamicDemiLog.packKmer(sequence.getBytes(StandardCharsets.US_ASCII));
		char[] scores={20,0,30,10,30,10,0,10, 0,20,10,30,10,30,0,10};
		long[] kmers={masked,0,masked,masked,1,1,0,masked, 0,masked,1,1,masked,masked,0,masked};
		char[] expected={20,20,10,30,30,10,0,10, 0,0,0,0,0,0,0,0};
		DynamicDemiLog test=DynamicDemiLog.fromArray(scores,1,"masked",19,-1,kmers);
		DynamicDemiLog control=DynamicDemiLog.fromArray(expected,2,"control",19);
		ArrayList<DDLRecord> rows=new ArrayList<>(Arrays.asList(
			new DDLRecord(test,1,2000000001,"masked"),new DDLRecord(control,2,2000000002,"control")));
		try{
			Files.write(mask,Arrays.asList(">mask",sequence));
			DDLLoader.writeFile(rows,input.toString(),true,19,0);
			diagnostics.reset();
			DDLBlacklistMaker.main(new String[]{"in="+input,"k=19","condense=t","blacklist="+mask,"samples=100","t=1"});
			String log=diagnostics.toString("UTF-8");
			if(!log.contains("Blacklisted bucket winners replaced: 2\n")
					|| !log.contains("Both candidates blacklisted (kept higher): 1\n")){
				throw new AssertionError("Wrong bucket replacement counts: "+log);
			}
			for(String line : log.split("\n")){
				if(line.startsWith("genus\t") && Double.parseDouble(line.split("\t")[2])==7){return;}
			}
			throw new AssertionError("Condensed scores differed from the expected seven occupied buckets: "+log);
		}finally{Files.deleteIfExists(mask);}
	}

	/** Validation also compares sketches without stored kmers, in either pair order. */
	private static void checkValidationWidths(Path input) throws IOException{
		String narrow="1\t2\t3\t4", wide="1\t2\t3\t4\t5\t6\t7\t8";
		for(boolean reverse : new boolean[]{false,true}){
			Files.write(input,Arrays.asList("#k\t19","#exponent\t5","#tid\t7",reverse ? wide : narrow,
				"#tid\t2000000001",reverse ? narrow : wide));
			for(boolean condense : new boolean[]{false,true}){
				try{
					DDLBlacklistMaker.main(new String[]{"in="+input,"k=19","t=1","validate=t","condense="+condense,"samples=100"});
					throw new AssertionError("Validated a pair of unequal-width sketches");
				}catch(IllegalArgumentException e){
					String message=e.getMessage();
					if(!message.contains("different bucket counts") || !message.contains("TaxID 7 ")
							|| !message.contains("TaxID 2000000001 ")){throw e;}
				}
			}
		}
	}

	/** Both modes retain the empty validation table when no pair can be drawn. */
	private static void checkSmallInputs(Path input, DDLRecord first, ByteArrayOutputStream diagnostics) throws Exception{
		ArrayList<DDLRecord> records=new ArrayList<>();
		for(int size=0; size<2; size++){
			if(size==1){records.add(first);}
			DDLLoader.writeFile(records,input.toString(),true,19,0);
			for(boolean condense : new boolean[]{false,true}){
				diagnostics.reset();
				DDLBlacklistMaker.main(new String[]{"in="+input,"k=19","t=1","validate=t","condense="+condense,"samples=100"});
				String log=diagnostics.toString("UTF-8");
				if(!log.contains("(0 random pairs)") || !log.contains("Ancestor_level\tPairs")){
					throw new AssertionError("Unexpected validation report for "+size+" records: "+log);
				}
			}
		}
	}
}
