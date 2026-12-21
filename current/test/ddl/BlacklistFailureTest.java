package test.ddl;

import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

import ddl.DDLBlacklistMaker;
import map.IntHashSet;
import map.LongObjectMap;
import shared.Timer;
import tax.TaxTree;

/** A failed shard or output stream must not be reported as a completed blacklist. */
public class BlacklistFailureTest {
	public static void main(String[] args) throws Exception{
		Path dir=Files.createTempDirectory("ddl-blacklist-failure-");
		Path input=dir.resolve("refs.tsv"), out=dir.resolve("out.fa");
		boolean allowTree=TaxTree.ALLOW_SHARED_TREE;
		try{
			TaxTree.ALLOW_SHARED_TREE=false;
			checkWorker(input,out);
			checkOutput(input);
			checkWidths(input,out);
			checkEqualsPaths(input,out);
			checkMissingKmers(input,out);
			checkInputAliases(input,out);
		}finally{
			TaxTree.ALLOW_SHARED_TREE=allowTree;
			Files.deleteIfExists(out);
			Files.deleteIfExists(input);
			Files.deleteIfExists(dir);
		}
	}

	private static void checkInputAliases(Path first, Path second) throws IOException{
		byte[] original=Files.readAllBytes(first);
		Files.write(second,original);
		String inputs="in="+first+", "+second;
		for(Path dest : Arrays.asList(first,second.resolveSibling(".").resolve(second.getFileName()))){
			try{
				DDLBlacklistMaker.main(new String[]{inputs,"out="+dest,"ow=t","mincount=1","t=1"});
				throw new AssertionError("Accepted an input sketch as the blacklist destination");
			}catch(IllegalArgumentException e){
				if(!e.getMessage().contains("refers to input sketch") || !e.getMessage().contains(dest.toString())){throw e;}
			}
			if(!Arrays.equals(original,Files.readAllBytes(first)) || !Arrays.equals(original,Files.readAllBytes(second))){
				throw new AssertionError("Changed an input sketch while rejecting its output alias");
			}
		}
	}

	/** Missing source data leaves existing output intact; a valid no-hit run writes an empty FASTA. */
	private static void checkMissingKmers(Path input, Path out) throws IOException{
		List<String> original=Arrays.asList("existing output");
		Files.write(out,original);
		String[] args={"in="+input,"out="+out,"ow=t","t=1","mincount=2"};
		for(boolean empty : new boolean[]{true,false}){
			Files.write(input,empty ? Collections.<String>emptyList() : Arrays.asList("#tid\t1","1\t2\t3\t4"));
			try{
				DDLBlacklistMaker.main(args);
				throw new AssertionError("Missing input data reported success");
			}catch(IllegalArgumentException e){
				if(!e.getMessage().contains(input.toString()) || !e.getMessage().contains(empty ? "No sketch records" : "kmers=t")){throw e;}
			}
			if(!Files.readAllLines(out).equals(original)){throw new AssertionError("Failed run changed existing output");}
		}
		Files.write(input,Arrays.asList("#tid\t1","#haskmers\t1","1\t2\t3\t4","1\t2\t3\t4"));
		try{
			DDLBlacklistMaker.main(new String[]{"in="+input,"out="+out,"ow=f","t=1","mincount=2"});
			throw new AssertionError("Accepted an existing output with overwrite disabled");
		}catch(IllegalArgumentException e){
			if(!e.getMessage().contains(out.toString())){throw e;}
		}
		if(!Files.readAllLines(out).equals(original)){throw new AssertionError("Replaced a protected output");}
		DDLBlacklistMaker.main(args);
		if(Files.size(out)!=0){throw new AssertionError("Expected an empty output file when no marker qualifies");}
	}

	private static void checkEqualsPaths(Path input, Path out) throws IOException{
		Path selected=input.resolveSibling("refs.tsv=sample=2"), target=out.resolveSibling("out.fa=sample=2");
		List<String> record=Arrays.asList("#k\t19","#exponent\t5","#tid\t1","#haskmers\t1","1\t0\t0\t0","1\t0\t0\t0");
		List<String> sentinel=Arrays.asList("existing output");
		try{
			Files.write(input,record);
			Files.write(selected,Arrays.asList("#k\t19","#exponent\t5","#tid\t2","#haskmers\t1","1\t0\t0\t0","2\t0\t0\t0"));
			Files.write(out,sentinel);
			DDLBlacklistMaker.main(new String[]{"in="+selected,"out="+target,"ow=t","mincount=1","t=1"});
			if(!Files.readAllLines(out).equals(sentinel)){throw new AssertionError("Overwrote the prefix of the requested path");}
			List<String> rows=Files.readAllLines(target);
			if(rows.size()!=2 || !rows.get(0).startsWith(">kmer_2 ")){throw new AssertionError("Used the wrong sketch: "+rows);}
		}finally{
			Files.deleteIfExists(selected);
			Files.deleteIfExists(target);
		}
	}

	private static void checkWidths(Path input, Path out) throws IOException{
		Path wide=input.resolveSibling("wide.tsv");
		String registers="1\t2\t3\t4\t5\t6\t7\t8";
		List<String> record=Arrays.asList("#id\t2","#tid\t2","#haskmers\t1",registers,registers);
		try{
			Files.write(wide,record);
			for(boolean split : new boolean[]{true,false}){
				Files.write(input,Arrays.asList("#k\t19","#exponent\t5","#tid\t1","#haskmers\t1","1\t2\t3\t4","1\t2\t3\t4"));
				if(!split){Files.write(input,record,StandardOpenOption.APPEND);}
				for(boolean prefilter : new boolean[]{false,true}){
					try{
						DDLBlacklistMaker.main(new String[]{"in="+input+(split ? ","+wide : ""),"out="+out,
							"mincount=1","prefilter="+prefilter,"pfbits=8","t=2"});
						throw new AssertionError("Accepted sketches with different bucket counts");
					}catch(IllegalArgumentException e){
						String path=(split ? wide : input).toString();
						if(!e.getMessage().contains(path) || !e.getMessage().contains("expected 4, found 8")){throw e;}
					}
					if(Files.exists(out)){throw new AssertionError("Created a blacklist from incompatible input");}
				}
			}
		}finally{Files.deleteIfExists(wide);}
	}

	private static void checkWorker(Path input, Path out) throws Exception{
		RuntimeException failure=new IllegalStateException("Fixture shard failed");
		@SuppressWarnings("unchecked")
		LongObjectMap<IntHashSet>[] maps=new LongObjectMap[2];
		for(int i=0; i<maps.length; i++){
			maps[i]=new LongObjectMap<>(IntHashSet.class);
			IntHashSet genera=(i==0 ? new IntHashSet() : new IntHashSet(){
				@Override public int size(){throw failure;}
			});
			genera.add(1);
			maps[i].put(i+1,genera);
		}
		DDLBlacklistMaker maker=new DDLBlacklistMaker(new String[]{"in="+input,"out="+out,"mincount=1"});
		Method build=DDLBlacklistMaker.class.getDeclaredMethod("buildBlacklist", LongObjectMap[].class, Timer.class);
		build.setAccessible(true);
		try{
			build.invoke(maker,maps,new Timer());
			throw new AssertionError("Partial blacklist accepted");
		}catch(InvocationTargetException e){
			if(!(e.getCause() instanceof IllegalStateException) || e.getCause().getCause()!=failure){throw e;}
		}
		if(Files.exists(out)){throw new AssertionError("Created output after a shard failed");}
	}

	private static void checkOutput(Path input) throws IOException{
		Files.write(input,Arrays.asList("#k\t19","#exponent\t5","#tid\t1","#haskmers\t1","1\t2\t3\t4","1\t2\t3\t4"));
		PrintStream previous=System.out;
		try(PrintStream broken=new PrintStream(new OutputStream(){
			@Override public void write(int value) throws IOException{throw new IOException("Fixture write failed");}
		})){
			System.setOut(broken);
			try{
				DDLBlacklistMaker.main(new String[]{"in="+input,"out=stdout.fa","mincount=1","prefilter=t","pfbits=8","t=2"});
				throw new AssertionError("Failed FASTA write accepted");
			}catch(IllegalStateException e){
				if(!e.getMessage().contains("stdout.fa") || !broken.checkError()){throw e;}
			}
		}finally{System.setOut(previous);}
	}
}
