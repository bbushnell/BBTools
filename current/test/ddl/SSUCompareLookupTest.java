package test.ddl;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.InputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.stream.Stream;
import java.util.zip.GZIPOutputStream;

import ddl.SSUCompare;
import dna.Data;

/** Local name and taxID lookups against a fixture containing 16S, 18S, ITS and untyped records. */
public final class SSUCompareLookupTest{
	public static void main(String[] args) throws Exception{
		if(args.length>0){
			checkLookups(args[0]);
			if(args.length==3){checkSplit(args[1],args[2]);}
			return;
		}
		Path dir=Files.createTempDirectory("ssu-lookup-");
		try{
			// Data resolves installed resources relative to its class location.
			Path dna=Files.createDirectory(dir.resolve("dna")), resources=Files.createDirectory(dir.resolve("resources"));
			try(InputStream in=Data.class.getResourceAsStream("Data.class")){Files.copy(in,dna.resolve("Data.class"));}
			for(String name : new String[]{"primes.txt.gz","cardinalityCorrectionDDL.tsv.gz"}){
				Files.copy(Paths.get(Data.findPath("?"+name)),resources.resolve(name));
			}
			fasta(resources,"all_prok_16S_best_taxsorted.fa.gz",">tid|71|fixture\nAAAA\n");
			fasta(resources,"all_euk_18S_best_taxsorted.fa.gz",">tid|72|fixture\nCCCC\n>tid|71|fixture\nTTTT\n");
			fasta(resources,"all_ITS_best_taxsorted.fa.gz",">tid|71|fixture\nGGGG\n");
			Path ref=dir.resolve("ref.tsv");
			Files.write(ref,Arrays.asList("#k\t19","#exponent\t4",
				"#tid\t71","#name\tSample alpha","#file\t16S.fa","0\t1\t2\t3",
				"#tid\t72","#name\tSample beta","#file\t18S.fa","0\t1\t2\t3",
				"#tid\t71","#name\tSample alpha extra","#file\tITS.fa","0\t1\t2\t3",
				"#tid\t73","#name\tSample unknown","#file\tother.fa","0\t1\t2\t3"),StandardCharsets.US_ASCII);
			Path small=dir.resolve("small.tsv"), large=dir.resolve("large.tsv");
			for(Path file : Arrays.asList(small,large)){
				Files.write(file,Arrays.asList("#k\t19","#exponent\t4","#tid\t71","#name\tExample shared","0\t1\t2\t3",
						"#tid\t73","#name\tExample missing","0\t1\t2\t3"),StandardCharsets.US_ASCII);
			}
			String java=Paths.get(System.getProperty("java.home"),"bin","java").toString();
			String cp=dir+File.pathSeparator+System.getProperty("java.class.path");
			Process child=new ProcessBuilder(java,SSUCompareLookupTest.class.desiredAssertionStatus() ? "-ea" : "-da",
				"-Xmx256m","-cp",cp,SSUCompareLookupTest.class.getName(),ref.toString(),small.toString(),large.toString()).inheritIO().start();
			if(child.waitFor()!=0){throw new AssertionError("Local lookup fixture failed");}
		}finally{
			try(Stream<Path> paths=Files.walk(dir)){
				for(Path p : paths.sorted(Comparator.reverseOrder()).toArray(Path[]::new)){Files.delete(p);}
			}
		}
	}

	private static void fasta(Path root, String name, String records) throws Exception{
		try(GZIPOutputStream out=new GZIPOutputStream(Files.newOutputStream(root.resolve(name)))){
			out.write(records.getBytes(StandardCharsets.US_ASCII));
		}
	}

	private static void checkLookups(String ref) throws Exception{
		check(ref,"name=Sample","16S 18S ITS -");
		check(ref,"name=Sample","16S","16s");
		check(ref,"name=Sample","18S","18s");
		check(ref,"name=Sample","ITS","its");
		check(ref,"name=Sample","16S 18S","ssu");
		check(ref,"name=Sample","16S ITS","16s","its");
		check(ref,"name=Sample","16S ITS","its","16s");
		check(ref,"name=Sample","16S 18S ITS","ssu","its","ssu");
		check(ref,"tid=71","16S ITS","16s","its");
		check(ref,"tid=71","16S","ssu");
		check(ref,"tid=71","","18s");
		check(ref,"name=Sample alpha","","its"); // An excluded exact match must not broaden to a prefix.
	}

	private static void check(String ref, String lookup, String expected, String... flags) throws Exception{
		ArrayList<String> args=new ArrayList<>(Arrays.asList("local=t","ref="+ref,"t=1",lookup));
		args.addAll(Arrays.asList(flags));
		HashSet<String> types=new HashSet<>();
		for(String line : report(args.toArray(new String[0])).split("\n")){
			if(line.isEmpty() || line.startsWith("TID\t")){continue;}
			if(!types.add(line.split("\t")[1])){throw new AssertionError("Duplicate result: "+line);}
		}
		HashSet<String> wanted=new HashSet<>();
		if(!expected.isEmpty()){wanted.addAll(Arrays.asList(expected.split(" ")));}
		if(!types.equals(wanted)){throw new AssertionError(args+" returned "+types+"; expected "+wanted);}
	}

	private static void checkSplit(String small, String large) throws Exception{
		String a="ref16s="+small, b="ref18s="+large;
		String header="TID\tType\tName\tSequence\n";
		String row16="71\t16S\tExample shared\tAAAA\n", row18="71\t18S\tExample shared\tTTTT\n";
		if(!report("local=t","t=1",a,"tid=71").equals(header+row16) ||
				!report("local=t","t=1",b,"tid=71").equals(header+row18) ||
				!report("local=t","t=1",a,b,"name=Example shared").equals(header+row16+row18) ||
				!report("local=t","t=1",a,b,"tid=73","18s").equals(header+"73\t18S\tExample missing\t-\n")){
			throw new AssertionError("Separate reference lookup returned the wrong source, sequence or type");
		}
		String its="refits="+large, alias="itsref="+large;
		String rowITS="71\tITS\tExample shared\tGGGG\n";
		for(String option : Arrays.asList(its,alias)){
			if(!report("t=1",option,"tid=71").equals(header+rowITS) ||
					!report("local=t","t=1",option,"tid=73","its").equals(header+"73\tITS\tExample missing\t-\n")){
				throw new AssertionError(option+" lost the ITS type or sequence");
			}
		}
		if(!report("local=t","t=1",its,a,b,"tid=71").equals(header+row16+row18+rowITS) ||
				!report("local=t","t=1",a,b,its,"name=Example shared","its").equals(header+rowITS)){
			throw new AssertionError("ITS reference lost among separate SSU references");
		}
		for(String[] sources : Arrays.asList(new String[]{"ref="+small,its},new String[]{its,"ref="+small})){
			if(!report("local=t","t=1",sources[0],sources[1],"tid=71").equals(header+row16+rowITS)){
				throw new AssertionError("Combined and ITS references should both contribute in either argument order");
			}
		}
	}

	private static String report(String... args) throws Exception{
		ByteArrayOutputStream bytes=new ByteArrayOutputStream();
		PrintStream old=System.out;
		try(PrintStream capture=new PrintStream(bytes,true,"UTF-8")){
			System.setOut(capture);
			SSUCompare.main(args);
		}finally{System.setOut(old);}
		return bytes.toString("UTF-8");
	}
}
