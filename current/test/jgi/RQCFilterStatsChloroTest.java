package test.jgi;

import java.lang.reflect.Field;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.lang.reflect.Modifier;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;

import fileIO.ReadWrite;
import jgi.RQCFilterStats;
import parse.Parse;
import parse.PreParser;

/**
 * Exact healthy BBSplitter chloroplast/plastid bucket fixture for RQCFilterStats.
 * Invokes only the package-private parseChloro(String) helper on one retained
 * temporary TSV and reads only the eight selected bucket counters.
 * @author Jean
 */
public final class RQCFilterStatsChloroTest{

	/** Runs expected=baseline|fixed over the literal seven-row input. */
	public static void main(final String[] args) throws Throwable{
		final PreParser pp=new PreParser(args, RQCFilterStatsChloroTest.class, false);
		String expected=null, directory=null;
		for(final String arg : pp.args){
			final String[] pair=Parse.splitOnFirst(arg, '=');
			require(pair.length==2, "Expected flag=value: "+arg);
			final String name=pair[0].toLowerCase();
			if(name.equals("expected")){
				expected=pair[1];
			}else if(name.equals("outdir")){
				directory=pair[1];
			}else{
				throw new IllegalArgumentException("Unknown RQCFilterStatsChloroTest option: "+arg);
			}
		}
		require("baseline".equals(expected) || "fixed".equals(expected), "Set expected=baseline|fixed.");
		require(directory!=null && !directory.isEmpty(), "Set a new outdir.");
		boolean assertions=false;
		assert(assertions=true);
		require(assertions, "Use dev/rqcfilterstatschlorotest.sh with assertions enabled.");
		final Path root=Paths.get(directory).toAbsolutePath().normalize();
		Files.createDirectory(root);
		final RQCFilterStatsChloroTest test=new RQCFilterStatsChloroTest(root, expected.equals("fixed"));
		test.run();
		final String summary="RQC_CHLORO_"+(test.failures==0 ? "PASS" : "FAIL")+
			" expected="+expected+" invocations="+test.invocations+" counters="+COUNTERS.length+
			" checks="+test.checks+" failures="+test.failures+"\n";
		ReadWrite.writeString(summary, root.resolve("summary.txt").toString(), false, false);
		if(test.failures>0){throw new AssertionError(summary+"Inspect "+root);}
		System.out.print(summary);
	}

	/** Binds the parser helper and exactly the eight requested package-private counters. */
	private RQCFilterStatsChloroTest(final Path root_, final boolean fixed_) throws Exception{
		root=root_; fixed=fixed_;
		parse=RQCFilterStats.class.getDeclaredMethod("parseChloro", String.class);
		require(parse.getReturnType()==Void.TYPE && !Modifier.isStatic(parse.getModifiers()),
			"Expected instance void parseChloro(String).");
		parse.setAccessible(true);
		fields=new Field[COUNTERS.length];
		for(int i=0; i<COUNTERS.length; i++){
			fields[i]=RQCFilterStats.class.getDeclaredField(COUNTERS[i]);
			require(fields[i].getType()==Long.TYPE, "Expected long counter "+COUNTERS[i]);
			fields[i].setAccessible(true);
		}
	}

	/** Writes the accepted TSV once, invokes parseChloro once and checks literal bucket oracles. */
	private void run() throws Throwable{
		final Path input=root.resolve("chloro.tsv");
		ReadWrite.writeString(INPUT, input.toString(), false, false);
		final RQCFilterStats stats=new RQCFilterStats();
		invocations++;
		try{parse.invoke(stats, input.toString());}
		catch(final InvocationTargetException caught){throw caught.getCause();}
		check(invocations==1, "Expected exactly one parseChloro invocation: "+invocations);
		final StringBuilder counterReport=new StringBuilder("counter\texpected\tobserved\n");
		for(int i=0; i<COUNTERS.length; i++){
			final long expected=(fixed ? FIXED : BASELINE)[i];
			final long observed=fields[i].getLong(stats);
			check(observed==expected, COUNTERS[i]+" expected "+expected+" observed "+observed);
			counterReport.append(COUNTERS[i]).append('\t').append(expected).append('\t').
				append(observed).append('\n');
		}
		ReadWrite.writeString(counterReport, root.resolve("counters.tsv").toString(), false, false);
	}

	/** Accumulates all counter mismatches so the retained report shows every bucket. */
	private void check(final boolean correct, final String message){
		checks++;
		if(!correct){failures++; System.err.println("FAIL: "+message);}
	}
	/** Rejects fixture misuse. */
	private static void require(final boolean correct, final String message){
		if(!correct){throw new IllegalArgumentException(message);}
	}

	private final Path root;
	private final boolean fixed;
	private final Method parse;
	private final Field[] fields;
	private int invocations, checks, failures;

	private static final String INPUT=
		"#name\t%unambiguousReads\tunambiguousMB\t%ambiguousReads\tambiguousMB\tunambiguousReads\tambiguousReads\tassignedReads\tassignedBases\n"+
		"tid|39138|lcl|SSU_GQ398331.1.1377 Bacteria;Proteobacteria;Gammaproteobacteria;Enterobacteriales;Enterobacteriaceae;Enterobacter;bacterium A1(2009)\t3.44828\t0.000020\t0.00000\t0.000000\t2\t0\t2\t20\n"+
		"plastid ordinary healthy control\t8.62069\t0.000050\t0.00000\t0.000000\t5\t0\t5\t50\n"+
		"chloroplast ordinary healthy control\t12.06897\t0.000070\t0.00000\t0.000000\t7\t0\t7\t70\n"+
		"tid|48534|ref|NC_016471.1| Neottia nidus-avis plastid, complete genome\t18.96552\t0.000110\t0.00000\t0.000000\t11\t0\t11\t110\n"+
		"tid|13331|ref|NC_033913.1| Akebia quinata chloroplast, complete genome\t22.41379\t0.000130\t0.00000\t0.000000\t13\t0\t13\t130\n"+
		"tid|935657|ref|NC_026218.1| Colletes gigas mitochondrion, complete genome\t5.17241\t0.000030\t0.00000\t0.000000\t3\t0\t3\t30\n"+
		"ordinary_unclassified_scaffold\t29.31034\t0.000170\t0.00000\t0.000000\t17\t0\t17\t170\n";
	private static final String[] COUNTERS={
		"readsRiboMap", "basesRiboMap", "readsChloroMap", "basesChloroMap",
		"readsMitoMap", "basesMitoMap", "readsOther", "basesOther"
	};
	private static final long[] BASELINE={2, 20, 12, 120, 3, 30, 41, 410};
	private static final long[] FIXED={2, 20, 36, 360, 3, 30, 17, 170};
}
